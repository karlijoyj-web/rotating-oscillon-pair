"""Extract small display inputs from the original full-resolution simulation archive."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TWISTED = Path("notebook/workbook/opus/2026-11-30_two-twisted")
SUN = Path("artifacts/orbs-overlap/inside-the-pill/finding-the-sun")
HALF_WINDOW = 7.5


def field_samples(current, previous, first_step, steps, stride, shape, dx, dt):
    """Exact interior leapfrog stencil in a shrinking, undamped domain of dependence."""
    halo = steps + 2
    ny, nx = shape
    offsets = (np.array(current.shape) - [ny, nx]) // 2
    y, x = offsets
    section = np.s_[y-halo:y+ny+halo, x-halo:x+nx+halo]
    now, other = current[section], previous[section]
    # The nearest absorbing layer starts at |x|=52 or |y|=80.
    assert (nx / 2 + halo) * dx < 52 and (ny / 2 + halo) * dx < 80
    result = []
    for k in range(first_step, steps + 1):
        if k % stride == 0:
            result.append(now[halo:halo+ny:2, halo:halo+nx:2].copy())
        if k == steps:
            break
        u = now[1:-1, 1:-1]
        lap = now[2:, 1:-1] + now[:-2, 1:-1] + now[1:-1, 2:] + now[1:-1, :-2] - 4*u
        force = u * (-3.24 + u*u*(0.30 - 0.03*u*u))
        next_field = 2*u - other[1:-1, 1:-1] + (dt/dx)**2*lap + dt**2*force
        other, now = u, next_field
        halo -= 1
    return np.asarray(result)


def carrier(frames, offsets, omega):
    """Local complex fundamental at the center of a symmetric temporal window."""
    tau = offsets / HALF_WINDOW
    c, s = np.cos(omega*offsets), np.sin(omega*offsets)
    design = np.column_stack([c, s, tau*c, tau*s, tau*tau*c, tau*tau*s,
                              np.cos(3*omega*offsets), np.sin(3*omega*offsets), np.ones(len(tau))])
    window = np.sqrt(np.hanning(len(tau)))
    weights = np.linalg.pinv(design * window[:, None]) * window
    return np.tensordot(weights[0] - 1j*weights[1], frames, axes=(0, 0))


def extract_maps(root, out):
    sys.path.insert(0, str(root / TWISTED))
    import middle_score

    folder = root / TWISTED / "middle/g123-b11.89-f-middle-t80000"
    omega = json.loads((root / TWISTED / "middle_score.json").read_text())["pitch_centre"]
    with np.load(folder / "hum-80000.npz") as data, np.load(folder / "state-80000.npz") as state:
        t, snapshots = data["t"], data["mid"]
        sample = float(t[1] - t[0])
        dx, dt = float(data["dx"]), float(data["dt"])
        steps, stride = round(HALF_WINDOW / dt), round(sample / dt)
        shape = (len(data["y"]), len(data["x"]))
        assert t[0] == state["t"] == data["cut_t"][0] == 80000
        q, old = state["now"], state["old"]
        before = field_samples(old, q, 1, steps, stride, shape, dx, dt)
        forward = field_samples(q, old, 0, steps, stride, shape, dx, dt)
        np.testing.assert_allclose(forward, snapshots[:len(forward)], rtol=6e-8, atol=2e-7)
        offsets = np.arange(-len(before), len(forward)) * sample
        z = carrier(np.concatenate((before[::-1], snapshots[:len(forward)])), offsets, omega)
        x, y = data["x_thin"], data["y_thin"]
        ci = (np.abs(y).argmin(), np.abs(x).argmin())
        # Check the short-window phase against the original bandpass away from record edges.
        i = len(t) // 2
        ref = middle_score.band(snapshots.astype(float), sample)[i]
        check = carrier(snapshots[i-len(before):i+len(forward)], offsets, omega)
        diff = np.angle(check * check[ci].conjugate() * (ref * ref[ci].conjugate()).conjugate())
        bright = abs(ref) >= 0.5*abs(ref).max()
        validation = np.sqrt(np.mean(diff[bright]**2))
        ring = data["rings"][:, list(data["ring_radius"]).index(40.0), :]
        np.savez_compressed(out / "ring-and-core.npz", time=t, ring40=ring,
                            x=x, y=y, phase=np.angle(z * z[ci].conjugate()), amplitude=abs(z),
                            sharp_x=data["x"], sharp_y=data["y"], u=data["cut_q"][0],
                            velocity=data["cut_p"][0], snapshot=t[0], check_time=t[i],
                            phase_check_rms_rad=validation)
        print(f"Phase check at t={t[i]:g}, bright-core RMS difference {validation:.6g} rad")


def extract_movie(root, out):
    import contourpy

    sys.path.insert(0, str(root / SUN))
    from pulse_film import capture

    pill = (root / SUN).parent
    files = [(80000, pill / "state-f.npz"),
             (4120000, root / SUN / "gpu-runs/state-f-4120000.npz"),
             (4000, root / SUN / "runs/release-f/state-f-4000.npz")]
    fields, centers, paths, counts = [], [], [], []
    for age, path in files:
        u, energy, center, axis = capture("f", age, path)
        # The panel has 256 display colors. Keep the original trace independently at full precision.
        fields.append(np.rint(255*np.clip((u+3.12)/6.24, 0, 1)).astype("uint8"))
        centers.append(center)
        for density in energy:
            curves = contourpy.contour_generator(x=axis, y=axis, z=density).lines(0.5*density.max())
            vertices = np.vstack([np.vstack((c, [np.nan, np.nan])) for c in curves])
            paths.append(vertices.astype("float32"))
            counts.append(len(vertices))
    np.savez_compressed(out / "movie-samples.npz", field=fields, center=centers, axis=axis,
                        contour=np.vstack(paths), offsets=np.r_[0, np.cumsum(counts)],
                        elapsed=0.2*np.arange(len(centers[0])))


def extract_comparison(root, photo, out):
    from PIL import Image, PngImagePlugin

    with Image.open(photo) as source:
        pixels = np.asarray(source.convert("RGB"))
        if pixels.shape[:2] != (1024, 584):
            raise ValueError("Use the 584 by 1024 portrait crop used for the comparison.")
        info = PngImagePlugin.PngInfo()
        info.add_text("Credit", "NASA, ESA, and the Hubble Heritage Team (STScI/AURA). Acknowledgment to P. Knezek (WIYN).")
        info.add_text("Source", "https://science.nasa.gov/asset/hubble/barred-spiral-galaxy-ngc-1300/")
        Image.fromarray(pixels).save(out / "ngc1300.png", pnginfo=info)
    with Image.open(root / "artifacts/orbs-overlap/bar-and-arms/the-bar-at-80000.png") as source:
        # The published energy disk is centered on pixel (344, 447) with a 297-pixel radius.
        panel = source.convert("RGB").crop((47, 150, 641, 744))
        Image.fromarray(np.asarray(panel)).save(out / "bar-energy.png")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("--out", type=Path, default=HERE / "data")
    cli.add_argument("--galaxy-photo", type=Path, help="Also extract the already oriented Hubble comparison crop.")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    extract_maps(args.archive.resolve(), args.out)
    extract_movie(args.archive.resolve(), args.out)
    if args.galaxy_photo is not None:
        extract_comparison(args.archive.resolve(), args.galaxy_photo, args.out)
