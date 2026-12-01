"""Replay the archived oval release and recover its twofold energy signal in radial bins."""
import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
OVAL = SUN / "boundary-and-oval"
sys.path.insert(0, str(SUN / "edge-sun-and-flux"))
from sun import projected
from oval import initial_layers
from diagnostics import GPU
from structure import local_fields


def track_path(grid, kind):
    if kind == "quarter":
        return SUN / f"clock-and-capture/records/quarter-{grid}.npz"
    if kind == "half":
        return SUN / f"edge-sun-and-flux/sun-{grid}-half.npz"
    return OVAL / f"oval-{grid}-{kind}.npz"


def sample(grid, kind, out):
    source = OVAL / f"oval-seed-{grid}.npz"
    with tempfile.TemporaryDirectory() as scratch:
        if kind in ("quarter", "half"):
            with np.load(source) as seed:
                prepared = dict(seed)
            for key in ("u", "p"):
                prepared[key] = projected(prepared[key], 0.25 if kind == "quarter" else 0.5)
            source = Path(scratch) / "seed.npz"
            np.savez(source, **prepared)
        x, y, dx, dt, relax, now, old, _ = initial_layers(grid, kind != "rotating", source)
        gpu = GPU(scratch, grid, now, old, relax, dx, dt, False)
        with np.load(track_path(grid, kind)) as data:
            reference = data["rows"]
        ix, iy = [np.flatnonzero(abs(v) < 16+2*dx) for v in (x, y)]
        xx, yy = np.meshgrid(x[ix][1:-1], y[iy][1:-1])
        r2 = xx*xx + yy*yy
        mask = r2 <= 16**2
        r2 = r2[mask]
        harmonic = ((xx[mask] + 1j*yy[mask])**2) / r2
        bins = np.minimum(31, (np.sqrt(r2) / 0.5).astype(int))
        count = np.bincount(bins, minlength=32)
        indices = np.flatnonzero((reference[:,0] >= 196) & (reference[:,0] <= 1004))
        stride = round(0.8/dt)
        gpu.step(int(indices[0]) * stride)
        rings, errors = [], []
        for i in indices:
            patch, previous = gpu.read(iy, ix)
            _, _, density, _, _ = local_fields(patch[1:-1,1:-1], previous[2:-2,2:-2], dx, dt)
            density = density[mask]
            twofold = density * harmonic
            re = np.bincount(bins, weights=twofold.real, minlength=32)
            im = np.bincount(bins, weights=twofold.imag, minlength=32)
            rings.append((re + 1j*im) / count)
            moment = np.sum(twofold*r2) * dx**2
            measured = [density.sum()*dx**2, moment.real, moment.imag, np.sum(density*r2)*dx**2]
            ref = reference[i,[1,3,4,5]]
            np.testing.assert_allclose(measured, ref, rtol=2e-9, atol=2e-7)
            errors.append(np.abs(measured-ref))
            if i != indices[-1]:
                gpu.step(stride)
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / f"{grid}-{kind}.npz", time=reference[indices,0],
                            radii=(np.arange(32)+0.5)*0.5, area=count*dx**2, rings=rings,
                            max_global_error=np.max(errors,axis=0))
        print(f"{grid} {kind}: {len(indices)} samples matched the archived core moments", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("grid", choices=("f","h"))
    cli.add_argument("kind", choices=("standing","half","quarter","rotating"))
    cli.add_argument("--out", type=Path, default=HERE / "rings")
    args = cli.parse_args()
    sample(args.grid, args.kind, args.out)
