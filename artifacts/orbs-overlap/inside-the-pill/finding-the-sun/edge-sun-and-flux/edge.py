"""Six speed changes and a baseline replay on the unrestricted fine grid."""
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
sys.path.insert(0, str(SUN / "boundary-and-oval"))
from diagnostics import Core, Diagnostics, GPU, atomic_npz, collide, native_check

# For these in-phase launches inversion symmetry fixes the energy centroid at zero.
# Verify the fixed-aperture quadrupole against the archived moving-aperture one
# on the -1% replay. Sample every ten units as in the committed call.
COLUMNS = "t E16 J16 Qreal Qimag inertia center_field".split()
OFFSETS = (-50, -25, -10, 10, 25, 50, 0, -100)


def launch(bp, out, extended=False):
    stop = 700 if bp == -100 else (5000 if extended else 2400)
    cfg = replace(collide.glancing_launch("g123-b11.89-h"),
                  speed=.123 * (1 + bp / 10000), stop=stop)
    x, y, dx, dt, beta, relax, q, old = collide.initial_state(cfg)
    total, _ = collide.measure(q, old, beta, x, y, dx, dt, round(collide.BLOCK/dx))
    moment = Core(x, y, dx, dt).read(q, old)
    rows, patches, stamps = [], [], []
    with tempfile.TemporaryDirectory() as scratch:
        gpu = GPU(scratch, "h", q, old, relax, dx, dt, False)
        meter = Diagnostics(scratch, gpu)
        error = native_check(scratch, gpu, q, old, relax)
        np.testing.assert_allclose(meter.core(), moment, rtol=1e-10, atol=1e-8)
        step = 2 if bp == -100 else 10
        # Independent energy maps for following the two peaks across label swaps.
        # The bin width is 0.4 and every bin stores an integrated energy.
        if bp == -100:
            bins = 4
            ix, iy = [np.flatnonzero(abs(v.reshape(-1, bins).mean(1)) < 23) for v in (x, y)]
        for t in range(0, stop + 1, step):
            if t % 10 == 0:
                rows.append((t, *meter.core()))
            if bp == -100 and 100 <= t <= 600:
                _, density = meter.box(bins)
                patches.append(density[np.ix_(iy, ix)].astype("f"))
                stamps.append(t)
            if t < stop:
                gpu.step(round(step / dt))
    if not np.isfinite(rows).all():
        raise ArithmeticError("Nonfinite launch record")
    suffix = "-t5000" if extended else ""
    atomic_npz(out / f"edge-{bp:+04d}{suffix}.npz", rows=rows, columns=COLUMNS, bp=bp,
               launch=total, native_error=error, config=json.dumps(asdict(cfg)), dx=dx, dt=dt)
    if patches:
        atomic_npz(out / "slower-peaks.npz", t=stamps, maps=patches,
                   x=x.reshape(-1,bins).mean(1)[ix], y=y.reshape(-1,bins).mean(1)[iy])
    print(f"{bp:+d} bp finished: t={stop}, E16/E0={rows[-1][1]/total[0]:.8f}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    parser.add_argument("--bp", type=int, nargs="+", choices=OFFSETS, default=OFFSETS)
    parser.add_argument("--extend-survivor", action="store_true",
                        help="Post-score replay of the slower capture to the old 5,000 horizon")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.extend_survivor:
        launch(-10, args.out, extended=True)
    else:
        for bp in args.bp:
            launch(bp, args.out)
