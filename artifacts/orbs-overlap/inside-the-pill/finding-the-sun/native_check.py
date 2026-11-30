"""Replay a late checkpoint in the full double-precision Cartesian solver."""
import argparse
import json
import sys
import tempfile

import numpy as np

sys.dont_write_bytecode = True
from continue_wave import Core, HERE
from replay import collide, kernels


def check(grid, age, duration, threads):
    root = HERE / "gpu-runs"
    with np.load(root / f"state-{grid}-{age}.npz") as start:
        now, old = start["q"], start["old"]
    x, y, dx, dt, _, relax, _, _ = collide.initial_state(collide.glancing_launch("g123-b11.89-" + grid))
    core = Core(x, y, dx, dt)
    records = []
    original = []
    for end in range(age + 2000, age + duration + 1, 2000):
        with np.load(root / f"track-{grid}-{end}.npz") as series:
            rows = series["rows"]
        original.extend(rows if not original else rows[1:])
    with tempfile.TemporaryDirectory() as tmp:
        _, step = kernels(tmp)
        for i in range(0, duration + 1, 20):
            records.append([age + i, *core.read(now, old)])
            if i < duration:
                step(now, old, relax, len(x), len(y), round(20/dt), dt, dx, threads)
    full, reduced = np.asarray(records), np.asarray(original)
    if not np.array_equal(full[:, 0], reduced[:, 0]):
        raise ValueError("Unmatched comparison times")
    def diagnostics(data):
        _, energy, spin, re, im, inertia, center = data.T
        moment = re + 1j*im
        angle = .5*np.unwrap(np.angle(moment))
        return np.array([energy, spin, np.sqrt((inertia+abs(moment))/(inertia-abs(moment))), angle, center])
    a, b = diagnostics(full), diagnostics(reduced)
    turns = abs(a[3,-1]-a[3,0])/(2*np.pi)
    delta = abs(a[:3].mean(axis=1)/b[:3].mean(axis=1)-1)
    result = dict(grid=grid, age=age, duration=duration, full_revolutions=turns,
                  relative_mean_energy_error=delta[0], relative_mean_spin_error=delta[1],
                  relative_mean_aspect_error=delta[2],
                  largest_orientation_difference_degrees=np.rad2deg(abs(a[3]-b[3]).max()),
                  center_waveform_relative_rms=np.linalg.norm(a[4]-b[4])/np.linalg.norm(b[4]))
    (root / f"native-check-{grid}-{age}.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f","h"))
    parser.add_argument("age", type=int)
    parser.add_argument("--duration", type=int, default=4000)
    parser.add_argument("--threads", type=int, default=3)
    args = parser.parse_args()
    if args.duration <= 0 or args.duration % 2000:
        parser.error("Duration must be a positive multiple of 2,000")
    check(args.grid, args.age, args.duration, args.threads)
