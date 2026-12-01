"""Repeat the historical 0.12 wall throw with only the innermost seed samples changed."""
import argparse
import sys
import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
WALL = HERE.parents[3] / "notebook/workbook/opus/2026-11-29_sieve-nests/wall"
sys.path.insert(0, str(WALL))
import run as wall_runs
import throw


def smooth_throw(original, length, x0, height, speed, method):
    """Leave the historical interpolation intact everywhere it has radial data."""
    initial = original(length, x0, height, speed)
    times, radius, field, velocity = throw.breath_table()
    gamma = 1 / np.sqrt(1 - speed**2)

    def kick(mesh, q, p):
        q, p = initial(mesh, q, p)
        top = mesh["top"]
        across = length * (mesh["x"][:top] - x0)
        along = gamma * (length * (mesh["y"][:top] - 1) - height)
        rho = np.hypot(across, along)
        idx = np.flatnonzero(rho < radius[0])
        if not idx.size:
            return q, p
        if np.any(q[idx]) or np.any(p[idx]):
            raise ValueError("The historical initializer already fills these samples")
        tau = np.clip(throw.TMID + speed * along[idx], times[0], times[-1])
        q0 = np.interp(tau, times, field[:, 0])
        p0 = np.interp(tau, times, velocity[:, 0])
        q[idx], p[idx] = q0, gamma * p0
        if method == "quadratic":
            # Even radial continuation q = a + b r². Its gradient vanishes at r = 0.
            dr2 = radius[1]**2 - radius[0]**2
            bq = (np.interp(tau, times, field[:, 1]) - q0) / dr2
            bp = (np.interp(tau, times, velocity[:, 1]) - p0) / dr2
            offset = rho[idx]**2 - radius[0]**2
            q[idx] += bq * offset
            p[idx] += gamma * (bp * offset + 2 * speed * bq * along[idx])
        return q, p

    return kick


def evolve(grid, method, destination):
    case = "flat_012" if grid == "coarse" else "flat_012_fine"
    kind, args = wall_runs.ROOMS[case]
    assert kind == "flat"
    original = throw.thrown

    def filled(length, x0, height, speed):
        return smooth_throw(original, length, x0, height, speed, method)

    # Only the boost factory changes. Grid, force, time step, sponge and watches
    # all go through the original wall entry point, including its default values.
    with patch.object(throw, "thrown", original if method == "original" else filled):
        result = throw.flat(**args)
    tracks = {k: v for k, v in result.items()
              if not k.startswith(("q_", "p_")) and k not in ("expo", "low", "gx", "gy")}
    archive = WALL / "runs" / (case + ".npz")
    if method == "original" and archive.exists():
        with np.load(archive, allow_pickle=False) as saved:
            assert tracks.keys() == set(saved.files)
            for key, value in tracks.items():
                np.testing.assert_array_equal(value, saved[key], err_msg=key)
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / f"{grid}-{method}.npz"
    with tempfile.TemporaryDirectory(dir=destination) as scratch:
        complete = Path(scratch) / target.name
        np.savez_compressed(complete, **tracks)
        complete.replace(target)
    print(f"{target.name}: {len(tracks['t'])} samples through {tracks['t'][-1]:g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grid", choices=("coarse", "fine"))
    parser.add_argument("method", choices=("original", "constant", "quadratic"))
    parser.add_argument("--out", type=Path, default=HERE / "runs")
    args = parser.parse_args()
    evolve(args.grid, args.method, args.out)
