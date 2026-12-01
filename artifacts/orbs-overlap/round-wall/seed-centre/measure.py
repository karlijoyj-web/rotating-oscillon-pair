"""Audit the saved wall launches and apply the historical split test to the paired replays."""
import argparse
import importlib.util
import inspect
import json
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from replay import HERE, WALL, smooth_throw, throw, wall_runs

sys.path.insert(0, str(HERE.parent))
import crossing

# Both the fall and wall directories ship a score.py. Load the wall's file by path.
score_spec = importlib.util.spec_from_file_location("historical_wall_score", WALL / "score.py")
wall_score = importlib.util.module_from_spec(score_spec)
score_spec.loader.exec_module(wall_score)


def original_wall(kind, args, seed, archived_energy=None):
    params = inspect.signature(getattr(throw, kind)).bind(**args)
    params.apply_defaults()
    cfg = params.arguments
    flat = kind == "flat"
    length, nx, x0 = cfg["L"], cfg["nx"], cfg["xb"]
    mesh = throw.R.build(length, nx, cfg.get("yc", 2.5), 0.7, flat, "straight")
    top = mesh["top"]
    x, y = mesh["x"][:top], mesh["y"][:top]
    if flat:
        height, speed = cfg["height"], cfg["v"]
        gamma = 1 / np.sqrt(1 - speed**2)
        along = gamma * (length * (y - 1) - height)
        rho = np.hypot(length * (x - x0), along)
        q, p = throw.thrown(length, x0, height, speed)(mesh, None, None)
        filled = smooth_throw(throw.thrown, length, x0, height, speed, "quadratic")
        new_q, new_p = filled(mesh, None, None)
    else:
        y0 = cfg["y0"]
        rho = length * np.arccosh(1 + ((x - x0)**2 + (y - y0)**2) / (2 * y * y0))
        q, p = throw.R.seed_round(mesh, length, x0, y0)
        new_q, new_p = q, p

    cutoff = seed["r"][0]
    inner = np.flatnonzero(rho < cutoff)
    changed = np.flatnonzero((q != new_q) | (p != new_p))
    if flat:
        np.testing.assert_array_equal(changed, inner)
        assert np.all(q[inner] == 0) and np.all(p[inner] == 0)
    else:
        assert np.all(q[inner] == seed["q"][0]) and np.all(p[inner] == seed["p"][0])
    energy = float(np.sum(mesh["M"] * (0.5*p*p + throw.R.U(q)) + 0.5*q*(mesh["K"] @ q)))
    if archived_energy is not None:
        np.testing.assert_allclose(energy, archived_energy, rtol=1e-12, atol=0)
    samples = []
    for i in inner:
        samples.append(dict(node=int(i), rest_radius=float(rho[i]),
                            x_from_centre=float(length * (x[i] - x0)),
                            height_above_wall=float(length * (y[i] - 1)),
                            original_q=float(q[i]), original_p=float(p[i]),
                            filled_q=float(new_q[i]), filled_p=float(new_p[i])))
    return dict(initializer="boost" if flat else "radial endpoint", L=length, nx=nx,
                minimum_radius=float(rho.min()), inside=int(inner.size),
                zeroed=int(changed.size), whole_launch_energy=energy, samples=samples)


def cartesian(label, spec):
    mode, speed, height, grid, _, *extension = spec
    phase = extension[1] if extension else 0
    with np.load(HERE.parent / "runs" / (label + ".npz"), allow_pickle=False) as saved:
        dx = float(saved["dx"])
        # The first survey predates the phase option and stores no phase key.
        saved_phase = float(saved["phase_degrees"]) if "phase_degrees" in saved or extension else 0
        assert (str(saved["mode"]), float(saved["speed"]), float(saved["height"]),
                dx, saved_phase) == (mode, speed, height, crossing.DX[grid], phase)
        nx = round(128 / dx)
        bottom = 0 if mode == "wall" else -96
        x = (np.arange(nx) + 0.5 - nx/2) * dx
        y = bottom + (np.arange(round((96-bottom)/dx)) + 0.5) * dx
        stride = round(0.4 / dx)
        np.testing.assert_array_equal(x[np.abs(x) < 54][::stride], saved["frame_x"])
        np.testing.assert_array_equal(y[np.abs(y) < 56][::stride], saved["frame_y"])
        # Inspect the actual query points passed by the historical initializer.
        # Mirrored and sign-inverted partners reuse the first field by reflection.
        queries = []
        interpolate = RegularGridInterpolator.__call__

        def capture(table, pts, *args, **kwargs):
            radius = pts[..., 1]
            queries.append((float(radius.min()), int(np.count_nonzero(radius < table.grid[1][0]))))
            return interpolate(table, pts, *args, **kwargs)

        with patch.object(RegularGridInterpolator, "__call__", capture):
            q, p = crossing.initial(x, y, height, speed, mode, phase)
        assert queries and len(set(queries)) == 1
        energy = float(crossing.density(q, p, dx).sum())
        np.testing.assert_allclose(energy, saved["energy"][0], rtol=1e-12, atol=0)
    minimum, hits = queries[0]
    return dict(mode=mode, speed=speed, height=height, dx=dx, phase_deg=phase,
                minimum_radius=minimum, below_per_seed=hits,
                below_in_launch=hits*(2 if mode in ("pair", "inverted") else 1),
                whole_launch_energy=energy)


def wall_outcomes():
    results = {}
    with np.load(HERE / "runs/fine-original.npz", allow_pickle=False) as fine:
        reference_time = fine["t"]
        reference_middle = fine["in_mid"] / fine["E12"][0]
    labels = ("coarse-original", "coarse-constant", "coarse-quadratic", "fine-original")
    for label in labels:
        # Use the archived scorer unmodified, pointing it to this set of tracks.
        with patch.object(wall_score, "HERE", HERE):
            score = wall_score.read(label)
        with np.load(HERE / "runs" / (label + ".npz"), allow_pickle=False) as d:
            t = d["t"]
            middle = d["in_mid"] / d["E12"][0]
            np.testing.assert_array_equal(t, reference_time)
            error = 100 * (middle - reference_middle)[t >= score["touches"]]
            after = np.flatnonzero((t >= score["touches"]) & (t <= score["touches"] + 400))
            reclosure = np.flatnonzero((t >= 250) & (t <= 500))
            low = after[np.argmin(middle[after])]
            high = reclosure[np.argmax(middle[reclosure])]
            results[label] = dict(whole_energy=float(d["Etot"][0]), normalizer=float(d["E12"][0]),
                                  contact=score["touches"], sustained_split=score["divides"],
                                  lowest_first400=[float(t[low]), float(middle[low])],
                                  highest_250_to_500=[float(t[high]), float(middle[high])],
                                  max_gap_to_fine_after_contact_pp=float(np.abs(error).max()),
                                  rms_gap_to_fine_after_contact_pp=float(np.mean(error**2)**0.5),
                                  last=[float(t[-1]), float(middle[-1])])
    return results


def audit():
    historic = json.loads((HERE.parent / "scores.json").read_text())["archived"]
    wall = {}
    flights = {}
    with np.load(WALL.parent / "round" / "round_1.0_1.0.npz", allow_pickle=False) as seed:
        for name, (kind, args) in wall_runs.ROOMS.items():
            wall[name] = original_wall(kind, args, seed, historic[name]["starting_energy"])
        for speed in (0.12, 0.24):
            flights[str(speed)] = original_wall("flat", dict(height=45, v=speed, T=60), seed)
        cutoff = float(seed["r"][0])
    controls = {name: cartesian(name, spec) for name, spec in crossing.available().items()}
    return dict(first_radial_sample=cutoff, original_wall=wall, flight_calibrations=flights,
                cartesian_controls=controls, replays=wall_outcomes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "audit.json")
    args = parser.parse_args()
    args.out.write_text(json.dumps(audit(), indent=2, allow_nan=False) + "\n")
