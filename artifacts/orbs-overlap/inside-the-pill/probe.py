"""Branch the same late wave with opposite compact velocity impulses."""
import argparse
import json
import tempfile

import numpy as np

from replay import HERE, collide, kernels, record

RADII = np.array([0., 4., 8., 16., 24.])
EPSILON = .002
SUPPORT = 1.2
DURATION = 60.
CADENCE = .2


def arrival(time, waveform, threshold=.01):
    magnitude = np.abs(waveform)
    level = threshold * magnitude.max()
    if not level > 0:
        raise ValueError("Silent receiver")
    right = int(np.flatnonzero(magnitude >= level)[0])
    if right == 0:
        return float(time[0])
    return float(np.interp(level, magnitude[right-1:right+1], time[right-1:right+1]))


def make_source(x, y):
    s = (x[None, :]**2 + y[:, None]**2) / SUPPORT**2
    shape = np.zeros_like(s)
    inside = s < 1
    shape[inside] = np.exp(1 - 1 / (1 - s[inside]))
    return shape


def run(grid, age, threads, movie=False):
    cfg = collide.glancing_launch("g123-b11.89-" + grid)
    x, y, dx, dt, _, relax, _, _ = collide.initial_state(cfg)
    with np.load(HERE / f"state-{grid}.npz") as d:
        if float(d["t"]) != age:
            raise RuntimeError(f"Require the checkpoint at {age}")
        base, previous = d["q"], d["old"]
    bump = make_source(x, y)
    times = np.arange(round(DURATION/CADENCE) + 1) * CADENCE
    steps = round(CADENCE/dt)
    assert np.isclose(steps * dt, CADENCE)
    record.RADII, record.N_ANGLE = RADII, 128
    stride = max(1, round(.3/dx))
    view_x = np.flatnonzero(np.abs(x) < 29)[::stride]
    view_y = np.flatnonzero(np.abs(y) < 29)[::stride]
    view = np.ix_(view_y + 1, view_x + 1)
    shots = np.flatnonzero((np.arange(len(times)) % 2 == 0) & (times <= 40))
    with tempfile.TemporaryDirectory() as tmp:
        lib, forward = kernels(tmp)
        sample = record.observer(lib, x, y, dx, dt)

        def branch(in_water, eps, capture=False):
            q = base.copy() if in_water else np.zeros_like(base)
            old = previous.copy() if in_water else np.zeros_like(previous)
            old[1:-1, 1:-1] -= dt * eps * bump
            audio = np.empty((len(times), len(RADII), record.N_ANGLE))
            frames = []
            for i in range(len(times)):
                audio[i] = sample(q, old)[:, :, 0]
                if capture and i % 2 == 0 and times[i] <= 40:
                    frames.append(q[view])
                if i + 1 < len(times):
                    forward(q, old, relax, len(x), len(y), steps, dt, dx, threads)
                    if steps % 2:
                        q, old = old, q
            return audio, np.asarray(frames)

        positive, positive_frames = branch(True, EPSILON, movie)
        negative, negative_frames = branch(True, -EPSILON, movie)
        full = (positive - negative) / (2*EPSILON)
        if movie:
            delta = ((positive_frames-negative_frames)/(2*EPSILON)).astype(np.float32)
            np.savez_compressed(HERE / f"tap-frames-{grid}-{age}.npz", t=times[shots], x=x[view_x],
                                y=y[view_y], delta=delta, age=age, eps=EPSILON)
        half = (branch(True, EPSILON/2)[0] - branch(True, -EPSILON/2)[0]) / EPSILON
        # In an empty room the restoring force is odd, so the negative branch
        # is exactly minus the positive one in exact arithmetic.
        empty = branch(False, EPSILON)[0] / EPSILON
    assert np.max(abs(full[0])) == np.max(abs(half[0])) == 0.
    np.savez_compressed(HERE / f"pulse-{grid}-{age}.npz", t=times, radii=RADII,
                        full=full, half=half, empty=empty, eps=EPSILON, support=SUPPORT)
    metrics = {}
    for i, radius in enumerate(RADII[1:], start=1):
        signal, smaller, control = [a[:, i].mean(axis=1) for a in (full, half, empty)]
        metrics[int(radius)] = {
            "arrival": arrival(times, signal), "empty_arrival": arrival(times, control),
            "peak": float(np.max(abs(signal))),
            "empty_peak": float(np.max(abs(control))),
            "arrival_at_half_percent": arrival(times, signal, .005),
            "arrival_at_five_percent": arrival(times, signal, .05),
            "halved_relative_l2": float(np.linalg.norm(smaller-signal)/np.linalg.norm(signal)),
            "all_angles_halved_relative_l2": float(np.linalg.norm(half[:, i]-full[:, i])/np.linalg.norm(full[:, i])),
        }
    measurements = {"grid": grid, "age": age, "unit_nudge": EPSILON, "support": SUPPORT,
                    "time_spacing": CADENCE, "duration": DURATION, "rings": metrics}
    (HERE / f"pulse-{grid}-{age}.json").write_text(json.dumps(measurements, indent=2) + "\n")
    print(json.dumps(metrics, indent=2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f", "h"))
    parser.add_argument("--age", type=int, default=80000)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--movie-data", action="store_true")
    args = parser.parse_args()
    run(args.grid, args.age, args.threads, args.movie_data)
