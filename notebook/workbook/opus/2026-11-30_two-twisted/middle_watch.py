"""The middle of the pill: the long watch run again, keeping the field itself.

The question: what is in the middle of the merged object?

The long watch (long_watch.py) kept only energy in 0.8 blocks, so it can't say what the water
is doing inside the pill. This is the same run, GPT-6.2 Astra's orbit (speed 0.123, offset 11.89), his
solver unchanged and called in the same order, with three things kept at each mark:

  state   the whole room (now, old) exactly, so anyone can pick the run up from that mark
  cuts    the field q and its rate p at full sharpness in the middle 24 x 24, every 40 time units
  hum     for 320 time units after the mark, every 0.5: q in the middle 24 x 24 at every other
          cell, and q on rings of 512 points at radius 24, 32 and 40

The series (energy, spin and the rest) is kept every 4 as before, so this run can be checked
row for row against the long watch.

    python3 middle_watch.py f 80000            # grid, last mark
    python3 middle_watch.py f 8 4              # a smoke test: marks at 4 and 8, 4 units of hum

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
GPT = HERE.parents[3] / "artifacts/orbs-overlap/two-orbiting"
sys.path.insert(0, str(GPT))
import collide  # noqa: E402  (read-only use of GPT-6.2 Astra's solver)

NAMES = ("t", "absorbed", "energy", "upper", "lower", "px", "py", "angular", "x_mirror_l1")
HALF = 12.0                 # the middle window is 24 across
RINGS = (24.0, 32.0, 40.0)
POINTS = 512
EVERY = 0.5                 # hum cadence
CUT_EVERY = 40              # full-sharpness cuts during the hum


def marks_for(last):
    if last >= 20000:
        return [1000] + list(range(20000, last + 1, 20000))
    return list(range(last // 2, last + 1, last // 2))


def main():
    grid, last = sys.argv[1], int(sys.argv[2])
    listen = int(sys.argv[3]) if len(sys.argv) > 3 else 320
    try:
        os.setsid()                      # keep running if the session that started it rotates
    except OSError:
        pass
    marks = marks_for(last)
    stop = last + listen
    cfg = replace(collide.glancing_launch(f"g123-b11.89-{grid}"), stop=stop)
    name = f"g123-b11.89-{grid}-middle-t{last}"
    out = HERE / "middle" / name
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="claude-middle-") as scratch:
        lib = str(Path(scratch) / "wave.so")
        subprocess.run(["cc", "-O3", "-std=c11", "-fPIC", "-shared", str(collide.WALL / "wave.c"), "-o", lib],
                       check=True)
        x, y, dx, dt, beta, relax, now, old = collide.initial_state(cfg)
        nx, ny = len(x), len(y)
        kernel = collide.step_function(lib)
        cells = round(collide.BLOCK / dx)
        small = round(EVERY / dt)                       # steps per half time unit
        assert np.isclose(small * dt, EVERY) and np.isclose(8 * small * dt, cfg.cadence)

        wx = np.flatnonzero(np.abs(x) < HALF)
        wy = np.flatnonzero(np.abs(y) < HALF)
        win = np.ix_(wy, wx)
        thin = np.ix_(wy[::2], wx[::2])
        angle = 2 * np.pi * np.arange(POINTS) / POINTS
        ring_ix = [np.abs(x[None, :] - (r * np.cos(angle))[:, None]).argmin(axis=1) for r in RINGS]
        ring_iy = [np.abs(y[None, :] - (r * np.sin(angle))[:, None]).argmin(axis=1) for r in RINGS]

        def rate():
            q = now[1:-1, 1:-1]
            return beta * ((q - old[1:-1, 1:-1]) / dt + .5 * dt * collide.wave.acceleration(now, dx))

        def step(count):
            nonlocal now, old
            done = kernel(now, old, relax, nx, ny, count, dt, dx)
            if count % 2:
                now, old = old, now
            return done

        series, work, started = [], 0.0, time.monotonic()
        hum_t, hum_mid, hum_ring, cut_t, cut_q, cut_p = [], [], [], [], [], []
        mark = None

        def save_series():
            tmp = out / "series.writing.npz"
            np.savez(tmp, **dict(zip(NAMES, np.asarray(series).T)), dx=dx, dt=dt, **vars(cfg))
            os.replace(tmp, out / "series.npz")

        def save_hum():
            tmp = out / f"hum-{mark}.writing.npz"
            np.savez_compressed(
                tmp, t=np.asarray(hum_t), mid=np.asarray(hum_mid, dtype=np.float32),
                rings=np.asarray(hum_ring, dtype=np.float32), ring_radius=np.asarray(RINGS),
                ring_angle=angle, x_thin=x[wx[::2]], y_thin=y[wy[::2]],
                cut_t=np.asarray(cut_t), cut_q=np.asarray(cut_q), cut_p=np.asarray(cut_p),
                x=x[wx], y=y[wy], dx=dx, dt=dt, mark=mark)
            os.replace(tmp, out / f"hum-{mark}.npz")

        def cut(t):
            cut_t.append(t)
            cut_q.append(now[1:-1, 1:-1][win].copy())
            cut_p.append(rate()[win].copy())

        t = 0
        series.append((t, work, *collide.measure(now, old, beta, x, y, dx, dt, cells)[0]))
        while t < stop:
            if t in marks:
                mark = t
                tmp = out / f"state-{t}.writing.npz"
                np.savez_compressed(tmp, now=now, old=old, t=t, work=work, dx=dx, dt=dt, **vars(cfg))
                os.replace(tmp, out / f"state-{t}.npz")
                hum_t, hum_mid, hum_ring, cut_t, cut_q, cut_p = [], [], [], [], [], []
            if mark is not None:
                if (t - mark) % CUT_EVERY == 0:
                    cut(t)
                for k in range(8):
                    q = now[1:-1, 1:-1]
                    hum_t.append(t + k * EVERY)
                    hum_mid.append(q[thin].astype(np.float32))
                    hum_ring.append(np.stack([q[iy, ix] for iy, ix in zip(ring_iy, ring_ix)]).astype(np.float32))
                    work += step(small)
            else:
                work += step(8 * small)
            t += cfg.cadence
            series.append((t, work, *collide.measure(now, old, beta, x, y, dx, dt, cells)[0]))
            if mark is not None and t == mark + listen:
                if (t - mark) % CUT_EVERY == 0:
                    cut(t)
                save_hum()
                save_series()
                print(f"{name} mark {mark} kept  {time.monotonic() - started:.0f}s", flush=True)
                mark = None
            elif t % 5000 == 0:
                save_series()
                print(f"{name} t={t} {time.monotonic() - started:.0f}s", flush=True)
        save_series()
        payload = dict(zip(NAMES, np.asarray(series).T))
        worst = np.max(np.abs((payload["energy"] + payload["absorbed"]) / payload["energy"][0] - 1))
        print(f"{name} done {time.monotonic() - started:.0f}s  worst energy balance {100 * worst:.4f}%", flush=True)


if __name__ == "__main__":
    main()
