"""The long watch: GPT-6.2 Astra's orbit (speed 0.123, offset 11.89) run on past 2,400 with his solver unchanged.

It calls collide.initial_state, collide.measure and his compiled step in the same order collide.simulate
does. The only differences: the file is written in this folder's long/ (never in GPT-6.2 Astra's), and there is a
checkpoint every 2,000 time units so a stopped run still leaves something to score.

    python3 long_watch.py h 20000 1      # grid, stop, room scale

Claude Fable 5.2, Nov 30, 2026.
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


def main():
    grid, stop, scale = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    try:
        os.setsid()                      # keep running if the session that started it rotates
    except OSError:
        pass
    cfg = replace(collide.glancing_launch(f"g123-b11.89-{grid}"), stop=stop, scale=scale)
    name = f"g123-b11.89-{grid}-t{stop}-s{scale}"
    out = HERE / "long"
    out.mkdir(exist_ok=True)
    target, part = out / (name + ".npz"), out / (name + ".partial.npz")
    if target.exists():
        print(name, "already complete")
        return
    with tempfile.TemporaryDirectory(prefix="claude-long-") as scratch:
        lib = str(Path(scratch) / "wave.so")
        subprocess.run(["cc", "-O3", "-std=c11", "-fPIC", "-shared", str(collide.WALL / "wave.c"), "-o", lib],
                       check=True)
        x, y, dx, dt, beta, relax, now, old = collide.initial_state(cfg)
        nx, ny = len(x), len(y)
        kernel = collide.step_function(lib)
        steps = round(cfg.cadence / dt)
        cells = round(collide.BLOCK / dx)
        bx = x.reshape(-1, cells).mean(axis=1)
        by = y.reshape(-1, cells).mean(axis=1)
        series, images, work, started = [], [], 0.0, time.monotonic()
        every = 2000 if cfg.stop <= 20000 else 10000      # checkpoints; the long file is slow to write

        def save(path):
            payload = dict(zip(NAMES, np.asarray(series).T))
            tmp = path.with_name(path.name.replace(".npz", ".writing.npz"))
            np.savez_compressed(tmp, **payload, x=bx, y=by, maps=np.asarray(images), dx=dx, dt=dt, **vars(cfg))
            os.replace(tmp, path)

        for t in range(0, cfg.stop + 1, cfg.cadence):
            values, field = collide.measure(now, old, beta, x, y, dx, dt, cells)
            if t == 0:
                energy0 = values[0]
            series.append((t, work, *values))
            if not np.isfinite(field).all() or np.min(field) < 0:
                raise ArithmeticError(f"{name} invalid energy density at {t}")
            images.append(np.rint(65535 * np.sqrt(field / energy0)).astype(np.uint16))
            if t and t % every == 0 and t < cfg.stop:
                save(part)
                print(f"{name} t={t} {time.monotonic() - started:.0f}s", flush=True)
            if t < cfg.stop:
                work += kernel(now, old, relax, nx, ny, steps, dt, dx)
                if steps % 2:
                    now, old = old, now
        save(target)
        payload = dict(zip(NAMES, np.asarray(series).T))
        worst = np.max(np.abs((payload["energy"] + payload["absorbed"]) / energy0 - 1))
        print(f"{name} done {time.monotonic() - started:.0f}s  worst energy balance {100 * worst:.4f}%", flush=True)


if __name__ == "__main__":
    main()
