"""Continue one unforced full-grid checkpoint and periodically record the core."""
import argparse
import fcntl
from pathlib import Path
import os
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(BASE))
from replay import collide, kernels
from structure import local_fields


def atomic_npz(path, **arrays):
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=path.stem + ".", suffix=".npz", delete=False) as fp:
        np.savez(fp, **arrays)
    os.replace(fp.name, path)


class Core:
    def __init__(self, x, y, dx, dt):
        self.dx, self.dt = dx, dt
        ix, iy = [np.flatnonzero(abs(k) < 16.2) for k in (x, y)]
        self.block = np.s_[iy[0]:iy[-1]+3, ix[0]:ix[-1]+3]
        self.inner = np.s_[iy[0]+1:iy[-1]+2, ix[0]+1:ix[-1]+2]
        self.x, self.y = np.meshgrid(x[ix], y[iy])
        self.disk = (self.x**2+self.y**2) <= 16**2
        self.moment = (self.x+1j*self.y)**2 * self.disk
        self.inertia = abs(self.moment)
        self.mid = np.ix_(abs(y[iy]) < dx, abs(x[ix]) < dx)

    def read(self, now, old, with_map=False):
        q, p, density, gx, gy = local_fields(now[self.block], old[self.inner], self.dx, self.dt)
        area = self.dx**2
        energy = np.sum(density, where=self.disk)*area
        spin = -np.sum(p*(self.x*gy-self.y*gx), where=self.disk)*area
        moment = (density*self.moment).sum()*area
        inertia = (density*self.inertia).sum()*area
        center = q[self.mid].mean()
        if with_map:
            return density, moment
        return (energy, spin, moment.real, moment.imag, inertia, center)


def run(grid, stop, threads, out, kernel=None):
    out.mkdir(parents=True, exist_ok=True)
    lock = (out / f"writer-{grid}.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    x, y, dx, dt, beta, relax, now, old = collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    launch = collide.measure(now, old, beta, x, y, dx, dt, round(collide.BLOCK/dx))[0]
    checkpoints = list(out.glob(f"state-{grid}-[0-9]*.npz"))
    path = max(checkpoints, key=lambda p: int(p.stem.rsplit("-", 1)[1])) if checkpoints else BASE / f"state-{grid}.npz"
    with np.load(path) as d:
        t = int(d["t"])
        now, old = d["q"], d["old"]
        assert np.isclose(d["dx"], dx) and np.isclose(d["dt"], dt)
    assert t % 2000 == 0 and stop % 2000 == 0
    core = Core(x, y, dx, dt)
    stride = round(20/dt)
    assert stride % 2 == 0 and np.isclose(stride*dt, 20)
    start_clock = time.monotonic()
    print(f"{grid}: picking up at {t:,}, target {stop:,}; launch E={launch[0]:.6f}, J={launch[5]:.6f}", flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        if kernel is None:
            _, forward = kernels(tmp)
        else:
            forward = kernel(tmp, now, old, relax, dx, dt, threads)
        while t < stop:
            end = min(t+2000, stop)
            rows = [(t,*core.read(now, old))]
            while t < end:
                forward(now, old, relax, len(x), len(y), stride, dt, dx, threads)
                t += 20
                rows.append((t,*core.read(now, old)))
            rows = np.asarray(rows)
            if not np.isfinite(rows).all() or rows[:,1].min() <= 0:
                raise FloatingPointError(f"Invalid core at {end}")
            atomic_npz(out/f"track-{grid}-{end}.npz", rows=rows, launch=launch, dx=dx, dt=dt)
            if t % 20000 == 0 or t == stop:
                atomic_npz(out/f"state-{grid}-{t}.npz", t=t, q=now, old=old, dx=dx, dt=dt)
            print(f"{grid} {t}  J16={rows[-1,2]:.5f}  {time.monotonic()-start_clock:.1f} s", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("grid", choices=("f","h"))
    p.add_argument("stop", type=int)
    p.add_argument("--threads", type=int, default=5)
    p.add_argument("--out", type=Path, default=HERE/"runs")
    args = p.parse_args()
    run(args.grid, args.stop, args.threads, args.out)
