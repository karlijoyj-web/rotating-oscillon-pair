"""Two free round bubbles, using the seed and centered step from round-wall."""
import argparse
import ctypes
import json
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
WALL = HERE.parent / "round-wall"
sys.path.insert(0, str(WALL))
import crossing as wave

BLOCK = 0.8
CADENCE = 4
DX = {**wave.DX, "h": .1}


@dataclass(frozen=True)
class Launch:
    speed: float
    height: int
    offset: float
    phase: int
    grid: str
    stop: int
    swap: bool = False
    time_flip: bool = False
    scale: int = 1
    cadence: int = CADENCE


def launches():
    cases = {}
    primary = []
    for grid in ("c", "f"):
        for angle in (0, 45, 90, 135, 180):
            key = f"p{angle}-{grid}"
            cases[key] = Launch(.24, 26, 0, angle, grid, 360)
            primary.append(key)
        for name, angle, swap, time_flip in (("90swap", 90, True, False),
                                              ("180time", 180, False, True)):
            key = f"p{name}-{grid}"
            cases[key] = Launch(.24, 26, 0, angle, grid, 360, swap, time_flip)
            primary.append(key)
    for speed in (120, 123, 126):
        offsets = {0, 1, 3, 6, 9}
        if speed == 123:
            offsets.update([8, 9.5, *(n/2 for n in range(20,29)), 15, 16, 18, 20])
            offsets.update(n/20 for n in range(221,240))
        for offset in sorted(offsets):
            for grid in ("c", "f"):
                key = f"g{speed}-b{offset:g}-{grid}"
                cases[key] = Launch(speed/1000, 20, offset, 0, grid, 1000)
                if (grid == "c" and offset in (0,1,3,6,9)) or (speed == 123 and offset in (3,6)):
                    primary.append(key)
                if offset:
                    cases[f"g{speed}-bminus{offset:g}-{grid}"] = Launch(
                        speed/1000, 20, -offset, 0, grid, 1000)
    return cases, primary


def glancing_launch(name):
    match = re.fullmatch(r"g(120|123|126)-b(minus)?([0-9]+(?:\.[0-9]+)?)-(c|f|h)", name)
    if not match:
        return None
    speed, negative, magnitude, grid = match.groups()
    offset = float(magnitude) * (-1 if negative else 1)
    return Launch(int(speed)/1000, 20, offset, 0, grid, 1000)


def initialize(x, y, cfg):
    def seed(offset, phase):
        return wave.initial(x - offset, y, cfg.height, cfg.speed, "free", phase)

    exact_flip = cfg.phase == 180 and not cfg.time_flip
    shift = 0 if exact_flip else cfg.phase
    top = seed(cfg.offset/2, shift if cfg.swap else 0)
    if cfg.offset == 0 and shift == 0:
        bottom = top
    else:
        bottom = seed(-cfg.offset/2, 0 if cfg.swap else shift)
    sign = -1 if exact_flip else 1
    return tuple(a + sign * b[::-1] for a, b in zip(top, bottom))


def measure(now, old, beta, x, y, dx, dt, block_cells):
    q = now[1:-1, 1:-1]
    p = beta * ((q - old[1:-1, 1:-1])/dt + .5*dt*wave.acceleration(now, dx))
    e = wave.density(q, p, dx)
    # Neumann ghost values have already been refreshed by acceleration.
    px = (-.5*dx)*p*(now[1:-1, 2:] - now[1:-1, :-2])
    py = (-.5*dx)*p*(now[2:, 1:-1] - now[:-2, 1:-1])
    angular = x @ py.sum(axis=0) - y @ px.sum(axis=1)
    row_energy = e.sum(axis=1)
    ny, nx = e.shape
    blocks = e.reshape(ny//block_cells, block_cells, nx//block_cells, block_cells).sum(axis=(1,3))
    diagnostics = (row_energy.sum(), row_energy[ny//2:].sum(), row_energy[:ny//2].sum(),
                   px.sum(), py.sum(), angular, np.abs(e-e[:, ::-1]).sum())
    return diagnostics, blocks


def initial_state(cfg):
    dx = DX[cfg.grid]
    dt = dx/4
    nx, ny = round(cfg.scale*128/dx), round(cfg.scale*192/dx)
    x = (np.arange(nx) + .5 - nx/2)*dx
    y = (np.arange(ny) + .5 - ny/2)*dx
    q0, p0 = initialize(x, y, cfg)
    sx = np.clip((np.abs(x) - (cfg.scale*64-12))/12, 0, 1)**2
    sy = np.clip((np.abs(y) - (cfg.scale*96-16))/16, 0, 1)**2
    sigma = .6*(sx[None, :] + sy[:, None])
    beta = 1/(1 + .5*dt*sigma)
    relax = np.pad(beta, 1, mode="edge")
    now = np.pad(q0, 1, mode="edge")
    old = np.pad(q0 - dt*(1+dt*sigma/2)*p0 + .5*dt**2*wave.acceleration(now, dx),
                 1, mode="edge")
    return x,y,dx,dt,beta,relax,now,old


def step_function(library):
    lib = ctypes.CDLL(library)
    kernel = lib.advance
    kernel.argtypes = [wave.POINTER]*3 + [ctypes.c_int]*3 + [ctypes.c_double]*2
    kernel.restype = ctypes.c_double
    return kernel


def simulate(name, cfg, library):
    started = monotonic()
    folder = HERE / "runs"
    folder.mkdir(exist_ok=True)
    target = folder / (name + ".npz")
    if target.exists():
        return f"{name} already complete"
    x,y,dx,dt,beta,relax,now,old=initial_state(cfg)
    nx,ny=len(x),len(y)
    kernel=step_function(library)
    steps = round(cfg.cadence/dt)
    cells = round(BLOCK/dx)
    block_x = x.reshape(-1, cells).mean(axis=1)
    block_y = y.reshape(-1, cells).mean(axis=1)
    series, images = [], []
    work = 0.
    for t in range(0, cfg.stop+1, cfg.cadence):
        values, field = measure(now, old, beta, x, y, dx, dt, cells)
        if t == 0:
            energy0 = values[0]
        series.append((t, work, *values))
        if not np.isfinite(field).all() or np.min(field) < 0:
            raise ArithmeticError(f"{name} invalid energy density at {t}")
        # Store the positive block energies with finer relative precision in the tails.
        images.append(np.rint(65535*np.sqrt(field/energy0)).astype(np.uint16))
        if t < cfg.stop:
            work += kernel(now, old, relax, nx, ny, steps, dt, dx)
            if steps % 2:
                now, old = old, now
    names = ("t", "absorbed", "energy", "upper", "lower", "px", "py", "angular", "x_mirror_l1")
    payload = dict(zip(names, np.asarray(series).T))
    with tempfile.NamedTemporaryFile(dir=folder, prefix=name+"-", suffix=".partial", delete=False) as f:
        np.savez_compressed(f, **payload, x=block_x, y=block_y, maps=np.asarray(images),
                            dx=dx, dt=dt, **vars(cfg))
        temporary = f.name
    os.replace(temporary, target)
    residual = np.max(np.abs((payload["energy"]+payload["absorbed"])/energy0-1))
    return f"{name}  {monotonic()-started:.1f}s  worst energy balance {100*residual:.4f}%"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("labels", nargs="*")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--stop", type=int)
    parser.add_argument("--scale", type=int, default=1)
    parser.add_argument("--cadence", type=int, default=CADENCE)
    parser.add_argument("--recorded", action="store_true",help="replay all launch parameters in scores.json")
    args = parser.parse_args()
    cases, primary = launches()
    if args.recorded:
        if args.labels or args.stop or args.scale!=1 or args.cadence!=CADENCE:
            parser.error("--recorded uses the exact saved launches")
        rows = json.loads((HERE/"scores.json").read_text())["runs"]
        cases = {key:Launch(**r["launch"]) for key,r in rows.items()}
        primary = list(cases)
    names = args.labels or primary
    jobs = []
    for name in names:
        cfg = cases.get(name) or glancing_launch(name)
        if cfg is None:
            parser.error(f"unknown launch {name}")
        if args.stop or args.scale != 1 or args.cadence != CADENCE:
            from dataclasses import replace
            cfg = replace(cfg, stop=args.stop or cfg.stop, scale=args.scale, cadence=args.cadence)
            if cfg.cadence < 1 or cfg.stop % cfg.cadence or cfg.scale < 1:
                parser.error("positive cadence must divide stop, and scale must be positive")
            name += f"-t{cfg.stop}-s{cfg.scale}"
            if cfg.cadence != CADENCE:
                name += f"-k{cfg.cadence}"
        if not (HERE/"runs"/(name+".npz")).exists():
            jobs.append((name, cfg))
    if not jobs:
        return
    with tempfile.TemporaryDirectory(prefix="gpt-collisions-") as scratch:
        library = str(Path(scratch)/"wave.so")
        subprocess.run(["cc", "-O3", "-std=c11", "-fPIC", "-shared", str(WALL/"wave.c"),
                        "-o", library], check=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(simulate, name, cfg, library) for name, cfg in jobs]
            for future in as_completed(futures):
                print(future.result(), flush=True)


if __name__ == "__main__":
    main()
