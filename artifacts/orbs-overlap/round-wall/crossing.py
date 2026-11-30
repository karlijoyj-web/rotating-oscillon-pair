"""Claude Fable 5.2's moving round seed in a wider Cartesian room. Run locally with Python 3."""
import argparse
import ctypes
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
ROOM = HERE.parents[2]
CLAUDE = ROOM / "notebook/workbook/opus/2026-11-29_sieve-nests/wall"
sys.path.insert(0, str(CLAUDE))
import throw

CASES = ("wall", "free", "pair", "inverted")
PITCH = 1.6845
DX = {"c": 0.2, "f": 2 / 15}
RECORD = 2
POINTER = np.ctypeslib.ndpointer(dtype="float64", ndim=2, flags="C_CONTIGUOUS")
COLUMNS = ("t", "energy", "dissipated", "left", "middle", "right", "away", "peak_x",
           "peak_y", "disk12", "lobe_x", "lobe_minus_x", "lobe_y", "lobe_r8",
           "left_r8", "left_peak", "right_peak", "center_column_fraction")

def available():
    jobs = {}
    for grid in DX:
        for speed, height in ((0.12, 20), (0.24, 26)):
            for mode in CASES:
                jobs[f"{mode}-{speed:g}-h{height}-{grid}"] = mode, speed, height, grid, True
        for speed in (0.126, 0.15, 0.18, 0.21, 0.24):
            jobs[f"wall-{speed:g}-h20-{grid}"] = "wall", speed, 20, grid, False
        for speed in (0.12, 0.123, 0.126):
            for phase in (0, 45, 90, 135):
                label = f"long-{speed:g}-phase{phase}-{grid}"
                jobs[label] = "wall", speed, 20, grid, False, 1000, phase
    return jobs

def shifted_breath(X, Y, height, speed, phase):
    """Sample Claude Fable 5.2's same resting-bubble history later in its oscillation."""
    tt, radius, Q, P = throw.breath_table()
    derivative = np.gradient(Q, radius, axis=1)
    table = RegularGridInterpolator((tt, radius), np.stack((Q, P, derivative), axis=-1),
                                    bounds_error=False, fill_value=0.0)
    gamma = 1/np.sqrt(1-speed**2)
    longitudinal = gamma*(Y-height)
    rad = np.hypot(X, longitudinal)
    time = np.clip(throw.TMID + np.deg2rad(phase)/PITCH + speed*longitudinal, tt[0], tt[-1])
    u, rest_p, dr = table(np.stack((time, rad), axis=-1)).transpose(2, 0, 1)
    return u, gamma*(rest_p + speed*dr*longitudinal/np.maximum(rad, 1e-9))

def initial(x, y, height, speed, mode, phase=0):
    X, Y = np.meshgrid(x, y)
    if phase:
        return shifted_breath(X, Y, height, speed, phase)
    m = {"x": (0.25 + X / 128).ravel(), "y": (1 + Y / 128).ravel(), "top": X.size}
    q, p = throw.thrown(128, 0.25, height, speed)(m, None, None)
    q, p = q.reshape(X.shape), p.reshape(X.shape)
    if mode in ("pair", "inverted"):
        sign = 1 if mode == "pair" else -1
        q, p = q + sign * q[::-1], p + sign * p[::-1]
    return q, p

def acceleration(qpad, dx):
    qpad[0, :] = qpad[1, :]
    qpad[-1, :] = qpad[-2, :]
    qpad[:, 0] = qpad[:, 1]
    qpad[:, -1] = qpad[:, -2]
    q = qpad[1:-1, 1:-1]
    lap = (qpad[1:-1, :-2] + qpad[1:-1, 2:] + qpad[:-2, 1:-1] +
           qpad[2:, 1:-1] - 4 * q) / dx**2
    return lap + throw.R.force(q)

def density(q, p, dx):
    e = (0.5 * p*p + throw.R.U(q)) * dx**2
    bond_x = 0.25 * np.diff(q, axis=1)**2
    bond_y = 0.25 * np.diff(q, axis=0)**2
    e[:, :-1] += bond_x
    e[:, 1:] += bond_x
    e[:-1, :] += bond_y
    e[1:, :] += bond_y
    return e

def diagnostics(qpad, older, beta, x, y, dx, dt, time, work, frame):
    q = qpad[1:-1, 1:-1]
    p = beta * ((q - older[1:-1, 1:-1]) / dt + 0.5 * dt * acceleration(qpad, dx))
    e = density(q, p, dx)
    envelope2 = p*p/PITCH**2 + q*q
    iy, ix = np.unravel_index(envelope2.argmax(), envelope2.shape)
    in_band = np.abs(y) < 16
    columns = e[in_band].sum(axis=0)
    mid = np.abs(x) < 6
    smoothed = gaussian_filter1d(columns, 1.0/dx)
    lidx = int(np.argmax(smoothed[:len(x)//2]))
    ridx = int(np.argmax(smoothed[len(x)//2:]) + len(x)//2)
    # Resolve the height at each projected maximum, within the same wall band.
    band_rows = np.flatnonzero(in_band)
    ly = band_rows[np.argmax(envelope2[in_band, lidx])]
    ry = band_rows[np.argmax(envelope2[in_band, ridx])]

    def disk(row, col, radius):
        xok = np.abs(x-x[col]) < radius
        yok = np.abs(y-y[row]) < radius
        box = e[np.ix_(yok, xok)]
        circle = (x[xok] - x[col])**2 + (y[yok, None] - y[row])**2 < radius**2
        return float(box[circle].sum())

    total = float(e.sum())
    entry = (time, total, work, columns[x < -6].sum(), columns[mid].sum(),
             columns[x > 6].sum(), e[np.abs(y) > 6].sum(), x[ix], y[iy],
             disk(iy, ix, 12), x[ridx], x[lidx], y[ry], disk(ry, ridx, 8),
             disk(ly, lidx, 8), np.sqrt(envelope2[ly,lidx]), np.sqrt(envelope2[ry,ridx]),
             float(smoothed[len(x)//2] / max(smoothed.max(), 1e-20)))
    picture = None
    if frame is not None:
        amplitude = np.sqrt(envelope2[frame])
        picture = np.rint(np.minimum(amplitude, 4.5) * (255 / 4.5)).astype(np.uint8)
    return entry, picture

def simulate(label, spec, library):
    started = monotonic()
    mode, speed, height, grid, main, *extension = spec
    stop, phase = extension or (500, 0)
    dx = DX[grid]
    dt = dx/4
    nx = round(128/dx)
    bottom = 0 if mode == "wall" else -96
    ny = round((96-bottom)/dx)
    x = ((np.arange(nx) + 0.5) - nx/2) * dx
    y = bottom + (np.arange(ny) + 0.5)*dx
    q0, p0 = initial(x, y, height, speed, mode, phase)
    # The physical wall at y=0 is lossless. The other three or four faces absorb.
    sx = np.clip((np.abs(x)-52)/12, 0, 1)**2
    sy = np.clip((np.abs(y)-80)/16, 0, 1)**2
    sigma = 0.6 * (sx[None, :] + sy[:, None])
    beta = 1/(1 + 0.5*dt*sigma)
    weights = np.pad(beta, 1, mode="edge")
    now = np.pad(q0, 1, mode="edge")
    old = np.pad(q0 - dt*(1+dt*sigma/2)*p0 + 0.5*dt**2*acceleration(now, dx), 1, mode="edge")
    del q0, p0, sigma
    lib = ctypes.CDLL(library)
    kernel = lib.advance
    kernel.argtypes = [POINTER, POINTER, POINTER, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                       ctypes.c_double, ctypes.c_double]
    kernel.restype = ctypes.c_double
    chunk = round(RECORD/dt)
    work = 0.0
    rows, frames, times = [], [], []
    stride = round(0.4/dx)
    take_x = np.flatnonzero(np.abs(x) < 54)
    take_y = np.flatnonzero(np.abs(y) < 56)
    window = (slice(take_y[0], take_y[-1]+1, stride),
              slice(take_x[0], take_x[-1]+1, stride))
    for time in range(0, stop+1, RECORD):
        save = main and time % (4 if grid == "c" else 20) == 0
        row, image = diagnostics(now, old, beta, x, y, dx, dt, time, work,
                                 window if save else None)
        rows.append(row)
        if save:
            frames.append(image)
            times.append(time)
        if time < stop:
            work += kernel(now, old, weights, nx, ny, chunk, dt, dx)
            if chunk % 2:
                now, old = old, now
    data = np.array(rows)
    if not np.isfinite(data).all():
        raise ArithmeticError(f"nonfinite diagnostic in {label}")
    folder = HERE/"runs"
    folder.mkdir(exist_ok=True)
    target = folder/f"{label}.npz"
    payload = {name: col for name, col in zip(COLUMNS, data.T)}
    with tempfile.NamedTemporaryFile(dir=folder, prefix=label + "-", suffix=".partial", delete=False) as f:
        np.savez_compressed(f, **payload, mode=mode, dx=dx, dt=dt, speed=speed, height=height,
                            phase_degrees=phase,
                            times=times, frames=np.asarray(frames, dtype=np.uint8),
                            frame_x=x[window[1]], frame_y=y[window[0]], amplitude_max=4.5)
        temporary = f.name
    os.replace(temporary, target)
    residual = np.max(np.abs((data[:,1]+data[:,2])/data[0,1]-1))
    return f"{label}: {monotonic()-started:.1f}s, max energy balance residual {residual:.3%}"

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("labels", nargs="*")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    jobs = available()
    labels = args.labels or list(jobs)
    for label in labels:
        if label not in jobs:
            parser.error(f"unknown run {label}")
    todo = [name for name in labels if not (HERE/"runs"/f"{name}.npz").exists()]
    if not todo:
        return
    with tempfile.TemporaryDirectory(prefix="gpt-wall-") as scratch:
        library = str(Path(scratch)/"wave.so")
        subprocess.run(["cc", "-O3", "-std=c11", "-fPIC", "-shared",
                        str(HERE/"wave.c"), "-o", library], check=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            work = [pool.submit(simulate, name, jobs[name], library) for name in todo]
            for done in as_completed(work):
                print(done.result(), flush=True)

if __name__ == "__main__":
    main()
