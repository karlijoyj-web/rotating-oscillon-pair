"""Resolve energy, angular momentum and the orientation of the native inner rings."""
import argparse
import tempfile

import numpy as np
from scipy.ndimage import map_coordinates

from replay import HERE, collide, kernels

RADII = np.arange(.5, 16.01, .25)
DISKS = np.array([.5, 1., 2., 3., 4., 6., 8., 12., 16., 20.])
ANGLE = 2*np.pi*np.arange(256)/256
HARMONICS = np.array([0, 1, 2, 3, 4, 6, 8])


def local_fields(block, prev, dx, dt):
    q = block[1:-1, 1:-1]
    left, right = block[1:-1, :-2], block[1:-1, 2:]
    up, down = block[2:, 1:-1], block[:-2, 1:-1]
    lap = (left + right + up + down - 4*q)/dx**2
    p = (q-prev)/dt + .5*dt*(lap + collide.wave.throw.R.force(q))
    bonds = ((left-q)**2 + (right-q)**2 + (up-q)**2 + (down-q)**2) / (4*dx**2)
    density = .5*p*p + collide.wave.throw.R.U(q) + bonds
    return q, p, density, (right-left)/(2*dx), (up-down)/(2*dx)


def read(grid, age, threads):
    cfg = collide.glancing_launch("g123-b11.89-" + grid)
    x, y, dx, dt, _, relax, _, _ = collide.initial_state(cfg)
    with np.load(HERE / f"state-{grid}.npz") as d:
        if float(d["t"]) != age:
            raise ValueError("Checkpoint is at a different age")
        now, old = d["q"], d["old"]
    ix, iy = [np.flatnonzero(np.abs(k) < 21) for k in (x, y)]
    xx, yy = np.meshgrid(x[ix], y[iy])
    radius = np.hypot(xx, yy)
    shell = np.searchsorted(DISKS, radius).ravel()
    bar_weight = (xx + 1j*yy)**2 * (radius <= 16)
    window = np.s_[iy[0]:iy[-1]+3, ix[0]:ix[-1]+3]
    interior = np.s_[iy[0]+1:iy[-1]+2, ix[0]+1:ix[-1]+2]
    reach_x = RADII[:, None]*np.cos(ANGLE)
    reach_y = RADII[:, None]*np.sin(ANGLE)

    def coords(u, v):
        return np.array([(v-yy[0, 0])/dx, (u-xx[0, 0])/dx])

    polar = coords(reach_x, reach_y)
    # Resample a Cartesian energy image with a known extra 30-degree twist.
    # The twist is flat on the innermost and outer control rings.
    ramp = np.clip((radius-.75)/3., 0, 1)
    angle = np.deg2rad(30)*ramp*ramp*(3-2*ramp)
    twisted = coords(xx*np.cos(angle)+yy*np.sin(angle), yy*np.cos(angle)-xx*np.sin(angle))

    def spectrum(density, order):
        ring = map_coordinates(density, polar, order=order, mode="nearest")
        return np.fft.rfft(ring, axis=1)[:, HARMONICS] / len(ANGLE)

    def disks(field):
        sums = np.bincount(shell, weights=field.ravel(), minlength=len(DISKS)+1)
        return np.cumsum(sums[:-1])*dx**2

    times = np.arange(1101)*.2
    steps = round(.2/dt)
    assert np.isclose(steps*dt, .2)
    harmonics, moment, e_disk, j_disk, center, controls, control_i = [], [], [], [], [], [], []
    with tempfile.TemporaryDirectory() as tmp:
        _, forward = kernels(tmp)
        for i, elapsed in enumerate(times):
            q, p, energy, gx, gy = local_fields(now[window], old[interior], dx, dt)
            z = (energy*bar_weight).sum()
            harmonics.append(spectrum(energy, 3))
            moment.append(z)
            e_disk.append(disks(energy))
            j_disk.append(disks(-p*(xx*gy-yy*gx)))
            mid = np.s_[len(iy)//2-1:len(iy)//2+1, len(ix)//2-1:len(ix)//2+1]
            center.append([q[mid].mean(), p[mid].mean(), energy[mid].mean()])
            if i % 50 == 0:
                synthetic = map_coordinates(energy, twisted, order=3, mode="nearest")
                controls.append([spectrum(energy, 1), spectrum(synthetic, 3)])
                control_i.append(i)
            if i + 1 < len(times):
                forward(now, old, relax, len(x), len(y), steps, dt, dx, threads)
                if steps % 2:
                    now, old = old, now
    np.savez_compressed(HERE / f"structure-{grid}-{age}.npz", age=age, t=times, radii=RADII,
                        modes=HARMONICS, coeff=harmonics, moment=moment, disks=DISKS,
                        disk_area=disks(np.ones_like(xx)), energy=e_disk, angular=j_disk,
                        center=center, control_i=control_i, controls=controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f", "h"))
    parser.add_argument("--age", type=int, default=80000)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    read(args.grid, args.age, args.threads)
