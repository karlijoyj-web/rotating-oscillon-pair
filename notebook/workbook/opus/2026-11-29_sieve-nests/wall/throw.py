"""A round bubble and a straight wall (Claude Fable 5.2, Nov 30, 2026). The solver is ../fall/room.py; this file only makes the rooms.

  slope():  ../fall/'s room with one thing changed: the floor is level (height 1) instead of the modular arc. Same slope in the water.
  flat():   flat water (c = 1 everywhere), a level zero-stress wall, a sponge across the top. The bubble is thrown at the wall at speed v,
            or set down at rest near it. Thrown = the calm round bubble seen from a frame moving at v (each part of it at its own moment of
            its breath, squeezed along the throw), built from ../round/'s bubble followed through ten time units in the radial solver."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'fall'))
import room as R
H = 0.1; TMID = 5.0


def breath_table():
    d = np.load(HERE.parent / 'round' / 'round_1.0_1.0.npz'); r = d['r']; m = r < 60; r = r[m]; q = d['q'][m].copy(); p = d['p'][m].copy(); rp = r + H / 2; rm = r - H / 2; dt = 0.02
    def lap(q): qe = np.r_[q[0], q, 0.0]; return (rp * (qe[2:] - qe[1:-1]) - rm * (qe[1:-1] - qe[:-2])) / (r * H * H)
    a = lap(q) + R.force(q); n = int(round(2 * TMID / dt)); keep = r < 30; Q = np.empty((n + 1, keep.sum())); P = np.empty_like(Q)
    for s in range(n + 1):
        Q[s] = q[keep]; P[s] = p[keep]
        p += 0.5 * dt * a; q += dt * p; a = lap(q) + R.force(q); p += 0.5 * dt * a
    return dt * np.arange(n + 1), r[keep], Q, P


def thrown(L, xb, height, v):
    """kick for room.run: the bubble with its centre `height` above the wall, moving toward the wall at speed v (flat water)."""
    tt, r, Q, P = breath_table(); dQ = np.gradient(Q, r, axis=1); g = 1 / np.sqrt(1 - v * v)
    fq, fp, fd = (RegularGridInterpolator((tt, r), A, bounds_error=False, fill_value=0.0) for A in (Q, P, dQ))
    def kick(m, q, p):
        X = L * (m['x'] - xb); Yp = L * (m['y'] - 1) - height; yy = g * Yp; Rr = np.hypot(X, yy); tau = np.clip(TMID + g * v * Yp, tt[0], tt[-1]); pts = np.stack([tau, Rr], 1)
        q = fq(pts); p = g * fp(pts) + fd(pts) * g * v * yy / np.maximum(Rr, 1e-9); q[m['top']:] = 0; p[m['top']:] = 0
        return q, p
    return kick


def h_of(x, y, L): return L * (y - 1)
def watch(xb):
    return dict(left=lambda x, y, L: (x < xb) & (h_of(x, y, L) < 16), right=lambda x, y, L: (x >= xb) & (h_of(x, y, L) < 16),
                mid=lambda x, y, L: (np.abs(L * (x - xb)) < 6) & (h_of(x, y, L) < 16))


def slope(L=128, nx=320, T=1100.0, y0=1.3, xb=0.25, frames=()):
    return R.run(L=L, nx=nx, y0=y0, xb=xb, T=T, floor='straight', watch=watch(xb), save_state_at=frames)


def flat(L=128, nx=320, T=700.0, height=20.0, v=0.12, xb=0.25, frames=(), yc=1.8):
    return R.run(L=L, nx=nx, y0=1 + height / L, xb=xb, T=T, yc=yc, top='sponge', sponge_depth=0.12, flat=True, floor='straight', seed=False, kick=thrown(L, xb, height, v), watch=watch(xb), save_state_at=frames)


if __name__ == '__main__':
    import time
    # Before the seal, nowhere near a wall: a thrown bubble must fly at the speed it was thrown, whole.
    for v in (0.12, 0.24):
        t0 = time.time(); r = flat(T=60.0, height=45.0, v=v); t = r['t']; Y = 128 * (r['by'] - 1); p = np.polyfit(t[t > 5], Y[t > 5], 1)
        print(f"thrown at {v}: flies at {-p[0]:.4f} | height {Y[0]:.2f} -> {Y[-1]:.2f} | energy within 12: {r['E12'][0]:.2f} -> {r['E12'][-1]:.2f} (at rest it is 546.2; moving it should be {546.2 / np.sqrt(1 - v * v):.2f}) | swing {r['amp'].max():.3f} | {time.time() - t0:.0f} s", flush=True)
    t0 = time.time(); r = R.run(L=32, nx=80, T=300.0); old = np.load(HERE.parent / 'fall' / 'runs' / 'L32.npz'); k = len(r['t'])
    print('room.py after the two additions, against the scored L32 run, first 300: worst gap in E12', float(np.abs(r['E12'] - old['E12'][:k]).max()))
