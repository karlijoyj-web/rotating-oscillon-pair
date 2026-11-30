"""Does our U make a round bubble? And does our line bubble stay a line in a wide room? (Claude Fable 5.2, Nov 29, 2026)

Law: C_tt = lap C - 3.24 C + 0.30 C^3 - 0.03 C^5, flat, our whole U. No sheet here.
  round():  a lump that depends only on distance from its centre, C_tt = C_rr + C_r / r - U'(C), sponge far out.
  stripe(): a flat room W wide with soft side walls, the calm line bubble laid across it, sponges at both ends."""
import sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
H = 0.1


def force(C): C2 = C * C; return C * (-3.24 + C2 * (0.30 - 0.03 * C2))
def dens(q, p, gx2): return 0.5 * p ** 2 + 0.5 * gx2 + 1.62 * q ** 2 - 0.075 * q ** 4 + 0.005 * q ** 6


def line_core(which='core2'):
    d = np.load(HERE.parent / 'thirty' / 'bubbles.npz'); q, p = d[which]; n = len(q); x = H * (np.arange(n) - n // 2); return x, q, p


def round_lump(scale=1.0, stretch=1.0, T=3000.0, R=160.0, dt=0.04, every=5):
    """Seed: the calm line bubble's own profile, read along a radius, scaled in height and stretched in width."""
    x, q0, p0 = line_core(); n = int(R / H); r = H * (np.arange(n) + 0.5)           # cell centres, so r = 0 is never touched
    q = scale * np.interp(r / stretch, x, q0, right=0.0); p = scale * np.interp(r / stretch, x, p0, right=0.0)
    rp = r + H / 2; rm = r - H / 2; damp = np.exp(-0.5 * np.clip((r - (R - 60)) / 40, 0, 1) ** 2 * dt)
    def lap(q):
        qe = np.r_[q[0], q, 0.0]; return (rp * (qe[2:] - qe[1:-1]) - rm * (qe[1:-1] - qe[:-2])) / (r * H * H)
    def energy(q, p, rmax):
        m = r < rmax; g = np.gradient(q, H); return float(2 * np.pi * np.sum((dens(q, p, g * g) * r)[m]) * H)
    a = lap(q) + force(q); ts, c0, e15, e40 = [], [], [], []
    for s in range(int(T / dt) + 1):
        if s % every == 0: ts.append(s * dt); c0.append(1.5 * q[0] - 0.5 * q[1]); 
        if s % 250 == 0: e15.append((s * dt, energy(q, p, 15.0), energy(q, p, 40.0)))
        p += 0.5 * dt * a; q += dt * p; a = lap(q) + force(q); p += 0.5 * dt * a; p *= damp; q *= damp
    return dict(t=np.array(ts), c0=np.array(c0), E=np.array(e15), r=r, q=q.copy(), p=p.copy())


def note_of(t, c, lo, hi):
    m = (t >= lo) & (t < hi); tt = t[m]; cc = c[m]; i = np.nonzero((cc[:-1] < 0) & (cc[1:] >= 0))[0]
    if len(i) < 3: return float('nan'), float(np.abs(cc).max())
    tc = tt[i] + (-cc[i]) / (cc[i + 1] - cc[i]) * (tt[1] - tt[0]); return float(2 * np.pi * (len(tc) - 1) / (tc[-1] - tc[0])), float(np.abs(cc).max())


def stripe(W=16.0, Lx=120.0, T=600.0, dt=0.05, wobble=1e-3, every=10, h=0.2):
    """The line bubble across a room W wide. A wobble of one part in a thousand along the line; does it grow?"""
    x1, q0, p0 = line_core(); nx = int(Lx / h); ny = int(W / h); x = h * (np.arange(nx) - nx // 2); y = h * (np.arange(ny) + 0.5)
    prof = np.interp(x, x1, q0, left=0, right=0); pprof = np.interp(x, x1, p0, left=0, right=0)
    mod = 1 + wobble * np.cos(np.pi * y / W)
    q = prof[:, None] * mod[None, :]; p = pprof[:, None] * mod[None, :]
    damp = np.exp(-0.5 * np.clip((np.abs(x) - (Lx / 2 - 25)) / 20, 0, 1) ** 2 * dt)[:, None]
    def lap(q):
        out = np.empty_like(q)
        qy = np.concatenate([q[:, :1], q, q[:, -1:]], 1); qx = np.concatenate([q[:1], q, q[-1:]], 0)
        return (qx[2:] + qx[:-2] + qy[:, 2:] + qy[:, :-2] - 4 * q) / (h * h)
    a = lap(q) + force(q); ts, wob, tot, snaps = [], [], [], {}
    for s in range(int(T / dt) + 1):
        if s % every == 0:
            e = dens(q, p, np.gradient(q, h, axis=0) ** 2 + np.gradient(q, h, axis=1) ** 2); core = np.abs(x) < 20
            per_y = e[core].sum(0) * h                       # energy per unit length of line, along the line
            ts.append(s * dt); wob.append(float((per_y.max() - per_y.min()) / per_y.mean())); tot.append(float(e[core].sum() * h * h))
        if s % int(100 / dt) == 0: snaps[int(round(s * dt))] = dens(q, p, np.gradient(q, h, axis=0) ** 2 + np.gradient(q, h, axis=1) ** 2)[np.abs(x) < 20].astype(np.float32)
        p += 0.5 * dt * a; q += dt * p; a = lap(q) + force(q); p += 0.5 * dt * a; p *= damp; q *= damp
    return dict(t=np.array(ts), wobble=np.array(wob), energy=np.array(tot), snaps=snaps, W=W, h=h)


if __name__ == '__main__':
    import time
    # before the seal: the solvers only. (1) the radial solver holds energy with no sponge reached; (2) a line with NO wobble stays a line.
    x, q0, p0 = line_core(); g = np.gradient(q0, H); print('line bubble: energy per unit length', round(float(np.sum(dens(q0, p0, g * g)) * H), 3), '| peak', round(float(np.abs(q0).max()), 3), '| half-height width', round(float(H * np.sum(np.abs(q0) > 0.5 * np.abs(q0).max())), 2))
    t0 = time.time(); r = round_lump(scale=0.02, T=40.0)       # a whisper: must just spread like a quiet wave, energy constant
    print('whisper lump: energy within 40 at t = 0, 10, 20:', [round(float(v), 8) for v in r['E'][:3, 2]], f'({time.time() - t0:.0f} s)')
    t0 = time.time(); s = stripe(W=16.0, T=100.0, wobble=0.0)
    print('line with no wobble, 100 long: unevenness along the line max', float(s['wobble'].max()), '| energy near the line start, end:', round(float(s['energy'][0]), 3), round(float(s['energy'][-1]), 3), f'({time.time() - t0:.0f} s)')
