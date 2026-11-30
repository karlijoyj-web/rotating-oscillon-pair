"""After scoring (Claude Fable 5.2, Nov 29, 2026): the round bubble in full 2D, where nothing holds it round.
The radial solver cannot show a ripple around the rim; the line's ripple only showed once the line had a second direction."""
import sys, json, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dot as D


def round2d(h=0.2, half=50.0, wall=30.0, T=1500.0, dt=0.05, every=10, kick=0.0):
    r = np.load(HERE / 'round_1.0_1.0.npz'); nx = int(2 * half / h); ny = int(2 * wall / h)
    x = h * (np.arange(nx) - nx / 2 + 0.5); y = h * (np.arange(ny) - ny / 2 + 0.5); X, Y = np.meshgrid(x, y, indexing='ij'); Rr = np.hypot(X, Y)
    q = np.interp(Rr, r['r'], r['q'], right=0.0); p = np.interp(Rr, r['r'], r['p'], right=0.0)
    if kick: q = q * (1 + kick * np.cos(2 * np.arctan2(Y, X)) * np.exp(-(Rr / 8) ** 2))
    damp = np.exp(-0.5 * np.clip((np.abs(x) - (half - 22)) / 18, 0, 1) ** 2 * dt)[:, None]
    def lap(q):
        qy = np.concatenate([q[:, :1], q, q[:, -1:]], 1); qx = np.concatenate([q[:1], q, q[-1:]], 0)
        return (qx[2:] + qx[:-2] + qy[:, 2:] + qy[:, :-2] - 4 * q) / (h * h)
    near = Rr < 15; wedge = np.abs(X) > np.abs(Y); a = lap(q) + D.force(q); ts, c0, En, lop, snaps = [], [], [], [], {}
    ic = (nx // 2, ny // 2)
    for s in range(int(T / dt) + 1):
        if s % every == 0:
            ts.append(s * dt); c0.append(float(q[ic[0] - 1:ic[0] + 1, ic[1] - 1:ic[1] + 1].mean()))
        if s % 500 == 0:
            e = D.dens(q, p, np.gradient(q, h, axis=0) ** 2 + np.gradient(q, h, axis=1) ** 2); En.append((s * dt, float(e[near].sum() * h * h)))
            lop.append(float(e[near & wedge].sum() / e[near & ~wedge].sum() - 1))
            if s % 10000 == 0: snaps[int(round(s * dt))] = e[np.abs(x) < 15][:, np.abs(y) < 15].astype(np.float32)
        p += 0.5 * dt * a; q += dt * p; a = lap(q) + D.force(q); p += 0.5 * dt * a; p *= damp; q *= damp
    return dict(t=np.array(ts), c0=np.array(c0), E=np.array(En), lopsided=np.array(lop), snaps=snaps)


if __name__ == '__main__':
    out = {}
    for name, kw in (('cell 0.2', dict()), ('cell 0.2, squeezed 2%', dict(kick=0.02)), ('cell 0.1', dict(h=0.1, dt=0.025, every=20, T=1000.0))):
        t0 = time.time(); r = round2d(**kw); E = r['E']; T = E[-1, 0]
        n1, s1 = D.note_of(r['t'], r['c0'], 200, T / 2); n2, s2 = D.note_of(r['t'], r['c0'], T / 2, T)
        out[name] = dict(T=float(T), E15_start=float(E[0, 1]), E15_100=float(E[E[:, 0] >= 100][0, 1]), E15_end=float(E[-1, 1]), E15_min=float(E[:, 1].min()), note_first_half=n1, note_second_half=n2, swing_second_half=s2,
                         lopsided_max=float(np.abs(r['lopsided']).max()), lopsided_end=float(r['lopsided'][-1]))
        print(name, f'({time.time() - t0:.0f} s)', json.dumps(out[name]), flush=True)
        if name == 'cell 0.2': np.savez(HERE / 'round2d.npz', t=r['t'], c0=r['c0'], E=E, lopsided=r['lopsided'], **{f'snap{k}': v for k, v in r['snaps'].items()})
    json.dump(out, open(HERE / 'posthoc.json', 'w'), indent=1)
