"""Score the falls against CALL.md (Claude Fable 5.2). Reads runs/*.npz, writes score.json."""
import json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
CALLED = {'L32': 70, 'L64': 187, 'L128': 413, 'L64_fine': 187, 'L64_sponge': 187, 'L64_low': 113, 'L64_right': 203}


def read(name):
    d = np.load(HERE / 'runs' / f'{name}.npz'); L = float(d['L']); t = d['t']; bx, by = d['bx'], d['by']
    h = L * (np.hypot(bx, by) - 1); E0 = float(d['E12'][0]); out = dict(L=L, E0=E0, n=int(d['n']), dt=float(d['dt']))
    i = np.nonzero(h < 6)[0]
    if len(i) == 0: out['lands'] = None; return out, d, h
    il = int(i[0]); tl = float(t[il]); out['lands'] = tl; out['called'] = CALLED[name]; out['lands_over_called'] = tl / CALLED[name]
    out['E12_before_landing_min_max'] = [float(d['E12'][:il + 1].min() / E0), float(d['E12'][:il + 1].max() / E0)]
    k80 = int(round(80 / (t[1] - t[0]))); E20 = d['E20']; drop = (E20[il:-k80] - E20[il + k80:]) / E0
    out['worst_80_loss'] = float(drop.max()) if len(drop) else None; out['worst_80_at'] = float(t[il + int(np.argmax(drop))]) if len(drop) else None
    out['highest_after_landing'] = float(h[il:].max()); out['highest_after_at'] = float(t[il + int(np.argmax(h[il:]))])
    j = int(np.argmin(np.abs(t - (tl + 2000)))); out['E20_at_2000_after'] = float(E20[j] / E0); out['E12_at_2000_after'] = float(d['E12'][j] / E0)
    out['E20_end'] = float(E20[-1] / E0); out['room_end'] = float(d['Etot'][-1] / E0); out['sponge_took'] = float(d['lost'][-1] / E0)
    last = t > t[-1] - 1000; out['mean_x_last_1000'] = float(bx[last].mean()); out['x_range_last_1000'] = [float(bx[last].min()), float(bx[last].max())]
    out['x_at_landing'] = float(bx[il]); out['x_end'] = float(bx[-1]); out['height_last_1000'] = [float(h[last].min()), float(h[last].max())]
    qc = d['qc'][last]; tt = t[last]; z = np.nonzero((qc[:-1] < 0) & (qc[1:] >= 0))[0]
    if len(z) > 3:
        tc = tt[z] + (-qc[z]) / (qc[z + 1] - qc[z]) * (tt[1] - tt[0]); out['note_last_1000'] = float(2 * np.pi * (len(tc) - 1) / (tc[-1] - tc[0]))
    out['swing_last_1000'] = float(d['amp'][last].max()); out['swing_first_100'] = float(d['amp'][t < 100].max())
    # speed at landing, against the local sound speed
    w = (t > tl - 15) & (t < tl + 1); p = np.polyfit(t[w], L * by[w], 1); out['speed_at_landing_over_c'] = float(-p[0] / by[il])
    return out, d, h


if __name__ == '__main__':
    S = {}
    for name in CALLED:
        if not (HERE / 'runs' / f'{name}.npz').exists(): continue
        S[name], d, h = read(name); s = S[name]
        if s['lands'] is None: print(name, 'never lands'); continue
        print(f"{name}: lands {s['lands']:.1f} (called {s['called']}, x{s['lands_over_called']:.3f}) at {s['speed_at_landing_over_c']:.3f} c | whole before {s['E12_before_landing_min_max'][0]:.4f}-{s['E12_before_landing_min_max'][1]:.4f}"
              f" | worst 80: {100 * s['worst_80_loss']:.1f}% at {s['worst_80_at']:.0f} | highest after {s['highest_after_landing']:.1f} at {s['highest_after_at']:.0f} | E20 at +2000 {s['E20_at_2000_after']:.3f}, end {s['E20_end']:.3f}, room {s['room_end']:.3f}, sponge {s['sponge_took']:.3f}"
              f" | x: landing {s['x_at_landing']:.3f}, last 1000 mean {s['mean_x_last_1000']:.3f} range {s['x_range_last_1000'][0]:.3f}-{s['x_range_last_1000'][1]:.3f}, height {s['height_last_1000'][0]:.1f}-{s['height_last_1000'][1]:.1f} | note {s.get('note_last_1000', float('nan')):.4f} swing {s['swing_last_1000']:.2f}")
    json.dump(S, open(HERE / 'score.json', 'w'), indent=1)
