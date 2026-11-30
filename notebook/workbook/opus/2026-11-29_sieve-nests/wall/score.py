"""Score the walls against CALL.md (Claude Fable 5.2). Reads runs/*.npz, writes score.json."""
import json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
NAMES = ('slope_128', 'slope_128_fine', 'slope_64', 'flat_012', 'flat_012_fine', 'flat_006', 'flat_024', 'flat_rest')
CALLED = {'slope_128': 428, 'slope_128_fine': 428, 'slope_64': 192}


def read(name):
    d = np.load(HERE / 'runs' / f'{name}.npz'); L = float(d['L']); t = d['t']; h = L * (d['by'] - 1); E0 = float(d['E12'][0]); dt = t[1] - t[0]
    le, ri, mid = d['in_left'] / E0, d['in_right'] / E0, d['in_mid'] / E0; out = dict(L=L, E0=E0, n=int(d['n']))
    i = np.nonzero(h < 6)[0]
    if len(i) == 0: out['touches'] = None; return out
    it = int(i[0]); tt = float(t[it]); out['touches'] = tt
    if name in CALLED: out['called'] = CALLED[name]; out['touches_over_called'] = tt / CALLED[name]
    w = (t > tt - 15) & (t < tt + 1)
    if w.sum() > 5: out['speed_at_touch'] = float(-np.polyfit(t[w], h[w], 1)[0])
    ok = (le >= 0.30) & (ri >= 0.30) & (mid < 0.10) & (t >= tt) & (t <= tt + 400); n100 = int(round(100 / dt)); run = 0; first = None
    for k in np.nonzero(t >= tt)[0]:
        run = run + 1 if (le[k] >= 0.30 and ri[k] >= 0.30 and mid[k] < 0.10) else 0
        if run == 1: start = k
        if run >= n100 and t[start] <= tt + 400: first = start; break
    out['divides'] = first is not None
    if first is not None:
        td = float(t[first]); out['divided_at'] = td; w = (t >= td) & (t <= td + 100); out['left_share'] = float(le[w].mean()); out['right_share'] = float(ri[w].mean()); out['mid_share'] = float(mid[w].mean())
        out['halves_differ_by'] = float(abs(le[w].mean() - ri[w].mean()) / (0.5 * (le[w].mean() + ri[w].mean())))
        out['right_speed'] = float(np.polyfit(t[w], d['cx_right'][w], 1)[0]); out['left_speed'] = float(-np.polyfit(t[w], d['cx_left'][w], 1)[0])
    for T in (100, 200, 300, 400):
        k = int(np.argmin(np.abs(t - (tt + T))))
        if t[-1] >= tt + T: out[f'at_{T}_after'] = dict(left=float(le[k]), right=float(ri[k]), mid=float(mid[k]), room=float(d['Etot'][k] / E0), sponge=float(d['lost'][k] / E0))
    out['end'] = dict(t=float(t[-1]), left=float(le[-1]), right=float(ri[-1]), mid=float(mid[-1]), room=float(d['Etot'][-1] / E0), sponge=float(d['lost'][-1] / E0), highest_after_touch=float(h[it:].max()))
    out['largest_mid_after_touch'] = float(mid[it:].max()); out['swing_max'] = float(d['amp'].max())
    return out


if __name__ == '__main__':
    S = {}
    for name in NAMES:
        if not (HERE / 'runs' / f'{name}.npz').exists(): continue
        s = S[name] = read(name)
        if s['touches'] is None: print(name, 'never touches'); continue
        line = f"{name}: touches {s['touches']:.1f}" + (f" (called {s['called']}, x{s['touches_over_called']:.3f})" if 'called' in s else '') + f" at {s.get('speed_at_touch', float('nan')):.3f} | divides: {s['divides']}"
        if s['divides']: line += f" at {s['divided_at']:.0f}: left {s['left_share']:.3f} right {s['right_share']:.3f} mid {s['mid_share']:.3f}, differ {100 * s['halves_differ_by']:.2f}% | speeds {s['left_speed']:.3f} {s['right_speed']:.3f}"
        for T in (100, 200, 300, 400):
            if f'at_{T}_after' in s: a = s[f'at_{T}_after']; line += f"\n     +{T}: left {a['left']:.3f} right {a['right']:.3f} mid {a['mid']:.3f} room {a['room']:.3f} sponge {a['sponge']:.3f}"
        e = s['end']; line += f"\n     end {e['t']:.0f}: left {e['left']:.3f} right {e['right']:.3f} mid {e['mid']:.3f} room {e['room']:.3f} sponge {e['sponge']:.3f} | highest after touch {e['highest_after_touch']:.1f} | swing max {s['swing_max']:.2f}"
        print(line)
    json.dump(S, open(HERE / 'score.json', 'w'), indent=1)
