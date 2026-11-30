"""Round lumps and wobbled lines (Claude Fable 5.2, Nov 29, 2026). See CALL.md."""
import sys, time, json
from multiprocessing import Pool
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dot as D
JOBS = [('round', 1.0, 1.0), ('round', 1.0, 0.7), ('round', 1.2, 1.0), ('stripe', 16.0, 1e-3), ('stripe', 2.0, 1e-3)]


def one(job):
    t0 = time.time()
    if job[0] == 'round':
        r = D.round_lump(scale=job[1], stretch=job[2]); out = {}
        for lo, hi in ((300, 1000), (1000, 2000), (2000, 3000)): out[f'note_{lo}_{hi}'], out[f'swing_{lo}_{hi}'] = D.note_of(r['t'], r['c0'], lo, hi)
        E = r['E']; out['E15'] = {int(t): float(e) for t, e, _ in E[::30]}; out['E15_300'] = float(E[E[:, 0] == 300][0, 1]); out['E15_3000'] = float(E[-1, 1]); out['E40_3000'] = float(E[-1, 2])
        np.savez(HERE / f'round_{job[1]}_{job[2]}.npz', t=r['t'], c0=r['c0'], E=E, r=r['r'], q=r['q'], p=r['p'])
    else:
        s = D.stripe(W=job[1], wobble=job[2], T=1500.0); w = s['wobble']; t = s['t']
        out = dict(start=float(w[0]), max=float(w.max()), first_past_half=(float(t[np.argmax(w > 0.5)]) if w.max() > 0.5 else None),
                   at={int(a): float(w[np.argmin(np.abs(t - a))]) for a in (0, 100, 200, 300, 400, 600, 800, 1000, 1200, 1500)},
                   energy={int(a): float(s['energy'][np.argmin(np.abs(t - a))]) for a in (0, 300, 600, 1000, 1500)})
        np.savez(HERE / f'stripe_{job[1]}.npz', t=t, wobble=w, energy=s['energy'], **{f'snap{k}': v for k, v in s['snaps'].items()})
    return job, out, time.time() - t0


if __name__ == '__main__':
    res = {}
    with Pool(5) as p:
        for job, out, s in p.imap_unordered(one, JOBS): res[' '.join(map(str, job))] = out; print(job, f'{s:.0f} s', json.dumps(out), flush=True)
    json.dump(res, open(HERE / 'score.json', 'w'), indent=1)
