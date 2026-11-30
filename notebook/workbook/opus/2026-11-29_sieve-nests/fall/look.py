"""After scoring: the L = 64 room again, the same run to the last digit, keeping the whole field at chosen times (Claude Fable 5.2)."""
import sys
from pathlib import Path
import numpy as np
import room as R
HERE = Path(__file__).resolve().parent
TIMES = (0.0, 150.0, 205.0, 225.0, 245.0, 255.0, 265.0, 275.0, 285.0, 305.0, 330.0, 360.0, 400.0, 450.0, 500.0, 600.0, 800.0, 1000.0, 1200.0, 1500.0, 2000.0, 2690.0)
if __name__ == '__main__':
    name = sys.argv[1] if len(sys.argv) > 1 else 'L64'
    args = dict(L64=dict(L=64, nx=160), L64_fine=dict(L=64, nx=240), L128=dict(L=128, nx=320), L32=dict(L=32, nx=80))[name]
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 2690.0
    h = lambda x, y, L: L * (np.hypot(x, y) - 1)
    WATCH = dict(left=lambda x, y, L: (L * x < 10) & (h(x, y, L) < 16), right=lambda x, y, L: (L * (0.5 - x) < 10) & (L * (y - 0.866) < 26),
                 between=lambda x, y, L: (L * x >= 10) & (L * (0.5 - x) >= 10) & (h(x, y, L) < 8))
    top = sys.argv[3] if len(sys.argv) > 3 else 'mirror'; tag = '' if top == 'mirror' else '_' + top
    r = R.run(T=T, top=top, save_state_at=tuple(t for t in TIMES if t <= T), watch=WATCH, **args)
    m = R.build(args['L'], args['nx'], 2.5, 0.7); tp = m['top']; ny, nx = m['ny'], m['nx']
    keep = {k: v for k, v in r.items() if k[:2] in ('q_', 'p_') and k not in ('q_end', 'p_end')}
    out = {k: v[:tp].reshape(ny, nx + 1).astype(np.float32) for k, v in keep.items()}
    np.savez_compressed(HERE / 'runs' / f'{name}{tag}_frames.npz', Etot=r['Etot'], lost=r['lost'], bx=r['bx'], by=r['by'], amp=r['amp'], **{k: v for k, v in r.items() if k.startswith('in_')}, X=(args['L'] * m['x'][:tp]).reshape(ny, nx + 1).astype(np.float32), Y=(args['L'] * m['y'][:tp]).reshape(ny, nx + 1).astype(np.float32), E12=r['E12'], t=r['t'], **out)
    old = np.load(HERE / 'runs' / f'{name}{tag}.npz')
    if len(old['t']) == len(r['t']): print('same run as scored: worst gap in E12', float(np.abs(old['E12'] - r['E12']).max()))
