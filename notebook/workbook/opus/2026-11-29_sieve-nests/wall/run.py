"""The walls, side by side (Claude Fable 5.2). Each saves runs/<name>.npz (tracks) and runs/<name>_frames.npz (the field at chosen times). Sealed in CALL.md first."""
import sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import throw as W
HERE = Path(__file__).resolve().parent
ROOMS = {   # name: (maker, arguments, room size L, cells across)
    'slope_128':      ('slope', dict(L=128, nx=320, T=1100.0, frames=(400.0, 440.0, 480.0, 520.0, 560.0, 600.0, 700.0, 800.0, 1000.0))),
    'slope_128_fine': ('slope', dict(L=128, nx=480, T=1100.0, frames=(480.0, 560.0, 700.0))),
    'slope_64':       ('slope', dict(L=64, nx=160, T=850.0, frames=(200.0, 240.0, 280.0, 340.0, 400.0, 500.0))),
    'flat_012':       ('flat', dict(v=0.12, height=20.0, T=700.0, frames=(60.0, 110.0, 140.0, 170.0, 200.0, 240.0, 300.0, 400.0, 500.0, 700.0))),
    'flat_012_fine':  ('flat', dict(v=0.12, height=20.0, T=700.0, nx=480, frames=(170.0, 240.0, 400.0))),
    'flat_006':       ('flat', dict(v=0.06, height=14.0, T=900.0, frames=(120.0, 170.0, 220.0, 270.0, 330.0, 400.0, 600.0, 900.0))),
    'flat_024':       ('flat', dict(v=0.24, height=26.0, T=500.0, frames=(60.0, 85.0, 110.0, 140.0, 180.0, 250.0, 350.0, 500.0))),
    'flat_rest':      ('flat', dict(v=0.0, height=6.0, T=1200.0, frames=(0.0, 50.0, 100.0, 150.0, 200.0, 300.0, 400.0, 600.0, 800.0, 1000.0, 1200.0))),
}

def one(name):
    kind, args = ROOMS[name]; t0 = time.time(); r = getattr(W, kind)(**args); (HERE / 'runs').mkdir(exist_ok=True)
    L = args.get('L', 128); nx = args.get('nx', 320); yc = 2.5 if kind == 'slope' else 1.8
    m = W.R.build(L, nx, yc, 0.7, kind == 'flat', 'straight'); tp = m['top']; ny = m['ny']; keep = int(min(ny, np.ceil(np.log(1 + 60.0 / L) / m['deta'])))
    fr = {k: v[:tp].reshape(ny, nx + 1)[:keep].astype(np.float32) for k, v in r.items() if k[:2] in ('q_', 'p_') and k not in ('q_end', 'p_end')}
    np.savez_compressed(HERE / 'runs' / f'{name}_frames.npz', X=(L * m['x'][:tp]).reshape(ny, nx + 1)[:keep].astype(np.float32), H=(L * (m['y'][:tp] - 1)).reshape(ny, nx + 1)[:keep].astype(np.float32), **fr)
    np.savez_compressed(HERE / 'runs' / f'{name}.npz', **{k: v for k, v in r.items() if k[:2] not in ('q_', 'p_') and k not in ('expo', 'low', 'gx', 'gy')})
    return f"{name}: {r['n']} unknowns, dt {r['dt']:.4f}, {time.time() - t0:.0f} s"

if __name__ == '__main__':
    names = sys.argv[1:] or list(ROOMS)
    with Pool(len(names)) as pool:
        for line in pool.imap_unordered(one, names): print(line, flush=True)
