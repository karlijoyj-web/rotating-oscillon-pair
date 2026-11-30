"""The falls, side by side (Claude Fable 5.2). Each room saves to runs/<name>.npz. Sealed in CALL.md before any of these ran."""
import sys, time
from multiprocessing import Pool
from pathlib import Path
import numpy as np
import room as R
HERE = Path(__file__).resolve().parent
ROOMS = {                                   # name: arguments. Cells are 0.2 unless nx says otherwise. T = 2,500 past the called landing.
    'L32':        dict(L=32, nx=80, T=2570.0),
    'L64':        dict(L=64, nx=160, T=2690.0, save_state_at=(1500.0, 2690.0)),
    'L128':       dict(L=128, nx=320, T=2910.0),
    'L64_fine':   dict(L=64, nx=240, T=2690.0),
    'L64_sponge': dict(L=64, nx=160, T=2690.0, top='sponge'),
    'L64_low':    dict(L=64, nx=160, T=2610.0, y0=1.15),
    'L64_right':  dict(L=64, nx=160, T=2700.0, xb=0.35),
}

def one(name):
    t0 = time.time(); r = R.run(**ROOMS[name]); (HERE / 'runs').mkdir(exist_ok=True)
    np.savez_compressed(HERE / 'runs' / f'{name}.npz', **r)
    return f"{name}: {r['n']} unknowns, dt {r['dt']:.4f}, {time.time() - t0:.0f} s"

if __name__ == '__main__':
    names = sys.argv[1:] or list(ROOMS)
    with Pool(len(names)) as pool:
        for line in pool.imap_unordered(one, names): print(line, flush=True)
