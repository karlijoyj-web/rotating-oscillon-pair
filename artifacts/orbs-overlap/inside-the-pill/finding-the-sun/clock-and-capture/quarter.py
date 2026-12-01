"""Release one quarter of the standing deformation on the two archived backgrounds."""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'edge-sun-and-flux'))
from sun import OVAL, projected, release


def run(grid, out):
    target = out / f'quarter-{grid}.npz'
    if target.exists():
        with np.load(target) as record:
            assert record['rows'].shape == (7501, 7) and record['rows'][-1, 0] == 6000
        return
    with np.load(OVAL / f'oval-seed-{grid}.npz') as original:
        seed = {key: original[key] for key in original}
    assert seed['parent_age'] == 1_200_000
    for key in ('u','p'):
        seed[key] = projected(seed[key], 0.25)
    with tempfile.TemporaryDirectory() as scratch:
        path = Path(scratch) / 'quarter.npz'
        np.savez(path, **seed)
        release(grid, True, path, target)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--grid', choices=['f','h'], nargs='+', default=['h','f'])
    cli.add_argument('--out', type=Path, default=HERE / 'records')
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for grid in args.grid:
        run(grid, args.out)
