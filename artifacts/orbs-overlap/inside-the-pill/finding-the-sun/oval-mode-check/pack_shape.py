"""Extract the missing inertia column and two isolated snapshots from existing histories."""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
sys.path.insert(0, str(SUN))
from continue_wave import Core


def extract(grid):
    with np.load(SUN / f"capture-and-spin/core-samples-{grid}.npz") as saved:
        reference = saved["t_J_Qreal_Qimag"]
    chunks = {}
    for folder in ("runs", "gpu-runs"):
        for path in (SUN/folder).glob(f"track-{grid}-*.npz"):
            chunks[int(path.stem.split("-")[-1])] = path
    inertia = []
    cursor = 0
    for end, path in sorted(chunks.items()):
        if end > reference[-1,0]:
            break
        with np.load(path) as source:
            rows = source["rows"]
        if cursor:
            assert rows[0,0] == reference[cursor-1,0]
            rows = rows[1:]
        np.testing.assert_array_equal(rows[:,[0,2,3,4]], reference[cursor:cursor+len(rows)])
        inertia.append(rows[:,5])
        cursor += len(rows)
    assert cursor == len(reference)
    return np.concatenate(inertia)


def coarse_snapshots():
    directory = (SUN.parents[3] / "notebook/workbook/opus/2026-11-30_two-twisted"
                 / "middle/g123-b11.89-f-middle-t80000")
    samples = []
    for stamp in (40000,60000):
        with np.load(directory / f"state-{stamp}.npz") as saved:
            q, old = saved["now"], saved["old"]
            dx, dt = float(saved["dx"]), float(saved["dt"])
            x,y = [(np.arange(n)+.5-n/2)*dx for n in (q.shape[1]-2,q.shape[0]-2)]
            e, spin, re, im, inertia, _ = Core(x,y,dx,dt).read(q,old)
            samples.append([stamp, spin, re, im, inertia])
    return np.array(samples)


if __name__ == "__main__":
    np.savez_compressed(HERE / "inertia.npz", f=extract("f"), h=extract("h"),
                        coarse_snapshots=coarse_snapshots())
