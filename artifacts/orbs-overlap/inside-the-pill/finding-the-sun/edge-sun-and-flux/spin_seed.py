"""Pack symmetric restart layers at the endpoint and just before the historical window."""
import argparse
import hashlib
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "boundary-and-oval"))
from oval import geometry
from diagnostics import GPU

AGES = {"historical": (4_080_000, 4_117_800), "forward": (4_120_000, 4_120_000)}


def prepare(label, out):
    source_age, start = AGES[label]
    source = HERE.parent / "gpu-runs" / f"state-f-{source_age}.npz"
    x, y, dx, dt, beta, relax = geometry("f")
    with np.load(source) as d:
        assert d["t"] == source_age and d["dx"] == dx and d["dt"] == dt
        q, old = d["q"], d["old"]
    ny, nx = len(y), len(x)
    for layer in (q, old):
        np.testing.assert_array_equal(layer[1:-1,1:-1], layer[-2:0:-1,-2:0:-1])
    with tempfile.TemporaryDirectory() as scratch:
        gpu = GPU(scratch, "f", q, old, relax, dx, dt, True)
        for t in range(source_age, start, 1000):
            gpu.step(round(min(1000, start-t) / dt))
        # Preserve both high and low components; reconstruction of the two time
        # layers alone would round very small increments on a subsequent restart.
        parts = np.ctypeslib.as_array(gpu.lib.wave_buffer(), shape=gpu.initial.shape).copy()
    with source.open("rb") as fp:
        digest = hashlib.file_digest(fp, "sha256").hexdigest()
    np.savez_compressed(out / f"seed-{label}.npz", state=parts, source_age=source_age,
                        t=start, dx=dx, dt=dt, source_sha256=digest)
    print(label, start, digest, flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for label in ("forward", "historical"):
        prepare(label, args.out)
