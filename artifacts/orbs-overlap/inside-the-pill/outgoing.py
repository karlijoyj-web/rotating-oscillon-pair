"""Read the unforced field to check C5 in Claude Fable 5.2's MIDDLE_CALL.md."""
import argparse
import tempfile

import numpy as np

from replay import HERE, collide, kernels, record

RADII = np.array([24., 28., 32., 36., 40., 44., 48.])
M_LAST = 24


def run(grid, age, threads):
    cfg = collide.glancing_launch("g123-b11.89-" + grid)
    x, y, dx, dt, _, relax, _, _ = collide.initial_state(cfg)
    with np.load(HERE / f"state-{grid}.npz") as d:
        if int(d["t"]) != age:
            raise ValueError("Require the specified checkpoint")
        q, old = d["q"], d["old"]
    record.RADII, record.N_ANGLE = RADII, 256
    times = np.arange(4201)*.2
    steps = round(.2/dt)
    assert np.isclose(steps * dt, .2)
    coeff = np.empty((len(times), len(RADII), 4, M_LAST+1), dtype=np.complex64)
    flux = np.empty((len(times), len(RADII), 2))
    mid = np.s_[len(y)//2:len(y)//2+2, len(x)//2:len(x)//2+2]
    core = np.empty(len(times))
    with tempfile.TemporaryDirectory() as tmp:
        lib, forward = kernels(tmp)
        sample = record.observer(lib, x, y, dx, dt)
        for i in range(len(times)):
            values = sample(q, old)[:, :, :4]
            u, dr, p, da = values.transpose(2, 0, 1)
            flux[i] = 2*np.pi*RADII[:, None]*np.stack([
                (dr*da).mean(axis=1), -(p*dr).mean(axis=1)], axis=-1)
            coeff[i] = (np.fft.rfft(values, axis=1)[:, :M_LAST+1, :]/record.N_ANGLE).transpose(0, 2, 1)
            core[i] = q[mid].mean()
            if i+1 < len(times):
                forward(q, old, relax, len(x), len(y), steps, dt, dx, threads)
                if steps % 2:
                    q, old = old, q
    np.savez_compressed(HERE / f"outgoing-{grid}-{age}.npz", t=times, core=core, radii=RADII,
                        flux=flux, coeff=coeff, age=age, m_max=M_LAST)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f", "h"))
    parser.add_argument("--age", type=int, default=80000)
    parser.add_argument("--threads", type=int, default=3)
    args = parser.parse_args()
    run(args.grid, args.age, args.threads)
