"""Recover the signed long-watch field. Run with the repository's scientific Python."""
import argparse
import ctypes
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
original_path = sys.path.copy()
try:
    sys.path.insert(0, str(HERE.parent / "the-ripple-rings"))
    import record
finally:
    sys.path[:] = original_path

collide = record.collide
RADII = np.array([0., .5, 1., 2., 3., 4., 6., 8., 12., 16., 24.])
N_ANGLE = 128
LATE = 79760


def kernels(tmp):
    lib = str(Path(tmp) / "replay.so")
    omp = Path("/opt/homebrew/opt/libomp")
    cmd = ["cc", "-O3", "-std=c11", "-shared", "-fPIC", "-Xpreprocessor", "-fopenmp",
           "-I" + str(omp / "include"), "-L" + str(omp / "lib"), "-lomp",
           str(HERE / "replay.c"), str(collide.WALL / "wave.c"),
           str(record.HERE / "observe.c"), "-o", lib]
    subprocess.run(cmd, check=True)
    forward = ctypes.CDLL(lib).replay
    forward.argtypes = [collide.wave.POINTER] * 3 + [ctypes.c_int] * 3 + [
        ctypes.c_double, ctypes.c_double, ctypes.c_int]
    forward.restype = None
    return lib, forward


def run(grid, stop, threads):
    cfg = collide.glancing_launch("g123-b11.89-" + grid)
    x, y, dx, dt, beta, relax, now, old = collide.initial_state(cfg)
    cells = round(collide.BLOCK / dx)
    nx, ny = len(x), len(y)
    record.RADII, record.N_ANGLE = RADII, N_ANGLE
    started = monotonic()
    diag, _ = collide.measure(now, old, beta, x, y, dx, dt, cells)
    e0 = diag[0]
    with tempfile.TemporaryDirectory() as tmp:
        lib, forward = kernels(tmp)
        serial = collide.step_function(lib)
        sample = record.observer(lib, x, y, dx, dt)
        test_q, test_old = now.copy(), old.copy()
        ref_q, ref_old = now.copy(), old.copy()
        serial(ref_q, ref_old, relax, nx, ny, 40, dt, dx)
        forward(test_q, test_old, relax, nx, ny, 40, dt, dx, threads)
        diff = max(np.max(abs(a[1:-1, 1:-1] - b[1:-1, 1:-1]))
                   for a, b in ((test_q, ref_q), (test_old, ref_old)))
        print("Serial cross-check, 40 steps:", diff, flush=True)
        if diff > 2.e-13:
            raise ArithmeticError("Row update disagrees with the original solver")
        del test_q, test_old, ref_q, ref_old

        checkpoint = HERE / f"state-{grid}.npz"
        clocks = HERE / f"clocks-{grid}.npz"
        t = 0
        if checkpoint.exists():
            with np.load(checkpoint) as data:
                t = int(data["t"])
                if t > stop:
                    raise ValueError("Existing state is beyond requested stop")
                if t == stop and t >= LATE and clocks.exists():
                    with np.load(clocks) as previous_clocks:
                        recorded = previous_clocks["t"]
                        if len(recorded) == round((stop-LATE)/.2)+1 and recorded[0] == LATE and recorded[-1] == stop:
                            print("Complete state and signed recording already present", flush=True)
                            return
                if t == stop and t < LATE:
                    print("Complete state already present", flush=True)
                    return
                if t >= LATE:
                    # A separately requested shorter run or interrupted old
                    # revision may have a state but only part of the dense window.
                    t = 0
                else:
                    now, old = data["q"], data["old"]
            print("Starting at", t, flush=True)
        step_number = round(t / dt)
        final_step = round(stop / dt)
        start_dense = round(LATE / dt)
        dense_step = round(.2 / dt)
        if not np.isclose(dense_step * dt, .2):
            raise ValueError("dense cadence is off the grid")
        check_times = {1000, 2400, 10000, 20000, 40000, 60000, 70000, 80000}
        records, times = [], []
        while step_number <= final_step:
            t = step_number * dt
            if t in check_times:
                values, blocks = collide.measure(now, old, beta, x, y, dx, dt, cells)
                np.savez(HERE / f"map-{grid}-{int(t)}.npz", t=t, energy=values[0],
                         angular=values[5], pixels=np.rint(65535*np.sqrt(blocks/e0)).astype("uint16"))
            if step_number >= start_dense:
                records.append(sample(now, old)[:, :, [0, 2]].copy())
                times.append(t)
            if step_number == final_step and records:
                staging = clocks.with_suffix(".partial.npz")
                np.savez_compressed(staging, radii=RADII, t=times, qp=np.asarray(records, dtype=np.float32))
                os.replace(staging, clocks)
            if step_number == final_step or (0 < step_number < start_dense and step_number % round(10000/dt) == 0):
                staging = checkpoint.with_suffix(".partial.npz")
                np.savez(staging, t=t, q=now, old=old, dx=dx, dt=dt)
                os.replace(staging, checkpoint)
            if step_number == final_step:
                break
            if step_number < start_dense:
                # Stop at a multiple of 200 or the beginning of the dense recording.
                chunk = round(200/dt)
                following = min((step_number//chunk+1)*chunk, start_dense, final_step)
            else:
                following = min(step_number + dense_step, final_step)
            steps = following - step_number
            forward(now, old, relax, nx, ny, steps, dt, dx, threads)
            if steps % 2:
                now, old = old, now
            step_number = following
            if step_number % round(2000/dt) == 0 or step_number == start_dense:
                print(f"t={step_number*dt:g}  {monotonic()-started:.1f} s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", choices=("f", "h"), default="f")
    parser.add_argument("--stop", type=int, default=80000)
    parser.add_argument("--threads", type=int, default=5)
    args = parser.parse_args()
    run(args.grid, args.stop, args.threads)
