"""Read energy and angular moments from the full-plane solver's two time levels."""
import ctypes
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
sys.path.insert(0, str(SUN))
from accelerated import GPU
from continue_wave import Core, atomic_npz
from replay import collide, kernels


class Diagnostics:
    def __init__(self, scratch, gpu):
        if gpu.half:
            raise ValueError("These measurements require a full-plane evolution")
        target = Path(scratch) / "control_measures.dylib"
        subprocess.run(["cc", "-O3", "-std=c11", "-dynamiclib", str(HERE/"measure.c"),
                        "-o", str(target)], check=True)
        self.lib = ctypes.CDLL(str(target))
        self.gpu = gpu
        pointer = ctypes.POINTER(ctypes.c_float)
        single = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
        double = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        common = [pointer, single, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double]
        self.lib.box_map.argtypes = common + [ctypes.c_int, double, double]
        self.lib.core_moments.argtypes = common + [double]
        self.lib.box_map.restype = self.lib.core_moments.restype = None
        self.geometry = (gpu.beta, gpu.nx, gpu.ny, gpu.dx, gpu.dt)

    def core(self):
        values = np.empty(6)
        self.lib.core_moments(self.gpu.lib.wave_buffer(), *self.geometry, values)
        return values

    def box(self, block):
        if self.gpu.nx % block or self.gpu.ny % block:
            raise ValueError("Energy blocks must tile the recorded grid")
        image = np.empty((self.gpu.ny//block, self.gpu.nx//block))
        sums = np.empty(4)
        self.lib.box_map(self.gpu.lib.wave_buffer(), *self.geometry, block, image, sums)
        np.testing.assert_allclose(image.sum(), sums[0], rtol=2e-10)
        return sums, image


def native_check(scratch, gpu, now, old, relax):
    _, advance = kernels(scratch)
    a, b = now.copy(), old.copy()
    advance(a, b, relax, gpu.nx, gpu.ny, 120, gpu.dt, gpu.dx, 2)
    gpu.step(120)
    # Compare every cell in strips to bound temporary memory on the doubled grid.
    error = 0.
    for first in range(0, gpu.ny, 128):
        iy = np.arange(first, min(gpu.ny, first+128))
        ca, cb = gpu.read(iy, np.arange(gpu.nx))
        for actual, expected in ((ca,a),(cb,b)):
            error = max(error, abs(actual[1:-1,1:-1]-expected[iy+1,1:-1]).max())
    if error > 2e-5:
        raise ArithmeticError(f"120-step native comparison failed: {error}")
    gpu.reset()
    return float(error)
