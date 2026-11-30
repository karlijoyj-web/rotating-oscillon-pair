"""Use the cache-blocked native update after an exact interior comparison."""
import argparse
import ctypes
from pathlib import Path
import subprocess
import sys
import time
import numpy as np
sys.dont_write_bytecode=True
from continue_wave import HERE,run
from replay import kernels


def make(tmp,q0,p0,relax,dx,dt,threads):
    omp=Path("/opt/homebrew/opt/libomp")
    lib=Path(tmp)/"tiled.so"
    subprocess.run(["cc","-O3","-std=c11","-fPIC","-shared","-Xpreprocessor","-fopenmp",
                    "-I"+str(omp/"include"),"-L"+str(omp/"lib"),"-lomp",str(HERE/"tiled.c"),"-o",str(lib)],check=True)
    fn=ctypes.CDLL(str(lib)).tiled
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    fn.argtypes=[ptr]*5+[ctypes.c_int]*3+[ctypes.c_double]*2+[ctypes.c_int]
    fn.restype=None
    workq,workp=np.empty_like(q0),np.empty_like(p0)
    def step(q,p,b,nx,ny,count,dt,dx,threads):
        if count%2: raise ValueError("The tiled wrapper expects an even step count.")
        fn(q,p,workq,workp,b,nx,ny,count,dt,dx,threads)
    _,reference=kernels(tmp)
    a,b=q0.copy(),p0.copy()
    c,d=q0.copy(),p0.copy()
    nx,ny=q0.shape[1]-2,q0.shape[0]-2
    for count in (24,120):
        start=time.monotonic()
        reference(a,b,relax,nx,ny,count,dt,dx,threads)
        mid=time.monotonic()
        step(c,d,relax,nx,ny,count,dt,dx,threads)
        end=time.monotonic()
        diff=max(np.max(abs(u[1:-1,1:-1]-v[1:-1,1:-1])) for u,v in ((a,c),(b,d)))
        print(f"Tiling {count} steps: max field difference {diff:.3g}, original {mid-start:.3f}s, tiled {end-mid:.3f}s",flush=True)
        if diff!=0: raise ArithmeticError("Tiled update differs from the original double stencil.")
    return step


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"));p.add_argument("stop",type=int)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--out",type=Path,default=HERE/"runs")
    a=p.parse_args()
    run(a.grid,a.stop,a.threads,a.out,kernel=make)
