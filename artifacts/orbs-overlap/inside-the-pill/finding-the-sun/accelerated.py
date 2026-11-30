"""Extend the full physical box on Metal in the half-turn-symmetric sector.

Two floats carry each field value and each time increment. Arithmetic in the
force and stencil is single precision. The unreduced double runs check this
method over their common time range.
"""
import argparse
import ctypes
import fcntl
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

sys.dont_write_bytecode=True
from continue_wave import BASE,HERE,Core,atomic_npz
from replay import collide,kernels


class GPU:
    def __init__(self,tmp,grid,q,old,relax,dx,dt,half):
        lib=Path(tmp)/"long_wave.dylib"
        subprocess.run(["cc","-O2","-fobjc-arc","-Wno-deprecated-declarations","-dynamiclib",
                        "-framework","Foundation","-framework","Metal",str(HERE/"long_wave.m"),"-o",str(lib)],check=True)
        self.lib=ctypes.CDLL(str(lib))
        self.lib.start_wave.argtypes=[ctypes.c_char_p,ctypes.c_int,ctypes.c_int,ctypes.c_int,
            ctypes.c_double,ctypes.c_double]+[np.ctypeslib.ndpointer(dtype=np.float32,flags="C_CONTIGUOUS")]*2
        self.lib.advance_wave.argtypes=[ctypes.c_int]
        self.lib.wave_buffer.restype=ctypes.POINTER(ctypes.c_float)
        self.dx,self.dt=dx,dt
        self.q0=q[1:-1,1:-1]
        self.dq0=self.q0-old[1:-1,1:-1]
        self.ny,self.nx=self.q0.shape
        self.half=half
        keep=slice(self.ny//2,None) if half else slice(None)
        self.beta=np.ascontiguousarray(relax[1:-1,1:-1][keep],dtype="f")
        def initial_field(a):
            return (.5*(a+a[::-1,::-1]))[keep] if half else a
        field,jump=map(initial_field,(self.q0,self.dq0))
        hi,dhi=field.astype("f"),jump.astype("f")
        self.initial=np.stack([hi,dhi,field-hi,jump-dhi],axis=-1).astype("f")
        self.reset()

    def reset(self):
        error=self.lib.start_wave(str(HERE/"long_wave.metal").encode(),self.nx,len(self.initial),
                                  self.half,self.dt,self.dx,self.initial,self.beta)
        if error: raise RuntimeError(f"Metal initialization failed ({error})")

    def step(self,count):
        if self.lib.advance_wave(count): raise RuntimeError("Metal evolution failed")

    def parts(self,y,x):
        state=np.ctypeslib.as_array(self.lib.wave_buffer(),shape=self.initial.shape)
        if self.half:
            y=y-self.ny//2
            x=np.where(y<0,self.nx-1-x,x)
            y=np.where(y<0,-1-y,y)
        return state[y,x].astype(float)

    def read(self,iy,ix):
        parts=self.parts(iy[:,None],ix[None,:])
        q=parts[:,:,0]+parts[:,:,2]
        old=q-(parts[:,:,1]+parts[:,:,3])
        return np.pad(q,1,mode="edge"),np.pad(old,1,mode="edge")


def run(grid,first,stop,folder,half):
    folder.mkdir(parents=True,exist_ok=True)
    lock=(folder/f"writer-{grid}.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    x,y,dx,dt,beta,relax,q0,old0=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    launch=collide.measure(q0,old0,beta,x,y,dx,dt,round(collide.BLOCK/dx))[0]
    prior=list(folder.glob(f"state-{grid}-[0-9]*.npz"))
    if prior: path=max(prior,key=lambda p:int(p.stem.split("-")[-1]))
    elif first==80000: path=BASE/f"state-{grid}.npz"
    else: path=HERE/"runs"/f"state-{grid}-{first}.npz"
    with np.load(path) as ck:
        q0,old0,t=ck["q"],ck["old"],int(ck["t"])
    assert t%2000==0 and stop%2000==0
    xc,yc=[np.flatnonzero(abs(k)<17) for k in (x,y)]
    core=Core(x[xc],y[yc],dx,dt)
    allx,ally=np.arange(len(x)),np.arange(len(y))
    steps=round(20/dt)
    tic=time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        gpu=GPU(tmp,grid,q0,old0,relax,dx,dt,half)
        _,forward=kernels(tmp)
        check=120
        gpu.step(check)
        native,previous=q0.copy(),old0.copy()
        forward(native,previous,relax,len(x),len(y),check,dt,dx,2)
        qtest,ptest=gpu.read(ally,allx)
        diffs=[np.max(abs(a[1:-1,1:-1]-b[1:-1,1:-1])) for a,b in ((native,qtest),(previous,ptest))]
        print(f"Metal compared with 120 native steps: max field error {max(diffs):.3g}",flush=True)
        if max(diffs)>2.e-5: raise ArithmeticError("Failed native field comparison")
        gpu.reset()
        print(f"{grid} Metal starts at {t}; half-turn symmetry {half}; reaches {stop}",flush=True)
        while t<stop:
            end=min(t+2000,stop)
            rows=[]
            while True:
                q,previous=gpu.read(yc,xc)
                rows.append((t,*core.read(q,previous)))
                if t==end: break
                gpu.step(steps)
                t+=20
            rows=np.asarray(rows)
            if not np.isfinite(rows).all(): raise ArithmeticError("Nonfinite Metal trajectory")
            atomic_npz(folder/f"track-{grid}-{t}.npz",rows=rows,launch=launch,dx=dx,dt=dt)
            if t%40000==0 or t==stop:
                q,previous=gpu.read(ally,allx)
                atomic_npz(folder/f"state-{grid}-{t}.npz",t=t,q=q,old=previous,dx=dx,dt=dt)
            print(f"{grid} {t} J16={rows[-1,2]:.6f} {time.monotonic()-tic:.1f}s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("first",type=int)
    p.add_argument("stop",type=int)
    p.add_argument("--out",type=Path,default=HERE/"gpu-runs")
    p.add_argument("--full",action="store_true")
    a=p.parse_args()
    run(a.grid,a.first,a.stop,a.out,not a.full)
