"""Replay the original binary with passive concentric scalar-field receivers."""
import argparse
import ctypes
import os
import subprocess
import sys
import tempfile
from dataclasses import replace
from pathlib import Path
from time import monotonic

import numpy as np

HERE = Path(__file__).resolve().parent
BINARY = HERE.parent / "two-orbiting"
sys.dont_write_bytecode = True
sys.path.insert(0, str(BINARY))
import collide

RADII = np.array([24., 28., 32., 36., 39.5, 40., 40.5, 44., 48.])
N_ANGLE = 512
DT_SAMPLE = .1
M_MAX = 48
CASES = {"fine": ("h", 1, 1), "middle": ("f", 1, 1),
         "wide": ("f", 2, 1), "mirror": ("f", 1, -1)}


def weights(t):
    """Four-point Lagrange interpolant and derivative, knots -1, 0, 1, 2."""
    nodes = np.arange(-1, 3)
    basis, derivative = [], []
    for k in nodes:
        others = nodes[nodes != k]
        denominator = np.prod(k - others)
        basis.append(np.prod([t - j for j in others], axis=0) / denominator)
        derivative.append(sum(np.prod([t - j for j in others if j != i], axis=0)
                              for i in others) / denominator)
    return np.stack(basis, axis=-1), np.stack(derivative, axis=-1)


def observer(lib, x, y, dx, dt):
    theta = np.arange(N_ANGLE) * (2*np.pi/N_ANGLE)
    radii, angle = np.broadcast_arrays(RADII[:, None], theta[None, :])
    co, si = np.cos(angle), np.sin(angle)
    col, row = (radii*co-x[0])/dx, (radii*si-y[0])/dx
    i, j = np.floor(col).astype(int), np.floor(row).astype(int)
    # cell i,j sits at padded i+1,j+1; the first interpolation knot is i-1,j-1
    base = np.ascontiguousarray(j*(len(x)+2)+i, dtype=np.int32)
    wx, dwx = weights(col-i)
    wy, dwy = weights(row-j)
    taps = np.ascontiguousarray(np.concatenate([wx,wy,dwx,dwy], axis=-1))
    trig = np.ascontiguousarray(np.stack([co,si,radii], axis=-1))
    out = np.empty((*radii.shape, 6))
    kernel = ctypes.CDLL(lib).observe
    ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    ints = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    kernel.argtypes = [ptr,ptr,ctypes.c_int,ctypes.c_int,ints,ptr,ptr,
                       ctypes.c_double,ctypes.c_double,ptr]
    kernel.restype = None

    def sample(q, old):
        kernel(q, old, len(x)+2, radii.size, base, taps, trig, dx, dt, out)
        return out
    return sample


def disk_reader(x, y, dx, dt):
    ix = np.flatnonzero(abs(x) <= RADII[-1]+dx)
    iy = np.flatnonzero(abs(y) <= RADII[-1]+dx)
    X, Y = np.meshgrid(x[ix], y[iy])
    shell = np.searchsorted(RADII, np.hypot(X,Y), side="left").ravel()
    xs, ys = slice(ix[0], ix[-1]+3), slice(iy[0], iy[-1]+3)

    def read(now, old):
        block, prev = now[ys,xs], old[ys,xs]
        q = block[1:-1,1:-1]
        east,west,north,south = block[1:-1,2:],block[1:-1,:-2],block[2:,1:-1],block[:-2,1:-1]
        acc = (east+west+north+south-4*q)/dx**2 + q*(-3.24+q*q*(.30-.03*q*q))
        p = (q-prev[1:-1,1:-1])/dt + .5*dt*acc
        ell = -.5*dx*p*(X*(north-south)-Y*(east-west))
        return np.cumsum(np.bincount(shell,weights=ell.ravel(),minlength=len(RADII)+1)[:-1])
    return read


def run(case, stop, folder, lib):
    grid, scale, sign = CASES[case]
    cfg = replace(collide.glancing_launch("g123-b11.89-"+grid),offset=sign*11.89,scale=scale,stop=stop)
    target = folder / f"{case}-{stop}.npz"
    if target.exists():
        print(target, "already complete",flush=True)
        return
    x,y,dx,dt,beta,relax,now,old = collide.initial_state(cfg)
    sample = observer(lib,x,y,dx,dt)
    disks = disk_reader(x,y,dx,dt)
    step = collide.step_function(lib)
    ns = round(DT_SAMPLE/dt)
    assert np.isclose(ns*dt,DT_SAMPLE)
    nt = round(stop/DT_SAMPLE)+1
    coeff = np.empty((nt,len(RADII),4,M_MAX+1),dtype=np.complex64)
    direct = np.empty((nt,len(RADII),4))
    vol_t, vol_j, full, images, image_t = [], [], [], [], []
    vx = np.flatnonzero(abs(x)<51)[::max(1,round(.30/dx))]
    vy = np.flatnonzero(abs(y)<51)[::max(1,round(.30/dx))]
    capture = np.ix_(vy+1,vx+1)
    started = monotonic()
    for i in range(nt):
        t = i*DT_SAMPLE
        mics = sample(now,old)
        u,dr,p,da,dr2,da2 = mics.transpose(2,0,1)
        norm = 2*np.pi*RADII
        direct[i] = norm[:,None]*np.stack([(dr*da).mean(1),-(p*dr).mean(1),
                                          (dr2*da2).mean(1),-(p*dr2).mean(1)],axis=-1)
        coeff[i] = (np.fft.rfft(mics[:,:,:4],axis=1)[:,:M_MAX+1,:]/N_ANGLE).transpose(0,2,1)
        if i % 40 == 0:
            vol_t.append(t)
            vol_j.append(disks(now,old))
        if i==0 or i==nt-1 or i in (4000,12000):
            diag,_ = collide.measure(now,old,beta,x,y,dx,dt,round(collide.BLOCK/dx))
            full.append([t,diag[0],diag[5]])
        if case=="fine" and 12000<=i<=12320 and i%2==0:
            images.append(now[capture].astype(np.float32))
            image_t.append(t)
        if i and i%4000==0:
            print(f"{case}: t={t:g} in {monotonic()-started:.0f}s",flush=True)
        if i<nt-1:
            step(now,old,relax,len(x),len(y),ns,dt,dx)
            if ns%2:
                now,old=old,now
    with tempfile.NamedTemporaryFile(dir=folder,suffix=".partial",delete=False) as f:
        np.savez(f, coeff=coeff,direct=direct,vol_t=vol_t,vol_j=vol_j,full=full,
                 r=RADII,dt_sample=DT_SAMPLE,dx=dx,dt=dt,n_angle=N_ANGLE,offset=cfg.offset,
                 scale=scale,image_t=image_t,image_x=x[vx],image_y=y[vy],images=np.asarray(images))
        temp=f.name
    os.replace(temp,target)
    print(target, f"{monotonic()-started:.0f}s",flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("case",choices=CASES)
    ap.add_argument("--stop",type=int,default=2400)
    ap.add_argument("--out",type=Path,default=HERE/"recordings")
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="gpt-rings-") as tmp:
        lib=str(Path(tmp)/"observed.so")
        subprocess.run(["cc","-O3","-std=c11","-fPIC","-shared",
                        str(collide.WALL/"wave.c"),str(HERE/"observe.c"),"-o",lib],check=True)
        run(args.case,args.stop,args.out,lib)

