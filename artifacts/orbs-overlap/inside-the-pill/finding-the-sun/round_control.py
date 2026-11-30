"""Test a prepared round core and measure its free linear twofold vibration."""
import argparse
import ctypes
from pathlib import Path
import sys
import tempfile
import subprocess

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import brentq

sys.dont_write_bytecode=True
from continue_wave import BASE,HERE,atomic_npz
from replay import collide


def project(grid,age,r):
    x,y,dx,dt,beta,relax,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    src=BASE/f"state-{grid}.npz" if age==80000 else HERE/"runs"/f"state-{grid}-{age}.npz"
    with np.load(src) as d:
        q,old=d["q"],d["old"]
    p=beta*((q[1:-1,1:-1]-old[1:-1,1:-1])/dt+.5*dt*collide.wave.acceleration(q,dx))
    angle=2*np.pi*np.arange(256)/256
    xy=[(r[:,None]*np.sin(angle)-y[0])/dx,(r[:,None]*np.cos(angle)-x[0])/dx]
    fade=.5+.5*np.cos(np.pi*np.clip((r-40)/10,0,1))
    def modes(field):
        ring=map_coordinates(field,xy,order=3,mode="nearest")*fade[:,None]
        c=np.fft.rfft(ring,axis=1)/len(angle)
        return np.ascontiguousarray(np.array([c[:,0].real,2*c[:,2].real,2*c[:,2].imag]))
    return modes(q[1:-1,1:-1]),modes(p)


def accel(q,inv,dr):
    low=np.concatenate((q[:,:1],q[:,:-1]),axis=1)
    high=np.concatenate((q[:,1:],q[:,-1:]),axis=1)
    lap=(high+low-2*q+.5*inv*(high-low))/dr**2
    u=q[0]
    lap[0]+=u*(-3.24+u*u*(.3-.03*u*u))
    lap[1:]+=q[1:]*(-4*(inv/dr)**2-3.24+u*u*(.9-.15*u*u))
    return lap


def energy(q,p,r,dr,limit):
    mask=r<limit
    local=(.5*p*p+q*q*(1.62+q*q*(-.075+.005*q*q)))*r
    face=(r[:-1]+.5*dr)*(np.diff(q)/dr)**2*.5
    return float(2*np.pi*dr*(local[mask].sum()+face[(r[:-1]+.5*dr)<limit].sum()))


def run(grid,age,target,dr,duration):
    dt=dr/4
    r=(np.arange(round(96/dr))+.5)*dr
    inv=1/(np.arange(len(r))+.5)
    gamma=.6*np.clip((r-72)/24,0,1)**2
    beta=1/(1+.5*dt*gamma)
    q,p=project(grid,age,r)
    original=energy(q[0],p[0],r,dr,64)
    scale=brentq(lambda s:energy(s*q[0],s*p[0],r,dr,64)-target,.8,1.2)
    q[0]*=scale
    p[0]*=scale
    old=np.ascontiguousarray(q-dt*(1+.5*dt*gamma)*p+.5*dt**2*accel(q,inv,dr))
    count=round(.2/dt)
    assert np.isclose(dt*count,.2)
    indices=np.array([np.argmin(abs(r-a)) for a in (0,2,4,6,10,16,24,40)])
    nobs=round(duration/.2)+1
    sample=np.empty((nobs,3,len(indices)))
    diagnostics=[]
    print(f"round control {grid} grid, dr={dr}, source {age}, projected E={original:.4f}, prepared E={target}",flush=True)
    with tempfile.TemporaryDirectory() as tmp:
        so=Path(tmp)/"radial.so"
        subprocess.run(["cc","-O3","-std=c11","-shared","-fPIC",str(HERE/"radial.c"),"-o",str(so)],check=True)
        forward=ctypes.CDLL(str(so)).radial_steps
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        forward.argtypes=[ptr,ptr,ptr,ptr,ctypes.c_int,ctypes.c_int,ctypes.c_double,ctypes.c_double]
        forward.restype=None
        for i in range(nobs):
            sample[i]=q[:,indices]
            if i%500==0:
                v=beta*((q-old)/dt+.5*dt*accel(q,inv,dr))
                diagnostics.append((i*.2,energy(q[0],v[0],r,dr,16),energy(q[0],v[0],r,dr,64)))
            if i<nobs-1:
                forward(q,old,beta,inv,len(r),count,dr,dt)
                if count%2:
                    q,old=old,q
    if not np.isfinite(sample).all():
        raise ArithmeticError("Nonfinite radial field or perturbation")
    dest=HERE/"runs"/f"round-{grid}-{age}-{target:g}-dx{dr:.5f}.npz"
    atomic_npz(dest,t=np.arange(nobs)*.2,sample=sample,r=r[indices],diag=diagnostics,
               projected_energy=original,prepared_energy=target,scale=scale,dr=dr,dt=dt,q=q,old=old)
    print(dest.name,diagnostics[-1],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("age",type=int)
    p.add_argument("target",type=float)
    p.add_argument("dr",type=float)
    p.add_argument("--duration",type=float,default=12000)
    a=p.parse_args()
    run(a.grid,a.age,a.target,a.dr,a.duration)
