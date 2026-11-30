"""Let the prepared circular solution radiate over the long watch, in radial symmetry."""
import argparse
import ctypes
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
from continue_wave import HERE
from listen import localized_pitch
from round_control import energy


def watch(grid,stop):
    folder=HERE/"runs"
    original=next(folder.glob(f"round-{grid}-100000-892-*.npz"))
    with np.load(original) as seed:
        full,previous=seed["q"],seed["old"]
        dr,dt=float(seed["dr"]),float(seed["dt"])
        first=int(seed["t"][-1])
    r=(np.arange(full.shape[1])+.5)*dr
    inv=dr/r
    beta=1/(1+.5*dt*.6*np.clip((r-72)/24,0,1)**2)
    q,old=full[0].copy(),previous[0].copy()
    def state():
        lower=np.r_[q[0],q[:-1]]
        upper=np.r_[q[1:],q[-1]]
        acceleration=(upper+lower-2*q+.5*inv*(upper-lower))/dr**2+q*(-3.24+q*q*(.3-.03*q*q))
        v=beta*((q-old)/dt+.5*dt*acceleration)
        return (energy(q,v,r,dr,16),q[0],v[0])
    out={}
    with tempfile.TemporaryDirectory() as tmp:
        so=Path(tmp)/"circular.so"
        subprocess.run(["cc","-O3","-std=c11","-shared","-fPIC",str(HERE/"radial.c"),"-o",str(so)],check=True)
        lib=ctypes.CDLL(str(so))
        step=lib.radial_zero_steps
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
        for operation in (lib.radial_steps,step):
            operation.argtypes=[ptr,ptr,ptr,ptr,ctypes.c_int,ctypes.c_int,ctypes.c_double,ctypes.c_double]
            operation.restype=None
        a,b=q.copy(),old.copy()
        step(a,b,beta,inv,len(r),120,dr,dt)
        lib.radial_steps(full,previous,beta,inv,len(r),120,dr,dt)
        if not np.array_equal(a,full[0]) or not np.array_equal(b,previous[0]):
            raise ArithmeticError("Circular update disagreed with original monopole")
        cadence=20
        steps=round(cadence/dt)
        records=[]; recent=[]
        if steps%2 or (stop-first)%2000:
            raise ValueError("The requested horizon does not meet the recording cadence")
        for t in range(first,stop+1,cadence):
            recent.append(state())
            if (t-first)%2000==0:
                obs=np.asarray(recent)
                records.append([t,float(obs[:,0].mean()),float(abs(obs[:,1]).max())])
                recent=[]
                if t%400000==0:print(grid,t,records[-1],flush=True)
            if t<stop:
                step(q,old,beta,inv,len(r),steps,dr,dt)
        times=np.arange(3201)*.2
        center=[]
        for i in range(len(times)):
            center.append(q[0])
            if i+1<len(times):step(q,old,beta,inv,len(r),round(.2/dt),dr,dt)
        omega=localized_pitch(times,np.array(center),1.68,.12)
        out=dict(grid=grid,prepared_energy=892.,first=first,stop=stop,dr=dr,dt=dt,radial_box_radius=96.,
                 mean_energy_last_2000=records[-1][1],center_pitch_at_end=omega,
                 center_semiamplitude_at_end=.5*np.ptp(center),
                 energy_and_peak_abs_center_by_time=records)
    (folder/f"radial-lifetime-{grid}.json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
    print(grid,stop,out["mean_energy_last_2000"],omega,out["center_semiamplitude_at_end"],flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("grid",choices=("f","h"))
    parser.add_argument("stop",type=int)
    args=parser.parse_args()
    watch(args.grid,args.stop)
