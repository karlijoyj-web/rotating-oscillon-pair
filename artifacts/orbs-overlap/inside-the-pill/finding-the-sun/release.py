"""Lift the prepared round radial control back into the unrestricted Cartesian wave field."""
import argparse
import json
import sys

import numpy as np
from scipy.interpolate import CubicSpline

sys.dont_write_bytecode=True
from continue_wave import HERE,atomic_npz,run
from replay import collide
from listen import localized_pitch


def release(grid,age):
    dx=collide.DX[grid]
    folder=HERE/"runs"/f"release-{grid}"
    folder.mkdir(parents=True,exist_ok=True)
    with np.load(HERE/"runs"/f"round-{grid}-{age}-892-dx{dx:.5f}.npz") as radial:
        q,old,dt=radial["q"],radial["old"],float(radial["dt"])
    x,y,_,native_dt,_,_,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    assert np.isclose(dt,native_dt)
    r=(np.arange(q.shape[1])+.5)*dx
    xx,yy=np.meshgrid(x,y)
    radius=np.hypot(xx,yy)
    tilt=(xx+1j*yy)**2/radius**2
    taper=.5+.5*np.cos(np.pi*np.clip((radius-40)/10,0,1))
    jump=(q-old)/(dt*1.677)
    amplitude=np.hypot(q,jump)
    relative=.005
    size=relative*amplitude[0].max()/np.hypot(amplitude[1],amplitude[2]).max()

    def cartesian(profile):
        interp=CubicSpline(np.r_[-r[1::-1],r],np.concatenate((profile[:,1::-1],profile),axis=1),
                           axis=1,extrapolate=False)
        shape=interp(np.minimum(radius,r[-1]))
        u=taper*(shape[0]+size*(shape[1]*tilt.real-shape[2]*tilt.imag))
        return np.pad(u,1,mode="edge")

    path=folder/f"state-{grid}-0.npz"
    if not path.exists():
        atomic_npz(path,t=0,q=cartesian(q),old=cartesian(old),dx=dx,dt=dt)
    run(grid,4000,2,folder)
    chunks=[]
    for mark in (2000,4000):
        with np.load(folder/f"track-{grid}-{mark}.npz") as track:
            chunks.append(track["rows"] if not chunks else track["rows"][1:])
    t,E,J,re,im,I,center=np.vstack(chunks).T
    shape=np.sqrt((I+abs(re+1j*im))/(I-abs(re+1j*im)))
    out=dict(grid=grid,source_age=age,initial_twofold_fraction=relative,elapsed=float(t[-1]),
             initial_energy_inside_16=E[0],first_1000_mean_energy=E[t<=1000].mean(),
             last_1000_mean_energy=E[t>=3000].mean(),median_width_ratio=np.median(shape),
             maximum_width_ratio=shape.max(),max_abs_core_spin=abs(J).max(),
             center_pitch=localized_pitch(t[-101:],center[-101:],1.677,.025))
    (HERE/"runs"/f"release-{grid}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("source_age",type=int)
    args=p.parse_args()
    release(args.grid,args.source_age)
