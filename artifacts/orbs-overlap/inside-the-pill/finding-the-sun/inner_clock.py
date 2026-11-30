"""Measure the filtered four-leaf phase pattern and spin inside the central disk."""
import argparse
import json
import sys
import tempfile

import numpy as np

sys.dont_write_bytecode = True
from continue_wave import BASE, HERE, Core
from replay import collide, kernels, record
from structure import local_fields

sys.path.insert(0,str(BASE / "phase-leaves"))
from leaves import ms


def measure(grid, age):
    root = HERE / "gpu-runs"
    saved = BASE/f"state-{grid}.npz" if age==80000 else root/f"state-{grid}-{age}.npz"
    with np.load(saved) as d:
        q,old=d["q"],d["old"]
    x,y,dx,dt,_,relax,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    core=Core(x,y,dx,dt)
    inner=core.x**2+core.y**2<=4
    record.RADII,record.N_ANGLE=np.array([0.,1.,2.,3.]),128
    cadence=.5
    times=np.arange(640)*cadence
    steps=round(cadence/dt)
    trace=[];disks=[];bars=[]
    with tempfile.TemporaryDirectory() as tmp:
        lib,advance=kernels(tmp)
        rings=record.observer(lib,x,y,dx,dt)
        for i in range(len(times)):
            trace.append(rings(q,old)[:,:,0].copy())
            _,p,energy,gx,gy=local_fields(q[core.block],old[core.inner],dx,dt)
            spin=-p*(core.x*gy-core.y*gx)
            disks.append([a[mask].sum()*dx**2 for a in (energy,spin) for mask in (inner,core.disk)])
            bars.append(.5*np.angle((energy*core.moment).sum()))
            if i+1<len(times):
                advance(q,old,relax,len(x),len(y),steps,dt,dx,2)
                if steps%2:q,old=old,q
    keep=slice(len(times)//8,-len(times)//8)
    z=ms.band(np.array(trace),cadence)[keep]
    phase=np.angle(z[:,1:,:]*z[:,0,:1].conj()[:,None,:])
    fourier=np.fft.rfft(phase,axis=2)/record.N_ANGLE
    swing=2*np.abs(fourier[:,:,2])
    purity=2*np.abs(fourier[:,:,2])**2/np.var(phase,axis=2)
    leaf_angle=-.5*np.angle(fourier[:,:,2])
    relative=.5*np.angle(np.exp(2j*(leaf_angle-np.array(bars)[keep,None])))
    energy2,energy16,j2,j16=np.asarray(disks)[keep].mean(axis=0)
    out=dict(grid=grid,age=age,radii=[1.,2.,3.],clock_band=[1.2,2.4],
             median_twofold_swing_degrees=np.rad2deg(np.median(swing,axis=0)).tolist(),
             minimum_twofold_fraction_of_phase_variance=purity.min(axis=0).tolist(),
             median_leaf_orientation_from_bar_degrees=np.rad2deg(np.median(relative,axis=0)).tolist(),
             fraction_of_core_energy_in_radius_2=energy2/energy16,
             fraction_of_core_spin_in_radius_2=j2/j16)
    (root/f"inner-{grid}-{age}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("grid",choices=("f","h"))
    parser.add_argument("age",type=int)
    args=parser.parse_args()
    measure(args.grid,args.age)
