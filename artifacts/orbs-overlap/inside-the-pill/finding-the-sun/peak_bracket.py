"""Bracket the single central maximum using the original core-map instrument."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import numpy as np
from scipy.ndimage import map_coordinates
sys.dont_write_bytecode=True
from continue_wave import HERE,Core
import core_map
from replay import collide,kernels
from score import cycle_means,upward


def peak(grid,age):
    root=HERE/"gpu-runs"
    source=root/f"state-{grid}-{age}.npz"
    with tempfile.TemporaryDirectory() as tmp:
        scratch=Path(tmp)
        # core_map reads its state and writes its own map in the same folder.
        (scratch/f"state-{grid}.npz").symlink_to(source)
        original=core_map.HERE
        try:
            core_map.HERE=scratch
            core_map.measure(grid,age,1)
        finally:
            core_map.HERE=original
        obs=json.loads((scratch/f"core-map-{grid}.json").read_text())
        with np.load(scratch/f"core-map-{grid}.npz") as data:
            x,a=data["axis"],data["density"]
        mid=int(np.argmin(abs(x)))
        obs["major_axis_curvature"]={}
        for radius in (.2,.4,.6):
            pos=int(np.argmin(abs(x-radius)))
            neg=2*mid-pos
            obs["major_axis_curvature"][str(radius)]=float((a[mid,pos]+a[mid,neg]-2*a[mid,mid])/x[pos]**2)
    (root/f"peak-{grid}-{age}.json").write_text(json.dumps(obs,indent=2,allow_nan=False)+"\n")


def full_turn(grid,age):
    """Sample the same central ridge at all bar orientations, five beats at a time."""
    root=HERE/"gpu-runs"
    x,y,dx,dt,_,relax,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    with np.load(root/f"state-{grid}-{age}.npz") as d:
        q,old=d["q"],d["old"]
    core=Core(x,y,dx,dt)
    midx,midy=len(x)//2,len(y)//2
    radius=np.linspace(-1.5,1.5,61)
    half=len(radius)//2
    times=np.arange(1101)*.2
    curves=[]; center=[]; angles=[]
    iy,ix=np.where((abs(core.x)<3.5)&(abs(core.y)<3.5))
    section=np.s_[iy.min():iy.max()+1,ix.min():ix.max()+1]
    x0,y0=core.x[section][0,0],core.y[section][0,0]
    with tempfile.TemporaryDirectory() as tmp:
        _,advance=kernels(tmp)
        for index in range(len(times)):
            density,moment=core.read(q,old,with_map=True)
            angles.append(np.angle(moment))
            angle=.5*angles[-1]
            coords=[(np.sin(angle)*radius-y0)/dx,(np.cos(angle)*radius-x0)/dx]
            cut=map_coordinates(density[section],coords,order=3)
            curves.append(.5*(cut+cut[::-1]))
            center.append(q[midy:midy+2,midx:midx+2].mean())
            if index<len(times)-1:
                advance(q,old,relax,len(x),len(y),round(.2/dt),dt,dx,1)
    beats=cycle_means(times,np.array(curves),upward(times,np.array(center)))
    blocks=np.stack([beats[k:k+5].mean(axis=0) for k in range(len(beats)-4)])
    maxima=radius[half+np.argmax(blocks[:,half:],axis=1)]
    curvature=2*(blocks[:,half+4]-blocks[:,half])/.2**2
    result=dict(grid=grid,age=age,beats=len(beats),bar_revolutions=abs(np.ptp(np.unwrap(angles)))/(4*np.pi),
        five_beat_windows=len(blocks),maxima_radius_min_median_max=np.quantile(maxima,[0,.5,1]).tolist(),
        curvature_at_0p2_min_median_max=np.quantile(curvature,[0,.5,1]).tolist(),
        merged_windows=int((maxima==0).sum()),radial_sampling=.05)
    (root/f"peak-turn-{grid}-{age}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("grid",choices=("f","h"))
    parser.add_argument("ages",type=int,nargs="+")
    parser.add_argument("--full-turn",action="store_true")
    args=parser.parse_args()
    for age in args.ages:
        if args.full_turn:full_turn(args.grid,age)
        else:peak(args.grid,age)
