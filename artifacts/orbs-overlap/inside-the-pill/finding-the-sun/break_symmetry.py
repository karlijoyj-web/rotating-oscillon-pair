"""Release a small threefold distortion on the full grid just past the opening."""
import argparse
import json
import sys
import tempfile

import numpy as np
from scipy.ndimage import map_coordinates

sys.dont_write_bytecode = True
from accelerated import GPU
from continue_wave import HERE, Core
from replay import collide,kernels
from structure import local_fields


def measure(grid,age,duration,zero_impulse):
    root=HERE/"gpu-runs"
    with np.load(root/f"state-{grid}-{age}.npz") as saved:
        q,old=saved["q"],saved["old"]
    x,y,dx,dt,_,relax,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    xx,yy=np.meshgrid(x,y)
    raw=(xx**3-3*xx*yy**2)*np.exp(-(xx**2+yy**2)/(2*3.0**2))
    height=.003*3.1
    dent=np.pad(height*raw/abs(raw).max(),1,mode="edge")
    q+=dent;old+=dent
    _,p0,_,gx0,gy0=local_fields(q,old[1:-1,1:-1],dx,dt)
    active=xx**2+yy**2<32**2
    linear_momentum=np.array([-np.sum(p0[active]*g[active])*dx**2 for g in (gx0,gy0)])
    if zero_impulse:
        window=np.exp(-((xx**2+yy**2)/12**2)**4)
        matrix=np.array([[np.sum(a*b*window)*dx**2 for b in (gx0,gy0)] for a in (gx0,gy0)])
        correction=np.linalg.solve(matrix,linear_momentum)
        old[1:-1,1:-1]-=dt*window*(correction[0]*gx0+correction[1]*gy0)
    ix,iy=[np.flatnonzero(abs(axis)<17) for axis in (x,y)]
    core=Core(x[ix],y[iy],dx,dt)
    data=[]; centered=[]
    with tempfile.TemporaryDirectory() as tmp:
        gpu=GPU(tmp,grid,q,old,relax,dx,dt,False)
        _,native=kernels(tmp)
        a,b=q.copy(),old.copy()
        native(a,b,relax,len(x),len(y),120,dt,dx,2)
        gpu.step(120)
        test,test_prev=gpu.read(np.arange(len(y)),np.arange(len(x)))
        error=max(abs(v[1:-1,1:-1]-w[1:-1,1:-1]).max() for v,w in ((test,a),(test_prev,b)))
        if error>2.e-5:raise ArithmeticError("Unrestricted update disagrees with the original solver")
        gpu.reset()
        for t in range(0,duration+1,20):
            now,prev=gpu.read(iy,ix)
            energy,spin,re,im,inertia,_=core.read(now,prev)
            field,velocity,density,gx,gy=local_fields(now[core.block],prev[core.inner],dx,dt)
            z=field+1j*velocity/1.677
            odd=.5*(z-z[::-1,::-1])
            odd_ratio=np.sqrt((abs(odd[core.disk])**2).sum()/(abs(z[core.disk])**2).sum())
            aspect=np.sqrt((inertia+abs(re+1j*im))/(inertia-abs(re+1j*im)))
            data.append((age+t,energy,spin,aspect,odd_ratio))
            if t%200==0:
                mass=density*core.disk*dx**2
                cx=(mass*core.x).sum()/energy;cy=(mass*core.y).sum()/energy
                px=-(velocity*gx)[core.disk].sum()*dx**2
                py=-(velocity*gy)[core.disk].sum()*dx**2
                position=cx+1j*cy
                centered_q=re+1j*im-energy*position**2
                centered_i=inertia-energy*abs(position)**2
                corrected_shape=np.sqrt((centered_i+abs(centered_q))/(centered_i-abs(centered_q)))
                inner=(core.x-cx)**2+(core.y-cy)**2<10**2
                mirror=np.array([(2*cy-core.y[inner]-core.y[0,0])/dx,
                                 (2*cx-core.x[inner]-core.x[0,0])/dx])
                if mirror.min()<0 or mirror[0].max()>=z.shape[0]-1 or mirror[1].max()>=z.shape[1]-1:
                    raise ArithmeticError("The moving core left the comparison aperture")
                reflected=map_coordinates(z,mirror,order=3)
                residual=np.linalg.norm((z[inner]-reflected)/2)/np.linalg.norm(z[inner])
                centered.append((t,cx,cy,px,py,corrected_shape,spin-cx*py+cy*px,residual))
            if t<duration:gpu.step(round(20/dt))
    base=[]
    for end in range(age+2000,age+duration+1,2000):
        with np.load(root/f"track-{grid}-{end}.npz") as track:
            rows=track["rows"]
            base.extend(rows if not base else rows[1:])
    t,eb,jb,re,im,inertia,_=np.array(base).T
    aspect=np.sqrt((inertia+abs(re+1j*im))/(inertia-abs(re+1j*im)))
    passage,ep,jp,ap,ratio=np.array(data).T
    if not np.array_equal(t,passage):raise ValueError("Unmatched comparison times")
    near_end=t>t[-1]-1000
    ct,cx,cy,px,py,shape_cm,j_cm,odd_cm=np.asarray(centered).T
    last=ct>ct[-1]-1000
    result=dict(grid=grid,start=age,elapsed=duration,removed_initial_impulse=zero_impulse,
        original_dent_impulse=linear_momentum.tolist(),initial_measured_core_momentum=[px[0],py[0]],
        recentered_comparison_cadence=200,
        reference_width_at_recentered_times=np.interp(age+ct[last],t,aspect).mean(),
        final_energy_centroid=[cx[-1],cy[-1]],final_measured_core_momentum=[px[-1],py[-1]],
        last_1000_recentered_width=shape_cm[last].mean(),last_1000_recentered_spin=j_cm[last].mean(),
        centered_odd_norm_r10_initial=odd_cm[0],centered_odd_norm_r10_max=odd_cm.max(),
        centered_odd_norm_r10_last_1000=odd_cm[last].mean(),
        initial_threefold_peak_field=height,
        radius_16_odd_norm_initial=ratio[0],radius_16_odd_norm_max=ratio.max(),
        radius_16_odd_norm_last_1000=ratio[near_end].mean(),native_field_check=error,
        last_1000_relative_energy_change=ep[near_end].mean()/eb[near_end].mean()-1,
        last_1000_relative_spin_change=jp[near_end].mean()/jb[near_end].mean()-1,
        last_1000_widths=[aspect[near_end].mean(),ap[near_end].mean()],
        intact_spin_fraction=jb[near_end].mean()/jb[:50].mean(),
        perturbed_spin_fraction=jp[near_end].mean()/jp[:50].mean())
    suffix="balanced" if zero_impulse else "drift"
    (root/f"broken-symmetry-{grid}-{age}-{suffix}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(result,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("age",type=int)
    p.add_argument("--duration",type=int,default=20000)
    p.add_argument("--zero-impulse",action="store_true")
    args=p.parse_args()
    if args.duration<=0 or args.duration%2000:p.error("Duration must be a positive multiple of 2,000")
    measure(args.grid,args.age,args.duration,args.zero_impulse)
