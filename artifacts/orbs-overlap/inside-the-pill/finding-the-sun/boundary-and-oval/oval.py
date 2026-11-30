"""Release a collision remnant and a reflection-even twin on unrestricted grids."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

from diagnostics import HERE, SUN, Core, Diagnostics, GPU, atomic_npz, collide, native_check

AGE = 1_200_000
COLUMNS = ["t","E16","J16","Qreal","Qimag","inertia","center_field"]


def geometry(grid):
    dx=collide.DX[grid]
    dt=dx/4
    nx,ny=round(128/dx),round(192/dx)
    x,y=[(np.arange(n)+.5-n/2)*dx for n in (nx,ny)]
    sx=np.clip((abs(x)-52)/12,0,1)**2
    sy=np.clip((abs(y)-80)/16,0,1)**2
    beta=1/(1+.3*dt*(sx[None,:]+sy[:,None]))
    return x,y,dx,dt,beta,np.pad(beta,1,mode="edge")


def prepare_seed(grid, target):
    x,y,dx,dt,beta,relax=geometry(grid)
    source=SUN/"gpu-runs"/f"state-{grid}-{AGE}.npz"
    with np.load(source) as d:
        q,old=d["q"],d["old"]
        assert int(d["t"])==AGE and dx==d["dx"] and dt==d["dt"]
    ix,iy=[np.flatnonzero(abs(axis)<40+dx) for axis in (x,y)]
    with tempfile.TemporaryDirectory() as scratch:
        gpu=GPU(scratch,grid,q,old,relax,dx,dt,False)
        diag=Diagnostics(scratch,gpu)
        misalignment=[]
        stride=round(.4/dt)
        assert np.isclose(stride*dt,.4)
        for i in range(251):
            _,_,re,im,_,_=diag.core()
            misalignment.append(abs(im)/np.hypot(re,im))
            if i<250:
                gpu.step(stride)
        best=int(np.argmin(misalignment))
        gpu.reset()
        if best:
            gpu.step(best*stride)
        aligned=diag.core()
        patch,previous=gpu.read(iy,ix)
    radial=np.hypot(x[ix][None,:],y[iy][:,None])
    taper=.5+.5*np.cos(np.pi*np.clip((radial-32)/8,0,1))
    acceleration=collide.wave.acceleration(patch,dx)
    u=patch[1:-1,1:-1]
    p=beta[np.ix_(iy,ix)]*((u-previous[1:-1,1:-1])/dt+.5*dt*acceleration)
    # The entire cut has zero damping. The extra border is outside the taper.
    assert np.all(taper[[0,-1],:]==0) and np.all(taper[:,[0,-1]]==0)
    angle_error=.5*np.degrees(np.arcsin(misalignment[best]))
    atomic_npz(target, u=u*taper,p=p*taper,ix=ix,iy=iy,dx=dx,dt=dt,grid=grid,
               parent_age=AGE,alignment_elapsed=best*stride*dt,
               angle_error_deg=angle_error,untapered_core=aligned)
    print(f"{grid} aligned after {best*.4:.1f}, axis error {angle_error:.4f} degrees",flush=True)


def initial_layers(grid, standing, seed):
    x,y,dx,dt,beta,relax=geometry(grid)
    now=np.zeros((len(y)+2,len(x)+2))
    velocity=np.zeros_like(beta)
    with np.load(seed) as d:
        u,p,ix,iy=d["u"],d["p"],d["ix"],d["iy"]
        original=d["untapered_core"]
        assert d["grid"].item()==grid and d["dx"]==dx and d["dt"]==dt
        assert np.array_equal(x[ix],-x[ix][::-1])
        if standing:
            u=.5*(u+u[:,::-1])
            p=.5*(p+p[:,::-1])
        now[np.ix_(iy+1,ix+1)]=u
        velocity[np.ix_(iy,ix)]=p
    acc=collide.wave.acceleration(now,dx)
    old=np.pad(now[1:-1,1:-1]-dt*velocity/beta+.5*dt**2*acc,1,mode="edge")
    native_core=np.array(Core(x,y,dx,dt).read(now,old))
    if standing:
        assert abs(native_core[1])<1e-8 and abs(native_core[3])<1e-7
    else:
        np.testing.assert_allclose(native_core,original,rtol=1e-10,atol=1e-8)
    return x,y,dx,dt,relax,now,old,native_core


def release(grid, standing, seed, target):
    x,y,dx,dt,relax,now,old,native_core=initial_layers(grid,standing,seed)
    rows=[]
    name="standing" if standing else "rotating"
    with tempfile.TemporaryDirectory() as scratch:
        gpu=GPU(scratch,grid,now,old,relax,dx,dt,False)
        diag=Diagnostics(scratch,gpu)
        error=native_check(scratch,gpu,now,old,relax)
        np.testing.assert_allclose(diag.core(),native_core,rtol=2e-10,atol=2e-8)
        del now,old,relax
        stride=round(.8/dt)
        assert np.isclose(stride*dt,.8)
        for i in range(7501):
            row=diag.core()
            rows.append((i*.8,*row))
            if i%2500==0:
                print(f"{grid} {name} elapsed {i*.8:.0f}, E {row[0]:.4f}, "
                      f"J {row[1]:.7g}, |Q|/I {np.hypot(*row[2:4])/row[4]:.5f}", flush=True)
            if i<7500:
                gpu.step(stride)
    rows=np.asarray(rows)
    if not np.isfinite(rows).all():
        raise ArithmeticError("Nonfinite oval trajectory")
    atomic_npz(target,rows=rows,columns=COLUMNS,grid=grid,dx=dx,dt=dt,
               reflected=standing,native_error=error,centered_t0=native_core)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("grid",choices=["f","h"])
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    seed=HERE/f"oval-seed-{args.grid}.npz"
    if not seed.exists():
        seed=args.out/seed.name
        if not seed.exists():
            prepare_seed(args.grid,seed)
    for standing in (True,False):
        name="standing" if standing else "rotating"
        release(args.grid,standing,seed,args.out/f"oval-{args.grid}-{name}.npz")
