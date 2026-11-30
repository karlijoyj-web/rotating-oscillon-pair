"""Independent full-plane double check of the discrete one-step spin identity."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from spin import HERE, geometry, kernels


def read_native(now, old, x, y, dx, dt):
    ix, iy = [np.flatnonzero(abs(v) <= 40+5*dx) for v in (x,y)]
    xx, yy = np.meshgrid(x[ix], y[iy])
    q = now[np.ix_(iy+1,ix+1)]
    vback = (q-old[np.ix_(iy+1,ix+1)])/dt
    def rotate(a):
        return (xx*(np.roll(a,-1,0)-np.roll(a,1,0))
                - yy*(np.roll(a,-1,1)-np.roll(a,1,1)))/(2*dx)
    lin = (np.roll(q,-1,0)+np.roll(q,1,0)+np.roll(q,-1,1)+np.roll(q,1,1)-4*q)/dx**2-3.24*q
    nonlinear = q**3*(.30-.03*q**2)
    p = vback+.5*dt*(lin+nonlinear)
    rq = rotate(q)
    mass = p*rq
    symmetric = .5*(mass-q*rotate(p))
    primitive_flux = rotate(-.075*q**4+.01*q**6)
    bulk = .5*(nonlinear*rq-q*rotate(nonlinear))-primitive_flux
    flux = -.5*(lin*rq-q*rotate(lin))-primitive_flux
    fields = (mass,symmetric,flux,bulk,primitive_flux)
    return np.array([[a[xx**2+yy**2<=r**2].sum()*dx**2 for a in fields] for r in (16,40)])


def audit(label):
    x,y,dx,dt,beta,relax = geometry("f")
    with np.load(HERE/f"seed-{label}.npz") as d:
        parts = d["state"].astype(float)
    u = parts[:,:,0]+parts[:,:,2]
    old = u-(parts[:,:,1]+parts[:,:,3])
    now,old = [np.pad(np.vstack((v[::-1,::-1],v)),1,mode="edge") for v in (u,old)]
    with np.load(HERE/f"spin-{label}.npz") as d:
        initial = d["stock"][0,1:11].reshape(2,5)
    times = [0, 13, 47, 91, 120, 230, 360]
    errors = []
    with tempfile.TemporaryDirectory() as scratch:
        _, advance = kernels(scratch)
        def step(n):
            nonlocal now,old
            if n:
                advance(now,old,relax,len(x),len(y),n,dt,dx,4)
                if n % 2:
                    now,old = old,now
        previous = 0
        for n in times:
            step(n-previous)
            first = read_native(now,old,x,y,dx,dt)
            if n == 0:
                initial_error = np.max(abs(first-initial),axis=0)
                if initial_error.max() > 1e-9:
                    raise ArithmeticError(f"Independent disk operators disagree: {initial_error}")
            step(1)
            second = read_native(now,old,x,y,dx,dt)
            rhs = .5*dt*(first[:,3]-first[:,2]+second[:,3]-second[:,2])
            errors.append(second[:,1]-first[:,1]-rhs)
            previous=n+1
    error = np.max(abs(np.asarray(errors)),axis=0)
    if error.max()>5e-11:
        raise ArithmeticError(f"One-step balance residual {error}")
    return dict(steps=times,radii=[16,40],initial_max_discrepancy_by_quantity=initial_error.tolist(),
                quantity_order=["K","Kskew","Fgrid","nonlinear_torque","boundary_primitive"],
                one_step_max_absolute_residual_by_radius=error.tolist())


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    result={label:audit(label) for label in ("historical","forward")}
    (args.out/"native-check.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(json.dumps(result,indent=1))
