"""Test early capture with a second evolution operator on the same initial field."""
import argparse
import ctypes
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.integrate import solve_ivp
from launch import CASES, ADDITIONAL, HERE, collide, make_layers, write_arrays


def compile_step(folder):
    library = Path(folder)/'nystrom.so'
    omp = Path('/opt/homebrew/opt/libomp')
    flags = ['-Xpreprocessor','-fopenmp','-I'+str(omp/'include'),'-L'+str(omp/'lib'),'-lomp'] if omp.exists() else ['-fopenmp']
    subprocess.run(['cc','-std=c11','-O3','-fPIC','-shared',str(HERE/'nystrom.c'),*flags,'-o',str(library)],check=True)
    step = ctypes.CDLL(str(library)).advance
    array = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags='C_CONTIGUOUS')
    step.argtypes = [array]*7 + [ctypes.c_int]*2 + [ctypes.c_double]*2 + [ctypes.c_int]*2
    step.restype = None
    return step


def verify(step):
    def rhs(t,state):
        q,v=state
        return (v,q*(-3.24+q*q*(.30-.03*q*q)))
    ref=solve_ivp(rhs,(0,3.2),(1.,.17),method='DOP853',rtol=2e-13,atol=2e-14).y[:,-1]
    errors=[]
    for dt in (.1,.05,.025):
        q,v=np.ones((14,18)),np.full((14,18),.17)
        step(q,v,np.ones_like(q),*[np.empty_like(q) for _ in range(4)],16,12,.2,dt,round(3.2/dt),1)
        errors.append(float(np.linalg.norm(np.array([q[1,1],v[1,1]])-ref)))
    if min(np.array(errors[:-1])/errors[1:]) < 13:
        raise ArithmeticError(f'Time refinement failed: {errors}')
    # A Neumann eigenfunction tests the axial and diagonal bonds, including boundary cells.
    nx,ny=41,35
    dx,dt=.2,.0001
    kx,ky=2*np.pi/(nx*dx),3*np.pi/(ny*dx)
    x,y=(np.arange(nx)+.5)*dx,(np.arange(ny)+.5)*dx
    mode=np.cos(ky*y[:,None])*np.cos(kx*x)
    q=np.pad(1e-7*mode,1,mode='edge')
    v=np.zeros_like(q)
    step(q,v,np.ones_like(q),*[np.empty_like(q) for _ in range(4)],nx,ny,dx,dt,1,1)
    cx,cy=np.cos(kx*dx),np.cos(ky*dx)
    omega=np.sqrt(3.24-(8*(cx+cy)+4*cx*cy-20)/(6*dx**2))
    residual=float(np.max(abs(v[1:-1,1:-1]+1e-7*mode*omega*np.sin(omega*dt))))
    if residual>1e-18:
        raise ArithmeticError(f'Spatial Fourier mode error {residual}')
    return errors,residual


def run(grid, case, ratio, stop, threads, out):
    target=out/f'independent-{grid}-{case.name}-dt{ratio:g}-{stop}.npz'
    if target.exists():
        with np.load(target) as saved:
            assert saved['rows'][-1,0]==stop
        return
    x,y,dx,old_dt,beta,_,q,old=make_layers(grid,case)
    v=np.pad(beta*((q[1:-1,1:-1]-old[1:-1,1:-1])/old_dt+.5*old_dt*collide.wave.acceleration(q,dx)),1,mode='edge')
    dt=ratio*dx
    assert np.isclose(round(10/dt)*dt,10)
    sigma=2*(1/beta-1)/old_dt
    damping=np.pad(np.exp(-sigma*dt/2),1,mode='edge')
    e0=collide.wave.density(q[1:-1,1:-1],v[1:-1,1:-1],dx).sum()
    ix,iy=[np.where(abs(axis)<16+2*dx)[0] for axis in (x,y)]
    xx,yy=np.meshgrid(x[ix],y[iy])
    mask=xx*xx+yy*yy<=256
    roi=np.s_[iy[0]+1:iy[-1]+2,ix[0]+1:ix[-1]+2]
    rows=[]
    with tempfile.TemporaryDirectory() as folder:
        step=compile_step(folder)
        errors,residual=verify(step)
        scratch=[np.empty_like(q) for _ in range(4)]
        for t in range(0,stop+1,10):
            e=collide.wave.density(q[roi],v[roi],dx)*mask
            rows.append((t,e.sum(),(e*(xx*xx-yy*yy)).sum(),(2*e*xx*yy).sum()))
            if t%400==0:
                print(grid,case.name,ratio,t,rows[-1][1]/e0,flush=True)
            if t<stop:
                step(q,v,damping,*scratch,len(x),len(y),dx,dt,round(10/dt),threads)
    if not np.isfinite(rows).all():
        raise ArithmeticError('Nonfinite independent history')
    write_arrays(target,rows=rows,columns=['t','E16','Qreal','Qimag'],launch_energy=e0,dx=dx,dt=dt,
                 rk_errors=errors,neumann_mode_residual=residual)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--grid',nargs='+',choices=['h','f','x','z'],default=['f','h'])
    parser.add_argument('--case',nargs='+',choices=[c.name for c in CASES+ADDITIONAL],default=['baseline'])
    parser.add_argument('--ratio',type=float,default=.5)
    parser.add_argument('--stop',type=int,default=2400)
    parser.add_argument('--threads',type=int,default=6)
    parser.add_argument('--out',type=Path,default=HERE/'records')
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for grid in args.grid:
        for name in args.case:
            run(grid,next(c for c in CASES+ADDITIONAL if c.name==name),args.ratio,args.stop,args.threads,args.out)
