"""Measure the incoming common phase at three fixed peak separations."""
import argparse
from pathlib import Path
import tempfile

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates
from launch import CASES, ADDITIONAL, HERE, GPU, make_layers, write_arrays

FREQUENCY = 1.6845*np.sqrt(1-.123**2)


def record(grid, case, out, close_pass=False):
    prefix='pericentre' if close_pass else 'encounter'
    # The Metal kernel advances in groups of four steps on each spatial mesh.
    cadence={'h':.2,'f':2/15}[grid] if close_pass else .4
    stop=200 if close_pass else 180
    target=out/f'{prefix}-{grid}-{case.name}.npz'
    if target.exists():
        return
    x,y,dx,dt,beta,relax,q,old=make_layers(grid,case)
    ix=np.where((x>(-22 if close_pass else -6))&(x<(22 if close_pass else 19)))[0]
    iy=np.where((y>(-25 if close_pass else -3))&(y<(30 if close_pass else 27)))[0]
    dxdy=np.array([y[iy[0]+1],x[ix[0]+1]])
    rows=[]
    with tempfile.TemporaryDirectory() as scratch:
        gpu=GPU(scratch,grid,q,old,relax,dx,dt,False)
        last=round(stop/cadence)
        for i in range(last+1):
            parts=gpu.parts(iy[:,None],ix[None,:])
            field=parts[:,:,0]+parts[:,:,2]
            jump=parts[:,:,1]+parts[:,:,3]
            u=field[1:-1,1:-1]
            lap=(field[:-2,1:-1]+field[2:,1:-1]+field[1:-1,:-2]+field[1:-1,2:]-4*u)/dx**2
            vel=jump[1:-1,1:-1]/dt+.5*dt*(lap+u*(-3.24+u**2*(.30-.03*u**2)))
            density=gaussian_filter(u**2+(vel/FREQUENCY)**2,1/dx)
            if not rows:
                centre=np.array([20.,11.89/2])
            else:
                centre=np.array(rows[-1][1:3])
            expected=np.rint((centre-dxdy)/dx).astype(int)
            pad=round(2.5/dx)
            lo=np.maximum(2,expected-pad)
            hi=np.minimum(np.array(density.shape)-2,expected+pad+1)
            search=density[lo[0]:hi[0],lo[1]:hi[1]]
            peak=lo+np.array(np.unravel_index(np.argmax(search),search.shape))
            row,col=peak
            z=density[row-1:row+2,col-1:col+2]
            grad=np.array([z[2,1]-z[0,1],z[1,2]-z[1,0]])/2
            cross=(z[2,2]-z[2,0]-z[0,2]+z[0,0])/4
            hes=np.array([[z[2,1]+z[0,1]-2*z[1,1],cross],
                          [cross,z[1,2]+z[1,0]-2*z[1,1]]])
            correction=np.zeros(2)
            if np.linalg.eigvalsh(hes).max()<0:
                correction=np.clip(np.linalg.solve(hes,-grad),-0.75,.75)
            sub=peak+correction
            cy,cx=dxdy+dx*sub
            signed=map_coordinates(u,sub[:,None],order=1)[0]
            rows.append([i*cadence,cy,cx,signed])
            if i<last:
                gpu.step(round(cadence/dt))
    write_arrays(target,rows=rows,columns=['t','upper_y','upper_x','upper_field'],
                 grid=grid,case=case.name,phase_input=case.phase)


def phase_at(t, field, stamp):
    measured={}
    for cycles in (3,5,7):
        halfwidth=cycles*np.pi/FREQUENCY
        keep=abs(t-stamp)<halfwidth
        tau=t[keep]-stamp
        weight=.5+.5*np.cos(np.pi*tau/halfwidth)
        signal=np.sum(weight*field[keep]*np.exp(-1j*FREQUENCY*tau))
        measured[str(cycles)]=float(np.rad2deg(np.angle(signal)))
    return {'time':float(stamp),'phase_deg':measured}


def phases(path):
    with np.load(path) as z:
        t,y,x,field=z['rows'].T
    cadence=t[1]-t[0]
    # These centred launches have inversion-related lobes on the full grid.
    separation=gaussian_filter1d(2*np.hypot(x,y),1.5/cadence)
    result={}
    for radius in (22,20,18):
        crossings=np.flatnonzero((separation[:-1]>radius)&(separation[1:]<=radius))
        if len(crossings):
            i=crossings[0]
            stamp=t[i]+cadence*(separation[i]-radius)/(separation[i]-separation[i+1])
            result[str(radius)]=phase_at(t,field,stamp)
    fits={}
    for start,end in ((10,40),(20,50),(20,60),(30,60)):
        keep=(t>=start)&(t<=end)
        fits[f'{start}-{end}']={'inward_y':float(-np.polyfit(t[keep],y[keep],1)[0]),
                               'transverse_x':float(np.polyfit(t[keep],x[keep],1)[0])}
    result['incoming_velocity']=fits
    return result


def closest_pass(path):
    """Measure phase at the first separation minimum and at a transverse crossing."""
    with np.load(path) as data:
        t,y,x,field=data['rows'].T
    cadence=t[1]-t[0]
    raw=2*np.hypot(x,y)
    near=np.flatnonzero((t>=145)&(t<=180))
    report={}
    for width in (1.5,2.25,3.,4.):
        sep=gaussian_filter1d(raw,width/cadence)
        i=near[np.argmin(sep[near])]
        left,right=sep[i-1]-sep[i],sep[i+1]-sep[i]
        offset=.5*(left-right)/(left+right)
        assert abs(offset)<=.5
        at_min=phase_at(t,field,t[i]+cadence*offset)
        at_min['separation']=float(sep[i]-.25*(left-right)*offset)
        smoothed_y=gaussian_filter1d(y,width/cadence)
        j=np.flatnonzero((smoothed_y[:-1]>0)&(smoothed_y[1:]<=0))[0]
        mid=t[j]+cadence*smoothed_y[j]/(smoothed_y[j]-smoothed_y[j+1])
        report[str(width)]={'minimum':at_min,'midplane':phase_at(t,field,mid)}
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('grid',choices=['h','f'])
    parser.add_argument('--out',type=Path,default=HERE/'records')
    parser.add_argument('--close-pass',action='store_true',help='Use a wide tracking patch and a finer time cadence through first pericentre')
    parser.add_argument('--cases',nargs='+',default=['baseline','fast','fast-corrected','clock-plus','clock-minus','clock-quarter','clock-half','midpoint','slower'])
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for c in CASES+ADDITIONAL:
        if c.name in args.cases:
            record(args.grid,c,args.out,args.close_pass)
            if args.close_pass:
                value=closest_pass(args.out/f'pericentre-{args.grid}-{c.name}.npz')['2.25']['minimum']
            else:
                value=phases(args.out/f'encounter-{args.grid}-{c.name}.npz').get('20')
            print(c.name,value,flush=True)
