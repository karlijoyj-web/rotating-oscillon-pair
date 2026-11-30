"""Unforced wide-room restart with distant receivers and a quiet initial exterior."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
import time

import numpy as np
from scipy.special import hankel1,hankel2
sys.dont_write_bytecode=True
from accelerated import GPU
from continue_wave import HERE,Core,atomic_npz
from replay import collide,record
from listen import localized_pitch


class Rings:
    def __init__(self,x,dx,radii):
        self.radii=np.asarray(radii)
        theta=np.arange(256)*2*np.pi/256
        self.co,self.si=np.cos(theta),np.sin(theta)
        xi=(self.radii[:,None]*self.co-x[0])/dx
        yi=(self.radii[:,None]*self.si-x[0])/dx
        ix,iy=np.floor(xi).astype(int),np.floor(yi).astype(int)
        wx,dwx=record.weights(xi-ix)
        wy,dwy=record.weights(yi-iy)
        self.ix=ix[:,:,None,None]+np.arange(-1,3)[None,None,None,:]
        self.iy=iy[:,:,None,None]+np.arange(-1,3)[None,None,:,None]
        self.w=wy[:,:,:,None]*wx[:,:,None,:]
        self.gx=wy[:,:,:,None]*dwx[:,:,None,:]/dx
        self.gy=dwy[:,:,:,None]*wx[:,:,None,:]/dx

    def sample(self,gpu):
        parts=gpu.parts(self.iy,self.ix)
        q=parts[:,:,:,:,0]+parts[:,:,:,:,2]
        u=np.einsum("ijkl,ijkl->ij",self.w,q)
        gx=np.einsum("ijkl,ijkl->ij",self.gx,q)
        gy=np.einsum("ijkl,ijkl->ij",self.gy,q)
        dr=self.co*gx+self.si*gy
        da=self.radii[:,None]*(self.co*gy-self.si*gx)
        values=np.stack([u,dr,da],axis=2)
        modes=np.fft.rfft(values,axis=1)[:,:17,:]/len(self.co)
        flux=2*np.pi*self.radii*(dr*da).mean(axis=1)
        return modes,flux


def branch(grid,age,half_size,settle,duration,absorber="square"):
    src=HERE/"gpu-runs"/f"state-{grid}-{age}.npz"
    output=HERE/"wide-runs"
    output.mkdir(exist_ok=True)
    with np.load(src) as d:
        q0,old0,dx,dt=d["q"][1:-1,1:-1],d["old"][1:-1,1:-1],float(d["dx"]),float(d["dt"])
    n=round(2*half_size/dx)
    x=(np.arange(n)+.5-n/2)*dx
    sy,sx=q0.shape
    oy,ox=(n-sy)//2,(n-sx)//2
    if min(oy,ox)<0: raise ValueError("Wide square must enclose both axes of the original room")
    inside=np.s_[oy+1:oy+1+sy,ox+1:ox+1+sx]
    radius=np.hypot(x[oy:oy+sy,None],x[None,ox:ox+sx])
    taper=.5+.5*np.cos(np.pi*np.clip((radius-40)/12,0,1))
    q=np.zeros((n+2,n+2));old=np.zeros_like(q)
    q[inside]=q0*taper;old[inside]=old0*taper
    if absorber=="square":
        drag=np.clip((abs(x)-(half_size-22))/22,0,1)**2
        damping=.6*(drag[:,None]+drag[None,:])
    else:
        radius=np.hypot(x[:,None],x[None,:])
        damping=.6*np.clip((radius-(half_size-22))/22,0,1)**2
        if absorber=="soft-circle":
            damping+=.012*np.clip((radius-(half_size-135))/113,0,1)**4
    relax=np.pad(1/(1+.5*dt*damping),1,mode="edge")
    rlist=np.array([24.,32.,40.,64.,88.,112.,136.,160.,184.,208.,224.])
    radii=rlist[rlist<half_size-26]
    ring=Rings(x,dx,radii)
    ic=np.flatnonzero(abs(x)<17)
    core=Core(x[ic],x[ic],dx,dt)
    name=f"wide-{grid}-{age}-R{half_size}"+("" if absorber=="square" else "-"+absorber)
    t0=time.monotonic()
    with tempfile.TemporaryDirectory() as tmp:
        gpu=GPU(tmp,grid,q,old,relax,dx,dt,True)
        del q,old,q0,old0,relax
        trajectory=[]
        for t in range(0,settle+1,100):
            a,b=gpu.read(ic,ic)
            trajectory.append((t,*core.read(a,b)))
            if t<settle: gpu.step(round(100/dt))
            if t%2000==0: print(name,"settling",t,round(time.monotonic()-t0,1),"s",flush=True)
        cadence=.8
        steps=round(cadence/dt)
        assert steps%4==0 and np.isclose(steps*dt,cadence)
        t=np.arange(round(duration/cadence)+1)*cadence
        coeff=np.empty((len(t),len(radii),17,3),complex)
        direct=np.empty((len(t),len(radii)))
        for i,elapsed in enumerate(t):
            coeff[i],direct[i]=ring.sample(gpu)
            if i%10==0:
                a,b=gpu.read(ic,ic)
                if i: trajectory.append((settle+elapsed,*core.read(a,b)))
            if i<len(t)-1: gpu.step(steps)
    atomic_npz(output/f"{name}.npz",t=t,coeff=coeff,direct=direct,radii=radii,
               core=np.asarray(trajectory),age=age,settle=settle,cadence=cadence,dx=dx,dt=dt,absorber=absorber)
    print(name,"complete",round(time.monotonic()-t0,1),"s",flush=True)
    return output/f"{name}.npz"


def score(path):
    with np.load(path) as d:
        t,r,c,J,core=d["t"],d["radii"],d["coeff"],d["direct"],d["core"]
        dt,age,settle=float(d["dt"]),int(d["age"]),int(d["settle"])
        absorber=str(d["absorber"]) if "absorber" in d else "square"
    w=np.hanning(len(t));w=w/w.sum()
    result={}
    for m in (4,6):
        u,dr,da=c[:,:,m,:].transpose(2,0,1)
        first=localized_pitch(t,u[:,0],1.800 if m==4 else 1.861,.009)
        carrier=w*np.exp(-1j*first*t)
        wave=carrier@u
        slope=carrier@dr
        jt=4*np.pi*r*(slope*(carrier@da).conj()).real
        halves=[]
        for interval in (t<=t[-1]/2,t>=t[-1]/2):
            local=np.hanning(interval.sum());local/=local.sum()
            wavelet=local*np.exp(-1j*first*t[interval])
            angular=wavelet@da[interval]
            gradient=wavelet@dr[interval]
            halves.append((4*np.pi*r*(gradient*angular.conj()).real).tolist())
        neighbors=[]
        for offset in (-.016,-.012,.012,.016):
            neighbors.append(abs((w*np.exp(-1j*(first+offset)*t))@u))
        result[str(m)]=dict(pitch_at_24=first,grid_threshold=2*np.arcsin(.9*dt)/dt,
             amplitudes=abs(wave).tolist(),phase_deg=np.rad2deg(np.unwrap(np.angle(wave/wave[0]))).tolist(),
             carrier_flux=jt.tolist(),direct_flux=(w@J).tolist(),
             carrier_flux_fraction=(jt/(w@J)).tolist(),phase_slope=(slope/wave).imag.tolist(),
             carrier_flux_half_windows=halves,neighbor_rms_over_carrier=(
                 np.sqrt(np.mean(np.array(neighbors)**2,axis=0))/abs(wave)).tolist())
        other=carrier.conj()
        partner_flux=4*np.pi*r*((other@dr)*(other@da).conj()).real
        result[str(m)]["opposite_rotation_flux_same_pitch"]=partner_flux.tolist()
        result[str(m)]["two_sense_flux_fraction"]=((jt+partner_flux)/(w@J)).tolist()
        if m==4:
            result[str(m)]["amplitude_by_spatial_order_at_same_pitch"]={str(order):abs(carrier@c[:,:,order,0]).tolist()
                for order in (0,2,4,6,8)}
        k2=(2*np.sin(first*dt/2)/dt)**2-1.8**2
        far=r>=112
        if k2>0 and far.sum()>=3:
            k=np.sqrt(k2)
            design=np.column_stack([hankel2(m,k*r[far]),hankel1(m,k*r[far])])
            outward,inward=np.linalg.lstsq(design,wave[far],rcond=None)[0]
            fitted=design@np.array([outward,inward])
            result[str(m)]["far_exterior_fit"]=dict(radii=r[far].tolist(),wave_number=k,
                incoming_over_outgoing=abs(inward/outward),
                relative_complex_field_residual=np.linalg.norm(fitted-wave[far])/np.linalg.norm(wave[far]),
                fitted_signed_flux=-8*m*(abs(outward)**2-abs(inward)**2),
                pure_outgoing_flux_from_24=-8*m*abs(wave[0]/hankel2(m,k*r[0]))**2)
    output=dict(source_age=age,settle=settle,window=t[-1],absorber=absorber,radii=r.tolist(),modes=result,
                spin_before=core[0,2],spin_after=core[-1,2],energy_before=core[0,1],energy_after=core[-1,1])
    grid=path.stem.split("-")[1]
    stop=age+int(2000*np.ceil((settle+t[-1])/2000))
    tracks=[HERE/"gpu-runs"/f"track-{grid}-{end}.npz" for end in range(age+2000,stop+1,2000)]
    if all(p.exists() for p in tracks):
        main=[]
        for track in tracks:
            with np.load(track) as d:
                rows=d["rows"]
                main.extend(rows if not main else rows[1:])
        regular=np.arange(0,settle+t[-1]+1,20)
        def fixed_clock(rows,offset):
            clock,energy,spin,re,im,inertia,_=np.asarray(rows).T
            ell=abs(re+1j*im)/inertia
            return np.array([np.interp(regular,clock-offset,v) for v in
                (energy,spin,np.sqrt((1+ell)/(1-ell)))])
        original=fixed_clock(main,age)
        wide=fixed_clock(core,0)
        early=regular<=1000; late=regular>=regular[-1]-1000
        output["trajectory_comparison"]=dict(regular_cadence=20,elapsed=regular[-1],
            original_spin_retained=original[1,late].mean()/original[1,early].mean(),
            wide_spin_retained=wide[1,late].mean()/wide[1,early].mean(),
            original_final_width_ratio=original[2,late].mean(),wide_final_width_ratio=wide[2,late].mean(),
            original_final_energy=original[0,late].mean(),wide_final_energy=wide[0,late].mean())
    path.with_suffix(".json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    print("wide fourfold",result["4"]["pitch_at_24"],"far flux",result["4"]["carrier_flux"][-1],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("grid",choices=("f","h"));p.add_argument("age",type=int)
    p.add_argument("--half-size",type=int,default=240);p.add_argument("--settle",type=int,default=24000)
    p.add_argument("--duration",type=int,default=4000)
    p.add_argument("--absorber",choices=("square","circle","soft-circle"),default="square")
    a=p.parse_args()
    score(branch(a.grid,a.age,a.half_size,a.settle,a.duration,a.absorber))
