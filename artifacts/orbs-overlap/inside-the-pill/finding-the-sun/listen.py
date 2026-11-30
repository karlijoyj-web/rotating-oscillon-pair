"""Listen to a saved state and measure its shape on complete fast beats."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize_scalar

sys.dont_write_bytecode = True
from continue_wave import BASE, HERE, Core, atomic_npz
from replay import collide, kernels, record
from score import cycle_means, strongest_line, upward

RADII = np.array([16., 24., 32., 40., 48.])
DT = .2


def localized_pitch(t, values, centers, width):
    """Resolve a local maximum by scanning before optimizing its nearest bracket."""
    t = t-t[0]
    weights = np.hanning(len(t))
    samples = weights*values
    grid = np.linspace(centers-width, centers+width, max(41, int(12*width*t[-1]/np.pi)+1))
    amp = np.array([abs(np.dot(samples, np.exp(-1j*v*t))) for v in grid])
    index = int(np.argmax(amp))
    if index == 0 or index == len(grid)-1:
        raise ValueError(f"Line at the edge of its bracket around {centers}")
    return float(minimize_scalar(lambda v: -abs(np.dot(samples, np.exp(-1j*v*t))),
                                 bounds=(grid[index-1],grid[index+1]),method="bounded",
                                 options={"xatol": 1.e-12}).x)


def listen(grid, age, threads, root, duration):
    x,y,dx,dt,beta,relax,now,old = collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    launch = collide.measure(now,old,beta,x,y,dx,dt,round(collide.BLOCK/dx))[0]
    checkpoint = BASE/f"state-{grid}.npz" if age == 80000 else root/f"state-{grid}-{age}.npz"
    with np.load(checkpoint) as d:
        assert int(d["t"]) == age
        now,old = d["q"],d["old"]
    core = Core(x,y,dx,dt)
    clock = np.arange(round(duration/DT)+1)*DT
    record.RADII,record.N_ANGLE = RADII,256
    steps = round(DT/dt)
    assert np.isclose(steps*dt,DT)
    ang_width = 17
    fields = np.empty((len(clock),len(RADII),4,ang_width),dtype=np.complex128)
    direct = np.empty((len(clock),len(RADII),2))
    center = np.empty(len(clock))
    marks,core_series,maps = [],[],[]
    axis = np.linspace(-10,10,251)
    xx,yy = np.meshgrid(axis,axis)
    mx,my = len(x)//2,len(y)//2
    with tempfile.TemporaryDirectory() as tmp:
        lib,forward = kernels(tmp)
        mic = record.observer(lib,x,y,dx,dt)
        for i,t in enumerate(clock):
            values = mic(now,old)[:,:,:4]
            u,dr,p,da = values.transpose(2,0,1)
            direct[i,:,0] = 2*np.pi*RADII*(dr*da).mean(axis=1)
            direct[i,:,1] = -2*np.pi*RADII*(p*dr).mean(axis=1)
            fields[i] = (np.fft.rfft(values,axis=1)[:,:ang_width,:]/record.N_ANGLE).transpose(0,2,1)
            center[i] = now[my:my+2,mx:mx+2].mean()
            if i%5 == 0:
                marks.append(t)
                core_series.append(core.read(now,old))
            if t <= 24:
                density,quadrupole = core.read(now,old,with_map=True)
                angle = .5*np.angle(quadrupole)
                rx = xx*np.cos(angle)-yy*np.sin(angle)
                ry = xx*np.sin(angle)+yy*np.cos(angle)
                maps.append(map_coordinates(density,[(ry-core.y[0,0])/dx,(rx-core.x[0,0])/dx],order=3))
            if i < len(clock)-1:
                forward(now,old,relax,len(x),len(y),steps,dt,dx,threads)
                if steps%2:
                    now,old=old,now
    tcore=np.asarray(marks)
    E,J,re,im,I,_=np.array(core_series).T
    moment=re+1j*im
    ellipticity=abs(moment)/I
    bar=.5*np.unwrap(np.angle(moment))
    rate=abs(np.polyfit(tcore,bar,1)[0])
    pitch=strongest_line(clock,center,True)
    omega4=pitch+4*rate
    halves=[]
    for segment in (slice(0,len(clock)//2+1),slice(len(clock)//2,None)):
        tt=clock[segment]
        pick=(tcore>=tt[0])&(tcore<=tt[-1])
        halves.append(strongest_line(tt,center[segment],True)+4*abs(np.polyfit(tcore[pick],bar[pick],1)[0]))
    weights=np.hanning(len(clock)); weights/=weights.sum()
    gross=np.tensordot(weights,direct,axes=(0,0))
    u,dr,p,da=fields.transpose(2,0,1,3)
    gain=2*np.pi*RADII[:,None]*np.where(np.arange(ang_width)==0,1.,2.)
    spin_flux=gain*np.tensordot(weights,(dr*da.conj()).real,axes=(0,0))
    energy_flux=-gain*np.tensordot(weights,(p*dr.conj()).real,axes=(0,0))
    i24,i32,i40=(int(np.flatnonzero(RADII==r).item()) for r in (24,32,40))
    modes={}
    for m in (4,6,8):
        line=pitch+m*rate
        carrier=weights*np.exp(-1j*line*clock)
        wave=carrier@u[:,:,m]
        radial_derivative=carrier@dr[:,:,m]
        angular_derivative=carrier@da[:,:,m]
        velocity=carrier@p[:,:,m]
        slope=radial_derivative/wave
        j_line=4*np.pi*RADII*(radial_derivative*angular_derivative.conj()).real
        e_line=-4*np.pi*RADII*(velocity*radial_derivative.conj()).real
        measured=localized_pitch(clock,u[:,i24,m],line,.012)
        modes[str(m)]=dict(prediction=line,measured_at_24=measured,amplitude_at_24=float(abs(wave[i24])),
                           power_32_over_24=float(abs(wave[i32]/wave[i24])**2),
                           absv_by_radius=np.abs(wave).tolist(),
                           relative_phase_degrees=np.rad2deg(np.unwrap(np.angle(wave/wave[i24]))).tolist(),
                           carrier_spin_flux=j_line.tolist(),carrier_energy_flux=e_line.tolist(),
                           carrier_spin_share_at_40=float(j_line[i40]/gross[i40,0]),
                           radial_phase_slope_at_40=float(slope[i40].imag),
                           angular_flux_fraction_at_40=float(spin_flux[i40,m]/gross[i40,0]),
                           energy_flux_fraction_at_40=float(energy_flux[i40,m]/gross[i40,1]))
    spectral={}
    freq=2*np.pi*np.fft.fftfreq(len(clock),DT)
    # The square-root window makes Parseval recover the same Hann-weighted
    # mean stress as the direct space-time measurement.
    taper=np.sqrt(weights)[:,None]
    def fft40(v):
        return np.fft.fft(taper*v[:,i40,:],axis=0)/np.sqrt(len(clock))
    gradient,angular,momentum=(fft40(a) for a in (dr,da,p))
    spec_j=(gradient*angular.conj()).real*gain[i40]
    spec_e=-(momentum*gradient.conj()).real*gain[i40]
    for name,band in (("fundamental",(1.2,2.4)),("third",(4.4,5.7)),("fifth",(7.6,9.2))):
        pick=(abs(freq)>=band[0])&(abs(freq)<=band[1])
        spectral[name]=dict(absolute_frequency_band=band,
            fraction_of_total_energy_flux=float(spec_e[pick].sum()/gross[i40,1]),
            fraction_of_total_spin_flux=float(spec_j[pick].sum()/gross[i40,0]),
            fourfold_positive_frequency_spin_fraction=float(spec_j[pick&(freq>0),4].sum()/gross[i40,0]),
            fourfold_negative_frequency_spin_fraction=float(spec_j[pick&(freq<0),4].sum()/gross[i40,0]))
    ts=clock[:len(maps)]
    edges=upward(ts,center[:len(maps)])
    picture=cycle_means(ts,np.array(maps),edges).mean(axis=0)
    mid=len(axis)//2
    iy,ix=np.unravel_index(np.argmax(picture[:,mid:]),picture[:,mid:].shape)
    peak=picture[iy,ix+mid]
    atomic_npz(root/f"picture-{grid}-{age}.npz",axis=axis,density=picture)
    output=dict(age=age,grid=grid,dx=dx,dt=dt,window=duration,continuum_cutoff=1.8,
        mesh_cutoff=2*np.arcsin(1.8*dt/2)/dt,center_pitch=pitch,bar_rate=rate,
        fourfold_from_clocks=omega4,fourfold_half_windows=halves,center_cycles_for_map=len(edges)-1,
        launch_energy=launch[0],launch_spin=launch[5],energy_fraction=E.mean()/launch[0],
        spin_fraction=J.mean()/launch[5],shape_ratio=np.sqrt((1+ellipticity)/(1-ellipticity)).mean(),
        center_ratio=float(picture[mid,mid]/peak),positive_peak_xy=[axis[mid+ix],axis[iy]],
        curvature_along_bar=float((picture[mid,mid+5]+picture[mid,mid-5]-2*picture[mid,mid])/(axis[mid+5]**2)),
        center_amplitude=float(.5*np.ptp(center)),radii=RADII.tolist(),modes=modes,frequency_bands=spectral,
        angular_flux_at_radii=gross[:,0].tolist(),energy_flux_at_radii=gross[:,1].tolist(),
        angular_mode_closure_at_40=spin_flux[i40].sum()/gross[i40,0]-1,
        energy_mode_closure_at_40=energy_flux[i40].sum()/gross[i40,1]-1)
    path=root/f"read-{grid}-{age}.json"
    temp=path.with_suffix(".partial.json")
    temp.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    temp.replace(path)
    print(grid,age,f"fourfold {omega4:.7f}, measured {modes['4']['measured_at_24']:.7f}, "
          f"spin {100*output['spin_fraction']:.3f}%, shape {output['shape_ratio']:.4f}, "
          f"positive peak {output['positive_peak_xy']}",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("ages",nargs="+",type=int)
    p.add_argument("--threads",type=int,default=2)
    p.add_argument("--runs",type=Path,default=HERE/"runs")
    p.add_argument("--duration",type=int,default=640)
    args=p.parse_args()
    for age in args.ages:
        listen(args.grid,age,args.threads,args.runs,args.duration)
