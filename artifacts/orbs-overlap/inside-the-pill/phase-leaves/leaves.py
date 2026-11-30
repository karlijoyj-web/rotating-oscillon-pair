"""Measure the lead and the spin on a fresh branch of each saved 80,000 state."""
import argparse
import json
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import fft
from scipy.ndimage import map_coordinates
from scipy.signal.windows import tukey

HERE = Path(__file__).resolve().parent
PILL = HERE.parent
WORKBOOK = PILL.parents[2]/"notebook/workbook/opus/2026-11-30_two-twisted"
sys.dont_write_bytecode = True
sys.path.insert(0, str(PILL))
from replay import collide, kernels, record
from structure import local_fields
sys.path.insert(0, str(WORKBOOK))
import middle_score as ms

DURATION = 320
CADENCE = .1
RADII = np.array([1., 2., 3.])
THETA = 2*np.pi*np.arange(360)/360


def record_center(grid, threads):
    x,y,dx,dt,_,relax,_,_ = collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    with np.load(PILL/f"state-{grid}.npz") as saved:
        assert saved["t"] == 80000
        now,old = saved["q"],saved["old"]
    ix,iy = (np.flatnonzero(abs(v)<12) for v in (x,y))
    xx,yy = np.meshgrid(x[ix],y[iy])
    native_mask = np.hypot(xx,yy) < 11.9
    xt,yt = xx[::2,::2],yy[::2,::2]
    thin_mask = np.hypot(xt,yt) < 11.9
    crop = np.s_[iy[0]:iy[-1]+3,ix[0]:ix[-1]+3]
    inside = np.s_[iy[0]+1:iy[-1]+2,ix[0]+1:ix[-1]+2]
    t = CADENCE*np.arange(round(DURATION/CADENCE))
    thin = np.empty((len(t),*xt.shape),np.float32)
    exact, sampled_spin = np.empty(len(t)),np.empty(len(t))
    ring_qp = np.empty((len(t),4,128,2),np.float32)
    record.RADII,record.N_ANGLE = np.r_[0.,RADII],128
    steps = round(CADENCE/dt)
    assert np.isclose(steps*dt,CADENCE)
    with tempfile.TemporaryDirectory() as tmp:
        lib,forward = kernels(tmp)
        mic = record.observer(lib,x,y,dx,dt)
        for i in range(len(t)):
            q,p,_,gx,gy = local_fields(now[crop],old[inside],dx,dt)
            exact[i] = (-p*(xx*gy-yy*gx))[native_mask].sum()*dx**2
            qt,pt = q[::2,::2],p[::2,::2]
            sy,sx = np.gradient(qt,2*dx,2*dx)
            sampled_spin[i] = (-pt*(xt*sy-yt*sx))[thin_mask].sum()*(2*dx)**2
            thin[i] = qt
            ring_qp[i] = mic(now,old)[:,:,[0,2]]
            if i+1 < len(t):
                forward(now,old,relax,len(x),len(y),steps,dt,dx,threads)
                if steps%2:
                    now,old = old,now
    return t,thin,exact,sampled_spin,ring_qp,xt[0],yt[:,0]


def angular_gradient(z, xx, yy, spacing):
    gy,gx = np.gradient(z,spacing,spacing)
    return xx*gy-yy*gx


def ring_shape(z, ref, bar, coords):
    ring = map_coordinates(z,coords,order=1,mode="nearest")
    phase = np.angle(ring*ref.conjugate())
    c = np.fft.rfft(phase,axis=1)/len(THETA)
    half_swing = 2*np.abs(c[:,2])
    leaf = -.5*np.angle(c[:,2])
    off_bar = .5*np.angle(np.exp(2j*(leaf-bar)))
    winding = np.angle(np.roll(ring,-1,axis=1)*ring.conj()).sum(axis=1)/(2*np.pi)
    mode_share = 2*abs(c[:,2])**2/np.var(phase,axis=1)
    return half_swing,off_bar,winding,mode_share,1+np.argmax(abs(c[:,1:]),axis=1)


def percentiles(v):
    return np.percentile(v,[0,50,100],axis=0).tolist()


def matched(t,thin,exact,sampled,ring_qp,x,y):
    th = t[::5]
    z = ms.band(thin[::5].astype(float),.5)
    indices = np.arange(len(th)//8,7*len(th)//8,2)
    mid = len(th)//2
    center = (int(np.argmin(abs(y))),int(np.argmin(abs(x))))
    zc = z[:,center[0],center[1]]
    use = slice(len(th)//8,7*len(th)//8)
    pitch = float(np.polyfit(th[use],np.unwrap(np.angle(zc))[use],1)[0])
    xx,yy = np.meshgrid(x,y)
    h = x[1]-x[0]
    mask = np.hypot(xx,yy)<11.9
    coords = np.array([(RADII[:,None]*np.sin(THETA)-y[0])/h,
                       (RADII[:,None]*np.cos(THETA)-x[0])/h])
    shapes,arrows,axes,aspect = [],[],[],[]
    for i in indices:
        a2 = np.abs(z[i])**2
        bar,major,minor = ms.long_axis(np.where(a2>.25*a2.max(),a2,0),x,y)
        axes.append(bar)
        aspect.append(major/minor)
        shapes.append(ring_shape(z[i],zc[i],bar,coords))
        ell = -.5*pitch*np.imag(z[i].conj()*angular_gradient(z[i],xx,yy,h))
        arrows.append(ell[mask].sum()*h**2)
    turn = float(np.polyfit(th[indices],np.unwrap(2*np.asarray(axes))/2,1)[0])
    half,offset,winding,purity,dominant = [np.array(q) for q in zip(*shapes)]
    p2p = 2*half
    ratio = p2p/(pitch*abs(turn)*RADII**2)
    raw_z = ring_qp[:,:,:,0].astype(float)-1j*ring_qp[:,:,:,1]/pitch
    raw_relative = np.angle(raw_z[:,1:]*raw_z[:,0:1,0:1].conj())
    mid_row = int(np.flatnonzero(indices==mid)[0])
    strong = abs(z[mid])
    ref = zc[mid]
    early = {}
    for age in (1000,20000):
        saved = json.loads((WORKBOOK/f"middle_measure_{age}.json").read_text())
        early[str(age)] = {
            "aspect":saved["long_over_short"],
            "measured_over_rule_at_2":saved["round_the_centre"]["2.0"]["twofold_peak_to_peak"]/
                (saved["pitch_centre"]*abs(saved["turning"])*4),
        }
    return {
        "phase_method":"1.2 to 2.4 positive-frequency band, 320 units at cadence 0.5",
        "spin_aperture":11.9,"radii":RADII.tolist(),"pitch":pitch,"signed_turning":turn,
        "timestamp":80000+float(th[mid]),"snapshot_semiamplitude_degrees":np.rad2deg(half[mid_row]).tolist(),
        "median_semiamplitude_degrees":np.rad2deg(np.median(half,axis=0)).tolist(),
        "semiamplitude_degrees_ranges":percentiles(np.rad2deg(half)),
        "median_peak_to_peak_radians":np.median(p2p,axis=0).tolist(),
        "predicted_semiamplitude_degrees":np.rad2deg(.5*pitch*abs(turn)*RADII**2).tolist(),
        "median_measured_over_rule":np.median(ratio,axis=0).tolist(),
        "snapshot_measured_over_rule":ratio[mid_row].tolist(),
        "exponent_log_fit":float(np.polyfit(np.log(RADII),np.log(np.median(half,axis=0)),1)[0]),
        "ccw_leading_leaf_offset_degrees":percentiles(np.rad2deg(offset)),
        "minimum_angular_variance_share_m2":purity.min(axis=0).tolist(),
        "unique_dominant_orders":np.unique(dominant).tolist(),"max_abs_winding":float(abs(winding).max()),
        "instantaneous_clock_max_abs_deg":np.rad2deg(np.max(abs(raw_relative[400:2800]),axis=(0,2))).tolist(),
        "snapshot_lead_spin":float(arrows[mid_row]),"snapshot_exact_spin":float(exact[5*mid]),
        "snapshot_fraction_of_exact":float(arrows[mid_row]/exact[5*mid]),
        "ratio_of_mean_spins":float(np.mean(arrows)/np.mean(exact[5*indices])),
        "same_times_ratio_range":percentiles(np.array(arrows)/exact[5*indices]),
        "thin_exact_fraction_of_native":float(np.mean(sampled[5*indices])/np.mean(exact[5*indices])),
        "aspect_ratio_median":float(np.median(aspect)),"reference_earlier_marks":early,
    }, {"x":x,"y":y,"A":strong,"phase":np.angle(z[mid]*ref.conjugate()),"bar":axes[mid_row],
        "radius":RADII,"ring_phase":np.angle(map_coordinates(z[mid],coords,order=1)*ref.conjugate()),
        "semiamplitude":half[mid_row],"t":th[indices],"exact":exact[5*indices],"lead":arrows}


def narrow_bands(frames,spacing,times_of_interest,bands):
    n,ny,nx = frames.shape
    w = 2*np.pi*fft.rfftfreq(n,spacing)
    taper = tukey(n,.2)[:,None,None]
    indices = np.rint(times_of_interest/spacing).astype(int)
    assert np.allclose(indices*spacing,times_of_interest)
    pairs = [(np.empty((len(indices),ny,nx),complex),np.empty((len(indices),ny,nx),complex)) for _ in bands]
    for first in range(0,ny,8):
        rows = slice(first,min(first+8,ny))
        spec = fft.rfft(frames[:,rows].astype(float)*taper,axis=0,workers=1)
        for (lo,hi),(field,velocity) in zip(bands,pairs):
            kept = np.flatnonzero((w>=lo)&(w<=hi))
            spectrum = np.zeros((n,spec.shape[1],nx),complex)
            spectrum[kept] = 2*spec[kept]
            field[:,rows] = fft.ifft(spectrum,axis=0,workers=1)[indices]
            spectrum[kept] *= 1j*w[kept,None,None]
            velocity[:,rows] = fft.ifft(spectrum,axis=0,workers=1)[indices]
    return pairs


def account(t,thin,exact,sampled,x,y,pitch):
    # Samples every two time units over 240 units keep storage small and
    # cover the fast beat and a full bar rotation. Compare on these exact times.
    times = np.arange(40.,280.,2.)
    raw_idx = np.rint(times/CADENCE).astype(int)
    bands = [(1.2,2.4),(4.35,5.75),(7.4,9.35)]
    parts = narrow_bands(thin[::2],.2,times,bands)
    xx,yy=np.meshgrid(x,y)
    h=x[1]-x[0]
    disk=np.hypot(xx,yy)<11.9
    exact_mean=float(exact[raw_idx].mean())
    direct_thin=float(sampled[raw_idx].mean())
    totals=[]
    for (lo,hi),(z,zt) in zip(bands,parts):
        accum=[]
        for v,vt in zip(z,zt):
            angular=angular_gradient(v,xx,yy,h)
            gt=v.conj()*vt
            gs=v.conj()*angular
            power=np.abs(v)**2
            def integral(a):
                return a[disk].sum()*h**2
            # The division only matters where the field carries resolved weight.
            # A floor far below the in-disk amplitudes handles accidental zeros.
            power=np.maximum(power,1.e-30)
            lead=integral(-.5*pitch*gs.imag)
            envelope=integral(-.5*gt.real*gs.real/power)
            phase_speed=integral(-.5*(gt.imag/power-pitch)*gs.imag)
            full=integral(-.5*(vt.conj()*angular).real)
            accum.append([lead,envelope,phase_speed,full])
        lead,envelope,phase_speed,full=np.mean(accum,axis=0)
        assert np.isclose(lead+envelope+phase_speed,full,atol=1.e-10)
        totals.append({"band":[lo,hi],"lead_pct_native":100*lead/exact_mean,
                       "envelope_amplitude_pct_native":100*envelope/exact_mean,
                       "local_frequency_correction_pct_native":100*phase_speed/exact_mean,
                       "band_total_pct_native":100*full/exact_mean})
    return {"time_start":times[0],"time_stop":times[-1],"aperture":11.9,"samples":len(times),
            "exact_native_spin_mean":exact_mean,"thin_direct_pct_native":100*direct_thin/exact_mean,
            "positive_frequency_bands":totals,
            "sum_bands_pct_native":sum(a["band_total_pct_native"] for a in totals)}


def main(grid,threads):
    t,thin,exact,sampled,ring,x,y=record_center(grid,threads)
    match,maps=matched(t,thin,exact,sampled,ring,x,y)
    budget=account(t,thin,exact,sampled,x,y,match["pitch"])
    out={"grid":grid,"age":80000,"matched":match,"spin_budget":budget}
    (HERE/f"leaves-{grid}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    np.savez_compressed(HERE/f"leaves-{grid}.npz",**maps)
    print(grid,match["median_semiamplitude_degrees"],match["median_measured_over_rule"],
          match["snapshot_fraction_of_exact"],budget["sum_bands_pct_native"],flush=True)


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("grid",choices=("f","h"))
    parser.add_argument("--threads",type=int,default=3)
    args=parser.parse_args()
    main(args.grid,args.threads)
