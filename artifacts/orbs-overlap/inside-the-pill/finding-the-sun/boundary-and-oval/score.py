"""Score both finite-time controls from their recorded, unrounded observations."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE=Path(__file__).resolve().parent
BATCH=HERE.parent/"capture-and-spin"/"batch"


def table(path):
    with np.load(path) as d:
        return dict(zip(d["columns"].tolist(),d["rows"].T,strict=True))


def original_five():
    out={}
    for name in ("impact-minus","impact-plus","speed-minus","speed-plus","phase-five"):
        path=BATCH/f"{name}.npz"
        with np.load(path) as d:
            cfg=json.loads(d["config"].item())
            dx,dt,E=float(d["dx"]),float(d["dt"]),float(d["launch"][0])
        assert (cfg["scale"],cfg["grid"],dx,dt)==(1,"h",.1,.025)
        nx,ny=round(128/dx),round(192/dx)
        state=BATCH/f"state-{name}.npz"
        if state.exists():
            with np.load(state) as ck:
                assert ck["q"].shape==(ny+2,nx+2) and ck["t"]==5000
        r=table(path)
        i=np.flatnonzero((r["t"]>250)&(r["Eoutside24"]>=.6*E))[0]
        out[name]=dict(physical_box=[128,192],cells=[nx,ny],dx=dx,dt=dt,
                       strip_onsets=[52,80],first_outside60=r["t"][i],
                       fraction_outside24=r["Eoutside24"][i]/E,
                       box_energy_fraction=r["Ebox"][i]/E,R80=r["R80"][i])
    return out


def boundary(folder):
    out={}
    for scale in (1,2):
        path=folder/f"slower-x{scale}.npz"
        with np.load(path) as z:
            E=float(z["launch_energy"]); strips=z["strips"]
            error=float(z["native_error"]); launch_J=float(z["launch_spin"])
        d=table(path)
        t=d["t"]; late=t>=4000
        separation=np.hypot(d["x_right"]-d["x_left"],d["y_right"]-d["y_left"])
        peak_energy=np.minimum(d["E8_left"],d["E8_right"])/E
        xmax=np.maximum(abs(d["x_left"]),abs(d["x_right"]))
        ymax=np.maximum(abs(d["y_left"]),abs(d["y_right"]))
        clearance=np.minimum(strips[0]-xmax,strips[1]-ymax)
        tracked=(t>=500)&(peak_energy>.2)&(separation>16)
        clear=np.flatnonzero(tracked&(clearance>8))
        assert np.all(np.diff(clear)==1), "Gaps in the tracked outbound arc"
        xhalf=(d["x_right"]-d["x_left"])/2
        common=(t>=600)&(t<=800)
        outside=np.flatnonzero((t>250)&(d["Eoutside24"]>=.6*E))
        readings={}
        for stamp in (620,720,1000,1300,1500,5000):
            i=np.flatnonzero(t==stamp).item()
            readings[int(stamp)]=dict(left=[d["x_left"][i],d["y_left"][i]],
                right=[d["x_right"][i],d["y_right"][i]],separation=separation[i],
                peak_disk_fractions=[d["E8_left"][i]/E,d["E8_right"][i]/E],
                Ebox_fraction=d["Ebox"][i]/E,outside24_fraction=d["Eoutside24"][i]/E,
                strip_energy_fraction=d["Estrips"][i]/E,peak_tracking_reliable=bool(tracked[i]))
        out[scale]=dict(launch_energy=E,launch_J=launch_J,
            strip_onsets=strips.tolist(),first_outside60=t[outside[0]],
            mean_late_fixed16_fraction=d["E16"][late].mean()/E,
            max_late_box_energy_fraction=d["Ebox"][late].max()/E,
            finite_box_escape=bool(len(outside) and d["E16"][late].mean()/E<.25),
            native_field_error=error,first_strong_peak_center_in_strip=t[tracked&(clearance<=0)][0],
            clear_segment=[t[clear[0]],t[clear[-1]]],
            clear_segment_minimum_separation_speed=(np.diff(separation[clear])/np.diff(t[clear])).min(),
            common_600_800_outward_x_speed=np.polyfit(t[common],xhalf[common],1)[0],
            readings=readings)
    a=table(BATCH/"speed-minus.npz"); b=table(folder/"slower-x1.npz"); w=table(folder/"slower-x2.npz")
    np.testing.assert_array_equal(a["t"],b["t"])
    residuals={k:float(np.max(abs(a[k]-b[k]))) for k in ("Ebox","E16","Eoutside24")}
    mask=(b["t"]>=500)&(b["t"]<=800)
    max_position_change=max(np.hypot(b["x_"+side]-w["x_"+side],b["y_"+side]-w["y_"+side])[mask].max()
                            for side in ("left","right"))
    np.testing.assert_allclose(out[1]["launch_energy"],out[2]["launch_energy"],rtol=1e-12)
    np.testing.assert_allclose(out[1]["launch_J"],out[2]["launch_J"],rtol=1e-12)
    return dict(boxes=out,archive_max_abs_discrepancy=residuals,
                max_peak_position_change_t500_800=max_position_change)


def envelope(t,a):
    starts=np.arange(0,6000,200)
    edges=np.r_[np.searchsorted(t,starts),len(t)]
    peaks=np.array([a[left:right].max() for left,right in zip(edges[:-1],edges[1:])])
    return starts+100,peaks


def fit(t,peaks):
    y=np.log(peaks)
    result={}
    for kind,x in (("exponential",t),("power",np.log(t))):
        slope,offset=np.polyfit(x,y,1)
        result[kind]=dict(slope=slope,intercept=offset,
                          rms_log_residual=np.sqrt(np.mean((y-(slope*x+offset))**2)))
    result["constant"]=dict(rms_log_residual=np.std(y),log_amplitude=y.mean())
    return result


def oval(folder,grid):
    out={}
    for name in ("standing","rotating"):
        path=folder/f"oval-{grid}-{name}.npz"
        with np.load(path) as z:
            err=float(z["native_error"])
        d=table(path)
        t,E,J=d["t"],d["E16"],d["J16"]
        q=d["Qreal"]+1j*d["Qimag"]
        a=abs(q)/d["inertia"]
        width=np.sqrt((1+a)/(1-a))
        assert len(t)==7501 and t[0]==0 and t[-1]==6000
        end=t>=5000
        bins,peaks=envelope(t,a)
        out[name]=dict(initial_energy=E[0],initial_width=width[0],initial_J=J[0],
            max_abs_J=abs(J).max(),max_cross_quadrupole_fraction=abs(q.imag/d["inertia"]).max(),
            last_1000_width_range=[width[end].min(),width[end].max()],
            final_1000_min_energy_fraction=E[end].min()/E[0],
            final_1000_mean_energy_fraction=E[end].mean()/E[0],
            round_score=bool(width[end].max()<1.02 and E[end].min()/E[0]>=.8),
            native_field_error=err,bin_centers=bins.tolist(),peak_amplitudes=peaks.tolist(),
            envelope_fits={f"{lo}_{hi}":fit(bins[(bins>=lo)&(bins<hi)],peaks[(bins>=lo)&(bins<hi)])
                           for lo,hi in ((200,6000),(200,3000),(3000,6000))})
        if name=="rotating":
            out[name]["signed_turns"]=np.diff(np.unwrap(np.angle(q))).sum()/(4*np.pi)
        else:
            signed=q.real/d["inertia"]
            smoothed=gaussian_filter1d(signed,1.5/.8)
            switch=np.flatnonzero(np.signbit(smoothed[1:])!=np.signbit(smoothed[:-1]))
            times=t[switch]-smoothed[switch]*(t[switch+1]-t[switch])/(smoothed[switch+1]-smoothed[switch])
            # Each reported sign interval reaches a clear elongation on the opposite axis.
            for lo,hi in zip(times[:-1],times[1:]):
                assert np.max(abs(signed[(t>lo)&(t<hi)]))>.05
            out[name].update(axis_swaps=len(times),first_swap=times[0],
                median_swap_spacing=np.median(np.diff(times)),last_swap=times[-1],
                last_1000_signed_quadrupole_range=[signed[end].min(),signed[end].max()])
    seed=folder/f"oval-seed-{grid}.npz"
    if not seed.exists():
        seed=HERE/seed.name
    with np.load(seed) as z:
        out["source_age"]=int(z["parent_age"])
        out["alignment_elapsed"]=float(z["alignment_elapsed"])
        out["axis_error_deg"]=float(z["angle_error_deg"])
    out["relative_preparation_energy_change"]=out["standing"]["initial_energy"]/out["rotating"]["initial_energy"]-1
    out["initial_width_change"]=out["standing"]["initial_width"]-out["rotating"]["initial_width"]
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--input",type=Path,default=HERE)
    p.add_argument("--out",type=Path,default=HERE/"checks.json")
    args=p.parse_args()
    results=dict(original_five=original_five(),slower=boundary(args.input),
                 ovals={g:oval(args.input,g) for g in ("h","f")})
    args.out.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
