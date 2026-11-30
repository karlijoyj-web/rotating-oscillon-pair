"""Score all seven sealed calls and compare the two independent lap readings."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates, maximum_filter
from balance import HERE, PREVIOUS, balance

OVAL=HERE.parent/"boundary-and-oval"


def orbit(t,e,q,total):
    inside=e>.5*total
    i=int(np.flatnonzero((t>=100)&inside)[0])
    left=np.flatnonzero((np.arange(len(t))>i)&~inside)
    end=int(left[0]) if len(left) else len(t)
    phase=np.unwrap(np.angle(q[i:end]))
    return dict(start=t[i],last_counted=t[end-1],half_energy_gone=t[end] if len(left) else None,
                turns=(phase[-1]-phase[0])/(4*np.pi),end_energy=e[-1]/total,end_time=t[-1],
                capture=bool(e[-1]/total>=.9))


def archive_orbit(name):
    with np.load(PREVIOUS/"batch"/f"{name}.npz") as d:
        row=dict(zip(d["columns"].tolist(),d["rows"].T))
        return orbit(row["t"],row["E16"],row["Qreal"]+1j*row["Qimag"],row["Ebox"][0])


def edge():
    old={name:archive_orbit(name) for name in ("speed-minus","speed-plus","impact-minus","impact-plus","phase-five")}
    cases={}
    for bp in (-100,-50,-25,-10,0,10,25,50):
        with np.load(HERE/f"edge-{bp:+04d}.npz") as z:
            t,e,j,re,im,inertia,_=z["rows"].T
            result=orbit(t,e,re+1j*im,z["launch"][0])
            result.update(speed=json.loads(str(z["config"]))["speed"],native_error=float(z["native_error"]))
            cases[bp]=result
    with np.load(HERE/"edge--010-t5000.npz") as extended, np.load(HERE/"edge--010.npz") as short:
        np.testing.assert_array_equal(extended["rows"][:len(short["rows"])],short["rows"])
        t,e,_,re,im,_,_=extended["rows"].T
        further=orbit(t,e,re+1j*im,extended["launch"][0])
        further["mean_final_1000_energy"]=e[t>=4000].mean()/extended["launch"][0]
    replay=np.load(HERE/"edge--100.npz")["rows"]
    with np.load(PREVIOUS/"batch/speed-minus.npz") as z:
        ref=dict(zip(z["columns"].tolist(),z["rows"][:len(replay)].T))
    errors={key:np.max(abs(ref[key]-replay[:,i])) for key,i in (("E16",1),("Qreal",3),("Qimag",4))}
    calls=dict(E1=abs(cases[-50]["turns"])>1.05 and abs(cases[-25]["turns"])>abs(cases[-50]["turns"]),
               E2=abs(cases[50]["turns"])>.61 and abs(cases[25]["turns"])>abs(cases[50]["turns"]),
               E3=cases[-10]["capture"] and cases[10]["capture"],
               E4=not cases[-50]["capture"] and not cases[50]["capture"])
    return dict(archived=old,cases=cases,extension=further,duplicate_archive_errors=errors,calls=calls)


def peak_position(smooth, row, col, x, y):
    p=smooth[row-1:row+2,col-1:col+2]
    gx,gy=.5*(p[1,2]-p[1,0]),.5*(p[2,1]-p[0,1])
    xy=.25*(p[2,2]-p[2,0]-p[0,2]+p[0,0])
    hess=np.array([[p[1,0]+p[1,2]-2*p[1,1],xy],[xy,p[0,1]+p[2,1]-2*p[1,1]]])
    offset=np.linalg.solve(hess,[-gx,-gy])
    if np.linalg.eigvalsh(hess).max()>=0 or abs(offset).max()>.8:
        raise ArithmeticError("Unresolved energy peak")
    return x[col]+(x[1]-x[0])*offset[0]+1j*(y[row]+(y[1]-y[0])*offset[1])


def peaks():
    with np.load(HERE/"slower-peaks.npz") as z:
        keep=(z["t"]>=100)&(z["t"]<=510)
        t,frames=z["t"][keep],z["maps"][keep]
        x,y=z["x"],z["y"]
    out={}
    for width in (.6,1.2,1.8):
        pairs=[]
        for frame in frames:
            smooth=gaussian_filter(frame.astype(float),width/(x[1]-x[0]))
            maxima=np.argwhere(smooth==maximum_filter(smooth,size=5))
            maxima=sorted(maxima,key=lambda ij:smooth[tuple(ij)],reverse=True)
            first=maxima[0]
            second=next(v for v in maxima[1:] if np.linalg.norm(v-first)*(x[1]-x[0])>4)
            pairs.append([peak_position(smooth,*ij,x,y) for ij in (first,second)])
        a,b=np.array(pairs).T
        separation=abs(a-b)
        # Squaring the difference removes any choice of which lobe got which label.
        angle=np.unwrap(np.angle((b-a)**2))/(4*np.pi)
        inner=(t>=160)&(t<=420)
        out[str(width)]=dict(turns_100_510=angle[-1]-angle[0],
             turns_160_420=np.diff(angle[inner][[0,-1]])[0],minimum_separation=separation.min(),
             time_of_minimum=t[np.argmin(separation)],maximum_midpoint_offset=abs((a+b)/2).max(),
             largest_two_unit_step_turns=abs(np.diff(angle)).max())
    with np.load(OVAL/"slower-x2.npz") as z:
        d=dict(zip(z["columns"].tolist(),z["rows"].T))
        keep=(d["t"]>=100)&(d["t"]<=510)
        sep=np.hypot(d["x_right"]-d["x_left"],d["y_right"]-d["y_left"])
        out["overlapping_disk_minimum"]=sep[keep].min()
    return out


def shape(path, count):
    with np.load(path) as d:
        t,e,j,re,im,inertia,_=d["rows"].T
        err=float(d["native_error"])
    assert len(t)==7501 and t[0]==0 and t[-1]==6000
    q=(re+1j*im)/inertia
    end=t>=5000
    a=abs(q)
    w=np.sqrt((1+a)/(1-a))
    out=dict(initial_energy=e[0],final_mean_energy_retained=e[end].mean()/e[0],initial_width=w[0],
             late_peak_width=w[end].max(),late_min_width=w[end].min(),max_abs_J=abs(j).max(),
             max_abs_normalized_quadrupole=a.max(),native_error=err)
    if count:
        signed=gaussian_filter1d(q.real,1.5/.8)
        i=np.flatnonzero(np.signbit(signed[1:])!=np.signbit(signed[:-1]))
        ts=t[i]-signed[i]*(t[i+1]-t[i])/(signed[i+1]-signed[i])
        extrema=[abs(q.real[(t>lo)&(t<hi)]).max() for lo,hi in zip(ts[:-1],ts[1:])]
        out.update(switches=len(ts),median_switch_spacing=np.median(np.diff(ts)),
                   late_median_spacing=np.median(np.diff(ts[ts>=5000])),smallest_between_switch_peak=min(extrema))
    return out


def shapes():
    data={}
    for grid in ("h","f"):
        pair={name:shape(HERE/f"sun-{grid}-{name}.npz",name=="half") for name in ("round","half")}
        pair["full"]=shape(OVAL/f"oval-{grid}-standing.npz",True)
        rot=np.load(OVAL/f"oval-{grid}-rotating.npz")["rows"]
        ang=np.unwrap(np.angle(rot[:,3]+1j*rot[:,4]))
        pair["turning_quarter_period"]=6000/(4*abs(ang[-1]-ang[0])/(4*np.pi))
        with np.load(OVAL/f"oval-seed-{grid}.npz") as z:
            r=np.linspace(0,16,161)
            theta=np.arange(512)*(2*np.pi/512)
            center=(len(z["u"])-1)/2
            coords=[center+r[:,None]*fun(theta)/z["dx"] for fun in (np.sin,np.cos)]
            from sun import projected
            state=map_coordinates(projected(z["u"],0),coords,order=3).astype(complex)
            state+=1j*map_coordinates(projected(z["p"],0),coords,order=3)/1.677
        denom=np.trapezoid(r*(abs(state)**2).mean(1),r)
        extra=np.trapezoid(r*(abs(state-state.mean(1,keepdims=True))**2).mean(1),r)
        pair["nonradial_rms_fraction_at_preparation"]=np.sqrt(extra/denom)
        data[grid]=pair
    data["azimuthal_h"]=shape(HERE/"sun-h-azimuthal.npz",False)
    half=data["h"]["half"]
    data["calls"]=dict(S1=data["h"]["round"]["final_mean_energy_retained"]>=.995,
                       S2=50<=half["median_switch_spacing"]<=51.7,
                       S3=1.08<=half["late_peak_width"]<=1.12)
    return data


def scalar(value):
    if isinstance(value,np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    result=dict(edge=edge(),slower_peaks=peaks(),sun=shapes(),
                spin={label:balance(label) for label in ("historical","forward")},
                native_audit=json.loads((HERE/"native-check.json").read_text()))
    output=args.out/"results.json"
    output.write_text(json.dumps(result,indent=2,allow_nan=False,default=scalar)+"\n")
    for key in ("edge","sun"):
        print(key,result[key]["calls"])
    for label,row in result["spin"].items():
        v=row["matched_mean"]
        print(label,v["core_loss"],v["stress_gap_fraction"],v["lattice_torque_loss_fraction"],v["grid_residual_fraction"])
