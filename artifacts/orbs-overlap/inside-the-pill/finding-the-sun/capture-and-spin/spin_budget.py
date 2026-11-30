"""Compare a fixed core with archived stress measurements and two decay models."""
import argparse
import json
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator

sys.dont_write_bytecode=True
from saved_fields import HERE, SUN, snapshot


def positions(root, grid):
    return {int(p.stem.split("-")[-1]):p for p in root.glob(f"track-{grid}-*.npz")}


def core_track(grid,end,packed):
    packed_file=HERE/f"core-samples-{grid}.npz"
    if packed:
        with np.load(packed_file) as saved:
            assert saved["end"].item()==end
            return saved["t_J_Qreal_Qimag"]
    native=positions(SUN/"runs",grid)
    metal=positions(SUN/"gpu-runs",grid)
    files={**native,**metal}
    rows=[]
    for t,path in sorted(files.items()):
        if t>end:break
        with np.load(path) as d:
            r=d["rows"]
        if rows:
            assert r[0,0]==rows[-1][-1,0]
            r=r[1:]
        rows.append(r[:,[0,2,3,4]])
    merged=np.vstack(rows)
    np.savez_compressed(packed_file,end=end,t_J_Qreal_Qimag=merged)
    return merged


def local_rates(t,L,factor=1):
    loss=[]
    for u in t:
        window=max(12000,.04*u)*factor
        use=abs(t-u)<=window
        c=np.polyfit((t[use]-u)/window,L[use],2)
        loss.append(-c[1]/window)
    return np.array(loss)


def fit(t,L,a,b,n=44):
    edges=np.geomspace(a,b,n+1)
    samples=[]
    for left,right in zip(edges[:-1],edges[1:]):
        mask=(t>=left)&(t<right)
        if mask.any():
            samples.append([np.mean(np.log(t[mask])),np.mean(t[mask]),np.mean(np.log(L[mask]))])
    lt,mt,y=np.array(samples).T
    cp=np.polyfit(lt-np.log(a),y,1)
    ce=np.polyfit((mt-a)/a,y,1)
    rp=y-np.polyval(cp,lt-np.log(a))
    re=y-np.polyval(ce,(mt-a)/a)
    return dict(bounds=[a,b],n_bins=len(y),power=float(-cp[0]),power_logL_at_start=float(cp[1]),
                exp_tau=float(-a/ce[0]),exp_logL_at_start=float(ce[1]),
                power_rms_log=float(np.sqrt(np.mean(rp**2))),exp_rms_log=float(np.sqrt(np.mean(re**2))),
                residual_t=np.exp(lt).tolist(),power_residual_pct=(100*np.expm1(rp)).tolist(),
                exp_residual_pct=(100*np.expm1(re)).tolist())


def sparse_budget(grid,records,track,cross,end,packed):
    rt=track[:,0]; L=-track[:,1]
    flux=sorted(records,key=lambda r:r["age"]+.5*r["window"])
    tt=np.array([r["age"]+.5*r["window"] for r in flux])
    def surface(radius):
        return np.array([-r["angular_flux_at_radii"][r["radii"].index(radius)] for r in flux])
    f16,f40=surface(16.),surface(40.)
    interpolation=PchipInterpolator(tt,f40)
    def integrate(a,b):
        times=np.r_[a,tt[(tt>a)&(tt<b)],b]
        data=np.interp(times,tt,f40)
        return dict(trapezoid=float(np.trapezoid(data,times)),
                    endpoint_only=float((b-a)*(data[0]+data[-1])/2),
                    shape_preserving=float(interpolation.integrate(a,b)),interior_windows=len(times)-2)
    # Same tapered functional on field-derived core and independently observed surface.
    rates=[]
    for i,r in enumerate(flux):
        a,b=r["age"],r["age"]+r["window"]
        if a<rt[0] or b>rt[-1]:continue
        time=np.r_[a,rt[(rt>a)&(rt<b)],b]
        values=np.interp(time,rt,L)
        # Exact integral of the normalized Hann times the slope of the piecewise-linear L.
        def primitive(u):
            z=(u-a)/(b-a)
            return z-np.sin(2*np.pi*z)/(2*np.pi)
        rate=float(-np.sum(np.diff(values)/np.diff(time)*np.diff(primitive(time))))
        rates.append(dict(age=a,core_loss_rate=rate,ring16=float(f16[i]),ring40=float(f40[i]),
                          residual_rate=rate-f16[i],fractional_residual=(rate-f16[i])/max(abs(rate),1e-30)))
    a=40000*int(cross["estimate"]//40000)
    periods=[(a-40000,a+40000),(a,a+80000)]
    center=round(cross["estimate"]/40000)*40000
    # The symmetric 80k interval around the nearest microphone checkpoint includes the opening.
    periods.insert(0,(center-40000,center+40000))
    periods.append((1400000,1600000))
    if grid=="f" and end>3200000:periods.append((3200000,end))
    bounds=set(v for pair in periods for v in pair)
    comparisons=[]
    for turns in ("10","100"):
        a,b=cross["estimate"],cross["after_turns"][turns]["time"]
        comparisons.append(("opening",int(turns),a,b))
    angle=-.5*np.unwrap(np.angle(track[:,2]+1j*track[:,3]))
    last=len(rt)-6
    for turns in (10,100):
        start=float(np.interp(angle[last]-turns*2*np.pi,angle,rt))
        comparisons.append(("latest",turns,start,float(rt[last])))
    for label,turns,a,b in comparisons:
        for t in (a,b):
            lo=40000*int(t//40000)
            bounds.update([lo,lo+40000])
    saved={}
    inventory=HERE/f"annulus-stocks-{grid}.json"
    if packed:
        saved={row["t"]:row for row in json.loads(inventory.read_text())}
    else:
        for t in sorted(bounds):
            path=SUN/"gpu-runs"/f"state-{grid}-{t}.npz"
            if path.is_file():saved[t]=snapshot(path)
        inventory.write_text(json.dumps(list(saved.values()),indent=2,allow_nan=False)+"\n")
    def closing(a,b,stored_a,stored_b,loss):
        delta=stored_b-stored_a
        out=integrate(a,b)
        residual=loss-delta-out["trapezoid"]
        return dict(start=a,end=b,core_loss=loss,shell_change=delta,outward_estimate=out,
                    residual=residual,fraction_of_loss=residual/loss)
    closed=[]
    for a,b in dict.fromkeys(periods):
        if a not in saved or b not in saved or a<tt[0] or b>tt[-1]:continue
        closed.append(closing(a,b,saved[a]["annulus"],saved[b]["annulus"],saved[a]["L16"]-saved[b]["L16"]))
    dates=np.array(sorted(saved))
    ann=np.array([saved[t]["annulus"] for t in dates])
    window={"opening":[],"latest":[]}
    # The crossing counts use the same 11-sample (about one-turn) smoothing as history.py.
    smoothed=np.convolve(L,np.ones(11)/11,"valid")
    for label,turns,a,b in comparisons:
        loss=float(np.interp(a,rt[5:-5],smoothed)-np.interp(b,rt[5:-5],smoothed))
        row=closing(a,b,np.interp(a,dates,ann),np.interp(b,dates,ann),loss)
        row["turns"]=turns
        row["start_L"]=float(np.interp(a,rt[5:-5],smoothed))
        window[label].append(row)
    return dict(measured_stocks=list(saved.values()),matched_Hann_rates=rates,
                exact_stock_intervals=closed,crossing_windows_interpolated_shell=window["opening"],
                latest_windows_interpolated_shell=window["latest"])


def analyze(measures,packed=False):
    result={}
    for grid in ("f","h"):
        native,late=[measures["histories"][k+"-"+grid] for k in ("runs","gpu-runs")]
        entries=[v for v in native["intervals"] if v["mid"]<late["first"]]+late["intervals"]
        t=np.array([v["mid"] for v in entries])
        L=np.array([v["spin"]*abs(late["launch_spin"]) for v in entries])
        omega=np.array([v["turn_rate"] for v in entries])
        four=np.array([v["fourfold"]-late["mesh_cutoff"] for v in entries])
        loss,wide_loss=local_rates(t,L),local_rates(t,L,2)
        full=core_track(grid,late["last"],packed)
        records={}
        if packed:
            readings=measures["dense"]["runs-"+grid]+measures["dense"]["gpu-runs-"+grid]
            readings+= [r["field"] for r in measures["opening_samples"] if r["grid"]==grid]
            records={r["age"]:r for r in readings if r["age"]<=late["last"]}
        else:
            for folder in ("runs","gpu-runs","opening-runs"):
                for path in (SUN/folder).glob(f"read-{grid}-*.json"):
                    row=json.loads(path.read_text())
                    if row["age"]<=late["last"]:records[row["age"]]=row
        mic=[]
        for a,r in sorted(records.items()):
            net=-r["angular_flux_at_radii"][r["radii"].index(40.)]
            m4,m6=r["modes"]["4"],r["modes"]["6"]
            mic.append(dict(t=a+.5*r["window"],total=net,m4=net*m4["angular_flux_fraction_at_40"],
                            m6=net*m6["angular_flux_fraction_at_40"],
                            carrier4=-m4["carrier_spin_flux"][3] if "carrier_spin_flux" in m4 else None,
                            carrier6=-m6["carrier_spin_flux"][3] if "carrier_spin_flux" in m6 else None))
        common=min(measures["histories"]["gpu-runs-"+g]["last"] for g in "fh")
        common_fit=fit(t,L,100000,common)
        hold=(t>common)&(t<=late["last"])
        holdout=None
        if hold.any():
            u=t[hold][-1];h=L[hold][-1]
            A=common_fit["power_logL_at_start"];p=common_fit["power"]
            B=common_fit["exp_logL_at_start"];tau=common_fit["exp_tau"]
            holdout=dict(t=u,L=h,power_pred=float(np.exp(A)*(u/100000)**(-p)),
                         exp_pred=float(np.exp(B-(u-100000)/tau)))
        cross=late["mesh_crossing"]
        wing=[]
        for left,right in [(-50000,-10000),(10000,50000)]:
            a,b=cross["estimate"]+left,cross["estimate"]+right
            mask=(t>=a)&(t<=b)
            u=t[mask];w=L[mask]
            rate=-np.polyfit(u-u.mean(),w,1)[0]
            wing.append(dict(bounds=[a,b],rate=float(rate),
                             local_log_slope=float(-np.polyfit(np.log(u),np.log(w),1)[0])))
        end=int(late["last"])
        budget=sparse_budget(grid,list(records.values()),full,cross,end,packed)
        result[grid]=dict(end=end,cutoff=late["mesh_cutoff"],launch_spin=late["launch_spin"],crossing=cross,
                          series=dict(t=t.tolist(),L=L.tolist(),omega=omega.tolist(),delta4=four.tolist(),
                                      loss=loss.tolist(),loss_double_window=wide_loss.tolist()),
                          flux=mic,balance=budget,common_fit=common_fit,
                          subfits=[fit(t,L,100000,400000,24),fit(t,L,400000,common,24)],
                          holdout=holdout,opening_slopes=wing)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    source_group=p.add_mutually_exclusive_group()
    source_group.add_argument("--live",action="store_true",help="Rebuild history from on-disk track files")
    source_group.add_argument("--packed",action="store_true",help="Use the compact, committed core and receiver data")
    args=p.parse_args()
    if args.live:
        from history import history
        source={"histories":{k+"-"+g:history(SUN/k,g) for k in ("runs","gpu-runs") for g in "fh"}}
    else:
        source=json.loads((SUN/"measurements.json").read_text())
    out=analyze(source,args.packed)
    tmp=HERE/"spin-history.partial.json"
    tmp.write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
    tmp.replace(HERE/"spin-history.json")
    for g,v in out.items():
        print(g,v["end"],"fit",[(k,v["common_fit"][k]) for k in ("power","power_rms_log","exp_rms_log")])
        print("80k stock and flux interval",v["balance"]["exact_stock_intervals"][0])
