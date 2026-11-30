"""Collect reproducible results from the completed portions of both trajectories."""
import json
import sys
from pathlib import Path

import numpy as np
sys.dont_write_bytecode=True
from continue_wave import HERE
from exterior import exterior
from history import history
from listen import localized_pitch


def controls():
    radial=[]
    for path in sorted((HERE/"runs").glob("round-*.npz")):
        with np.load(path) as d:
            t=d["t"];v=d["sample"];dr=float(d["dr"]);dt=float(d["dt"])
            intervals=[]
            for left in (6000,8000,10000):
                use=(t>=left)&(t<=left+2000)
                q=v[use,1,2]+1j*v[use,2,2]
                center=localized_pitch(t[use],v[use,0,0],1.677,.018)
                upper=localized_pitch(t[use],q,1.739,.018)
                lower=localized_pitch(t[use],q,-1.616,.018)
                intervals.append(dict(start=left,center=center,upper=upper,lower=lower,
                                      fourfold_limit=center+upper+lower))
            radial.append(dict(file=path.name,dr=dr,dt=dt,prepared_energy=float(d["prepared_energy"]),
                unscaled_projection_energy=float(d["projected_energy"]),
                relaxed_energy=float(d["diag"][-21:,1].mean()),mesh_cutoff=2*np.arcsin(.9*dt)/dt,
                intervals=intervals))
    return dict(radial=radial,cartesian=[json.loads(p.read_text())
                for p in sorted((HERE/"runs").glob("release-?.json"))],
                radial_lifetime=[json.loads(p.read_text()) for p in sorted((HERE/"runs").glob("radial-lifetime-?.json"))])


def comparison(original,accelerated):
    early={row["mid"]:row for row in original["intervals"]}
    pairs=[(early[r["mid"]],r) for r in accelerated["intervals"] if r["mid"] in early]
    if not pairs:return None
    values={key:max(abs(a[key]/b[key]-1) for a,b in pairs) for key in ("energy","spin","aspect")}
    return dict(first_mid=pairs[0][0]["mid"],last_mid=pairs[-1][0]["mid"],n_intervals=len(pairs),
                max_relative_difference=values,
                max_absolute_fourfold_difference=max(abs(a["fourfold"]-b["fourfold"]) for a,b in pairs))


def flux_budget(merged, records, launch_spin, launch_energy):
    times=np.array([row["mid"] for row in merged])
    stored=np.array([[row["spin"]*launch_spin,row["energy"]*launch_energy] for row in merged])
    result=[]
    for row in records:
        time=row["age"]+.5*row["window"]
        use=abs(times-time)<=7000
        if use.sum()<4:
            continue
        slope=np.polyfit(times[use]-time, stored[use], 1)[0]
        ring=row["radii"].index(16.)
        observed=np.array([row["angular_flux_at_radii"][ring],row["energy_flux_at_radii"][ring]])
        result.append(dict(age=row["age"],fit_midpoints=times[use].tolist(),
            minus_stored_spin_rate=-slope[0],surface_spin_flux=observed[0],
            minus_stored_energy_rate=-slope[1],surface_energy_flux=observed[1]))
    return result


def collect():
    out=dict(histories={},dense={},overlap={},exterior={},flux_budget={},controls=controls())
    for tag in ("runs","gpu-runs"):
        root=HERE/tag
        for grid in ("f","h"):
            if not list(root.glob(f"track-{grid}-*.npz")): continue
            key=f"{tag}-{grid}"
            out["histories"][key]=history(root,grid)
            records=sorted((json.loads(p.read_text()) for p in root.glob(f"read-{grid}-*.json")),key=lambda v:v["age"])
            out["dense"][key]=records
            models=[]
            for row in records:
                mode=row["modes"]["4"]
                if mode["measured_at_24"]>row["mesh_cutoff"]:
                    models.append(dict(age=row["age"],grids=[exterior(mode["measured_at_24"],row["dt"],
                        mode["amplitude_at_24"],row["angular_flux_at_radii"][3],dr) for dr in (.5,.25)]))
            out["exterior"][key]=models
    for grid in ("f","h"):
        native,long=out["histories"]["runs-"+grid],out["histories"]["gpu-runs-"+grid]
        out["overlap"][grid]=comparison(native,long)
        joined=[v for v in native["intervals"] if v["end"]<=long["first"]]+long["intervals"]
        joined_records={v["age"]:v for key in ("runs-","gpu-runs-") for v in out["dense"][key+grid]}
        out["flux_budget"][grid]=flux_budget(joined,sorted(joined_records.values(),key=lambda r:r["age"]),
                                             long["launch_spin"],long["launch_energy"])
    out["core_peaks"]=[json.loads(p.read_text()) for p in sorted((HERE/"gpu-runs").glob("peak-[fh]-*.json"))]
    out["peak_over_rotation"]=[json.loads(p.read_text()) for p in sorted((HERE/"gpu-runs").glob("peak-turn-*.json"))]
    out["full_domain_checks"]=[json.loads(p.read_text()) for p in sorted((HERE/"gpu-runs").glob("native-check-*.json"))]
    out["opening_samples"]=[json.loads(p.read_text()) for p in sorted((HERE/"opening-runs").glob("scored-*.json"))]
    out["inner_clock"]=[json.loads(p.read_text()) for p in sorted((HERE/"gpu-runs").glob("inner-*.json"))]
    out["broken_symmetry"]=[json.loads(p.read_text()) for p in sorted((HERE/"gpu-runs").glob("broken-symmetry-*.json"))]
    out["wide"]=[json.loads(p.read_text()) for p in sorted((HERE/"wide-runs").glob("wide-*.json"))]
    last=HERE/"gpu-runs"/"final-horizon.json"
    if last.exists():
        out["final_horizon"]=json.loads(last.read_text())
    path=HERE/"measurements.json"
    tmp=path.with_suffix(".partial.json")
    tmp.write_text(json.dumps(out,indent=1,allow_nan=False)+"\n")
    tmp.replace(path)
    return out


if __name__=="__main__":
    results=collect()
    for key,s in results["histories"].items():
        print(key,s["last"],s.get("mesh_crossing"),flush=True)
