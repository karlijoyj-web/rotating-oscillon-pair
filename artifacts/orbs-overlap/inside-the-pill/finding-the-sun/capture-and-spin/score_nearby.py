"""Apply the written capture and phase rules to every completed case."""
import csv
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
from nearby import HERE, OUT, SPEC, collide
from continue_wave import Core
sys.path.insert(0, str(HERE.parents[4]/"notebook/workbook/opus/2026-11-30_two-twisted"))
from middle_score import band


def endpoint_check(case, data):
    path=OUT/("state-"+case["id"]+".npz")
    recording=OUT/(case["id"]+".npz")
    with recording.open("rb") as f:
        digest=hashlib.file_digest(f,"sha256").hexdigest()
    if not path.exists():
        receipt=json.loads((HERE/"endpoint-checks.json").read_text())[case["id"]]
        if digest!=receipt["recording_sha256"]:
            raise ValueError("The archived endpoint check refers to a different recording")
        return receipt
    with np.load(path) as state:
        q,old=state["q"],state["old"]
        dx,dt=float(state["dx"]),float(state["dt"])
    ny,nx=q.shape[0]-2,q.shape[1]-2
    x=(np.arange(nx)+.5-nx/2)*dx
    y=(np.arange(ny)+.5-ny/2)*dx
    sx=np.clip((abs(x)-52)/12,0,1)**2
    sy=np.clip((abs(y)-80)/16,0,1)**2
    beta=1/(1+.3*dt*(sx[None,:]+sy[:,None]))
    total=collide.measure(q,old,beta,x,y,dx,dt,round(collide.BLOCK/dx))[0]
    E,J,*_=Core(x,y,dx,dt).read(q,old)
    diff=np.array([total[0]-data["Ebox"][-1],total[5]-data["Jbox"][-1],
                   E-data["E16"][-1],J-data["J16"][-1]])
    if max(abs(diff))>1e-5:
        raise ArithmeticError(f"Independent endpoint comparison failed: {diff}")
    return dict(recording_sha256=digest,errors=diff.tolist())


def phase_score(d, rows, a,b, energy0):
    mask = (d["phase_t"]>=a)&(d["phase_t"]<=b)
    t = d["phase_t"][mask]
    wave = band(d["field"][mask].astype(float), t[1]-t[0])
    interior = slice(len(t)//8, len(t)-len(t)//8)
    t, wave = t[interior], wave[interior]
    bar = .5*np.unwrap(np.angle(rows["Qreal"]+1j*rows["Qimag"]))
    axis = np.interp(t, rows["t"], bar)
    ring_phase = np.angle(wave[:,1:]*np.conj(wave[:,0,:1,None]))
    c2 = np.fft.rfft(ring_phase,axis=-1)[:,:,2]/wave.shape[-1]
    swing = np.degrees(2*abs(c2))
    fraction = 2*abs(c2)**2 / np.maximum(np.var(ring_phase,axis=-1),1e-30)
    lead = -.5*np.angle(c2)
    diagonal_error = abs(np.degrees(np.angle(np.exp(4j*(lead-axis[:,None]-np.pi/4)))))/4
    amp = np.median(abs(wave[:,1:]),axis=(0,2))
    ellipticity = np.hypot(rows["Qreal"],rows["Qimag"])/np.maximum(rows["inertia"],1e-30)
    meaningful = (np.median(np.interp(t,rows["t"],ellipticity))>=.03 and
                  np.median(np.interp(t,rows["t"],rows["Emoving"]))/energy0>=.25 and min(amp)>=.1)
    medians = [np.median(v,axis=0) for v in (swing,fraction,diagonal_error)]
    sig, share, off = medians
    status = ("unresolved" if not meaningful else
              "yes" if np.all((sig>=1)&(share>=.8)&(off<=20)) else "no")
    return dict(window=[a,b],status=status,amplitude=amp.tolist(),swing_deg=sig.tolist(),
                twofold_phase_fraction=share.tolist(),diagonal_error_deg=off.tolist())


def score(case):
    with np.load(OUT/(case["id"]+".npz")) as d:
        data = dict(zip(d["columns"],d["rows"].T))
        e0,j0 = d["launch"][[0,5]]
        t=data["t"]; last=t>=4000
        moment=data["Qreal"]+1j*data["Qimag"]
        ellipticity=abs(moment)/np.maximum(data["inertia"],1e-30)
        angle=.5*np.unwrap(np.angle(moment[last]))
        travel=np.diff(angle)
        turns=travel.sum()/(2*np.pi)
        consistency=abs(travel.sum())/max(np.sum(abs(travel)),1e-30)
        compact_time=np.mean((data["Emoving"][last]/e0>=.65)&(data["R80"][last]<=16))
        bar_time=np.mean(ellipticity[last]>=.03)
        escape_peak=max(data["Eoutside24"][t>250]/e0)
        fixed_e=data["E16"][last].mean()/e0
        if compact_time>=.9:
            if abs(turns)>=1 and consistency>=.8 and bar_time>=.9:
                outcome="rotating capture"
            elif bar_time<=.1:
                outcome="compact round remnant"
            else:
                outcome="compact, rotation unresolved"
        elif escape_peak>=.6 and fixed_e<.25:
            outcome="escape"
        else:
            outcome="mixed"
        phases=[phase_score(d,data,a,b,e0) for a,b in SPEC["phase_windows"]]
        outside=np.flatnonzero((t>250)&(data["Eoutside24"]/e0>=.6))
        check=endpoint_check(case,data)
        return dict(case=case["id"],offset=case["offset"],speed=case["speed"],phase_deg=case["phase"],
                    prediction=case["prediction"],outcome=outcome,launch_energy=float(e0),
                    launch_signed_spin=float(j0),moving_energy_fraction=float(data["Emoving"][last].mean()/e0),
                    moving_spin=float(data["Jmoving"][last].mean()),
                    moving_spin_fraction=float(data["Jmoving"][last].mean()/j0),
                    fixed_energy_fraction=float(fixed_e),fixed_spin=float(data["J16"][last].mean()),
                    fixed_spin_fraction=float(data["J16"][last].mean()/j0),
                    surviving_energy_fraction=float(data["Ebox"][last].mean()/e0),
                    surviving_spin_fraction=float(data["Jbox"][last].mean()/j0),
                    mean_R80=float(data["R80"][last].mean()),compact_time_fraction=float(compact_time),
                    signed_turns=float(turns),direction_consistency=float(consistency),
                    median_ellipticity=float(np.median(ellipticity[last])),bar_time_fraction=float(bar_time),
                    peak_outside24_fraction=float(escape_peak),
                    first_outside60=float(t[outside[0]]) if len(outside) else None,
                    max_centroid_distance=float(max(np.hypot(data["cx"],data["cy"]))),
                    native_step_max_error=float(d["native_120_step_max_error"]),phases=phases,
                    endpoint_Ebox_Jbox_E16_J16_error=check["errors"],recording_sha256=check["recording_sha256"],
                    early_leaves=phases[0]["status"],late_leaves=phases[1]["status"])


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--input",type=Path,default=OUT)
    cli.add_argument("--out",type=Path,default=HERE)
    options=cli.parse_args()
    OUT=options.input
    options.out.mkdir(parents=True,exist_ok=True)
    results=[score(case) for case in SPEC["cases"]]
    receipts={r["case"]:dict(recording_sha256=r["recording_sha256"],errors=r["endpoint_Ebox_Jbox_E16_J16_error"]) for r in results}
    (options.out/"endpoint-checks.json").write_text(json.dumps(receipts,indent=2,allow_nan=False)+"\n")
    (options.out/"nearby-results.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    cols=[k for k in results[0] if k not in ("phases","recording_sha256","endpoint_Ebox_Jbox_E16_J16_error")]
    with (options.out/"nearby-outcomes.csv").open("w",newline="") as fp:
        writer=csv.DictWriter(fp,cols,extrasaction="ignore",lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for r in results:
        print(r["case"],r["outcome"],"E, J",r["moving_energy_fraction"],r["moving_spin_fraction"],
              "R80, turns",r["mean_R80"],r["signed_turns"],r["early_leaves"],r["late_leaves"])
