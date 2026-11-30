"""Independently sample both cores five times per time unit, through the long follow-up."""
import argparse
import ctypes
import json
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

from collide import BLOCK, HERE, WALL, glancing_launch, initial_state, step_function, wave
from measure import frame_info, winding


def verify(label, library, stop):
    folder=HERE/"dense"
    folder.mkdir(exist_ok=True)
    cfg=glancing_launch(label)
    target=folder/f"{label}-{stop}.npz"
    if target.exists():
        return label
    x,y,dx,dt,beta,relax,now,old=initial_state(cfg)
    p=beta*((now[1:-1,1:-1]-old[1:-1,1:-1])/dt+.5*dt*wave.acceleration(now,dx))
    e0=wave.density(now[1:-1,1:-1],p,dx).sum()
    x0=int(np.flatnonzero(x>=-24)[0]); y0=int(np.flatnonzero(y>=-32)[0])
    xb=-24+(np.arange(60)+.5)*BLOCK; yb=-32+(np.arange(80)+.5)*BLOCK
    fields=np.zeros((len(yb),len(xb)))
    lib=ctypes.CDLL(library)
    local=lib.local_energy
    local.restype=None
    local.argtypes=[wave.POINTER]*2+[ctypes.c_int]*6+[ctypes.c_double]*2+[wave.POINTER]
    kernel=step_function(library)
    every=.2; steps=round(every/dt)
    assert np.isclose(steps*dt,every)
    rows=[]
    for j in range(round(stop/every)+1):
        t=j/5
        local(now,old,len(x),x0,y0,len(xb),len(yb),round(BLOCK/dx),dx,dt,fields)
        f=frame_info(fields/e0,xb,yb)
        if f["points"]:
            (ax,ay),(bx,by)=f["points"]
            row=(t,ax,ay,bx,by,f["separation"],f["valley"],*f["disks"])
        else:
            row=(t,)+(float("nan"),)*8
        rows.append(row)
        if t<stop:
            kernel(now,old,relax,len(x),len(y),steps,dt,dx)
            if steps%2:
                now,old=old,now
    with tempfile.NamedTemporaryFile(dir=folder,suffix=".partial",delete=False) as tmp:
        np.savez_compressed(tmp,rows=np.asarray(rows),energy0=e0)
        temporary=Path(tmp.name)
    temporary.replace(target)
    return label


def unpack(data):
    frames=[]
    for t,ax,ay,bx,by,d,s,ea,eb in data:
        has=np.isfinite(d)
        frames.append(dict(points=[[ax,ay],[bx,by]] if has else None,
                           separation=d if has else None,valley=s if has else None,
                           disks=[ea,eb] if has else None,
                           resolved=bool(has and d>=5 and s<=.8 and min(ea,eb)>=.1)))
    return data[:,0],frames


def audit(label,stop):
    with np.load(HERE/"dense"/f"{label}-{stop}.npz") as a:
        t,f=unpack(a["rows"])
    records={}
    for cutoff in (.75,.80,.85):
        valid=[{**r,"resolved":bool(r["points"] and r["separation"]>=5 and
                                     r["valley"]<=cutoff and min(r["disks"])>=.1)} for r in f]
        spells=winding(valid,t)
        best=max(spells,key=lambda z:abs(z["swing"]),default=None)
        records[f"{cutoff:.2f}"]=best
    return records


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("labels",nargs="+")
    parser.add_argument("--stop",type=int,default=2400)
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="gpt-core-") as temp:
        lib=str(Path(temp)/"monitor.so")
        subprocess.run(["cc","-O3","-std=c11","-fPIC","-shared",str(WALL/"wave.c"),
                        str(HERE/"local.c"),"-o",lib],check=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for name in pool.map(partial(verify,library=lib,stop=args.stop),args.labels):
                report=audit(name,args.stop)
                (HERE/"dense"/f"{name}-{args.stop}.json").write_text(json.dumps(report,indent=2)+"\n")
                print(name,report["0.80"],flush=True)


if __name__=="__main__":
    main()
