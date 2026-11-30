"""Read the archived fields, block-energy pictures and receiver records. No evolution."""
import json
from pathlib import Path
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
PILL = SUN.parent
ROOM = HERE.parents[4]
CLAUDE = ROOM / "notebook/workbook/opus/2026-11-30_two-twisted"
MIDDLE = CLAUDE / "middle/g123-b11.89-f-middle-t80000"
sys.dont_write_bytecode = True
sys.path.insert(0,str(SUN))
from listen import localized_pitch
from structure import local_fields


def snapshot(path):
    with np.load(path) as z:
        q=z["q"] if "q" in z else z["now"]
        old=z["old"]
        dx,dt,t=float(z["dx"]),float(z["dt"]),int(z["t"])
    ny,nx=q.shape[0]-2,q.shape[1]-2
    x=(np.arange(nx)+.5-nx/2)*dx
    y=(np.arange(ny)+.5-ny/2)*dx
    ix,iy=[np.flatnonzero(abs(v)<40.5) for v in (x,y)]
    xx,yy=np.meshgrid(x[ix],y[iy])
    _,p,e,gx,gy=local_fields(q[iy[0]:iy[-1]+3,ix[0]:ix[-1]+3],
                              old[iy[0]+1:iy[-1]+2,ix[0]+1:ix[-1]+2],dx,dt)
    cw=p*(xx*gy-yy*gx)*dx**2
    inside=xx**2+yy**2
    vals=[float(cw[inside<=radius**2].sum()) for radius in (16,40)]
    return dict(t=t,L16=vals[0],L40=vals[1],annulus=vals[1]-vals[0],
                E16=float(e[inside<=256].sum()*dx**2))


def first_fine_spin():
    path=PILL.parent/"the-ripple-rings/recordings/fine-2400.npz"
    with np.load(path) as z:
        x,y=z["image_x"],z["image_y"]
        ix,iy=[np.flatnonzero(abs(v)<17.5) for v in (x,y)]
        t=z["image_t"]
        u=z["images"][:,iy[0]:iy[-1]+1,ix[0]:ix[-1]+1].astype(float)
    xx,yy=np.meshgrid(x[ix][3:-3],y[iy][3:-3])
    disk=xx*xx+yy*yy<=256
    def derivative(a,axis,h,coeff):
        radius=len(coeff)//2
        return sum(weight*np.roll(a,-k,axis=axis)
                   for k,weight in zip(range(-radius,radius+1),coeff))/h
    values=[]
    for weights in (np.array([1,-8,0,8,-1])/12,np.array([-1,9,-45,0,45,-9,1])/60):
        keep=np.s_[3:-3,3:-3,3:-3]
        p=derivative(u,0,t[1]-t[0],weights)[keep]
        gx=derivative(u,2,x[1]-x[0],weights)[keep]
        gy=derivative(u,1,y[1]-y[0],weights)[keep]
        values.append((p*(xx*gy-yy*gx))[:,disk].sum(1)*(x[1]-x[0])*(y[1]-y[0]))
    center=u[:,np.argmin(abs(y[iy])),np.argmin(abs(x[ix]))]
    return dict(t=float(t.mean()),L16=float(values[1].mean()),L16_fourth=float(values[0].mean()),
                time_bounds=t[[3,-4]].tolist(),pitch=localized_pitch(t,center,1.66,.025))


def archived_rotation(grid):
    path=CLAUDE / f"long/g123-b11.89-{grid}-t80000-s1.npz"
    with np.load(path) as z:
        x,y,t=z["x"],z["y"],z["t"]
    xx,yy=np.meshgrid(x,y)
    disk=xx**2+yy**2<=256
    weight=(xx[disk]+1j*yy[disk])**2
    keep=np.zeros(len(t),bool)
    marks=[1000,2400,10000,20000,40000,60000,80000]
    for age in marks:
        keep|=(t>=min(age,79680))&(t<=min(age+320,80000))
    pieces=[]
    baseline_frames=[]
    with zipfile.ZipFile(path) as archive, archive.open("maps.npy") as raw:
        version=np.lib.format.read_magic(raw)
        header=(np.lib.format.read_array_header_1_0 if version==(1,0) else np.lib.format.read_array_header_2_0)
        shape,fortran,dtype=header(raw)
        assert not fortran and shape==(len(t),len(y),len(x))
        for start in range(0,len(t),64):
            count=min(64,len(t)-start)
            chunk=np.frombuffer(raw.read(count*len(y)*len(x)*dtype.itemsize),dtype=dtype).reshape(count,len(y),len(x))
            selected=keep[start:start+count]
            if selected.any():
                pixels=chunk[selected][:,disk].astype(float)
                pieces.extend((pixels*pixels)@weight)
            if grid=="h":
                for stamp,frame in zip(t[start:start+count],chunk):
                    if 4000<=stamp<=5000:
                        e=(frame.astype(float)/65535)**2
                        cx=(e*xx).sum()/e.sum();cy=(e*yy).sum()/e.sum()
                        xrel,yrel=xx-cx,yy-cy
                        r2=xrel*xrel+yrel*yrel
                        inside=r2<=256
                        Q=(e[inside]*(xrel[inside]+1j*yrel[inside])**2).sum()
                        order=np.argsort(r2.ravel())
                        index=np.searchsorted(np.cumsum(e.ravel()[order]),.8*e.sum())
                        r80=np.sqrt(r2.ravel()[order[index]])
                        baseline_frames.append([stamp,e[inside].sum(),r80,Q.real,Q.imag,(e[inside]*r2[inside]).sum()])
    times,angles=t[keep],np.angle(pieces)
    rows=[]
    for age in marks:
        left=min(age,79680)
        select=(times>=left)&(times<=left+320)
        bar=np.unwrap(angles[select])/2
        rate=abs(np.polyfit(times[select]-left,bar,1)[0])
        rows.append(dict(age=age,mid=left+160,omega=float(rate)))
    baseline=None
    if baseline_frames:
        stamp,energy,r80,re,im,inertia=np.array(baseline_frames).T
        Q=re+1j*im
        angle=.5*np.unwrap(np.angle(Q))
        baseline=dict(bounds=stamp[[0,-1]].tolist(),cadence=4,block_size=.8,
                      mean_energy_fraction=float(energy.mean()),mean_R80=float(r80.mean()),
                      compact_fraction=float(np.mean((energy>=.65)&(r80<=16))),
                      bar_fraction=float(np.mean(abs(Q)/inertia>=.03)),
                      signed_turns=float((angle[-1]-angle[0])/(2*np.pi)),
                      directional_consistency=float(abs(angle[-1]-angle[0])/np.abs(np.diff(angle)).sum()))
    return rows,baseline


def ring_read(path,age=0):
    with np.load(path) as d:
        early="r" in d
        radii=d["r"] if early else d["radii"]
        idx=int(np.flatnonzero(radii==40)[0])
        if early:
            step=float(d["dt_sample"])
            mask=slice(round(1000/step),round(2400/step)+1)
            time=(np.arange(14001)*step)+1000
            gross=d["direct"][mask,idx,0]
        else:
            mask=slice(None);time=d["t"]+age
            gross=d["flux"][:,idx,0]
        modes=d["coeff"][mask,idx]
    result=[]
    segments=([ (1000,1400),(1400,1800),(1800,2200),(2200,2400) ] if early
              else [(time[0],time[-1])])
    for a,b in segments:
        select=(time>=a)&(time<=b)
        w=np.hanning(select.sum());w/=w.sum()
        spin=-4*np.pi*40*(modes[select,1]*modes[select,3].conj()).real
        result.append(dict(t=float((a+b)/2),total=float(-w@gross[select]),m4=float(w@spin[:,4]),
                           m6=float(w@spin[:,6]),source=str(path.relative_to(ROOM))))
    return result


def save():
    early={}
    for grid,name in (("f","middle"),("h","fine")):
        turns,baseline=archived_rotation(grid)
        spins=[]
        if grid=="f":
            for age in (1000,20000,40000,60000,80000):
                state=snapshot(MIDDLE/f"state-{age}.npz")
                spins.append(dict(t=age,L16=state["L16"],measurement="native snapshot"))
                with np.load(MIDDLE/f"hum-{age}.npz") as z:
                    ix,iy=(np.argmin(abs(z[k])) for k in ("x_thin","y_thin"))
                    t,q=z["t"],z["mid"][:,iy,ix]
                    pitch=localized_pitch(t,q,1.665,.033)
                next(v for v in turns if v["age"]==age)["pitch"]=pitch
        else:
            img=first_fine_spin()
            spins.append(dict(**img,measurement="sampled signed-field movie"))
            turns[0]["pitch"]=img["pitch"]
        with np.load(PILL/f"structure-{grid}-80000.npz") as z:
            k=int(np.flatnonzero(z["disks"]==16)[0])
            spins.append(dict(t=80110,L16=float(-z["angular"][:,k].mean()),measurement="220-unit native average"))
            if grid=="h":turns[-1]["pitch"]=localized_pitch(z["t"],z["center"][:,0],1.672,.025)
        flux=ring_read(PILL.parent/f"the-ripple-rings/recordings/{name}-2400.npz")
        flux+=ring_read(PILL/f"outgoing-{grid}-80000.npz",80000)
        early[grid]=dict(spin=spins,turning=turns,flux=flux)
        if baseline:early[grid]["baseline_4000_5000"]=baseline
    (HERE/"early-history.json").write_text(json.dumps(early,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    save()
