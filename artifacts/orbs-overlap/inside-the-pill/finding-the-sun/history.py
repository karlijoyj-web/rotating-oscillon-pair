"""Read the short native records, count turns and check for sudden spin loss."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode=True
from continue_wave import HERE
from listen import localized_pitch


def history(root,grid):
    files=sorted(root.glob(f"track-{grid}-[0-9]*.npz"),key=lambda p:int(p.stem.split("-")[-1]))
    intervals,all_rows=[],[]
    for path in files:
        with np.load(path) as d:
            data,launch,dt=d["rows"],d["launch"],float(d["dt"])
        t,E,J,re,im,I,q=data.T
        if all_rows and t[0]!=all_rows[-1][-1,0]:
            raise ValueError(f"Gap in {path}")
        all_rows.append(data if not intervals else data[1:])
        z=re+1j*im
        turning=abs(np.polyfit(t-t[0],np.unwrap(np.angle(z))/2,1)[0])
        # Cadence 20 aliases the fast note. The separately recorded dense
        # center fixes which band to search at each of the widely spaced marks.
        pitch=localized_pitch(t,q,1.677,.02)
        aspect=np.sqrt((I+abs(z))/(I-abs(z)))
        intervals.append(dict(mid=float(t.mean()),end=float(t[-1]),omega=pitch,turn_rate=turning,
            fourfold=pitch+4*turning,spin=float(J.mean()/launch[5]),energy=float(E.mean()/launch[0]),
            aspect=float(aspect.mean())))
    t,E,J,re,im,I,q=np.vstack(all_rows).T
    theta=-np.unwrap(np.angle(re+1j*im))/2
    if np.min(np.diff(theta))<=0:
        raise ValueError("The bar reversed between saved orientations")
    # Average one turn of core spin before comparing points ten true turns apart.
    width=11
    smooth=np.convolve(abs(J),np.ones(width)/width,mode="valid")
    trim=width//2
    theta,t=theta[trim:-trim],t[trim:-trim]
    i=theta+20*np.pi<=theta[-1]
    after=np.interp(theta[i]+20*np.pi,theta,smooth)
    loss=1-after/smooth[i]
    fastest=int(np.argmax(loss))
    width_ratio=np.sqrt((I+abs(re+1j*im))/(I-abs(re+1j*im)))
    mean_width=np.convolve(width_ratio,np.ones(width)/width,mode="valid")
    spin_share=smooth/abs(launch[5])
    qualifies=(mean_width<=1.02)&(spin_share<.01)
    edges=np.diff(np.r_[False,qualifies,False].astype(int))
    segments=list(zip(np.flatnonzero(edges==1),np.flatnonzero(edges==-1)-1))
    three_turns=[dict(start=float(t[start]),end=float(t[end]),turns=float((theta[end]-theta[start])/(2*np.pi)))
                 for start,end in segments if theta[end]-theta[start]>=6*np.pi]
    below=np.flatnonzero(spin_share<.01)
    fit=np.array([v["fourfold"] for v in intervals])
    mids=np.array([v["mid"] for v in intervals])
    result=dict(grid=grid,first=float(all_rows[0][0,0]),last=float(all_rows[-1][-1,0]),
        launch_energy=float(launch[0]),launch_spin=float(launch[5]),continuum_cutoff=1.8,
        mesh_cutoff=float(2*np.arcsin(.9*dt)/dt),sampled_turns=float((theta[-1]-theta[0])/(2*np.pi)),
        largest_ten_turn_loss=float(loss[fastest]),fastest_start=float(t[i][fastest]),
        smallest_one_turn_mean_width_ratio=float(mean_width.min()),smallest_one_turn_mean_spin_share=float(spin_share.min()),
        first_one_percent_spin_time=float(t[below[0]]) if len(below) else None,
        joint_round_and_spinless_three_turn_intervals=three_turns,intervals=intervals)
    # Each time step changes the frequency of the free zero-wavenumber mode.
    # The third level locates the fixed comparison amplitude in the written call.
    for label,edge in (("continuum",1.8),("mesh",result["mesh_cutoff"]),
                       ("mesh_plus_0p0001",result["mesh_cutoff"]+.0001)):
        hits=np.flatnonzero(fit>=edge)
        if len(hits) and hits[0]>0:
            k=hits[0]
            when=float(np.interp(edge,fit[k-1:k+1],mids[k-1:k+1]))
            later=t[i]>=when
            cross_angle=np.interp(when,t,theta)
            cross_j=np.interp(when,t,smooth)
            after_turns={}
            for turns in (10,100,500):
                destination=cross_angle+turns*2*np.pi
                if destination<=theta[-1]:
                    after_turns[str(turns)]=dict(time=float(np.interp(destination,theta,t)),
                        fraction_of_crossing_spin=float(np.interp(destination,theta,smooth)/cross_j))
            result[label+"_crossing"]=dict(estimate=when,bracket=mids[k-1:k+1].tolist(),
                spin_fraction=float(cross_j/abs(launch[5])),
                shape_ratio=float(np.interp(when,mids,[v["aspect"] for v in intervals])),
                after_turns=after_turns,
                largest_subsequent_ten_turn_loss=float(loss[later].max()) if later.any() else None)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    p.add_argument("--runs",type=Path,default=HERE/"runs")
    a=p.parse_args()
    stats=history(a.runs,a.grid)
    path=a.runs/f"history-{a.grid}.json"
    temp=path.with_suffix(".partial.json")
    temp.write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n"); temp.replace(path)
    print({k:v for k,v in stats.items() if k!="intervals"})
    print(stats["intervals"][-1])
