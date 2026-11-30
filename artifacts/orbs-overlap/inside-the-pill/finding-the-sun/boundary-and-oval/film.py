"""Compare energy density in a fixed camera over one slow turn on the fine grid."""
import argparse
from collections import deque
from pathlib import Path
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from diagnostics import HERE, GPU, Diagnostics
from oval import initial_layers
from structure import local_fields


def frames(standing):
    x,y,dx,dt,relax,now,old,_=initial_layers("h",standing,HERE/"oval-seed-h.npz")
    ix,iy=[np.flatnonzero(abs(axis)<8.2) for axis in (x,y)]
    window=deque(maxlen=19)
    name="standing" if standing else "rotating"
    with np.load(HERE/f"oval-h-{name}.npz") as saved:
        track=saved["rows"]
    result=[]
    with tempfile.TemporaryDirectory() as scratch:
        gpu=GPU(scratch,"h",now,old,relax,dx,dt,False)
        diag=Diagnostics(scratch,gpu)
        for i in range(1035):
            patch,previous=gpu.read(iy,ix)
            _,_,density,_,_=local_fields(patch[1:-1,1:-1],previous[2:-2,2:-2],dx,dt)
            moment=diag.core()
            if i%4==0:
                np.testing.assert_allclose(moment,track[i//4,1:],rtol=1e-10,atol=1e-8)
            window.append((density,moment))
            if len(window)==19 and (i-18)%8==0:
                images,moments=zip(*window)
                result.append(((i-9)*.2,np.mean(images,axis=0),np.mean(moments,axis=0)))
            if i<1034:
                gpu.step(round(.2/dt))
    return result


def render(destination):
    standing,turning=frames(True),frames(False)
    colors=["#181329","#42245c","#793663","#bb5e71","#efaa83","#fff0bf"]
    cmap=LinearSegmentedColormap.from_list("energy",colors)
    upper=max(image.max() for series in (standing,turning) for _,image,_ in series)
    bg,ink,muted="#181329","#fff5e9","#d3c7d7"
    fig=plt.figure(figsize=(10,5.7),dpi=104,facecolor=bg)
    fig.text(.055,.916,"What happens to the oval when its spin is removed?",color=ink,
             fontsize=22,weight="bold")
    fig.text(.056,.858,"Energy density averaged over one beat  ·  fixed camera and shared color scale",
             color=muted,fontsize=12)
    panels=[]
    for left,title in ((.093,"Zero spin"),(.544,"Original spin")):
        ax=fig.add_axes([left,.16,.36,.60])
        ax.set_title(title,loc="left",color=ink,fontsize=15,pad=10)
        image=ax.imshow(np.zeros_like(standing[0][1]),origin="lower",extent=(-8.1,8.1,-8.1,8.1),
                        cmap=cmap,vmin=0,vmax=upper,interpolation="bilinear")
        ax.set_xticks([-6,0,6]); ax.set_yticks([-6,0,6])
        ax.tick_params(colors=muted,labelsize=8,length=2)
        for spine in ax.spines.values():
            spine.set_color("#5d506f")
        line,=ax.plot([],[],color="#fff7e6",lw=1.1,alpha=.9)
        ratio=ax.text(.04,.93,"",transform=ax.transAxes,color=ink,fontsize=10)
        panels.append((ax,image,line,ratio,None))
    clock=fig.text(.055,.045,"",color=muted,fontsize=11)
    writer=FFMpegWriter(fps=18,codec="libx264",
        extra_args=["-pix_fmt","yuv420p","-crf","19","-movflags","+faststart"])
    with writer.saving(fig,str(destination),dpi=104):
        for pair in zip(standing,turning,strict=True):
            for j,(t,data,m) in enumerate(pair):
                ax,image,line,ratio,old_contour=panels[j]
                if old_contour is not None:
                    old_contour.remove()
                image.set_data(data)
                contour=ax.contour(np.linspace(-8.05,8.05,len(data)),np.linspace(-8.05,8.05,len(data)),
                                   data,levels=[.5*data.max()],colors=["#fff2d6"],linewidths=.9)
                quad=m[2]+1j*m[3]
                angle=.5*np.angle(quad)
                width=np.sqrt((m[4]+abs(quad))/(m[4]-abs(quad)))
                length=4.7 if width>=1.02 else 0.
                line.set_data(np.array([-1,1])*length*np.cos(angle),
                              np.array([-1,1])*length*np.sin(angle))
                ratio.set_text(f"width ratio  {width:.3f}")
                panels[j]=(ax,image,line,ratio,contour)
            clock.set_text(f"Elapsed time  {pair[0][0]:5.1f}       Outline at half-maximum energy density")
            writer.grab_frame()
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=HERE/"standing-and-turning.mp4")
    render(p.parse_args().out)
