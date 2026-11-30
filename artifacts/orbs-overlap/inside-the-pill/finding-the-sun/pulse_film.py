"""Six unforced beats before and after the crossing, with a fixed camera for each clip."""
import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from scipy.ndimage import map_coordinates

sys.dont_write_bytecode=True
from continue_wave import BASE,HERE,Core
from replay import collide,kernels


def capture(grid,age,path):
    x,y,dx,dt,_,relax,_,_=collide.initial_state(collide.glancing_launch("g123-b11.89-"+grid))
    with np.load(path) as d:
        q,old=d["q"],d["old"]
        assert d["t"]==age
    core=Core(x,y,dx,dt)
    axis=np.linspace(-9,9,161)
    xx,yy=np.meshgrid(axis,axis)
    signed,energy,center=[],[],[]
    previous=None
    coords=None
    steps=round(.2/dt)
    with tempfile.TemporaryDirectory() as tmp:
        _,advance=kernels(tmp)
        for _ in range(150):
            u=q[core.inner]
            c=u[core.mid].mean()
            if coords is None and previous is not None and previous<0<=c:
                _,moment=core.read(q,old,with_map=True)
                theta=.5*np.angle(moment)
                rx=xx*np.cos(theta)-yy*np.sin(theta)
                ry=xx*np.sin(theta)+yy*np.cos(theta)
                coords=[(ry-core.y[0,0])/dx,(rx-core.x[0,0])/dx]
            if coords is not None:
                density,_=core.read(q,old,with_map=True)
                signed.append(map_coordinates(u,coords,order=3))
                energy.append(map_coordinates(density,coords,order=3))
                center.append(c)
                if len(center)==114:break
            previous=c
            advance(q,old,relax,len(x),len(y),steps,dt,dx,1)
            if steps%2:q,old=old,q
    assert len(center)==114
    return np.array(signed),np.array(energy),np.array(center),axis


def render(grid,late,dest):
    captures=[capture(grid,80000,BASE/f"state-{grid}.npz"),
              capture(grid,late,HERE/"gpu-runs"/f"state-{grid}-{late}.npz"),
              capture(grid,4000,HERE/"runs"/f"release-{grid}"/f"state-{grid}-4000.npz")]
    records=[json.loads((root/f"read-{grid}-{age}.json").read_text())
             for root,age in ((HERE/"runs",80000),(HERE/"gpu-runs",late))]
    bg,ink,muted="#111321","#f9eff2","#c7c3d6"
    cmap=LinearSegmentedColormap.from_list("scalar",["#f8b4b9","#a05d84",bg,"#537d9d","#b9e9eb"])
    plt.rcParams.update({"font.family":"Avenir Next","text.color":ink,"axes.labelcolor":muted,
                         "xtick.color":muted,"ytick.color":muted})
    fig=plt.figure(figsize=(12,6.7),dpi=110,facecolor=bg)
    fig.text(.057,.932,"The pill keeps its pulse",fontsize=27,weight="bold")
    fig.text(.058,.875,"Six beats from the pair at two ages, beside a separately prepared round core. Every clip starts as the center rises through zero.",
             fontsize=11.7,color=muted)
    panels=[]; images=[]; contours=[None]*len(captures)
    captions=[f"{100*o['spin_fraction']:.2f}% of launch spin    ·    width ratio {o['shape_ratio']:.2f}" for o in records]
    captions.append("Width ratio stayed below 1.008 for 4,000 units")
    titles=["Pair at 80,000",f"Pair at {late:,}","Prepared round core"]
    for i,(data,title,caption) in enumerate(zip(captures,titles,captions)):
        xstart=.05+.314*i
        ax=fig.add_axes([xstart,.361,.274,.485],facecolor=bg)
        ax.set(xticks=[],yticks=[],xlim=(-9,9),ylim=(-9,9))
        for side in ax.spines.values():side.set_visible(False)
        image=ax.imshow(data[0][0],origin="lower",extent=(-9,9,-9,9),
                        vmin=-3.12,vmax=3.12,cmap=cmap,interpolation="bilinear")
        ax.text(.025,.955,title,transform=ax.transAxes,va="top",fontsize=13,weight="bold")
        fig.text(xstart+.137,.334,caption,ha="center",fontsize=10,color=muted)
        panels.append(ax);images.append(image)
    ax=fig.add_axes([.09,.12,.82,.143],facecolor=bg)
    t=.2*np.arange(len(captures[0][2]))
    for data,color,style,label in zip(captures,("#cc9bbf","#9fe2e9","#edd399"),("-","--",":"),("Early pair","Late pair","Prepared core")):
        ax.plot(t,data[2],style,color=color,lw=1.8,label=label)
    ax.spines["bottom"].set_color("#646175");ax.spines["left"].set_color("#646175")
    ax.spines["right"].set_visible(False);ax.spines["top"].set_visible(False)
    ax.set(xlim=(0,t[-1]),ylim=(-3.4,3.4),yticks=[-3,0,3],xlabel="Time since the first frame")
    ax.legend(loc="lower right",bbox_to_anchor=(1,1),ncol=3,frameon=False,fontsize=9,labelcolor=ink)
    guide=ax.axvline(0,color="#f6deb7",lw=1)
    fig.text(.057,.029,"Shared color scale for the signed field. White follows half-maximum energy. Each camera starts along the bar.",
             color=muted,fontsize=9)
    fig.canvas.draw()
    w,h=fig.canvas.get_width_height()
    # H.264 uses even dimensions; the figure height is cropped by at most one pixel.
    encoded_h=h-h%2;encoded_w=w-w%2
    encoder=subprocess.Popen(["ffmpeg","-hide_banner","-loglevel","error","-xerror","-y","-f","rawvideo",
        "-pixel_format","rgb24","-video_size",f"{encoded_w}x{encoded_h}","-framerate","16","-i","-",
        "-an","-c:v","libx264","-threads","2","-crf","18","-pix_fmt","yuv420p","-movflags","+faststart",str(dest)],
        stdin=subprocess.PIPE)
    try:
        for j,elapsed in enumerate(t):
            for i,(u,e,_,axis) in enumerate(captures):
                images[i].set_data(u[j])
                if contours[i] is not None:contours[i].remove()
                contours[i]=panels[i].contour(axis,axis,e[j],levels=[.5*e[j].max()],colors=["#fff6e8"],linewidths=.9)
            guide.set_xdata([elapsed,elapsed])
            fig.canvas.draw()
            pixels=np.asarray(fig.canvas.buffer_rgba())[:encoded_h,:encoded_w,:3]
            encoder.stdin.write(np.ascontiguousarray(pixels).tobytes())
        encoder.stdin.close()
        if encoder.wait():raise RuntimeError("Movie encoding failed")
    finally:
        if encoder.poll() is None:encoder.kill();encoder.wait()
        plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("late",type=int);p.add_argument("--grid",default="f")
    p.add_argument("--out",type=Path,default=HERE/"six-beats.mp4")
    a=p.parse_args();render(a.grid,a.late,a.out)
