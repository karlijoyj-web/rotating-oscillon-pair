"""Outward tracks and the signed and peak deformation of the two oval releases."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
import numpy as np

from score import HERE,table


def render(destination):
    score=json.loads((HERE/"checks.json").read_text())
    bg,ink,muted="#faf8f4","#242032","#655e6b"
    violet,teal,copper="#7053a7","#197d79","#ad5e32"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,
        "text.color":ink,"axes.labelcolor":ink,"xtick.color":muted,"ytick.color":muted,
        "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#aea5ad",
        "axes.facecolor":bg,"figure.facecolor":bg,"axes.titleweight":"bold"})
    fig=plt.figure(figsize=(12,8.6),dpi=145)
    fig.text(.072,.944,"The slower pair and the standing oval",fontsize=25,weight="bold")
    fig.text(.073,.906,"One collision repeated in a wider box. One rotating remnant released with and without spin.",
             fontsize=11.7,color=muted)
    gs=fig.add_gridspec(2,2,left=.077,right=.97,top=.82,bottom=.09,wspace=.28,hspace=.65)
    image_ax,track,signed,peak=[fig.add_subplot(gs[i,j]) for i,j in ((0,0),(0,1),(1,0),(1,1))]
    with np.load(HERE/"slower-x2.npz") as z:
        img=z["frames"][np.flatnonzero(z["frame_t"]==1300).item()]
        x,y=z["x"],z["y"]
        img=img/(x[1]-x[0])**2
    cmap=LinearSegmentedColormap.from_list("density",["#211c34","#51416d","#a2647f","#f4bb96","#ffead1"])
    image_ax.imshow(img,extent=(x[0]-.4,x[-1]+.4,y[0]-.4,y[-1]+.4),origin="lower",
                    cmap=cmap,norm=PowerNorm(gamma=.48,vmin=0,vmax=img.max()),interpolation="nearest")
    image_ax.set(xlim=(-128,128),ylim=(-56,56),xlabel="Horizontal position",ylabel="Vertical position")
    for edge in (-52,52):
        image_ax.axvline(edge,color="#ecc19d",ls="--",lw=1)
    for edge in (-116,116):
        image_ax.axvline(edge,color="#a9dfd2",ls=":",lw=1.4)
    image_ax.set_title("Both lumps beyond the old box",loc="left",pad=10)
    image_ax.text(.025,.93,"Energy density at t = 1,300",color="white",transform=image_ax.transAxes,
                  fontsize=9,va="top")
    image_ax.text(.975,.06,"49.2% of launch energy in each lobe",ha="right",color="white",
                  transform=image_ax.transAxes,fontsize=9)
    for scale,color,label,style in ((2,teal,"Doubled box","-"),(1,copper,"Original box","--")):
        path=HERE/f"slower-x{scale}.npz"
        v=table(path)
        E=score["slower"]["boxes"][str(scale)]["launch_energy"]
        both=(np.minimum(v["E8_left"],v["E8_right"])>.2*E)&(v["t"]>=500)
        xpos=.5*(v["x_right"]-v["x_left"])
        track.plot(v["t"][both],xpos[both],style,c=color,lw=2.3,label=label)
    for h,color,style in ((52,copper,"--"),(116,teal,":")):
        track.axhline(h,c=color,ls=style,lw=1.1,alpha=.8)
        track.text(505,h+3,f"Strip begins at {h}",color=color,fontsize=8.5)
    track.set(xlabel="Time since launch",ylabel="Lobe center   |x|",xlim=(490,1650),ylim=(0,135))
    track.set_title("Moving the sponge delays absorption",loc="left",pad=10)
    track.legend(frameon=False,loc="lower right",fontsize=9)
    v=table(HERE/"oval-h-standing.npz")
    sign=np.sign(v["Qreal"][0])
    mask=v["t"]<=210
    signed.axhline(0,c="#afa6b2",lw=1)
    signed.plot(v["t"][mask],sign*v["Qreal"][mask]/v["inertia"][mask],c=violet,lw=1.9)
    signed.set(xlabel="Time since release",ylabel="Signed quadrupole / inertia",xlim=(0,210),ylim=(-.26,.26))
    signed.text(209,.225,"long on its initial axis",color=muted,fontsize=8.5,ha="right")
    signed.text(209,-.245,"long on the other axis",color=muted,fontsize=8.5,ha="right")
    signed.set_title("Zero spin, alternating long axis",loc="left",pad=10)
    for name,color,label in (("standing",violet,"Zero spin"),("rotating",teal,"Original spin")):
        for grid,style in (("h","-"),("f",":")):
            ov=score["ovals"][grid][name]
            a=np.asarray(ov["peak_amplitudes"])
            ratio=np.sqrt((1+a)/(1-a))
            peak.plot(ov["bin_centers"],ratio,style,color=color,lw=2,
                      label=label if grid=="h" else None)
    peak.axhline(1.02,ls="--",c="#aaa0a8",lw=1)
    peak.text(5900,1.027,"Sustained-roundness test",ha="right",color=muted,fontsize=8.5)
    peak.set_title("The peak oval shape persists",loc="left",pad=10)
    peak.set(xlabel="Time since release",ylabel="Peak width ratio per 200 units",xlim=(0,6000),ylim=(1,1.27))
    peak.legend(frameon=False,loc="center left",fontsize=9)
    peak.text(.99,.56,"Solid  Δx = 0.10\nDotted  Δx = 2/15",transform=peak.transAxes,ha="right",
              fontsize=8.5,color=muted)
    for ax in (track,signed,peak):
        ax.grid(axis="y",color="#ddd7d9",lw=.6,alpha=.65)
        ax.set_axisbelow(True)
    fig.savefig(destination)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=HERE/"two-controls.png")
    render(p.parse_args().out)
