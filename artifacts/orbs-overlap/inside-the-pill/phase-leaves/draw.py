"""Draw the measured local clock phases and their radial scaling on the 0.10 mesh."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.ndimage import map_coordinates
import numpy as np

HERE=Path(__file__).resolve().parent


def draw():
    m=json.loads((HERE/"leaves-h.json").read_text())["matched"]
    with np.load(HERE/"leaves-h.npz") as d:
        x,y,z,bar=d["x"],d["y"],d["A"]*np.exp(1j*d["phase"]),float(d["bar"])
        ring,r=d["ring_phase"],d["radius"]
    bg,ink,muted,grid="#101321","#f6ede0","#c1bfd0","#434356"
    plt.rcParams.update({"font.family":"Avenir Next","font.size":12,"figure.facecolor":bg,
        "axes.facecolor":bg,"text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,
        "ytick.color":muted,"axes.edgecolor":grid,"axes.spines.top":False,"axes.spines.right":False})
    fig=plt.figure(figsize=(11.5,6.65),dpi=150)
    fig.text(.05,.932,"Four leaves inside the turning bar",size=27,weight="bold")
    fig.text(.051,.875,"Local clock phase relative to the center at 80,160. The long axis lies horizontally.",
             size=13,color=muted)
    ax=fig.add_axes([.065,.205,.34,.595])
    unit=np.linspace(-4,4,241)
    X,Y=np.meshgrid(unit,unit)
    world_x=X*np.cos(bar)-Y*np.sin(bar)
    world_y=X*np.sin(bar)+Y*np.cos(bar)
    take=np.array([(world_y-y[0])/(y[1]-y[0]),(world_x-x[0])/(x[1]-x[0])])
    interp=map_coordinates(z,take,order=1)
    signed=np.rad2deg(np.angle(interp))
    cmap=LinearSegmentedColormap.from_list("phase",["#65c9dd","#306a83",bg,"#8a554d","#ffbb82"])
    norm=TwoSlopeNorm(0,-16,16)
    image=ax.imshow(signed,origin="lower",extent=[-4,4,-4,4],cmap=cmap,norm=norm)
    theta=np.arange(361)*np.pi/180
    for radius in r:
        ax.plot(radius*np.cos(theta),radius*np.sin(theta),color=muted,alpha=.45,ls=(0,(2,4)),lw=.7)
    ax.plot(0,0,"+",color=ink,ms=8)
    ax.set_xticks([-4,-2,0,2,4]);ax.set_yticks([-4,-2,0,2,4])
    ax.set_title("Who is ahead and behind",loc="left",weight="bold",pad=9,fontsize=15)
    cbax=fig.add_axes([.083,.135,.305,.021])
    cb=fig.colorbar(image,cax=cbax,orientation="horizontal",ticks=[-16,0,16])
    cb.ax.set_xticklabels(["16°+ behind","in step","16°+ ahead"]);cb.ax.tick_params(labelsize=10)
    chart=fig.add_axes([.545,.32,.405,.38])
    chart.set_title("The lead divided by radius squared",loc="left",weight="bold",fontsize=15,pad=14)
    colors=["#ffe4a0","#f0a6b6","#8cdeea"]
    styles=["-", "--", ":"]
    absolute=np.arange(ring.shape[1])*360/ring.shape[1]
    relative=(absolute-np.rad2deg(bar))%360
    order=np.argsort(relative)
    relative=relative[order]
    measured=np.rad2deg(ring[:,order])/r[:,None]**2
    maximum=np.degrees(.5*m["pitch"]*abs(m["signed_turning"]))
    smooth=np.linspace(0,360,361)
    chart.plot(smooth,maximum*np.sin(np.deg2rad(2*smooth)),color="#9794a6",lw=1.5,
               alpha=.9,label="Pitch × turn prediction")
    for i,radius in enumerate(r):
        chart.plot(relative,measured[i],color=colors[i],ls=styles[i],lw=2.9-i*.45,
                   label=f"r = {int(radius)}")
    chart.axhline(0,color=grid,lw=.75)
    chart.set_xlim(0,360);chart.set_ylim(-1.65,1.65);chart.set_xticks([0,90,180,270,360])
    chart.set_xlabel("Angle from the long axis (degrees)")
    chart.set_ylabel("Phase lead ÷ radius² (° / unit²)")
    handles,labels=chart.get_legend_handles_labels()
    chart.legend(handles,labels,loc="upper center",bbox_to_anchor=(.48,-.26),ncol=2,
                 frameon=False,fontsize=10,labelcolor=ink,columnspacing=1.5)
    fig.text(.051,.045,"The three dotted rings have radii 1, 2 and 3.",color=muted,fontsize=10.5)
    fig.text(.513,.045,"At radius 2 the leaves swing ±3.39°. The pitch × turn rule gives ±5.71°.",
             color=muted,fontsize=10.5)
    fig.savefig(HERE/"four-leaves-at-80000.png")
    plt.close(fig)


if __name__ == "__main__":
    draw()
