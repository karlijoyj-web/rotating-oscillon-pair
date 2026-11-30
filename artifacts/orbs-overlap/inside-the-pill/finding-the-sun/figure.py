"""Put the true core maps alongside the pitch and spin history."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE=Path(__file__).resolve().parent


def draw(late,output):
    d=json.loads((HERE/"measurements.json").read_text())
    bg,ink,muted,border="#141323","#f9eff1","#d0c7d9","#494454"
    aqua,rose,gold="#a4dfe2","#f0a3bc","#f8cf85"
    cmap=LinearSegmentedColormap.from_list("core",["#141323","#393054","#73518d","#b796d8","#fff2fd"])
    plt.rcParams.update({"font.family":"Avenir Next","text.color":ink,"axes.labelcolor":muted,
        "xtick.color":muted,"ytick.color":muted,"axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":border,"axes.facecolor":bg})
    fig=plt.figure(figsize=(12.1,8),facecolor=bg)
    crossed=bool(d["histories"]["gpu-runs-f"].get("mesh_crossing"))
    title="The fourfold crossed. The bar kept turning." if crossed else "The fourfold is approaching the opening"
    fig.text(.055,.932,title,size=26,weight="bold")
    fig.text(.057,.882,"Energy in the core at the same scale. Each view turns the long axis horizontal and averages complete beats.",
             size=12,color=muted)
    stamps=[("runs",80000),("gpu-runs",240000),("gpu-runs",400000),("gpu-runs",late)]
    pictures=[]
    for tag,age in stamps:
        with np.load(HERE/tag/f"picture-f-{age}.npz") as z:
            pictures.append((z["axis"],z["density"]))
    vmax=max(a.max() for x,a in pictures)
    for i,((tag,age),(x,a)) in enumerate(zip(stamps,pictures)):
        left=.056+i*.235
        ax=fig.add_axes([left,.505,.211,.318])
        ax.imshow(a,extent=(x[0],x[-1],x[0],x[-1]),origin="lower",cmap=cmap,vmin=0,vmax=vmax,interpolation="bilinear")
        ax.contour(x,x,a,levels=[.5*a.max()],colors=["#d2c9da"],linewidths=.8)
        row=next(v for v in d["dense"][tag+"-f"] if v["age"]==age)
        px,py=row["positive_peak_xy"]
        points=[(px,py),(-px,-py)] if abs(px)+abs(py)>0 else [(0.,0.)]
        for xx,yy in points:
            ax.scatter(xx,yy,s=28,marker="+",c="#532c60",linewidths=1.35)
        ax.set(xlim=(-8,8),ylim=(-8,8),xticks=[],yticks=[])
        for spine in ax.spines.values():spine.set_visible(False)
        ax.set_title(f"{age:,}",fontsize=15,weight="bold",pad=6)
        fig.text(left+.1055,.474,f"Width ratio  {row['shape_ratio']:.2f}",ha="center",fontsize=11,color=muted)
    fig.text(.057,.423,"Crosses mark the brightest spots. The outline follows half the peak energy density. A width ratio of 1.00 is round.",color=muted,fontsize=10.5)
    pitch=fig.add_axes([.085,.123,.37,.222]);spin=fig.add_axes([.57,.123,.37,.222])
    for ax in (pitch,spin):
        ax.set_xlabel("Simulation time (millions)",fontsize=10.5)
        ax.grid(axis="y",color=border,alpha=.65,lw=.65)
        ax.tick_params(labelsize=9,length=3)
    for grid,col,style,name in (("f",rose,"-","0.1333 grid"),("h",aqua,"--","0.10 grid")):
        earlier=d["histories"]["runs-"+grid]
        newer=d["histories"]["gpu-runs-"+grid]
        rows=[v for v in earlier["intervals"] if v["mid"]<newer["first"]]+newer["intervals"]
        t=np.array([v["mid"] for v in rows])/1e6
        delta=1000*(np.array([v["fourfold"] for v in rows])-newer["mesh_cutoff"])
        y=100*np.array([v["spin"] for v in rows])
        pitch.plot(t,delta,style,color=col,lw=2,label=name)
        spin.plot(t,y,style,color=col,lw=2)
        if "mesh_crossing" in newer:
            tt=newer["mesh_crossing"]["estimate"]/1e6
            pitch.scatter(tt,0,color=col,edgecolor=bg,s=45,zorder=5)
            spin.scatter(tt,np.interp(tt,t,y),color=col,edgecolor=bg,s=45,zorder=5)
    pitch.axhline(0,color=gold,lw=1.15,ls=(0,(3,3)))
    pitch.set_title("Fourfold pitch above or below its cutoff",loc="left",size=13,weight="bold",pad=10)
    pitch.set_ylabel("Pitch difference   × 1,000",fontsize=10)
    spin.set_title("Spin still inside radius 16",loc="left",size=13,weight="bold",pad=10)
    spin.axhline(1,color=gold,lw=.8,ls=(0,(2,4)),alpha=.8)
    spin.text(.08,1.25,"1% of launch",color=gold,fontsize=8,transform=spin.get_yaxis_transform(),va="bottom")
    spin.set_ylabel("Share of the launch spin",fontsize=10)
    spin.yaxis.set_major_formatter(FuncFormatter(lambda y,_:f"{y:g}%"));spin.set_ylim(bottom=0)
    pitch.legend(loc="lower right",frameon=False,fontsize=9)
    far_f=d["histories"]["gpu-runs-f"]["last"]/1e6
    far_h=d["histories"]["gpu-runs-h"]["last"]/1e6
    fig.text(.057,.035,f"Dots mark the openings. Each grid starts from its own 80,000 state. The 0.1333 grid reaches {far_f:g} million and the 0.10 grid reaches {far_h:g} million.",
             color=muted,fontsize=10)
    fig.savefig(output,dpi=150,facecolor=bg)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("late",type=int)
    p.add_argument("--out",type=Path,default=HERE/"what-became-of-the-pill.png")
    a=p.parse_args();draw(a.late,a.out)
