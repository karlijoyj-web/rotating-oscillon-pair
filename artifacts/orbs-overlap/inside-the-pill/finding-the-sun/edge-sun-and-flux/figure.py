"""Render the measured captures, standing axis switches and late spin balance."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
from scipy.integrate import cumulative_trapezoid

HERE=Path(__file__).resolve().parent
INK="#192c39"
TEAL="#187c72"
VIOLET="#72539c"
AMBER="#a65122"
GRID="#d9dcda"


def style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y",color=GRID,linewidth=.7)
    ax.spines[["top","right"]].set_visible(False)
    ax.spines[["left","bottom"]].set_color("#aab4b3")
    ax.tick_params(length=3,color="#81908f",labelcolor=INK)
    ax.set_facecolor("#fdfcf9")


def draw(out):
    result=json.loads((HERE/"results.json").read_text())
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"text.color":INK,
                         "axes.labelcolor":INK,"axes.titlecolor":INK,"axes.titleweight":"bold",
                         "legend.frameon":False,"legend.fontsize":9})
    fig=plt.figure(figsize=(11.8,8.6),facecolor="#fdfcf9")
    fig.text(.075,.95,"Capture, shape and the late spin budget",size=23,weight="bold")
    fig.text(.076,.912,"Glancing collisions and free releases in a two-dimensional real scalar field",size=12)
    gs=fig.add_gridspec(2,2,left=.078,right=.965,top=.815,bottom=.105,hspace=.73,wspace=.35,
                        height_ratios=[1,1.04])
    ax=fig.add_subplot(gs[0,0])
    edge=result["edge"]
    points=[(-1,abs(edge["archived"]["speed-minus"]["turns"]),False),
            (1,abs(edge["archived"]["speed-plus"]["turns"]),False)]
    points += [(int(bp)/100,abs(r["turns"]),r["capture"]) for bp,r in edge["cases"].items() if int(bp)!=-100]
    for outcome,color,marker,label in ((False,AMBER,"o","Left the core"),(True,TEAL,"^","Held through 2,400")):
        values=[(x,y) for x,y,c in points if c==outcome]
        x,y=np.array(values).T
        ax.vlines(x,0,y,color=color,lw=1.1,alpha=.45)
        ax.scatter(x,y,s=55,marker=marker,color=color,edgecolors="white",linewidths=.6,zorder=3,label=label)
    ax.set(ylim=(0,9.3),xlim=(-1.1,1.1),xlabel="Launch speed change (%)",ylabel="Clockwise turns from t = 100")
    ax.set_title("Which launches stayed?",loc="left",pad=12,size=15)
    ax.set_yticks([0,2,4,6,8])
    ax.legend(loc="upper left",bbox_to_anchor=(0,1.01),borderaxespad=.1)
    style(ax)
    ax=fig.add_subplot(gs[0,1])
    for file,label,color,ls in ((HERE.parent/"boundary-and-oval"/"oval-h-standing.npz","Full oval",VIOLET,"-"),
             (HERE/"sun-h-half.npz","Half oval",TEAL,"-"),(HERE/"sun-h-round.npz","Round core","#526471","--")):
        rows=np.load(file)["rows"]
        t=rows[:,0]
        mask=t>=5700
        q=(rows[:,3]+1j*rows[:,4])/rows[:,5]
        signed=100*np.sign(q.real)*(np.sqrt((1+abs(q))/(1-abs(q)))-1)
        ax.plot(t[mask],signed[mask],ls,color=color,lw=1.7,label=label)
    ax.set(xlim=(5700,6000),ylim=(-25,25),ylabel="Excess width on x (+) or y (−), %",xlabel="Time since release")
    ax.set_title("The long axis changes sides",loc="left",pad=12,size=15)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,1.025),ncol=3,fontsize=8.5,columnspacing=1.1)
    ax.set_yticks([-20,-10,0,10,20])
    style(ax)
    ax=fig.add_subplot(gs[1,:])
    window=result["spin"]["forward"]["matched_mean"]
    with np.load(HERE/"spin-forward.npz") as z:
        d=dict(zip(z["stock_columns"].tolist(),z["stock"].T))
        r=dict(zip(z["ring_columns"].tolist(),z["ring"].T))
        age=int(z["age"])
    t=d["t"]
    elapsed=np.linspace(window["start"]-age,window["end"]-age,400)
    offsets=np.linspace(-96,96,721)
    def mean_on(clock,val):
        return np.trapezoid(np.interp(elapsed[:,None]+offsets,clock,val),x=offsets,axis=1)/192
    def change(clock,val):
        y=mean_on(clock,val)
        return (y-y[0])*1000
    angle=-.5*np.unwrap(np.angle(d["Qreal"]+1j*d["Qimag"]))
    cycles=np.interp(elapsed,t,angle)
    cycles=(cycles-cycles[0])/(2*np.pi)
    stock=-change(t,d["Kskew40"])
    grid_flux=change(t,cumulative_trapezoid(d["Fgrid40"],t,initial=0))
    torque_loss=-change(t,cumulative_trapezoid(d["torque40"],t,initial=0))
    ring=change(r["t"],cumulative_trapezoid(r["F40_2048"],r["t"],initial=0))
    ax.fill_between(cycles,0,grid_flux,color="#c5e2da",label="Transport across r = 40 (grid flux)")
    ax.fill_between(cycles,grid_flux,grid_flux+torque_loss,color="#dfd4ed",label="Torque from the square grid")
    ax.plot(cycles,stock,color=INK,lw=1.8,label="Measured spin lost inside r = 40")
    ax.plot(cycles,ring,color=TEAL,lw=1.6,ls="--",label="Circular stress measurement")
    ax.set(xlim=(0,10),ylim=(0,3.5),xlabel="Clockwise turns",ylabel="Cumulative spin loss (×10⁻³)")
    ax.set_title("Ten late turns, with both receivers recording",loc="left",pad=12,size=15)
    ax.legend(loc="upper left",ncol=1,fontsize=9)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True,nbins=11))
    style(ax)
    fig.text(.078,.032,"Speed and oval controls use spacing 0.10. The spin replay uses spacing 2/15 and begins at age 4,120,000.",
             size=9,color="#4b5d64")
    fig.savefig(out,dpi=170,facecolor=fig.get_facecolor(),metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE/"three-measurements.png")
    draw(cli.parse_args().out)
