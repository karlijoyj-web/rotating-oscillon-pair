"""Draw the measured histories, sampled receiver stress and decay residuals."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np

HERE=Path(__file__).resolve().parent
BG, PANEL, INK, MUTED, LINE="#141423","#1b1a2b","#fff3ed","#c4bccf","#464256"
ROSE, BLUE, GOLD, GREEN="#f4a5bb","#8edce7","#ffc975","#b6dec1"
STYLE={"f":(ROSE,"-","o"),"h":(BLUE,"--","D")}


def compact(x,_pos=None):
    if x>=1e6:return f"{x/1e6:g}M"
    if x>=1000:return f"{x/1000:g}k"
    return f"{x:g}"


def log_time(ax,end):
    ax.set_xscale("log")
    ax.set_xlim(870,end*1.13)
    ax.set_xticks([1e3,1e4,1e5,1e6,4e6])
    ax.xaxis.set_major_formatter(FuncFormatter(compact))


def draw():
    data=json.loads((HERE/"spin-history.json").read_text())
    early=json.loads((HERE/"early-history.json").read_text())
    plt.rcParams.update({"font.family":"Avenir Next","font.size":10.5,"text.color":INK,
                         "axes.labelcolor":MUTED,"axes.edgecolor":LINE,"xtick.color":MUTED,
                         "ytick.color":MUTED,"axes.facecolor":PANEL,"figure.facecolor":BG})
    fig,axes=plt.subplots(4,2,figsize=(13.7,15.0))
    fig.subplots_adjust(left=.095,right=.964,top=.895,bottom=.071,wspace=.26,hspace=.71)
    fig.text(.065,.968,"The bar loses spin on both sides of the opening",fontsize=25,weight="bold")
    fig.text(.066,.943,"One unforced launch. Core measurements use a fixed radius of 16. Time and angular momentum are in simulation units.",
             fontsize=12,color=MUTED)
    grid_handles=[Line2D([],[],color=col,ls=ls,marker=mark,ms=4,lw=2,label=label)
                  for (col,ls,mark),label in zip(STYLE.values(),("Spacing 2/15","Spacing 0.10"))]
    fig.legend(handles=grid_handles,ncol=2,frameon=False,loc="center left",bbox_to_anchor=(.06,.925))
    end=max(v["end"] for v in data.values())
    axj,axlog,rate,turn,pitch,stress,residual,closure=axes.flat
    titles=("Spin remaining in the core","The same spin on logarithmic axes",
            "Average spin lost per unit time","Angular speed of the bar",
            "Fourfold pitch relative to the grid cutoff","Angular momentum crossing radius 40",
            "Residuals in the common fitting interval","Core loss versus the radius-16 microphone")
    ylabels=("|J|","|J|","−d|J|/dt","Radians per time unit",
             "Clock pitch minus cutoff","Clockwise outward flux","(Data / fit − 1) × 100, %","(Core loss − flux) / core loss, %")
    for ax,title,ylabel in zip(axes.flat,titles,ylabels):
        ax.set_title(title,loc="left",fontsize=14,weight="bold",color=INK,pad=9)
        ax.set_ylabel(ylabel)
        ax.set_xlabel("Simulation time")
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",color=LINE,alpha=.63,linewidth=.6)
        ax.tick_params(labelsize=9)
    axj.set_xlim(-.025e6,end*1.025)
    axj.xaxis.set_major_formatter(FuncFormatter(compact))
    axj.set_ylim(0,1.06*max(k["L16"] for entry in early.values() for k in entry["spin"]))
    for ax in (axlog,rate,turn,pitch,stress):log_time(ax,end)
    axlog.set_yscale("log");rate.set_yscale("log")
    pitch.set_yscale("symlog",linthresh=.0004)
    pitch.set_yticks([-.04,-.01,-.001,0,.001,.004],labels=["−.04","−.01","−.001","0",".001",".004"])
    pitch.axhline(0,color=GOLD,lw=1,ls=":")
    stress.set_yscale("symlog",linthresh=1e-6)
    stress.axhline(0,color=MUTED,lw=.7)
    residual.set_xscale("log");residual.set_xlim(95000,1700000)
    residual.set_xticks([1e5,2e5,4e5,8e5,1.6e6]);residual.xaxis.set_major_formatter(FuncFormatter(compact))
    closure.set_xscale("log");closure.set_xlim(70000,end*1.14)
    closure.set_xticks([1e5,4e5,1e6,4e6]);closure.xaxis.set_major_formatter(FuncFormatter(compact))
    residual.axhline(0,color=MUTED,lw=.7);closure.axhline(0,color=MUTED,lw=.7)
    for grid,entry in data.items():
        col,ls,mark=STYLE[grid]
        v={k:np.array(a) for k,a in entry["series"].items()}
        t,L=v["t"],v["L"]
        first=early[grid]
        for a in (axj,axlog):
            a.plot(t,L,color=col,ls=ls,lw=1.9)
            a.scatter([k["t"] for k in first["spin"]],[k["L16"] for k in first["spin"]],
                      s=24,marker=mark,facecolor=PANEL,edgecolor=col,zorder=4)
        rate.plot(t,v["loss"],color=col,ls=ls,lw=1.5)
        rate.fill_between(t,v["loss"],v["loss_double_window"],color=col,alpha=.16)
        if grid=="f":
            samples=[k for k in first["spin"] if k["measurement"]=="native snapshot"]
            for a,b in zip(samples,samples[1:]):
                rate.hlines((a["L16"]-b["L16"])/(b["t"]-a["t"]),a["t"],b["t"],
                            color=col,ls=":",lw=1.8)
        turn.plot(t,v["omega"],color=col,ls=ls,lw=1.8)
        rot=first["turning"]
        turn.scatter([k["mid"] for k in rot],[k["omega"] for k in rot],marker=mark,s=21,
                     facecolor=PANEL,edgecolor=col)
        pitch.plot(t,v["delta4"],color=col,ls=ls,lw=1.8)
        clocks=[k for k in rot if "pitch" in k]
        pitch.scatter([k["mid"] for k in clocks],[k["pitch"]+4*k["omega"]-entry["cutoff"] for k in clocks],
                      marker=mark,s=21,facecolor=PANEL,edgecolor=col)
        pitch.scatter(entry["crossing"]["estimate"],0,s=36,marker=mark,color=col,edgecolor=BG,zorder=5)
        readings=first["flux"]+entry["flux"]
        for mode,ink in (("total",MUTED),("m4",GOLD),("m6",GREEN)):
            stress.scatter([r["t"] for r in readings],[r[mode] for r in readings],s=21,
                           marker=mark,facecolor=ink if grid=="f" else PANEL,edgecolor=ink,linewidth=.9)
        carrier=[r for r in entry["flux"] if r["carrier4"] is not None and
                 r["t"]>=entry["crossing"]["estimate"]]
        stress.scatter([r["t"] for r in carrier],[r["carrier4"] for r in carrier],
                       marker="+" if grid=="f" else "x",s=23,color="#d1a7f6",linewidth=.9,zorder=4)
        fit=entry["common_fit"]
        for key,ink in (("power_residual_pct",GREEN),("exp_residual_pct",GOLD)):
            residual.plot(fit["residual_t"],fit[key],ls=ls,lw=1.7,color=ink)
        measured=entry["balance"]["matched_Hann_rates"]
        closure.scatter([r["age"]+320 for r in measured],[100*r["fractional_residual"] for r in measured],
                        s=25,marker=mark,facecolor=PANEL,edgecolor=col)
    for ax,entries in ((stress,(("All orders",MUTED),("m = 4",GOLD),("m = 6",GREEN),("Fourfold carrier","#d1a7f6"))),
                       (residual,(("Power law",GREEN),("Exponential",GOLD)))):
        handles=[Line2D([],[],color=c,lw=2,label=name) for name,c in entries]
        ax.legend(handles=handles,frameon=False,ncol=2,fontsize=9,loc="upper left" if ax==residual else "upper right")
    rate.set_ylim(min(min(entry["series"]["loss"]) for entry in data.values())*.70,.023)
    fig.text(.065,.032,"Early open symbols use archived field samples and energy maps. Dotted loss segments average between saved states. "
             "Receiver symbols each average a finite recording.",color=MUTED,fontsize=10)
    fig.text(.065,.016,"Each angular order includes both rotation senses. Purple crosses isolate the fourfold carrier after opening. "
             "Negative points carry the opposite sign of spin.",color=MUTED,fontsize=10)
    fig.savefig(HERE/"spin-and-flux.png",dpi=158,facecolor=BG)
    plt.close(fig)


if __name__=="__main__":
    draw()
