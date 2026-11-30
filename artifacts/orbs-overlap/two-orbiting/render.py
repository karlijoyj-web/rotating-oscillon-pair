"""Draw measured fields in fixed lab coordinates. Never rotate or repeat a frame to make an orbit."""
import argparse
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

from collide import BLOCK, HERE
from dense import unpack
from measure import winding

PAPER = "#fbf7ef"
INK = "#231d38"
MUTED = "#5b5664"
SEA = "#12152e"
WHITE = "#fff3cc"
CORAL = "#d47f6e"
TEAL = "#207c77"
PURPLE = "#7453a5"
MAP = LinearSegmentedColormap.from_list("flat_water", [
    (0,SEA),(.05,"#202346"),(.16,"#363560"),(.31,"#555287"),
    (.50,"#5c86a4"),(.69,"#84c5c1"),(.84,"#e2dda1"),(1,"#fff3cd")])
plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,
                     "axes.spines.right":False,"axes.unicode_minus":True})


def text(fig,x,y,s,size,weight="normal",color=INK,ha="left"):
    return fig.text(x,y,s,fontsize=size,fontweight=weight,color=color,ha=ha,va="center")


def rule(fig,y):
    fig.add_artist(Line2D([.050,.951],[y,y],transform=fig.transFigure,color="#d3cddb",lw=.85))


def panel(fig, rect, limits):
    ax = fig.add_axes(rect)
    ax.set_facecolor(SEA)
    ax.set(xlim=limits[:2],ylim=limits[2:],aspect="equal",xticks=[],yticks=[])
    for spine in ax.spines.values():
        spine.set_visible(False)
    return ax


def show_field(ax, image, x, y):
    limits = ax.get_xlim()+ax.get_ylim()
    extent = (x[0]-BLOCK/2,x[-1]+BLOCK/2,y[0]-BLOCK/2,y[-1]+BLOCK/2)
    im = ax.imshow(image,origin="lower",extent=extent,interpolation="bilinear",
                   cmap=MAP,vmin=0,vmax=.101*65535)
    ax.set(xlim=limits[:2],ylim=limits[2:])
    return im


def phase_still():
    fig=plt.figure(figsize=(14,6.7),dpi=145,facecolor=PAPER)
    text(fig,.051,.929,"Where the clock sends the energy",30,"bold")
    text(fig,.052,.861,"Two equal bubbles meet head-on at 0.24 of sound speed. In the 45°, 90° and 135° throws, the lower clock starts ahead.",14,color=MUTED)
    rule(fig,.814)
    labels=("0","45","90","135","180","90swap")
    desc=("In step","⅛ cycle","¼ cycle","⅜ cycle","½ cycle","Lead swapped")
    scores=json.loads((HERE/"scores.json").read_text())["runs"]
    width=.137
    for i,(phase,sub) in enumerate(zip(labels,desc)):
        start=.055+i*.152
        name=f"p{phase}-f"
        metric=scores[name]
        title="90°" if phase=="90swap" else phase+"°"
        text(fig,start+width/2,.765,title,22,"bold",ha="center")
        text(fig,start+width/2,.712,sub,11,color=MUTED,ha="center")
        ax=panel(fig,[start,.254,width,.422],(-34,34,-66,66))
        with np.load(HERE/"runs"/(name+".npz")) as d:
            k=int(np.flatnonzero(d["t"]==300)[0])
            show_field(ax,d["maps"][k],d["x"],d["y"])
        ax.axhline(0,color="#f6f4fb",alpha=.46,lw=.65,ls=(0,(2,4)))
        for branch in metric["branches"]:
            p=np.array(branch["center"]); v=np.array(branch["velocity"])
            unit=v/np.linalg.norm(v)
            lo=p-9*unit; hi=p-3*unit
            ax.annotate("",xy=hi,xytext=lo,arrowprops=dict(arrowstyle="->",lw=1.05,
                        color="#ffab89",shrinkA=0,shrinkB=0))
        text(fig,start+width/2,.205,f"Above   {100*metric['upper']:.1f}%",11,"bold",ha="center")
        text(fig,start+width/2,.159,f"Below   {100*metric['lower']:.1f}%",11,color=MUTED,ha="center")
    rule(fig,.118)
    text(fig,.052,.075,"At time 300. Percent of starting energy on either side of the dotted line. The outer sponge has absorbed the missing share.",11,color=MUTED)
    fig.savefig(HERE/"the-phase-dial.png",facecolor=PAPER)
    plt.close(fig)


def spin_film(label):
    tr=json.loads((HERE/"tracks"/(label+".json")).read_text())
    tracks,t=tr["frames"],np.array(tr["times"])
    with np.load(HERE/"runs"/(label+".npz")) as d:
        x,y,field=d["x"],d["y"],d["maps"]
        offset,dx,speed=float(d["offset"]),float(d["dx"]),float(d["speed"])
    measure_t=t
    dense_file=HERE/"dense"/f"{label.split('-t')[0]}-{int(t[-1])}.npz"
    if dense_file.exists():
        with np.load(dense_file) as d:
            measure_t,tracks=unpack(d["rows"])
    spells=winding(tracks,measure_t)
    best=max(spells,key=lambda s:abs(s["swing"]))
    # Give a genuine uninterrupted segment a place in the film even if a later
    # sampled segment lasts longer. The whole movie runs forward through the archive.
    group=(measure_t>=best["swing_start"])&(measure_t<=best["swing_end"])
    centers=np.array([tracks[k]["points"] for k in np.flatnonzero(group)])
    v=centers[:,1]-centers[:,0]
    a=np.unwrap(2*np.arctan2(v[:,1],v[:,0]))/2
    turns=(a-a[0])/(2*np.pi)
    sense="clockwise" if turns[-1]<0 else "counterclockwise"
    absolute=np.abs(turns)
    good_t=measure_t[group]
    lo,hi=good_t[0],good_t[-1]
    distances=np.array([f["separation"] if f["resolved"] else np.nan for f in tracks])
    fig=plt.figure(figsize=(11.5,6.75),dpi=112,facecolor=PAPER)
    text(fig,.051,.931,"Two, orbiting",31,"bold")
    text(fig,.052,.865,f"Flat water   ·   launch speed {speed:.3f} c   ·   sideways offset {offset:g}   ·   grid spacing {dx:.3f}",12,color=MUTED)
    timer=text(fig,.95,.923,"",17,"bold",ha="right")
    rule(fig,.814)
    ax=panel(fig,[.048,.115,.46,.651],(-26,26,-26,26))
    im=show_field(ax,field[0],x,y)
    ax.plot([-22,-12],[-22,-22],color=WHITE,lw=1.8)
    ax.text(-17,-20.5,"10 units",color=WHITE,fontsize=8,ha="center")
    text(fig,.53,.741,"Turns with two visible cores",18,"bold")
    count=text(fig,.53,.637,"",29,"bold",color=PURPLE)
    status=text(fig,.532,.558,"",10.5,color=MUTED)
    graph=fig.add_axes([.57,.228,.366,.236],facecolor=PAPER)
    graph.set_xlim(0,t[-1])
    top=max(2.5,float(absolute.max())+.3)
    graph.set_ylim(-.06,top)
    graph.set_yticks(np.arange(0,np.floor(top)+1,1 if top<6 else 2))
    graph.set_xlabel("Time since release",fontsize=10,color=MUTED,labelpad=6)
    graph.set_ylabel("Turns",fontsize=10,color=MUTED)
    graph.tick_params(colors=MUTED,labelsize=9,length=3)
    graph.grid(axis="y",color="#ddd8e0",lw=.7)
    for side in ("bottom","left"):
        graph.spines[side].set_color("#c2bdc7")
    trackline,=graph.plot([],[],color=PURPLE,lw=2.1)
    cursor=graph.axvline(0,color="#98919d",alpha=.75,lw=.9)
    text(fig,.532,.128,"The counter follows the longest continuous two-core turn.",9.8,color=MUTED)
    rule(fig,.085)
    text(fig,.052,.046,"Color follows the square root of local energy. The camera stays fixed. Each frame comes from the field calculation.",9.7,color=MUTED)
    writer=FFMpegWriter(fps=18,codec="libx264",extra_args=["-crf","18","-pix_fmt","yuv420p","-movflags","+faststart"])
    # Advance uniformly in simulation time. Include the uncut follow-through.
    times_to_show=np.arange(0,t[-1]+1,8)
    with writer.saving(fig,HERE/"two-orbiting.mp4",dpi=112):
        for now in times_to_show:
            k=int(np.searchsorted(t,now))
            m=int(np.searchsorted(measure_t,now))
            im.set_data(field[k])
            timer.set_text(f"t = {int(now):,}")
            j=np.searchsorted(good_t,now,side="right")
            count.set_text(f"{absolute[j-1] if j else 0:.2f}  {sense}")
            if now < lo:
                message="Approaching the counted interval"
            elif now <= hi:
                message=f"Two resolved peaks   ·   separation {distances[m]:.1f}"
            else:
                message=("Count closed   ·   two peaks visible again" if tracks[m]["resolved"]
                         else "Count closed   ·   the middle has filled in")
            status.set_text(message)
            trackline.set_data(good_t[:j],absolute[:j])
            cursor.set_xdata([now,now])
            writer.grab_frame(facecolor=PAPER)
    plt.close(fig)
    if len(best["returns"])>=2:
        one_lap(field,x,y,t,best["returns"][0]["t"],best["returns"][1]["t"])


def one_lap(fields,x,y,t,first,second):
    """An explicitly replayed lap between successive measured azimuth returns."""
    from PIL import Image, ImageDraw, ImageFont
    from matplotlib.font_manager import findfont,FontProperties
    a=int(np.searchsorted(t,first)); b=int(np.searchsorted(t,second))
    bounds=(abs(x)<18,abs(y)<18)
    rgb=(np.array(MAP(np.linspace(0,1,256)))[:,:3]*255).round().astype(np.uint8)
    palette=Image.new("P",(1,1))
    palette.putpalette(rgb.ravel().tolist())
    title=ImageFont.truetype(findfont(FontProperties(weight="bold")),23)
    info=ImageFont.truetype(findfont(FontProperties()),15)
    frames=[]
    for i in range(a,b):
        view=fields[i][bounds[1]][:,bounds[0]]
        scalar=Image.fromarray(np.clip(view/(.101*65535)*255,0,255).astype(np.uint8))
        large=np.asarray(scalar.resize((412,412),Image.Resampling.BILINEAR))
        page=Image.new("RGB",(448,490),SEA)
        page.paste(Image.fromarray(rgb[large[::-1]]),(18,41))
        pen=ImageDraw.Draw(page)
        pen.text((22,15),"Two, orbiting",font=title,fill=WHITE)
        pen.text((22,457),f"One recorded lap on repeat   ·   t = {t[a]:g} to {t[b]:g}",font=info,fill="#c3c2da")
        frames.append(page.quantize(palette=palette,dither=Image.Dither.NONE))
    if frames:
        frames[0].save(HERE/"one-recorded-lap.gif",save_all=True,append_images=frames[1:],
                       duration=55,loop=0,optimize=False,disposal=1)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--movie")
    parser.add_argument("--phase",action="store_true")
    args=parser.parse_args()
    if args.phase:
        phase_still()
    if args.movie:
        spin_film(args.movie)
