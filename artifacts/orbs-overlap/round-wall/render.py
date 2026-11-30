"""Make the field comparison and the short film directly from the computed grids."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.animation import FFMpegWriter
from matplotlib.lines import Line2D
import numpy as np

from crossing import HERE

PAPER = "#fbfaf6"
INK = "#14243a"
MUTED = "#4e6072"
SEA = "#111932"
ORANGE = "#e78750"
BLUE = "#306aa1"
TEAL = "#0b7972"
PURPLE = "#7751a9"
MAP = colors.LinearSegmentedColormap.from_list("bubble", [
    (0, SEA), (.075, "#263753"), (.22, "#3f6495"),
    (.45, "#659ac3"), (.66, "#98d8d2"), (.83, "#fff1af"), (1, "#fff8df")])
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.unicode_minus": True,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.facecolor": PAPER})

def load_frames(label):
    with np.load(HERE/"runs"/f"{label}.npz") as d:
        x,y=d["frame_x"],d["frame_y"]
        step=x[1]-x[0]
        extent=[x[0]-step/2,x[-1]+step/2,y[0]-step/2,y[-1]+step/2]
        return dict(times=d["times"], frames=d["frames"], extent=extent)

def tex(fig,x,y,s,sz=12,color=INK,weight="normal",ha="left",va="center"):
    return fig.text(x,y,s,fontsize=sz,color=color,weight=weight,ha=ha,va=va)

def line(fig,y):
    fig.add_artist(Line2D([.055,.95],[y,y],transform=fig.transFigure,color="#d1d7d7",lw=.9))

def frame_at(data,t):
    k=int(np.searchsorted(data["times"],t))
    if k>=len(data["times"]) or data["times"][k]!=t:
        raise ValueError(f"no recorded field at time {t}")
    return data["frames"][k]

def field(ax,data,t,wall,window):
    ax.set_facecolor(SEA)
    im=ax.imshow(frame_at(data,t),origin="lower",extent=data["extent"],vmin=0,
                 vmax=3.6/4.5*255,cmap=MAP,interpolation="bilinear",aspect="equal")
    ax.set_xlim(window[0],window[1]); ax.set_ylim(window[2],window[3])
    ax.set_xticks([]); ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)
    if wall:
        ax.axhline(0,color=ORANGE,lw=2.0,clip_on=False,zorder=3)
    else:
        ax.axhline(0,color="#d2d7dd",lw=.7,alpha=.65,ls=(0,(3,4)))
    return im

def still():
    fig=plt.figure(figsize=(15,10),facecolor=PAPER)
    tex(fig,.055,.95,"A straight wall can split a round bubble",31,weight="bold")
    tex(fig,.056,.902,"At the gentler speed the two peaks come back together. The faster throw sends them running along the wall.",14)
    line(fig,.868)
    tex(fig,.055,.831,"What the wall sees",17,weight="bold")
    tex(fig,.95,.831,"Each strip is 88 units wide. Orange marks the reflecting wall.",11,MUTED,ha="right")
    start=.186; step=.194; width=.185
    times=(80,160,240,400)
    for i,t in enumerate(times):
        tex(fig,start+i*step+width/2,.784,f"t = {t}",13,weight="bold",ha="center")
    for speed,h,y in ((.12,20,.641),(.24,26,.500)):
        tex(fig,.055,y+.075,f"{speed:.2f} c",19,weight="bold")
        tex(fig,.055,y+.039,f"start height {h}",10.5,MUTED)
        d=load_frames(f"wall-{speed:g}-h{h}-f")
        for i,t in enumerate(times):
            ax=fig.add_axes([start+i*step,y,width,.129])
            field(ax,d,t,True,(-44,44,-.25,27))
    line(fig,.468)
    tex(fig,.055,.425,"A small change in the throw",17,weight="bold")
    tex(fig,.055,.390,"Same start height of 20. Position of the right-hand peak.",10.8,MUTED)
    ax=fig.add_axes([.084,.147,.358,.191])
    ax.set_facecolor(PAPER)
    for v,c in ((.123,PURPLE),(.126,TEAL)):
        with np.load(HERE/"runs"/f"long-{v:g}-phase0-f.npz") as d:
            ax.plot(d["t"],d["lobe_x"],color=c,lw=1.8,label=f"{v:.3f} c")
    ax.set_xlim(0,1000); ax.set_ylim(0,19.5)
    ax.set_xticks([0,250,500,750,1000]); ax.set_yticks([0,5,10,15])
    ax.tick_params(labelsize=9,labelcolor=MUTED,color="#b0bfc4")
    ax.spines["left"].set_color("#adb8bd"); ax.spines["bottom"].set_color("#adb8bd")
    ax.grid(axis="y",lw=.7,color="#dce1df")
    ax.set_xlabel("Time since release",fontsize=10,color=MUTED)
    ax.set_ylabel("Distance along wall",fontsize=10,color=MUTED)
    ax.legend(loc="upper left",frameon=False,ncol=2,borderpad=0,fontsize=9.5)
    tex(fig,.502,.425,"Take the wall away",17,weight="bold")
    tex(fig,.502,.390,"Fast throw at t = 300. The dotted line marks where the wall was.",10.8,MUTED)
    for i,(mode,label) in enumerate(zip(("free","pair","inverted"),("One bubble","Two in step","Half-cycle apart"))):
        left=.502+i*.151
        ax=fig.add_axes([left,.130,.140,.208])
        field(ax,load_frames(f"{mode}-0.24-h26-f"),300,False,(-53,53,-53,53))
        tex(fig,left+.070,.108,label,11,weight="bold",ha="center")
    line(fig,.069)
    tex(fig,.055,.037,"c = sound speed in flat water. Color shows local swing, √(C² + (Cₜ/1.6845)²). All panels use the same scale.",10,MUTED)
    fig.savefig(HERE/"straight-wall.png",dpi=145)
    plt.close(fig)

def movie():
    fig=plt.figure(figsize=(11.2,8),dpi=120,facecolor=PAPER)
    tex(fig,.054,.94,"The bubble and its reflection",25,weight="bold")
    title_time=tex(fig,.945,.937,"t = 000",15,MUTED,ha="right")
    tex(fig,.055,.887,"Two throws at a straight wall",15,weight="bold")
    artists=[]
    for j,(v,h) in enumerate(((.12,20),(.24,26))):
        xx=.055+j*.463
        tex(fig,xx,.837,f"{v:.2f} of sound speed",12,MUTED)
        ax=fig.add_axes([xx,.636,.43,.185])
        d=load_frames(f"wall-{v:g}-h{h}-c")
        artists.append((field(ax,d,0,True,(-48,48,-.3,36)),d))
    line(fig,.605)
    tex(fig,.055,.564,"Two fast bubbles meet head-on in open water",15,weight="bold")
    for j,(mode,label) in enumerate((("pair","Clocks in step"),("inverted","Clocks half a cycle apart"))):
        xx=.055+j*.463
        tex(fig,xx+.215,.511,label,12,MUTED,ha="center")
        ax=fig.add_axes([xx,.093,.43,.390])
        d=load_frames(f"{mode}-0.24-h26-c")
        artists.append((field(ax,d,0,False,(-54,54,-55.5,55.5)),d))
    tex(fig,.055,.046,"Solid orange is the wall. The dotted line in open water marks the meeting plane.",10,MUTED)
    writer=FFMpegWriter(fps=10,codec="libx264",extra_args=["-crf","18","-pix_fmt","yuv420p","-movflags","+faststart"])
    with writer.saving(fig,HERE/"the-wall-and-its-reflection.mp4",dpi=120):
        for t in [0]*5+list(range(0,377,4))+[376]*10:
            title_time.set_text(f"t = {t:03d}")
            for image,d in artists:
                image.set_data(frame_at(d,t))
            writer.grab_frame(facecolor=PAPER)
    plt.close(fig)

if __name__ == "__main__":
    still()
    movie()
