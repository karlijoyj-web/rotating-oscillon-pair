"""Render the scientific film and optical comparison from their packaged display inputs."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, ConnectionPatch, Rectangle
import numpy as np
from PIL import Image

from render import HERE, SUN

DARK, LIGHT, SOFT = "#111522", "#fbf4ea", "#c5cbd7"
SEA, ROSE, SAND = "#99e2e7", "#edafc5", "#f5d495"


def film(out):
    with np.load(HERE/"data/movie-samples.npz") as record:
        field, center, grid, contours, offsets, time = (
            record[k] for k in ("field", "center", "axis", "contour", "offsets", "elapsed"))
    stats = json.loads((SUN/"measurements.json").read_text())
    early = next(r for r in stats["dense"]["runs-f"] if r["age"] == 80000)
    late = next(r for r in stats["dense"]["gpu-runs-f"] if r["age"] == 4120000)
    captions = [f"{r['spin_fraction']:.2%} of launch angular momentum   ·   axis ratio {r['shape_ratio']:.2f}"
                for r in (early, late)]
    captions.append("Axis ratio below 1.008 for 4,000 time units")
    titles = ("Two maxima", "Merged remnant", "Prepared round core")
    ages = ("t = 80,000", "t = 4,120,000", "release age 4,000")
    fig = plt.figure(figsize=(12.8,7.2), dpi=100, facecolor=DARK)
    fig.text(.057,.932,"Six oscillations of the scalar field",size=27, color=LIGHT, family="DejaVu Serif")
    fig.text(.059,.871,"The original glancing launch at two ages, beside an independently prepared core. Each sequence begins as the center crosses zero.",
             size=11.4, color=SOFT)
    cmap = LinearSegmentedColormap.from_list("field", ["#f6b2b8","#a15e83",DARK,"#51829b","#b8e8ea"], N=256)
    images, lines = [], []
    for i in range(3):
        left = .055 + i*.313
        fig.text(left,.799,titles[i],size=15,weight="bold",color=LIGHT)
        fig.text(left,.759,ages[i],size=11,color=SOFT)
        ax=fig.add_axes([left,.365,.269,.367],facecolor=DARK)
        im=ax.imshow(field[i,0],cmap=cmap,vmin=0,vmax=255,origin="lower",interpolation="bilinear",
                     extent=[grid[0],grid[-1],grid[0],grid[-1]])
        ax.set_axis_off()
        line,=ax.plot([],[],color="#fff5de",lw=.95)
        ax.set(xlim=(-9,9),ylim=(-9,9))
        images.append(im)
        lines.append(line)
        fig.text(left+.135,.333,captions[i],ha="center",size=9.2,color=SOFT)
    ax=fig.add_axes([.095,.135,.828,.131],facecolor=DARK)
    ax.spines[["top","right"]].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#7e8897")
    ax.tick_params(colors=SOFT,labelsize=9,length=3)
    ax.set(xlim=(0,time[-1]),ylim=(-3.5,3.5),yticks=[-3,0,3])
    ax.set_xlabel("Elapsed simulation time   τ",color=SOFT,fontsize=10)
    ax.set_ylabel("u(0, τ)",color=SOFT,fontsize=11)
    for trace, label, color, ls in zip(center,titles,(ROSE,SEA,SAND),("-","--",":")):
        ax.plot(time,trace,label=label,color=color,ls=ls,lw=1.7)
    ax.legend(loc="lower right",bbox_to_anchor=(1,1.01),frameon=False,ncol=3,
              labelcolor=LIGHT,fontsize=8.6)
    guide=ax.axvline(0,color="white",alpha=.8,lw=1)
    fig.text(.058,.023,"Signed field from −3.12 (rose) to +3.12 (cyan). White marks half the peak energy density. Angular momentum is measured inside r = 16. Each camera stays fixed.",
             size=9,color=SOFT)
    writer=FFMpegWriter(fps=16,codec="libx264",extra_args=["-threads","2","-crf","17","-pix_fmt","yuv420p","-movflags","+faststart"],
                        metadata={"title":"Six oscillations of the scalar field"})
    with writer.saving(fig,out/"six-oscillations.mp4",100):
        for frame, elapsed in enumerate(time):
            for i in range(3):
                images[i].set_data(field[i,frame])
                k=i*len(time)+frame
                points=contours[offsets[k]:offsets[k+1]]
                lines[i].set_data(points[:,0],points[:,1])
            guide.set_xdata([elapsed,elapsed])
            writer.grab_frame(facecolor=DARK)
    plt.close(fig)


def galaxy(out):
    galaxy_photo = np.asarray(Image.open(HERE/"data/ngc1300.png").convert("RGB"))
    bar = np.asarray(Image.open(HERE/"data/bar-energy.png").convert("RGB"))
    fig = plt.figure(figsize=(11.5,7.9), facecolor=DARK)
    fig.text(.058,.94,"VISUAL COMPARISON",color=SEA,fontsize=10,weight="bold")
    fig.text(.057,.858,"A bar and two curved arms",fontsize=30,fontfamily="DejaVu Serif",color=LIGHT)
    fig.text(.061,.800,"A Hubble observation and a two-dimensional scalar-field simulation, shown at independent scales.",size=12,color=SOFT)
    ax=fig.add_axes([.074,.208,.342,.530])
    ax.imshow(galaxy_photo)
    ax.set_axis_off()
    cx,cy,half=308,502,16
    ax.add_patch(Rectangle((cx-half,cy-half),2*half,2*half,fill=False,ec="#d4d2d4",lw=.6))
    inset=fig.add_axes([.354,.229,.083,.125],facecolor=DARK)
    inset.imshow(galaxy_photo[cy-half:cy+half,cx-half:cx+half],interpolation="nearest")
    inset.set(xticks=[],yticks=[])
    for spine in inset.spines.values():
        spine.set_color("#929fa9")
    inset.set_title("Nucleus",size=9,color=SOFT,pad=4)
    fig.add_artist(ConnectionPatch((cx+half,cy+half),(0,1),coordsA=ax.transData,coordsB=inset.transAxes,
                                   lw=.5,color="#aab4bf",alpha=.9))
    bx=fig.add_axes([.488,.203,.427,.545],facecolor=DARK)
    image=bx.imshow(bar)
    image.set_clip_path(Circle((.5,.5),.494,transform=bx.transAxes))
    bx.set_axis_off()
    fig.text(.075,.152,"NGC 1300",color=LIGHT,size=17,weight="bold")
    fig.text(.075,.110,"Optical image of a barred spiral galaxy",color=SOFT,size=10.5)
    fig.text(.505,.152,"Oscillon pair at t = 80,000",color=LIGHT,size=17,weight="bold")
    fig.text(.505,.110,"Energy density out to r = 48, with radial contrast enhancement",color=SOFT,size=10)
    fig.text(.075,.042,"Hubble image by NASA, ESA, and the Hubble Heritage Team (STScI/AURA). Acknowledgment to P. Knezek (WIYN).",
             color=SOFT,size=9.2)
    fig.savefig(out/"galaxy-and-oscillon.png",dpi=170,facecolor=DARK,metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("asset",choices=("film","galaxy","both"),default="both",nargs="?")
    cli.add_argument("--out",type=Path,default=HERE)
    args=cli.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.asset in ("film","both"):
        film(args.out)
    if args.asset in ("galaxy","both"):
        galaxy(args.out)
