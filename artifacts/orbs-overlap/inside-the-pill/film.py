"""Make a film from the two opposite taps, in the coordinates of the solver."""
import json
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
import numpy as np

from replay import HERE


def render(grid="f", age=80000):
    result = json.loads((HERE / f"results-{grid}.json").read_text())
    with np.load(HERE / f"tap-frames-{grid}-{age}.npz") as d:
        frame_t, x, y, delta = d["t"], d["x"], d["y"], d["delta"]
    with np.load(HERE / f"pulse-{grid}-{age}.npz") as d:
        t, radii, signal = d["t"], d["radii"], d["full"].mean(axis=2)
    with np.load(HERE / f"structure-{grid}-{age}.npz") as d:
        clock_t, center = d["t"], d["center"][:,0]
    bg, ink, muted, border = "#101321", "#f5ece3", "#c0bdcf", "#45445b"
    sky, salmon = "#a4deed", "#efa295"
    plt.rcParams.update({"font.family":"Avenir Next", "font.size":11, "axes.facecolor":bg,
                         "figure.facecolor":bg, "text.color":ink, "axes.labelcolor":muted,
                         "xtick.color":muted, "ytick.color":muted, "axes.edgecolor":border,
                         "axes.spines.top":False, "axes.spines.right":False})
    fig = plt.figure(figsize=(11.2,7.2), dpi=110)
    fig.text(.045,.949,"A tap at the center of the turning bar",size=26,weight="bold")
    fig.text(.046,.901,"Two copies of the same field at 80,000 get tiny opposite pushes at the origin.",
             size=13,color=muted)
    ax = fig.add_axes([.047,.148,.468,.644])
    ax.set_aspect("equal")
    ax.set_title("The wave from the tap",loc="left",pad=10,fontsize=15,fontweight="bold")
    ax.set_xticks([-24,-16,-8,0,8,16,24]); ax.set_yticks([-24,-16,-8,0,8,16,24])
    ax.tick_params(labelsize=9, length=3)
    ax.set_xlabel("Distance from center")
    half = (x[1]-x[0])/2
    bounds = [x[0]-half,x[-1]+half,y[0]-half,y[-1]+half]
    maximum = float(np.max(np.abs(delta)))
    shown = np.arcsinh(delta/.002) / np.arcsinh(maximum/.002)
    cmap = LinearSegmentedColormap.from_list("signed wave",[
        "#ffce9f","#e58a91","#704463",bg,"#325479","#75b5d2","#d7f4ee"])
    im = ax.imshow(shown[0],origin="lower",extent=bounds,cmap=cmap,vmin=-1,vmax=1,
                   interpolation="bilinear",zorder=0)
    for r in (4,8,16,24):
        ax.add_patch(Circle((0,0),r,fill=False,lw=.7,ls=(0,(2,5)),ec="#d8d4e4",alpha=.42))
    clock = fig.add_axes([.60,.60,.36,.18])
    clock.set_title("The unperturbed center",loc="left",fontsize=15,fontweight="bold",pad=13)
    pick = clock_t <= 12
    clock.plot(clock_t[pick],center[pick],color="#ccb2e5",lw=2)
    clock.axhline(0,color=border,lw=.7,zorder=0)
    clock.set_xlim(0,12); clock.set_xticks([0,4,8,12]); clock.set_ylabel("Scalar field")
    clock.set_xlabel("Time after 80,000")
    fig.text(.60,.49,f"One beat takes {result['clock']['period']:.2f} time units.     One turn takes {result['shape']['lap']:.0f}.",
             color=muted,fontsize=11)
    mic = fig.add_axes([.60,.158,.36,.241])
    mic.set_title("The tap reaches four rings",loc="left",fontsize=15,fontweight="bold",pad=13)
    colors = ["#ffe0bb","#efa295","#cdb0e4",sky]
    traces, rows = [], []
    for k,r in enumerate(radii[1:],start=1):
        row = 4-k
        curve = row + .34*signal[:,k]/np.max(abs(signal[:,k]))
        mic.axhline(row,color=border,lw=.7)
        mic.plot(t,curve,color=colors[k-1],alpha=.2,lw=1)
        traces.append(mic.plot([],[],color=colors[k-1],lw=1.4)[0])
        rows.append(curve)
    mic.set_yticks([3,2,1,0],["r = 4","r = 8","r = 16","r = 24"])
    mic.set_xlim(0,40); mic.set_ylim(-.5,3.5)
    mic.set_xlabel("Time since the tap"); mic.tick_params(axis="y",length=0)
    guide = mic.axvline(0,color=ink,lw=.8,alpha=.7)
    stamp = fig.text(.51,.824,"",ha="right",color=sky,fontsize=13)
    fig.text(.05,.068,"Blue and pink show opposite signs at fixed gain.",color=muted,fontsize=10)
    fig.text(.60,.068,"Each receiver trace uses its own peak as the scale.",color=muted,fontsize=10)
    fig.canvas.draw()
    width, height = fig.canvas.get_width_height()
    encoder = subprocess.Popen(["ffmpeg","-hide_banner","-loglevel","error","-xerror","-y",
        "-f","rawvideo","-pixel_format","rgb24","-video_size",f"{width}x{height}",
        "-framerate","12","-i","-","-an","-c:v","libx264","-preset","fast",
        "-crf","18","-pix_fmt","yuv420p","-movflags","+faststart","-threads","2",
        str(HERE/"from-the-center.mp4")],stdin=subprocess.PIPE)
    try:
        for i,elapsed in enumerate(frame_t):
            im.set_data(shown[i])
            stamp.set_text(f"t + {elapsed:.1f}")
            guide.set_xdata([elapsed,elapsed])
            past = t <= elapsed+1.e-9
            for line, strength in zip(traces,rows):
                line.set_data(t[past],strength[past])
            fig.canvas.draw()
            rgb = np.ascontiguousarray(np.asarray(fig.canvas.buffer_rgba())[:,:,:3])
            if rgb.shape != (height,width,3):
                raise RuntimeError("Canvas dimensions changed during the movie")
            encoder.stdin.write(rgb.tobytes())
            if np.isclose(elapsed,26.4):
                fig.savefig(HERE/"from-the-center.png", dpi=150)
        encoder.stdin.close()
        if encoder.wait() != 0:
            raise RuntimeError("Encoder failed")
    finally:
        if encoder.poll() is None:
            encoder.kill()
            encoder.wait()
        plt.close(fig)


if __name__ == "__main__":
    render()
