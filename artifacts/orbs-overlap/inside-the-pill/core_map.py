"""A native energy map averaged over complete center beats in the turning frame."""
import argparse
import json
import tempfile

import numpy as np
from scipy.ndimage import map_coordinates

from replay import HERE, collide, kernels
from score import cycle_means, upward
from structure import local_fields


def measure(grid, age, threads):
    cfg = collide.glancing_launch("g123-b11.89-" + grid)
    x,y,dx,dt,_,relax,_,_ = collide.initial_state(cfg)
    with np.load(HERE/f"state-{grid}.npz") as d:
        if int(d["t"]) != age:
            raise ValueError("Require requested state")
        q, old = d["q"],d["old"]
    ix, iy = [np.flatnonzero(abs(k)<16.5) for k in (x,y)]
    xx, yy = np.meshgrid(x[ix],y[iy])
    weight = (xx+1j*yy)**2 * (xx**2+yy**2<=16**2)
    window = np.s_[iy[0]:iy[-1]+3,ix[0]:ix[-1]+3]
    interior = np.s_[iy[0]+1:iy[-1]+2,ix[0]+1:ix[-1]+2]
    axis = np.arange(-8.,8.001,.05)
    horizontal,vertical = np.meshgrid(axis,axis)
    times = np.arange(121)*.2
    center, frames = [], []
    steps = round(.2/dt)
    ic, jc = len(ix)//2,len(iy)//2
    with tempfile.TemporaryDirectory() as tmp:
        _, forward = kernels(tmp)
        for i in range(len(times)):
            field,_,energy,_,_ = local_fields(q[window],old[interior],dx,dt)
            alpha = .5*np.angle(np.sum(energy*weight))
            rx = horizontal*np.cos(alpha)-vertical*np.sin(alpha)
            ry = horizontal*np.sin(alpha)+vertical*np.cos(alpha)
            pts = [(ry-y[iy[0]])/dx,(rx-x[ix[0]])/dx]
            frames.append(map_coordinates(energy,pts,order=3))
            center.append(field[jc-1:jc+1,ic-1:ic+1].mean())
            if i+1 < len(times):
                forward(q,old,relax,len(x),len(y),steps,dt,dx,threads)
                if steps%2:
                    q,old = old,q
    crossings = upward(times,np.asarray(center))
    averaged = cycle_means(times,np.asarray(frames),crossings).mean(axis=0)
    mid = int(np.argmin(abs(axis)))
    iy_peak, ix_pos = np.unravel_index(np.argmax(averaged[:,mid:]),averaged[:,mid:].shape)
    ix_peak = mid + ix_pos
    iy_left, ix_left = np.unravel_index(np.argmax(averaged[:,:mid]),averaged[:,:mid].shape)
    metrics = {"grid":grid,"age":age,"first":float(crossings[0]),"last":float(crossings[-1]),
               "complete_beats":len(crossings)-1,"center_energy_density":float(averaged[mid,mid]),
               "positive_x_peak_xy":[float(axis[ix_peak]),float(axis[iy_peak])],
               "negative_x_peak_xy":[float(axis[ix_left]),float(axis[iy_left])],
               "center_over_peak":float(averaged[mid,mid]/averaged[iy_peak,ix_peak]),
               "maximum_energy_density":float(averaged[iy_peak,ix_peak]),"plot_grid_spacing":.05,
               "native_dx":dx}
    np.savez_compressed(HERE/f"core-map-{grid}.npz",axis=axis,density=averaged)
    (HERE/f"core-map-{grid}.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(metrics)


def figure(grid):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.patches import Circle
    with np.load(HERE/f"core-map-{grid}.npz") as d:
        ax, density = d["axis"],d["density"]
    core = json.loads((HERE/f"core-map-{grid}.json").read_text())
    result = json.loads((HERE/f"results-{grid}.json").read_text())["shape"]["disks"]
    r = np.array([float(k) for k in result])
    energy = np.array([e["fraction_of_energy_inside_16"] for e in result.values()])
    spin = np.array([e["fraction_of_net_spin_inside_16"] for e in result.values()])
    bg, ink, muted, gridline = "#101321","#f6ece4","#c0bdcf","#45445b"
    gold, teal = "#ffcb9d","#9cdbe2"
    plt.rcParams.update({"font.family":"Avenir Next","font.size":12,"figure.facecolor":bg,
        "axes.facecolor":bg,"text.color":ink,"axes.labelcolor":muted,"xtick.color":muted,
        "ytick.color":muted,"axes.edgecolor":gridline,"axes.spines.top":False,"axes.spines.right":False})
    fig = plt.figure(figsize=(11.4,6.6),dpi=150)
    fig.text(.055,.935,"Where the energy and spin live",fontsize=27,weight="bold")
    fig.text(.056,.872,f"The turning bar at 80,000  ·  native grid spacing {core['native_dx']:.3f}",
             color=muted,fontsize=14)
    image = fig.add_axes([.055,.195,.42,.58])
    image.set_title("Energy in the bar’s rotating frame",loc="left",pad=12,fontsize=15,weight="bold")
    cmap = LinearSegmentedColormap.from_list("energy",[bg,"#40355a","#805675","#d08a8b","#ffdda9"])
    im = image.imshow(density,origin="lower",extent=[ax[0]-.025,ax[-1]+.025]*2,
                      cmap=cmap,vmin=0,vmax=core["maximum_energy_density"])
    for radius in (2,4):
        image.add_patch(Circle((0,0),radius,ec="#292237",alpha=.8,lw=1,ls=(0,(3,3)),fill=False))
        image.text(0,radius+.15,f"r = {radius}",ha="center",
                   color=ink if radius == 4 else "#211b30",size=9)
    image.plot(0,0,marker="+",ms=7,color="#32263d")
    peaks = np.array([core["negative_x_peak_xy"],core["positive_x_peak_xy"]])
    image.plot(peaks[:,0],peaks[:,1],"o",ms=3,color="#513751")
    image.set_xticks([-8,-4,0,4,8]);image.set_yticks([-8,-4,0,4,8])
    image.set_xlabel("Distance along the bar")
    cb = fig.colorbar(im,ax=image,fraction=.042,pad=.03)
    cb.set_label("Mean energy density",color=muted,fontsize=10);cb.ax.tick_params(labelsize=9)
    chart = fig.add_axes([.59,.29,.36,.44])
    chart.set_title("Share enclosed by each radius",loc="left",fontsize=15,weight="bold",pad=22)
    choice = r<=16
    for value,c,label in [(energy,gold,"Energy"),(spin,teal,"Net spin")]:
        chart.plot(np.r_[0,r[choice]],np.r_[0,100*value[choice]],"-o",lw=2.2,ms=4,color=c,label=label)
    chart.set_xlim(0,16); chart.set_ylim(-2,104)
    chart.set_xticks([0,2,4,8,12,16]);chart.set_yticks([0,25,50,75,100],["0%","25%","50%","75%","100%"])
    chart.grid(axis="y",color=gridline,lw=.65,alpha=.7)
    chart.set_xlabel("Radius around the origin")
    chart.legend(loc="lower right",frameon=False,labelcolor=ink,fontsize=11)
    fig.text(.59,.18,"Inside radius 2",color=ink,weight="bold")
    fig.text(.59,.13,f"{100*result['2']['fraction_of_energy_inside_16']:.1f}% of the energy      "
        f"{100*result['2']['fraction_of_net_spin_inside_16']:.2f}% of the net spin",color=muted,fontsize=13)
    fig.text(.056,.046,f"{core['complete_beats']} beats averaged. The two dots mark the peaks.\n"
             f"The center (+) holds {100*core['center_over_peak']:.1f}% of their energy density.",
             fontsize=10.5,color=muted,linespacing=1.4)
    fig.text(.59,.046,"Shares use the totals inside radius 16.",fontsize=11,color=muted)
    fig.savefig(HERE/"where-the-spin-lives.png")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f","h"))
    parser.add_argument("--age",type=int,default=80000)
    parser.add_argument("--threads",type=int,default=2)
    parser.add_argument("--figure",action="store_true")
    args = parser.parse_args()
    measure(args.grid,args.age,args.threads)
    if args.figure:
        figure(args.grid)
