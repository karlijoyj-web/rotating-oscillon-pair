"""Test spin against the normalized squared energy quadrupole using saved data only."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
SUN = HERE.parent
GRIDS = {"f": ("2/15", "#087c74", "-"), "h": ("0.10", "#993c68", "--")}


def histories(grid):
    pieces = []
    for end in (2400,5000,10000,20000):
        with np.load(SUN / f"clock-and-capture/records/{grid}-baseline-{end}.npz") as saved:
            part = saved["rows"][:, [0,2,3,4,5]]
        if pieces:
            np.testing.assert_allclose(part[0], pieces[-1][-1], rtol=1e-8, atol=1e-7)
            part = part[1:]
        pieces.append(part)
    with np.load(SUN / f"capture-and-spin/core-samples-{grid}.npz") as core, np.load(HERE/"inertia.npz") as extra:
        late = np.column_stack((core["t_J_Qreal_Qimag"], extra[grid]))
        snapshots = extra["coarse_snapshots"] if grid == "f" else np.empty((0,5))
    return np.vstack(pieces), late, snapshots


def observables(rows):
    _, j, re, im, inertia = rows.T
    moment2 = re*re + im*im
    q2 = moment2 / inertia**2
    return np.column_stack((np.abs(j), q2, moment2, inertia*q2))


def blocks(rows, width):
    dt = np.diff(rows[:,0])
    assert np.all(dt == dt[0])
    size = round(width / dt[0])
    assert size * dt[0] == width
    n = len(rows)//size * size
    t = rows[:n,0].reshape(-1,size)
    data = observables(rows[:n]).reshape(-1,size,4).mean(axis=1)
    phase = np.unwrap(np.angle(rows[:n,2] + 1j*rows[:n,3])).reshape(-1,size)
    delta = t - t.mean(axis=1, keepdims=True)
    omega = 0.5*np.abs(np.sum(delta*phase,axis=1)/np.sum(delta*delta,axis=1))
    # Columns: age, |J|, normalized |Q2|², extensive |M2|², I |Q2|², pattern rate.
    return np.column_stack((t.mean(axis=1), data, omega))


def compare(grid, b):
    t, j, x, extensive, ix, omega = b.T
    train = (t>=400000)&(t<1600000)
    k = float(x[train] @ j[train] / (x[train] @ x[train]))
    summary = {}
    for name, mask in (("before_400k", t<400000), ("common_late", train),
                       ("after_1.6M",t>=1600000)):
        if not mask.any():
            continue
        gap = k*x[mask]/j[mask] - 1
        ratio = j[mask]/x[mask]
        effective = j[mask]/(ix[mask]*omega[mask])
        summary[name] = dict(blocks=int(mask.sum()), coefficient_range=[float(ratio.min()),float(ratio.max())],
                             max_prediction_error=float(np.max(abs(gap))),
                             rms_prediction_error=float(np.mean(gap**2)**0.5),
                             log_slope_normalized=float(np.polyfit(np.log(x[mask]),np.log(j[mask]),1)[0]),
                             log_slope_extensive=float(np.polyfit(np.log(extensive[mask]),np.log(j[mask]),1)[0]),
                             spin_over_I_omega_Q2_range=[float(effective.min()),float(effective.max())])
    first = b[np.flatnonzero(t>=1200000)[0]]
    summary["from_1.2M_to_end"] = dict(block_centres=[float(first[0]),float(t[-1])],
        spin_ratio=float(j[-1]/first[1]), squared_shape_ratio=float(x[-1]/first[2]),
        pattern_rate_ratio=float(omega[-1]/first[5]), endpoint_overprediction=float(k*x[-1]/j[-1]-1))
    return dict(grid=grid, common_coefficient=k, windows=summary)


def plot(records, stats, path):
    fig, (plane, ratio) = plt.subplots(1, 2, figsize=(11,5.3), gridspec_kw={"width_ratios": (1.08,1)})
    fig.subplots_adjust(left=.085, right=.975, top=.77, bottom=.16, wspace=.28)
    fig.text(.085,.935,"Spin follows the squared oval amplitude most closely late in the run",
             fontsize=17, weight="bold", color="#1f2c38")
    fig.text(.085,.864,"Both quantities are measured inside radius 16. Each trace extends to its last saved interval.",
             fontsize=10.5,color="#465765")
    fit = stats["f"]["common_coefficient"]
    xx = np.geomspace(.018,1,128)
    guide, = plane.plot(xx, fit*xx, color="#68747a", ls=":", lw=1.7, label="Late proportional fit")
    handles = []
    for grid, (label, color, style) in GRIDS.items():
        launch, early, late, snapshots = records[grid]
        obs = observables(launch)
        dots = plane.scatter(obs[:,1],obs[:,0],s=10,c="#9aa4a9",alpha=.34,linewidths=0,
                             label="Incoming and first capture")
        width = 3 if grid == "f" else 1.45
        line, = plane.plot(late[:,2],late[:,1],ls=style,lw=width,color=color,label=f"Spacing {label}")
        handles.append(line)
        plane.plot(early[:,2],early[:,1],ls=style,lw=width,color=color)
        a = observables(snapshots)
        if len(a):
            plane.scatter(a[:,1],a[:,0],marker="D",s=22,edgecolor="white",linewidth=.4,color=color,zorder=4)
        for points in (early,late):
            ratio.plot(points[:,0]/1e6,points[:,1]/points[:,2],color=color,ls=style,lw=width)
        if len(a):
            ratio.scatter(snapshots[:,0]/1e6,a[:,0]/a[:,1],marker="D",s=22,edgecolor="white",
                          linewidth=.4,color=color,zorder=4)
    plane.set(xscale="log",yscale="log",xlabel="Squared normalized quadrupole  |Q₂|²",
              ylabel="Core angular momentum  |L|")
    plane.set_xticks([.02,.05,.1,.2,.5,1],["0.02","0.05","0.1","0.2","0.5","1"])
    plane.set_yticks([5,10,20,50,100,200,500,1000],["5","10","20","50","100","200","500","1,000"])
    ratio.axvspan(.4,1.6,color="#ded9cb",alpha=.36,zorder=0)
    ratio.axhline(fit,color="#68747a",lw=1.3,ls=":")
    ratio.text(.8,.94,"Fit interval",transform=ratio.get_xaxis_transform(),ha="center",fontsize=9,color="#665c49")
    ratio.set(xscale="log",xlabel="Age  (millions of simulation time units)",ylabel="Measured ratio  |L| / |Q₂|²")
    ratio.set_xticks([.001,.01,.1,1,4.12],["0.001","0.01","0.1","1","4.12"])
    plane.legend(handles=handles+[guide,dots],frameon=False,fontsize=8.5,loc="upper left",
                 handlelength=2.2,borderaxespad=.3)
    for ax in (plane,ratio):
        ax.grid(axis="y",color="#d8dfe2",lw=.65)
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#91a1a9")
    fig.savefig(path,dpi=165,facecolor="white",metadata={"Software":"Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,default=HERE)
    dest = cli.parse_args().out
    dest.mkdir(parents=True,exist_ok=True)
    records, stats = {}, {}
    for grid in GRIDS:
        early, late, snapshots = histories(grid)
        b = blocks(late,2000)
        records[grid] = (early[early[:,0]<1000],blocks(early[early[:,0]>=1000],500),b,snapshots)
        stats[grid] = compare(grid,b)
    (dest/"spin-shape.json").write_text(json.dumps(stats,indent=2,allow_nan=False)+"\n")
    plot(records,stats,dest/"spin-shape.png")
