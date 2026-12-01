"""Plot the measured middle-strip histories directly from the three trajectories."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def plot(target):
    styles = {
        "coarse-original": ("Coarse, original", "#b75432", "-", 1.4),
        "coarse-quadratic": ("Coarse, filled", "#007970", "-", 2.6),
        "fine-original": ("Fine, original", "#273c53", (0, (2, 3)), 1.4),
    }
    middle = {}
    for name in styles:
        with np.load(HERE / "runs" / (name + ".npz"), allow_pickle=False) as track:
            time = track["t"]
            middle[name] = 100 * track["in_mid"] / track["E12"][0]
            height = float(track["L"]) * (track["by"] - 1)
            contact = time[np.flatnonzero(height < 6)[0]]

    fig, (full, difference) = plt.subplots(2, 1, sharex=True, figsize=(9.6, 5.8),
                                           gridspec_kw={"height_ratios": (2.1, 1)})
    fig.subplots_adjust(left=0.12, bottom=0.12, right=0.97, top=0.77, hspace=0.22)
    fig.text(0.12, 0.947, "One filled node in the slow wall throw",
             fontsize=19, fontweight="bold", color="#1d2935")
    fig.text(0.12, 0.891, "Speed 0.12   ·   Release height 20   ·   First wall contact at 116.75",
             fontsize=11, color="#415364")
    for name, (label, color, style, width) in styles.items():
        full.plot(time, middle[name], label=label, color=color, linestyle=style, lw=width)
        if name != "fine-original":
            difference.plot(time, middle[name] - middle["fine-original"],
                            color=color, linestyle=style, lw=1.5)
    full.set_ylabel("Middle-strip energy\n(% of initial energy within r = 12)")
    full.set_ylim(0, 105)
    full.set_yticks([0, 25, 50, 75, 100])
    full.axhline(10, lw=0.85, color="#656d78", linestyle="--")
    full.text(695, 12.5, "10% split threshold", size=8.5, ha="right", color="#555e69")
    full.legend(loc="lower left", bbox_to_anchor=(-0.01, 1.002), ncols=3,
                frameon=False, handlelength=3.0, fontsize=9.5, borderaxespad=0.0)
    difference.axhline(0, color="#596776", lw=0.7, zorder=0)
    difference.set_ylabel("Gap to fine grid\n(percentage points)")
    difference.set_yticks([-10, 0, 10])
    difference.set_ylim(-12.5, 12.5)
    difference.set_xlim(contact, time[-1])
    difference.set_xlabel("Simulation time")
    for ax in (full, difference):
        ax.grid(axis="y", color="#dce1e5", lw=0.7)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#91a0ac")
        ax.tick_params(color="#91a0ac")
    fig.savefig(target, dpi=165, facecolor="white", metadata={"Software": "Matplotlib"})
    plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE / "wall-reclosure.png")
    plot(cli.parse_args().out)
