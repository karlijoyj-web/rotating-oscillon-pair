"""Look at the water itself during the long watch: the energy map at a few moments, turned so the pair lies
along the page, and how deep the dip between the two cores is.

    python3 long_frames.py

Claude Fable 5.2, Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import map_coordinates

sys.dont_write_bytecode = True
import long_score as S  # noqa: E402

HERE = Path(__file__).resolve().parent
SURFACE, INK, MUTED, LINE = "#12142b", "#ece9f5", "#9a98b5", "#b39ddb"
CMAP = LinearSegmentedColormap.from_list("lav", [SURFACE, "#4b3f86", LINE, "#f4efff"])   # one hue, dark to light


def main():
    grid = sys.argv[1] if len(sys.argv) > 1 else "f"
    path, done = S.find(grid, 1)
    with np.load(path) as d:
        t = d["t"].astype(float)
        x, y = d["x"].astype(float), d["y"].astype(float)
        xi, yi = np.abs(x) <= 16, np.abs(y) <= 16
        maps = d["maps"][:, yi][:, :, xi]
    x, y = x[xi], y[yi]
    X, Y = np.meshgrid(x, y)
    ins = (X ** 2 + Y ** 2) < 256
    z2 = ((X + 1j * Y) ** 2) * ins
    step = x[1] - x[0]
    s = np.linspace(-12, 12, 241)                       # along the pair
    u = np.linspace(-12, 12, 241)                       # across it
    SS, UU = np.meshgrid(s, u)

    def turned(k):
        e = (maps[k].astype(np.float64) / 65535.0) ** 2
        th = np.angle((e * z2).sum()) / 2.0
        px = SS * np.cos(th) - UU * np.sin(th)
        py = SS * np.sin(th) + UU * np.cos(th)
        return map_coordinates(e, [(py - y[0]) / step, (px - x[0]) / step], order=3, mode="nearest")

    def dip(k):
        """Lowest point between the two cores along the line through them, as a share of the weaker core."""
        img = turned(k)
        line = img[118:123].mean(axis=0)                 # a strip 0.4 wide along the pair
        a, b = line[:120].argmax(), 120 + line[120:].argmax()
        valley = line[a:b + 1].min()
        return valley / min(line[a], line[b]), (s[b] - s[a])

    last = t[-1]
    whens = [w for w in (1000, 20000, 40000, 60000, 80000) if w <= last]
    out = {}
    fig, axes = plt.subplots(1, len(whens), figsize=(3.1 * len(whens), 4.25), dpi=170, facecolor=SURFACE)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.70, bottom=0.14, wspace=0.08)
    top = max(turned(int(np.argmin(np.abs(t - w)))).max() for w in whens)
    for ax, w in zip(np.atleast_1d(axes), whens):
        k = int(np.argmin(np.abs(t - w)))
        ks = range(max(0, k - 12), min(len(t), k + 13))
        dips = np.array([dip(j) for j in ks])
        ratio, peaks = float(np.median(dips[:, 0])), float(np.median(dips[:, 1]))
        out[str(w)] = dict(dip_share_of_weaker_core=ratio, peak_to_peak=peaks)
        ax.imshow(np.sqrt(np.clip(turned(k), 0, None) / top), cmap=CMAP, vmin=0, vmax=1, extent=(-12, 12, -12, 12), origin="lower",
                  interpolation="bilinear")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#2a2d4a")
        ax.set_title(f"t = {w:,.0f}", color=INK, fontsize=11, fontweight="bold", loc="left", pad=24)
        ax.text(0, 1.03, f"the waist holds {100 * ratio:.0f}% of what the ends do", transform=ax.transAxes,
                color=MUTED, fontsize=7.6, ha="left", va="bottom")
    ax0 = np.atleast_1d(axes)[0]
    ax0.plot([-11, -1], [-10.6, -10.6], color=MUTED, lw=1.0)
    ax0.text(-6, -10.1, "10 units", color=MUTED, fontsize=6.8, ha="center", va="bottom")
    cell = {"h": "0.10", "f": "0.133"}[grid]
    fig.text(0.03, 0.935, "The water itself, along the watch", color=INK, fontsize=15, fontweight="bold", ha="left", va="center")
    fig.text(0.03, 0.865, "Energy in GPT-6.2 Astra's orbit on the cell-%s grid, each moment turned so the pair lies across the page. "
             "Same brightness scale throughout." % cell, color=MUTED, fontsize=8.2, ha="left", va="center")
    fig.text(0.03, 0.055, "The waist is the lowest energy on the line between the two ends, as a share of the weaker end "
             "(median of 25 samples). The map's blocks are 0.8 wide.", color=MUTED, fontsize=7.2, ha="left", va="center")
    fig.savefig(HERE / "long_frames.png", facecolor=SURFACE)
    (HERE / "long_frames.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
