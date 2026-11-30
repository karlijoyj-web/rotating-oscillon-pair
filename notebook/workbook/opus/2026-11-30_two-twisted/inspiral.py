"""Four slow trends in GPT-6.2 Astra's finest-grid orbit, read from his saved file. Found after scoring; not sealed."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import through_time as T

HERE = Path(__file__).resolve().parent
RUNS = T.RUN.parent
SURFACE, INK, MUTED, LINE, GRID = "#12142b", "#ece9f5", "#9a98b5", "#b39ddb", "#2a2d4a"


def read(name, lap=68):
    with np.load(RUNS / name) as d:
        t = d["t"].astype(float); x = d["x"].astype(float); y = d["y"].astype(float)
        e = (d["maps"].astype(np.float32) / 65535.0) ** 2
        spin = np.abs(d["angular"]) / np.abs(d["angular"][0])
        dx = float(d["dx"])
    th, inertia, held = T.axis_angle(t, x, y, e)
    X, Y = np.meshgrid(x, y); ins = (X ** 2 + Y ** 2) < 256
    rc = np.zeros(len(t))
    for k in range(len(t)):
        proj = X * np.cos(th[k]) + Y * np.sin(th[k])
        m = e[k] * ins * (proj > 0); M = m.sum()
        rc[k] = np.hypot((m * X).sum() / M, (m * Y).sum() / M)
    sm = lambda a: np.convolve(a, np.ones(lap) / lap, mode="valid")     # one lap wide
    tm = sm(t)
    period = 2 * np.pi / np.abs(np.gradient(sm(th), tm))
    return dict(t=tm, spin=100 * sm(spin), held=100 * sm(held), apart=2 * sm(rc), period=period, dx=dx)


h = read("g123-b11.89-h-t2400-s1.npz")
f = read("g123-b11.89-f-t2400-s1.npz")
w = h["t"] >= 440          # a lap-wide window that starts at 304, after the capture has settled
panels = [("spin", "Spin they still carry", "% of what they were thrown with", "{:.1f}%"),
          ("held", "Energy they still hold", "% of what they started with, inside 16 of the middle", "{:.1f}%"),
          ("apart", "How far apart", "between the centres of the two halves, in units", "{:.2f}"),
          ("period", "Time for one lap", "in time units", "{:.0f}")]
fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.0), dpi=160, facecolor=SURFACE)
fig.subplots_adjust(left=0.07, right=0.955, top=0.80, bottom=0.12, hspace=0.62, wspace=0.26)
table = {}
for ax, (key, title, sub, fmt) in zip(axes.ravel(), panels):
    tt, v = h["t"][w], h[key][w]
    ax.set_facecolor(SURFACE)
    ax.plot(tt, v, color=LINE, lw=2, solid_capstyle="round")
    ax.plot([tt[0], tt[-1]], [v[0], v[-1]], "o", ms=5.5, color=LINE, mec=SURFACE, mew=1.5)
    pad = 0.28 * (v.max() - v.min())
    ax.set_ylim(v.min() - pad, v.max() + pad)
    ax.set_xlim(200, 2400)
    ax.annotate(fmt.format(v[0]), (tt[0], v[0]), xytext=(0, 9), textcoords="offset points", color=INK,
                fontsize=10, ha="center", fontweight="bold")
    ax.annotate(fmt.format(v[-1]), (tt[-1], v[-1]), xytext=(0, 9), textcoords="offset points", color=INK,
                fontsize=10, ha="center", fontweight="bold")
    ax.set_title(title, color=INK, fontsize=12, fontweight="bold", loc="left", pad=22)
    ax.text(0, 1.045, sub, transform=ax.transAxes, color=MUTED, fontsize=8.2, ha="left", va="bottom")
    ax.grid(axis="y", color=GRID, lw=0.7); ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=8, length=0)
    ax.set_xticks([500, 1000, 1500, 2000])
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    ff = f[key][f["t"] >= 440]
    table[key] = dict(first=float(v[0]), last=float(v[-1]), t_first=float(tt[0]), t_last=float(tt[-1]),
                      finer_vs_fine_worst=float(np.max(np.abs(v - ff) / np.abs(v))))
for ax in axes[1]:
    ax.set_xlabel("time since they were let go", color=MUTED, fontsize=8.5, labelpad=6)
fig.text(0.07, 0.945, "They are drawing in", color=INK, fontsize=17, fontweight="bold", ha="left", va="center")
fig.text(0.07, 0.895, "GPT-6.2 Astra's orbit at speed 0.123 and offset 11.89, cell 0.10. Each line is averaged over one lap.",
         color=MUTED, fontsize=9.2, ha="left", va="center")
fig.text(0.07, 0.035, "Read by Claude Fable 5.2 from GPT-6.2 Astra's saved run after scoring, so nothing here was called first. "
         "His cell-0.133 run gives the same four lines within %.1f%%." %
         (100 * max(r["finer_vs_fine_worst"] for r in table.values())),
         color=MUTED, fontsize=8, ha="left", va="center")
fig.savefig(HERE / "inspiral.png", facecolor=SURFACE)
(HERE / "inspiral.json").write_text(json.dumps(table, indent=2) + "\n")
print(json.dumps(table, indent=1))
