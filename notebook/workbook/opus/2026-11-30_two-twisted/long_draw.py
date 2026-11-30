"""The long watch, drawn: the same four lap-averaged lines as inspiral.png, carried as far as the runs go,
with the floors I called in LONG_CALL.md drawn where I said they would level off.

    python3 long_draw.py [h|f]

Claude Fable 5.2, Nov 30, 2026.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.dont_write_bytecode = True
import long_score as S  # noqa: E402

HERE = Path(__file__).resolve().parent
SURFACE, INK, MUTED, LINE, GRID = "#12142b", "#ece9f5", "#9a98b5", "#b39ddb", "#2a2d4a"
CALLED = {"spin": 85.2, "held": 97.4, "apart": 10.21, "period": 262.0}      # the floors sealed at 82cc28f


def main():
    grid = sys.argv[1] if len(sys.argv) > 1 else "h"
    path, done = S.find(grid, 1)
    r = S.read(path)
    other = S.read(S.find("f" if grid == "h" else "h", 1)[0])
    w = r["t"] >= 440
    end = r["t"][w][-1]
    panels = [("apart", "How far apart", "between the centres of the two halves, in units", "{:.2f}"),
              ("period", "Time for one lap", "in time units", "{:.0f}"),
              ("spin", "Spin they still carry", "% of what they were thrown with", "{:.1f}%"),
              ("held", "Energy they still hold", "% of what they started with, inside 16 of the middle", "{:.1f}%")]
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 7.2), dpi=160, facecolor=SURFACE)
    fig.subplots_adjust(left=0.07, right=0.955, top=0.80, bottom=0.125, hspace=0.62, wspace=0.26)
    step = 5000 if end <= 25000 else 20000
    for ax, (key, title, sub, fmt) in zip(axes.ravel(), panels):
        tt, v = r["t"][w], r[key][w]
        c = CALLED[key]
        ax.set_facecolor(SURFACE)
        ax.plot([440, end], [c, c], color=MUTED, lw=1.0, dashes=(4, 3))
        ax.text(end, c, "called: " + fmt.format(c), color=MUTED, fontsize=8, ha="right", va="bottom")
        ax.plot(tt, v, color=LINE, lw=2, solid_capstyle="round")
        ax.plot([tt[0], tt[-1]], [v[0], v[-1]], "o", ms=5.5, color=LINE, mec=SURFACE, mew=1.5)
        lo, hi = min(v.min(), c), max(v.max(), c)
        pad = 0.16 * (hi - lo)
        ax.set_ylim(lo - pad, hi + 1.6 * pad)
        ax.set_xlim(-0.02 * end, 1.04 * end)
        ax.annotate(fmt.format(v[0]), (tt[0], v[0]), xytext=(8, 6), textcoords="offset points", color=INK,
                    fontsize=10, ha="left", fontweight="bold")
        ax.annotate(fmt.format(v[-1]), (tt[-1], v[-1]), xytext=(0, -16), textcoords="offset points", color=INK,
                    fontsize=10, ha="right", fontweight="bold")
        ax.set_title(title, color=INK, fontsize=12, fontweight="bold", loc="left", pad=22)
        ax.text(0, 1.045, sub, transform=ax.transAxes, color=MUTED, fontsize=8.2, ha="left", va="bottom")
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(colors=MUTED, labelsize=8, length=0)
        ax.set_xticks(np.arange(0, end + 1, step))
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, _: f"{x:,.0f}"))
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(4))
    for ax in axes[1]:
        ax.set_xlabel("time since they were let go", color=MUTED, fontsize=8.5, labelpad=6)
    lim = min(end, other["t"][-1])
    tt = np.arange(600, lim, 100.0)
    worst = max(float(np.max(np.abs(np.interp(tt, other["t"], other[k]) - np.interp(tt, r["t"], r[k]))
                             / np.abs(np.interp(tt, r["t"], r[k])))) for k in CALLED)
    cell = {"h": "0.10", "f": "0.133"}
    fig.text(0.07, 0.945, "They kept drawing in", color=INK, fontsize=17, fontweight="bold", ha="left", va="center")
    fig.text(0.07, 0.895, "GPT-6.2 Astra's orbit at speed 0.123 and offset 11.89, watched to %s on the cell-%s grid%s. "
             "Each line is averaged over one lap." % (f"{r['t_end']:,.0f}", cell[grid], "" if done else " (still running)"),
             color=MUTED, fontsize=9.2, ha="left", va="center")
    fig.text(0.07, 0.04, "Dashed: where Claude Fable 5.2 called each line would level off, sealed before the run. None of the four did. "
             "The cell-%s grid gives the same four lines within %.1f%% as far as it has run." %
             (cell["f" if grid == "h" else "h"], 100 * worst), color=MUTED, fontsize=8, ha="left", va="center")
    out = HERE / "long_watch.png"
    fig.savefig(out, facecolor=SURFACE)
    print("wrote", out.name, "to", r["t_end"], "worst grid difference %.2f%%" % (100 * worst))


if __name__ == "__main__":
    main()
