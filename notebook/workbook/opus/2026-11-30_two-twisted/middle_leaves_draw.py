"""Measured leaves beside the leaves drawn from the strength alone, at one mark.

    python3 middle_leaves_draw.py 80000

Three squares on one scale: the lead as measured, the lead drawn by middle_leaves_solve.py from
how hard each place hums (plus the pitch and the turning, nothing fitted), and measured minus drawn.

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_score as ms  # noqa: E402
import middle_leaves_solve as sol  # noqa: E402
import middle_draw as md  # noqa: E402


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from scipy.ndimage import zoom

    mark = int(sys.argv[1])
    d = np.load(ms.RUN / f"hum-{mark}.npz")
    t, mid = d["t"], d["mid"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    step = float(t[1] - t[0])
    n = len(t)
    z = ms.band(mid, step)
    ic = (int(np.abs(y).argmin()), int(np.abs(x).argmin()))
    core = slice(n // 8, n - n // 8)
    pitch = float(np.polyfit(t[core], np.unwrap(np.angle(z[:, ic[0], ic[1]]))[core], 1)[0])
    idx = np.arange(n)[core][::4]
    strength = np.abs(z) ** 2
    angles = np.unwrap(2 * np.array([ms.long_axis(np.where(strength[i] > 0.25 * strength[i].max(), strength[i], 0), x, y)[0] for i in idx])) / 2
    i0 = n // 2
    near = np.abs(t[idx] - t[i0]) <= 12
    turning = float(np.polyfit(t[idx][near], angles[near], 1)[0])
    Z = z[i0]
    J = np.abs(Z) ** 2
    measured = np.angle(Z * np.conj(Z[ic]))
    drawn = sol.solve(J, x, y, pitch, turning)
    bright = J > 0.25 * J.max()
    corr = float(np.corrcoef(measured[bright], drawn[bright])[0, 1])
    worst = float(np.abs(measured[bright] - drawn[bright]).max())
    span = float(measured[bright].max() - measured[bright].min())
    limit = max(0.2, round(0.55 * span, 1))

    div = LinearSegmentedColormap.from_list("lead", [md.BEHIND, md.MIDDLE, md.AHEAD])
    plt.rcParams["font.family"] = ["Avenir Next", "Avenir", "Helvetica Neue", "sans-serif"]
    fig = plt.figure(figsize=(11.6, 5.9), dpi=160)
    fig.patch.set_facecolor(md.SURFACE)
    grid = fig.add_gridspec(1, 3, left=0.045, right=0.955, bottom=0.25, top=0.76, wspace=0.07)
    alpha = np.clip((zoom(np.sqrt(J), md.ZOOM, order=3) / np.sqrt(J.max()) - 0.06) / 0.22, 0, 1)
    extent = [x[0], x[-1], y[0], y[-1]]
    names = ("the leaves, measured", "the leaves, drawn from the strength alone", "measured minus drawn")
    for k, (field, name) in enumerate(zip((measured, drawn, measured - drawn), names)):
        ax = fig.add_subplot(grid[0, k])
        rgba = div(Normalize(-limit, limit, clip=True)(zoom(field, md.ZOOM, order=1)))
        rgba[..., 3] = alpha
        ax.imshow(rgba, origin="lower", extent=extent, interpolation="bilinear")
        ax.set_facecolor(md.SURFACE)
        ax.set_xlim(-md.HALF, md.HALF)
        ax.set_ylim(-md.HALF, md.HALF)
        ax.set_xticks([])
        ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color(md.GRID)
        ax.set_title(name, color=md.INK, fontsize=12.5, fontweight="demibold", pad=8)
    cb = fig.add_axes([0.35, 0.155, 0.30, 0.017])
    cb.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=div, extent=[-limit, limit, 0, 1])
    cb.set_yticks([])
    cb.set_xticks([-limit, 0, limit])
    for lab, ha in zip(cb.set_xticklabels([f"{limit} behind", "in step", f"{limit} rad ahead"], color=md.MUTED, fontsize=9.5), ("left", "center", "right")):
        lab.set_ha(ha)
    cb.tick_params(length=0, pad=4)
    for s in cb.spines.values():
        s.set_visible(False)
    fig.text(0.045, 0.925, TITLE, color=md.INK, fontsize=18, fontweight="demibold", ha="left")
    fig.text(0.045, 0.865, f"Our two at the {mark:,} mark. The middle square was drawn without looking at the left one.", color=md.SOFT, fontsize=11.5, ha="left")
    fig.text(0.045, 0.035,
             f"Drawn by solving: strength only moves by one place humming ahead of the next, for a shape turning once in {2 * np.pi / abs(turning):.0f} at pitch {pitch:.3f}. Nothing fitted.\n"
             f"Where the hum is over a quarter of its top: correlation {corr:.4f}, worst miss {worst:.3f} of {span:.2f} rad. All three squares share one scale. GPT-6.2 Astra's orbit and solver, 0.133 grid.",
             color=md.MUTED, fontsize=9, ha="left", va="bottom", linespacing=1.5)
    out = HERE / f"middle_leaves_{mark}.png"
    fig.savefig(out, facecolor=md.SURFACE)
    print("wrote", out.name, f"corr {corr:.4f} worst {worst:.3f} of {span:.2f}")


TITLE = "How hard it hums is enough to draw who's ahead."

if __name__ == "__main__":
    main()
