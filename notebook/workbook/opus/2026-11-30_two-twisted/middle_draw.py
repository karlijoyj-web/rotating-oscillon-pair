"""The middle itself: how hard the water swings, and which parts hum ahead of the centre.

Reads the hum files kept by middle_watch.py, one column per mark that exists.

    python3 middle_draw.py                 # every mark on disk
    python3 middle_draw.py 1000 80000      # just these

For each mark, one moment in the middle of the 320 units listened to:
  top     the strength of the hum at each place (the size of its turning arrow)
  bottom  the lead: how far that place's hum is ahead of the centre's, in radians,
          faded out where the hum is too faint to have a phase worth reading

The pictures sit as they sit in the room. Nothing is turned to line the marks up.
The hum is read on every other cell (0.267 apart) and smoothed for the eye.

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_score as ms  # noqa: E402

SURFACE, INK, SOFT, MUTED, GRID = "#12142b", "#f6ecda", "#ccc6dc", "#928eaa", "#2a2d4a"
STRENGTH = ["#12142b", "#2c2450", "#4f3d86", "#7d63b8", "#b29fdc", "#e6dcf7"]      # one hue, dark to light
AHEAD, MIDDLE, BEHIND = "#bd7f24", "#3b3c4a", "#1b9cc2"    # poles validated on this surface (dataviz, dark)
HALF = 10.0            # the window drawn, in units either side of the centre
LEAD_LIMIT = 0.8       # radians at the ends of the lead scale
ZOOM = 4
BOX = 11.9           # shares are of what lies inside this radius (the kept square is 24 across)


def one(mark):
    from scipy.ndimage import zoom
    d = np.load(ms.RUN / f"hum-{mark}.npz")
    t, mid = d["t"], d["mid"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    step = float(t[1] - t[0])
    z = ms.band(mid, step)
    ic = (int(np.abs(y).argmin()), int(np.abs(x).argmin()))
    i0 = len(t) // 2
    Z = z[i0] * np.conj(z[i0][ic]) / abs(z[i0][ic])
    big = zoom(Z.real, ZOOM, order=3) + 1j * zoom(Z.imag, ZOOM, order=3)
    A = np.abs(Z)
    inside = A > 0.5 * A.max()
    lead = np.angle(Z)
    # exact, from the full-sharpness cut at the same moment: the field q and its rate p
    k = int(np.abs(d["cut_t"] - t[i0]).argmin())
    q, p, fx, fy, dx = d["cut_q"][k], d["cut_p"][k], d["x"], d["y"], float(d["dx"])
    X, Y = np.meshgrid(fx, fy)
    R = np.hypot(X, Y)
    qy, qx = np.gradient(q, dx, dx)
    spin = -p * (X * qy - Y * qx)
    sys.path.insert(0, str(ms.WALL))
    import throw
    energy = 0.5 * p * p + 0.5 * (qx * qx + qy * qy) + throw.R.U(q)
    # the same spin from the arrows alone: half the pitch times strength squared times how fast the lead winds
    Xt, Yt = np.meshgrid(x, y)
    Zy, Zx = np.gradient(z[i0], float(x[1] - x[0]), float(x[1] - x[0]))
    pitch = float(np.polyfit(t[len(t) // 8:-len(t) // 8], np.unwrap(np.angle(z[:, ic[0], ic[1]]))[len(t) // 8:-len(t) // 8], 1)[0])
    arrows = -0.5 * pitch * np.imag(np.conj(z[i0]) * (Xt * Zy - Yt * Zx))
    return {
        "cut_moment": float(d["cut_t"][k]),
        "spin_inside_box": float((spin * (R < BOX)).sum() * dx * dx),
        "spin_from_arrows_over_exact": float((arrows * (np.hypot(Xt, Yt) < BOX)).sum() * (x[1] - x[0]) ** 2 / ((spin * (R < BOX)).sum() * dx * dx)),
        "energy_share_inside_2": float((energy * (R < 2)).sum() / (energy * (R < BOX)).sum()),
        "spin_share_inside_2": float((spin * (R < 2)).sum() / (spin * (R < BOX)).sum()),
        "energy_share_inside_4": float((energy * (R < 4)).sum() / (energy * (R < BOX)).sum()),
        "spin_share_inside_4": float((spin * (R < 4)).sum() / (spin * (R < BOX)).sum()),
        "mark": mark, "moment": float(t[i0]), "extent": [x[0], x[-1], y[0], y[-1]],
        "strength": np.abs(big), "lead": np.angle(big),
        "centre": float(A[ic]), "largest": float(A.max()),
        "lead_p2p_inside_half": float(lead[inside].max() - lead[inside].min()),
        "lead_most_ahead": float(lead[inside].max()), "lead_most_behind": float(lead[inside].min()),
    }


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, Normalize

    marks = [int(a) for a in sys.argv[1:]] or sorted(int(p.stem.split("-")[1]) for p in ms.RUN.glob("hum-*.npz") if "writing" not in p.name)
    frames = [one(m) for m in marks]
    numbers = {}
    for f in frames:
        o = ms.measure(f["mark"])
        f["pitch"], f["lap"] = o["pitch_centre"], o["lap"]
        numbers[str(f["mark"])] = {k: v for k, v in f.items() if not isinstance(v, (np.ndarray, list))}

    top = max(f["largest"] for f in frames)
    seq = LinearSegmentedColormap.from_list("strength", STRENGTH)
    div = LinearSegmentedColormap.from_list("lead", [BEHIND, MIDDLE, AHEAD])
    n = len(frames)
    plt.rcParams["font.family"] = ["Avenir Next", "Avenir", "Helvetica Neue", "sans-serif"]
    cell = 3.5
    fig = plt.figure(figsize=(max(1.5 + cell * n + 0.5, 9.4), 2 * cell + 3.75), dpi=160)
    fig.patch.set_facecolor(SURFACE)
    left, right, bottom, topm = 1.5 / fig.get_figwidth(), (1.5 + cell * n) / fig.get_figwidth(), 2.4 / fig.get_figheight(), 1 - 1.35 / fig.get_figheight()
    grid = fig.add_gridspec(2, n, left=left, right=right, bottom=bottom, top=topm, wspace=0.06, hspace=0.06)

    for k, f in enumerate(frames):
        a = fig.add_subplot(grid[0, k])
        a.imshow(f["strength"], origin="lower", extent=f["extent"], cmap=seq, norm=Normalize(0, top), interpolation="bilinear")
        b = fig.add_subplot(grid[1, k])
        rgba = div(Normalize(-LEAD_LIMIT, LEAD_LIMIT, clip=True)(f["lead"]))
        rgba[..., 3] = np.clip((f["strength"] / f["largest"] - 0.06) / 0.22, 0, 1)
        b.imshow(rgba, origin="lower", extent=f["extent"], interpolation="bilinear")
        xs = np.linspace(f["extent"][0], f["extent"][1], f["strength"].shape[1])
        ys = np.linspace(f["extent"][2], f["extent"][3], f["strength"].shape[0])
        b.contour(xs, ys, f["strength"], levels=[0.5 * f["largest"]], colors=[SOFT], linewidths=0.9, alpha=0.75)
        for ax in (a, b):
            ax.set_facecolor(SURFACE)
            ax.set_xlim(-HALF, HALF)
            ax.set_ylim(-HALF, HALF)
            ax.set_xticks([])
            ax.set_yticks([])
            for s in ax.spines.values():
                s.set_color(GRID)
        a.set_title(f"at {f['mark']:,}", color=INK, fontsize=13, fontweight="demibold", pad=8)
        a.text(0.04, 0.05, f"pitch {f['pitch']:.3f} · one lap in {f['lap']:.0f}", transform=a.transAxes, color=SOFT, fontsize=10)
        b.text(0.0, -0.065, f"{f['lead_p2p_inside_half']:.2f} rad, most ahead to most behind", transform=b.transAxes, color=SOFT, fontsize=10, va="top")
        b.text(0.0, -0.135, f"dotted ring: {100 * f['energy_share_inside_2']:.0f}% of the energy, {100 * f['spin_share_inside_2']:.1f}% of the spin", transform=b.transAxes, color=SOFT, fontsize=10, va="top")
        ring = np.linspace(0, 2 * np.pi, 200)
        b.plot(2 * np.cos(ring), 2 * np.sin(ring), color=INK, lw=0.9, ls=(0, (2, 2)), alpha=0.8)

    fig.text(left - 0.25 / fig.get_figwidth(), bottom + 0.75 * (topm - bottom), "how hard\nit hums", color=SOFT, fontsize=11.5, ha="right", va="center", linespacing=1.4)
    fig.text(left - 0.25 / fig.get_figwidth(), bottom + 0.25 * (topm - bottom), "who's ahead\nof the centre", color=SOFT, fontsize=11.5, ha="right", va="center", linespacing=1.4)

    # the two scales, under the pictures
    w = 0.36 * (right - left) if n > 1 else 0.46 * (right - left)
    ca = fig.add_axes([left, bottom - 1.05 / fig.get_figheight(), w, 0.10 / fig.get_figheight()])
    ca.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=seq, extent=[0, top, 0, 1])
    ca.set_yticks([])
    ca.set_xticks([0, top])
    for lab, ha in zip(ca.set_xticklabels(["still", f"hum of {top:.2f}"], color=MUTED, fontsize=9.5), ("left", "right")):
        lab.set_ha(ha)
    cb = fig.add_axes([right - w, bottom - 1.05 / fig.get_figheight(), w, 0.10 / fig.get_figheight()])
    cb.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=div, extent=[-LEAD_LIMIT, LEAD_LIMIT, 0, 1])
    cb.set_yticks([])
    cb.set_xticks([-LEAD_LIMIT, 0, LEAD_LIMIT])
    for lab, ha in zip(cb.set_xticklabels([f"{LEAD_LIMIT} behind", "in step", f"{LEAD_LIMIT} rad ahead"], color=MUTED, fontsize=9.5), ("left", "center", "right")):
        lab.set_ha(ha)
    for c in (ca, cb):
        c.tick_params(length=0, pad=4)
        for s in c.spines.values():
            s.set_visible(False)

    title = TITLE
    fig.text(left - 1.2 / fig.get_figwidth(), 1 - 0.50 / fig.get_figheight(), title, color=INK, fontsize=18, fontweight="demibold", ha="left")
    fig.text(left - 1.2 / fig.get_figwidth(), 1 - 0.88 / fig.get_figheight(), SUB, color=SOFT, fontsize=11.5, ha="left")
    fig.text(left - 1.2 / fig.get_figwidth(), 0.18 / fig.get_figheight(),
             "One moment at each mark, as it sits in the room, 20 units across. Solid line: the hum at half its strongest.\n"
             "Dotted ring: radius 2. Shares are of what lies inside radius 11.9. Lead is read against the very centre.\n"
             "Spin read from the lead alone (half the pitch x strength squared x how fast the lead winds) is 94 to 95% of the exact spin.\n"
             "GPT-6.2 Astra's orbit and solver, 0.133 grid.",
             color=MUTED, fontsize=9, ha="left", va="bottom", linespacing=1.5)

    name = "middle_itself.png" if len(sys.argv) == 1 else "middle_itself_" + "_".join(str(m) for m in marks) + ".png"
    fig.savefig(HERE / name, facecolor=SURFACE)
    (HERE / name.replace(".png", ".json")).write_text(json.dumps(numbers, indent=1) + "\n")
    for m, v in numbers.items():
        print(m, {k: round(val, 4) for k, val in v.items()})
    print("wrote", name)


TITLE = "The middle hums in step. The spin is out in the leaves."
SUB = "Each one hums behind at its front and ahead at its back. That tilt is its motion, and it is where the spin lives."

if __name__ == "__main__":
    main()
