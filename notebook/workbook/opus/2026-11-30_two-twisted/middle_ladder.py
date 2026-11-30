"""The ladder: which pitches live in the pill, and which get out.

Reads one mark's hum file from middle_watch.py and draws every pitch line it finds against the
door at 1.8 (open water in this law carries nothing pitched below the square root of 3.24).

  inside   for folds 0, 2, 4, 6 of the field on a circle of radius 5 round the centre, the
           strongest line on the side that turns with the pill. Fold and pitch are both measured.
  outside  the lines above 1.8 on the ring at radius 32, found fold by fold and gathered where
           they agree within 0.008. Each is put on the nearest rung of (hum + rung x turning), where the hum is the centre's pitch and the
           turning is the long axis's rate. The picture shows how near each lands.

    python3 middle_ladder.py 1000

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator

sys.dont_write_bytecode = True
import middle_score as ms

HERE = Path(__file__).resolve().parent
SURFACE, INK, SOFT, MUTED, GRID = "#12142b", "#f6ecda", "#ccc6dc", "#928eaa", "#2a2d4a"
PINK, BLUE = "#dd5f95", "#4f93e8"          # validated on this surface (dataviz validator, dark)


def tones(sig, step, tol=0.03):
    """The steady tones in a record, by ESPRIT: their pitches (signed) and strengths.

    A plain spectrum of 320 time units can't separate lines one rung apart cleanly; this can.
    It keeps as many tones as there are singular values above 3% of the largest."""
    n = len(sig)
    hankel = np.lib.stride_tricks.sliding_window_view(sig, n // 2).T
    u, size, _ = np.linalg.svd(hankel, full_matrices=False)
    u = u[:, :int((size > tol * size[0]).sum())]
    w = np.angle(np.linalg.eigvals(np.linalg.lstsq(u[:-1], u[1:], rcond=None)[0])) / step
    amp = np.linalg.lstsq(np.exp(1j * np.outer(np.arange(n) * step, w)), sig, rcond=None)[0]
    return w, np.abs(amp) ** 2


def read(mark):
    d = np.load(ms.RUN / f"hum-{mark}.npz")
    t, mid, rings = d["t"], d["mid"].astype(float), d["rings"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    step = float(t[1] - t[0])
    base = ms.measure(mark)
    hum, turning = base["pitch_centre"], abs(base["turning"])
    sign = 1 if base["turning"] < 0 else -1          # clockwise shows on the positive side
    th = 2 * np.pi * np.arange(64) / 64
    pts = np.stack([5 * np.sin(th), 5 * np.cos(th)], 1)
    circle = np.array([RegularGridInterpolator((y, x), frame)(pts) for frame in mid])
    fold = np.fft.fft(circle, axis=1) / 64
    inside = []
    for m in (0, 2, 4, 6):
        w, power = tones(fold[:, m], step)
        ok = (sign * w > 1.3) & (sign * w < 2.3)
        inside.append((m, float(abs(w[ok][np.argmax(power[ok])]))))
    k = list(d["ring_radius"]).index(32.0)
    ring_fold = np.fft.fft(rings[:, k, :], axis=1) / rings.shape[2]
    found = []
    for m in range(0, 18, 2):
        w, power = tones(ring_fold[:, m], step)
        found += [(float(sign * wi), float(pi), m) for wi, pi in zip(w, power) if ms.GAP < sign * wi < 2.1]
    floor = 0.01 * max(p for _, p, _ in found)
    found = sorted(f for f in found if f[1] > floor)
    groups = []
    for pitch, power, m in found:
        if groups and pitch - groups[-1][-1][0] < 0.008:
            groups[-1].append((pitch, power, m))
        else:
            groups.append([(pitch, power, m)])
    outside = []
    for g in groups:
        power = sum(q for _, q, _ in g)
        pitch = sum(pp * q for pp, q, _ in g) / power
        outside.append((int(round((pitch - hum) / turning)), pitch, power, max(g, key=lambda v: v[1])[2]))
    return base, hum, turning, inside, outside


def draw(mark):
    base, hum, turning, inside, outside = read(mark)
    plt.rcParams["font.family"] = ["Avenir Next", "Avenir", "Helvetica Neue", "sans-serif"]
    fig, ax = plt.subplots(figsize=(10.4, 6.6), dpi=160)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    top = max([v[1] for v in outside] + [1.99]) + 0.025
    ax.axhspan(ms.GAP, top, color="#ffffff", alpha=0.035, lw=0)
    ax.axhline(ms.GAP, color=SOFT, lw=1.2)
    rungs = np.arange(0, 17, 2)
    ax.plot(rungs, hum + rungs * turning, color=MUTED, lw=1.2, zorder=1)
    ax.scatter([m for m, _ in inside], [p for _, p in inside], s=110, color=PINK, edgecolor=SURFACE, linewidth=2, zorder=3,
               label="stays in the pill (read inside it, by fold)")
    clean = [v for v in outside if abs(v[1] - (hum + v[0] * turning)) < 0.002]
    faint = [v for v in outside if v not in clean]
    ax.scatter([v[0] for v in clean], [v[1] for v in clean], s=110, color=BLUE, edgecolor=SURFACE, linewidth=2, zorder=3,
               label="gets out (read on a ring at radius 32)")
    ax.scatter([v[0] for v in faint], [v[1] for v in faint], s=110, facecolor="none", edgecolor=BLUE, linewidth=2, zorder=4)
    ax.text(16.3, ms.GAP + 0.006, "open water carries only pitches above 1.8", color=SOFT, fontsize=11, ha="right", va="bottom")
    ax.text(16.3, ms.GAP - 0.007, "below it, a hum can't leave", color=MUTED, fontsize=11, ha="right", va="top")
    ax.annotate(f"the hum, {inside[0][1]:.3f}", (0, inside[0][1]), xytext=(0.45, inside[0][1] - 0.004), color=INK, fontsize=12, va="top")
    last_in = inside[-1]
    under = last_in[1] < ms.GAP
    shut = max(v for v in inside if v[1] < ms.GAP)            # the highest rung still under the door
    ax.annotate(f"{shut[1]:.3f}", (shut[0], shut[1]), xytext=(shut[0] + 0.45, shut[1] - 0.004), color=INK, fontsize=12, va="top")
    if clean:
        first = min(clean)
        ax.annotate(f"{first[1]:.3f}, the first rung out", (first[0], first[1]), xytext=(first[0] - 0.45, first[1] + 0.004),
                    color=INK, fontsize=12, ha="right", va="bottom")
    if under:
        for v in outside:
            if v[0] == last_in[0]:
                ax.annotate(f"a trickle at {v[1]:.3f}", (v[0], v[1]), xytext=(v[0] - 0.45, v[1] + 0.004),
                            color=SOFT, fontsize=11, ha="right", va="bottom")
    ax.set_xticks(rungs)
    ax.set_xlim(-0.8, 16.6)
    ax.set_ylim(hum - 0.03, top)
    ax.set_xlabel("rung: how many turnings above the hum", color=SOFT, fontsize=12, labelpad=8)
    ax.set_ylabel("pitch", color=SOFT, fontsize=12, labelpad=8)
    ax.tick_params(colors=MUTED, labelsize=11, length=0)
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for side in ax.spines.values():
        side.set_visible(False)
    leg = ax.legend(loc="upper left", frameon=False, fontsize=11.5, labelcolor=SOFT, handletextpad=0.4, borderaxespad=0.2)
    miss = max([abs(p - (hum + m * turning)) for m, p in inside] + [abs(v[1] - (hum + v[0] * turning)) for v in clean])
    title = ("The sixth rung stops just under the door." if under and last_in[0] == 6 else
             "The sixth rung is over the door now." if last_in[0] == 6 and shut[0] == 4 else
             "The ladder inside the pill, and the door.")
    if clean and all(v[3] == v[0] - 2 for v in clean):
        how = "Out on the ring each line shows up most strongly two folds below its rung."
    elif clean and all(v[3] == v[0] for v in clean):
        how = "Out on the ring each rung shows up as its own fold."
    else:
        how = "Out on the ring, strongest fold for each rung: " + ", ".join(f"rung {v[0]} as {v[3]}-fold" for v in clean) + "."
    landed = f"land within {miss:.4f} of it" if miss >= 0.00005 else "land on it to four decimal places"
    fig.text(0.065, 0.945, title, color=INK, fontsize=19, fontweight="demibold", ha="left")
    fig.text(0.065, 0.895, f"Our two at the {mark:,} mark. Each fold of the shape hums one rung higher: the hum plus rung × turning.",
             color=SOFT, fontsize=12, ha="left")
    fig.text(0.065, 0.03,
             f"Line: {hum:.4f} + rung × {turning:.5f} (one lap in {2 * np.pi / turning:.1f}), from the centre's pitch and the long axis's turning. "
             f"The filled dots {landed}.\nGPT-6.2 Astra's orbit and solver, 0.133 grid, 320 time units listened to. {how}",
             color=MUTED, fontsize=9.5, ha="left", va="bottom", linespacing=1.5)
    fig.subplots_adjust(left=0.085, right=0.975, top=0.85, bottom=0.2)
    out = HERE / f"middle_ladder_{mark}.png"
    fig.savefig(out, facecolor=SURFACE)
    (HERE / f"middle_ladder_{mark}.json").write_text(json.dumps({
        "mark": mark, "hum": hum, "turning": turning, "lap": 2 * np.pi / turning,
        "inside_fold_pitch": inside, "outside_rung_pitch_power_strongest_fold": outside, "largest_miss": miss}, indent=1) + "\n")
    print(out.name, "hum", round(hum, 4), "lap", round(2 * np.pi / turning, 1))
    print(" inside:", [(m, round(p, 4), round(p - hum - m * turning, 4)) for m, p in inside])
    print(" outside (rung, pitch, miss, strongest fold):", [(v[0], round(v[1], 4), round(v[1] - hum - v[0] * turning, 4), v[3]) for v in outside])


if __name__ == "__main__":
    draw(int(sys.argv[1]) if len(sys.argv) > 1 else 80000)
