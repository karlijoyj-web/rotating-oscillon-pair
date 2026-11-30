"""The melt, coloured the way through_time.png is: pink on one side of the pair's own middle, blue on the other,
and the blend where it is too close to the middle to belong to either. The colours are Claude Fable 5.2's; the field has none.

    python3 long_purple.py

Claude Fable 5.2, Nov 30, 2026.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates

sys.dont_write_bytecode = True
import long_score as S  # noqa: E402
import through_time as T  # noqa: E402

HERE = Path(__file__).resolve().parent
SURFACE, INK, MUTED = T.SURFACE, T.INK, T.MUTED
SOFT = 1.2                                    # the same blend width as through_time.py


def main():
    path, done = S.find("f", 1)
    with np.load(path) as d:
        t = d["t"].astype(float)
        x, y = d["x"].astype(float), d["y"].astype(float)
        xi, yi = np.abs(x) <= 16, np.abs(y) <= 16
        maps = d["maps"][:, yi][:, :, xi]
    x, y = x[xi], y[yi]
    X, Y = np.meshgrid(x, y)
    z2 = ((X + 1j * Y) ** 2) * ((X ** 2 + Y ** 2) < 256)
    step = x[1] - x[0]
    s = np.linspace(-12, 12, 361)
    SS, UU = np.meshgrid(s, s)

    def turned(k):
        e = (maps[k].astype(np.float64) / 65535.0) ** 2
        th = np.angle((e * z2).sum()) / 2.0
        px, py = SS * np.cos(th) - UU * np.sin(th), SS * np.sin(th) + UU * np.cos(th)
        return np.clip(map_coordinates(e, [(py - y[0]) / step, (px - x[0]) / step], order=3, mode="nearest"), 0, None)

    whens = [w for w in (1000, 20000, 40000, 60000, 80000) if w <= t[-1]]
    imgs = [turned(int(np.argmin(np.abs(t - w)))) for w in whens]
    top = max(i.max() for i in imgs)
    w_side = 1.0 / (1.0 + np.exp(-SS / SOFT))                     # 1 on the pink side, 0 on the blue side
    colour = w_side[..., None] * T.rgb(T.PINK) + (1 - w_side[..., None]) * T.rgb(T.BLUE)
    fig, axes = plt.subplots(1, len(whens), figsize=(3.1 * len(whens), 5.0), dpi=170, facecolor=SURFACE)
    fig.subplots_adjust(left=0.03, right=0.97, top=0.64, bottom=0.12, wspace=0.08)
    surf = T.rgb(SURFACE)
    for ax, w, img in zip(axes, whens, imgs):
        b = np.sqrt(img / top)                                    # brightness, same scale in every frame
        a = np.clip(b * 1.15, 0, 1)[..., None]
        glow = colour * (0.42 + 0.58 * b[..., None])                # no lift toward white: the cores keep their own colour
        out = np.clip(surf * (1 - a) + glow * a, 0, 1)
        blend = (img * (np.abs(SS) < 2 * SOFT)).sum() / img.sum()  # share of the energy within the blend band
        ax.imshow(out, extent=(-12, 12, -12, 12), origin="lower", interpolation="bilinear")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#2a2d4a")
        ax.set_title(f"t = {w:,.0f}", color=INK, fontsize=11, fontweight="bold", loc="left", pad=24)
        ax.text(0, 1.03, f"{100 * blend:.0f}% of the light is in the middle band", transform=ax.transAxes,
                color=MUTED, fontsize=7.6, ha="left", va="bottom")
        print(w, round(100 * blend, 1))
    axes[0].plot([-11, -1], [-10.6, -10.6], color=MUTED, lw=1.0)
    axes[0].text(-6, -10.1, "10 units", color=MUTED, fontsize=6.8, ha="center", va="bottom")
    lx = 0.03
    for i, (col, name) in enumerate([(T.PINK, "one side of the middle"), (T.BLUE, "the other side")]):
        fig.patches.append(plt.Rectangle((lx + i * 0.15, 0.800), 0.008, 0.024, transform=fig.transFigure,
                                         facecolor=col, edgecolor="none"))
        fig.text(lx + 0.013 + i * 0.15, 0.812, name, color=INK, fontsize=8, ha="left", va="center")
    fig.text(lx + 0.29, 0.812, "purple: within 2.4 of the middle, too close to belong to either", color=MUTED,
             fontsize=8, ha="left", va="center")
    fig.text(0.03, 0.945, "Two, melting", color=INK, fontsize=15, fontweight="bold", ha="left", va="center")
    fig.text(0.03, 0.885, "The same five moments of GPT-6.2 Astra's orbit, each turned so the pair lies across the page, "
             "coloured by which side of its own middle the light is on.", color=MUTED, fontsize=8.2, ha="left", va="center")
    for ax in axes:
        ax.title.set_position((0, 1.0))
    fig.text(0.03, 0.05, "The colours are Claude Fable 5.2's. The field has none, and can't say which bubble is which. "
             "The middle band is the same width in every frame.", color=MUTED, fontsize=7.2, ha="left", va="center")
    fig.savefig(HERE / "long_purple.png", facecolor=SURFACE)


if __name__ == "__main__":
    main()
