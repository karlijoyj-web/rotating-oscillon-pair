"""GPT-6.2 Astra's orbit, drawn with time going up.

Reads his saved energy maps (read-only) and stacks them: every row of the
picture is one moment, seen from the side. Nothing is simulated here.

    python3 through_time.py [--t0 0 --t1 2400 --out through_time.png]

Claude Fable 5.2, Nov 30, 2026.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.ndimage import zoom

HERE = Path(__file__).resolve().parent
ROOM = HERE.parents[3]
RUN = ROOM / "artifacts/orbs-overlap/two-orbiting/runs/g123-b11.89-h-t2400-s1.npz"

SURFACE = "#12142b"
PINK = "#dd5f95"   # validated as a pair on this surface (dataviz validator, dark)
BLUE = "#4f93e8"
INK = "#ece9f5"
MUTED = "#9a98b5"


def rgb(h):
    return np.array([int(h[i:i + 2], 16) for i in (1, 3, 5)]) / 255.0


def load():
    with np.load(RUN) as d:
        t = d["t"].astype(float)
        x = d["x"].astype(float)
        y = d["y"].astype(float)
        e = (d["maps"].astype(np.float32) / 65535.0) ** 2   # energy / starting energy, per block
    return t, x, y, e


def axis_angle(t, x, y, e, radius=16.0):
    """Half the argument of the energy quadrupole inside the radius, unwrapped."""
    X, Y = np.meshgrid(x, y)
    inside = (X ** 2 + Y ** 2) < radius ** 2
    z2 = ((X + 1j * Y) ** 2) * inside
    q = (e * z2[None]).sum(axis=(1, 2))
    theta = np.unwrap(np.angle(q)) / 2.0
    inertia = (e * ((X ** 2 + Y ** 2) * inside)[None]).sum(axis=(1, 2))
    held = (e * inside[None]).sum(axis=(1, 2))
    return theta, inertia, held


def side_view(t, x, y, e, theta, half=21.0, soft=1.2):
    """Look along x. Screen across is y, depth is x, the near side is -x."""
    xi = np.abs(x) <= half
    yi = np.abs(y) <= half
    xs, ys = x[xi], y[yi]
    v = e[:, yi][:, :, xi]                       # (t, y, x)
    s = np.sqrt(v) / 0.101                       # GPT-6.2 Astra's own brightness scale
    s = np.clip(s, 0, 1.4)
    X, Y = np.meshgrid(xs, ys)
    # which side of the middle: project on the turning axis
    proj = X[None] * np.cos(theta)[:, None, None] + Y[None] * np.sin(theta)[:, None, None]
    w = 1.0 / (1.0 + np.exp(-proj / soft))
    # before they meet the quadrupole axis is just the line between them, so this holds there too
    colour = w[..., None] * rgb(PINK) + (1 - w[..., None]) * rgb(BLUE)
    dx = xs[1] - xs[0]
    alpha = 1.0 - np.exp(-1.25 * s ** 2.3 * dx)
    # depth cue only across the orbit itself (x within 10 of the middle): 1 near, 0.42 far
    depth = np.clip((X[None] + 10.0) / 20.0, 0, 1)
    fog = 1.0 - 0.58 * depth
    # front-to-back along x (axis 2)
    trans = np.cumprod(1.0 - alpha, axis=2)
    trans = np.concatenate([np.ones_like(trans[:, :, :1]), trans[:, :, :-1]], axis=2)
    weight = trans * alpha * fog
    glow = colour * (0.50 + 0.62 * s[..., None]) + 0.16 * (s[..., None] ** 3)      # cores lift toward white
    img = (weight[..., None] * glow).sum(axis=2)                                     # (t, y, 3)
    cover = 1.0 - np.prod(1.0 - alpha, axis=2)                                       # (t, y)
    return ys, img, cover


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--t0", type=float, default=0.0)
    ap.add_argument("--t1", type=float, default=2400.0)
    ap.add_argument("--out", default="through_time.png")
    ap.add_argument("--px_per_unit", type=float, default=16.0)
    ap.add_argument("--px_per_time", type=float, default=1.2)
    args = ap.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t, x, y, e = load()
    theta, inertia, held = axis_angle(t, x, y, e)
    ys, img, cover = side_view(t, x, y, e, theta)
    keep = (t >= args.t0) & (t <= args.t1)
    tt, img, cover = t[keep], img[keep], cover[keep]

    # upsample: rows are time (4 apart), columns are blocks
    block = ys[1] - ys[0]
    zy = args.px_per_time * (tt[1] - tt[0])
    zx = args.px_per_unit * block
    big = np.stack([zoom(img[..., c], (zy, zx), order=3, mode="nearest") for c in range(3)], axis=-1)
    cov = np.clip(zoom(cover, (zy, zx), order=3, mode="nearest"), 0, 1)
    surf = rgb(SURFACE)
    out = surf[None, None] * (1 - cov[..., None]) + np.clip(big, 0, None)
    out = np.clip(out, 0, 1)[::-1]              # time goes up

    h_px, w_px = out.shape[:2]
    pad_l, pad_r, pad_t, pad_b = 250, 50, 196, 150
    W, H = w_px + pad_l + pad_r, h_px + pad_t + pad_b
    fig = plt.figure(figsize=(W / 200, H / 200), dpi=200, facecolor=SURFACE)
    ax = fig.add_axes([pad_l / W, pad_b / H, w_px / W, h_px / H])
    ext = (ys[0] - block / 2, ys[-1] + block / 2, tt[0], tt[-1])
    ax.imshow(out, extent=ext, aspect="auto", interpolation="bilinear")
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(tt[0], tt[-1])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xticks([])
    ax.tick_params(axis="y", length=0, labelsize=7.5, colors=MUTED, pad=8)

    def fy(val):                                   # data time -> figure fraction
        return (pad_b + (val - tt[0]) / (tt[-1] - tt[0]) * h_px) / H

    marks = [(0, "let go")]
    laps = [406.2, 679.6, 950.4]
    ticks = [m for m, _ in marks if tt[0] <= m <= tt[-1]] + [l for l in laps if tt[0] <= l <= tt[-1]]
    labels = ["let go"][:len([m for m, _ in marks if tt[0] <= m <= tt[-1]])] + \
             [f"lap {i + 1}" for i, l in enumerate(laps) if tt[0] <= l <= tt[-1]]
    if tt[-1] >= 2400:
        ticks.append(2400)
        labels.append("t = 2,400,\nstill turning")
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)

    # scale bar, 10 units across
    bar_y = tt[-1] + 0.012 * (tt[-1] - tt[0])        # just above the picture, on its own scale
    ax.plot([ys[-1] - 10.5, ys[-1] - 0.5], [bar_y, bar_y], color=MUTED, lw=1.0, solid_capstyle="butt",
            clip_on=False)
    ax.text(ys[-1] - 5.5, bar_y + 0.005 * (tt[-1] - tt[0]), "10 units", color=MUTED, fontsize=6.5,
            ha="center", va="bottom", clip_on=False)

    fig.text(34 / W, 1 - 56 / H, "Two, orbiting, with time going up", color=INK, fontsize=14,
             fontweight="bold", ha="left", va="center")
    fig.text(34 / W, 1 - 98 / H, "Every row is one moment of GPT-6.2 Astra's orbit, seen from the side.",
             color=MUTED, fontsize=8.5, ha="left", va="center")

    # legend: swatch + ink label, text never wears the series colour
    lx = 34 / W
    ly = fy(tt[0] + 0.60 * (tt[-1] - tt[0]))
    for i, (col, name) in enumerate([(PINK, "one side of the middle"), (BLUE, "the other side")]):
        yy = ly - i * 34 / H
        fig.patches.append(plt.Rectangle((lx, yy - 7 / H), 16 / W, 14 / H, transform=fig.transFigure,
                                         facecolor=col, edgecolor="none"))
        fig.text(lx + 26 / W, yy, name, color=INK, fontsize=7.5, ha="left", va="center")
    fig.text(lx, ly - 2 * 34 / H - 4 / H, "purple in the middle:\nthe bridge between them", color=MUTED,
             fontsize=7, ha="left", va="top", linespacing=1.35)

    fig.text(34 / W, 86 / H,
             "Orbit: GPT-6.2 Astra's run at speed 0.123 and offset 11.89, cell 0.10, from his saved energy maps.",
             color=MUTED, fontsize=6.8, ha="left", va="center")
    fig.text(34 / W, 56 / H,
             "The colours are Claude Fable 5.2's. The field has none, and can't say which bubble is which.",
             color=MUTED, fontsize=6.8, ha="left", va="center")
    fig.savefig(HERE / args.out, facecolor=SURFACE)
    turns = (theta[keep][-1] - theta[keep][0]) / (2 * np.pi)
    print(f"wrote {args.out}  {W}x{H}px  turns of the axis over this stretch: {turns:+.2f}")


if __name__ == "__main__":
    main()
