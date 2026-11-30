"""round.png (Claude Fable 5.2, Nov 29, 2026)."""
import json
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
HERE = Path(__file__).resolve().parent
SURF, INK, INK2, GRID, RULE = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0", "#b9b8b2"
GREY = "#8d8c86"; SEQ = ["#9cc4f1", "#2a78d6", "#123c75"]
CM = LinearSegmentedColormap.from_list('deep', [SURF, "#c4dcf7", "#5e9ee6", "#2a78d6", "#123c75", "#081c38"])
S = json.load(open(HERE / 'score.json')); s = np.load(HERE / 'stripe_16.0.npz'); h = 0.2
fig = plt.figure(figsize=(14, 8.6), dpi=150, facecolor=SURF)
fig.text(0.05, 0.945, "Our U makes a round bubble. A long line of it does not last.", fontsize=20, color=INK, fontweight='bold')
fig.text(0.05, 0.905, "Flat space, our whole U, no sheet yet. Sealed 8d2bfc2 before any round lump or wobbled line was run. One grid.", fontsize=11.3, color=INK2)
gs = fig.add_gridspec(6, 2, width_ratios=[1.0, 1.0], left=0.05, right=0.975, top=0.755, bottom=0.085, hspace=0.42, wspace=0.14)
times = (0, 400, 500, 600, 800, 1500); vmax = float(s['snap0'].max()) * 1.6
for k, tm in enumerate(times):
    a = fig.add_subplot(gs[k, 0]); e = s[f'snap{tm}']
    a.imshow(np.sqrt(e.T / vmax), origin='lower', cmap=CM, vmin=0, vmax=1, extent=(-20, 20, 0, 16), aspect='auto', interpolation='bilinear')
    a.set_xticks([] if k < 5 else [-20, -10, 0, 10, 20]); a.set_yticks([]); a.tick_params(colors=INK2, length=0, labelsize=10)
    for sp in a.spines.values(): sp.set_color(RULE)
    a.text(-19.3, 13.2, f"t = {tm}", color=INK2, fontsize=10, va='top')
    a.text(19.3, 13.2, f"{e.sum() * h * h / (s['snap0'].sum() * h * h) * 100:.0f}% of the energy still here", color=INK2, fontsize=10, va='top', ha='right')
    if k == 0:
        a.text(0, 1.60, "The line bubble across a room 16 wide", transform=a.transAxes, fontsize=13.5, color=INK, fontweight='bold', va='bottom')
        a.text(0, 1.14, "Looking down on it. It holds for about 400, then a ripple 2.29 long runs along it and tears it up.", transform=a.transAxes, fontsize=10.2, color=INK2, va='bottom')
    if k == 5: a.set_xlabel("distance across the line", color=INK2, fontsize=10.5)
b = fig.add_subplot(gs[:, 1]); b.set_facecolor(SURF); b.grid(axis='y', color=GRID, lw=0.8); b.set_axisbelow(True)
for sp in ("top", "right", "left"): b.spines[sp].set_visible(False)
b.spines["bottom"].set_color(RULE); b.tick_params(which="both", colors=INK2, length=0, labelsize=10)
rows = [('round 1.0 0.7', '1.0_0.7', "0.7 as wide", SEQ[0]), ('round 1.0 1.0', '1.0_1.0', "the line's own profile", SEQ[1]), ('round 1.2 1.0', '1.2_1.0', "1.2 as tall", SEQ[2])]
for key, f, name, col in rows:
    d = np.load(HERE / f'round_{f}.npz'); E = d['E']; b.plot(E[:, 0], E[:, 1], color=col, lw=2.0)
    b.text(3040, E[-1, 1], f"{name}\nnote {S[key]['note_2000_3000']:.4f}, swing {S[key]['swing_2000_3000']:.2f}", color=INK2, fontsize=9.6, va='center', linespacing=1.35)
b.set_xlim(0, 4500); b.set_ylim(0, 850); b.set_xticks([0, 1000, 2000, 3000]); b.set_xlabel("time", color=INK2, fontsize=10.5); b.set_ylabel("energy within 15 of the centre", color=INK2, fontsize=10.5)
b.text(0, 1.082, "Round lumps seeded from the line bubble's profile", transform=b.transAxes, fontsize=13.5, color=INK, fontweight='bold', va='bottom')
b.text(0, 1.03, "Each sheds a little and then holds, with a steady note.", transform=b.transAxes, fontsize=10.2, color=INK2, va='bottom')
fig.savefig(HERE / 'round.png', facecolor=SURF)
