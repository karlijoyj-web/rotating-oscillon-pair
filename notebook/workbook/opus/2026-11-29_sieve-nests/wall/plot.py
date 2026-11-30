"""wall.png (Claude Fable 5.2, Nov 30, 2026)."""
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
HERE = Path(__file__).resolve().parent
SURF, INK, INK2, GRID, RULE = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0", "#b9b8b2"
CMAP = LinearSegmentedColormap.from_list('one_blue', [SURF, "#bcd6f5", "#5e9ee6", "#2a78d6", "#123c75"]); W2 = 1.6845 ** 2
ROWS = [
    ('slope_128', "Under the slope, on a level floor: it divides into equal halves", "It lands at 427.8 (called 428) carrying 923. The halves hold 48.8% and 48.9%, and still 47.8% each at 1,100.",
     {440: "touches", 480: "flat against it", 520: "comes apart", 560: "two", 700: "running apart", 1000: "at the side walls"}),
    ('flat_012', "Flat water, thrown at 0.12 of sound speed: it opens, and comes back", "The same speed it lands at under the slope, but it carries 550. Two lumps get 14 apart, then close again. Both grids.",
     {110: "about to touch", 140: "touches", 200: "opens", 240: "two, 14 apart", 400: "one again", 700: "still opening and closing"}),
    ('flat_rest', "Flat water, set down at rest 6 from the wall: it is drawn in and stays one", "No throw at all. I called a division here. At 1,200 it still holds 83% within 6 of where it touched.",
     {0: "set down", 100: "against the wall", 200: "stands up", 400: "lies down", 800: "", 1200: "one lump at 1,200"}),
    ('flat_024', "Flat water, thrown at 0.24: it divides", "Twice as hard. The halves hold 44.6% and 44.7% and leave along the wall at 0.10 each.",
     {85: "touches", 110: "flat against it", 140: "comes apart", 180: "two", 250: "running apart", 500: "at the side walls"}),
]
fig = plt.figure(figsize=(14, 12.6), dpi=150, facecolor=SURF)
fig.text(0.045, 0.967, "A level floor under the slope divides it. A wall in flat water mostly doesn't.", fontsize=20, color=INK, fontweight='bold')
fig.text(0.045, 0.943, "Our round bubble meeting a straight zero-stress wall, four ways. Shown: how hard the field is swinging, in a strip 64 wide and 30 high above the wall.", fontsize=11.3, color=INK2)
fig.text(0.045, 0.924, "Sealed 731d2f6 before any of it ran. 1 of 5 calls held. The bubble under the slope is not the bubble I threw: it arrives carrying 1.7 times as much.", fontsize=11.3, color=INK2)
gs = fig.add_gridspec(4, 6, hspace=0.95, wspace=0.06, left=0.045, right=0.975, top=0.845, bottom=0.03)
for r, (name, title, sub, caps) in enumerate(ROWS):
    d = np.load(HERE / 'runs' / f'{name}_frames.npz'); X, H = d['X'], d['H']
    for k, (t, cap) in enumerate(caps.items()):
        a = fig.add_subplot(gs[r, k]); q = d[f'q_{t}']; p = d[f'p_{t}']; A = np.sqrt(q * q + p * p / W2)
        a.pcolormesh(X, H, A, shading='gouraud', vmin=0, vmax=3.2, cmap=CMAP, rasterized=True); a.set_xlim(0, 64); a.set_ylim(0, 30); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values(): s.set_color(RULE); s.set_linewidth(0.8)
        a.spines['bottom'].set_color(INK2); a.spines['bottom'].set_linewidth(1.6)
        a.text(0, 1.05, f"t = {t:,}" + (f"   {cap}" if cap else ""), transform=a.transAxes, fontsize=9.8, color=INK2, va='bottom')
        if k == 0:
            a.text(0, 1.62, title, transform=a.transAxes, fontsize=13.2, color=INK, fontweight='bold', va='bottom'); a.text(0, 1.32, sub, transform=a.transAxes, fontsize=10.2, color=INK2, va='bottom')
fig.savefig(HERE / 'wall.png', facecolor=SURF)
