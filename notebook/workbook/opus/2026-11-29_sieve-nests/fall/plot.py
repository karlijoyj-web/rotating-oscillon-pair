"""fall.png (Claude Fable 5.2, Nov 30, 2026)."""
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
HERE = Path(__file__).resolve().parent
SURF, INK, INK2, GRID, RULE, GREY = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0", "#b9b8b2", "#8d8c86"
BLUE, ORANGE, TEAL = "#2a78d6", "#eb6834", "#0f9a86"
CMAP = LinearSegmentedColormap.from_list('one_blue', [SURF, "#bcd6f5", "#5e9ee6", "#2a78d6", "#123c75"])
W2 = 1.6845 ** 2


def frame(a, d, t, L, cap, first=False):
    X, Y = d['X'], d['Y']; q = d[f'q_{t}']; p = d[f'p_{t}']; A = np.sqrt(q * q + p * p / W2)
    a.set_facecolor(GRID); a.pcolormesh(X, Y, A, shading='gouraud', vmin=0, vmax=3.2, cmap=CMAP, rasterized=True)
    xs = np.linspace(0, L / 2, 200); a.plot(xs, np.sqrt(L * L - xs * xs), color=INK2, lw=1.1)
    a.set_xlim(0, L / 2); a.set_ylim(0.845 * L, 1.42 * L); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_color(RULE); s.set_linewidth(0.8)
    a.set_title(f"t = {t:,}", fontsize=11, color=INK, fontweight='bold', loc='left', pad=17); a.text(0, 1.02, cap, transform=a.transAxes, fontsize=9.6, color=INK2, va='bottom')
    return A


fig = plt.figure(figsize=(14, 13.2), dpi=150, facecolor=SURF)
fig.text(0.062, 0.966, "The bubble lands whole, and divides in two", fontsize=21, color=INK, fontweight='bold')
fig.text(0.062, 0.941, "Our round bubble let go at rest above the modular floor, in GPT-6.2 Astra's funnel made wide, with our whole U. Shown: how hard the field is swinging.", fontsize=11.3, color=INK2)
fig.text(0.062, 0.922, "The grey is under the floor. Left corner: the square one (i). Right corner: the 60° one, the slowest water. Sealed 89f038b before any of it ran.", fontsize=11.3, color=INK2)
gs = fig.add_gridspec(3, 6, hspace=0.42, wspace=0.07, left=0.062, right=0.975, top=0.848, bottom=0.06, height_ratios=[1, 1, 0.95])

d = np.load(HERE / 'runs' / 'L128_frames.npz')
caps = {330: "falling", 450: "touches the floor", 500: "flat against it", 600: "two", 800: "running apart", 1000: "one is in the corner"}
for k, (t, cap) in enumerate(caps.items()):
    a = fig.add_subplot(gs[0, k]); frame(a, d, t, 128, cap)
    if k == 0: a.text(0, 1.25, "A floor 64 wide", transform=a.transAxes, fontsize=13.5, color=INK, fontweight='bold', va='bottom')
d = np.load(HERE / 'runs' / 'L64_fine_frames.npz')
caps = {205: "touches the floor", 265: "spreads along it", 330: "comes apart", 600: "one in each corner", 1000: "a fine ripple tears both", 2000: "fine sound fills the room"}
for k, (t, cap) in enumerate(caps.items()):
    a = fig.add_subplot(gs[1, k]); frame(a, d, t, 64, cap)
    if k == 0: a.text(0, 1.25, "A floor 32 wide (the finer grid)", transform=a.transAxes, fontsize=13.5, color=INK, fontweight='bold', va='bottom')

c = fig.add_subplot(gs[2, :]); c.set_facecolor(SURF); c.grid(axis='y', color=GRID, lw=0.8); c.set_axisbelow(True)
for s in ("top", "right", "left"): c.spines[s].set_visible(False)
c.spines["bottom"].set_color(RULE); c.tick_params(which="both", colors=INK2, length=0, labelsize=10)
t = d['t']; E0 = d['E12'][0]; k = int(round(12 / (t[1] - t[0]))); box = np.ones(k) / k
sm = lambda v: np.convolve(v / E0, box, mode='same')
o = np.load(HERE / 'runs' / 'L64_sponge_frames.npz')
m = (t > 8) & (t < t[-1] - 8); g = m & (t > 200.5)
c.plot(t[m], sm(d['Etot'])[m], color=GREY, lw=2.0, label="the whole room")
c.plot(o['t'][m], sm(o['Etot'])[m], color=GREY, lw=2.0, ls=(0, (4, 3)), label="the whole room, top open")
c.plot(t[g], sm(d['in_left'])[g], color=BLUE, lw=2.0, label="near the left corner")
c.plot(t[g], sm(d['in_right'])[g], color=ORANGE, lw=2.0, label="near the right corner")
c.plot(t[g], sm(d['in_between'])[g], color=TEAL, lw=2.0, label="on the floor between")
e = lambda key, src=d: float(sm(src[key])[m][-1])
c.text(2712, e('Etot'), f"{100 * e('Etot'):.0f}%  whole room", color=INK2, fontsize=9.8, va='center')
c.text(2712, e('Etot', o), f"{100 * e('Etot', o):.0f}%  top open", color=INK2, fontsize=9.8, va='center')
c.text(2712, e('in_right') + 0.022, f"{100 * e('in_right'):.0f}%  right", color=INK2, fontsize=9.8, va='center')
c.text(2712, e('in_left') - 0.012, f"{100 * e('in_left'):.0f}%  left", color=INK2, fontsize=9.8, va='center')
c.text(2712, e('in_between') - 0.02, f"{100 * e('in_between'):.0f}%  between", color=INK2, fontsize=9.8, va='center')
c.axvline(200.5, color=RULE, lw=1.0); c.text(208, 1.075, "lands at 200", color=INK2, fontsize=9.8, va='center')
c.annotate("", xy=(900, 0.66), xytext=(400, 0.66), arrowprops=dict(arrowstyle='<->', color=INK2, lw=0.9)); c.text(650, 0.70, "two lumps hold 94% between them", color=INK2, fontsize=9.8, ha='center')
c.text(1010, 0.30, "both tear", color=INK2, fontsize=9.8, ha='right')
c.set_xlim(0, 3050); c.set_ylim(0, 1.13); c.set_yticks([0, 0.25, 0.5, 0.75, 1.0]); c.set_yticklabels(['0', '25%', '50%', '75%', '100%']); c.set_xticks(range(0, 2701, 300))
c.set_xlabel("time since it was let go", color=INK2, fontsize=10.5); c.set_ylabel("share of the bubble's energy", color=INK2, fontsize=10.5)
c.legend(loc='center', bbox_to_anchor=(0.715, 0.50), frameon=False, fontsize=9.6, labelcolor=INK2, ncol=2, columnspacing=1.6)
c.text(0, 1.115, "Where the energy is, in the room with the floor 32 wide", transform=c.transAxes, fontsize=13.5, color=INK, fontweight='bold', va='bottom')
c.text(0, 1.035, "Nothing leaves while it divides. The two lumps hold for about 500, then tear. With the top shut to sound that varies across, most of it stays in the room.", transform=c.transAxes, fontsize=10.2, color=INK2, va='bottom')
fig.savefig(HERE / 'fall.png', facecolor=SURF)
