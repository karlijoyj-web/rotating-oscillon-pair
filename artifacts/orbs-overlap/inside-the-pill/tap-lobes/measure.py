"""Measure the lobes the external reviewer model spotted at times 20 through 39 of the center-tap film."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
START, STOP = 20., 39.
RADIUS = 4.


def measure(grid):
    with np.load(PARENT / f"pulse-{grid}-80000.npz") as record:
        t = record["t"]
        ring = int(np.flatnonzero(record["radii"] == RADIUS).item())
        all_radii = record["full"]
        center = all_radii[:, np.flatnonzero(record["radii"] == 0).item(), 0]
        full, half, empty = all_radii[:, ring], record["half"][:, ring], record["empty"][:, ring]
    with np.load(PARENT / f"structure-{grid}-80000.npz") as structure:
        bar_degrees = np.interp(t, structure["t"],
                                np.rad2deg(np.unwrap(np.angle(structure["moment"]))) / 2)
    center_period = json.loads((PARENT / f"results-{grid}.json").read_text())["clock"]["period"]
    selected = (t >= START) & (t <= STOP)
    n = full.shape[1]
    across = n // 2
    separation = 360. / n
    contrast = full - full.mean(axis=1, keepdims=True)

    # Choose one fixed receiver using only the first center beat. Find the crests
    # on its trace before looking for their directions around the full ring.
    first = selected & (t < START + center_period)
    mike = int(np.argmax(np.sum(contrast[first, :across]**2, axis=0)))
    peaks = find_peaks(contrast[:, mike], height=0)[0]
    peaks = peaks[selected[peaks]]
    crests = []
    for step in peaks:
        near = int(np.argmax(full[step, :across]))
        far = int(np.argmax(full[step, across:])) + across
        crests.append(dict(time=float(t[step]), receiver_indices=[near, far],
                           lobe_degrees=near*separation, bar_degrees=float(bar_degrees[step]),
                           values=full[step, [near, far]].tolist(), center_value=float(center[step])))

    def angular_power(fields):
        spectrum = np.fft.rfft(fields[selected], axis=1) / n
        power = np.mean(abs(spectrum)**2, axis=0)
        power[1:-1] *= 2  # Include the negative frequencies of the real angular trace.
        return power

    power = angular_power(full)
    empty_power = angular_power(empty)
    sampled = full[selected]
    stats = dict(
        receiver_count=n, time_samples=int(selected.sum()), angle_spacing_degrees=separation,
        reference_pair_degrees=[mike*separation, (mike+across)*separation],
        center_period=center_period, crests=crests,
        bar_change_between_first_last_crest_degrees=crests[-1]["bar_degrees"]-crests[0]["bar_degrees"],
        twofold_fraction_of_nonuniform_power=float(power[2]/power[1:].sum()),
        nonuniform_fraction_of_all_power=float(power[1:].sum()/power.sum()),
        empty_to_occupied_twofold_rms=float(np.sqrt(empty_power[2]/power[2])),
        relative_rms_difference_at_opposite_points=float(
            np.linalg.norm(sampled - np.roll(sampled, across, axis=1))/np.linalg.norm(sampled)),
        relative_rms_change_at_half_tap=float(np.linalg.norm(half[selected]-sampled)/np.linalg.norm(sampled)),
    )
    fixed_traces = np.column_stack((full[:, mike], full[:, mike+across], center))
    return stats, (t[selected], fixed_traces[selected])


def figure(stats, traces):
    with np.load(PARENT / "tap-frames-f-80000.npz") as movie:
        times, x, y, frames = (movie[key] for key in ("t", "x", "y", "delta"))
    crests = stats["crests"]
    # Keep only measured crests that also have an actual movie frame.
    on_film = [p for p in crests if np.any(np.isclose(times, p["time"], rtol=0, atol=1e-8))]
    midpoint = (on_film[0]["time"] + on_film[-1]["time"]) / 2
    chosen = [on_film[0], min(on_film, key=lambda p: abs(p["time"]-midpoint)), on_film[-1]]
    indices = [int(np.argmin(abs(times-p["time"]))) for p in chosen]
    ix, iy = np.flatnonzero(abs(x) < 6.8), np.flatnonzero(abs(y) < 6.8)
    maps = frames[np.ix_(indices, iy, ix)]
    dx, dy = x[1]-x[0], y[1]-y[0]
    bounds = [x[ix[0]]-dx/2, x[ix[-1]]+dx/2, y[iy[0]]-dy/2, y[iy[-1]]+dy/2]
    limit = float(np.abs(maps).max())
    norm = AsinhNorm(linear_width=.003, vmin=-limit, vmax=limit)
    bg, ink, muted = "#111321", "#f6eff0", "#c5c5d8"
    gold, blue, pink = "#ffd387", "#a3e1ee", "#ffa6bb"
    cmap = LinearSegmentedColormap.from_list("tap", ["#e597a2", "#814862", bg, "#427997", "#b9edee"])
    plt.rcParams.update({"font.family": "Avenir Next", "text.color": ink, "axes.labelcolor": muted,
                         "xtick.color": muted, "ytick.color": muted, "axes.edgecolor": "#515467",
                         "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(11.2, 8.1), facecolor=bg)
    fig.text(.062, .942, "The two lobes crest together", fontsize=28, fontweight="bold")
    fig.text(.063, .898, "A close-up of the first receiver ring after the tap at 80,000.",
             fontsize=14, color=muted)
    handles = [Line2D([], [], color=ink, marker="o", mfc="none", ms=8, ls="none"),
               Line2D([], [], color=gold, ls="--", lw=1.6)]
    fig.legend(handles, ["Strongest positive response on each half of the ring", "Long axis of the untouched bar"],
               loc="center left", bbox_to_anchor=(.057, .85), frameon=False, ncol=2,
               columnspacing=2.2, handlelength=2.4, fontsize=11)
    for i, (crest, field) in enumerate(zip(chosen, maps)):
        ax = fig.add_axes([.062+i*.302, .434, .272, .376])
        ax.imshow(field, origin="lower", cmap=cmap, norm=norm, extent=bounds, interpolation="bilinear")
        ax.add_patch(Circle((0, 0), RADIUS, fill=False, ls=(0, (1.5, 3)), lw=1.15, ec="#bac1ce"))
        bar = np.deg2rad(crest["bar_degrees"])
        ends = np.array([-6., 6.])
        ax.plot(ends*np.cos(bar), ends*np.sin(bar), color=gold, ls=(0, (4, 3)), lw=1.6)
        angles = np.deg2rad(np.array(crest["receiver_indices"])*stats["angle_spacing_degrees"])
        ax.scatter(RADIUS*np.cos(angles), RADIUS*np.sin(angles), marker="o", facecolors="none",
                   edgecolors=ink, linewidths=2.0, s=110, zorder=3)
        ax.text(.043, .951, f"t + {crest['time']:.1f}", transform=ax.transAxes, va="top", fontsize=13,
                fontweight="bold", bbox=dict(facecolor=bg, alpha=.82, linewidth=0, pad=2.5))
        ax.set(xlim=(-6.6, 6.6), ylim=(-6.6, 6.6), xticks=[], yticks=[])
        for spine in ax.spines.values():
            spine.set_visible(False)
        fig.text(.198+i*.302, .407, f"Lobes  {crest['lobe_degrees']:.0f}°     Bar  {crest['bar_degrees']:.0f}°",
                 ha="center", color=muted, fontsize=11)

    ax = fig.add_axes([.108, .132, .83, .182], facecolor=bg)
    t, signals = traces
    ax.axhline(0, color="#44465a", lw=.9)
    for crest in chosen:
        ax.axvline(crest["time"], color="#565468", ls=(0, (2, 4)), lw=.85)
    ax.plot(t, signals[:, 0], color=blue, lw=2.5, label="One side")
    ax.plot(t[::2], signals[::2, 1], ls="none", marker="o", ms=3.8, mec=pink, mfc=bg,
            label="Opposite side")
    ax.plot(t, signals[:, 2], ls=(0, (4, 3)), lw=1.5, color="#c4acd8", label="Center")
    ax.set(xlim=(START, STOP), xticks=[20, 23, 26, 29, 32, 35, 38], xlabel="Time since the tap",
           ylabel="Signed tap response")
    ax.set_title("The tap at three fixed points", loc="left", fontsize=14,
                 fontweight="bold", pad=12)
    ax.legend(loc="lower right", bbox_to_anchor=(1, 1.026), frameon=False, ncol=3, borderaxespad=0,
              fontsize=10, handlelength=1.6)
    ax.tick_params(labelsize=9)
    fig.text(.063, .038, "Original film grid  ·  Radius 4  ·  Blue is positive and pink is negative in all three frames.",
             fontsize=10, color=muted)
    fig.savefig(HERE / "two-sides.png", dpi=150, facecolor=bg)
    plt.close(fig)


if __name__ == "__main__":
    measurements = {"time_interval": [START, STOP], "radius": RADIUS, "angle_zero": "right, counterclockwise positive",
                    "tap": "Signed response to opposite compact center impulses divided by twice their amplitude.",
                    "crest_selection": "Ring mean removed. Fixed receiver chosen by greatest mean-square contrast in the first center beat. All its positive local maxima in the interval are used.",
                    "direction": "Independently find the greatest signed response on each half-ring at each crest.",
                    "bar": "Half the unwrapped argument of the untouched energy quadrupole integrated to radius 16.",
                    "controls": "The half tap and empty room use the same receivers, interval and normalization.",
                    "grid_comparison": "The bar angle and fast core phase at the tap differ between the two checkpoints."}
    film_stats, film_traces = measure("f")
    measurements["grid_0.1333"] = film_stats
    measurements["grid_0.10"] = measure("h")[0]
    (HERE / "results.json").write_text(json.dumps(measurements, indent=2) + "\n")
    figure(film_stats, film_traces)
