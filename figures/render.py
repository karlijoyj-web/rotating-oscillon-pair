"""Draw the six numbered figures from packaged measurements. No field evolution is needed."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent if (HERE.parent / "artifacts").is_dir() else HERE.parents[2]
TWISTED = ROOT / "notebook/workbook/opus/2026-11-30_two-twisted"
SUN = ROOT / "artifacts/orbs-overlap/inside-the-pill/finding-the-sun"
SPIN = SUN / "capture-and-spin"
EDGE = SUN / "edge-sun-and-flux"
PAPER, INK, MUTED, RULE = "#fbfaf6", "#182936", "#435866", "#ced5d4"
TEAL, PLUM, RUST, PALE = "#006e67", "#71518e", "#a04426", "#e5efeb"
BLUE = "#31688b"
STEMS = ("01-launch-speed", "02-inspiral", "03-radiation-spectrum", "04-phase-and-momentum",
         "05-angular-momentum", "06-standing-oscillation")


def read(path):
    return json.loads(path.read_text())


def page(n, heading, subheading):
    fig = plt.figure(figsize=(11.4, 6.9), facecolor=PAPER)
    fig.text(.062, .94, f"FIGURE  {n:02d}  /  06", weight="bold", size=10, color=TEAL)
    fig.text(.062, .846, heading, size=29, fontfamily="DejaVu Serif", color=INK)
    fig.text(.064, .788, subheading, size=12, color=MUTED)
    fig.add_artist(Line2D([.063, .95], [.752, .752], transform=fig.transFigure, color=RULE, lw=.9))
    return fig


def axes(fig, rect, xlabel=None, ylabel=None):
    ax = fig.add_axes(rect, facecolor=PAPER)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#9ba9ac")
    ax.grid(axis="y", color=RULE, lw=.65)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=10, width=.65)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=7)
    if ylabel:
        ax.set_ylabel(ylabel, labelpad=7)
    return ax


def footer(fig, first, second):
    fig.add_artist(Line2D([.063, .95], [.124, .124], transform=fig.transFigure, color=RULE, lw=.8))
    fig.text(.063, .081, first, color=INK, size=10.2)
    fig.text(.063, .042, second, color=MUTED, size=9.4)


def launch():
    scores = read(EDGE / "results.json")["edge"]
    cases = {int(k)/100: row for k, row in scores["cases"].items() if int(k) != -100}
    cases[-1], cases[1] = (scores["archived"][f"speed-{sign}"] for sign in ("minus", "plus"))
    escaped = [(dv, abs(row["turns"])) for dv, row in sorted(cases.items()) if not row["capture"]]
    held = [(dv, abs(row["turns"])) for dv, row in sorted(cases.items()) if row["capture"]]
    fig = page(1, "Revolutions before separation",
               "Nine launch speeds at fixed impact parameter b = 11.89 and zero relative oscillation phase.")
    ax = axes(fig, [.099, .255, .565, .36], r"Launch speed change   $100(v/v_0-1)$  (%)",
              r"Clockwise revolutions   $N$")
    ax.set(xlim=(-1.13, 1.13), ylim=(0, 2.93), yticks=[0, 1, 2], xticks=[-1, -.5, -.25, -.1, 0, .1, .25, .5, 1])
    ax.tick_params(axis="x", labelsize=8.8)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}".replace("-", "−")))
    for dv, laps in escaped:
        ax.vlines(dv, 0, laps, color="#cfaa96", lw=1.6)
        ax.plot(dv, laps, "o", color=RUST, ms=7)
        ax.annotate(f"{laps:.2f}", (dv, laps), xytext=(0, 8), textcoords="offset points",
                    ha="center", color=RUST, weight="bold", size=10)
    ax2 = fig.add_axes([.099, .626, .565, .071], facecolor=PALE, sharex=ax)
    ax2.set_ylim(0, 1)
    ax2.tick_params(axis="both", which="both", left=False, bottom=False, labelleft=False, labelbottom=False)
    ax2.spines[:].set_visible(False)
    for dv, _ in held:
        ax2.plot(dv, .5, "^", color=TEAL, ms=8)
    ax2.text(.028, .49, "Still bound at t = 2,400", transform=ax2.transAxes,
             ha="left", va="center", size=10, color=TEAL, weight="bold")
    fig.text(.704, .676, "Two observed captures", color=TEAL, size=15, weight="bold")
    fig.text(.704, .598, "−0.10% speed", size=13.5, weight="bold")
    extension = scores["extension"]
    fig.text(.704, .545, f"{abs(extension['turns']):.2f} turns through t = 5,000", size=11.2)
    fig.text(.704, .501, f"{100*extension['end_energy']:.2f}% of launch energy in r < 16", size=10.5, color=MUTED)
    fig.text(.704, .417, "Baseline speed", size=13.5, weight="bold")
    fig.text(.704, .365, f"{held[1][1]:.2f} turns through t = 2,400", size=11.2)
    fig.text(.704, .320, "The merged remnant was followed", size=10.5, color=MUTED)
    fig.text(.704, .281, "to t = 4,120,000 on the 2/15 grid.", size=10.5, color=MUTED)
    footer(fig, "Circles count turns from t = 100 until the last sample before half the launch energy leaves r < 16.",
           "Triangles mark finite-time captures. The speeds between samples are untested. Survey grid Δx = 0.10, baseline v₀ = 0.123.")
    return fig


def inspiral():
    frames = read(TWISTED / "long_frames.json")
    summary = read(SUN / "measurements.json")
    long_run = read(TWISTED / "long_score.json")["f"]["table"]
    early = read(SPIN / "early-history.json")["f"]["turning"][0]
    late = read(SPIN / "spin-history.json")["f"]["series"]
    fig = page(2, "Two energy maxima merge",
               "Peak separation and quadrupole rotation period from the same baseline launch, grid spacing 2/15.")
    left = axes(fig, [.096, .25, .367, .415], r"Time   $t/10^3$", r"Peak separation   $d_{\rm peak}$")
    right = axes(fig, [.571, .25, .366, .415], r"Time   $t/10^3$", r"Rotation period   $T_{\rm rot}$")
    for ax, title in ((left, "Distance between the maxima"), (right, "Time per revolution")):
        ax.set_title(title, loc="left", fontsize=13, weight="bold", pad=12)
        ax.axvspan(280, 320, color="#e9e2ef", lw=0)
        ax.set(xlim=(-6, 335), xticks=[0, 80, 160, 240, 320])
    left.set(ylim=(-.6, 15.7), yticks=[0, 4, 8, 12])
    left.plot([int(t)/1000 for t in frames], [v["peak_to_peak"] for v in frames.values()],
              "s", ms=6, mfc=PAPER, mec=BLUE, mew=1.4, label="Binned energy maps")
    native = {v["age"]: 2*float(np.hypot(*v["positive_peak_xy"]))
              for group in ("runs-f", "gpu-runs-f") for v in summary["dense"][group]
              if v["age"] <= 240000}
    for v in summary["peak_over_rotation"]:
        if v["grid"] == "f":
            native[v["age"]] = 2*v["maxima_radius_min_median_max"][1]
    times = np.array(sorted(native))
    left.plot(times/1000, [native[t] for t in times], "o", color=TEAL, ms=5.8, label="Native-grid profiles")
    left.legend(loc="upper right", fontsize=9)
    left.annotate("One maximum", (320, 0), (231, 4.4), size=10, color=PLUM,
                  arrowprops={"arrowstyle":"-", "color":PLUM, "lw":.9})
    t = [early["mid"], *[int(k) for k in long_run]]
    periods = [2*np.pi/early["omega"], *[v["period"] for v in long_run.values()]]
    right.plot(np.array(t)/1000, periods, "s-", color=BLUE, mfc=PAPER, ms=4, lw=1.5, label="Early orbit")
    t = np.asarray(late["t"])
    mask = t <= 320000
    right.plot(t[mask]/1000, 2*np.pi/np.asarray(late["omega"])[mask], color=TEAL, lw=2.4,
               label="Continuation")
    right.set(ylim=(197, 286), yticks=[200, 220, 240, 260, 280])
    right.legend(loc="upper right", fontsize=9)
    footer(fig, "At t = 80,000 the peak separation is 4.4 in the binned map and 4.48 in the native profile.",
           "Shading brackets the change from two maxima at 280,000 to one at 320,000. The remnant’s long axis continues to rotate.")
    return fig


def spectrum():
    score = read(TWISTED / "middle_score.json")
    omega, rotation = score["pitch_centre"], abs(score["turning"])
    with np.load(HERE / "data/ring-and-core.npz") as data:
        t, ring = data["time"], data["ring40"].astype(float)
    orders = np.arange(0, 13, 2)
    modes = np.fft.rfft(ring, axis=1)[:, :13] / ring.shape[1]
    hann = np.hanning(len(t))
    padded = 16*len(t)
    frequencies = 2*np.pi*np.fft.fftfreq(padded, t[1]-t[0])
    band = (frequencies >= 1.635) & (frequencies <= 2.055)
    w = frequencies[band]
    transform = np.fft.fft(modes * hann[:, None], n=padded, axis=0)
    power = abs(transform[band])**2
    power /= power[:, 6].max()
    total = power[:, orders].sum(axis=1)

    # Process one pure tone at the independently measured core prediction
    # exactly like the recording. Only its peak height is matched.
    omega4, omega6 = omega + 4*rotation, omega + 6*rotation
    elapsed = t - t[0]
    tone = np.exp(1j * omega6 * elapsed)
    control = abs(np.fft.fft(tone * hann, n=padded)[band])**2
    control /= control.max()
    bin_width = 2*np.pi / (len(t) * (t[1]-t[0]))
    first_sidelobe = (w > max(1.8, omega6 - 3*bin_width)) & (w < omega6 - 2*bin_width)
    bump = np.flatnonzero(first_sidelobe)[total[first_sidelobe].argmax()]
    four_at_line = modes[:, 4] * np.exp(-1j * omega4 * elapsed)
    six_at_line = modes[:, 6] * tone.conjugate()
    line_ratios = [abs(np.dot(window, four_at_line) / np.dot(window, six_at_line))**2
                   for window in (hann, np.blackman(len(t)))]

    fig = page(3, "Rotation sidebands at radius 40",
               "Field power on a 512-point circle over 320 time units beginning at t = 80,000. Both spectra use the n = 6 peak as unity.")
    ax = axes(fig, [.082, .26, .309, .391], r"Angular frequency   $\omega$", "Relative field power")
    ax.set(yscale="log", xlim=(1.635, 2.055), ylim=(1e-5, 2.2),
           xticks=[1.65, 1.75, 1.85, 1.95, 2.05], yticks=[1e-4, 1e-2, 1])
    ax.axvspan(1.635, 1.8, color="#e9e9e4", lw=0)
    for n in orders:
        predicted = omega + n*rotation
        ax.axvline(predicted, color="#7e938e", ls=(0, (2, 3)), lw=.9)
        ax.text(predicted, 1.025, f"{n}", transform=ax.get_xaxis_transform(), ha="center", size=9, color=TEAL)
    fig.text(.082, .700, "Sum of even orders", size=13, weight="bold")
    ax.axvline(1.8, color=RUST, lw=1.2)
    ax.plot(w, total, color=INK, lw=2.0)
    ax.text(1.793, .13, "m = 1.8", ha="right", color=RUST, size=9.5)

    detail = axes(fig, [.463, .26, .235, .391], r"Angular frequency   $\omega$")
    detail.set(yscale="log", xlim=(1.77, 1.82), ylim=(5e-7, 3e-2),
               xticks=[1.77, 1.79, 1.81], yticks=[1e-6, 1e-4, 1e-2])
    fig.text(.463, .700, "Across the mass gap", size=13, weight="bold")
    detail.axvspan(1.77, 1.8, color="#e9e9e4", lw=0)
    detail.axvline(1.8, color=RUST, lw=1.2)
    detail.plot(w, power[:, 4], color=PLUM, lw=2.1, label="Order 4")
    detail.plot(w, power[:, 6], color=TEAL, lw=2.1, label="Order 6")
    use = (w >= 1.77) & (w <= 1.82)
    detail.plot(w[use][::3], control[use][::3], "o", ms=3.5, mfc=PAPER, mec=INK, mew=.85,
                label="Single-tone control")
    detail.legend(loc="upper left", fontsize=8.4, handlelength=1.7, labelspacing=.23)

    shares = score["spin_share_by_fold"]["40.0"]
    axr = axes(fig, [.783, .275, .150, .34], "Flux share (%)")
    ys = np.arange(4)
    selected = [4, 6, 8, 10]
    values = [100*shares[str(n)] for n in selected]
    axr.barh(ys, values, height=.5, color=[MUTED, TEAL, BLUE, MUTED])
    axr.set(yticks=ys, yticklabels=[f"n = {n}" for n in selected], xlim=(0, 116), xticks=[0, 50, 100])
    axr.invert_yaxis()
    axr.grid(False)
    for i, v in enumerate(values):
        axr.text(v+2.5, i, f"{v:.2f}%" if v<1 else f"{v:.1f}%", va="center", size=9.5)
    fig.text(.752, .700, "Outward flux", size=13, weight="bold")
    fig.text(.752, .649, "Angular momentum at r = 40", size=9.7, color=MUTED)
    share6 = power[bump, 6] / total[bump]
    footer(fig, f"At ω ≈ {w[bump]:.3f}, {share6:.0%} of the summed power is order 6. The same bump appears when the Hann window samples a single tone.",
           f"At ω₀ + 4Ω = {omega4:.4f}, the order-4 to order-6 line power ratio is {line_ratios[0]*1e5:.2f} × 10⁻⁵ (Hann) and {line_ratios[1]*1e5:.2f} × 10⁻⁵ (Blackman).")
    return fig


def phase_density():
    with np.load(HERE / "data/ring-and-core.npz") as data:
        x, y, phase, amp = (data[k] for k in ("x", "y", "phase", "amplitude"))
        sx, sy, u, vel = (data[k] for k in ("sharp_x", "sharp_y", "u", "velocity"))
    X, Y = np.meshgrid(sx, sy)
    dy, dx = sy[1]-sy[0], sx[1]-sx[0]
    uy, ux = np.gradient(u, dy, dx)
    density = -vel*(X*uy-Y*ux)
    energy = 0.5*(vel**2+ux**2+uy**2) + 1.62*u**2-.075*u**4+.005*u**6
    r = np.hypot(X, Y)
    e2 = 100*energy[r<2].sum()/energy[r<11.9].sum()
    j2 = 100*density[r<2].sum()/density[r<11.9].sum()
    fig = page(4, "Oscillation phase and angular momentum",
               "Two measurements of the same field state at t = 80,000, in the original x and y coordinates.")
    cmap = LinearSegmentedColormap.from_list("signed", ["#145e83", "#79acbd", "#f9f7ed", "#d69772", "#8b382c"])
    cmap.set_bad("#e6e9e6")
    visible = amp >= 0.25*amp.max()
    phase_map = np.ma.array(np.degrees(phase), mask=~visible)
    for x0, gridx, gridy, field, title, unit, limit in (
        (.075, x, y, phase_map, "Fundamental phase lead", r"$\theta-\theta_{\rm c}$  (degrees)",
         5*np.ceil(np.max(abs(phase_map))/5)),
        (.533, sx, sy, density, "Angular-momentum density", r"$j_z$  (simulation units)",
         np.ceil(np.max(abs(density))*10)/10)):
        ax = fig.add_axes([x0, .265, .315, .385])
        ax.set_title(title, loc="center", weight="bold", size=13, pad=9)
        art = ax.pcolormesh(gridx, gridy, field, cmap=cmap, vmin=-limit, vmax=limit,
                            shading="nearest", rasterized=True)
        ax.contour(x, y, amp, levels=[amp.max()/2], colors=[INK], linewidths=.8)
        ring = plt.Circle((0, 0), 2, ec=INK, fc="none", lw=1, ls=(0, (2, 2)))
        ax.add_patch(ring)
        ax.set(xlim=(-10, 10), ylim=(-10, 10), xticks=[-8, 0, 8], yticks=[-8, 0, 8],
               xlabel="x", ylabel="y", aspect="equal")
        ax.tick_params(length=3)
        cbax = fig.add_axes([x0+.305, .302, .014, .30])
        cb = fig.colorbar(art, cax=cbax, ticks=[-limit, 0, limit])
        cb.ax.set_title(unit.split("  ")[0], fontsize=11, pad=10)
        cb.ax.tick_params(labelsize=9)
        fig.text(x0+.157, .177, unit, ha="center", size=10.5, color=MUTED)
    footer(fig, f"Inside r = 2, the field holds {e2:.1f}% of the energy and {j2:.2f}% of the signed angular momentum inside r = 11.9 at this instant.",
           "The dotted circle marks r = 2. The solid contour marks half the peak oscillation amplitude. Gray masks phase below a quarter of peak amplitude.")
    return fig


def momentum():
    records, early = read(SPIN / "spin-history.json"), read(SPIN / "early-history.json")
    fig = page(5, "Angular momentum through the n = 4 crossing",
               "Angular momentum inside r = 16 as the fourth sideband passes the propagation threshold of each grid.")
    ax = axes(fig, [.10, .251, .45, .415], r"Simulation time   $t$", r"$|J_{16}(t)|\,/\,|J_{\rm launch}|$")
    zoom = axes(fig, [.683, .251, .255, .415], r"$(t-t_\times)/10^3$", r"$|J_{16}(t)|\,/\,|J_{16}(t_\times)|$")
    ax.set(xscale="log", yscale="log", xlim=(800, 5.2e6), ylim=(.0075, 1.17),
           xticks=[1e3, 1e4, 1e5, 1e6, 4e6], xticklabels=["1k", "10k", "100k", "1M", "4M"],
           yticks=[.01, .03, .1, .3, 1], yticklabels=["0.01", "0.03", "0.1", "0.3", "1"])
    for grid, color, style, label, marker in (("f", TEAL, "-", "Δx = 2/15", "o"), ("h", PLUM, "--", "Δx = 0.10", "s")):
        entry = records[grid]
        t, J = (np.array(entry["series"][k]) for k in ("t", "L"))
        launch_J = abs(entry["launch_spin"])
        ax.plot(t, J/launch_J, style, lw=2.4, color=color, label=label)
        obs = early[grid]["spin"]
        ax.plot([pt["t"] for pt in obs], [pt["L16"]/launch_J for pt in obs],
                marker, ms=4.5, mfc=PAPER, mec=color)
        cross = entry["crossing"]
        ax.plot(cross["estimate"], cross["spin_fraction"], marker, ms=8, mfc=PAPER, mec=color, mew=1.6, zorder=4)
        fit = entry["subfits"][-1]
        lo, hi = fit["bounds"]
        ft = np.geomspace(lo, hi, 100)
        fitted = np.exp(fit["power_logL_at_start"])*(ft/lo)**(-fit["power"])/launch_J
        ax.plot(ft, fitted, ":", color=RUST, lw=2.6, label="Power-law fits" if grid=="f" else None)
        dt = (t-cross["estimate"])/1000
        z = abs(dt) < 34
        zoom.plot(dt[z], J[z]/np.interp(cross["estimate"], t, J), style, color=color, lw=2)
    ax.legend(loc="upper right", fontsize=9)
    zoom.axvline(0, color=MUTED, lw=.9, ls=":")
    zoom.plot(0, 1, "o", ms=5, mfc=PAPER, mec=INK)
    zoom.set(xlim=(-30, 30), ylim=(.981, 1.019), xticks=[-30, 0, 30], yticks=[.985, 1, 1.015])
    zoom.set_title("Aligned at each crossing", fontsize=13, weight="bold", pad=12)
    ef, eh = (records[g]["subfits"][-1]["power"] for g in ("f","h"))
    cf, ch = (records[g]["crossing"]["estimate"] for g in ("f","h"))
    footer(fig, f"Fits over 400,000 ≤ t ≤ 1,600,000 give |J₁₆| ∝ t⁻ᵖ with p = {ef:.3f} (2/15) and {eh:.3f} (0.10).",
           f"Open crossing markers are at t = {cf:,.0f} and {ch:,.0f}. Both cores retain about 99.9% of their crossing angular momentum ten turns later.")
    return fig


def standing():
    scores = read(EDGE / "results.json")["sun"]
    fig = page(6, "A standing quadrupole on a round core",
               "Three zero-angular-momentum releases from the t = 1,200,000 remnant, evolved on the 0.10 grid.")
    ax = axes(fig, [.10, .25, .55, .418], r"Time since release   $\tau$",
              "Signed excess RMS width  (%)")
    paths = [(SUN/"boundary-and-oval/oval-h-standing.npz", "Full oval", PLUM, "-"),
             (EDGE/"sun-h-half.npz", "Half oval", TEAL, "-"),
             (EDGE/"sun-h-azimuthal.npz", "Round core", "#384955", "--")]
    for path, label, color, ls in paths:
        with np.load(path) as z:
            t, _, _, re, _, inertia, _ = z["rows"].T
        q = re/inertia
        excess = np.sign(q)*(np.sqrt((1+abs(q))/(1-abs(q)))-1)
        late = t>=5700
        ax.plot(t[late], 100*excess[late], ls, lw=1.8, color=color, label=label)
    ax.set(xlim=(5700,6000), ylim=(-24,25), yticks=[-20,-10,0,10,20], xticks=[5700,5800,5900,6000])
    ax.legend(loc="upper left", ncol=3, fontsize=9, bbox_to_anchor=(0,1.13), columnspacing=1)
    h = scores["h"]
    fig.text(.704, .667, "Time between axis swaps", weight="bold", size=14)
    fig.text(.704, .596, f"{h['full']['median_switch_spacing']:.2f}    Full oval", color=PLUM, size=13)
    fig.text(.704, .541, f"{h['half']['median_switch_spacing']:.2f}    Half oval", color=TEAL, size=13)
    fig.text(.704, .469, "Quarter-turn of rotating control", size=10.8, color=MUTED)
    fig.text(.704, .418, f"{h['turning_quarter_period']:.2f} time units", size=13, weight="bold")
    fig.text(.704, .327, "Round core energy retained", size=10.8, color=MUTED)
    fig.text(.704, .271, f"{100*scores['azimuthal_h']['final_mean_energy_retained']:.2f}%", size=16, weight="bold")
    footer(fig, "Positive values mean x is wider, negative values mean y is wider. The plot shows the final 300 of 6,000 time units.",
           "The round core uses a 1,024-direction angular average. Energy retention compares mean energy inside r = 16 over the last 1,000 with its initial value.")
    return fig


def draw(out):
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11, "text.color":INK,
                         "axes.labelcolor":INK, "axes.titlecolor":INK, "legend.frameon":False,
                         "pdf.fonttype":42, "mathtext.fontset":"dejavusans", "axes.unicode_minus":True})
    meta = {"Title":"Rotating oscillon pair | Six measured figures", "CreationDate":None, "ModDate":None}
    with PdfPages(out/"oscillon-figures.pdf", metadata=meta) as pdf:
        for stem, function in zip(STEMS, (launch, inspiral, spectrum, phase_density, momentum, standing)):
            fig = function()
            fig.savefig(out/f"{stem}.png", dpi=175, metadata={"Software":"Matplotlib"})
            pdf.savefig(fig, dpi=200)
            plt.close(fig)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    draw(cli.parse_args().out)
