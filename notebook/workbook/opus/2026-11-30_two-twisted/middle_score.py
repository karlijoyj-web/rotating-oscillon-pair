"""Open the pill: read the field kept by middle_watch.py and score MIDDLE_CALL.md.

Written after the seal (ada9504b). It reads one mark's hum file: 320 time units of the field in
the middle 24 x 24 (every other cell, every 0.5) and on three rings.

    python3 middle_score.py            # the 80,000 mark, scored
    python3 middle_score.py 1000       # any other mark, measured the same way, not scored

Words used here:
  hum      the fast swing of the water, pitch about 1.68
  swing    the largest |q| a place reaches during the 320 units
  lead     how far ahead a place's hum is of the centre's, in radians
  turning  the rate the pill's long axis goes round (negative is clockwise)

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.signal.windows import tukey

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RUN = HERE / "middle" / "g123-b11.89-f-middle-t80000"
WALL = HERE.parent / "2026-11-29_sieve-nests" / "wall"
GAP = 1.8                       # open water carries only pitches above this (sqrt 3.24)
SEED_PITCH = 1.6845
FOLDS = (2, 4, 6, 8, 10, 12)


def band(sig, step, lo=1.2, hi=2.4):
    """The hum as a turning arrow: keep pitches lo..hi, positive side only. Time is axis 0."""
    n = sig.shape[0]
    taper = tukey(n, 0.2).reshape((n,) + (1,) * (sig.ndim - 1))
    spec = np.fft.fft(sig * taper, axis=0)
    w = 2 * np.pi * np.fft.fftfreq(n, d=step)
    keep = ((w >= lo) & (w <= hi)).reshape(taper.shape)
    return 2 * np.fft.ifft(spec * keep, axis=0)


def long_axis(weight, x, y):
    X, Y = np.meshgrid(x, y)
    s = weight.sum()
    xx, yy, xy = (weight * X * X).sum() / s, (weight * Y * Y).sum() / s, (weight * X * Y).sum() / s
    angle = 0.5 * np.arctan2(2 * xy, xx - yy)
    spread = np.sqrt(((xx - yy) / 2) ** 2 + xy ** 2)
    return angle, np.sqrt((xx + yy) / 2 + spread), np.sqrt(max((xx + yy) / 2 - spread, 0))


def peak(power, w):
    """Refine a spectrum's highest bin with a parabola through its neighbours."""
    i = int(np.argmax(power))
    if 0 < i < len(power) - 1:
        a, b, c = np.log(power[i - 1:i + 2] + 1e-300)
        shift = 0.5 * (a - c) / (a - 2 * b + c)
    else:
        shift = 0.0
    return w[i] + shift * (w[1] - w[0]), float(power[max(i - 3, 0):i + 4].sum())


def seed_swing():
    sys.path.insert(0, str(WALL))
    import throw
    _, radius, Q, _ = throw.breath_table()
    return float(np.abs(Q[:, 0]).max()), float(radius[0])


def measure(mark):
    d = np.load(RUN / f"hum-{mark}.npz")
    t, mid, rings = d["t"], d["mid"].astype(float), d["rings"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    step = float(t[1] - t[0])
    n = len(t)
    core = slice(n // 8, n - n // 8)            # away from the taper's ends
    ic = (int(np.abs(y).argmin()), int(np.abs(x).argmin()))
    out = {"mark": int(mark), "units_listened": float(t[-1] - t[0] + step), "centre_cell": [float(x[ic[1]]), float(y[ic[0]])]}

    # swing: the largest |q| each place reaches
    swing = np.abs(mid).max(axis=0)
    full_q = d["cut_q"]
    out["swing_centre"] = float(swing[ic])
    out["swing_largest"] = float(swing.max())
    iy, ix = np.unravel_index(swing.argmax(), swing.shape)
    out["swing_largest_at_radius"] = float(np.hypot(x[ix], y[iy]))
    out["centre_over_largest"] = out["swing_centre"] / out["swing_largest"]
    out["sharp_cut_largest_abs_q"] = float(np.abs(full_q).max())

    # the hum as arrows; pitch at the centre from the slope of its phase
    z = band(mid, step)
    zc = z[:, ic[0], ic[1]]
    phase = np.unwrap(np.angle(zc))
    out["pitch_centre"] = float(np.polyfit(t[core], phase[core], 1)[0])

    # turning: the long axis of the hum's strength, followed through the stretch
    strength = np.abs(z) ** 2
    idx = np.arange(n)[core][::8]
    axes = np.array([long_axis(np.where(strength[i] > 0.25 * strength[i].max(), strength[i], 0), x, y) for i in idx])
    angle = np.unwrap(2 * axes[:, 0]) / 2
    out["turning"] = float(np.polyfit(t[idx], angle, 1)[0])
    out["lap"] = float(2 * np.pi / abs(out["turning"]))
    out["long_over_short"] = float(np.median(axes[:, 1] / axes[:, 2]))
    out["half_length_rms"] = float(np.median(axes[:, 1]))
    out["half_width_rms"] = float(np.median(axes[:, 2]))

    # pitch elsewhere: 3 out along the long axis and 3 out across it, in the turning frame it
    # smears into side lines, so take the strongest line at fixed places instead
    w = 2 * np.pi * np.fft.fftfreq(n, d=step)
    pos = (w > 1.2) & (w < 2.4)
    taper = tukey(n, 0.2)
    lines = {}
    for name, (px, py) in {"centre": (0, 0), "3 right": (3, 0), "3 up": (0, 3), "5 right": (5, 0)}.items():
        j, i = int(np.abs(y - py).argmin()), int(np.abs(x - px).argmin())
        lines[name] = peak(np.abs(np.fft.fft(mid[:, j, i] * taper))[pos] ** 2, w[pos])[0]
    out["strongest_line"] = lines

    # one moment, mid-stretch: strength and lead
    i0 = n // 2
    Z = z[i0] * np.conj(zc[i0]) / abs(zc[i0])
    A = np.abs(Z)
    lead = np.angle(Z)
    inside = A > 0.5 * A.max()
    out["moment"] = float(t[i0])
    out["lead_peak_to_peak_inside_half"] = float(lead[inside].max() - lead[inside].min())
    bar = long_axis(np.where(inside, A ** 2, 0), x, y)[0]
    out["long_axis_degrees_at_moment"] = float(np.degrees(bar))
    theta = np.linspace(0, 2 * np.pi, 360, endpoint=False)
    rounds = {}
    for radius in (1.0, 2.0, 3.0):
        f = RegularGridInterpolator((y, x), Z)
        ring = f(np.stack([radius * np.sin(theta), radius * np.cos(theta)], axis=1))
        ph = np.angle(ring)
        wind = float(np.angle(ring[np.r_[1:360, 0]] * np.conj(ring)).sum() / (2 * np.pi))
        coef = np.array([np.mean(ph * np.exp(-1j * m * theta)) for m in range(7)])
        size = np.r_[abs(coef[0]), 2 * np.abs(coef[1:])]
        most = (-np.angle(coef[2]) / 2) % np.pi
        off = (most - bar) % np.pi
        rounds[str(radius)] = {
            "winding": round(wind, 3),
            "fold_sizes_0_to_6": [float(v) for v in size],
            "largest_fold": int(1 + np.argmax(size[1:])),
            "twofold_peak_to_peak": float(2 * size[2]),
            "leaf_off_long_axis_degrees": float(np.degrees(min(off, np.pi - off))),
            "leaf_ahead_is_clockwise_of_axis": bool(off > np.pi / 2),
            "strength_low_over_high": float(np.abs(ring).min() / np.abs(ring).max()),
        }
    out["round_the_centre"] = rounds

    # rings: each fold's pitch, which way it goes round, and how strong
    angle_n = rings.shape[2]
    fold = np.fft.fft(rings, axis=2) / angle_n           # [time, ring, m]
    radii = [float(r) for r in d["ring_radius"]]
    ring_out = {}
    for m in FOLDS:
        a = fold[:, :, m] * taper[:, None]
        spec = np.abs(np.fft.fft(a, axis=0)) ** 2
        rows = {}
        for k, r in enumerate(radii):
            best = None
            for side, sel in (("clockwise", (w > 1.5) & (w < 2.4)), ("anticlockwise", (w < -1.5) & (w > -2.4))):
                order = np.argsort(w[sel])
                pitch, power = peak(spec[sel, k][order], w[sel][order])
                if best is None or power > best["power"]:
                    best = {"side": side, "pitch": abs(float(pitch)), "power": power}
            k_out = np.sqrt(max(best["pitch"] ** 2 - GAP ** 2, 0.0))
            best["can_leave"] = bool(best["pitch"] > GAP)
            best["spin_flux_estimate"] = float(m * k_out * best["power"] * r)
            rows[str(r)] = best
        ring_out[str(m)] = rows
    out["rings"] = ring_out
    total = {str(r): sum(ring_out[str(m)][str(r)]["spin_flux_estimate"] for m in FOLDS) for r in radii}
    out["spin_share_by_fold"] = {str(r): {str(m): (ring_out[str(m)][str(r)]["spin_flux_estimate"] / total[str(r)] if total[str(r)] else 0.0)
                                          for m in FOLDS} for r in radii}
    return out


def score(o):
    seed, at = seed_swing()
    o["seed_swing_centre"], o["seed_table_first_radius"] = seed, at
    hum, turn = o["pitch_centre"], abs(o["turning"])
    r2 = o["round_the_centre"]["2.0"]
    six, four = o["rings"]["6"], o["rings"]["4"]
    share40 = o["spin_share_by_fold"]["40.0"]
    strongest = max(share40, key=share40.get)
    calls = {
        "C1 the middle is full": (o["centre_over_largest"] >= 0.97, f"centre swing {o['swing_centre']:.3f} is {100 * o['centre_over_largest']:.1f}% of the largest, {o['swing_largest']:.3f} at radius {o['swing_largest_at_radius']:.2f}"),
        "C2 no fuller than one bubble": (abs(o["swing_centre"] / seed - 1) <= 0.05, f"centre swing {o['swing_centre']:.3f} against the seed's {seed:.3f}: {100 * (o['swing_centre'] / seed - 1):+.1f}%"),
        "C3 it hums lower": (1.672 <= hum <= 1.681, f"pitch at the centre {hum:.4f} (called 1.672 to 1.681; seed {SEED_PITCH})"),
        "C4 nearly in step, four leaves": (
            0.1 <= o["lead_peak_to_peak_inside_half"] <= 1.0 and r2["largest_fold"] == 2 and abs(r2["winding"]) < 0.5
            and 25 <= r2["leaf_off_long_axis_degrees"] <= 65,
            f"lead {o['lead_peak_to_peak_inside_half']:.3f} rad peak to peak inside half strength; at radius 2 the largest fold is {r2['largest_fold']}, winding {r2['winding']}, leaves {r2['leaf_off_long_axis_degrees']:.0f} degrees off the long axis"),
        "C5a sixfold is the strongest that leaves": (strongest == "6", "spin shares at radius 40: " + ", ".join(f"{m}-fold {100 * v:.1f}%" for m, v in share40.items())),
        "C5b sixfold pitch is hum + 6 x turning": (abs(six["40.0"]["pitch"] - (hum + 6 * turn)) <= 0.01, f"sixfold pitch at radius 40 is {six['40.0']['pitch']:.4f}; hum + 6 x turning is {hum + 6 * turn:.4f}"),
        "C5c the fourfold door is shut": (
            four["32.0"]["power"] / four["24.0"]["power"] < 1 / 3 and six["32.0"]["power"] / six["24.0"]["power"] > 1 / 2,
            f"from radius 24 to 32 the fourfold keeps {100 * four['32.0']['power'] / four['24.0']['power']:.1f}% of its power (pitch {four['24.0']['pitch']:.4f}) and the sixfold keeps {100 * six['32.0']['power'] / six['24.0']['power']:.1f}%"),
    }
    o["calls"] = {k: {"held": bool(v[0]), "reading": v[1]} for k, v in calls.items()}
    return o


def main():
    mark = int(sys.argv[1]) if len(sys.argv) > 1 else 80000
    o = measure(mark)
    if mark == 80000:
        o = score(o)
    (HERE / ("middle_score.json" if mark == 80000 else f"middle_measure_{mark}.json")).write_text(json.dumps(o, indent=1) + "\n")
    print(f"mark {mark}: pitch at the centre {o['pitch_centre']:.4f}, lap {o['lap']:.1f} ({'clockwise' if o['turning'] < 0 else 'anticlockwise'}), long/short {o['long_over_short']:.3f}")
    print(f"  swing: centre {o['swing_centre']:.3f}, largest {o['swing_largest']:.3f} at radius {o['swing_largest_at_radius']:.2f}")
    print(f"  lead inside half strength: {o['lead_peak_to_peak_inside_half']:.3f} rad peak to peak; strongest lines {o['strongest_line']}")
    for r, v in o["round_the_centre"].items():
        print(f"  round radius {r}: largest fold {v['largest_fold']}, twofold {v['twofold_peak_to_peak']:.3f} rad p-p, winding {v['winding']}, leaves {v['leaf_off_long_axis_degrees']:.0f} deg off axis, strength low/high {v['strength_low_over_high']:.3f}")
    for m in FOLDS:
        row = o["rings"][str(m)]
        print(f"  {m:2d}-fold: " + "   ".join(f"r{r}: {v['pitch']:.4f} {v['side'][:5]} power {v['power']:.3e}" for r, v in row.items()))
    print("  spin shares at 40:", {m: round(100 * v, 1) for m, v in o["spin_share_by_fold"]["40.0"].items()})
    for k, v in o.get("calls", {}).items():
        print(("  HELD   " if v["held"] else "  MISSED ") + k + ": " + v["reading"])


if __name__ == "__main__":
    main()
