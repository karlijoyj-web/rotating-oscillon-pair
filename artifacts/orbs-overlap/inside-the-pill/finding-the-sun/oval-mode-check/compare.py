"""Compare the clocks and radial profiles of the matched oval releases."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

from rings import HERE, SUN, track_path
sys.path.insert(0, str(SUN / "clock-and-capture"))
from measure import carrier_average

KINDS = ("rotating", "standing", "half", "quarter")
CARRIER_PERIOD = 2*np.pi/1.677


def clock(grid, kind):
    with np.load(track_path(grid, kind)) as saved:
        rows = saved["rows"]
    t, averaged = carrier_average(rows[:,0], rows[:,3:6], CARRIER_PERIOD)
    q = (averaged[:,0] + 1j*averaged[:,1]) / averaged[:,2]
    i = np.flatnonzero(np.signbit(q.real[1:]) != np.signbit(q.real[:-1]))
    crossings = t[i] - q.real[i] * np.diff(t)[i] / np.diff(q.real)[i]
    windows = {}
    for first, last in ((0,6000), (200,5800), (200,2000), (4000,5800)):
        inside = (t >= first) & (t <= last)
        events = crossings[(crossings >= first) & (crossings <= last)]
        interval = np.polyfit(np.arange(len(events)), events, 1)[0]
        row = dict(switch_median=float(np.median(np.diff(events))),
                   switch_fit=float(interval), crossings=len(events))
        if kind == "rotating":
            rate = np.polyfit(t[inside], np.unwrap(np.angle(q[inside])), 1)[0]
            row["unwrapped_turn"] = float(4*np.pi/abs(rate))
        windows[f"{first}-{last}"] = row
    return windows


def radial_fit(grid, kind, first, last, omega):
    with np.load(HERE / "rings" / f"{grid}-{kind}.npz") as saved:
        t, signals = carrier_average(saved["time"], saved["rings"], CARRIER_PERIOD)
        radius, area = saved["radii"], saved["area"]
    take = (t >= first) & (t <= last)
    t, z = t[take], signals[take]
    centred = t - t.mean()
    model = np.column_stack((np.ones(len(t)), centred, np.cos(omega*centred), np.sin(omega*centred)))
    coef = np.linalg.lstsq(model, z, rcond=None)[0]
    detrended = z - model[:,:2] @ np.linalg.lstsq(model[:,:2], z, rcond=None)[0]
    residual = z - model @ coef
    quality = 1 - np.sum(abs(residual)**2 * area) / np.sum(abs(detrended)**2 * area)
    # Coefficient of exp(-i omega t), the direction of the rotating reference.
    profile = (coef[2] + 1j*coef[3])/2
    norm = np.sqrt(np.sum(area*abs(profile)**2))
    return radius, area, profile/norm, float(quality)


def compare():
    answer = {}
    for grid in ("f", "h"):
        clocks = {kind: clock(grid,kind) for kind in KINDS}
        profiles = {}
        for first, last in ((200,600),(600,1000)):
            sample = {}
            for kind in KINDS:
                window = clocks[kind]["200-5800"]
                omega = (4*np.pi/window["unwrapped_turn"] if kind == "rotating"
                         else np.pi/window["switch_fit"])
                radius, area, profile, quality = radial_fit(grid, kind, first, last, omega)
                if kind == "rotating":
                    reference = profile
                dot = np.vdot(reference, area*profile)
                overlap = float(np.clip(abs(dot), 0, 1))
                aligned = profile * np.exp(-1j*np.angle(dot))
                sample[kind] = dict(overlap=overlap,
                                    residual_after_rescaling=float(np.sqrt(1-overlap**2)),
                                    harmonic_fit_fraction=quality,
                                    profile_abs=abs(aligned).tolist(),
                                    profile_phase_aligned_real=aligned.real.tolist(),
                                    profile_phase_aligned_imag=aligned.imag.tolist(),
                                    peak_radius=float(radius[np.argmax(abs(profile))]))
            profiles[f"{first}-{last}"] = sample
        answer[grid] = dict(radii=radius.tolist(), clocks=clocks, radial_windows=profiles)
    return answer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE / "comparison.json")
    args = parser.parse_args()
    args.out.write_text(json.dumps(compare(),indent=2,allow_nan=False) + "\n")
