"""Score the long watch against LONG_CALL.md. Reads whatever is in long/ (a finished file, else its checkpoint).

    python3 long_score.py

Same rulers as this morning's inspiral.py: the turning axis from the energy quadrupole inside 16, the distance
between the centres of the two halves, everything averaged over one lap (68 samples, 272 time units).

Claude Fable 5.2, Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
import through_time as T  # noqa: E402

HERE = Path(__file__).resolve().parent
LONG = HERE / "long"
GPT_RUN = T.RUN                      # his saved h run to 2,400
LAP = 68


def find(grid, scale):
    """The file that has watched longest for this grid and room, finished or checkpointed."""
    def reach(p):
        with np.load(p) as d:
            return float(d["t"][-1])
    files = [p for p in LONG.glob(f"g123-b11.89-{grid}-t*-s{scale}*.npz") if ".writing" not in p.name]
    if not files:
        return None, False
    best = max(files, key=reach)
    return best, ".partial" not in best.name


def read(path):
    with np.load(path) as d:
        t = d["t"].astype(float)
        x, y = d["x"].astype(float), d["y"].astype(float)
        xi, yi = np.abs(x) <= 24, np.abs(y) <= 24          # the rulers only look inside 16
        maps = d["maps"][:, yi][:, :, xi]
        spin = np.abs(d["angular"]) / np.abs(d["angular"][0])
        energy, angular = d["energy"].astype(float), d["angular"].astype(float)
    x, y = x[xi], y[yi]
    X, Y = np.meshgrid(x, y)
    ins = (X ** 2 + Y ** 2) < 256
    n = len(t)
    theta_q = np.zeros(n, complex)
    held, rc = np.zeros(n), np.zeros(n)
    z2 = ((X + 1j * Y) ** 2) * ins
    es = []
    for k in range(n):
        e = (maps[k].astype(np.float32) / 65535.0) ** 2
        theta_q[k] = (e * z2).sum()
        held[k] = (e * ins).sum()
        es.append(e)
    theta = np.unwrap(np.angle(theta_q)) / 2.0
    for k in range(n):
        proj = X * np.cos(theta[k]) + Y * np.sin(theta[k])
        m = es[k] * ins * (proj > 0)
        M = m.sum()
        rc[k] = np.hypot((m * X).sum() / M, (m * Y).sum() / M) if M > 0 else np.nan
    sm = lambda a: np.convolve(a, np.ones(LAP) / LAP, mode="valid")
    tm = sm(t)
    period = 2 * np.pi / np.abs(np.gradient(sm(theta), tm))
    return dict(t=tm, spin=100 * sm(spin), held=100 * sm(held), apart=2 * sm(rc), period=period,
                turns=float((theta[-1] - theta[0]) / (2 * np.pi)), t_end=float(t[-1]),
                raw_t=t, raw_energy=energy, raw_angular=angular, raw_held=held, raw_apart=2 * rc)


def at(r, when, key):
    return float(np.interp(when, r["t"], r[key]))


def fate(r):
    """Two, one or gone, read at the end of the run from the lap average."""
    a, h = float(r["apart"][-1]), float(r["held"][-1])
    if h < 50 or a > 20:
        return "flew apart"
    if a < 5:
        return "one"
    return "two"


def main():
    out = {}
    runs = {}
    for key, (grid, scale) in {"h": ("h", 1), "f": ("f", 1), "f2": ("f", 2)}.items():
        path, done = find(grid, scale)
        if path is None:
            continue
        r = read(path)
        runs[key] = r
        last = r["t"][-1]
        row = dict(file=path.name, finished=done, watched_to=r["t_end"], turns=r["turns"], fate=fate(r),
                   end=dict(t=float(last), apart=float(r["apart"][-1]), period=float(r["period"][-1]),
                            spin=float(r["spin"][-1]), held=float(r["held"][-1])),
                   table={str(w): {k: at(r, w, k) for k in ("apart", "period", "spin", "held")}
                          for w in (2266, 4000, 6000, 8000, 10000, 15000, 19800, 30000, 40000, 50000, 60000, 70000, 79800) if w <= last},
                   least_apart=float(np.nanmin(r["raw_apart"][100:])), most_apart=float(np.nanmax(r["raw_apart"][100:])),
                   least_held=float(100 * r["raw_held"][100:].min()))
        if last >= 6000:
            w = r["t"] >= 6000
            row["apart_change_since_6000"] = float(r["apart"][-1] - at(r, 6000, "apart"))
            row["apart_least_since_6000"] = float(r["apart"][w].min())
            row["apart_most_since_6000"] = float(r["apart"][w].max())
            row["spin_span_since_6000"] = float(r["spin"][w].max() - r["spin"][w].min())
        w = r["t"] >= last - 2000
        row["period_last_2000"] = float(r["period"][w].mean())
        row["first_time_apart_under"] = {}
        for level in (8, 7, 6, 5):                      # the lap average first under each distance, after the catch
            k = np.where((r["apart"] < level) & (r["t"] > 440))[0]
            row["first_time_apart_under"][str(level)] = float(r["t"][k[0]]) if len(k) else None
        out[key] = row
    if "h" in runs:                                   # control: my h run must be GPT-6.2 Astra's h run for its first 2,400
        with np.load(GPT_RUN) as d:
            e0, a0 = d["energy"].astype(float), d["angular"].astype(float)
        r = runs["h"]
        n = len(e0)
        out["control_same_as_gpts_first_2400"] = dict(
            worst_energy_difference=float(np.max(np.abs(r["raw_energy"][:n] - e0))),
            worst_spin_difference=float(np.max(np.abs(r["raw_angular"][:n] - a0))))
    if "h" in out and "f" in out:
        tt = min(out["h"]["end"]["t"], out["f"]["end"]["t"])
        out["grids"] = dict(compared_at=tt, same_fate=out["h"]["fate"] == out["f"]["fate"],
                            apart_h=at(runs["h"], tt, "apart"), apart_f=at(runs["f"], tt, "apart"),
                            period_h=at(runs["h"], tt, "period"), period_f=at(runs["f"], tt, "period"))
    (HERE / "long_score.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
