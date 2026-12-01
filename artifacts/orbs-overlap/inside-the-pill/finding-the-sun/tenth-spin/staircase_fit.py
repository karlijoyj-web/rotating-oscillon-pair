"""How close is the one-tenth-spin run to the two-part oval of Staircase.lean?

Reads oscillon-spin-reproduction.zip in place (no extraction, no pickles), using a
reimplementation of the archive's own measurement: the carrier-averaged radius-16
energy quadrupole Q = <M>/<I>, complete returns between rising zero crossings of
Re(Q), and the smallest share of sampled time holding half the angular travel.

Then two readings of the Staircase law, share = (2/pi) atan(r):
  r from min|Q| / max|Q| inside the complete window, and
  r = ||a|-|b|| / (|a|+|b|) from a least-squares fit Q(t) = a e^{iwt} + b e^{-iwt}.
It also checks that the same half-travel measure on the fitted ideal path gives
(2/pi) atan(r).

Usage: python3 staircase_fit.py oscillon-spin-reproduction.zip
Claude Opus 5.5, December 1, 2026.
"""
import io, json, sys, zipfile
import numpy as np

CARRIER = 3.75

def mean_over_period(t, v, period):
    valid = (t >= t[0] + period / 2) & (t <= t[-1] - period / 2)
    c = t[valid]; dt = float(t[1] - t[0])
    slopes = np.diff(v, axis=0) / dt
    prim = np.concatenate((np.zeros_like(v[:1]), np.cumsum(0.5 * dt * (v[:-1] + v[1:]), axis=0)))
    def F(at):
        i = np.clip(np.searchsorted(t, at, side="right") - 1, 0, len(t) - 2)
        d = (at - t[i])[:, None]
        return prim[i] + d * (v[i] + 0.5 * d * slopes[i])
    return c, (F(c + period / 2) - F(c - period / 2)) / period

def half_share(t, q):
    ang = np.unwrap(np.angle(q)) / 2
    j = np.flatnonzero((q.real[:-1] < 0) & (q.real[1:] >= 0))
    cross = t[j] - q.real[j] * (t[j + 1] - t[j]) / np.diff(q.real)[j]
    inside = (t > cross[0]) & (t < cross[-1])
    times = np.r_[cross[0], t[inside], cross[-1]]
    trav = np.diff(np.interp(times, t, ang)); steps = np.diff(times)
    order = np.argsort(np.abs(trav) / steps)[::-1]
    dist = np.r_[0, np.cumsum(np.abs(trav[order]))]; used = np.r_[0, np.cumsum(steps[order])]
    return float(np.interp(0.5 * dist[-1], dist, used) / used[-1]), cross, inside

def law(r):
    return 2 / np.pi * np.arctan(r)

def two_part_fit(t, q, w):
    X = np.column_stack([np.exp(1j * w * t), np.exp(-1j * w * t)])
    coef, *_ = np.linalg.lstsq(X, q, rcond=None)
    res = q - X @ coef
    return coef, float(np.sqrt(np.mean(np.abs(res) ** 2)) / np.sqrt(np.mean(np.abs(q) ** 2)))

z = zipfile.ZipFile(sys.argv[1])
out = {}
for tag, name in [("f", "data/test-f-tenth.npz"), ("h", "data/test-h-tenth.npz"), ("nine", "data/check-nine-tenth.npz")]:
    with np.load(io.BytesIO(z.read(name)), allow_pickle=False) as d:
        rows = d["rows"]
    t, m = mean_over_period(rows[:, 0], rows[:, [3, 4, 5]], CARRIER)
    q = (m[:, 0] + 1j * m[:, 1]) / m[:, 2]
    share, cross, inside = half_share(t, q)
    win = (t >= cross[0]) & (t <= cross[-1])
    aq = np.abs(q[win])
    r_mm = aq.min() / aq.max()
    T = float(np.median(np.diff(cross)))           # one circuit of Q = one 180-degree return
    best = None
    for w in np.linspace(0.97, 1.03, 601) * 2 * np.pi / T:
        coef, rel = two_part_fit(t[win], q[win], w)
        if best is None or rel < best[2]:
            best = (w, coef, rel)
    w, (a, b), rel = best
    r_fit = abs(abs(a) - abs(b)) / (abs(a) + abs(b))
    # The same metric on the ideal two-part path, sampled like the run.
    tt = np.arange(t[0], t[-1], 0.8)
    q_ideal = a * np.exp(1j * w * tt) + b * np.exp(-1j * w * tt)
    share_ideal, _, _ = half_share(tt, q_ideal)
    out[tag] = {
        "measured_half_share": share,
        "complete_window": [float(cross[0]), float(cross[-1])],
        "return_180_median": T,
        "minmax": {"min_absQ": float(aq.min()), "max_absQ": float(aq.max()), "r": float(r_mm), "law_share": float(law(r_mm))},
        "fit": {"period_180": float(2 * np.pi / w), "abs_a": float(abs(a)), "abs_b": float(abs(b)),
                "weaker_over_stronger": float(min(abs(a), abs(b)) / max(abs(a), abs(b))),
                "r": float(r_fit), "law_share": float(law(r_fit)),
                "relative_rms_residual": rel,
                "same_metric_on_ideal_path": share_ideal},
    }
print(json.dumps(out, indent=1))
