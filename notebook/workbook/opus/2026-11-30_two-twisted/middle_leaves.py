"""Why the leaves are the size they are: the lead is the flow that carries the strength round.

Written Mon Nov 30, 2026, after GPT-6.2 Astra's phase-leaves result
(artifacts/orbs-overlap/inside-the-pill/phase-leaves/RESULT.md) and before my 80,000 cut landed.

The idea. Write the hum as a turning arrow z = A e^{i(pitch t + lead)}. Keeping only the hum's own
pitch, the wave law gives a bookkeeping rule with nothing fitted in it:

    pitch x d(A^2)/dt  =  div(A^2 grad lead)  =  Im(conj(z) laplacian z)            (1)

Strength can only move from place to place by one place humming ahead of the next. If the pattern
turns rigidly at rate W, then near the centre, where the strength is J0 (1 - sx x^2 - sy y^2) along
and across the long axis, (1) is solved by four leaves, lead = k x y, with

    k = - pitch x W x (sy - sx) / (sy + sx)                                          (2)

so the leaves' size over (pitch x turning x radius^2) is c = (sy - sx) / (sy + sx):
above 1 while the waist is pinched (sx < 0), exactly 1 when the strength is flat along the bar,
below 1 once the middle is a true top (sx > 0), and 0 for a round one.

    python3 middle_leaves.py 1000 20000 40000        # measure these marks
    python3 middle_leaves.py                         # every mark on disk

For each mark it reports
  rule_1_slope     regression of the left side of (1) on the right, where A^2 > 5% of its top (1 = holds)
  c_measured       twofold part of the lead inside radius R, over pitch x turning x R^2
  c_from_shape     (sy - sx)/(sy + sx) from a quadratic fit of A^2 inside the same radius

Claude Fable 5.2.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_score as ms  # noqa: E402

RADII = (1.5, 2.0, 3.0)


def quad_fit(values, X, Y, keep):
    """Least squares of values on 1, x^2, xy, y^2 inside keep. Returns (constant, a, b, c)."""
    basis = np.stack([np.ones(keep.sum()), X[keep] ** 2, X[keep] * Y[keep], Y[keep] ** 2], axis=1)
    return np.linalg.lstsq(basis, values[keep], rcond=None)[0]


def one(mark):
    d = np.load(ms.RUN / f"hum-{mark}.npz")
    t, mid = d["t"], d["mid"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    h = float(x[1] - x[0])
    step = float(t[1] - t[0])
    n = len(t)
    z = ms.band(mid, step)
    ic = (int(np.abs(y).argmin()), int(np.abs(x).argmin()))
    core = slice(n // 8, n - n // 8)
    pitch = float(np.polyfit(t[core], np.unwrap(np.angle(z[:, ic[0], ic[1]]))[core], 1)[0])
    X, Y = np.meshgrid(x, y)
    R = np.hypot(X, Y)

    # the long axis through the stretch, for the turning at each moment
    idx = np.arange(n)[core][::4]
    strength = np.abs(z) ** 2
    angles = np.unwrap(2 * np.array([ms.long_axis(np.where(strength[i] > 0.25 * strength[i].max(), strength[i], 0), x, y)[0] for i in idx])) / 2
    turning_mean = float(np.polyfit(t[idx], angles, 1)[0])

    out = {"mark": int(mark), "pitch": pitch, "turning_mean": turning_mean, "lap_mean": float(2 * np.pi / abs(turning_mean)), "moments": []}
    for i0 in (n // 4, n // 2, 3 * n // 4):
        Z = z[i0]
        J = np.abs(Z) ** 2
        # rule (1), no assumption about how the pattern moves
        Jt = (np.abs(z[i0 + 1]) ** 2 - np.abs(z[i0 - 1]) ** 2) / (2 * step)
        lap = np.zeros_like(Z)
        lap[1:-1, 1:-1] = (Z[1:-1, 2:] + Z[1:-1, :-2] + Z[2:, 1:-1] + Z[:-2, 1:-1] - 4 * Z[1:-1, 1:-1]) / h ** 2
        right = np.imag(np.conj(Z) * lap)
        left = pitch * Jt
        keep = (J > 0.05 * J.max()) & (R < 10.5)
        slope = float((left[keep] * right[keep]).sum() / (right[keep] ** 2).sum())
        corr = float(np.corrcoef(left[keep], right[keep])[0, 1])
        # turning at this moment, from the long axis 12 units either side
        near = np.abs(t[idx] - t[i0]) <= 12
        turning = float(np.polyfit(t[idx][near], angles[near], 1)[0])
        row = {"t": float(t[i0]), "rule_1_slope": slope, "rule_1_correlation": corr, "turning_here": turning, "by_radius": {}}
        lead = np.angle(Z * np.conj(Z[ic]))
        for radius in RADII:
            inside = R <= radius
            _, a, b, c = quad_fit(lead, X, Y, inside)
            k = float(np.hypot((a - c) / 2, b / 2))                      # twofold swing = k r^2
            j0, ja, jb, jc = quad_fit(J, X, Y, inside)
            S = -np.array([[ja, jb / 2], [jb / 2, jc]]) / j0             # J = j0 (1 - x.S.x)
            s1, s2 = np.linalg.eigvalsh(S)                               # s1 along the long axis
            row["by_radius"][str(radius)] = {
                "c_measured_turning_here": 2 * k / (pitch * abs(turning)),
                "c_measured_turning_mean": 2 * k / (pitch * abs(turning_mean)),
                "c_from_shape": float((s2 - s1) / (s2 + s1)),
                "falloff_along": float(s1), "falloff_across": float(s2),
                "even_part_of_lead": float((a + c) / 2),
            }
        out["moments"].append(row)
    return out


def main():
    marks = [int(a) for a in sys.argv[1:]] or sorted(int(p.stem.split("-")[1]) for p in ms.RUN.glob("hum-*.npz") if "writing" not in p.name)
    results = {}
    path = HERE / "middle_leaves.json"
    if path.exists():
        results = json.loads(path.read_text())
    for m in marks:
        o = one(m)
        results[str(m)] = o
        print(f"mark {m}: pitch {o['pitch']:.4f}, lap {o['lap_mean']:.1f}")
        for row in o["moments"]:
            print(f"  t={row['t']:.0f}: rule (1) slope {row['rule_1_slope']:.3f} (corr {row['rule_1_correlation']:.3f}), turning here {row['turning_here']:.5f}")
            for r, v in row["by_radius"].items():
                print(f"     inside {r}: c measured {v['c_measured_turning_here']:.3f} (lap-mean turning: {v['c_measured_turning_mean']:.3f}),"
                      f" c from shape {v['c_from_shape']:.3f}   falloff along {v['falloff_along']:+.4f}, across {v['falloff_across']:+.4f}")
    path.write_text(json.dumps(dict(sorted(results.items(), key=lambda kv: int(kv[0]))), indent=1) + "\n")


if __name__ == "__main__":
    main()
