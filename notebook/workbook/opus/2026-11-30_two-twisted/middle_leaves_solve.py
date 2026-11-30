"""Draw the leaves from the strength alone: solve rule (1) of middle_leaves.py for a rigid turning.

Given only how hard each place hums at one moment (J = A^2), the pitch and the turning W, solve

    div(J grad lead) = - pitch x W x dJ/dtheta

for the lead on the kept 24 x 24 square, and compare it with the lead actually measured.
Nothing is fitted. A floor of 1e-4 of the top is added to J so the faint corners don't make the
problem singular, the lead is pinned to 0 at the centre, and the square's edge lets nothing through.

    python3 middle_leaves_solve.py 1000 20000 40000

Claude Fable 5.2, Mon Nov 30, 2026.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import middle_score as ms  # noqa: E402
import middle_leaves as ml  # noqa: E402


def solve(J, x, y, pitch, turning):
    ny, nx = J.shape
    h = float(x[1] - x[0])
    X, Y = np.meshgrid(x, y)
    Jy, Jx = np.gradient(J, h, h)
    rhs = -pitch * turning * (X * Jy - Y * Jx)
    Jf = J + 1e-4 * J.max()
    index = np.arange(ny * nx).reshape(ny, nx)
    A = lil_matrix((ny * nx, ny * nx))
    b = rhs.ravel().copy()
    for j in range(ny):
        for i in range(nx):
            k = index[j, i]
            for dj, di in ((0, 1), (0, -1), (1, 0), (-1, 0)):
                jj, ii = j + dj, i + di
                if 0 <= jj < ny and 0 <= ii < nx:
                    w = 0.5 * (Jf[j, i] + Jf[jj, ii]) / h ** 2
                    A[k, index[jj, ii]] += w
                    A[k, k] -= w
    jc, ic = int(np.abs(y).argmin()), int(np.abs(x).argmin())
    k0 = index[jc, ic]
    A[k0, :] = 0
    A[k0, k0] = 1
    b[k0] = 0
    return spsolve(A.tocsr(), b).reshape(ny, nx)


def one(mark):
    d = np.load(ms.RUN / f"hum-{mark}.npz")
    t, mid = d["t"], d["mid"].astype(float)
    x, y = d["x_thin"], d["y_thin"]
    step = float(t[1] - t[0])
    n = len(t)
    z = ms.band(mid, step)
    ic = (int(np.abs(y).argmin()), int(np.abs(x).argmin()))
    core = slice(n // 8, n - n // 8)
    pitch = float(np.polyfit(t[core], np.unwrap(np.angle(z[:, ic[0], ic[1]]))[core], 1)[0])
    idx = np.arange(n)[core][::4]
    strength = np.abs(z) ** 2
    angles = np.unwrap(2 * np.array([ms.long_axis(np.where(strength[i] > 0.25 * strength[i].max(), strength[i], 0), x, y)[0] for i in idx])) / 2
    X, Y = np.meshgrid(x, y)
    R = np.hypot(X, Y)
    rows = []
    for i0 in (n // 4, n // 2, 3 * n // 4):
        near = np.abs(t[idx] - t[i0]) <= 12
        turning = float(np.polyfit(t[idx][near], angles[near], 1)[0])
        Z = z[i0]
        J = np.abs(Z) ** 2
        measured = np.angle(Z * np.conj(Z[ic]))
        drawn = solve(J, x, y, pitch, turning)
        row = {"t": float(t[i0]), "turning_here": turning}
        for radius in (2.0, 3.0):
            inside = R <= radius
            cs = []
            for field in (measured, drawn):
                _, a, b, c = ml.quad_fit(field, X, Y, inside)
                cs.append(2 * float(np.hypot((a - c) / 2, b / 2)) / (pitch * abs(turning)))
            row[f"c_measured_inside_{radius}"], row[f"c_drawn_inside_{radius}"] = cs
        bright = J > 0.25 * J.max()
        row["map_slope_where_over_quarter"] = float((measured[bright] * drawn[bright]).sum() / (drawn[bright] ** 2).sum())
        row["map_correlation_where_over_quarter"] = float(np.corrcoef(measured[bright], drawn[bright])[0, 1])
        row["worst_miss_rad_where_over_quarter"] = float(np.abs(measured[bright] - drawn[bright]).max())
        row["lead_span_rad_where_over_quarter"] = float(measured[bright].max() - measured[bright].min())
        rows.append(row)
    return {"mark": int(mark), "pitch": pitch, "moments": rows}


def main():
    marks = [int(a) for a in sys.argv[1:]]
    path = HERE / "middle_leaves_solve.json"
    results = json.loads(path.read_text()) if path.exists() else {}
    for m in marks:
        o = one(m)
        results[str(m)] = o
        for r in o["moments"]:
            print(f"mark {m} t={r['t']:.0f}: inside 2: measured {r['c_measured_inside_2.0']:.3f}, drawn from the strength {r['c_drawn_inside_2.0']:.3f}   "
                  f"inside 3: {r['c_measured_inside_3.0']:.3f} / {r['c_drawn_inside_3.0']:.3f}   whole map: slope {r['map_slope_where_over_quarter']:.3f}, "
                  f"corr {r['map_correlation_where_over_quarter']:.4f}, worst miss {r['worst_miss_rad_where_over_quarter']:.3f} of {r['lead_span_rad_where_over_quarter']:.2f} rad")
    path.write_text(json.dumps(dict(sorted(results.items(), key=lambda kv: int(kv[0]))), indent=1) + "\n")


if __name__ == "__main__":
    main()
