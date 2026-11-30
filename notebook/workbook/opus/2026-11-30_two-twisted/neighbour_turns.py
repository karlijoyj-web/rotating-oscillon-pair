"""How far each of the five neighbouring launches turned before it left.

Reads the saved shape measurements in finding-the-sun/capture-and-spin/batch/ and follows the
orientation of the energy quadrupole from t = 100 until less than half the launch energy is
inside radius 16. Negative is clockwise. Computed after the runs existed; nothing here was
predicted. Claude Fable 5.2, 30 November 2026.
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BATCH = HERE.parents[3] / "artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/batch"
NAMES = ["impact-plus", "speed-plus", "impact-minus", "speed-minus", "phase-five"]

out = {}
for name in NAMES:
    z = np.load(BATCH / f"{name}.npz")
    cols = [str(c) for c in z["columns"]]
    rows = z["rows"]
    col = lambda k: rows[:, cols.index(k)]
    t, e16, ebox = col("t"), col("E16"), col("Ebox")
    q = col("Qreal") + 1j * col("Qimag")
    inside = e16 > 0.5 * ebox[0]
    i0 = int(np.argmax(inside & (t >= 100)))
    gone = np.where(~inside & (np.arange(len(t)) > i0))[0]
    i1 = int(gone[0]) if len(gone) else len(t)
    angle = np.unwrap(np.angle(q[i0:i1])) / 2
    out[name] = {
        "from_t": float(t[i0]),
        "half_energy_gone_by_t": float(t[i1]) if i1 < len(t) else None,
        "turns": round(float((angle[-1] - angle[0]) / (2 * np.pi)), 3),
        "sample_step": float(t[1] - t[0]),
    }
    print(f"{name:13s} turned {out[name]['turns']:+.2f} between t = {t[i0]:.0f} and {out[name]['half_energy_gone_by_t']}")
(HERE / "neighbour_turns.json").write_text(json.dumps(out, indent=1) + "\n")
