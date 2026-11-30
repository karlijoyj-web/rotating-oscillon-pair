"""Score the three sealed calls (CALL.md, 57426ef) on GPT-6.2 Astra's finest-grid orbit. No new run."""
import json
from pathlib import Path
import numpy as np
from through_time import load, axis_angle, RUN

HERE = Path(__file__).resolve().parent
t, x, y, e = load()
theta, inertia, held = axis_angle(t, x, y, e, radius=16.0)

def smooth(a, n=10):
    k = np.ones(n) / n
    return np.convolve(a, k, mode="same")

th_s, I_s = smooth(theta), smooth(inertia)
omega = np.abs(np.gradient(th_s, t))
win = (t >= 300) & (t <= 2360)
om, I = omega[win], I_s[win]
sweep = I * om
cv = lambda a: float(np.std(a) / np.mean(a))
target = 11.89 * 0.123 / 2
out = dict(
    window=[300, 2360], maps=int(win.sum()),
    omega_mean=float(om.mean()), omega_spread=cv(om),
    inertia_mean=float(I.mean()), inertia_spread=cv(I),
    sweep_mean=float(sweep.mean()), sweep_spread=cv(sweep),
    corr_omega_inertia=float(np.corrcoef(om, I)[0, 1]),
    target=target, sweep_over_target=float(sweep.mean() / target),
    period_from_mean_omega=float(2 * np.pi / om.mean()),
    held_inside_16=[float(held[win].min()), float(held[win].max())],
    turns_300_2360=float(abs(theta[win][-1] - theta[win][0]) / (2 * np.pi)),
)
out["signal"] = out["omega_spread"] >= 0.02
out["K1_skater"] = bool(out["corr_omega_inertia"] < -0.5)
out["K2_equal_areas"] = bool(out["sweep_spread"] < 0.5 * out["omega_spread"])
out["K3_weight_is_energy"] = bool(abs(out["sweep_over_target"] - 1) <= 0.10)
with np.load(RUN) as d:
    out["gpt_angular_first_last"] = [float(d["angular"][0]), float(d["angular"][-1])]
    out["gpt_energy_first"] = float(d["energy"][0])
    out["gpt_absorbed_last"] = float(d["absorbed"][-1])
(HERE / "kepler.json").write_text(json.dumps(out, indent=2) + "\n")
np.savez_compressed(HERE / "kepler_series.npz", t=t, theta=theta, inertia=inertia, held=held,
                    omega_s=omega, inertia_s=I_s)
for k, v in out.items():
    print(f"{k:28s} {v}")
