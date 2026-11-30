"""Use the two clocks at the center to predict complex transmission between rings."""
import argparse
import json

import numpy as np
from scipy.special import hankel2, h2vp, kv, kvp

from replay import HERE


def external_mode(m, omega, r, time_step=None):
    effective = omega if time_step is None else 2*np.sin(omega*time_step/2)/time_step
    k = np.sqrt(abs(effective**2-3.24))
    if effective > 1.8:
        value = hankel2(m, k*r)
        derivative = k*h2vp(m,k*r)
    else:
        value = kv(m,k*r)
        derivative = k*kvp(m,k*r)
    return value/value[0], derivative/value


def score(grid):
    baseline = json.loads((HERE / f"results-{grid}.json").read_text())
    age = baseline["age"]
    dx = {"f":2/15, "h":.1}[grid]
    with np.load(HERE / f"outgoing-{grid}-{age}.npz") as d:
        t, r, coeff = d["t"], d["radii"], d["coeff"]
    assert r[0] == 24
    hann = np.hanning(len(t))
    hann /= hann.sum()
    modes = {}
    for m in (4,6):
        omega = baseline["radiation"]["core_pitch"] + m*abs(baseline["shape"]["signed_bar_rate"])
        carrier = hann*np.exp(-1j*omega*t)
        u = carrier @ coeff[:,:,0,m]
        dr = carrier @ coeff[:,:,1,m]
        measured, gradient = u/u[0], dr/u
        model, slope = external_mode(m,omega,r)
        refined, _ = external_mode(m,omega,r,dx/4)
        power_err = np.abs(measured/model)**2-1
        phase_err = np.rad2deg(np.angle(measured/model))
        corrected_err = np.abs(measured/refined)**2-1
        checked = (r>24) & (r<=(36 if m==4 else 40))
        tolerance, angle_tolerance = (.15,8.) if m==4 else (.03,4.)
        modes[str(m)] = {
            "omega_from_center":omega,"r":r.tolist(),"power":(np.abs(measured)**2).tolist(),
            "predicted_power":(np.abs(model)**2).tolist(),
            "relative_power_error":power_err.tolist(),"phase_error_degrees":phase_err.tolist(),
            "phase_measured_degrees":np.rad2deg(np.unwrap(np.angle(measured))).tolist(),
            "phase_predicted_degrees":np.rad2deg(np.unwrap(np.angle(model))).tolist(),
            "time_corrected_relative_power_error":corrected_err.tolist(),
            "measured_log_amplitude_slope":gradient.real.tolist(),"predicted_log_amplitude_slope":slope.real.tolist(),
            "measured_radial_phase_slope":gradient.imag.tolist(),"predicted_radial_phase_slope":slope.imag.tolist(),
            "scored_radii":r[checked].tolist(),
            "passed_power":(abs(power_err[checked])<tolerance).tolist(),
            "passed_phase":(abs(phase_err[checked])<angle_tolerance).tolist(),
        }
    (HERE/f"cylinder-{grid}.json").write_text(json.dumps(modes,indent=2,allow_nan=False)+"\n")
    for m, data in modes.items():
        print("order",m,"pitch",round(data["omega_from_center"],5))
        for radius,measured,predicted,err,phase in zip(r,data["power"],data["predicted_power"],
                                                        data["relative_power_error"],data["phase_error_degrees"]):
            print(f"{radius:4.0f}  measured {measured:.6f}  predicted {predicted:.6f}  "
                  f"power error {err:+.2%}  phase error {phase:+.2f} deg")


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid", choices=("f","h"))
    score(p.parse_args().grid)
