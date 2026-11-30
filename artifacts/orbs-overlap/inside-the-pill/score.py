"""Score the signed center, native twofold shape and late outward radiation."""
import argparse
import json
from zipfile import ZipFile

import numpy as np
from numpy.lib import format as npformat
from scipy.optimize import minimize_scalar

from replay import HERE

LONG = HERE.parents[2] / "notebook/workbook/opus/2026-11-30_two-twisted/long"


def upward(time, q):
    i = np.flatnonzero((q[:-1] < 0) & (q[1:] >= 0))
    return time[i] - q[i]*np.diff(time)[i]/(q[i+1]-q[i])


def central_clock(grid):
    with np.load(HERE / f"clocks-{grid}.npz") as d:
        t, radii, qp = d["t"], d["radii"], d["qp"].astype(float)
    q, p = qp[..., 0], qp[..., 1]
    crossings = upward(t, q[:, 0, 0])
    periods = np.diff(crossings)
    period = float((crossings[-1]-crossings[0])/len(periods))
    omega = 2*np.pi/period
    z = q - 1j*p/omega
    increments = np.angle(np.roll(z, -1, axis=2)*z.conj())
    winds = np.rint(increments.sum(axis=2)/(2*np.pi)).astype(int)
    lag = np.angle(z*z[:, 0:1, 0:1].conj())
    rings = {}
    for i, r in enumerate(radii):
        rings[f"{r:g}"] = {
            "winding_min_max": [int(winds[:, i].min()), int(winds[:, i].max())],
            "minimum_phase_space_radius": float(np.abs(z[:, i]).min()),
            "maximum_neighbor_phase_step_degrees": float(np.rad2deg(abs(increments[:, i]).max())),
            "largest_phase_offset_from_center_degrees": float(np.rad2deg(abs(lag[:, i]).max())),
        }
    return {"start": float(t[0]), "stop": float(t[-1]), "samples": len(t),
            "complete_cycles_between_upcrossings": len(periods), "period": period, "omega": omega,
            "period_min_max": [float(periods.min()), float(periods.max())],
            "center_q_min_max": [float(q[:,0,0].min()), float(q[:,0,0].max())], "rings": rings}


def cycle_means(t, value, crossings):
    means = []
    for a, b in zip(crossings[:-1], crossings[1:]):
        left, right = np.searchsorted(t, [a, b], side="right")
        def at(k, point):
            k = int(k)
            return value[k-1] + (value[k]-value[k-1])*(point-t[k-1])/(t[k]-t[k-1])
        values = np.concatenate([[at(left, a)], value[left:right], [at(right, b)]])
        means.append(np.trapezoid(values, np.r_[a,t[left:right],b], axis=0)/(b-a))
    return np.asarray(means)


def axis_degrees(values, ref):
    return -.5*np.rad2deg(np.angle(values*values[..., ref:ref+1].conj()))


def structure(grid, age):
    with np.load(HERE / f"structure-{grid}-{age}.npz") as d:
        t, r, coeff, moment = d["t"], d["radii"], d["coeff"], d["moment"]
        e, j, disks, area = d["energy"], d["angular"], d["disks"], d["disk_area"]
        center, ci, controls = d["center"], d["control_i"], d["controls"]
    rotation = np.unwrap(np.angle(moment))/2
    rate = float(np.polyfit(t, rotation, 1)[0])
    bar = moment/np.abs(moment)
    co = coeff[:,:,2]*bar[:,None]
    ref = int(np.flatnonzero(r == 4)[0])
    inner = (r >= .5) & (r <= 4)
    bounds = upward(t, center[:,0])
    cycles = cycle_means(t, co, bounds)
    angles = axis_degrees(cycles, ref)
    contrast = 2*np.abs(cycles)/cycle_means(t, coeff[:,:,0].real, bounds)
    mean_angles = axis_degrees(co.mean(axis=0), ref)
    mean_contrast = 2*np.abs(co.mean(axis=0))/coeff[:,:,0].real.mean(axis=0)
    # Each control uses the same native frame for its original and its warp.
    baseline = coeff[ci,:,2]
    warped_relative = -.5*np.rad2deg(np.angle(controls[:,1,:,2]*baseline.conj()))
    injected = warped_relative[:,ref]-warped_relative[:,0]
    linear_relative = -.5*np.rad2deg(np.angle(controls[:,0,:,2]*baseline.conj()))
    i16 = int(np.flatnonzero(disks==16)[0])
    per_disk = {}
    for i, radius in enumerate(disks):
        per_disk[f"{radius:g}"] = {
            "fraction_of_energy_inside_16": float(e[:,i].mean()/e[:,i16].mean()),
            "fraction_of_net_spin_inside_16": float(j[:,i].mean()/j[:,i16].mean()),
            "mean_energy_density": float(e[:,i].mean()/area[i]),
        }
    return {
        "age": age, "window_length": float(t[-1]), "measured_laps": float(abs(rotation[-1]-rotation[0])/(2*np.pi)),
        "signed_bar_rate": rate, "lap": float(2*np.pi/abs(rate)), "cycles_in_shape_average": len(cycles),
        "native_radii": r[inner].tolist(), "mean_inner_degrees_from_r4": mean_angles[inner].tolist(),
        "mean_inner_m2_fractional_contrast": mean_contrast[inner].tolist(),
        "least_inner_m2_contrast_across_cycles": float(contrast[:,inner].min()),
        "largest_inner_angle_range_across_a_cycle_deg": float(np.max(np.ptp(angles[:,inner], axis=1))),
        "min_median_max_30_degree_injection_recovered": np.percentile(injected,[0,50,100]).tolist(),
        "largest_linear_cubic_difference_inner_deg": float(abs(linear_relative[:,inner]).max()),
        "disks": per_disk,
    }


def strongest_line(time, a, positive):
    win = np.hanning(len(time))
    pad = 8*(1 << (len(time)-1).bit_length())
    omega = 2*np.pi*np.fft.fftfreq(pad, time[1]-time[0])
    power = abs(np.fft.fft(win*a, n=pad))**2
    use = (omega > .1) if positive else (abs(omega) > .1)
    peak = np.flatnonzero(use)[np.argmax(power[use])]
    seed = omega[peak]
    delta = 2*np.pi/(time[-1]-time[0])
    def cost(f):
        return -abs(np.sum(win*a*np.exp(-1j*f*time)))**2
    result = minimize_scalar(cost, bounds=(seed-delta/2, seed+delta/2), method="bounded",
                             options={"xatol":1e-10})
    return float(result.x)


def outgoing(grid, age, bar_rate):
    with np.load(HERE / f"outgoing-{grid}-{age}.npz") as d:
        t, radial, coeff, direct, center = d["t"], d["radii"], d["coeff"].astype(complex), d["flux"], d["core"]
    hann = np.hanning(len(t))
    w = hann/hann.sum()
    def avg(a):
        return np.tensordot(w, a, axes=(0,0))
    core_omega = strongest_line(t, center, True)
    u, dr, p, da = np.moveaxis(coeff, 2, 0)
    m = np.arange(u.shape[-1])
    gain = 2*np.pi*radial[:,None]*np.where(m==0, 1, 2)
    j = gain*avg((dr*da.conj()).real)
    e = -gain*avg((p*dr.conj()).real)
    power = avg(np.abs(u)**2)
    i24, i32, i40 = [int(np.flatnonzero(radial==n)[0]) for n in (24,32,40)]
    gross = avg(direct)
    modes = {}
    for mode in (2,4,6,8,10,12,14):
        field = u[:,i40,mode]
        peak = strongest_line(t, field, True)
        prediction = core_omega + mode*abs(bar_rate)
        # The nearest spectral neighborhood of the predicted positive line
        # is scored separately from full-band transmission.
        width = .015
        dem = lambda f: np.exp(-1j*f*t)
        line = minimize_scalar(lambda f: -abs(np.dot(w*dem(f),field))**2,
                               bounds=(prediction-width,prediction+width),method="bounded")
        at_line = w*dem(line.x)
        rq = at_line @ u[:,:,mode]
        rq_dr = at_line @ dr[:,:,mode]
        modes[str(mode)] = {
            "strongest_positive_pitch": peak, "largest_field_line_signed": strongest_line(t, field, False),
            "predicted_pitch": float(prediction), "fit_near_prediction": float(line.x),
            "j_percent_at_40": float(100*j[i40,mode]/gross[i40,0]),
            "energy_percent_at_40": float(100*e[i40,mode]/gross[i40,1]),
            "all_power_32_over_24": float(power[i32,mode]/power[i24,mode]),
            "line_power_32_over_24": float(abs(rq[i32]/rq[i24])**2),
            "local_outward_k_at_40": float(-np.imag(rq_dr[i40]/rq[i40])),
        }
    return {"age":age,"duration":float(t[-1]),"core_pitch":core_omega,
            "expected_free_threshold_continuum":1.8,"radius":radial.tolist(),
            "gross_angular_flux":gross[:,0].tolist(),"gross_energy_flux":gross[:,1].tolist(),
            "max_relative_flux_closure":float(max(np.max(abs(j.sum(axis=1)/gross[:,0]-1)),
                                              np.max(abs(e.sum(axis=1)/gross[:,1]-1)))),
            "modes":modes}


def archive(grid, age):
    path = LONG / f"g123-b11.89-{grid}-t80000-s1.npz"
    if not path.exists():
        path = path.with_suffix(".partial.npz")
    with np.load(path) as source, ZipFile(path) as archive, archive.open("maps.npy") as stream:
        tref, energies, spin = source["t"], source["energy"], source["angular"]
        assert npformat.read_magic(stream) == (1,0)
        (_, ny, nx), column_major, dtype = npformat.read_array_header_1_0(stream)
        assert not column_major
        first = stream.tell()
        rows = []
        for t in (1000,2400,10000,20000,40000,60000,70000,age):
            file = HERE / f"map-{grid}-{t}.npz"
            if t > tref[-1] or not file.exists():
                continue
            k = int(np.flatnonzero(tref == t)[0])
            stream.seek(first+k*ny*nx*dtype.itemsize)
            pixels = np.frombuffer(stream.read(ny*nx*dtype.itemsize), dtype=dtype).reshape(ny,nx)
            with np.load(file) as result:
                ours = result["pixels"]
                rows.append({"age":t, "differing_pixels":int(np.sum(ours != pixels)),
                             "max_count_difference":int(np.max(np.abs(ours.astype(int)-pixels))),
                             "absolute_energy_difference":float(abs(result["energy"]-energies[k])),
                             "absolute_spin_difference":float(abs(result["angular"]-spin[k]))})
    return {"source":path.name,"rows":rows,"pixels_per_map":ny*nx}


def main(grid, age):
    shape = structure(grid, age)
    clock = central_clock(grid)
    result = {"grid":grid, "age":age, "clock":clock, "shape":shape,
              "central_beats_per_lap":shape["lap"]/clock["period"],
              "radiation":outgoing(grid, age, shape["signed_bar_rate"]),
              "archive":archive(grid, age),
              "pulse":json.loads((HERE / f"pulse-{grid}-{age}.json").read_text())}
    target = HERE / f"results-{grid}.json"
    target.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(grid, "beats per lap", result["central_beats_per_lap"], "inner angle range",
          shape["largest_inner_angle_range_across_a_cycle_deg"], "archive", result["archive"]["rows"][-1])
    print("sixfold:", result["radiation"]["modes"]["6"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("grid", choices=("f","h"))
    parser.add_argument("--age", type=int, default=80000)
    args = parser.parse_args()
    main(args.grid, args.age)
