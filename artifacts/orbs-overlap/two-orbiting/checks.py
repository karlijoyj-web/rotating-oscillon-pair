"""Mirroring, finite-time rotation, numerical agreement and the scored calls."""
import hashlib
import json

import numpy as np

from collide import HERE
from dense import unpack
from measure import chunks


def shape_history(data, radius=14):
    x, y = data["x"], data["y"]
    inner_x, inner_y = abs(x) <= radius, abs(y) <= radius
    xshort, yshort = np.meshgrid(x[inner_x],y[inner_y])
    z = xshort + 1j*yshort
    disk = abs(z) <= radius
    local = (data["maps"][:,inner_y][:,:,inner_x][:,disk]/65535.)**2
    q = (local @ z[disk]**2) / np.maximum(local @ abs(z[disk])**2, 1e-20)
    return local.sum(axis=1), q


def spin_summary(label):
    with np.load(HERE/"runs"/(label+".npz")) as d:
        t = d["t"]
        out = {}
        for radius in (12,14,16):
            mass, q = shape_history(d, radius)
            groups=chunks(np.flatnonzero((t>=280)&(mass>=.65)&(abs(q)>=.12)))
            select=max(groups,key=len)
            a = np.unwrap(np.angle(q[select]))/2
            coarse = np.unwrap(np.angle(q[select][::2]))/2
            turns = (a[-1]-a[0])/(2*np.pi)
            out[str(radius)] = dict(start=int(t[select[0]]),end=int(t[select[-1]]),
                                    signed_turns=float(turns), final_mass=float(mass[-1]),
                                    min_mass=float(mass[select].min()),
                                    min_ellipticity=float(abs(q[select]).min()),
                                    max_sample_step_degrees=float(np.rad2deg(abs(np.diff(a))).max()),
                                    half_cadence_turns=float((coarse[-1]-coarse[0])/(2*np.pi)))
        tr = json.loads((HERE/"tracks"/(label+".json")).read_text())
        resolved = [f["resolved"] for t0,f in zip(tr["times"],tr["frames"]) if t0>=280]
        out["resolved_frames_after_280"] = [sum(resolved),len(resolved)]
        return out


def mirror_comparison(a_label, b_label, axis):
    with np.load(HERE/"runs"/(a_label+".npz")) as a, np.load(HERE/"runs"/(b_label+".npz")) as b:
        af, bf = a["maps"], b["maps"]
        if not np.array_equal(a["t"],b["t"]):
            raise ValueError("mirror histories need matched frames")
        err = []
        for left, right in zip(af,bf):
            right = np.flip(right,axis=axis)
            err.append(np.abs((left/65535.)**2 - (right/65535.)**2).sum())
        return dict(max_map_L1=float(max(err)),
                    max_native_total_gap=float(abs(a["energy"]-b["energy"]).max()/a["energy"][0]),
                    max_upper_vs_reflected=float(np.max(np.abs(a["upper"]/a["energy"][0] -
                         b["lower" if axis==0 else "upper"]/b["energy"][0]))))


def dense_comparison(grid):
    base=f"g123-b11.89-{grid}"
    with np.load(HERE/"dense"/(base+"-2400.npz")) as a:
        t,frames=unpack(a["rows"])
    tr=json.loads((HERE/"tracks"/(base+"-t2400-s1.json")).read_text())
    errors=[]
    for at,r in zip(tr["times"],tr["frames"]):
        rr=frames[int(round(at*5))]
        if all(f["resolved"] and f["separation"]<=28 for f in (r,rr)):
            errors.append((abs(r["separation"]-rr["separation"]),abs(r["valley"]-rr["valley"]),
                           max(abs(a-b) for a,b in zip(sorted(r["disks"]),sorted(rr["disks"])))))
    return dict(cadence=.2, matched_nearby_frames=len(errors),
                max_errors=dict(zip(("separation","valley","disk"),np.max(errors,axis=0).tolist())),
                thresholds=json.loads((HERE/"dense"/(base+"-2400.json")).read_text()))


def main():
    scores = json.loads((HERE/"scores.json").read_text())
    runs = scores["runs"]
    predictions = {}
    glances = [f"g{v}-b{b}-c" for v in (120,123,126) for b in (0,1,3,6,9)]
    predictions["at_least_45_degrees_initial_matrix"] = any(
        runs[k]["best"] and abs(runs[k]["best"]["swing"]) >= 45 for k in glances)
    predictions["no_two_turn_binary_initial_matrix"] = all(not runs[k]["orbit"] for k in glances)
    swap = {}
    for grid in ("c","f"):
        standard = [runs[f"p{angle}-{grid}"] for angle in (45,90,135)]
        predictions[f"phase_imbalance_{grid}"] = any(abs(r["upper"]-r["lower"]) >= .1 for r in standard)
        a, b = runs[f"p90-{grid}"], runs[f"p90swap-{grid}"]
        delta_a, delta_b = a["upper"]-a["lower"], b["upper"]-b["lower"]
        predictions[f"reversed_90_{grid}"] = delta_a*delta_b < 0 and abs(delta_a+delta_b) <= .01
        swap[grid] = mirror_comparison(f"p90-{grid}",f"p90swap-{grid}",0)
        pair = runs[f"p45-{grid}"]["branches"]
        predictions[f"no_antipodal_fan_{grid}"] = bool(pair[0]["velocity"][1]*pair[1]["velocity"][1] > 0)
    spin = {k:spin_summary(k) for k in runs if "-t2400-" in k and
            (runs[k]["launch"]["offset"] in (11,-11,11.8925,11.89))}
    glancing_labels = [k for k,r in runs.items() if k.startswith("g") and r["grid"]=="c" and r["launch"]["offset"]>=0]
    distinct = {(runs[k]["launch"]["speed"],runs[k]["launch"]["offset"]) for k in glancing_labels}
    top = max(glancing_labels,key=lambda k:abs(runs[k]["best"]["swing"]) if runs[k]["best"] else 0)
    mirror = {"phase90":swap}
    for v,b in ((126,"6"),(123,"11.9")):
        k, m = f"g{v}-b{b}-f", f"g{v}-bminus{b}-f"
        if k in runs and m in runs:
            mirror[k] = mirror_comparison(k,m,1)
    best_cfg=runs[top]["launch"]
    tk=f"g{round(best_cfg['speed']*1000)}-b{best_cfg['offset']:g}-f"
    mk = tk.replace("-b","-bminus")
    if tk in runs and mk in runs and tk not in mirror:
        mirror[tk] = mirror_comparison(tk,mk,1)
    if "g123-bminus11-f-t2400-s1" in runs:
        mirror["long_spin"] = mirror_comparison("g123-b11-f-t2400-s1","g123-bminus11-f-t2400-s1",1)
    for k in ("11.895","11.8925","11.89"):
        base=f"g123-b{k}-f-t2400-s1"
        flipped=base.replace("-b","-bminus")
        if base in runs and flipped in runs:
            mirror[base]=mirror_comparison(base,flipped,1)
    out = dict(calls=predictions, coarse_unique_launches=len(distinct), largest_coarse_swing=top,
               any_two_turn_binary=[k for k in runs if runs[k].get("orbit")],
               spin=spin, parity=mirror,
               high_cadence={g:dense_comparison(g) for g in ("c","f","h")},
               max_balance={g:max(v["balance_error"] for v in runs.values() if v["grid"]==g)
                            for g in sorted({v["grid"] for v in runs.values()})},
               max_map_error=max(v["map_error"] for v in runs.values()),
               endpoints=scores["endpoint_energy_error"],
               source_seed_sha256=hashlib.sha256((HERE.parents[2]/
                   "notebook/workbook/opus/2026-11-29_sieve-nests/round/round_1.0_1.0.npz").read_bytes()).hexdigest())
    (HERE/"checks.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:out[k] for k in ("calls","coarse_unique_launches","largest_coarse_swing",
                                         "any_two_turn_binary","max_balance","max_map_error")},indent=2))


if __name__=="__main__":
    main()
