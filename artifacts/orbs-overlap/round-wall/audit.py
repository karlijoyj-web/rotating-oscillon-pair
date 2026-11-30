"""Read Claude Fable 5.2's saved fields and score all predictions against the original grids."""
import hashlib
import json
import numpy as np
from scipy.ndimage import gaussian_filter1d

from crossing import HERE, CLAUDE, available

def intervals(time, condition, duration=100):
    starts = np.flatnonzero(condition & ~np.r_[False, condition[:-1]])
    ends = np.flatnonzero(condition & ~np.r_[condition[1:], False])
    return [(float(time[i]), float(time[j])) for i,j in zip(starts, ends)
            if time[j]-time[i] >= duration]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def original(label):
    tracks = CLAUDE/"runs"/f"{label}.npz"
    fields = CLAUDE/"runs"/f"{label}_frames.npz"
    with np.load(tracks) as d, np.load(fields) as f:
        t = d["t"]
        # This is the starting energy Claude Fable 5.2 used for the calls. Check the tail outside.
        e0 = d["E12"][0]
        left, right, mid = (d["in_"+k]/e0 for k in ("left","right","mid"))
        height = float(d["L"])*(d["by"]-1)
        contact = float(t[np.flatnonzero(height < 6)[0]])
        watch = (t>=contact) & (t<=contact+400)
        spells = intervals(t, (t>=contact) & (left>=0.30) & (right>=0.30) & (mid<0.10))
        qualifying = [s for s in spells if s[0]+100 <= contact+400]
        result = dict(touch=contact, lasts_to=float(t[-1]), intervals=qualifying,
                      starting_energy=float(d["Etot"][0]), starting_core=float(e0),
                      center_min_first400=float(mid[watch].min()),
                      final_center=float(mid[-1]), end_absorbed=float(d["lost"][-1]/e0),
                      tracking_sha256=digest(tracks), fields_sha256=digest(fields))
        if qualifying:
            start = qualifying[0][0]
            w = (t>=start) & (t<=start+100)
            result["shares_first100"] = [float(a[w].mean()) for a in (left,right,mid)]
            result["outgoing_centroid_speeds"] = [
                float(-np.polyfit(t[w],d["cx_left"][w],1)[0]),
                float(np.polyfit(t[w],d["cx_right"][w],1)[0])]
        # Local amplitude at each snapshot, separate from the strip-based energy test.
        x = f["X"][0].astype(float)
        x -= (x[0]+x[-1])/2
        y = f["H"][:,0].astype(float)
        near = y < 16
        images = {}
        for key in f:
            if not key.startswith("q_"):
                continue
            instant = key[2:]
            a2 = f[key]**2 + (f["p_"+instant]/1.6845)**2
            col = gaussian_filter1d(np.trapezoid(a2[near],y[near],axis=0),1/(x[1]-x[0]))
            k = len(x)//2 + np.argmax(col[len(x)//2:])
            images[instant] = dict(right_peak_x=float(x[k]), central_column_over_peak=float(col[len(x)//2]/col[k]))
        result["frames"] = images
    return result

def wide(path):
    with np.load(path) as d:
        t, e0 = d["t"], d["energy"][0]
        left, mid, right = (d[k]/e0 for k in ("left","middle","right"))
        spells = intervals(t,(left>=.30) & (right>=.30) & (mid<.10))
        i = int(np.searchsorted(t, 300))
        row = dict(intervals=spells, E0=float(e0), dx=float(d["dx"]), dt=float(d["dt"]),
                   max_balance_error=float(np.abs((d["energy"]+d["dissipated"])/e0-1).max()),
                   by300=dict(x=float(d["peak_x"][i]), y=float(d["peak_y"][i]),
                              radius12=float(d["disk12"][i]/e0), outside6=float(d["away"][i]/e0),
                              lobe_positions=[float(d[k][i]) for k in ("lobe_minus_x","lobe_x")],
                              lobe_disk8=[float(d[k][i]/e0) for k in ("left_r8","lobe_r8")],
                              shares=[float(z[i]) for z in (left,mid,right)]),
                   endpoint=dict(t=float(t[-1]), right_peak=float(d["lobe_x"][-1]),
                                 middle=float(mid[-1]), absorbed=float(d["dissipated"][-1]/e0)))
        if spells:
            start = spells[0][0]
            use = (t>=start)&(t<=start+100)
            row["speed_first100"] = float(np.polyfit(t[use],d["lobe_x"][use],1)[0])
            row["shares_first100"] = [float(z[use].mean()) for z in (left,mid,right)]
        return row

def matched_score(data,speed,height,grid):
    rows = {mode:data[f"{mode}-{speed:g}-h{height}-{grid}"]
            for mode in ("wall","free","pair","inverted")}
    w, free, pair, inv = (rows[k] for k in ("wall","free","pair","inverted"))
    expectation = height - speed*300
    tolerance = 1 if speed==.12 else 2
    wc, pc = w["intervals"], pair["intervals"]
    both = bool(wc and pc)
    return {
        "wall_split":bool(wc),
        "free_crossing":abs(free["by300"]["y"]-expectation)<=tolerance and free["by300"]["radius12"]>.95,
        "pair_matches_split":both and abs(wc[0][0]-pc[0][0])<=10 and
            max(abs(a-b) for a,b in zip(w["by300"]["lobe_positions"],pair["by300"]["lobe_positions"]))<=2,
        "inversion_changes_axis":inv["by300"]["outside6"]>.80 and not inv["intervals"]
    }

def audit():
    labels = ("slope_128","slope_128_fine","slope_64","flat_006","flat_012","flat_012_fine","flat_024","flat_rest")
    source = {name:original(name) for name in labels}
    def equal_halves(row):
        if not row["intervals"]:
            return False
        a,b,_ = row["shares_first100"]
        return .40<=a<=.50 and .40<=b<=.50 and abs(a-b)/(.5*(a+b))<=.02

    claude_checks = {}
    for label, target in (("slope_128",428),("slope_128_fine",428),("slope_64",192)):
        row = source[label]
        claude_checks[label] = equal_halves(row) and abs(row["touch"]/target-1)<=.05
    reference = CLAUDE/"score.json"
    if reference.exists():
        original_score = json.loads(reference.read_text())
        for k,v in source.items():
            expected = original_score[k]
            assert v["touch"] == expected["touches"]
            assert bool(v["intervals"]) == expected["divides"]
            if v["intervals"]:
                assert v["intervals"][0][0] == expected["divided_at"]
                assert np.allclose(v["shares_first100"],[expected[z] for z in
                                   ("left_share","right_share","mid_share")],atol=1e-12)
    medium = [source[k] for k in ("flat_012","flat_012_fine")]
    measurable = all(row["intervals"] for row in medium)
    speeds_in_range = all(.05<=v<=.12 for row in medium for v in row.get("outgoing_centroid_speeds", []))
    claude_calls = dict(W1=all(claude_checks.values()), W2=all(equal_halves(row) for row in medium),
                        W3=speeds_in_range if measurable else None,
                        W4=all(bool(source[k]["intervals"]) for k in ("flat_006","flat_024")),
                        W5=source["flat_rest"]["touch"]<=400 and bool(source["flat_rest"]["intervals"]))
    files = {name:wide(HERE/"runs"/f"{name}.npz") for name in available()}
    scores = {f"{speed:g}-{grid}":matched_score(files,speed,height,grid)
              for speed,height in ((.12,20),(.24,26)) for grid in ("c","f")}
    repeats = {}
    for speed in (.12,.126):
        for grid in ("c","f"):
            with np.load(HERE/"runs"/f"wall-{speed:g}-h20-{grid}.npz") as first, np.load(
                HERE/"runs"/f"long-{speed:g}-phase0-{grid}.npz") as second:
                errors = [float(np.max(np.abs(first[k]-second[k][:len(first[k])])))
                          for k in ("t","energy","dissipated","left","middle","right","lobe_x","lobe_r8")]
                repeats[f"{speed:g}-{grid}"] = max(errors)
                assert max(errors) == 0
    info = dict(claude_source_commit="731d2f6", gpt_initial_seal="79d118d",
                gpt_fast_followup="693db21", archived=source, claude_calls=claude_calls,
                wide=files, gpt_calls=scores, long_replay_max_error=repeats)
    (HERE/"scores.json").write_text(json.dumps(info,indent=2,allow_nan=False)+"\n")
    return info

if __name__ == "__main__":
    info=audit()
    print("Claude Fable 5.2",info["claude_calls"])
    for k,v in info["gpt_calls"].items():
        print(k,v)
