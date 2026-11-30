"""Read the saved positive energy maps and count only uninterrupted two-core turns."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter

from collide import BLOCK, CADENCE, HERE, WALL


def peak_position(field, iy, ix):
    """Subcell maximum from the local 2D quadratic in log density."""
    if not (0 < iy < field.shape[0]-1 and 0 < ix < field.shape[1]-1):
        return np.array([iy, ix], dtype=float)
    s = np.log(np.maximum(field[iy-1:iy+2, ix-1:ix+2], 1e-30))
    dy, dx = .5*(s[2,1]-s[0,1]), .5*(s[1,2]-s[1,0])
    yy, xx = s[2,1]+s[0,1]-2*s[1,1], s[1,2]+s[1,0]-2*s[1,1]
    xy = .25*(s[2,2]-s[2,0]-s[0,2]+s[0,0])
    h = np.array([[yy, xy], [xy, xx]])
    if xx < 0 and np.linalg.det(h) > 1e-14:
        delta = np.linalg.solve(h, [-dy, -dx])
        if np.max(np.abs(delta)) <= .85:
            return np.array([iy, ix]) + delta
    return np.array([iy, ix], dtype=float)


def maxima(field):
    iy, ix = np.where((field == maximum_filter(field, size=5)) &
                      (field >= .015*field.max()))
    order = np.argsort(-field[iy, ix], kind="stable")
    peaks = []
    for k in order:
        pos = peak_position(field, iy[k], ix[k])
        if all(np.linalg.norm(pos-prev)*BLOCK > 2.8 for prev in peaks):
            peaks.append(pos)
            if len(peaks) == 12:
                break
    return peaks


def circle(e, at, radius):
    """Fraction of original energy in a disk. Use 4x4 area sampling at its edge."""
    iy, ix = at
    rr = radius/BLOCK
    y0, x0 = max(0, int(iy-rr-1)), max(0, int(ix-rr-1))
    y1, x1 = min(e.shape[0], int(iy+rr+2)), min(e.shape[1], int(ix+rr+2))
    y, x = np.ogrid[y0:y1, x0:x1]
    dy, dx = y-iy, x-ix
    interior = dx*dx + dy*dy < (rr-np.sqrt(.5))**2
    edge = (~interior) & (dx*dx+dy*dy <= (rr+np.sqrt(.5))**2)
    crop = e[y0:y1, x0:x1]
    ey, ex = np.nonzero(edge)
    sub = (np.arange(4)+.5)/4 - .5
    xx = (ex[:,None,None]+x0-ix+sub[None,:,None])**2
    yy = (ey[:,None,None]+y0-iy+sub[None,None,:])**2
    fraction = np.mean(xx+yy < rr*rr, axis=(1,2))
    return float(np.sum(crop[interior]) + crop[ey,ex] @ fraction)


def saddle(field, a, b):
    n = max(9, int(np.linalg.norm(b-a)*4)+1)
    coords = np.linspace(a, b, n).T
    line = map_coordinates(field, coords, order=1)
    return float(line.min()/min(line[0], line[-1]))


def physical(pos, x, y):
    return np.array([x[0] + pos[1]*BLOCK, y[0] + pos[0]*BLOCK])


def branches(field, peaks, split, x, y):
    """Find the two branches by their outgoing side for the measured fast runs."""
    axis = 0 if split == "y" else 1
    middle = (field.shape[axis]-1)/2
    pair = [next((p for p in peaks if s*(p[axis]-middle) > .6), None) for s in (-1,1)]
    return [(p, physical(p, x, y)) if p is not None else (None, None) for p in pair]


def localized_centroid(e, peak, reach=15):
    # Keep one physical branch together when a breathing core develops two maxima.
    pos = peak.copy()
    r = reach/BLOCK
    for _ in range(8):
        iy, ix = pos
        y0, x0 = max(0, int(iy-r)-1), max(0, int(ix-r)-1)
        sub = e[y0:int(iy+r)+2, x0:int(ix+r)+2]
        yy, xx = np.ogrid[y0:y0+sub.shape[0], x0:x0+sub.shape[1]]
        selected = sub * ((yy-iy)**2 + (xx-ix)**2 < r*r)
        mass = selected.sum()
        if mass == 0:
            break
        new = np.array([(yy*selected).sum(), (xx*selected).sum()])/mass
        if np.linalg.norm(pos-new) < .015:
            pos = new
            break
        pos = new
    return pos


def frame_info(e, x, y, phase_split=None):
    smooth = gaussian_filter(e, 1.0/BLOCK)
    peaks = maxima(smooth)
    rec = dict(separation=None, valley=None, disks=None, points=None, resolved=False)
    if len(peaks) >= 2:
        a, b = peaks[:2]
        d = float(np.linalg.norm(b-a)*BLOCK)
        valley = saddle(smooth, a, b)
        energies = [circle(e, p, min(8, d/2)) for p in (a,b)]
        rec.update(separation=d, valley=valley, disks=energies,
                   points=[physical(p,x,y).tolist() for p in (a,b)],
                   resolved=d >= 5 and valley <= .80 and min(energies) >= .10)
    if phase_split:
        pair = branches(smooth, peaks, phase_split, x, y)
        outgoing = []
        for p, xy in pair:
            if p is None:
                outgoing.append(None)
                continue
            ctr = localized_centroid(e, p)
            outgoing.append(dict(peak=xy.tolist(), center=physical(ctr,x,y).tolist(),
                                 r8=circle(e,ctr,8), r12=circle(e,ctr,12),
                                 r15=circle(e,ctr,15)))
        rec["branches"] = outgoing
        rec["maxima"] = [physical(p,x,y).tolist() for p in peaks[:5]]
    return rec


def chunks(indices):
    if len(indices) == 0:
        return []
    return np.split(indices, np.where(np.diff(indices)!=1)[0]+1)


def winding(frames, times):
    valid = np.array([f["resolved"] and f["separation"] <= 28 for f in frames])
    spells = []
    for group in chunks(np.flatnonzero(valid)):
        pos = np.array([frames[i]["points"] for i in group])
        v = pos[:,1]-pos[:,0]
        phase = np.rad2deg(np.unwrap(2*np.arctan2(v[:,1],v[:,0]))/2)
        sep = np.linalg.norm(v, axis=1)
        first, last = sorted((int(np.argmin(phase)), int(np.argmax(phase))))
        swing = float(phase[last]-phase[first])
        closes = False
        returns = []
        if abs(swing) >= 360:
            direction = np.sign(swing)
            travel = direction*(phase[first:last+1]-phase[first])
            for lap in range(1,int(abs(swing)//360)+1):
                k = int(np.flatnonzero(travel >= 360*lap)[0])+first
                returns.append(dict(t=float(times[group[k]]),d=float(sep[k]),
                                    disks=frames[group[k]]["disks"]))
            if len(returns)>=2:
                closes = abs(returns[1]["d"]/returns[0]["d"]-1) <= .20
        # Also measure the winding after the first local closest approach in
        # this segment, so the incoming swing need not be counted as a full lap.
        lows = np.flatnonzero((sep[1:-1] < sep[:-2]) & (sep[1:-1] <= sep[2:]) & (sep[1:-1] < 14))+1
        pericenter = int(lows[0]) if len(lows) else None
        spells.append(dict(start=float(times[group[0]]), end=float(times[group[-1]]),
                           swing=swing, swing_start=float(times[group[first]]),
                           swing_end=float(times[group[last]]),
                           net=float(phase[-1]-phase[0]), orbit=bool(closes),
                           min_d=float(sep.min()), max_d=float(sep.max()),returns=returns,
                           min_disk=float(min(min(frames[k]["disks"]) for k in group)),
                           max_valley=float(max(frames[k]["valley"] for k in group)),
                           first_pericenter=float(times[group[pericenter]]) if pericenter is not None else None,
                           after_first_pericenter_deg=float(phase[-1]-phase[pericenter]) if pericenter is not None else None))
    return spells


def analyze(path):
    label = path.stem
    with np.load(path) as d:
        t, x, y, fields = (d[k] for k in ("t","x","y","maps"))
        e0 = d["energy"][0]
        times = t.astype(int)
        phase = label.startswith("p")
        split = "x" if phase and int(d["phase"]) in (0,45) else "y"
        tracks = []
        map_error = 0.
        for i, field in enumerate(fields):
            e = np.square(field.astype(float)/65535.)
            map_error = max(map_error, abs(e.sum()-d["energy"][i]/e0))
            tracks.append(frame_info(e, x, y, split if phase and 220<=t[i]<=300 else None))
        spec = dict(speed=float(d["speed"]),height=int(d["height"]),offset=float(d["offset"]),
                    phase=int(d["phase"]),grid=str(d["grid"]),stop=int(t[-1]),swap=bool(d["swap"]),
                    time_flip=bool(d["time_flip"]),scale=int(d["scale"]),cadence=int(t[1]-t[0]))
        summary = dict(launch=spec,E0=float(e0), grid=str(d["grid"]), stop=int(t[-1]),
                       balance_error=float(np.max(np.abs((d["energy"]+d["absorbed"])/e0-1))),
                       map_error=float(map_error), initial_L=float(d["angular"][0]),
                       initial_px=float(d["px"][0]), initial_py=float(d["py"][0]),
                       half_start=float(d["upper"][0]/e0),
                       x_mirror_300=float(d["x_mirror_l1"][times==300][0]/e0),
                       end_absorbed=float(d["absorbed"][-1]/e0))
        if phase:
            i = int(np.flatnonzero(times==300)[0])
            fit = np.flatnonzero((t>=220)&(t<=300))
            out = []
            for j, side in enumerate(("minus","plus")):
                entries = [tracks[k]["branches"][j] for k in fit]
                if any(v is None for v in entries):
                    out.append(None)
                    continue
                positions = np.array([v["center"] for v in entries])
                v, c = np.polyfit(t[fit], positions, 1)
                rms = np.sqrt(np.mean(np.sum((positions-(t[fit,None]*v+c))**2,axis=1)))
                out.append(dict(side=side, **entries[-1], velocity=v.tolist(),
                                angle_from_vertical=float(np.rad2deg(np.arctan2(abs(v[0]),abs(v[1])))),
                                fit_rms=float(rms)))
            summary.update(split=split, upper=float(d["upper"][i]/e0), lower=float(d["lower"][i]/e0),
                           absorbed_300=float(d["absorbed"][i]/e0), branches=out,
                           maxima_300=tracks[i]["maxima"])
        else:
            spells = winding(tracks, times)
            end = tracks[-1]
            best = max(spells, key=lambda s:abs(s["swing"]), default=None)
            last = max((k for k,r in enumerate(tracks) if r["resolved"]), default=None)
            summary.update(best=best, orbit=any(s["orbit"] for s in spells),
                           spells=len(spells), end=end,
                           last_resolved=int(t[last]) if last is not None else None)
        compact = {"times":times.tolist(), "frames":tracks}
        trackdir = HERE/"tracks"
        trackdir.mkdir(exist_ok=True)
        (trackdir/(label+".json")).write_text(json.dumps(compact,separators=(",",":"),allow_nan=False)+"\n")
    return label, summary


def audit_endpoints():
    audit = {}
    for grid in ("c","f"):
        for angle, old in ((0,"pair"),(180,"inverted")):
            with np.load(HERE/"runs"/f"p{angle}-{grid}.npz") as new, np.load(
                WALL/"runs"/f"{old}-0.24-h26-{grid}.npz") as ref:
                indices = np.searchsorted(ref["t"], new["t"])
                assert np.array_equal(ref["t"][indices],new["t"])
                e0 = ref["energy"][0]
                audit[f"{angle}-{grid}"] = float(np.max(np.abs(ref["energy"][indices]-new["energy"]))/e0)
    return audit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("files", nargs="*")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    paths = [HERE/"runs"/(s+".npz") for s in args.files] or sorted((HERE/"runs").glob("*.npz"))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        by_run = dict(pool.map(analyze,paths))
    if not args.files:
        result = dict(seal="cbbf2dc", endpoint_energy_error=audit_endpoints(), runs=by_run)
        (HERE/"scores.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name, row in by_run.items():
        if "best" in row:
            best = row["best"]
            print(name, "swing", round(best["swing"],1) if best else None,
                  (best["start"],best["end"]) if best else "", "resolved at end",row["end"]["resolved"],
                  "distance",row["end"]["separation"],flush=True)
        else:
            print(name, "upper/lower",round(row["upper"],4), round(row["lower"],4),
                  "disks", [round(z["r8"],4) if z else None for z in row["branches"]], flush=True)


if __name__=="__main__":
    main()
