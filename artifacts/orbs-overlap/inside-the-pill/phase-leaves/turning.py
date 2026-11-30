"""Test the spin of a carrier with a rigidly turning shape at three recorded ages."""
import argparse
import json
from pathlib import Path

import numpy as np

from leaves import HERE, WORKBOOK, angular_gradient, ms


def estimate(z,x,y,pitch,turn,exact):
    xx,yy=np.meshgrid(x,y)
    h=x[1]-x[0]
    disk=np.hypot(xx,yy)<11.9
    dz=angular_gradient(z,xx,yy,h)
    projected=z.conj()*dz
    def integral(v):
        return float(v[disk].sum()*h**2)
    phase=-.5*pitch*integral(projected.imag)
    amplitude_motion=.5*turn*integral(projected.real**2/np.maximum(abs(z)**2,1.e-30))
    lead_pattern_motion=.5*turn*integral(projected.imag**2/np.maximum(abs(z)**2,1.e-30))
    rotation=.5*turn*integral(abs(dz)**2)
    assert np.isclose(rotation,amplitude_motion+lead_pattern_motion)
    return {"exact":exact,"phase_only":phase,"rigid_rotation_term":rotation,
            "phase_only_pct":100*phase/exact,"amplitude_rotation_pct":100*amplitude_motion/exact,
            "phase_pattern_rotation_pct":100*lead_pattern_motion/exact,
            "sum_pct":100*(phase+rotation)/exact}


def extract_early(source, age):
    with np.load(source/f"hum-{age}.npz") as d:
        middle = len(d["t"])//2
        z = ms.band(d["mid"].astype(float), .5)[middle].copy()
        np.savez_compressed(HERE/f"carrier-{age}.npz", x=d["x_thin"], y=d["y_thin"], z=z,
                            sample_time=d["t"][middle])


def early(age):
    measure=json.loads((WORKBOOK/f"middle_measure_{age}.json").read_text())
    reference=json.loads((WORKBOOK/"middle_itself_1000_20000_80000.json").read_text())[str(age)]
    with np.load(HERE/f"carrier-{age}.npz") as d:
        out=estimate(d["z"],d["x"],d["y"],measure["pitch_centre"],measure["turning"],reference["spin_inside_box"])
    assert abs(out["phase_only_pct"]-100*reference["spin_from_arrows_over_exact"])<1.e-8
    return out


def late(grid):
    measured=json.loads((HERE/f"leaves-{grid}.json").read_text())["matched"]
    with np.load(HERE/f"leaves-{grid}.npz") as d:
        z=d["A"]*np.exp(1j*d["phase"])
        out=estimate(z,d["x"],d["y"],measured["pitch"],measured["signed_turning"],measured["snapshot_exact_spin"])
    assert abs(out["phase_only_pct"]-100*measured["snapshot_fraction_of_exact"])<1.e-8
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extract-early", type=Path, metavar="RAW_DIRECTORY",
                        help="rebuild both compact early maps from the full hum recordings")
    args = parser.parse_args()
    if args.extract_early:
        for age in (1000, 20000):
            extract_early(args.extract_early, age)
    results={"1000-f":early(1000),"20000-f":early(20000),"80000-f":late("f"),"80000-h":late("h")}
    (HERE/"turning.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    for name,row in results.items():
        print(name, "phase",row["phase_only_pct"],"plus turning",row["sum_pct"])
