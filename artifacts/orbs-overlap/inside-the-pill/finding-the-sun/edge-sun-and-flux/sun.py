"""Release the D4 projection and a half-strength standing quadrupole."""
import argparse
from pathlib import Path
import sys
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
OVAL = HERE.parent / "boundary-and-oval"
sys.path.insert(0, str(OVAL))
from oval import release


def projected(value, fraction):
    standing = .5 * (value + value[:, ::-1])
    quarter = sum(np.rot90(standing, k) for k in range(4)) * .25
    return quarter + fraction * (standing - quarter)


def azimuthal(value, dx):
    center = (value.shape[0]-1)/2
    radii = np.linspace(0,40,round(40/(dx/4))+1)
    angles = np.arange(1024)*(2*np.pi/1024)
    coords = [center+radii[:,None]*f(angles)/dx for f in (np.sin,np.cos)]
    profile = map_coordinates(value,coords,order=3).mean(axis=1)
    profile[-1] = 0
    interp = CubicSpline(radii,profile,bc_type=((1,0.),(1,0.)))
    axis = (np.arange(value.shape[0])-center)*dx
    radius = np.hypot(axis[:,None],axis)
    return interp(np.minimum(radius,40.))


def run(grid, out, radial_only=False):
    with np.load(OVAL / f"oval-seed-{grid}.npz") as original:
        seed = {key: original[key] for key in original}
    assert seed["parent_age"] == 1_200_000 and seed["u"].shape[0] == seed["u"].shape[1]
    cases = (("azimuthal", 0.),) if radial_only else (("round", 0.), ("half", .5))
    for name, fraction in cases:
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "seed.npz"
            layers = {key:projected(seed[key],fraction) for key in ("u","p")}
            if radial_only:
                layers = {key:azimuthal(value,float(seed["dx"])) for key,value in layers.items()}
            np.savez(path, **{**seed, **layers})
            release(grid, True, path, out / f"sun-{grid}-{name}.npz")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=HERE)
    cli.add_argument("--grid", choices=["h","f"], default="h")
    cli.add_argument("--azimuthal", action="store_true",
                     help="Additional control averaging over 1,024 directions")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    run(args.grid, args.out, args.azimuthal)
