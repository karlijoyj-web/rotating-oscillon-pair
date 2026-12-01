# One missing node in the slow wall throw

One of the eight original wall runs zeroed the field and velocity at a launch node. It was the coarse flat-wall throw at speed 0.12. Filling that one node and repeating the same evolution left the outcome intact through time 700. The lobes reopened and reclosed. From first contact through 700, the largest coarse–fine difference in the central energy share fell from 11.22 to 0.99 percentage points.

![Middle-strip energy for the original and filled coarse launches and the unaffected fine launch, with their pointwise differences below.](wall-reclosure.png)

## Which launches reached inside the radial table?

The first tabulated rest radius is 0.05. The flat-wall initializer interpolates the boosted radial history and returns zero for both field and velocity below that radius. The three sloping-water launches use a separate initializer that extends the first tabulated field and velocity inward. Distances below use the rest-frame radius for the flat throws and the original hyperbolic distance on the slope. Counts refer to mesh nodes at the initial time.

| Original room | Minimum radius queried | Nodes inside 0.05 | Nodes zeroed by the cutoff |
|---|---:|---:|---:|
| Flat, speed 0.06, height 14 | 0.09448 | 0 | 0 |
| Flat, speed 0.12, height 20 | 0.02746 | 1 | 1 |
| Flat, speed 0.12, height 20, finer mesh | 0.06922 | 0 | 0 |
| Flat, speed 0.24, height 26 | 0.09719 | 0 | 0 |
| Flat, at rest, height 6 | 0.07973 | 0 | 0 |
| Slope, L = 128 | 0.01548 | 1 | 0 |
| Slope, L = 128, finer mesh | 0.00359 | 1 | 0 |
| Slope, L = 64 | 0.03628 | 1 | 0 |

On each sloping-water mesh the inner node carried the first radial values, field −2.41006 and velocity −3.25269. Both height-45 free-flight calibration setups cleared the cutoff, at 0.06132 and 0.06271 for speeds 0.12 and 0.24. All 50 archived Cartesian follow-ups cleared it too, including the equally phased pairs, sign-inverted pairs, free flights and phase-shifted speed scans. The closest sample in any of the 50 was at 0.09462. Reflected partners reuse the same sampled profile.

The audit rebuilds the eight original meshes, checks their initial energies against the archived values, and inspects the coordinates passed to the interpolator for all 50 Cartesian launches. Each Cartesian grid, launch parameters and initial energy are checked against its saved trajectory. [Per-launch distances, counts and energies](audit.json) · [Audit code](measure.py)

## What changed in the 0.12 throw?

The affected node lies directly below the launch centre at height 19.972735. An even quadratic continuation fitted to the first two radial samples restores the field there to −0.30752 and its lab-frame velocity to +5.16102. The boost includes the spatial derivative on the tilted time slice. This changes the whole launch energy from 549.49407 to 549.98877, an increase of 0.090%. The finer launch began at 549.99693. A second treatment simply extends the first field and rest-velocity sample as constants to the origin.

All four trajectories first reach the original contact criterion at 116.75. The middle strip covers horizontal distance less than 6 from the impact line and height less than 16. Each percentage uses that run’s original normalization, the energy within radius 12 at launch. The historical split rule requires at least 30% on each side and less than 10% in the middle for 100 time units, with that interval starting within 400 of contact.

| Launch | Minimum middle share in the first 400 after contact | Largest return in t = 250–500 | Time of that return | Middle share at 700 | Sustained split |
|---|---:|---:|---:|---:|---|
| Coarse, original hole | 28.39% | 93.43% | 391.25 | 56.19% | No |
| Coarse, constant fill | 28.08% | 93.69% | 396.75 | 59.36% | No |
| Coarse, quadratic fill | 28.08% | 93.69% | 396.75 | 59.36% | No |
| Fine, original | 28.66% | 93.69% | 396.75 | 59.51% | No |

The minimum falls at 236 in all four runs. The return window is a descriptive, post-run measurement. Using every recorded sample from contact through 700 (spacing 0.25), the RMS coarse–fine gap in the middle share falls from 3.52 to 0.39 percentage points with the quadratic fill. Applying that fill to the fine mesh changes zero nodes. A separate full fine replay reproduces all 23 saved arrays and scalars exactly.

This check leaves the slow-wall reclosure, fast-wall split and original wall score of 1 out of 5 intact. It tests this seed defect in these launches. The left and right shares at speed 0.24 and the finite-time speed bracket at 0.123–0.126 come from launches that all cleared the cutoff. [Original wall study and scores](../bench.md)

## Reproduce

From this folder, Python with NumPy and SciPy regenerates the audit from the four supplied trajectories and the original launch code. Matplotlib regenerates the figure.

```sh
python3 -B measure.py --out /tmp/wall-seed-audit.json
python3 -B figure.py --out /tmp/wall-reclosure.png
```

To regenerate the underlying histories in a fresh output directory, run the following. The last command repeats the unaffected fine launch as a negative control. Selecting `original` compares every saved quantity with the historical archive for that mesh when it is available.

```sh
work=$(mktemp -d)
python3 -B replay.py coarse original --out "$work"
python3 -B replay.py coarse constant --out "$work"
python3 -B replay.py coarse quadratic --out "$work"
python3 -B replay.py fine original --out "$work"
python3 -B replay.py fine quadratic --out "$work"
```

The historical grid, time step, force, sponge and scorer all come from the original wall implementation. [Original boost](../../../../notebook/workbook/opus/2026-11-29_sieve-nests/wall/throw.py) · [Historical scoring rule](../../../../notebook/workbook/opus/2026-11-29_sieve-nests/wall/score.py) · [Replay and centre fills](replay.py)
