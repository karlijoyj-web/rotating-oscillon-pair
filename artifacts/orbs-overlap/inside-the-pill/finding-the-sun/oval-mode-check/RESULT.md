# Spin, oval amplitude and the four-to-one clock

The rotating remnant’s spin follows its squared twofold deformation to within 2.9% over ages 400,000–1,600,000 on both meshes. The proportionality changes substantially during the early orbit. The standing and rotating releases also have closely matched twofold **energy-density** profiles. They share their initial parent field, and the present measurements leave the linear eigenmode and its damping open.

## Spin against squared quadrupole

![Absolute core angular momentum against squared normalized quadrupole on both meshes, with the measured proportionality coefficient against age.](spin-shape.png)

All quantities use the disk of radius 16. Let M₂ = ∫ρ(x + iy)² dA and I = ∫ρ(x² + y²) dA for the energy density ρ. We use the normalized complex quadrupole Q₂ = M₂/I and the absolute value of the signed core angular momentum L. For principal RMS widths with ratio s, |Q₂| = (s² − 1)/(s² + 1). Squaring this measured amplitude avoids choosing an eccentricity convention from rounded widths.

The plot uses the baseline records from launch through 20,000 and the native moment records from 80,000 through the last sample of each mesh. Diamonds mark two additional radius-16 measurements from saved 2/15 fields at 40,000 and 60,000. The gap stays open between measurements. Before 1,000 the incoming pair is crossing the measuring disk. The grey points show those samples individually. Later points average |L| and |Q₂|² separately in 500-unit blocks up to 20,000 and 2,000-unit blocks from 80,000. Taking the squared magnitude first preserves a turning oval’s signal.

| Mesh | Through-origin coefficient K, ages 0.4–1.6 million | RMS relative error | Largest relative error | Log–log slope, spin vs squared quadrupole |
|---|---:|---:|---:|---:|
| 2/15 | 404.39 | 1.57% | 2.72% | 1.071 |
| 0.10 | 403.80 | 1.62% | 2.82% | 1.072 |

Each coefficient minimizes the squared error in |L| = K |Q₂|² across 600 equally spaced blocks. Relative errors divide by the measured |L|. The common interval matches the existing finite-time spin-decay comparison. The residuals measure a descriptive fit to successive points of one trajectory on each mesh.

On 2/15 the coefficient fitted through 1.6 million overpredicts the final block at 4.12 million by 6.72%. Between the first block after 1.2 million and that last block, the spin retains **47.35%**, the squared quadrupole retains **49.73%**, and the pattern angular speed increases **2.43%**. The 0.10 run ends at 1.6 million. On that mesh the corresponding fractions from 1.2 to 1.6 million are 85.47% and 86.42%, with a 0.42% increase in pattern speed.

The changing size of the energy distribution helps account for the drift. Across the common late interval, |L| / (Ω ⟨I |Q₂|²⟩) ranges from 1.029 to 1.032 on both meshes. Here Ω comes from half the unwrapped phase rate of M₂ within each block, and the brackets average over that same block. Using the *extensive* moment |M₂|² in place of |Q₂|² changes the two log–log slopes to 0.907 and 0.904. These comparisons describe the simulated rotating remnant. The measured late lattice torque and the shared field data entering the observables limit a dynamical interpretation. [Fit and endpoint values](spin-shape.json) · [Plot and fit code](spin_shape.py)

## The standing and rotating clocks

A traveling twofold pattern cos(2θ − ωt) turns through 360° in 4π/ω. A standing pattern cos(2θ) cos(ωt) swaps its long and short axes every π/ω. The appearance of the rotating ellipse repeats after a 180° turn. We use the continuously unwrapped 360° period throughout.

The two preparations come from the same saved remnant at age 1,200,000 on each mesh. We averaged the extensive real and imaginary quadrupole and the inertia over one fast-carrier period, then divided. The table compares the slope of the rotating quadrupole phase with four times the median spacing between signed standing-quadrupole zero crossings. All entries use elapsed time 200–5,800 of the same 6,000-unit release.

| Mesh | Rotating 360° period | Four full-strength swaps | Four half-strength swaps | Four quarter-strength swaps |
|---|---:|---:|---:|---:|
| 2/15 | 203.106 | 207.231 | 201.515 | 200.805 |
| 0.10 | 202.791 | 206.846 | 201.276 | 200.467 |

The half-strength standing preparation comes closest on both meshes. The quarter-strength equivalent period is 1.13–1.15% shorter than the rotating period. The difference has the same sign in the early and late subwindows. Its origin remains open. The rotating comparison retains the full initial spin at every standing amplitude.

## Where the oval moves

Short replays from the archived seeds recover the twofold energy-density component in 32 annuli of width 0.5 inside radius 16. Each replay matches the saved total core energy, two quadrupole components and inertia at all 1,011 sampled times from 196 through 1,004. The original 6,000-unit files store integrated moments. The radial measurements use those replays.

In each of two disjoint windows (200–600 and 600–1,000), we fit the complex ring signal with a constant, a linear trend and sine and cosine at that release’s measured quadrupole frequency. We compare the clockwise component with the rotating reference, allowing one overall phase and scale. The overlap is the absolute inner product of the normalized complex radial profiles, weighted by annulus area. The largest amplitude on both grids in every preparation falls in the **4.0–4.5** annulus.

| Standing strength | Range of radial overlap with rotating copy, both meshes and windows |
|---|---:|
| Full | 0.999885–0.999954 |
| Half | 0.999417–0.999475 |
| Quarter | 0.999173–0.999214 |

The spatial match and the clocks support a common quadrupolar excitation. Reflection, preparation from one parent and the use of energy density constrain what this establishes. Identifying a single field eigenmode requires its amplitude, phase and damping about the same time-periodic background. [Numerical comparisons](comparison.json) · [Ring estimator](rings.py) · [Frequency and profile fits](compare.py)

## Recompute from the supplied measurements

From this directory the following commands only read saved trajectories and ring measurements. Python, NumPy, SciPy and Matplotlib are sufficient for analysis on the original platform.

```sh
python3 -B spin_shape.py --out /tmp/oscillon-spin-shape
python3 -B compare.py --out /tmp/oscillon-oval-comparison.json
```

The original packed spin and extensive quadrupole columns reside in the neighboring capture-and-spin folder. The supplemental inertia columns and two isolated snapshots are in `inertia.npz`. With the large native tracks available, `pack_shape.py` rebuilds these inputs and checks the time, spin and both quadrupole components against the earlier package sample by sample. [Input extraction](pack_shape.py)
