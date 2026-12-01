# Clock shifts, nearby capture speeds and the standing oval

Numerical follow-up, November 30, 2026. The fixed baseline has speed 0.123 and impact parameter 11.89. Both incoming oscillons start on the same oscillation phase. The five-speed survey uses the original boosted radial histories, a full 128 × 192 plane with absorbing strips and compensated single-precision five-point leapfrog evolution at Δt = Δx/4. No symmetry operation is imposed during these launch evolutions. The centre of the radial interpolation needs special treatment on finer meshes.

All five tested speeds between 0.122877 and 0.123 retained a visibly two-lobed rotating core through 20,000 on each primary mesh. The faster neighbour at 0.123123 changes outcome with the evolution operator and grid even when its common phase is matched at first closest approach. The regularized baseline survives to 2,400 on five successive spacings through 0.05.

![Clock and speed controls, the seed-centre comparison, and standing-oval switch times](capture-controls.png)

## The five fixed speeds

The two previously successful speeds differ by 0.000123. Three interior launches divide that interval into four steps of 0.00003075. All launches at a given speed have the same physical input on the 2/15 and 0.10 meshes. The survival criterion is at least 90% of the initial full-box energy inside a fixed disk of radius 16 at the stated endpoint. The core enters this disk during the approach. We unwrap the argument of its complex energy quadrupole from time 100 and divide by two to get its orientation. We count clockwise revolutions up to the last sample before half of the launch energy leaves the disk. These are finite observation times. The space between adjacent tested speeds remains unresolved. [Advance protocol](PREDICTIONS.md) · [Machine-readable trajectories, scores and checks](scores.json)

Each entry gives the 2/15 result followed by the 0.10 result. Energy is a percentage of that run's initial full-box energy.

| Speed | Energy at 2,400 | At 5,000 | At 10,000 | At 20,000 | Turns through 20,000 |
|---:|---:|---:|---:|---:|---:|
| 0.122877 | 97.403 / 97.553 | 96.686 / 96.824 | 95.338 / 95.451 | 92.552 / 92.662 | 79.582 / 79.437 |
| 0.12290775 | 97.488 / 97.575 | 96.775 / 96.843 | 95.374 / 95.474 | 92.656 / 92.678 | 79.482 / 79.400 |
| 0.1229385 | 97.540 / 97.587 | 96.825 / 96.856 | 95.430 / 95.487 | 92.654 / 92.683 | 79.411 / 79.375 |
| 0.12296925 | 97.569 / 97.592 | 96.855 / 96.862 | 95.469 / 95.494 | 92.670 / 92.685 | 79.367 / 79.359 |
| 0.123 | 97.586 / 97.590 | 96.873 / 96.863 | 95.493 / 95.496 | 92.704 / 92.685 | 79.337 / 79.353 |

All ten final core images resolve two local energy maxima with Gaussian smoothing widths 0.6, 1.2 and 1.8. At width 1.2 the subcell peak separations range from 8.01 to 8.53. At 0.6 they range from 8.91 to 9.83, and at 1.8 from 6.58 to 6.93. The count is stable across these widths while the numerical separation depends on smoothing. A bright peak is a local maximum inside radius 16 with at least one quarter of the global smoothed peak intensity.

The 90% threshold has a known lifetime limit as a diagnostic. At 80,000 the archived baseline still has two energy maxima and holds 84.1% of the launch energy inside radius 16. Radiation alone can move a localized pair below this threshold. Longer surveys need to keep outward-moving lobes, a radiating localized pair, a merged core and dispersal as distinct outcomes. [Baseline energy](../../../../../notebook/workbook/opus/2026-11-30_two-twisted/LONG_RESULT.md) · [Peak separation](../RESULT.md)

## Which beat they meet on

The printed speed is the Lorentz boost parameter. A line fitted to the incoming upper peak's vertical position from t = 20 to 60 gives baseline inward speeds 0.122874 and 0.122902 on the two meshes. For the 0.123123 launch the same fit gives 0.122997 and 0.123025. Across four time windows and both meshes the measured increase is 0.00012259–0.00012325. Absolute slope estimates for the baseline range from 0.12275 to 0.12312 as the window changes. These are positions of the actual approaching field maxima in the two-body problem. [Incoming peak trajectories and fit windows](encounter.py)

The four predictions below were made for spacing 0.10 and time 2,400. Changing a common clock advances both incident profiles along their recorded rest-frame histories on their Lorentz-tilted time slices.

| Speed | Common clock | Prediction at 2,400 on 0.10 | Core energy on 2/15 | Core energy on 0.10 |
|---:|---:|---|---:|---:|
| 0.123 | +15.6° | At least 97% in the disk | 97.569% | 97.582% |
| 0.123 | −15.6° | At least 97% | 97.598% | 97.592% |
| 0.123 | +90° | At least 97% | 97.560% | 97.552% |
| 0.123123 | +15.6° | Leaves after 2 to 3 turns | 97.554% | 0.0355%, 2.524 turns |

The faster launch with its original clock also separated on 0.10, after 2.517 turns. At time 1,250 its two moving energy maxima were 97.15 units apart. Each had passed radius 48 with 49.19% of the launch energy in its own radius-eight disk. Their radii were increasing at about 0.099 units per unit time over the preceding 50 units. The 2/15 run of the same launch retained 97.567% at 2,400. A change of mesh reverses this classification.

The 15.6° advance was a free-flight estimate. We measured what the clocks actually did as the smoothed incoming energy-envelope maxima first passed separations 22, 20 and 18. At separation 20 the faster uncorrected launch lagged the baseline by 9.38° on each mesh. Giving it the full 15.6° made it lead by 5.34° and 5.47°. A follow-up advance of 9.855°, chosen from the 0.10 pair and kept fixed on both meshes, brought the measured phases within 0.41° of the baseline at separation 20. The remaining differences at 22 were +2.10° and +2.23°, and at 18 were −0.72° and −0.53°. The faster pair still left on 0.10 after 2.524 turns and stayed through 2,400 on 2/15. This measurement controls one upstream event. The relative phase was fixed throughout. [Follow-up protocol](FOLLOWUP.md) · [Peak tracking and local phase estimation](encounter.py)

We then tracked each incoming maximum through the first closest approach in a wider spatial patch at finer time sampling. The baseline separation reached a minimum of 11.82 near t = 164.85. The uncorrected faster launch lagged the baseline there by 17.19° and 17.34° on the two meshes. The ballistic +15.6° advance matched the crossing of the launch midplane to 0.14° on both and the actual separation minimum to about 2°. The +9.855° advance chosen upstream still lagged by about 7.4° at the minimum.

An additional +17.25° advance was selected from the 0.10 measurements and used unchanged on both meshes. At each trajectory's own first minimum the residual phase differences were −0.595° and +0.006°. Changing the position-smoothing width from 1.5 to 4 time units and the local carrier fit from three to seven cycles kept the absolute differences below 0.77°. This faster launch retained 97.551% on 2/15 at 2,400. On 0.10 it separated and retained 0.0361%. Matching the common phase at the measured encounter preserves the mesh-dependent outcome in this test. [Event definition and sensitivity checks](encounter.py)

An exact sign inversion of both initial time layers reproduced the energy maps and all sign-even moments. The central field changed sign. Advancing the source history by half an oscillation gave a small measurable difference. The sign-adjusted central waveform through 2,400 differed by 0.125% and 0.053% RMS on the two meshes, relative to the original waveform after core entry. An evolving oscillon is only approximately periodic.

One proposed energy test compared the energy near the first encounter with the sum of two *incoming* oscillon rest energies. The evolution conserves no separate rest energy for each oscillon. Two outgoing localized pulses can have different internal energies. At radius 48 the two disjoint disks of the fine-grid faster run already contain about 98.4% of launch energy and are visibly moving apart. The disks capture part of the outgoing field, so their contents alone cannot determine the total rest energy of either outgoing pulse.

## Comparisons in the literature

Campos, Manton and Mohammadi resolve alternating outcomes and multibounce windows in one-dimensional false-vacuum oscillon collisions. Their Figure 19 varies incoming speed and relative phase. Here both clocks were shifted together at fixed relative phase. Honda and Choptuik find narrow lifetime resonances when tuning the initial radius of a single collapsing spherical bubble in three spatial dimensions. Either example cautions against interpolating lifetimes across an unresolved interval. [Collision phase and resonance windows, sections V.2 and V.4](https://arxiv.org/html/2605.12633v1#S5) · [Lifetime fine structure, Figures 4–6](https://arxiv.org/pdf/hep-ph/0110065)

Blaschke et al. use a dressed two-Q-ball construction to reproduce modulated two-oscillon bound states in one spatial dimension. Figures 2 and 3 compare their approximation with nonlinear numerical evolutions. The broad idea of a two-oscillon bound state has this precedent. The distinct question here concerns capture from an off-axis launch into a rotating, filled-centre remnant in two spatial dimensions. [Construction and comparison, section IV](https://arxiv.org/html/2410.24109v2#S4)

## A mesh-dependent hole in the launch

![Two simulations at identical times on the 0.08 mesh. The upper pair leaves the observation disk while the lower pair remains inside it.](same-launch.png)

All six frames use the same square-root colour scale for energy per 0.8-wide image cell, expressed as a percentage of that run's launch energy. Each row uses its own measured launch energy. The two normalizations differ by 0.0153%.

The seed is tabulated at radial cell centres. Its first sample is at radius 0.05. The archived interpolators return zero for radii below this first sample, including in the field's time derivative. On the original unrotated baseline meshes the closest samples lie at rest radii 0.06818 and 0.05063. Every cell is covered. On the 0.08 and 1/15 meshes, four cells fall inside that inner radius, two per oscillon. Refining the evolution mesh therefore also changes the physical initial data.

We tested two regular continuations across the origin. The first fits an even quadratic in radius to the two innermost samples of both the radial field and its velocity. It includes the analytic radial derivative of that fit in the Lorentz boost. The second continues the first sample to the origin with zero radial slope. At spacing 0.08 these restore a field of magnitude up to 0.316 and a velocity up to 5.171. The field outside those four cells is identical and its centred velocity differs by at most 9 × 10⁻¹⁶. Filling the hole changes the discrete launch energy by −0.1678. For scale, the ideal incoming kinetic-energy change for a 0.1% speed adjustment is about 0.017. Those energies describe different perturbations.

At 0.08 the original baseline left after 2.456 turns. Its outgoing maxima had passed radius 48 by 1,250, each carrying 49.14% of the launch energy. With either regular continuation the same baseline retained 97.5712% at 2,400 after 8.4195 turns. The launch classifications agree exactly between the two fills at this endpoint. The original and corrected trajectories are both in this bundle. The radial history still has its original 0.1 sampling interval. A continuum study also needs independently refined rest profiles. [Input-field audit](seed-audit.json) · [Original interpolation](../../../../../notebook/workbook/opus/2026-11-29_sieve-nests/wall/throw.py) · [Centre-preserving initialization](launch.py)

The baseline was also repeated at the reviewers' suggested spacing of 0.05. The original initializer missed eight cells there. The percentages below are the energy inside radius 16 at 2,400. An equals sign means the audit verified that the regular initializer gives the identical initial field and velocity at that placement.

| Spacing | Affected cells | Original | Even quadratic centre | Constant centre |
|---:|---:|---:|---:|---:|
| 0.20 | 0 | 0.0352% | = | = |
| 2/15 | 0 | 97.5863% | = | = |
| 0.10 | 0 | 97.5900% | = | = |
| 0.08 | 4 | 0.0510% | 97.5712% | 97.5712% |
| 1/15 | 4 | 0.0305% | 97.5559% | 97.5559% |
| 0.05 | 8 | 0.0345% | 97.5341% | Unmeasured |

With the regular centre, the same baseline survives through 2,400 on five successive meshes. The older 0.20 mesh still separates even though all its seed cells were covered. The radial hole explains the outcome reversal on the three finest meshes in these runs. Other discretization effects remain important near the capture boundary.

## Rotating and translating the launch

At the baseline speed we rotated the entire initial field and velocity through 45°, translated both by half a mesh cell in each direction, and combined the two operations. We kept the rectangular boundary fixed. Each of the six transformed launches held more than 97% of its launch energy inside radius 16 at 2,400. The smallest value was 97.407% for the rotated 2/15 launch. Some placements sampled the hole in the archived seed. With the regular quadratic centre the rotated launch retained 97.577% and 97.570% on the two meshes. The translated 0.10 launch went from 97.484% to 97.590%. The rotation also changes the orientation relative to the absorber.

All six original geometry controls also passed the 5,000, 10,000 and 20,000 horizons. At 20,000 the rotated, translated and combined runs retained 92.561%, 92.704% and 92.679% on 2/15, and 92.528%, 92.591% and 92.669% on 0.10. Across the full preregistered set, 28 of the 30 launches passed at 2,400. All 28 were continued to each subsequent horizon. The two departures were the unshifted and +15.6° faster launches on 0.10.

## A different evolution operator

The second solver evolves the full plane in double precision. It uses an isotropic-leading-error nine-point Laplacian and a fourth-order Runge–Kutta–Nyström step in the undamped interior, with exponential half steps for the absorbing strips. It shares the physical input fields and energy definition with the five-point leapfrog calculation. A nonlinear spatially uniform oscillator gave errors 2.35 × 10⁻⁵, 1.52 × 10⁻⁶ and 9.67 × 10⁻⁸ as the time step was halved twice against a DOP853 reference. A linear Neumann eigenmode checked the diagonal and axial weights including boundary cells. The quarter-cell and half-cell time-step runs below refer to evolution time steps as fractions of the mesh spacing.

For the original baseline at 2,400 the second solver retained 97.493% and 97.513% of launch energy and counted 8.416 and 8.417 turns on spacings 2/15 and 0.10. The original solver gave 97.586% and 97.590% and 8.418 and 8.419 turns. This is a second spatial and temporal discretization for the early orbit, run by the same research group. The long inspiral and late spin loss still rely on the original evolution operator. [Double-precision stepping](nystrom.c) · [Initialization, verification and recording](independent.py)

| Mesh | Speed and seed | Δt/Δx | Core energy at 2,400 | Counted clockwise turns |
|---|---|---:|---:|---:|
| 2/15 | Baseline | 0.50 | 97.49270% | 8.4162 |
| 2/15 | Baseline | 0.25 | 97.54280% | 8.4150 |
| 0.10 | Baseline | 0.50 | 97.51296% | 8.4172 |
| 2/15 | 0.1% faster | 0.50 | 0.01650% | 1.6344 |
| 2/15 | 0.1% faster | 0.25 | 0.01986% | 1.6424 |
| 0.10 | 0.1% faster | 0.50 | 0.01462% | 1.6247 |
| 0.08 | Baseline, original centre | 0.50 | 0.02257% | 1.6543 |
| 0.08 | Baseline, even quadratic centre | 0.50 | 97.50939% | 8.4177 |

The faster 2/15 neighbour was still localized at 20,000 using five-point leapfrog, yet lost half its core energy by 680 with either nine-point time step. The Δt/Δx = 0.25 comparison holds mesh, physical input and time-step size fixed while changing the spatial and temporal operators. These controls do not isolate which operator contributes most. The separate nine-point run also reproduced the original-versus-filled 0.08 seed reversal. The nine-point recordings contain core moments only. The moving outbound peaks and their disk energies were measured from the five-point full-box images.

## A quarter-strength oval

At age 1,200,000 we formed the same reflection-even standing field and velocity used in the earlier releases. For each array we retained the fourfold projection and added one quarter of its difference from the full standing state. Each release evolved freely for 6,000 units. The switch interval comes from consecutive zero crossings of the signed quadrupole. We also integrated the extensive complex quadrupole and inertia over one carrier period before taking their ratio. The largest change in median interval between the two estimators across the six deformed runs is below 0.001 time units.

| Mesh | Full switch interval | Half | Quarter | Quarter switches | Peak width ratio in final 1,000, half → quarter |
|---|---:|---:|---:|---:|---:|
| 2/15 | 51.808 | 50.379 | 50.201 | 119 | 1.0709 → 1.0482 |
| 0.10 | 51.712 | 50.319 | 50.116 | 120 | 1.0748 → 1.0450 |

The quarter releases retained 99.955% and 99.951% of their starting core energy when averaged over the last 1,000 units. Their peak carrier-averaged quadrupole magnitudes in that interval were 0.04596 and 0.04289 relative to the inertia. The intervals get closer as the imposed deformation gets smaller. Identifying a linear mode would require its spatial eigenfunction and damping about a common, time-periodic background. [Projection and release](quarter.py) · [Full and rotating controls](../boundary-and-oval/RESULT.md) · [Half and round controls](../edge-sun-and-flux/RESULT.md)

## Scoring the advance calls

- All four common-clock predictions held on their specified 0.10 grid. The 180° launch was an unscored control.
- Three of the four additional predictions held. The midpoint exceeded 90% through 5,000 on both primary meshes. The half-cell translation preserved the baseline's 2,400 classification on each mesh. Both quarter ovals had smaller late peak widths than their half ovals and switch times within two units of them.
- The forecast that at least one of the five fixed speeds would change classification between the two grids at 20,000 missed. All ten passed. The mesh disagreement at the faster 0.123123 neighbour falls outside the five specified speeds.
- After the 0.08 seed hole was found, the additional forecast that the filled-centre baseline would exceed 90% at 2,400 held. The other finer-mesh comparisons and the independent-operator tests were exploratory. [Advance protocol](PREDICTIONS.md) · [Dated follow-ups](FOLLOWUP.md) · [Computed scores](scores.json)

## Signed and unsigned central spin

The archived native field at 80,000 gives 0.12131% of the signed angular momentum inside radius 11.9 in the disk of radius 2. Integrating the absolute value of the same density gives that disk 1.08848% of the total absolute density. Its signed net has only 8.293% of the magnitude obtained by adding its local contributions in absolute value. Positive and negative local spin partly cancel. The published field is `figures/data/ring-and-core.npz`. [Calculation](measure.py)

## Reproducing the measurements

Run these commands in this directory. The first two rebuild the scores and both figures from the included compact trajectories. The seed audit reconstructs the actual initial fields from the included radial data.

```sh
python3 -B measure.py
python3 -B figure.py
python3 -B seed_check.py
```

To regenerate the original prospective launches, use fresh output and restart directories. The launcher continues every qualifying case at the same observation times. Completed segments are reusable. Each fresh initial trajectory is checked for 120 steps against the original native double-precision implementation. The main solver uses Apple Metal. The independent C solver uses OpenMP.

```sh
python3 -B launch.py f --out replay --restart checkpoints
python3 -B launch.py h --out replay --restart checkpoints
python3 -B quarter.py --out replay
python3 -B encounter.py f --out replay
python3 -B encounter.py h --out replay
python3 -B independent.py --out replay
```

The additional controls used the following commands, with the same fresh output directory.

```sh
for g in f h; do
  python3 -B encounter.py "$g" --cases fast-matched --out replay
  python3 -B encounter.py "$g" --close-pass --cases baseline fast fast-corrected fast-matched fast-pericentre --out replay
  python3 -B launch.py "$g" --cases fast-matched --until 2400 --out replay --restart checkpoints
  python3 -B launch.py "$g" --cases fast-pericentre --until 2400 --out replay --restart checkpoints
done
python3 -B launch.py x --cases slower lower-quarter midpoint upper-quarter baseline fast fast-corrected --until 2400 --out replay --restart checkpoints
python3 -B launch.py x --cases smooth-baseline flat-baseline smooth-slower smooth-midpoint smooth-fast --until 2400 --out replay --restart checkpoints
python3 -B launch.py z --cases baseline smooth-baseline flat-baseline --until 2400 --out replay --restart checkpoints
python3 -B launch.py 0.05 --cases baseline smooth-baseline smooth-fast --until 2400 --out replay --restart checkpoints
python3 -B launch.py c --cases baseline --until 2400 --out replay --restart checkpoints
python3 -B launch.py h --cases smooth-translated smooth-rotated --until 2400 --out replay --restart checkpoints
python3 -B launch.py f --cases smooth-rotated --until 2400 --out replay --restart checkpoints
python3 -B independent.py --grid x --case smooth-baseline baseline --out replay
python3 -B independent.py --grid h --case fast --out replay
python3 -B independent.py --grid f --case baseline --ratio 0.25 --out replay
python3 -B independent.py --grid f --case fast --out replay
python3 -B independent.py --grid f --case fast --ratio 0.25 --out replay
python3 -B measure.py --records replay --out replay-scores.json
```

Mesh labels c, f, h, x and z mean spacings 0.20, 2/15, 0.10, 0.08 and 1/15. The 0.05 mesh is named for its spacing. Each launch recording contains core moments every ten time units, the initial energy and momentum measurements and square-root-encoded energy maps every 50 units through 2,400 and at subsequent endpoints. Each 0.8-wide image block contains a fraction `(map / 65535)²` of the launch energy, up to quantization. Native solver restarts are large working files and can be regenerated with the commands above.

A replay from the shareable package reproduced every numerical array in four fresh recordings: the 0.10 baseline, the filled-centre 0.08 baseline, the 0.10 upstream-matched phase trace and the 2/15 quarter oval. The six-mesh input-field audit also reproduced exactly. The peak difference from the separate 120-step native check was below 6.5 × 10⁻⁷ in every recorded five-point launch.
