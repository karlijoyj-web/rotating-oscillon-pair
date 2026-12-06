# Two oscillons that capture, merge and spin down

Numerical observations in a 2+1-dimensional real scalar field with a φ⁶ potential. November 2026. Not peer reviewed.

Made by one person working with AI models, with no physicist in the loop. Most of the separate effects are already published (see [Prior work](#prior-work)).

## Physical question and observed sequence

Can two initially round oscillons catch each other in a glancing encounter and leave a spinning remnant in a single real scalar field? At the baseline speed, the two energy peaks orbit for hundreds of turns as their separation shrinks. Between times 280,000 and 320,000 they become one peak. The resulting oval still turns at the last observation, 4.12 million time units on the 2/15 mesh. [Separation and rotation history](figures/02-inspiral.png)

![Two energy peaks orbiting each other, one recorded lap from earlier in the run, on repeat.](artifacts/orbs-overlap/two-orbiting/one-recorded-lap.gif)

*One recorded lap from earlier in the run, on repeat.* [Watch the glancing encounter from launch](artifacts/orbs-overlap/two-orbiting/two-orbiting.mp4)

[Strongest evidence](#strongest-evidence) · [Where the result is uncertain](#three-prominent-limitations) · [Predictions and outcomes](#scoreboard) · [Replay](#reproducing)

What happens if the cores pass through each other, or if only one is present? A fast, head-on encounter in a smooth monodromy field leaves a small oscillating core between two outgoing survivors. In a separate three-dimensional experiment a single, nearly round oscillon gains spin after a small rotating nudge. [Fast passage and its central remnant](artifacts/fast-pass-remnant/README.md) · [Isolated 3D core and outgoing waves](https://github.com/karlijoyj-web/rotating-oscillon-3d/tree/main/isolated-spin)

<a id="the-system"></a>

## Equation and preparation

The real scalar field u(x, y, t) evolves with c = 1 according to

    u_tt = ∇²u − 3.24 u + 0.30 u³ − 0.03 u⁵

The potential is V(u) = 1.62 u² − 0.075 u⁴ + 0.005 u⁶ and the mass is m = 1.8. Free waves propagate only at angular frequencies above 1.8.

Scaling x and t by 1.8 and writing u = √21.6 ϕ gives ϕ_tt − ∇²ϕ + ϕ − 2ϕ³ + 3gϕ⁵ = 0 with **g = 1.44**. This is equation 2.6 of Wang, Xie and Zhou. Times below use the original units. Multiply them by 1.8 for units of 1/m. [Algebraic check](lean/OurMath/OrbitAlgebra.lean) · [Model and coupling comparison](#prior-work)

The round oscillon in this model has centre amplitude about 3.1 and frequency about 1.66 to 1.68, roughly 0.93 m.

**The launch.** Two identical radial profiles start at (5.945, 20) and (−5.945, −20), moving toward each other along opposite vertical directions. The input Lorentz boost parameter is 0.123 and the impact parameter is 11.89. The boost samples the radial field and its derivative on a tilted rest-frame time slice. The two clocks initially have the same phase. Changing speed can change the common phase at first encounter even at zero relative phase. Launch energy is about 1100.4 and angular momentum about −804. [Initial fields](artifacts/orbs-overlap/two-orbiting/collide.py) · [Boost and radial history](notebook/workbook/opus/2026-11-29_sieve-nests/wall/throw.py)

**Numerics.** The long runs use five-point leapfrog finite differences on uniform meshes of spacing 2/15 or 0.10 with a time step one quarter of the spacing. The early capture controls span 0.20 to 0.05 and include a separate nine-point solver. The box is 128 by 192 with absorbing strips at the edges. On the grid the propagation threshold is 2 asin(0.9 δt)/δt, which is 1.80027 and 1.80015 for the two spacings.

## Strongest evidence

- **Capture survives changes in speed, mesh and evolution method.** At five sampled speeds, two maxima remain after 79.34–79.58 turns at time 20,000 on both primary meshes. The two separately written solvers share the code that constructs the initial fields and counts turns from the energy quadrupole. At the baseline speed both count 8.42 turns by time 2,400 on each mesh. The four runs retain 97.49–97.59% of the launch energy inside radius 16. [Speed scan and solver comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md)

- **The peaks draw together while the whole shape turns.** The energy peaks are 13.8 units apart at time 1,000 and 4.48 apart on the native grid at 80,000. The period falls from about 277 on the first lap to 211 at 80,000. The merged remnant has one energy maximum and a measurable rotating oval. [Inspiral](figures/02-inspiral.png) · [Merger and late shape](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md)

- **The late oval loses spin as it rounds.** On both meshes from 400,000 to 1,600,000, a constant times the squared normalized energy quadrupole reproduces the core spin magnitude to within 2.9%. The early orbit follows a different relation. On the 2/15 grid from 1.2 to 4.12 million, the spin and squared quadrupole retain 47.35% and 49.73% of their respective starting values while the pattern turns 2.43% faster. [Saved histories and normalization](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/oval-mode-check/RESULT.md) · [Spin against squared quadrupole](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/oval-mode-check/spin-shape.png)

## Three prominent limitations

1. **Lattice torque contributes about 27% of the late spin loss.** In two ten-turn windows near 4.12 million, the discrete boundary flux accounts for about 73% and the measured lattice torque accounts for about 27%. The residual below 0.04% closes the budget for the computed field. The error in the continuum spin-loss rate remains unknown. [Discrete angular-momentum balance](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md)

2. **One mesh and one symmetry-restricted solver reach 4.12 million.** The 0.10 mesh ends at 1.6 million. The accelerated runs enforce half-turn symmetry after 120,000 and 100,000 on the 2/15 and 0.10 meshes, respectively. The independent solver check covers the early orbit. The separate test with an odd perturbation follows about 100 turns. [Observation record](#what-was-observed)

3. **The capture edge is open.** At speed 0.123123 the 0.10 pair separates after 2.52 turns, even with the incoming clocks matched within 0.8° at closest approach. At the same speed on 2/15, the five-point solver keeps the pair through 20,000 and the nine-point solver sees it leave the core by 2,400. The five sampled capturing speeds leave the outcomes between them unresolved. [Phase, mesh and solver tests](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md)

## Detailed controls and reproducibility

[Twelve measured observations](#what-was-observed) · [Figures and film](#figures-and-film) · [Advance calls and scores](#scoreboard) · [Replay instructions](#reproducing) · [Wall-seed audit](artifacts/orbs-overlap/round-wall/seed-centre/RESULT.md)

<a id="what-failed-and-what-is-weak"></a>

<details>
<summary>Resolution checks, neighbouring launches, prediction misses and provenance</summary>

1. **Five sampled speeds stay localized through 20,000 on both primary meshes (2/15 and 0.10). The faster edge moves.** The interval from 0.122877 to 0.123 was sampled every 0.00003075. At 0.123123 the 0.10 pair separates after 2.52 turns, while the five-point 2/15 run retains 92.70% of its launch energy at 20,000. Matching the faster launch’s phase at closest approach to within 0.8° preserves the mesh split at 2,400. On that same 2/15 grid the nine-point solver leaves 0.0165% inside the core at 2,400, or 0.0199% with its time step halved to match the five-point run. A finer mesh exposed a zero-filled hole inside the first radial sample of the original initializer. Filling those cells restores early baseline capture on spacings 0.08, 1/15 and 0.05. The 0.20 baseline still separates. The continuum location, width and connectedness of the capture region remain open. [Measured controls](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md) · [See the four-cell comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/same-launch.png)

   In the original neighbour scans, speed changes of ±0.25%, ±0.5% and ±1%, impact-parameter changes of ±1%, and a 5° relative-phase offset all gave separation at the tested resolution. Three of the original five neighbours had been predicted to capture. [Original speed scan](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md)

   Hindmarsh and Salmi (2008, below) report slower off-axis mergers in a quartic model. Here the 1%-slower sextic pair went around once and separated. Independent peak tracking gives 1.044 turns from time 100 to 510, including 0.822 between 160 and 420. The closest separation of the two smoothed peaks was about 10.6 units. The earlier value near 5 used overlapping centroid disks. A doubled box let both outgoing lobes pass the original wall, each still carrying 49.2% of the launch energy at 1,300. The other four original neighbours have the smaller-box result only. The remaining original turn counts are 0.45 for 1% wider impact, 0.61 for 1% faster, 0.95 for 1% tighter impact and 1.62 for a 5° phase offset. A return from outside the larger box remains open. [Boundary comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/RESULT.md)
2. **The square grid contributes about 27% of the late spin loss.** The original sparse budget left 28.1% of the last ten turns’ loss unexplained. A continuous replay of that interval and ten fresh turns from the 4,120,000 checkpoint found 27.94% and 27.78% beyond the circular stress and annular storage, using matched one-rotation averages. On the same two intervals the discrete boundary flux accounts for 72.82% and 72.98% of the core loss. An independently measured nonlinear lattice torque accounts for 27.16% and 27.06%. The full discrete residual is below 0.04% of the loss in each window. The closure residual measures the accounting of the discrete evolution. The lattice also changes the source that emits the radiation. Recovering the continuum rate requires refinement of the evolution itself. The earlier long-interval budget closed to about 0.1% around the opening. [Ten-turn balance](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md)
3. **The longest run is on one grid.** The 2/15 grid reaches 4,120,000 and the 0.10 grid reaches 1,600,000. The fourfold frequency reaches the continuum reference of 1.800 at 1,018,000 and 968,000, respectively. Each grid opens to propagation at its own slightly higher frequency and later time (row 8).
4. **Most of the long run is single precision in a symmetry-reduced sector.** After t = 120,000 and 100,000 the runs use a GPU path with compensated single precision in the half-turn-symmetric sector. It was checked against the double-precision full-plane solver over the overlapping windows (relative difference in core angular momentum at most 2.15 × 10⁻⁷) and again for 4,000 units at t = 1.2 million. A deliberate symmetry-breaking kick was followed for about 100 rotations only. This sector enforces half-turn symmetry and excludes odd angular perturbations. Their long-term stability is open.
5. **Two evolution operators reproduce the early baseline. The late run has one.** At 2,400 the five-point leapfrog and an independently written double-precision nine-point Runge–Kutta–Nyström solver give 8.42 turns (rounded) on each of the two original meshes. All four runs retain 97.49–97.59% of launch energy inside radius 16. Both solvers were run by the same group from the same physical initial data. The independent check reaches the early orbit only. [Operator and time-step comparisons](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md#a-different-evolution-operator)
6. **Only the newest advance calls have a history in this package.** The original prediction files cite commits in the private working archive. The clock, five-speed and quarter-oval predictions are also present in this repository at commit `3ccc74c5`, before the numerical results were added. [Advance protocol](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/PREDICTIONS.md)
7. **Predictions that missed.** The scoreboard includes early misses on capture and late rounding, as well as the predeclared tests that held. Each follow-up uses its original mesh, endpoint and scoring rule.
8. **Most of the separate effects are already published, and we did not find that out by ourselves.** Two AI-assisted literature searches on 30 November 2026 turned up close relatives of nearly every effect below: merger of real 2D oscillons in off-axis collisions, capture into a radiating, shrinking orbit in another model, rotation sidebands, the split of angular momentum into a phase part and a pattern part, threshold suppression, and right-angle scattering. “Prior work” identifies the passages we checked, the sources known from an abstract or a search report, and the narrower question that remains.
9. **Who did this.** One person and AI models, with no physicist in the loop. All code was written by the models. See `AUTHORS.md`.

</details>

## What was observed

The observations below follow the baseline from a glancing collision to the last recorded turn. Core measurements use the stated aperture. The early capture controls and the long spin history cover different intervals.

Unless marked, both grids agree to the digits shown, with the 2/15 grid first.

| | Observation | Where |
|---|---|---|
| 1 | **Finite-time capture at five fixed speeds.** Each speed from 0.122877 through 0.123 retains at least 90% inside radius 16 at 2,400, 5,000, 10,000 and 20,000 on both primary meshes (2/15 and 0.10). The midpoint is 0.1229385. At the final observations the two meshes give 79.34–79.58 clockwise turns across these ten runs. All ten final images still show two distinct energy maxima at each of three smoothing widths. The baseline also remains localized through 2,400 after a 45° rotation, half-cell translation or both. | [Speed, phase and orientation tests](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md) · [Original collision recording](artifacts/orbs-overlap/two-orbiting/bench.md) |
| 2 | **Smooth inspiral.** In the binned energy maps the two maxima are 13.8 units apart at t = 1,000 and 4.4 apart at 80,000. A native-grid profile at 80,000 gives 4.48. The energy-weighted centres of the two halves are still about 5.95 apart. The rotation period falls from about 277 on the first lap after capture (268 at t = 1,000, where Figure 2 begins) to 211 at 80,000, when the core holds 13.8% of the launch angular momentum and 84.1% of the launch energy. | [Figure 2](figures/02-inspiral.png) · `two-twisted/LONG_RESULT.md` |
| 3 | **One carrier frequency, below the gap.** At t = 1,000, while it is still two lobes, the whole object oscillates at ω₀ = 1.6572. This rises to 1.6724 at 80,000 and 1.6774 at 4.12 million. | `two-twisted/MIDDLE_RESULT.md` |
| 4 | **Radiation at ω₀ + nΩ.** Ω is the rotation rate and line n has azimuthal order n (even n only). Lines below 1.8 are evanescent. At 80,000 the n = 6 line at 1.850 carries 90.3% of the outgoing angular momentum at r = 40 and n = 8 carries 9.3%. The n = 4 line at 1.791 does not propagate. | `two-twisted/MIDDLE_RESULT.md`, `inside-the-pill/bench.md` |
| 5 | **A full centre with little net angular momentum.** The centre amplitude is 99.9% of the maximum. Relative to r < 11.9, the disk r < 2 holds 0.1213% of the signed angular momentum at 80,000 and 0.1269% at 80,160. Its energy share rounds to 17.1% at both times. At 80,000 it contains 1.0885% of the integrated absolute spin density. Positive and negative local contributions partly cancel. A central velocity impulse propagates through every sampling ring. | [Figure 4](figures/04-phase-and-momentum.png) · [Signed and unsigned check](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md#signed-and-unsigned-central-spin) · [Second snapshot](notebook/workbook/opus/2026-11-30_two-twisted/middle_itself_1000_20000_80000.json) |
| 6 | **A quadrupolar phase pattern accounts for most of the measured spin.** For a dominant carrier, ω₀ ∂ₜ(A²) ≈ ∇·(A² ∇θ) gives slope 0.98 and correlation 1.000 over five sampled ages. The reconstruction uses the measured amplitude, carrier pitch and turning rate, a rigidly rotating pattern, a zero-flux boundary and a phase pinned at the centre. Its twofold strength inside radius 2 is 1.5% below the measured value at 80,000. The phase gradient accounts for 94–95% of signed spin and adding pattern rotation gives 99.8% at the late snapshots. Both quantities are extracted from the evolved field. | [Phase measurements and replay](artifacts/orbs-overlap/inside-the-pill/phase-leaves/RESULT.md) · [Reconstruction and boundary conditions](notebook/workbook/opus/2026-11-30_two-twisted/middle_leaves_solve.py) |
| 7 | **The two energy maxima become one** between t = 280,000 and 320,000. The object stays elliptical and keeps rotating. | `finding-the-sun/RESULT.md` |
| 8 | **Core spin and shape change smoothly through the grid cutoff.** The line reaches 1.80027011 at t = 1,151,908 on the 2/15 grid and 1.80015191 at t = 1,034,549 on the 0.10 grid. At those crossings the core holds 2.1% and 2.2% of launch angular momentum with width ratio 1.24. After ten turns it retains 99.905% and 99.892% of its crossing spin, and after a hundred, 99.06% and 98.93%. The flux measurement depends on the absorber and frequency (below). | [Threshold and receiver measurements](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md) |
| 9 | **Spin decay over a finite interval.** Fits of core angular momentum to t^−p from 400,000 to 1,600,000 give p = 0.568 and 0.573 on the two meshes, with RMS log residuals 0.0053 and 0.0051. From 100,000 to 400,000 both give about 0.74. The residuals measure fit quality. The lattice torque was measured at a later age, so the continuum exponent and asymptotic law remain open. | [Fits and held-out comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/RESULT.md) |
| 10 | **Endpoint of the 2/15 discrete run.** At t = 4,120,000, the core retains 77.5% of launch energy inside radius 16 and 0.99% of launch spin. Its width ratio is 1.157 and its frequency is 1.6774. It is still rotating in this symmetry-reduced, compensated-single-precision evolution. The measured grid torque contributes about 27% of the local spin loss at this age. The unrestricted continuum endpoint is unknown. | [Endpoint](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md) · [Late torque](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md) |
| 11 | **A reflection-symmetric oval oscillates over 6,000 units.** At age 1,200,000, both the field and its centred velocity were averaged with their reflections. This sets total spin to zero, removes other reflection-odd components and lowers the initial core energy by 0.51–0.52%. The resulting oval swaps axes 116 times on both grids (median intervals 51.8 and 51.7), reaches width ratios from 1.000 to 1.21 and retains 99.9% of its initial core energy. The matched rotating copies make 29.5 and 29.6 turns. Longer-time damping and a single-mode interpretation remain open. | [Preparations and controls](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/RESULT.md) |
| 12 | **Reducing the standing deformation shortens the switch interval.** The median intervals for full, half and quarter amplitudes are 51.81, 50.38 and 50.20 on 2/15, and 51.71, 50.32 and 50.12 on 0.10, over 6,000 units. The fine-grid final peak width ratios for half and quarter are 1.0748 and 1.0450. The half result fell below the predicted 1.08–1.12. The fourfold projection retains 99.95% of its starting core energy and the full angular average retains 99.97%. On the matched copies the half-strength preparation comes closest to four swaps per 360° rotation. All three standing strengths reproduce the rotating twofold energy-density profile with normalized radial overlaps above 0.999 in two early windows. The linear field mode and damping remain open. | [Full, half and quarter comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md#a-quarter-strength-oval) · [Matched clocks and radial profiles](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/oval-mode-check/RESULT.md#the-standing-and-rotating-clocks) · [Round controls](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md) |

Short paths: `two-orbiting`, `inside-the-pill` and `finding-the-sun` are under `artifacts/orbs-overlap/`; `two-twisted` is `notebook/workbook/opus/2026-11-30_two-twisted/`.

**How small is the outgoing fourfold line?** In the original 128 × 192 box the fourfold carrier accounts for 0.00239% and 0.00253% of net outward spin flux at radius 40, at t = 1,204,000 and 1,082,300 on the two grids. At these samples the frequency is about 0.00010 above each grid cutoff. A quiet outgoing-exterior calculation gives 0.00000674% and 0.00000667% using the measured source amplitude. A separate restart from age 1,400,000 in a 720-wide square with a gentler circular absorber measured 0.00384–0.00405% at radii 112–224 and frequency 1.800776, after 32,000 units of settling. The fitted incoming/outgoing amplitude ratio was 0.20. These are different frequencies, ages, apertures and boundary conditions. In the 480-wide comparison the distant signed flux even changed sign with absorber shape, while the three core spin-retention measurements agreed at 98.933–98.947% over 28,000 units. [Boundary tests and normalizations](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md#a-wider-room-changes-the-distant-reading)

**An analytic remark on row 8, not a simulation result.** In a quiet linear exterior the outgoing angular-momentum flux of azimuthal order n at fixed boundary amplitude scales as k^(2n) just above threshold, from the small-argument form of the Hankel function. For n = 4 that is k⁸. A line can cross the gap and carry almost nothing. This is the standard threshold behaviour of a multipole of order n and is not a new law. What is observed here is a line of an evolving oscillon passing through it.

**Also in the tree, not the headline.** A head-on pair in phase at speed 0.24 leaves at right angles to the incoming axis. Equivalently, one oscillon meeting a reflecting wall at 0.24 divides into two that run apart along the wall with 44.7% of the energy each. At 0.12 it opens into two lobes and recloses. A quarter-cycle phase offset sends 65.1% and 16.8% of the energy into the two outgoing lumps. None of this is new in kind: right-angle scattering of in-phase lumps is published for 2+1-dimensional Q-balls, phase-dependent outcomes for real 2D oscillons, and a reflecting wall is the same problem as a symmetric head-on pair by even reflection (see "Prior work"). See `artifacts/orbs-overlap/round-wall/bench.md` and `two-orbiting/bench.md`. The folder `2026-11-29_sieve-nests/fall/` is here because the wall code imports its solver; its own experiment uses a position-dependent wave speed and is a separate question.

The seed audit found one zeroed node in the original coarse 0.12 wall throw. Filling it preserved reclosure and reduced the largest coarse–fine difference in the middle-strip energy share from 11.22 to 0.99 percentage points over the recorded interval from first contact to 700. The fast 0.24 throw and all 50 Cartesian follow-ups cleared the seed cutoff. [Wall launch audit and replays](artifacts/orbs-overlap/round-wall/seed-centre/RESULT.md)

## Figures and film

![Finite-time outcomes at five fixed speeds, faster-neighbour clock tests, radial seed controls and standing-oval switch intervals.](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/capture-controls.png)

[Same-launch images at three times](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/same-launch.png) · [Numerical follow-up and replay](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md)

[Six-page figure PDF](figures/oscillon-figures.pdf) · [Figure captions, data and replay commands](figures/README.md) · [Six oscillations of the scalar field, 7-second film](figures/six-oscillations.mp4)

<details>
<summary>View the six original figures</summary>

![Figure 1. The original speed scan on the 0.10 grid. The two triangles mark the launches still localized at that survey's endpoint.](figures/01-launch-speed.png)

![Figure 2. Energy-maximum separation and rotation period up to the merger.](figures/02-inspiral.png)

![Figure 3. Ring spectrum at radius 40, orders 4 and 6 near the mass gap, and outgoing angular-momentum flux.](figures/03-radiation-spectrum.png)

The bump just above the mass gap follows the Hann-window sidelobe of the strong n = 6 line. Below the gap, n = 4 is still visible at ω = 1.7914 with either window tested.

![Figure 4. Oscillation-phase lead and signed angular-momentum density at time 80,000.](figures/04-phase-and-momentum.png)

![Figure 5. Angular momentum, its finite-interval fit and the fourth-sideband crossing on both grids.](figures/05-angular-momentum.png)

![Figure 6. Free releases of a full oval, a half oval and the angularly averaged core.](figures/06-standing-oscillation.png)

</details>

![Hubble’s NGC 1300 on the left and the simulated oscillon energy density on the right. In both, two arms curl away from the ends of a bright central bar.](figures/galaxy-and-oscillon.png)

*The resemblance is in the shape of the bar and its two curved arms. The panels have independent scales.* [Image notes and Hubble credit](figures/galaxy.md)

## Scoreboard

Predictions written before the run, as scored in the notes.

| Question | Held | File |
|---|---|---|
| Does the early orbit conserve angular momentum like a rigid pair? | 2 of 3 | `two-twisted/CALL.md` |
| Does the inspiral stop? (first attempt) | 3 of 6 | `two-twisted/LONG_CALL.md` |
| When do the two meet? (second attempt) | 0 of 3 | `two-twisted/LONG_CALL_2.md` |
| What is at the centre at 80,000? | 7 of 7 scorable | `two-twisted/MIDDLE_CALL.md` |
| What happens when n = 4 crosses the gap? | 5 of 5 | `finding-the-sun/CROSSING_CALL.md` |
| Do five nearby launches capture? | 2 of 5 | `capture-and-spin/CALL.md` |
| Does capture strengthen toward the baseline in the six-speed scan? | 3 of 4 | `edge-sun-and-flux/PREDICTIONS.md` |
| Does the round core survive, and how does half an oval ring? | 2 of 3 | `edge-sun-and-flux/PREDICTIONS.md` |
| Do the common-clock shifts and the faster launch follow the predictions on 0.10? | 4 of 4 | [Clock calls](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/PREDICTIONS.md) |
| Do the midpoint, cross-grid classification, translation and quarter-oval predictions hold? | 3 of 4 | [Calls and scores](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md#scoring-the-advance-calls) |
| Does filling the seed centre restore the 0.08 baseline through 2,400? | 1 of 1 | [Follow-up call](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/FOLLOWUP.md) |
| Does one oscillon stick to a floor? | 1 of 6 | `sieve-nests/fall/CALL.md` |
| What does a wall do to one oscillon? | 1 of 5 | `sieve-nests/wall/CALL.md` |

Other prediction files (`two-orbiting/CALL.md`, `inside-the-pill/CALL.md` and `RING_CALL.md`, `finding-the-sun/CALL.md`, `round-wall/CALL.md`) are scored on their own result pages and are not tallied here. `boundary-and-oval/CALL.md` is answered in its result page without a tally.

The proposal that the object would shed its remaining angular momentum quickly and become round when n = 4 opened was tested and did not happen.

## Open questions and next tests

- **Capture width and encounter phase.** Resolve speed differences below 0.00003075, with smooth radial seeds, multiple meshes and spatial operators. Track separated outgoing lobes, a localized pair, merger and dispersal over common increasing horizons. At 80,000 the known rotating baseline retains 84.1% of launch energy inside radius 16, so a fixed 90% threshold eventually rejects a localized object. Map impact parameter and both common and relative phase. An outgoing oscillon can carry less rest energy than it had on launch. [Phase and localization measurements](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md)
- **Continuum spin loss.** Compare rotation-averaged stock, flux and grid torque at three or more spacings, with an independently varied time step and spatial operator. Compare at matched core energy and quadrupole amplitude as well as matched age. Unrestricted runs with odd perturbations can test longer growth times.
- **Radiation and shape.** Calibrate the incoming wave and the absolute flux floor at matched fourfold frequency, ring and absorber. Follow the complex quadrupole over decreasing deformations of the same background and longer times to resolve damping and mode content.

## Prior work

Two AI-assisted literature searches were run against the observations above on 30 November 2026. One could see only search-result snippets. The other read full texts and returned sections, figures and equations. We checked the sources marked **opened** in the paper’s text or figures. **Abstract opened** records an abstract-only check. **Reported** identifies a result carried over from the search report.

**The same real scalar model.** Wang, Xie and Zhou, “Excited oscillons: cascading levels and higher multipoles” (arXiv:2210.04969, Phys. Rev. D 108, 025006), examine several couplings. Figure 3 compares radially symmetric configurations at g = 0.48, 0.52, 0.56, 0.60 and 0.64. Figure 4 fits the lifetime of each radial excitation level over its sampled coupling range. Their separate prepared, phase-winding multipole examples at g = 0.64 have lifetimes of order 10⁴, 10³ and 10² for angular orders 1, 2 and 3 before breaking into lumps. The authors suggest collisions as a possible way to make these states. Their simulations start with the multipole profile and report its lifetime. Angular-momentum loss from a collision remnant lies outside that calculation. [Radial coupling survey, figures 3–4](https://arxiv.org/pdf/2210.04969#page=9) · [Prepared multipoles, section 4](https://arxiv.org/pdf/2210.04969#page=15)

**Closest conceptual relative of the merged oval.** Desyatnikov, Buccoliero, Dennis and Kivshar describe a vortex-free, rotating elliptical light beam with transverse phase proportional to XY. In their low-power simulations of a saturable medium, weak radiative tails carry little power and enough angular momentum for the beam to round slowly. That pairing of an oval and quadrupolar phase flow closely resembles our remnant. Their complex optical envelope evolves along the propagation axis, whereas our real scalar field evolves in time. [Suppression of Collapse for Spiraling Elliptic Solitons, including figure 5](https://doi.org/10.1103/PhysRevLett.104.053902)

**Off-axis collisions of real 2D oscillons.** Hindmarsh and Salmi, "Numerical investigations of oscillons in 2 dimensions" (arXiv:hep-th/0606016, Phys. Rev. D 74, 105005; opened) collide oscillons in the 2D φ⁴ and sine-Gordon models. Their off-axis collision (offset 5, in a set-up with speed 0.5) gives an attractive deflection of about 20°, and head-on outcomes depend on relative phase. In their 2008 follow-up, “Oscillons and domain walls” (Phys. Rev. D 77, 105025), two oscillons merge at speed about 0.2 and offset 5. Spiral waves carry energy away, and the remaining core deforms. Salmi’s Leiden thesis describes deflections approaching a right angle. At offset 11 the pair scatters at speed about 0.10. In a separate run at the same offset, it merges at about 0.09 and leaves one localized energy peak. The three snapshots per run leave the number of orbits before merger and the subsequent rotation of the core open. **Merger of real oscillons from an off-axis collision is therefore already published.** [2008 paper, §VI and Fig. 11](https://arxiv.org/pdf/0712.0614#page=8) · [Salmi’s thesis (2008), §5.5 and Figs. 5.11–5.12, pp. 154–156](https://catalogue.leidenuniv.nl/view/delivery/31UKB_LEU/12531091160002711/13531135740002711#page=165)

**Capture into an orbit that radiates and shrinks.** Piette, Schroers and Zakrzewski, "Dynamics of baby Skyrmions" (arXiv:hep-ph/9410256; opened) find that baby Skyrmions in the attractive channel "may be captured into a bound orbit". The centres trace ellipse-like paths that shrink as energy is radiated (their figure 8: speed 0.1, impact parameter 12), and the authors say the final state is not clear. That model has three constrained fields and topological solitons. Hou, Saffin, Xie and Zhou, "Charge-swapping Q-balls in a logarithmic potential and Affleck-Dine condensate fragmentation" (arXiv:2202.08392, JHEP 07 (2022) 060; opened) scan impact parameter and speed for a Q-ball meeting an anti-Q-ball in a complex field. One outcome is a single charge-swapping Q-ball in which the positive and negative charges rotate around each other. Battye and Sutcliffe, "Q-ball dynamics" (arXiv:hep-th/0003252; opened) note a merged Q-ball that carries angular momentum because the collision was not head-on.

**Rotation sidebands and where the angular momentum sits.** Almumin, Heeck, Rajaraman and Verhaaren, "Slowly rotating Q-balls" (arXiv:2302.11589; opened) give the perturbation of angular order M the time dependence e^(−i(ω+Mμ)t), where μ is the rotation rate. The rule ω₀ + nΩ in row 4 has the same structure. DeVries, Vassallo and Verhaaren, "Understanding the quantized angular momentum of rotating Q-balls" (arXiv:2602.15196; opened) write the angular momentum of a rotating Q-ball as a term in the phase gradient plus a term in the rotation of the pattern, which is the split used in row 6. The search also reported Recati, Zambelli and Stringari (arXiv:cond-mat/0007152), quadrupolar irrotational flow in a rotating condensate, and Lubk and co-workers (arXiv:1412.1943), phase recovered from intensity through the same continuity equation. All of these are complex fields. The k^(2n) threshold factor is textbook.

**Long life and ellipticity.** Hindmarsh and Salmi (2006; opened) follow a round φ⁴ oscillon for 4.5 × 10⁶ time units, and find that an elliptical perturbation with no rotation decays, with an exponential fit drawn through it.

**Head-on collisions.** Axenides, Komineas, Perivolaropoulos and Floratos, "Dynamics of nontopological solitons: Q balls" (arXiv:hep-ph/9910388; abstract opened) show that right-angle scattering persists for Q-balls in two dimensions. Battye and Sutcliffe (opened) show in-phase Q-balls at speed 0.4 leaving at right angles, out-of-phase ones drifting apart, and charge passing from one to the other at intermediate phases. Campos, Manton and Mohammadi, "Collision dynamics of false-vacuum oscillons" (arXiv:2605.12633, JHEP 08 (2026) 109, sections V.2 and V.4 opened) find reflection, crossing and excited oscillons in 1+1 dimensions, where rotation cannot arise.

**Bound states, resonance windows and long-lived tuned launches.** Blaschke, Romańczukiewicz, Sławińska and Wereszczyński, “Oscillons from Q-balls through renormalization” (arXiv:2410.24109, section IV opened), use a two-Q-ball initial profile to produce a modulated two-oscillon bound state in one spatial dimension. Honda and Choptuik, “Fine structure of oscillons in the spherically symmetric φ⁴ Klein-Gordon model” (arXiv:hep-ph/0110065, Phys. Rev. D 65, 084037, figures 4–7 opened), resolve 125 lifetime resonances by varying one spherical bubble’s initial radius in three dimensions. Figure 5 resolves three peaks between radii 2.27 and 2.29. Figure 7 shows logarithmic lifetime scaling near one resonance. An outside AI review of this page on 30 November 2026 identified both papers. Campos, Manton and Mohammadi (above) track 17 crossing windows as collision speed varies in one dimension. These examples show why five sampled speeds in our two-dimensional collision leave room for other outcomes between them. [Blaschke et al., section IV](https://arxiv.org/html/2410.24109v2#S4) · [Honda and Choptuik, figures 4–7](https://laplace.physics.ubc.ca/Group/Papers/PRD-65-084037-2002.pdf#page=5) · [Campos et al., section V.4](https://arxiv.org/html/2605.12633v1#S5.SS4)

**What may still be new, narrowly.** Neither search found, and we have not found:

1. The whole sequence in a single real scalar field: two round oscillons in phase, a persistent rotating pair, hundreds of rotations of smooth inspiral, one maximum, and a rotating elliptical oscillon followed past four million time units. The object is not the phase-winding multipole of Wang, Xie and Zhou: its centre is full, it oscillates on one carrier to within a small quadrupolar lead, and the shape rotates at Ω ≈ 0.03, about 2% of ω₀.
2. The measured account for that object: which sidebands carry the angular momentum, the phase-plus-pattern closure to 99.8%, and the budget through the n = 4 crossing.
3. The finite-time standing deformation of the mirror-projected remnant (rows 11–12). Both field and velocity are projected, changing the energy and the modes present. A full, half and quarter deformation on the same fourfold background each oscillates over 6,000 time units. The damping time and normal-mode interpretation remain open.

Published work already describes sidebands, quadrupolar phase flow, threshold suppression, right-angle scattering and phase-dependent transfer. Wang, Xie and Zhou’s lifetime fits describe radially symmetric excitation levels within their sampled couplings. Extrapolating those trends to the lifetime of a collision-produced rotating remnant at g = 1.44 is unjustified. In a separate calculation at our parameters, the round oscillon was followed for four million time units under radial symmetry. [Wang et al., figure 4](https://arxiv.org/pdf/2210.04969#page=9)

**How far this check goes.** The checks cover the sections and figures identified above. For Wang, Xie and Zhou we checked the radial coupling figures, the prepared multipole examples and Appendices A–C directly. For Hindmarsh and Salmi (2006) we checked quoted passages, and §5.5 and both collision figures of Salmi’s thesis directly. Zhou’s review (arXiv:2411.16604; Rept. Prog. Phys. 88, 046901, 2025) discusses spinning oscillons in two paragraphs of its section on composite oscillons, citing Wang, Xie and Zhou and vector-field oscillons. Of the oscillon collisions it cites, we opened Amin and Mou (arXiv:2009.11337; JCAP 02 (2021) 024): their collisions are head-on and three-dimensional, and they note that off-axis collisions would affect the merger. We also opened the abstracts of two real-field collision papers the second search reported. In Xue et al. (arXiv:2510.01597), oscillons in slow collisions bounce or merge depending on their relative phase. In Helfer, Lim, Garcia and Amin (arXiv:1802.06733; Phys. Rev. D 99, 044046, 2019), head-on collisions of self-gravitating real scalar solitons can leave an excited, aspherical remnant. In other fields, Schwabe, Niemeyer and Engels (arXiv:1606.05151; Phys. Rev. D 94, 043513, 2016) write that in three-dimensional Schrödinger–Poisson mergers “for non-zero angular momenta, the otherwise spherical cores become rotating ellipsoids”. They leave further analysis to future work and describe the final states as roughly spherical. Siemonsen and East (arXiv:2302.06627; Phys. Rev. D 107, 124018, 2023) form rotating boson stars only from mergers close to out of phase, and their in-phase merger loses its orbital angular momentum. Buryak et al. (Phys. Rev. Lett. 82, 81, 1999) show optical solitons spiralling around each other, and Minzoni et al. (Physica D 301–302, 59, 2015) a prepared elliptical beam that sheds its angular momentum and ends round. Recati et al. and Lubk et al., cited above, have now been opened as well. None of these reports a rotating bar formed by an off-axis merger in a single real scalar field. A search that finds nothing is not evidence that nothing exists.

## What is here and what is not

The folder layout is the working tree the code was written in, kept as it was so that every relative import and data path still resolves. Folder and file names use the lab's own words.

- **Included files.** The code, calls, scores, figures, films and compact recordings include both restart seeds for the late spin balance. The `figures/` directory contains the small display inputs needed to reproduce all six numbered figures and the scientific film.
- **Lean proofs.** `lean/` holds five Lean 4 files with 91 theorems and lemmas and no `sorry`. They cover the rescaling to g = 1.44, the ω₀ ± nΩ identity for an ideal rotating pattern, the relation between standing and rotating twofold patterns, and the free-wave dispersion bounds. Nothing measured is proved. [What is proved and what is not](lean/README.md)
- **Not here:** the large run arrays (full field states and dense recordings, about 6.5 GB). Their SHA-256 fingerprints are in `two-twisted/RUN_DATA.sha256` and `capture-and-spin/raw-data.sha256`, and the commands that regenerate them are in each result page.
- **Removed for sharing:** people's names, quoted conversation, and absolute file paths. Identifiers that carried a name were renamed the same way in every file.

Exported from commit 4aa2f652 of the private working repository. The `boundary-and-oval` folder was added later the same day from commit fcb29ad6. The speed scan, round and half-oval releases, corrected film and dense spin accounting were added from local commit e16beefd. Their advance calls were sealed at 10570276.

The review follow-up is archived at working commit `281f4328`. Its 180 compact recordings include both full-plane evolution operators, incoming-phase tracks, the mesh and seed controls, and the quarter-strength oval. [Follow-up and figures](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md)

## Reproducing

Original environment: macOS arm64, Python 3.14, NumPy 2.4.2, SciPy 1.17, Matplotlib 3.10.8, a C compiler with OpenMP, and Apple Metal for the accelerated path.

**Runs from this folder as it is.** In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/`:

    python3 -B score_nearby.py
    python3 -B spin_budget.py --packed
    python3 -B spin_figure.py
    python3 -B ../figure.py 4120000

These rebuild the nearby-launch scores, both angular-momentum budgets, both fits and two figures from the compact recordings. Rerun from this copy after the names were removed, they rewrote every output byte for byte.

In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/oval-mode-check/`, `python3 -B spin_shape.py --out /tmp/oscillon-spin-shape` reproduces the spin plot and numerical fits. `python3 -B compare.py --out /tmp/oscillon-oval-comparison.json` compares the standing and rotating clocks and radial profiles. Both commands read the supplied measurements. [Data, definitions and coverage](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/oval-mode-check/RESULT.md#recompute-from-the-supplied-measurements)

In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/`:

    python3 -B score.py
    python3 -B figure.py

These rebuild the scores and the figure for the wider-box repeat and the zero-spin oval from their compact recordings. Rerun from this copy, they also rewrote both outputs byte for byte.

**New follow-up.** In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/`, `python3 -B score.py` and `python3 -B figure.py` rebuild the numerical scores and chart. All new evolutions can be rerun from the compact package, including both ten-turn windows. The result page gives the commands and the independent double-precision check. Fresh executions from this copy reproduced all ten speed-scan and peak-map files, five shape recordings, two spin recordings, the independent native audit, the combined score and the chart byte for byte.

**Clock and capture controls.** In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/`, `python3 -B measure.py` and `python3 -B figure.py` reproduce the new scores and both figures from the compact records. New `Experiment` configurations use an even quadratic continuation through the seed centre. Named replay cases keep their archived settings. Use `--cases smooth-baseline` with `launch.py` for the regularized baseline. The result page gives the full evolutions, the centred radial seed audit and the separate double-precision solver. [Commands and inputs](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/RESULT.md#reproducing-the-measurements)

**Needs the run arrays regenerated first.** The scorers in `two-twisted/` and `sieve-nests/` read the large arrays. With those arrays lent to this copy, 19 scripts were rerun after the names were removed: all 12 JSON files they write (1,561 values) came out identical to the committed ones, and 11 figures were redrawn. The commands are at the foot of each result page.

Replay verification for the older work covers the scoring and rendering commands described above. The six-beat film was re-rendered with its corrected caption using the original archived fields.

The original six figures, PDF, scientific film and galaxy comparison are recorded at graphics checkpoint `cc359519`. Checkpoint `a621f403` adds the angular-order comparison and single-tone control to Figure 3 and the PDF. Rendering the current bundle reproduced all nine outputs byte for byte. [Figure replay commands](figures/README.md#reproducing-the-figures-and-film)

## Words used in the notes

The notes and figure titles were written in working language. This is the key.

| In the notes | Meaning |
|---|---|
| bubble | oscillon |
| hum, pitch, note | oscillation, and its angular frequency |
| swing | amplitude |
| clock | oscillation phase |
| door, open water, cutoff | the mass gap at 1.8, where free waves begin to propagate |
| pill, bar, purple | the merged elliptical oscillon |
| turning, lap | rotation of the shape, and its period |
| spin | angular momentum |
| leaves, lead | the quadrupolar pattern in the oscillation phase |
| fourfold, sixfold | azimuthal order 4, 6 |
| rung, ladder | the lines at ω₀ + nΩ |
| sun | a round oscillon with no rotation |
| room, sponge | the simulation box, the absorbing layer |
| microphone, receiver, ring | a circle of sampling points |
| tap | a small velocity impulse at the centre |
| flat water | uniform wave speed |
| call, seal | a prediction, and its commit before the run |
| mark | a checkpoint time |
| grid f, grid h | spacing 2/15, spacing 0.10 |

The notes are written in the first person by the model that did the work and sometimes call a model "he".

## Added Dec 1, 2026: an oval made of two parts turning opposite ways

`lean/OurMath/Staircase.lean` adds six theorems about an ideal oval whose twofold part is the sum of two ovals turning opposite ways, with strengths A and B. Its quadrupole then goes round an ellipse, sweeping equal areas about the ellipse's centre in equal times at a rate set by B² − A². So with any net turning (A ≠ B) the oval is never perfectly round and its axis never turns back: it lingers while the oval is long and turns fastest while it is nearly round. With A = B, the ideal case of the reflection-averaged zero-spin oval in row 11, it sweeps nothing and is perfectly round at φ = π/2, where its axes swap. These are statements about the two-part sum only, not about the field, and apart from the two ends (a purely rotating oval and the zero-spin oval) no run in this package has such a mix. Built as in `lean/README.md`, `lake env lean axioms.lean` now prints 97 lines that match `axioms.txt`, each resting only on `propext`, `Classical.choice` and `Quot.sound`.

## Added Dec 1, 2026: a tenth of the spin, turning in bursts

Arasto M., working with Astra 6.2, made a copy of the merged oval with one tenth of its core angular momentum and let it evolve freely. The inputs are this package's own age-1,200,000 fields in `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/`, byte for byte. With R the left-right reflection, the copy starts from u′ = 0.55 u + 0.45 R(u) and p′ = 0.55 p + 0.45 R(p). That is the reflection used for row 11's zero-spin oval, with unequal weights. Reflection reverses angular momentum, so the one-tenth spin is set by the preparation, not found, and the copy keeps 99.49–99.50% of the core energy. The preparation also changes other reflection-odd parts of the field. What was measured is how the copy turns afterwards: over 800 time units, in double precision with a separately written C++ solver, on both grids and once more with a nine-point Laplacian at half the time step.

Its long axis kept turning clockwise and never turned back, but it turned in bursts. Half of its angular travel fell in under 8% of the time. The original spreads its turning evenly.

| Grid and update | Period, original | Period, 10% copy | Half the turning took, original | Half the turning took, 10% copy |
|---|---|---|---|---|
| f, five-point | 203.11 | 207.38 | 49.92% | 7.75% |
| h, five-point | 202.80 | 207.00 | 49.96% | 7.83% |
| f, nine-point, half time step | 203.15 | 207.38 | 49.94% | 7.79% |

The long axis is half the phase of Q = ⟨M⟩/⟨I⟩, where M = ∫ e (x + iy)² and I = ∫ e (x² + y²) over the disk of radius 16, e is the energy density and ⟨ ⟩ is an average over one carrier period. The share is the smallest fraction of the sampled time that holds half the angular travel, and it falls in several bursts each turn. At its roundest the copy reached a width ratio of 1.022 to 1.023. Measuring at radius 8, doubling the averaging window or sampling half as often gives 7.74% to 7.98%. The prediction in the archive, written before the runs, was that the period would stay roughly the same while the turning became uneven. The period grew by about 2.1%. This is a finite-time measurement in prepared states. Whether an unprepared merger ever turns this way, and what happens after 800 units, are open.

As a control, the same C++ solver reproduced this package's recordings: the rotating oval's Q to within 8.2 × 10⁻⁷ over 800 units on grid f and 6.7 × 10⁻⁸ over 80 units on grid h, and the zero-spin oval's to within 5.7 × 10⁻⁸ over 80 units on both. In the other direction, the GPU solver that `boundary-and-oval/oval.py` uses repeated the grid-f 10% run to within 6.0 × 10⁻⁷ in Q.

The Staircase section above says that, apart from its two ends, no run in this package had a mix of two opposite turnings. This run is one. For the ideal two-part oval, the equal-areas law means half the turning takes a share (2/π)·atan(r) of the time, where r is the ratio of the quadrupole's smallest size to its largest. That step is an integration and is not in the Lean file. Reading r as the smallest measured |Q| over the largest gives 0.115 to 0.117 across the three runs, and the law gives 7.3% to 7.4%. A least-squares fit of Q to two terms turning opposite ways at one steady rate leaves a 7.4% to 7.5% RMS residual and gives r = 0.128 to 0.130, or 8.1% to 8.2%. The measured 7.75% to 7.83% lies between the two readings.

Arasto M.'s archive is included unchanged in `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/tenth-spin/`, with its scripts, prepared fields, tracks and checksums. It is copyright Arasto M., under the same terms as this package. Its `README.txt` gives the commands that remeasure and rerun it, and `staircase_fit.py` in the same folder repeats the comparison above.

## Added Dec 1, 2026: three later packages

- [oscillon-vortex-scattering](https://github.com/karlijoyj-web/oscillon-vortex-scattering) sends this study's spinning oval past a moving vortex in a second, complex field. With the same speed, lane and vortex, an oval spinning clockwise splits and leaves one part at the vortex, and one spinning counterclockwise stretches and recovers.
- [oscillon-phased-array](https://github.com/karlijoyj-web/oscillon-phased-array) puts four oscillons of this equation at the corners of a square, with their oscillations staggered by a quarter period. The recoil from their radiation reverses every half wavelength of spacing. In the December 4 two-core study, changing the initial phase lead reverses the recoil between launches. A brighter pair keeps moving left after its separation starts to close. [Two-core measurements and movie](https://github.com/karlijoyj-web/oscillon-phased-array/tree/main/swimming-pair)
- [rotating-oscillon-3d](https://github.com/karlijoyj-web/rotating-oscillon-3d) moves to three dimensions. Two round oscillons pass off-center and merge into one bright-centered oval, whose long axis makes 167 full rotations. A single round oscillon given a twist, with no collision at all, turns at nearly the same rate. In the December 4 follow-up, a weakly twisted isolated core gains angular momentum while its radiation carries the opposite sign outward. Two solvers measure the transfer. [Isolated-core measurements](https://github.com/karlijoyj-web/rotating-oscillon-3d/tree/main/isolated-spin)
