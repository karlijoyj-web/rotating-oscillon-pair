# Two oscillons that capture, merge and spin down

Numerical observations in a 2+1-dimensional real scalar field with a φ⁶ potential. November 2026. Not peer reviewed.

In this simulation, two round pulses of energy skim past each other, get caught in orbit, and merge into a spinning oval.

![Hubble’s NGC 1300 on the left and the simulated oscillon energy density on the right. In both, two arms curl away from the ends of a bright central bar.](figures/galaxy-and-oscillon.png)

*The resemblance is in the shape of the bar and its two curved arms. The panels have independent scales.* [Image notes and Hubble credit](figures/galaxy.md)

[**Watch the pair rotate**](artifacts/orbs-overlap/two-orbiting/one-recorded-lap.gif) (one recorded lap from earlier in the run) · [Watch the glancing encounter from launch](artifacts/orbs-overlap/two-orbiting/two-orbiting.mp4)

## What failed and what is weak

1. **Two sampled speeds capture for at least 5,000. Only the baseline has the four-million-unit history.** In the original five-neighbour test, changing the impact parameter or speed by ±1%, or the relative phase by 5°, led to escape in all five cases. Three had been predicted to capture. A second speed scan found a capture at 0.1% below baseline. It retained 97.55% of the launch energy inside radius 16 at 2,400 and 96.82% at 5,000. At 0.1% above baseline the pair left after 2.52 turns. Both signs at 0.25% and 0.5% also escaped. The number of turns increased toward the baseline from both sides at the sampled speeds. The edges and connectedness of a capture band remain unknown. The baseline escaped on spacing 0.20 and captured on 2/15 and 0.10. The new speed scan used 0.10 only. [Measured follow-up](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md)

   Hindmarsh and Salmi (2008, below) report slower off-axis mergers in a quartic model. Here the 1%-slower sextic pair went around once and separated. Independent peak tracking gives 1.044 turns from time 100 to 510, including 0.822 between 160 and 420. The closest separation of the two smoothed peaks was about 10.6 units. The earlier value near 5 used overlapping centroid disks. A doubled box let both outgoing lobes pass the original wall, each still carrying 49.2% of the launch energy at 1,300. The other four original neighbours have the smaller-box result only. The remaining original turn counts are 0.45 for 1% wider impact, 0.61 for 1% faster, 0.95 for 1% tighter impact and 1.62 for a 5° phase offset. A return from outside the larger box remains open. [Boundary comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/RESULT.md)
2. **The square grid contributes about 27% of the late spin loss.** The original sparse budget left 28.1% of the last ten turns’ loss unexplained. A continuous replay of that interval and ten fresh turns from the 4,120,000 checkpoint found 27.94% and 27.78% beyond the circular stress and annular storage, using matched one-rotation averages. On the same two intervals the discrete boundary flux accounts for 72.82% and 72.98% of the core loss. An independently measured nonlinear lattice torque accounts for 27.16% and 27.06%. The full discrete residual is below 0.04% of the loss in each window. The closure residual measures the accounting of the discrete evolution. The lattice also changes the source that emits the radiation. Recovering the continuum rate requires refinement of the evolution itself. The earlier long-interval budget closed to about 0.1% around the opening. [Ten-turn balance](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md)
3. **The longest run is on one grid.** The 2/15 grid reaches 4,120,000 and the 0.10 grid reaches 1,600,000. The fourfold frequency reaches the continuum reference of 1.800 at 1,018,000 and 968,000, respectively. Each grid opens to propagation at its own slightly higher frequency and later time (row 8).
4. **Most of the long run is single precision in a symmetry-reduced sector.** After t = 120,000 and 100,000 the runs use a GPU path with compensated single precision in the half-turn-symmetric sector. It was checked against the double-precision full-plane solver over the overlapping windows (relative difference in core angular momentum at most 2.15 × 10⁻⁷) and again for 4,000 units at t = 1.2 million. A deliberate symmetry-breaking kick was followed for about 100 rotations only. This sector enforces half-turn symmetry and excludes odd angular perturbations. Their long-term stability is open.
5. **Both models used the same integrator for the orbit.** Agreement between their measurements checks the measurement code. The integrator itself is checked only against itself: two grid spacings, and CPU double against GPU single. Only the wall experiment was run with two separately written solvers.
6. **The "written before the data" claims cannot be checked from this folder.** Each prediction file was committed to a private repository before its run existed, and the commit hashes are quoted in the notes. That history is not published.
7. **Predictions that missed.** They are listed with the ones that held under "Scoreboard" below. The misses outnumber the hits on every question about where the system was heading.
8. **Most of the separate effects are already published, and we did not find that out by ourselves.** Two AI-assisted literature searches on 30 November 2026 turned up close relatives of nearly every effect below: merger of real 2D oscillons in off-axis collisions, capture into a radiating, shrinking orbit in another model, rotation sidebands, the split of angular momentum into a phase part and a pattern part, threshold suppression, and right-angle scattering. We then opened the cited passages of nine of those papers ourselves and have not opened the rest. "Prior work" says which is which, and what, narrowly, may still be new.
9. **Who did this.** One person and AI models, with no physicist in the loop. All code was written by the models. See `AUTHORS.md`.

## The system

A real scalar field u(x, y, t) with c = 1:

    u_tt = ∇²u − 3.24 u + 0.30 u³ − 0.03 u⁵

so V(u) = 1.62 u² − 0.075 u⁴ + 0.005 u⁶ and the mass is m = 1.8. Free waves propagate only at angular frequencies above 1.8.

Scaling x and t by 1.8 and writing u = √21.6 ϕ gives ϕ_tt − ∇²ϕ + ϕ − 2ϕ³ + 3gϕ⁵ = 0 with **g = 1.44**. The algebra is checked in Lean (`lean/OurMath/OrbitAlgebra.lean`). This is the model of Wang, Xie and Zhou (equation 2.6 of the arXiv version), who study g = 0.60 and 0.64. All numbers below are in the unscaled units; multiply times by 1.8 for units of 1/m.

The round oscillon in this model has centre amplitude about 3.1 and frequency about 1.66 to 1.68, roughly 0.93 m.

**Numerics.** Explicit leapfrog finite differences on a uniform grid, spacing 2/15 or 0.10, time step one quarter of the spacing. The box is 128 by 192 with absorbing strips at the edges. On the grid the propagation threshold is 2 asin(0.9 δt)/δt, which is 1.80027 and 1.80015 for the two spacings.

**The launch.** Two identical radial profiles start at (5.945, 20) and (−5.945, −20), moving toward each other along opposite vertical directions. The input Lorentz boost parameter is 0.123 and the impact parameter is 11.89. The boost samples the radial field and its derivative on a tilted rest-frame time slice. The two clocks initially have the same phase. Changing speed can change the common phase at first encounter even at zero relative phase. Launch energy is about 1100.4 and angular momentum about −804. [Initial fields](artifacts/orbs-overlap/two-orbiting/collide.py) · [Boost and radial history](notebook/workbook/opus/2026-11-29_sieve-nests/wall/throw.py)

## What was observed

Two round oscillons launched past each other on a glancing path capture each other, rotate as a bound pair, merge into a single elliptical oscillon without a hard collision, and keep rotating past four million time units. A second nearby launch stayed bound through 5,000. At the longest run’s endpoint, outgoing waves and a measured numerical torque both contribute to the loss of angular momentum. This folder holds the code, recordings, predictions and scores.

Unless marked, both grids agree to the digits shown, with the 2/15 grid first.

| | Observation | Where |
|---|---|---|
| 1 | **Finite-time capture in the original speed scan.** On the 0.10 grid, the baseline and the 0.1%-slower launch retain 97.59% and 97.55% of launch energy inside radius 16 at 2,400. Each turns 8.42 times from t = 100. The slower launch reaches 5,000 with 96.82% and 18.45 turns. These are finite-time localization and rotation diagnostics. | [Speed scan](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md) · [Collision recording](artifacts/orbs-overlap/two-orbiting/bench.md) |
| 2 | **Smooth inspiral.** In the binned energy maps the two maxima are 13.8 units apart at t = 1,000 and 4.4 apart at 80,000. A native-grid profile at 80,000 gives 4.48. The energy-weighted centres of the two halves are still about 5.95 apart. The rotation period falls from about 277 on the first lap after capture (268 at t = 1,000, where Figure 2 begins) to 211 at 80,000, when the core holds 13.8% of the launch angular momentum and 84.1% of the launch energy. | [Figure 2](figures/02-inspiral.png) · `two-twisted/LONG_RESULT.md` |
| 3 | **One carrier frequency, below the gap.** At t = 1,000, while it is still two lobes, the whole object oscillates at ω₀ = 1.6572. This rises to 1.6724 at 80,000 and 1.6774 at 4.12 million. | `two-twisted/MIDDLE_RESULT.md` |
| 4 | **Radiation at ω₀ + nΩ.** Ω is the rotation rate and line n has azimuthal order n (even n only). Lines below 1.8 are evanescent. At 80,000 the n = 6 line at 1.850 carries 90.3% of the outgoing angular momentum at r = 40 and n = 8 carries 9.3%. The n = 4 line at 1.791 does not propagate. | `two-twisted/MIDDLE_RESULT.md`, `inside-the-pill/bench.md` |
| 5 | **A full centre with almost no angular momentum.** The centre amplitude is 99.9% of the maximum. The disk r < 2 holds 0.1213% of the signed angular momentum inside r = 11.9 at t = 80,000 and 0.1269% at t = 80,160. Its energy share rounds to 17.1% at both instants. A velocity impulse placed at the centre propagates out through every sampling ring. | [Figure 4](figures/04-phase-and-momentum.png) · [Second snapshot](notebook/workbook/opus/2026-11-30_two-twisted/middle_itself_1000_20000_80000.json) |
| 6 | **Angular momentum sits in a quadrupolar phase pattern.** With u ≈ A cos(ω₀t + θ), the relation ω₀ ∂ₜ(A²) = ∇·(A² ∇θ) holds with nothing fitted (slope 0.98, correlation 1.000 over five times). Solved from the amplitude map alone it reproduces the phase pattern to 1.5% at 80,000. The phase gradient gives 94 to 95% of the angular momentum, and adding the rotation of the pattern gives 99.8%. | `two-twisted/MIDDLE_RESULT.md`, [Phase measurements and replay](artifacts/orbs-overlap/inside-the-pill/phase-leaves/RESULT.md) |
| 7 | **The two energy maxima become one** between t = 280,000 and 320,000. The object stays elliptical and keeps rotating. | `finding-the-sun/RESULT.md` |
| 8 | **Core spin and shape change smoothly through the grid cutoff.** The line reaches 1.80027011 at t = 1,151,908 on the 2/15 grid and 1.80015191 at t = 1,034,549 on the 0.10 grid. At those crossings the core holds 2.1% and 2.2% of launch angular momentum with width ratio 1.24. After ten turns it retains 99.905% and 99.892% of its crossing spin, and after a hundred, 99.06% and 98.93%. The flux measurement depends on the absorber and frequency (below). | [Threshold and receiver measurements](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md) |
| 9 | **Spin decay over a finite interval.** Fits of core angular momentum to t^−p from 400,000 to 1,600,000 give p = 0.568 and 0.573 on the two meshes, with RMS log residuals 0.0053 and 0.0051. From 100,000 to 400,000 both give about 0.74. The residuals measure fit quality. The lattice torque was measured at a later age, so the continuum exponent and asymptotic law remain open. | [Fits and held-out comparison](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/RESULT.md) |
| 10 | **Endpoint of the 2/15 discrete run.** At t = 4,120,000, the core retains 77.5% of launch energy inside radius 16 and 0.99% of launch spin. Its width ratio is 1.157 and its frequency is 1.6774. It is still rotating in this symmetry-reduced, compensated-single-precision evolution. The measured grid torque contributes about 27% of the local spin loss at this age. The unrestricted continuum endpoint is unknown. | [Endpoint](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md) · [Late torque](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md) |
| 11 | **A reflection-symmetric oval oscillates over 6,000 units.** At age 1,200,000, both the field and its centred velocity were averaged with their reflections. This sets total spin to zero, removes other reflection-odd components and lowers the initial core energy by 0.51–0.52%. The resulting oval swaps axes 116 times on both grids (median intervals 51.8 and 51.7), reaches width ratios from 1.000 to 1.21 and retains 99.9% of its initial core energy. The matched rotating copies make 29.5 and 29.6 turns. Longer-time damping and a single-mode interpretation remain open. | [Preparations and controls](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/RESULT.md) |
| 12 | **The round component survives a free release.** The fourfold projection keeps 99.95% of its own starting core energy. A full angular average keeps 99.97%. The half-oval release switches 119 times in 6,000, at a median interval of 50.32. Its final peak width ratio is 1.0748, below the called 1.08–1.12. | `finding-the-sun/edge-sun-and-flux/RESULT.md` |

Short paths: `two-orbiting`, `inside-the-pill` and `finding-the-sun` are under `artifacts/orbs-overlap/`; `two-twisted` is `notebook/workbook/opus/2026-11-30_two-twisted/`.

**How small is the outgoing fourfold line?** In the original 128 × 192 box the fourfold carrier accounts for 0.00239% and 0.00253% of net outward spin flux at radius 40, at t = 1,204,000 and 1,082,300 on the two grids. At these samples the frequency is about 0.00010 above each grid cutoff. A quiet outgoing-exterior calculation gives 0.00000674% and 0.00000667% using the measured source amplitude. A separate restart from age 1,400,000 in a 720-wide square with a gentler circular absorber measured 0.00384–0.00405% at radii 112–224 and frequency 1.800776, after 32,000 units of settling. The fitted incoming/outgoing amplitude ratio was 0.20. These are different frequencies, ages, apertures and boundary conditions. In the 480-wide comparison the distant signed flux even changed sign with absorber shape, while the three core spin-retention measurements agreed at 98.933–98.947% over 28,000 units. [Boundary tests and normalizations](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md#a-wider-room-changes-the-distant-reading)

**An analytic remark on row 8, not a simulation result.** In a quiet linear exterior the outgoing angular-momentum flux of azimuthal order n at fixed boundary amplitude scales as k^(2n) just above threshold, from the small-argument form of the Hankel function. For n = 4 that is k⁸. A line can cross the gap and carry almost nothing. This is the standard threshold behaviour of a multipole of order n and is not a new law. What is observed here is a line of an evolving oscillon passing through it.

**Also in the tree, not the headline.** A head-on pair in phase at speed 0.24 leaves at right angles to the incoming axis. Equivalently, one oscillon meeting a reflecting wall at 0.24 divides into two that run apart along the wall with 44.7% of the energy each. At 0.12 it opens into two lobes and recloses. A quarter-cycle phase offset sends 65.1% and 16.8% of the energy into the two outgoing lumps. None of this is new in kind: right-angle scattering of in-phase lumps is published for 2+1-dimensional Q-balls, phase-dependent outcomes for real 2D oscillons, and a reflecting wall is the same problem as a symmetric head-on pair by even reflection (see "Prior work"). See `artifacts/orbs-overlap/round-wall/bench.md` and `two-orbiting/bench.md`. The folder `2026-11-29_sieve-nests/fall/` is here because the wall code imports its solver; its own experiment uses a position-dependent wave speed and is a separate question.

## Figures and film

![Revolutions before separation by launch speed. Two triangles mark the speeds still bound at the common endpoint.](figures/01-launch-speed.png)

[Six-page figure PDF](figures/oscillon-figures.pdf) · [Figure captions, data and replay commands](figures/README.md) · [Six oscillations of the scalar field, 7-second film](figures/six-oscillations.mp4)

<details>
<summary>View figures 2 through 6</summary>

![Figure 2. Energy-maximum separation and rotation period up to the merger.](figures/02-inspiral.png)

![Figure 3. Ring spectrum at radius 40, orders 4 and 6 near the mass gap, and outgoing angular-momentum flux.](figures/03-radiation-spectrum.png)

The bump just above the mass gap follows the Hann-window sidelobe of the strong n = 6 line. Below the gap, n = 4 is still visible at ω = 1.7914 with either window tested.

![Figure 4. Oscillation-phase lead and signed angular-momentum density at time 80,000.](figures/04-phase-and-momentum.png)

![Figure 5. Angular momentum, its finite-interval fit and the fourth-sideband crossing on both grids.](figures/05-angular-momentum.png)

![Figure 6. Free releases of a full oval, a half oval and the angularly averaged core.](figures/06-standing-oscillation.png)

</details>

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
| Does one oscillon stick to a floor? | 1 of 6 | `sieve-nests/fall/CALL.md` |
| What does a wall do to one oscillon? | 1 of 5 | `sieve-nests/wall/CALL.md` |

Other prediction files (`two-orbiting/CALL.md`, `inside-the-pill/CALL.md` and `RING_CALL.md`, `finding-the-sun/CALL.md`, `round-wall/CALL.md`) are scored on their own result pages and are not tallied here. `boundary-and-oval/CALL.md` is answered in its result page without a tally.

The proposal that the object would shed its remaining angular momentum quickly and become round when n = 4 opened was tested and did not happen.

## Open questions and next tests

- **Capture width and encounter phase.** Sample fixed speeds between and beyond the surviving launches. Record first outward separation, dispersal, merger or survival at shared increasing horizons. Refine apparent holes as well as edges, and vary common and relative phase independently. Changes in oscillon rest energy permit two outgoing objects to leave lighter than their incoming counterparts. [Prospective two-grid tests](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/clock-and-capture/PREDICTIONS.md)
- **Continuum spin loss.** Compare rotation-averaged stock, flux and grid torque at three or more spacings, with an independently varied time step and spatial operator. Compare at matched core energy and quadrupole amplitude as well as matched age. Unrestricted runs with odd perturbations can test longer growth times.
- **Radiation and shape.** Calibrate the incoming wave and the absolute flux floor at matched fourfold frequency, ring and absorber. Follow the complex quadrupole over decreasing deformations of the same background and longer times to resolve damping and mode content.

## Prior work

Two AI-assisted literature searches were run against the observations above on 30 November 2026. One could see only search-result snippets. The other read full texts and returned sections, figures and equations. We then read the cited passages of the papers marked **opened** below in their arXiv TeX source. Papers marked **reported** come from the second search and we have not opened them.

**The same model.** Wang, Xie and Zhou, "Excited oscillons: cascading levels and higher multipoles" (arXiv:2210.04969, Phys. Rev. D 108, 025006; opened) work in this same 2+1-dimensional φ⁶ model at g = 0.60 and 0.64. They prepare rotating dipoles and quadrupoles from a calculated profile of the form Φ(r) rˡ cos(ωt − lθ), report lifetimes of order 10⁴, 10³ and 10² for l = 1, 2, 3, and find that these end by separating into lumps. They name collisions as a possible origin of such states and do not simulate one. They do not measure angular-momentum loss.

**Off-axis collisions of real 2D oscillons.** Hindmarsh and Salmi, "Numerical investigations of oscillons in 2 dimensions" (arXiv:hep-th/0606016, Phys. Rev. D 74, 105005; opened) collide oscillons in the 2D φ⁴ and sine-Gordon models. Their off-axis collision (offset 5, in a set-up with speed 0.5) gives an attractive deflection of about 20°, and head-on outcomes depend on relative phase. Their second paper, "Oscillons and domain walls" (arXiv:0712.0614, Phys. Rev. D 77, 105025; opened), goes further: reducing the speed bends the paths more, and "there is a critical velocity, below which the oscillons do not scatter anymore, but merge together." The example is at speed about 0.2 with the centres offset by 5, and spiral waves leave the merger. The passage is one paragraph and one figure of three snapshots. No orbit is reported and the merged object is not followed. Salmi's PhD thesis (Leiden, 2008; reported) is said to show near-right-angle deflection and then merger at offset 11 and speeds near 0.1. **Merger of real oscillons from an off-axis collision is therefore already published.**

**Capture into an orbit that radiates and shrinks.** Piette, Schroers and Zakrzewski, "Dynamics of baby Skyrmions" (arXiv:hep-ph/9410256; opened) find that baby Skyrmions in the attractive channel "may be captured into a bound orbit". The centres trace ellipse-like paths that shrink as energy is radiated (their figure 8: speed 0.1, impact parameter 12), and the authors say the final state is not clear. That model has three constrained fields and topological solitons. Hou, Saffin, Xie and Zhou, "Charge-swapping Q-balls in a logarithmic potential and Affleck-Dine condensate fragmentation" (arXiv:2202.08392, JHEP 07 (2022) 060; opened) scan impact parameter and speed for a Q-ball meeting an anti-Q-ball in a complex field. One outcome is a single charge-swapping Q-ball in which the positive and negative charges rotate around each other. Battye and Sutcliffe, "Q-ball dynamics" (arXiv:hep-th/0003252; opened) note a merged Q-ball that carries angular momentum because the collision was not head-on.

**Rotation sidebands and where the angular momentum sits.** Almumin, Heeck, Rajaraman and Verhaaren, "Slowly rotating Q-balls" (arXiv:2302.11589; opened) give the perturbation of angular order M the time dependence e^(−i(ω+Mμ)t), where μ is the rotation rate. The rule ω₀ + nΩ in row 4 has the same structure. DeVries, Vassallo and Verhaaren, "Understanding the quantized angular momentum of rotating Q-balls" (arXiv:2602.15196; opened) write the angular momentum of a rotating Q-ball as a term in the phase gradient plus a term in the rotation of the pattern, which is the split used in row 6. Reported and not opened: Desyatnikov, Buccoliero, Dennis and Kivshar (Phys. Rev. Lett. 104, 053902), a rotating elliptic optical soliton with a quadrupolar phase term whose radiation removes angular momentum faster than power; Recati, Zambelli and Stringari (arXiv:cond-mat/0007152), quadrupolar irrotational flow in a rotating condensate; Lubk and co-workers (arXiv:1412.1943), phase recovered from intensity through the same continuity equation. All of these are complex fields. The k^(2n) threshold factor is textbook.

**Long life and ellipticity.** Hindmarsh and Salmi (2006; opened) follow a round φ⁴ oscillon for 4.5 × 10⁶ time units, and find that an elliptical perturbation with no rotation decays, with an exponential fit drawn through it.

**Head-on collisions.** Axenides, Komineas, Perivolaropoulos and Floratos, "Dynamics of nontopological solitons: Q balls" (arXiv:hep-ph/9910388; abstract opened) show that right-angle scattering persists for Q-balls in two dimensions. Battye and Sutcliffe (opened) show in-phase Q-balls at speed 0.4 leaving at right angles, out-of-phase ones drifting apart, and charge passing from one to the other at intermediate phases. Campos, Manton and Mohammadi, "Collision dynamics of false-vacuum oscillons" (arXiv:2605.12633, JHEP 08 (2026) 109; abstract only) find reflection, crossing and excited oscillons in 1+1 dimensions, where rotation cannot arise.

**What may still be new, narrowly.** Neither search found, and we have not found:

1. The whole sequence in a single real scalar field: two round oscillons in phase, a persistent rotating pair, hundreds of rotations of smooth inspiral, one maximum, and a rotating elliptical oscillon followed past four million time units. The object is not the phase-winding multipole of Wang, Xie and Zhou: its centre is full, it oscillates on one carrier to within a small quadrupolar lead, and the shape rotates at Ω ≈ 0.03, about 2% of ω₀.
2. The measured account for that object: which sidebands carry the angular momentum, the phase-plus-pattern closure to 99.8%, and the budget through the n = 4 crossing.
3. Possibly the persistence of the elliptical deformation in this model. The prepared ellipse of Hindmarsh and Salmi in the quartic model decays, with an exponential guide drawn through it. Here (row 11) the remnant with its angular momentum removed does not become round in 6,000 time units: after an early drop in peak width ratio from 1.236 to about 1.21, a constant fits the peaks as well as an exponential. So in this model the deformation persists with or without rotation over that interval. The time between axis switches (51.7) is within 2% of a quarter of the rotating copy's period (50.7), which is what adding the rotating shape to its mirror image would give if the deformation evolved linearly. One reading is that the late object is a round oscillon carrying a long-lived quadrupole shape oscillation, travelling round it in one case and standing in the other. The round and half-strength releases now support that reading over 6,000 units. The half-strength switch interval is 50.32, close to the rotating quarter-period of 50.70. Its late width excess is 7.48%, compared with 20.67% in the full standing control. A single traveling normal mode and its long-time amplitude remain open. [Measured follow-up](artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md) One more number limits that reading. The rotating object itself turns once in 198.3 at 4.12 million on the 2/15 grid (ten turns in 1,982.8 in both replay windows of `edge-sun-and-flux`), against 203.1 at 1.2 million on the same grid. Its rotation was still speeding up while its width ratio fell from 1.24 to 1.16, and it is already faster than four half-oval switch intervals (201.5). So the pace is not set by the size of the deformation alone, and a fixed round core carrying a ripple is too simple a picture as it stands.

The separate mechanisms (sidebands, quadrupolar phase flow, threshold suppression, right-angle scattering, phase-dependent transfer) should be read as known physics observed in this object. The long life should not be read as surprising by itself either: g here is 1.44, Wang, Xie and Zhou report lifetimes growing exponentially with g, and the round oscillon in this model was followed for four million units under radial symmetry.

**How far this check goes.** We opened passages, not whole papers. The first reading of Wang, Xie and Zhou and of Hindmarsh and Salmi (2006) was through a reading assistant that returned quotations, without the first paper's appendices. We have not read the spinning-oscillon section of Zhou's review (arXiv:2411.16604) in full. We have not opened Salmi's thesis, the three papers listed as reported above, or the nonlinear-optics, boson-star and fuzzy-dark-matter papers the second search names as relatives (Buryak et al., Phys. Rev. Lett. 82, 81; Minzoni et al., Physica D 2015; Siemonsen and East, arXiv:2302.06627; Schwabe, Niemeyer and Engels, arXiv:1606.05151). A search that finds nothing is not evidence that nothing exists.

## What is here and what is not

The folder layout is the working tree the code was written in, kept as it was so that every relative import and data path still resolves. Folder and file names use the lab's own words.

- **Included files.** The code, calls, scores, figures, films and compact recordings include both restart seeds for the late spin balance. The `figures/` directory contains the small display inputs needed to reproduce all six numbered figures and the scientific film.
- **Lean proofs.** `lean/` holds five Lean 4 files with 91 theorems and lemmas and no `sorry`. They cover the rescaling to g = 1.44, the ω₀ ± nΩ identity for an ideal rotating pattern, the relation between standing and rotating twofold patterns, and the free-wave dispersion bounds. Nothing measured is proved. [What is proved and what is not](lean/README.md)
- **Not here:** the large run arrays (full field states and dense recordings, about 6.5 GB). Their SHA-256 fingerprints are in `two-twisted/RUN_DATA.sha256` and `capture-and-spin/raw-data.sha256`, and the commands that regenerate them are in each result page.
- **Removed for sharing:** people's names, quoted conversation, and absolute file paths. Identifiers that carried a name were renamed the same way in every file.

Exported from commit 4aa2f652 of the private working repository. The `boundary-and-oval` folder was added later the same day from commit fcb29ad6. The speed scan, round and half-oval releases, corrected film and dense spin accounting were added from local commit e16beefd. Their advance calls were sealed at 10570276.

## Reproducing

Original environment: macOS arm64, Python 3.14, NumPy 2.4.2, SciPy 1.17, Matplotlib 3.10.8, a C compiler with OpenMP, and Apple Metal for the accelerated path.

**Runs from this folder as it is.** In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/`:

    python3 -B score_nearby.py
    python3 -B spin_budget.py --packed
    python3 -B spin_figure.py
    python3 -B ../figure.py 4120000

These rebuild the nearby-launch scores, both angular-momentum budgets, both fits and two figures from the compact recordings. Rerun from this copy after the names were removed, they rewrote every output byte for byte.

In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/boundary-and-oval/`:

    python3 -B score.py
    python3 -B figure.py

These rebuild the scores and the figure for the wider-box repeat and the zero-spin oval from their compact recordings. Rerun from this copy, they also rewrote both outputs byte for byte.

**New follow-up.** In `artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/`, `python3 -B score.py` and `python3 -B figure.py` rebuild the numerical scores and chart. All new evolutions can be rerun from the compact package, including both ten-turn windows. The result page gives the commands and the independent double-precision check. Fresh executions from this copy reproduced all ten speed-scan and peak-map files, five shape recordings, two spin recordings, the independent native audit, the combined score and the chart byte for byte.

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
