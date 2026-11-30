# Six measured figures

The figures follow the baseline glancing collision and its controls in a two-dimensional real scalar field. Length, time and field amplitudes use the original simulation units. The continuum mass is 1.8. [Six-page PDF](oscillon-figures.pdf) · [Film of six field oscillations](six-oscillations.mp4) · [NGC 1300 visual comparison](galaxy.md)

## 1. Revolutions before separation

![Seven launch speeds ending in separation, with two still-bound speeds on a separate strip.](01-launch-speed.png)

The speed survey holds the impact parameter and relative oscillation phase fixed. The angle is half the unwrapped argument of the energy quadrupole. Counting starts at t = 100 and stops at the sample before the launch energy inside r = 16 falls below 50%, or at the end of the observation. The two triangles each reached about 8.42 turns at the common endpoint of 2,400. The −0.10% extension reached 18.45 turns through 5,000. The sampling leaves the locations of the capture boundaries open. [Speed-scan scores and counting rule](../artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md)

## 2. Inspiral and merger of the energy maxima

![Separation falls to zero between 280,000 and 320,000 while the quadrupole rotation period decreases.](02-inspiral.png)

The early square markers measure the distance between the maxima along the long axis in block-averaged energy maps. Native-grid profiles of oscillation-averaged energy give the filled circles. At 280,000 and 320,000 each circle uses the median over five-oscillation windows covering a full rotation. Both grids bracket the transition with the same two epochs. The right panel uses the early field recording, the long-orbit period table and the 2,000-unit continuation windows, all on the 2/15 grid. The separate half-plane centroid diagnostic still reads 5.95 around 80,000. [Early maxima](../notebook/workbook/opus/2026-11-30_two-twisted/long_frames.json) · [Period measurements](../notebook/workbook/opus/2026-11-30_two-twisted/long_score.json) · [Merger measurements](../artifacts/orbs-overlap/inside-the-pill/finding-the-sun/RESULT.md)

## 3. Radiation spectrum at r = 40

![Summed ring spectrum, a detail comparing orders 4 and 6 with a single-tone control at the mass gap, and outgoing angular-momentum shares.](03-radiation-spectrum.png)

The left panel sums clockwise field power for even angular orders 0 through 12. The data comprise 640 samples at half-unit intervals, each at 512 azimuths on the radius-40 ring. The Hann-window frequency-bin spacing is 0.0196. Zero padding interpolates between bins. The dotted guides mark ω₀ + nΩ using the independently measured core frequencies. Both spectral panels use the peak order-6 power as unity.

The middle panel isolates orders 4 and 6. At the small maximum just above the mass gap (ω ≈ 1.804), order 6 supplies 90% of the summed power. Open circles show a single tone at the predicted order-6 frequency, 1.8510, sampled through the same Hann window and matched in peak height. Its first sidelobe reproduces the order-6 bump. Below the gap, the isolated order-4 line at 1.7914 has 2.93 × 10⁻⁵ of the order-6 line power with a Hann window and 2.94 × 10⁻⁵ with a Blackman window. Both ratios use the power at each order’s predicted frequency. This weak signal at finite radius is consistent with an evanescent tail.

The right panel gives the original ring-based estimates of outward angular-momentum flux. Orders 6 and 8 account for 90.3% and 9.3%. The 0.02% order-4 bar uses that order’s stronger, above-gap peak near 1.8503 at this radius. A separate stress-integral measurement gives about 91% for order 6. [Core frequencies and ring estimates](../notebook/workbook/opus/2026-11-30_two-twisted/middle_score.json) · [Independent stress measurement](../artifacts/orbs-overlap/inside-the-pill/results-f.json)

## 4. Local phase and angular-momentum density

![Signed maps of the phase lead and angular-momentum density on the same coordinates at t = 80,000.](04-phase-and-momentum.png)

Both maps use the exact t = 80,000 state. The phase is measured against the central sampled cell. A symmetric 15-unit fit at the recorded carrier frequency separates the fundamental from its third harmonic and allows a quadratic change in the fundamental’s envelope. The negative-time half comes from reversing the undamped interior leapfrog update inside its discrete domain of dependence. A forward replay of the same stencil agrees with the archived positive-time field samples to their stored precision. At t = 80,160, comparison with the original 320-unit bandpass gives an RMS phase difference of 0.0000422 rad within the half-amplitude contour.

The right panel evaluates the signed density directly from the stored field and its velocity, using j_z = −uₜ(x ∂ᵧu − y ∂ₓu). Both panels retain the original orientation. The phase map uses the 0.267-spaced samples and the density uses the native 2/15 grid. The share of signed angular momentum inside r = 2 relative to r = 11.9 is 0.1213% in the t = 80,000 snapshot shown here and 0.1269% in the original analysis at t = 80,160. The energy share rounds to 17.1% at both instants. [Original snapshot measurements](../notebook/workbook/opus/2026-11-30_two-twisted/middle_itself_1000_20000_80000.json) · [Exact-time extraction](prepare_inputs.py)

## 5. Angular momentum through the n = 4 crossing

![Core angular momentum on both grids, fitted over a finite interval, and an enlarged view aligned at each crossing.](05-angular-momentum.png)

The power-law fits use log-binned measurements over 400,000 to 1,600,000. Their exponents are 0.5683 at spacing 2/15 and 0.5729 at spacing 0.10. The fits stop at the upper end of that interval. The aligned view uses each grid’s propagation threshold, 1.80027011 and 1.80015191 respectively. The right axis is normalized at the crossing. Only the 2/15 grid reaches 4.12 million. About 27% of the measured loss over the final ten rotations on that grid is attributable to numerical torque. [Series, fits and crossings](../artifacts/orbs-overlap/inside-the-pill/finding-the-sun/capture-and-spin/spin-history.json) · [Late angular-momentum balance](../artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/DISCRETE_BALANCE.md)

## 6. Standing quadrupole releases

![The full and half ovals alternate their long axes while the angularly averaged core has nearly equal widths.](06-standing-oscillation.png)

All three releases start from the same remnant age. The full oval is mirror-symmetrized to cancel angular momentum. The half oval restores half its deformation to the fourfold-symmetric projection. The round trace uses an additional 1,024-direction angular average. A positive value is 100 times the excess of the x-to-y RMS width ratio above one. A negative value uses the y-to-x ratio with the opposite sign. The timing comparison uses median switch intervals over the full 6,000. The displayed curves show the last 300. The ordinary fourfold projection retained 99.95% of initial core energy and the full angular average retained 99.97%. [Prepared shapes and scores](../artifacts/orbs-overlap/inside-the-pill/finding-the-sun/edge-sun-and-flux/RESULT.md)

## Reproducing the figures and film

From the bundle root, use Python with NumPy, Matplotlib and Pillow. The film also uses FFmpeg with H.264 support.

```sh
python3 -B figures/render.py --out /tmp/oscillon-figure-replay
python3 -B figures/media.py both --out /tmp/oscillon-figure-replay
```

The figure set reads the packaged JSON, shape recordings and compact field extracts. The film reads 114 samples from each of three original checkpoint replays. It preserves the numerical central traces and the half-maximum energy contours. The signed-field images are stored at their 256 display levels. The first two sequences come from the baseline run, and the third starts 4,000 time units after a separate near-circular preparation.

The optional `prepare_inputs.py` rebuilds the numerical extracts from a full archive containing the original two-layer fields, the radius-40 recording, and the three film checkpoints. It also requires SciPy, contourpy, and the C compiler used by the original replay. The compact bundle already contains its outputs.
