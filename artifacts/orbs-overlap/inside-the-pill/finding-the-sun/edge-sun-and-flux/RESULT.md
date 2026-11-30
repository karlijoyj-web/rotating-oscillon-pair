# A second capture, a standing shape oscillation and the late grid torque

One further launch remains bound through 5,000. The freely released round core retains its energy, and a half-strength oval switches axes at nearly the full oval's pace while losing more of its elongation. At age 4.12 million the square-grid torque accounts for about 27% of the measured spin loss over ten turns. [Figure](three-measurements.png) · [Numerical scores](results.json) · [Advance calls](PREDICTIONS.md)

## The speed scan

Only the launch speed changes. The impact parameter is 11.89, the seeds are in phase, the box is 128 × 192, the spacing is 0.10 and the time step is 0.025. All runs use the full physical grid. The baseline and the six new launches are measured at 2,400. The capture criterion is 90% of the launch energy inside radius 16 at that time.

| Speed change | Speed | Clockwise turns | First sample below half energy | Core energy at 2,400 |
|---|---:|---:|---:|---:|
| −0.50% | 0.122385 | 1.153 | 540 | 0.0230% |
| −0.25% | 0.1226925 | 2.017 | 800 | 0.0336% |
| −0.10% | 0.122877 | 8.422 and counting | through 2,400 | 97.5534% |
| Baseline | 0.123000 | 8.419 and counting | through 2,400 | 97.5900% |
| +0.10% | 0.123123 | 2.517 | 940 | 0.0397% |
| +0.25% | 0.1233075 | 1.147 | 550 | 0.0148% |
| +0.50% | 0.123615 | 0.714 | 420 | 0.0086% |

Turns follow the unwrapped energy-quadrupole orientation from time 100 to the last sample before half the energy has left the core, or to the observation endpoint. Samples are ten units apart. Previously the −1% and +1% launches made 1.047 and 0.608 turns respectively (the full-precision archived counts are in the JSON). The turns increase toward the baseline on both sampled sides. The −0.10% launch then reproduced every score sample up to 2,400 in a separate extension, and reached 5,000 with **96.8237%** in the core after **18.452 clockwise turns** since time 100. Its mean core fraction over the final 1,000 was 96.94%. These two captured speeds constrain a finite-time capture window. Its connectedness, exact edges and behavior under further grid refinement remain open. Only the baseline has been followed to four million.

E1, E2 and E4 held. E3 missed because the faster tenth-percent launch left. The three other changes in the original five-neighbour test concern impact parameter or phase and retain their original-box limits. [Original five runs](../capture-and-spin/RESULT.md) · [Doubled-box repeat](../boundary-and-oval/RESULT.md)

### The lap and the closest approach

The −1% speed replay reproduces the archived core-energy readings exactly through 700. A separate receiver saved energy maps in 0.4-unit bins every two time units across the encounter. It finds two local maxima independently, refines their locations with a quadratic fit and measures half the angle of the squared complex separation. Exchanging their labels leaves that angle unchanged. With smoothing width 1.2 the peaks turned **1.044 times** between 100 and 510, against **1.047** from the quadrupole. From 160 to 420 alone the peaks turned **0.822 times**. Their closest measured peak-to-peak separation was **10.59** at time 288. Smoothing widths 0.6 to 1.8 give 9.83 to 11.31, and all three give 1.043 to 1.045 turns. The earlier separation of 4.66 came from two overlapping radius-8 energy-centroid disks. It is unsuitable for estimating peak separation during overlap.

## The round core and half-strength deformation

The original fine-grid seed comes from age 1,200,000 plus 98 units for axis alignment. We use the same tapered field, centered velocity and reflection as the existing full standing control. Project each reflected layer onto the four quarter-turns. Release the projection and a second copy with half of the full standing deformation restored. Width is the ratio of the major and minor root-mean-square widths inside radius 16. The signed quadrupole measures which axis is longer. The same 1.5-unit Gaussian smoothing used for the original standing oval sets the switch times.

| Release | Mesh | Mean core energy retained, final 1,000 | Median switch interval | Peak width ratio, final 1,000 |
|---|---|---:|---:|---:|
| Round projection | 0.10 | 99.9547% | — | 1.000002 |
| Half oval | 0.10 | 99.9102% | 50.319 | 1.07479 |
| Full standing control | 0.10 | 99.9337% | 51.712 | 1.20672 |
| Round projection | 2/15 | 99.9569% | — | 1.000001 |
| Half oval | 2/15 | 99.9062% | 50.379 | 1.07089 |
| Full standing control | 2/15 | 99.9468% | 51.808 | 1.21126 |

Each half oval switched 119 times in 6,000, whereas each full standing oval switched 116 times. A quarter-turn of the fine-grid rotating control takes 50.698. The half-strength release began at width ratio 1.1131 and reached only 1.0748 during the last 1,000, below the called 1.08–1.12. Its switch spacing and surviving width support a shape oscillation on a localized core. Amplitude scaling was sublinear at this observation time. Establishing a single traveling normal mode or its lifetime would require additional evidence.

Fourfold symmetry admits higher angular harmonics. At preparation, the nonradial root-mean-square remainder of the projected field and velocity was 1.12% inside radius 16, weighting velocity by the reciprocal carrier frequency. An additional fine-grid control replaced both layers by their angular means over 1,024 directions. It retained **99.9659%** of its own initial core energy. Symmetry makes near-equal widths expected. The free retention of energy supplies the survival test. S1 and S2 held. S3 missed.

## Where the missing spin went

We reopened the exact historical ten-turn interval by advancing the 4,080,000 checkpoint to 4,117,800, then recorded through 4,120,000. The resulting 111 archived core samples agree within 1.8 × 10⁻¹³ in angular momentum. A second run began at 4,120,000 and continued for 2,240 units. In both runs the stocks inside radii 16 and 40 and the outgoing stresses were sampled together every four solver steps (2/15 time units). The main ring integral uses 2,048 angles. The records retain the 1,024-, 512- and original 256-angle estimates.

We evaluate every stock and integrated rate with identical endpoint weights. The main numbers use a 192-unit centered mean, roughly one rotation, to suppress fast oscillations. The historical endpoints are 4,117,917.13 and 4,119,900. The forward mean starts at 4,120,100 and ends at the tenth measured turn, 4,122,082.82. The raw first ten turns directly from the endpoint and the original eleven-sample averaging rule are also reported in the JSON.

| Ten-turn balance, clockwise positive | Historical | Forward |
|---|---:|---:|
| Measured physical spin lost inside radius 16 | 0.00321355 | 0.00320509 |
| Change stored from radius 16 to 40 | −0.00000007 | −0.00000010 |
| Outgoing circular stress integral at radius 40 | 0.00231576 | 0.00231475 |
| Unexplained by circular stress and storage | 27.94% | 27.78% |
| Outgoing transport from the discrete balance | 0.00234004 | 0.00233906 |
| Measured signed nonlinear lattice torque | −0.00087266 | −0.00086718 |
| Fraction of discrete core loss accounted for by torque | 27.16% | 27.06% |
| Signed residual of the full discrete budget | +0.029% | −0.033% |

The smaller circular-stress estimate and the torque readout use independent operators. The discrete balance uses the corresponding discrete stock and boundary flux. Replacing only the old sparse receiver integral while keeping its original endpoint weights gives a stress gap of **28.41%**, compared with the originally reported 28.08%. The full discrete residual with those same old weights is 0.163%. The 2,048- and 1,024-angle stress integrals differ by 0.074% of the outgoing integral. The physical continuum spin-loss rate at this age still needs a resolution study. Both ten-turn windows here use spacing 2/15. [Discrete balance and independent step check](DISCRETE_BALANCE.md)

## Replay

Run in this folder. NumPy, SciPy and Matplotlib suffice for the compact scores and plot. The field evolutions use the existing Apple Metal solver and the double-precision C comparison on macOS.

```sh
python3 -B score.py
python3 -B figure.py
python3 -B edge.py --out fresh-edge
python3 -B edge.py --extend-survivor --out fresh-edge
python3 -B sun.py --out fresh-sun
python3 -B sun.py --grid f --out fresh-sun
python3 -B sun.py --azimuthal --out fresh-sun
python3 -B spin.py historical --out fresh-spin
python3 -B spin.py forward --out fresh-spin
python3 -B audit_native.py --out fresh-spin
```

The two compressed spin seeds preserve the four compensated GPU components on the inversion-symmetric half grid and contain the SHA-256 fingerprints of their parent full-field snapshots. Rebuilding those seeds from the original large archives uses `python3 -B spin_seed.py --out fresh-seeds`. The adjacent controls already contain both aligned oval seeds. The compact release includes all inputs for every other command above.
