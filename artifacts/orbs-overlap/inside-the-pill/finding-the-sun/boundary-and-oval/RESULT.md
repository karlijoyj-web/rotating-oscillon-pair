# A wider box and a nonrotating oval

The 1% slower launch separated into two compact oscillons that traveled beyond the original box. With the absorbing strips moved out, both lobes continued outward. A separate control started from the rotating remnant and removed its spin by reflection. Its long axis switched between perpendicular directions 116 times in 6,000 time units on each grid. The elongation survived the switches. [Measurements](two-controls.png) · [Side-by-side film](standing-and-turning.mp4)

## Where the slower pair went

All five original neighboring launches used 1,280 × 1,920 physical cells, spacing 0.10, step 0.025, in a box 128 × 192 units wide. Damping began at |x| > 52 or |y| > 80 and increased quadratically toward the faces at 64 and 96. When each launch first had 60% of its energy outside radius 24 after time 250, the radius containing 80% of the surviving energy was between 26.7 and 27.7. Those measurements established departure from the center. The original observations ended with the distant field in absorbing strips. [Five configurations and thresholds](checks.json)

The single repeat used the slower configuration, speed 0.12177, impact parameter 11.89, height 20 and phase zero. The physical box doubled to 256 × 384. The new strips began at |x| > 116 or |y| > 176. The mesh, time step, initial data, integrator, strip depths and damping strength matched. Both runs used the unrestricted grid through time 5,000. The original-size replay reproduced all 501 archived readings of box energy, central energy and energy outside radius 24 exactly.

| Measurement | Original box | Doubled box |
|---|---:|---:|
| First sample with 60% of launch energy beyond radius 24 | 620 | 620 |
| Outward horizontal speed per lobe, linear fit over 600–800 | 0.098704 | 0.098704 |
| Energy still in the box at 1,000 | 11.94% | 99.50% |
| Energy still in the box at 1,300 | 3.74% | 99.16% |
| First sample with a bright lobe center inside a strip | 930 | 1,570 |
| Mean energy in the central radius-16 disk over 4,000–5,000 | 0.00130% | 0.00574% |

At time 720 in the original box, 99.39% of launch energy was outside radius 24 and 0.045% was in the strips. At time 1,300 in the doubled box, the centers were at approximately (−90.06, −22.43) and (+90.06, +22.43), a separation of 185.61. Each radius-8 lobe disk held 49.22% of the launch energy. Both disks were wholly outside the old box and wholly inside the new undamped region. Only 0.023% of the launch energy was in the new strips.

To track each lobe we found the peak of a smoothed energy map in each half and refined its center with three radius-8 energy centroids. The plotted tracks require disjoint disks and at least 20% of launch energy in each. From 500 through 800 the two box sizes agreed on the lobe positions within 0.00034 units. In the doubled box the separation grew at every sample from 500 through 1,480, while both disks were wholly clear of the strips. Moving the sponge postponed absorption by about 640 units of time. A return at an even greater distance remains an open infinite-domain question. The four other neighbors have the original finite-box check only.

Hindmarsh and Salmi report slower off-axis mergers in a quartic field model and illustrate an impact parameter of 5. Their result describes different initial data and a different potential. This repeat tests the boundary explanation for the slower launch in the sextic model. [Hindmarsh and Salmi, section VI and figure 11](https://arxiv.org/pdf/0712.0614)

## What a standing oval does

Both preparations used the same collision remnant at age 1,200,000 on each mesh. Within the next 100 time units we selected the sample whose energy axes came closest to the grid axes. The offsets were 0.125° on the 0.10 grid and 0.231° on the 2/15 grid. Both copies retained the full inner field and shared a taper from radius 32 to 40 before the reflection step. The rotating copy kept its original inner field and velocity. In the standing copy each was averaged with its reflection across the vertical axis. This cancels reflection-odd motion and gives zero net angular momentum by symmetry. Both releases evolved on all grid cells, with no symmetry imposed by the integrator.

The standing preparation lowered the initial radius-16 energy by 0.51–0.52%. Its initial RMS width ratio differed from its matched rotating twin by less than 0.001. This comparison includes the removal of the other reflection-odd components along with spin.

| Measurement over 6,000 time units | Grid 0.10 | Grid 2/15 |
|---|---:|---:|
| Initial standing width ratio | 1.2356 | 1.2359 |
| Initial rotating width ratio | 1.2347 | 1.2350 |
| Standing long-axis switches | 116 | 116 |
| Median time between switches | 51.71 | 51.81 |
| Standing width range in the final 1,000 | 1.00021–1.20672 | 1.00020–1.21126 |
| Rotating width range in the final 1,000 | 1.22428–1.23707 | 1.22537–1.23840 |
| Rotating twin's clockwise revolutions | 29.59 | 29.54 |
| Standing core energy retained, mean in final 1,000 | 99.93% | 99.95% |

Within radius 16 the standing core's measured |J| stayed below 2.1 × 10⁻¹⁵ on both grids. The cross component of its normalized quadrupole stayed below 1.1 × 10⁻¹⁷. The signed axial component repeatedly crossed zero and reached opposite extrema. Each crossing exchanged the long and short axes. We counted switches after smoothing the signed quadrupole over the fast carrier and checked that the magnitude between successive switches exceeded 0.05. A continuous turn of the rotating twin was measured from the unwrapped orientation of its nonvanishing quadrupole.

The standing oval initially lost some peak elongation. Its subsequent peaks persisted. We fit 29 nonoverlapping 200-unit maxima of the normalized quadrupole magnitude over 200–6,000. The RMS log residuals for a constant, exponential and power law were 0.01354, 0.01353 and 0.01353 on the fine grid. The corresponding values on the 2/15 grid were 0.01099, 0.01075 and 0.01083. The exponential slope was slightly negative on one mesh and slightly positive on the other. The measured interval gives no resolved sustained exponential rounding. The predeclared sustained-roundness threshold was a width ratio below 1.02 throughout the last 1,000. Both standing ovals passed through that width repeatedly and grew elongated again. [Fits and split-interval slopes](checks.json)

Hindmarsh and Salmi plotted the decay of a prepared elliptical Gaussian in quartic theory, with an exponential guide in figure 14. They also found a different decay profile for sine-Gordon in figure 17. The present result is for a reflection-prepared remnant in the sextic equation. Its standing deformation was followed for 6,000 units. Its eventual lifetime is open. [Hindmarsh and Salmi, section IV](https://arxiv.org/pdf/hep-th/0606016)

## Reproduction

The prospective tests are in [CALL.md](CALL.md). All energies in the boundary table are fractions of the slower launch energy. The oval uses the same fixed radius-16 energy moment as the original checkpoint. The core width ratio is √[(I + |Q|)/(I − |Q|)], where I is the trace of the second energy moment and Q is its complex quadrupole. These are numerical evolutions. Zero net spin under reflection follows analytically from symmetry.

Run from this directory with Python 3, NumPy, SciPy and Matplotlib. These two commands use the accompanying compact measurements and the five existing sibling batch files.

```sh
python3 -B score.py
python3 -B figure.py
```

The full evolutions use the existing Apple Metal solver and the native OpenMP comparison. Run these commands from the same directory. A separate output path keeps the archived observations available for comparison.

```sh
python3 -B slower.py 1 --out replay
python3 -B slower.py 2 --out replay
python3 -B oval.py h --out replay
python3 -B oval.py f --out replay
python3 -B score.py --input replay --out replay/checks.json
python3 -B film.py --out replay/standing-and-turning.mp4
```

`slower-x1.npz` and `slower-x2.npz` contain the energy budgets, centroids, lobe-disk energies and 10 recorded block maps per box. Each `oval-seed-*.npz` carries the actual tapered field and centered velocity needed to rerun both matched releases on that mesh. The seeds came from `../gpu-runs/state-{h,f}-1200000.npz`. The four `oval-{h,f}-{standing,rotating}.npz` tracks record both signed quadrupole components, inertia, core energy, core spin and center field every 0.8 units. The scalar equation is uₜₜ = Δu − 3.24u + 0.30u³ − 0.03u⁵. On each new evolution both time levels were checked against 120 steps of the native double-precision integrator. The largest pointwise difference across these checks was 2.59 × 10⁻⁷ or less.

The movie shows the first 205 time units of the fine-grid releases at the same physical magnification, on a common color scale. Each frame averages 19 energy-density samples spaced 0.2 units apart. The contour is half the frame's peak energy density. The diameter marks the energy moment's long axis when the width ratio is at least 1.02. Its disappearance at a near-circle avoids assigning a direction to an unresolved axis.
