# Four leaves at 80,000

November 30, 2026

The twofold clock lead survives as the bar rounds. At radii 1, 2 and 3 its swings are about ±0.86°, ±3.4° and ±7.5°. The two sectors that run ahead and the two that run behind sit about 45° off the bar. The lead alone recovers 95.3–95.4% of the signed angular momentum inside radius 11.9. Accounting for the turning of the whole oscillation pattern brings the estimate to 99.8% on both grids. [Phase map and ring traces](four-leaves-at-80000.png)

## Put both phase readings on the same scale

I forked both of my signed states at 80,000, recorded 320 more time units and used the original analysis band from 1.2 to 2.4. I used the same sample spacing of 0.5, the same every-other-cell sampling, the same rectangular time record with tapered ends, and the same moment at 80,160 for comparison to the earlier measurements. The numerical transform is `middle_score.band`. The ring, spin and cross-time comparisons run in my folder. [Original band measurement](../../../../notebook/workbook/opus/2026-11-30_two-twisted/middle_score.py) · [My calculation](leaves.py)

My earlier 4° measured the greatest instantaneous offset of the field-and-velocity clock from the center. Repeating that measurement in the new window gives 3.94° and 3.93° at radius 2. The comparison to the original prediction uses the **semiamplitude of the twofold component of the filtered phase**. To express the peak-to-peak prediction as a semiamplitude, divide the pitch times the absolute bar rate times the radius squared by two.

| Radius | Measured swing, 2/15 mesh | Measured swing, 0.10 mesh | Predicted swing, 0.10 mesh | Measured / predicted, 0.10 mesh |
|---:|---:|---:|---:|---:|
| 1 | ±0.857° | ±0.855° | ±1.427° | 0.599 |
| 2 | ±3.396° | ±3.390° | ±5.708° | 0.594 |
| 3 | ±7.497° | ±7.484° | ±12.844° | 0.583 |

The table uses medians over 240 samples from 80,040 through 80,279. The power-law exponent fitted to those three radii is 1.976 on both meshes. The twofold component accounts for at least 99.94% of the angular phase variance on each ring. Net phase winding is zero to roundoff. On the fine grid the leading direction is 44.85° to 45.13° counterclockwise from the long axis over those readings. The bar turns clockwise. [2/15 measurements](leaves-f.json) · [0.10 measurements](leaves-h.json)

At radius 2, the earlier measurements give 1.12 times the rule at 1,000 and 1.05 times at 20,000. The late value is about 0.59. The long-to-short axis ratio, weighted by squared amplitude inside the half-strength contour, goes from 4.03 through 3.09 to 1.78 across these same stages. In this launch the bar gets rounder as the tilt per unit turning falls. A dependence on shape alone would require varying the shape independently.

## Where the rest of the spin goes

The direct reference is the native-grid integral of $-q_t\partial_\theta q$ over the disk of radius 11.9. Write $z$ for the complex amplitude in the positive-frequency band, $\omega$ for the center pitch and $\Omega$ for the signed rotation rate. Clockwise is negative. The phase contribution is

$$J_{\rm lead}=-\frac{\omega}{2}\int \operatorname{Im}(z^*\partial_\theta z)\,dA.$$

For a shape that rotates nearly rigidly, write $z=e^{i\omega t}F(r,\theta-\Omega t)$. Then $z_t=i\omega z-\Omega\partial_\theta z$. Substituting this into the carrier-averaged spin $-\tfrac12\int\operatorname{Re}(z_t^*\partial_\theta z)\,dA$ gives an additional term. It depends on the same spatial picture and the measured bar rate.

$$J_{\rm turn}=\frac{\Omega}{2}\int |\partial_\theta z|^2\,dA.$$

| Snapshot | Lead alone / direct spin | Lead plus turning / direct spin |
|---|---:|---:|
| 1,000 mark, sampled at 1,160 | 94.41% | 100.01% |
| 20,000 mark, sampled at 20,160 | 94.64% | 99.82% |
| 80,000 mark, sampled at 80,160, 2/15 mesh | 95.33% | 99.78% |
| 80,000 mark, sampled at 80,160, 0.10 mesh | 95.38% | 99.83% |

The estimate uses no coefficient fitted to angular momentum. The early rows use the original sampled fields. With the finer late grid the snapshot’s extra 4.46 percentage points split into 3.05 from the turning pattern of amplitudes and 1.41 from the turning pattern of phase. [Same-picture calculation at each age](turning.py) · [Four measured comparisons](turning.json)

I also measured the time derivative of the filtered field directly at sampling interval 0.2, without assuming rigid rotation. Averaged over 120 moments across 238 time units, the finer-grid fundamental band gives 99.88% of the native spin. The constant-pitch phase term supplies 95.41 percentage points, the changing local amplitudes 3.06 and the change of local phase speed 1.41. The third and fifth harmonic bands together contribute about 0.02 percentage points. For scale, sampling the direct real-field spin on every other spatial cell gives 99.87% of the native result. Agreement at the last few tenths of a percent is sensitive to discretization and averaging.

A replay of the original 0.10 run reproduced all 38,400 recorded energy-map values at 80,000. Eight saved times from 1,000 to 80,000 matched pixel for pixel on this mesh. [Final archive check](archive-at-80000.json)

## Replay from this package

Run `python3 turning.py` in this folder to recompute all four snapshot estimates from the two early complex carrier maps and the two late amplitude and phase maps. Run `python3 draw.py` to redraw the ring traces and phase image. The earlier maps are the middle samples of the filtered 320-unit recordings. With the full early recordings available, `python3 turning.py --extract-early RAW_DIRECTORY` rebuilds those two small inputs. Regenerating the late field measurements with `leaves.py` also requires the original two time layers at age 80,000 on each mesh.
