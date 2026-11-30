# The discrete angular-momentum budget

The undamped part of this solver uses centered leapfrog time steps, the five-point square-grid Laplacian and pointwise force `−3.24q + 0.30q³ − 0.03q⁵`. Both measurement disks are clear of the absorbing strips. The rotation generator is `R = x D_y − y D_x`, with centered differences. Clockwise spin is positive in these budgets. Let `M` mask a disk and use the inner product consisting of a cell-area-weighted sum.

The field measurement uses `K = ⟨p, M R q⟩`, with centered velocity `p`. Its skew-symmetric discrete version uses `S = (M R + R M)/2` and `K_s = ⟨p, S q⟩`. The difference between the stocks is an interface term evaluated on the same field. For this generator the linear lattice operator `A = Δ_h − 3.24` commutes with `R` in the homogeneous interior. The commutator with the disk mask gives a sum over grid edges crossing the circle.

For each nearest-neighbour edge with interior endpoint `i` and exterior endpoint `j`, add `[q_i (R q)_j − q_j (R q)_i]/2` to the linear outward flux. Let `f(q) = 0.30q³ − 0.03q⁵`, and choose `H(q) = −0.075q⁴ + 0.01q⁶`, so that `H′ = (f − q f′)/2`. The boundary correction `B = ⟨1, M R H(q)⟩` is subtracted from the linear flux to give `F_grid`. The nonlinear torque is `T = ⟨f(q), S q⟩ − B`. The density behind this last sum is `(f Rq − q Rf)/2 − R H`. The continuum chain rule cancels it pointwise. Centered differences on the square grid leave a measurable remainder. The integrated boundary correction at radius 40 is about 2 × 10⁻¹³ in either window.

For the leapfrog update, the centered stock obeys the following one-step relation in exact arithmetic.

```text
K_s(n+1) − K_s(n) = (dt/2) [(T − F_grid)(n) + (T − F_grid)(n+1)]
```

This follows by differencing the half-step stock `⟨(q_n − q_{n−1})/dt, S q_n⟩`. Skew symmetry cancels the quadratic velocity term. We compute the grid flux from the edge terms, the nonlinear torque from the field values, and the stock directly from field and velocity. The code never sets the torque equal to a budget residual. [Surface and volume measurements](torque.c) · [Time recording](spin.py)

A separate full-plane double-precision calculation evaluates the operators as volume sums. It checks seven individual one-step advances from each of the two restart seeds at both radii. The largest absolute one-step residual was 5.1 × 10⁻¹⁵. At the restart samples, the independently computed volume terms agree with the edge-based implementation to within 4.6 × 10⁻¹³. The production budget samples every fourth step, integrates by trapezoids and uses the compensated Metal evolution. Consequently its measured multi-turn residual includes temporal quadrature and finite arithmetic. [Independent native check](audit_native.py) · [Measured discrepancies](native-check.json)

The circular-stress receiver separately interpolates the physical gradients and integrates `−(∂r q)(∂θ q)` against arc length. Comparing this receiver with the original physical stock tests radiative accounting. Comparing the discrete flux and lattice torque with the skew stock tests the accounting of the actual mesh. The two measurements establish the size of the lattice contribution at this age and resolution. A convergence test at the same physical age is still needed for the continuum loss rate.
