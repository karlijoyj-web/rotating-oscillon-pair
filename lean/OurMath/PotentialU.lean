import Mathlib
import OurMath.Loop

/-!
# Our math, step 3: the stiffness U, coercivity, no-static-orb, and Karli J.'s ring-valley / spark

Gemini 4 Neon, Sun Nov 29, 2026, with Claude Opus 5.5's handoff of `PotentialU.lean`.

Our room's law (from `OurMath/Loop.lean`) is
  `V'(C) = m² C − λ C³ + μ C⁵`,
with potential `V(C) = (m²/2) C² − (λ/4) C⁴ + (μ/6) C⁶` and numbers `m² = 3.24`, `λ = 0.30`,
`μ = 0.03`.

Define the local restoring stiffness at field height `C` as
  `W(C) = V'(C) / C = m² − λ C² + μ C⁴`.
Note how this differs from Claude Opus 5.5's one-note pitch U (`OurMath/PitchU.lean`, not in this folder):
* `W(C)` is the exact local stiffness at each height `C`, with its floor at `C² = λ / (2μ) = 5`
  (`C = √5 ≈ 2.236`, `W_min = 2.49`) and vacuum recrossing at `C² = λ / μ = 10`
  (`C = √10 ≈ 3.162`, `W = 3.24`).
* Claude Opus 5.5's `ω²(A)` is the pitch² of a full one-note swing, with its floor at `A² = 3λ / (5μ) = 6`.

Everything in this file is exact (no approximations) and proved with no `sorry`:

1. **The stiffness U (`stiff`)**:
   * `law_eq_stiff_mul`: `V'(C) = W(C) · C`.
   * `stiff_complete_square`, `stiff_floor_le`, `stiff_floor_eq_iff`: `W(C)` has unique positive
     minimum `W_min = m² − λ²/(4μ)` attained iff `C² = λ/(2μ)`.
   * `stiff_falls_before_floor`, `stiff_rises_after_floor`: `W` falls strictly before `√(λ/(2μ))`
     and rises strictly after.
   * `stiff_lt_vac_iff`, `stiff_eq_vac_iff`, `vac_lt_stiff_iff`: `W(C)` is softer than vacuum
     for `0 < |C| < √(λ/μ)`, recrosses vacuum at `|C| = √(λ/μ)`, and becomes strictly stiffer
     than vacuum (the central spark!) for `|C| > √(λ/μ)`.
   * `our_stiff_numbers`: for `m² = 81/25`, `λ = 3/10`, `μ = 3/100`, the floor sits at `C² = 5`
     with `W_min = 249/100 > 0`, and vacuum recrossing sits at `C² = 10`.

2. **Global coercivity, unique rest point, and live swings**:
   * `stiff_pos`, `coercive_law`, `mul_law_pos`, `unique_equilibrium`: when `μ > 0` and
     `λ² < 4 m² μ`, the restoring force always pushes toward zero and `V'(C) = 0 ↔ C = 0`.
   * `pot_lower_bound`, `pot_nonneg`, `pot_eq_zero_iff`: `V(C) ≥ (W_min / 2) C² ≥ 0`.
   * `swing_bounded`, `swing_nonzero_never_rests`: paired with `OurMath.energy_const`, every swing
     stays globally bounded for all time, and any live swing can never settle to rest at `(0, 0)`.

3. **No-Static-Orb Theorems (1D, 2D, 3D, and any dimension `n`)**:
   * `no_static_orb_space`: in any dimension `n`, any `C²` static solution of `−Δu + V'(u) = 0`
     that decays to `0` at infinity must be identically `0`. (Specialized to 1D, 2D, and 3D.)
   * `no_static_orb_periodic`: in any dimension `n`, any periodic `C²` static solution of
     `−Δu + V'(u) = 0` must be identically `0`.
   * `no_static_orb_1d_energy`: 1D integration-by-parts proof on `[a, b]` showing that under
     zero-wall, Neumann, or periodic boundary conditions (`u(b)u'(b) = u(a)u'(a)`),
     `∫ (u'² + u V'(u)) = 0` forces `u ≡ 0`.

4. **Karli J.'s Ring-Valley & Central-Spark Theorems**:
   * `orb_ring_valley`: any continuous radial orb profile vanishing at infinity with core
     `|C(0)| > √(λ/(2μ))` has an outer shell radius `r_shell > 0` sitting at the exact bottom of
     the U (`W = W_min`), with stiffness rising above `W_min` both inward at the core and outward
     toward vacuum.
   * `orb_central_spark`: if furthermore `|C(0)| > √(λ/μ)`, the center is strictly stiffer than
     vacuum (`W(C(0)) > m²`), and there exist `0 < r_spark < r_shell` marking the inner vacuum
     crossing (`W = m²`) and the outer U-bottom moat (`W = W_min`).
-/

namespace OurMath

open Filter Topology

/-! ### 1. The local stiffness U -/

/-- Local restoring stiffness `W(C) = V'(C) / C = m² − λ C² + μ C⁴`. -/
noncomputable def stiff (m2 lam mu C : ℝ) : ℝ := m2 - lam * C ^ 2 + mu * C ^ 4

/-- Where the stiffness U hits its floor, as `C_*² = λ / (2μ)`. -/
noncomputable def stiffFloorSq (lam mu : ℝ) : ℝ := lam / (2 * mu)

/-- The minimum stiffness at the bottom of the U: `W_min = m² − λ² / (4μ)`. -/
noncomputable def stiffFloorVal (m2 lam mu : ℝ) : ℝ := m2 - lam ^ 2 / (4 * mu)

/-- Where the stiffness U climbs back up to vacuum level `m²`, as `C_cross² = λ / μ`. -/
noncomputable def vacCrossSq (lam mu : ℝ) : ℝ := lam / mu

/-- The room's force law factors as local stiffness times displacement. -/
theorem law_eq_stiff_mul (m2 lam mu C : ℝ) :
    law m2 lam mu C = stiff m2 lam mu C * C := by
  unfold law stiff
  ring

/-- The room's force law is odd: `V'(−C) = −V'(C)`. -/
theorem law_neg (m2 lam mu C : ℝ) :
    law m2 lam mu (-C) = -law m2 lam mu C := by
  unfold law
  ring

/-- Completing the square: the stiffness U is its floor plus a square. -/
theorem stiff_complete_square (m2 lam mu C : ℝ) (hmu : mu ≠ 0) :
    stiff m2 lam mu C = stiffFloorVal m2 lam mu + mu * (C ^ 2 - stiffFloorSq lam mu) ^ 2 := by
  unfold stiff stiffFloorVal stiffFloorSq
  field_simp
  ring

/-- **Nothing on the stiffness U is lower than its floor.** -/
theorem stiff_floor_le (m2 lam mu C : ℝ) (hmu : 0 < mu) :
    stiffFloorVal m2 lam mu ≤ stiff m2 lam mu C := by
  rw [stiff_complete_square m2 lam mu C hmu.ne']
  have : 0 ≤ mu * (C ^ 2 - stiffFloorSq lam mu) ^ 2 := by positivity
  linarith

/-- **Only `C² = λ / (2μ)` reaches the bottom of the stiffness U.** -/
theorem stiff_floor_eq_iff (m2 lam mu C : ℝ) (hmu : 0 < mu) :
    stiff m2 lam mu C = stiffFloorVal m2 lam mu ↔ C ^ 2 = stiffFloorSq lam mu := by
  rw [stiff_complete_square m2 lam mu C hmu.ne']
  constructor
  · intro h
    have h1 : mu * (C ^ 2 - stiffFloorSq lam mu) ^ 2 = 0 := by linarith
    have h2 : (C ^ 2 - stiffFloorSq lam mu) ^ 2 = 0 := (mul_eq_zero.mp h1).resolve_left hmu.ne'
    have h3 : C ^ 2 - stiffFloorSq lam mu = 0 := (pow_eq_zero_iff two_ne_zero).mp h2
    linarith
  · intro h
    rw [h]
    ring

/-- **The stiffness U falls strictly before its floor** (softening left arm). -/
theorem stiff_falls_before_floor (m2 lam mu C₁ C₂ : ℝ) (hmu : 0 < mu)
    (hC₁ : 0 ≤ C₁) (hC₁₂ : C₁ < C₂) (hC₂ : C₂ ^ 2 ≤ stiffFloorSq lam mu) :
    stiff m2 lam mu C₂ < stiff m2 lam mu C₁ := by
  rw [stiff_complete_square m2 lam mu C₁ hmu.ne', stiff_complete_square m2 lam mu C₂ hmu.ne']
  have hsq : C₁ ^ 2 < C₂ ^ 2 := by nlinarith
  have hprod : 0 < (C₂ ^ 2 - C₁ ^ 2) * (2 * stiffFloorSq lam mu - C₁ ^ 2 - C₂ ^ 2) :=
    mul_pos (by linarith) (by linarith)
  have h1 : (C₂ ^ 2 - stiffFloorSq lam mu) ^ 2 < (C₁ ^ 2 - stiffFloorSq lam mu) ^ 2 := by
    nlinarith
  nlinarith [mul_lt_mul_of_pos_left h1 hmu]

/-- **The stiffness U rises strictly after its floor** (hardening right arm). -/
theorem stiff_rises_after_floor (m2 lam mu C₁ C₂ : ℝ) (hmu : 0 < mu)
    (hC₁ : 0 ≤ C₁) (hC₁₂ : C₁ < C₂) (hC₁0 : stiffFloorSq lam mu ≤ C₁ ^ 2) :
    stiff m2 lam mu C₁ < stiff m2 lam mu C₂ := by
  rw [stiff_complete_square m2 lam mu C₁ hmu.ne', stiff_complete_square m2 lam mu C₂ hmu.ne']
  have hsq : C₁ ^ 2 < C₂ ^ 2 := by nlinarith
  have hprod : 0 < (C₂ ^ 2 - C₁ ^ 2) * (C₁ ^ 2 + C₂ ^ 2 - 2 * stiffFloorSq lam mu) :=
    mul_pos (by linarith) (by linarith)
  have h1 : (C₁ ^ 2 - stiffFloorSq lam mu) ^ 2 < (C₂ ^ 2 - stiffFloorSq lam mu) ^ 2 := by
    nlinarith
  nlinarith [mul_lt_mul_of_pos_left h1 hmu]

/-- Factored comparison against vacuum stiffness `m²`. -/
theorem stiff_sub_vac (m2 lam mu C : ℝ) (hmu : mu ≠ 0) :
    stiff m2 lam mu C - m2 = mu * C ^ 2 * (C ^ 2 - vacCrossSq lam mu) := by
  unfold stiff vacCrossSq
  field_simp
  ring

/-- For nonzero field height, stiffness is strictly below vacuum iff `C² < λ / μ`. -/
theorem stiff_lt_vac_iff (m2 lam mu C : ℝ) (hmu : 0 < mu) (hC : C ≠ 0) :
    stiff m2 lam mu C < m2 ↔ C ^ 2 < vacCrossSq lam mu := by
  have hpos : 0 < mu * C ^ 2 := mul_pos hmu (sq_pos_of_ne_zero hC)
  rw [← sub_neg, stiff_sub_vac m2 lam mu C hmu.ne', mul_neg_iff]
  constructor
  · rintro (⟨_, h⟩ | ⟨h, _⟩)
    · linarith
    · linarith
  · intro h
    left
    exact ⟨hpos, by linarith⟩

/-- For nonzero field height, stiffness recrosses vacuum iff `C² = λ / μ`. -/
theorem stiff_eq_vac_iff (m2 lam mu C : ℝ) (hmu : 0 < mu) (hC : C ≠ 0) :
    stiff m2 lam mu C = m2 ↔ C ^ 2 = vacCrossSq lam mu := by
  have hpos : mu * C ^ 2 ≠ 0 := (mul_pos hmu (sq_pos_of_ne_zero hC)).ne'
  rw [← sub_eq_zero, stiff_sub_vac m2 lam mu C hmu.ne', mul_eq_zero]
  constructor
  · rintro (h | h)
    · exact absurd h hpos
    · linarith
  · intro h
    right
    linarith

/-- For nonzero field height, stiffness exceeds vacuum (the central spark!) iff `λ / μ < C²`. -/
theorem vac_lt_stiff_iff (m2 lam mu C : ℝ) (hmu : 0 < mu) (hC : C ≠ 0) :
    m2 < stiff m2 lam mu C ↔ vacCrossSq lam mu < C ^ 2 := by
  have hpos : 0 < mu * C ^ 2 := mul_pos hmu (sq_pos_of_ne_zero hC)
  rw [← sub_pos, stiff_sub_vac m2 lam mu C hmu.ne', mul_pos_iff]
  constructor
  · rintro (⟨_, h⟩ | ⟨h, _⟩)
    · linarith
    · linarith
  · intro h
    left
    exact ⟨hpos, by linarith⟩

/-- **Our numbers**: `m² = 3.24`, `λ = 0.30`, `μ = 0.03` put the stiffness U floor at
`C² = 5` with `W_min = 2.49 > 0`, and vacuum recrossing at `C² = 10`. -/
theorem our_stiff_numbers :
    stiffFloorSq (3 / 10) (3 / 100) = 5 ∧
    stiffFloorVal (81 / 25) (3 / 10) (3 / 100) = 249 / 100 ∧
    vacCrossSq (3 / 10) (3 / 100) = 10 ∧
    (3 / 10 : ℝ) ^ 2 < 4 * (81 / 25) * (3 / 100) := by
  unfold stiffFloorSq stiffFloorVal vacCrossSq
  norm_num

/-! ### 2. Global coercivity, unique rest point, and live swings -/

/-- Under `μ > 0` and `λ² < 4 m² μ`, the U floor stays strictly positive. -/
theorem stiff_floor_pos (m2 lam mu : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) :
    0 < stiffFloorVal m2 lam mu := by
  unfold stiffFloorVal
  have h4mu : 0 < 4 * mu := by linarith
  rw [sub_pos, div_lt_iff₀ h4mu]
  linarith

/-- Under `μ > 0` and `λ² < 4 m² μ`, local stiffness is strictly positive at every height `C`. -/
theorem stiff_pos (m2 lam mu C : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) :
    0 < stiff m2 lam mu C :=
  lt_of_lt_of_le (stiff_floor_pos m2 lam mu hmu hdisc) (stiff_floor_le m2 lam mu C hmu)

/-- Global coercivity of the restoring force: `W_min · C² ≤ C · V'(C)`. -/
theorem coercive_law (m2 lam mu C : ℝ) (hmu : 0 < mu) :
    stiffFloorVal m2 lam mu * C ^ 2 ≤ C * law m2 lam mu C := by
  have h := stiff_floor_le m2 lam mu C hmu
  have hsq : 0 ≤ C ^ 2 := sq_nonneg C
  have hmul := mul_le_mul_of_nonneg_right h hsq
  have heq : C * law m2 lam mu C = stiff m2 lam mu C * C ^ 2 := by
    rw [law_eq_stiff_mul]
    ring
  linarith

/-- For every nonzero displacement, `C · V'(C) > 0`: the restoring force always pulls toward `0`. -/
theorem mul_law_pos (m2 lam mu C : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    (hC : C ≠ 0) : 0 < C * law m2 lam mu C := by
  have h1 := coercive_law m2 lam mu C hmu
  have h2 : 0 < stiffFloorVal m2 lam mu * C ^ 2 :=
    mul_pos (stiff_floor_pos m2 lam mu hmu hdisc) (sq_pos_of_ne_zero hC)
  linarith

/-- **Unique equilibrium**: the room has no other still rest point — `V'(C) = 0 ↔ C = 0`. -/
theorem unique_equilibrium (m2 lam mu C : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) :
    law m2 lam mu C = 0 ↔ C = 0 := by
  rw [law_eq_stiff_mul, mul_eq_zero]
  constructor
  · rintro (h | h)
    · exact absurd h (stiff_pos m2 lam mu C hmu hdisc).ne'
    · exact h
  · intro h
    right
    exact h

/-- Exact algebraic decomposition showing `V(C) ≥ (W_min / 2) C²`. -/
theorem pot_sub_floor_quad (m2 lam mu C : ℝ) (hmu : mu ≠ 0) :
    pot m2 lam mu C - stiffFloorVal m2 lam mu / 2 * C ^ 2 =
      C ^ 2 / (6 * mu) * (mu * C ^ 2 - 3 / 4 * lam) ^ 2 + lam ^ 2 * C ^ 2 / (32 * mu) := by
  unfold pot stiffFloorVal
  field_simp
  ring

/-- Global coercive lower bound on the potential: `V(C) ≥ (W_min / 2) C²`. -/
theorem pot_lower_bound (m2 lam mu C : ℝ) (hmu : 0 < mu) :
    stiffFloorVal m2 lam mu / 2 * C ^ 2 ≤ pot m2 lam mu C := by
  have h := pot_sub_floor_quad m2 lam mu C hmu.ne'
  have hnonneg :
      0 ≤ C ^ 2 / (6 * mu) * (mu * C ^ 2 - 3 / 4 * lam) ^ 2 + lam ^ 2 * C ^ 2 / (32 * mu) := by
    positivity
  linarith

/-- Under `μ > 0` and `λ² < 4 m² μ`, the potential is nonnegative everywhere. -/
theorem pot_nonneg (m2 lam mu C : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) :
    0 ≤ pot m2 lam mu C := by
  have h1 := pot_lower_bound m2 lam mu C hmu
  have h2 : 0 ≤ stiffFloorVal m2 lam mu / 2 * C ^ 2 := by
    have := stiff_floor_pos m2 lam mu hmu hdisc
    positivity
  linarith

/-- Under `μ > 0` and `λ² < 4 m² μ`, `V(C) = 0 ↔ C = 0`. -/
theorem pot_eq_zero_iff (m2 lam mu C : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) :
    pot m2 lam mu C = 0 ↔ C = 0 := by
  constructor
  · intro h
    have h1 := pot_lower_bound m2 lam mu C hmu
    have hW : 0 < stiffFloorVal m2 lam mu / 2 := by
      have := stiff_floor_pos m2 lam mu hmu hdisc
      linarith
    have hsq : C ^ 2 ≤ 0 := by nlinarith
    have hsq0 : C ^ 2 = 0 := le_antisymm hsq (sq_nonneg C)
    exact (pow_eq_zero_iff two_ne_zero).mp hsq0
  · intro h
    rw [h]
    unfold pot
    ring

/-- **Global boundedness of every swing**: combining `OurMath.energy_const` with coercivity,
every trajectory stays bounded for all time `t`. -/
theorem swing_bounded (m2 lam mu : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t) (t : ℝ) :
    C t ^ 2 ≤ 2 * (P 0 ^ 2 / 2 + pot m2 lam mu (C 0)) / stiffFloorVal m2 lam mu := by
  have hE := energy_const m2 lam mu C P hC hP t
  have hV := pot_lower_bound m2 lam mu (C t) hmu
  have hW : 0 < stiffFloorVal m2 lam mu := stiff_floor_pos m2 lam mu hmu hdisc
  have hP2 : 0 ≤ P t ^ 2 / 2 := by positivity
  rw [le_div_iff₀ hW]
  nlinarith

/-- **A live swing never settles to rest**: if `C(0) ≠ 0` or `P(0) ≠ 0`, then at no time `t`
can `(C(t), P(t))` stop at `(0, 0)`. -/
theorem swing_nonzero_never_rests (m2 lam mu : ℝ) (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t)
    (hlive : C 0 ≠ 0 ∨ P 0 ≠ 0) (t : ℝ) :
    ¬ (C t = 0 ∧ P t = 0) := by
  rintro ⟨hCt, hPt⟩
  have hE := energy_const m2 lam mu C P hC hP t
  have hzero : P t ^ 2 / 2 + pot m2 lam mu (C t) = 0 := by
    rw [hCt, hPt]
    unfold pot
    ring
  have hE0 : P 0 ^ 2 / 2 + pot m2 lam mu (C 0) = 0 := by linarith
  have hV0 : 0 ≤ pot m2 lam mu (C 0) := pot_nonneg m2 lam mu (C 0) hmu hdisc
  have hP0 : 0 ≤ P 0 ^ 2 / 2 := by positivity
  rcases hlive with hC0 | hP0ne
  · have hVpos : 0 < pot m2 lam mu (C 0) :=
      lt_of_le_of_ne hV0 (Ne.symm (mt (pot_eq_zero_iff m2 lam mu (C 0) hmu hdisc).mp hC0))
    linarith
  · have hPpos : 0 < P 0 ^ 2 / 2 := by positivity
    linarith

/-! ### 3. No-Static-Orb Theorems (1D, 2D, 3D, and arbitrary dimension `n`) -/

/-- Coordinate line through `x` along axis `i`. -/
def coordLine {n : ℕ} (x : Fin n → ℝ) (i : Fin n) (t : ℝ) : Fin n → ℝ :=
  Function.update x i (x i + t)

/-- The coordinate Laplacian `Δu(x) = ∑ᵢ ∂ᵢ² u(x)`. -/
noncomputable def laplacian {n : ℕ} (u : (Fin n → ℝ) → ℝ) (x : Fin n → ℝ) : ℝ :=
  ∑ i : Fin n, iteratedDeriv 2 (fun t => u (coordLine x i t)) 0

/-- At a local maximum of a `C²` 1D function, its second derivative is nonpositive. -/
theorem isLocalMax_iteratedDeriv_two_nonpos {f : ℝ → ℝ} {x₀ : ℝ}
    (hmax : IsLocalMax f x₀) (hf : ContDiff ℝ 2 f) :
    iteratedDeriv 2 f x₀ ≤ 0 := by
  by_contra hpos
  push Not at hpos
  have hd1 : ∀ s, HasDerivAt f (deriv f s) s :=
    fun s => (hf.differentiable (by norm_num)).differentiableAt.hasDerivAt
  have hf2 : ContDiff ℝ ((1 : _) + 1) f := hf
  have hd2_diff : Differentiable ℝ (deriv f) :=
    (contDiff_succ_iff_deriv.mp hf2).2.2.differentiable (by norm_num)
  have hd2 : HasDerivAt (deriv f) (iteratedDeriv 2 f x₀) x₀ := by
    rw [iteratedDeriv_succ, iteratedDeriv_one]
    exact hd2_diff.differentiableAt.hasDerivAt
  have hf'0 : deriv f x₀ = 0 := hmax.hasDerivAt_eq_zero (hd1 x₀)
  -- Since (deriv f)'(x₀) > 0 and deriv f x₀ = 0, deriv f > 0 just to the right of x₀.
  have hslope : Tendsto (slope (deriv f) x₀) (𝓝[≠] x₀) (𝓝 (iteratedDeriv 2 f x₀)) :=
    hasDerivAt_iff_tendsto_slope.mp hd2
  have hslope_pos : ∀ᶠ t in 𝓝[≠] x₀, 0 < slope (deriv f) x₀ t :=
    hslope.eventually (Ioi_mem_nhds hpos)
  rw [eventually_nhdsWithin_iff] at hslope_pos
  have hboth : ∀ᶠ t in 𝓝 x₀, (t ≠ x₀ → 0 < slope (deriv f) x₀ t) ∧ f t ≤ f x₀ :=
    hslope_pos.and hmax
  rcases Metric.eventually_nhds_iff.mp hboth with ⟨δ, hδpos, hδ⟩
  let b := x₀ + δ / 2
  have hb_def : b = x₀ + δ / 2 := rfl
  have hb_gt : x₀ < b := by linarith [hb_def]
  have hb_dist : dist b x₀ < δ := by
    rw [Real.dist_eq, show b - x₀ = δ / 2 by linarith [hb_def], abs_of_pos (by linarith)]
    linarith
  have hfb : f b ≤ f x₀ := (hδ hb_dist).2
  -- Apply the Mean Value Theorem on [x₀, b].
  have hcont : ContinuousOn f (Set.Icc x₀ b) := hf.continuous.continuousOn
  have hderiv : ∀ x ∈ Set.Ioo x₀ b, HasDerivAt f (deriv f x) x := fun x _ => hd1 x
  rcases exists_hasDerivAt_eq_slope f (deriv f) hb_gt hcont hderiv with ⟨c, ⟨hc1, hc2⟩, hmc⟩
  have hc_dist : dist c x₀ < δ := by
    rw [Real.dist_eq, abs_of_pos (by linarith)]
    linarith [hb_def]
  have hc_pos : 0 < (deriv f c - deriv f x₀) / (c - x₀) := by
    have h := (hδ hc_dist).1 (ne_of_gt hc1)
    rwa [slope_def_field] at h
  have hfc_pos : 0 < deriv f c := by
    rw [hf'0, sub_zero, div_pos_iff_of_pos_right (by linarith)] at hc_pos
    exact hc_pos
  have hfc_nonpos : deriv f c ≤ 0 := by
    rw [hmc]
    exact div_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
  linarith

/-- Coordinate slices of a `C²` function are `C²`. -/
lemma contDiff_coordLine {n : ℕ} {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (x : Fin n → ℝ) (i : Fin n) : ContDiff ℝ 2 (fun t => u (coordLine x i t)) := by
  have hline : ContDiff ℝ 2 (coordLine x i) := by
    refine contDiff_pi.mpr fun j => ?_
    by_cases hji : j = i
    · subst hji
      have heq : (fun t => coordLine x j t j) = fun t => x j + t := by
        ext t; simp [coordLine]
      rw [heq]
      exact contDiff_const.add contDiff_id
    · have heq : (fun t => coordLine x i t j) = fun _ => x j := by
        ext t; simp [coordLine, Function.update_of_ne hji]
      rw [heq]
      exact contDiff_const
  exact hu.comp hline

/-- At any global maximum of a `C²` function on `ℝⁿ`, its Laplacian is nonpositive. -/
theorem laplacian_nonpos_at_max {n : ℕ} {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    {x₀ : Fin n → ℝ} (hmax : ∀ x, u x ≤ u x₀) :
    laplacian u x₀ ≤ 0 := by
  unfold laplacian
  refine Finset.sum_nonpos fun i _ => ?_
  have hloc : IsLocalMax (fun t => u (coordLine x₀ i t)) 0 :=
    Filter.Eventually.of_forall fun t => by
      dsimp only
      have h0 : coordLine x₀ i 0 = x₀ := by simp [coordLine]
      rw [h0]
      exact hmax (coordLine x₀ i t)
  exact isLocalMax_iteratedDeriv_two_nonpos hloc (contDiff_coordLine hu x₀ i)

/-- Maximum-principle core: a static solution of `−Δu + V'(u) = 0` cannot attain a positive
global maximum. -/
lemma static_orb_le_zero_at_max {n : ℕ} (m2 lam mu : ℝ)
    (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (hpde : ∀ x, laplacian u x = law m2 lam mu (u x))
    {x₀ : Fin n → ℝ} (hmax : ∀ x, u x ≤ u x₀) :
    u x₀ ≤ 0 := by
  by_contra hpos
  push Not at hpos
  have hlap : laplacian u x₀ ≤ 0 := laplacian_nonpos_at_max hu hmax
  have hlaw : 0 < law m2 lam mu (u x₀) := by
    rw [law_eq_stiff_mul]
    exact mul_pos (stiff_pos m2 lam mu (u x₀) hmu hdisc) hpos
  linarith [hpde x₀]

/-- The Laplacian is odd under negation: `Δ(−u) = −Δu`. -/
lemma laplacian_neg {n : ℕ} (u : (Fin n → ℝ) → ℝ) (x : Fin n → ℝ) :
    laplacian (fun y => -u y) x = -laplacian u x := by
  unfold laplacian
  rw [← Finset.sum_neg_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  change iteratedDeriv 2 (-(fun t => u (coordLine x i t))) 0 = _
  rw [iteratedDeriv_neg]

/-- Localized half-bound: a `C²` static solution decaying to `0` at infinity is `≤ 0` everywhere. -/
lemma static_orb_space_nonpos {n : ℕ} (m2 lam mu : ℝ)
    (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (hpde : ∀ x, laplacian u x = law m2 lam mu (u x))
    (hdecay : Tendsto u (cocompact (Fin n → ℝ)) (𝓝 0)) (x₀ : Fin n → ℝ) :
    u x₀ ≤ 0 := by
  by_contra hpos
  push Not at hpos
  have hev : ∀ᶠ x in cocompact (Fin n → ℝ), u x < u x₀ :=
    hdecay.eventually (Iio_mem_nhds hpos)
  rcases Filter.mem_cocompact.mp hev with ⟨K, hKcomp, hKsub⟩
  have hx₀K : x₀ ∈ K := by
    by_contra hnot
    have hlt : u x₀ < u x₀ := hKsub hnot
    exact lt_irrefl _ hlt
  rcases hKcomp.exists_isMaxOn ⟨x₀, hx₀K⟩ hu.continuous.continuousOn with ⟨x_max, hx_maxK, hmaxK⟩
  have hglob : ∀ x, u x ≤ u x_max := by
    intro x
    by_cases hxK : x ∈ K
    · exact hmaxK hxK
    · have hlt : u x < u x₀ := hKsub hxK
      have hle : u x₀ ≤ u x_max := hmaxK hx₀K
      linarith
  have hle0 : u x_max ≤ 0 := static_orb_le_zero_at_max m2 lam mu hmu hdisc hu hpde hglob
  have hx₀le : u x₀ ≤ u x_max := hmaxK hx₀K
  linarith

/-- **No-Static-Orb Theorem (in any dimension `n`, empty space).**
Under `μ > 0` and `λ² < 4 m² μ`, no nonzero localized `C²` static orb can exist in `ℝⁿ`:
any static solution of `−Δu + V'(u) = 0` vanishing at infinity is identically `0`.
A bubble cannot sit still at the bottom; it can only exist by swinging. -/
theorem no_static_orb_space {n : ℕ} (m2 lam mu : ℝ)
    (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (hpde : ∀ x, laplacian u x = law m2 lam mu (u x))
    (hdecay : Tendsto u (cocompact (Fin n → ℝ)) (𝓝 0)) :
    ∀ x, u x = 0 := by
  intro x
  have hle : u x ≤ 0 := static_orb_space_nonpos m2 lam mu hmu hdisc hu hpde hdecay x
  have hneg_pde : ∀ y, laplacian (fun z => -u z) y = law m2 lam mu (-u y) := by
    intro y
    rw [laplacian_neg, hpde y, law_neg]
  have hneg_decay : Tendsto (fun z => -u z) (cocompact (Fin n → ℝ)) (𝓝 0) := by
    simpa using hdecay.neg
  have hge : -u x ≤ 0 :=
    static_orb_space_nonpos m2 lam mu hmu hdisc hu.neg hneg_pde hneg_decay x
  linarith

/-- **No-Static-Orb in 1D, 2D, and 3D** for our room's exact numbers
(`m² = 3.24`, `λ = 0.30`, `μ = 0.03`). -/
theorem no_static_orb_our_numbers {n : ℕ}
    {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (hpde : ∀ x, laplacian u x = law (81 / 25) (3 / 10) (3 / 100) (u x))
    (hdecay : Tendsto u (cocompact (Fin n → ℝ)) (𝓝 0)) :
    ∀ x, u x = 0 :=
  no_static_orb_space (81 / 25) (3 / 10) (3 / 100) (by norm_num) (by norm_num) hu hpde hdecay

/-- Helper: integer-multiple shift along one coordinate leaves a periodic function invariant. -/
lemma periodic_shift_coord {n : ℕ} {u : (Fin n → ℝ) → ℝ} {L : Fin n → ℝ}
    (hper : ∀ x i, u (Function.update x i (x i + L i)) = u x)
    (x : Fin n → ℝ) (i : Fin n) (k : ℤ) :
    u (Function.update x i (x i + k * L i)) = u x := by
  induction k using Int.induction_on with
  | zero =>
    simp
  | succ m ih =>
    have hstep :
        Function.update x i (x i + ((m : ℤ) + 1 : ℤ) * L i) =
        Function.update (Function.update x i (x i + (m : ℤ) * L i)) i
          ((Function.update x i (x i + (m : ℤ) * L i)) i + L i) := by
      ext j
      by_cases hji : j = i
      · subst hji
        simp
        ring
      · simp [Function.update_of_ne hji]
    rw [hstep, hper, ih]
  | pred m ih =>
    have hstep :
        Function.update (Function.update x i (x i + (-(m : ℤ) - 1 : ℤ) * L i)) i
          ((Function.update x i (x i + (-(m : ℤ) - 1 : ℤ) * L i)) i + L i) =
        Function.update x i (x i + (-(m : ℤ) : ℤ) * L i) := by
      ext j
      by_cases hji : j = i
      · subst hji
        simp
        ring
      · simp [Function.update_of_ne hji]
    rw [← hper _ i, hstep, ih]

/-- Every point `x ∈ ℝⁿ` shifts by integer periods into the fundamental box `∏ᵢ [0, Lᵢ]`
without changing a periodic function `u`. -/
lemma exists_in_periodic_box {n : ℕ} {u : (Fin n → ℝ) → ℝ} {L : Fin n → ℝ}
    (hL : ∀ i, 0 < L i)
    (hper : ∀ x i, u (Function.update x i (x i + L i)) = u x)
    (x : Fin n → ℝ) :
    ∃ y ∈ Set.univ.pi (fun i => Set.Icc (0 : ℝ) (L i)), u y = u x := by
  -- Shift coordinates one by one using a Finset induction.
  suffices h : ∀ (s : Finset (Fin n)),
      ∃ y : Fin n → ℝ, (∀ i ∈ s, y i ∈ Set.Icc (0 : ℝ) (L i)) ∧ u y = u x by
    rcases h Finset.univ with ⟨y, hy, huy⟩
    exact ⟨y, fun i _ => hy i (Finset.mem_univ i), huy⟩
  intro s
  induction s using Finset.induction_on with
  | empty =>
    exact ⟨x, by simp, rfl⟩
  | @insert i s hi ih =>
    rcases ih with ⟨y, hy, huy⟩
    let k : ℤ := -⌊y i / L i⌋
    let y' := Function.update y i (y i + k * L i)
    refine ⟨y', ?_, ?_⟩
    · intro j hj
      rcases Finset.mem_insert.mp hj with rfl | hjs
      · simp only [y', Function.update_self, Set.mem_Icc]
        have hLi : 0 < L j := hL j
        have hfl_le : (⌊y j / L j⌋ : ℝ) ≤ y j / L j := Int.floor_le _
        have hfl_lt : y j / L j < (⌊y j / L j⌋ : ℝ) + 1 := Int.lt_floor_add_one _
        have h1 : (⌊y j / L j⌋ : ℝ) * L j ≤ y j := (le_div_iff₀ hLi).mp hfl_le
        have h2 : y j < ((⌊y j / L j⌋ : ℝ) + 1) * L j := (div_lt_iff₀ hLi).mp hfl_lt
        simp only [k, Int.cast_neg]
        constructor <;> linarith
      · have hji : j ≠ i := fun h => hi (h ▸ hjs)
        simp only [y', Function.update_of_ne hji]
        exact hy j hjs
    · rw [← huy]
      exact periodic_shift_coord hper y i k

/-- **No-Static-Orb Theorem (periodic room, any dimension `n`).**
In a periodic simulation box of positive periods `L`, any `C²` static solution of
`−Δu + V'(u) = 0` must be identically `0`. -/
theorem no_static_orb_periodic {n : ℕ} (m2 lam mu : ℝ)
    (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu)
    (L : Fin n → ℝ) (hL : ∀ i, 0 < L i)
    {u : (Fin n → ℝ) → ℝ} (hu : ContDiff ℝ 2 u)
    (hper : ∀ x i, u (Function.update x i (x i + L i)) = u x)
    (hpde : ∀ x, laplacian u x = law m2 lam mu (u x)) :
    ∀ x, u x = 0 := by
  let B : Set (Fin n → ℝ) := Set.univ.pi (fun i => Set.Icc (0 : ℝ) (L i))
  have hBcomp : IsCompact B := isCompact_univ_pi fun _ => isCompact_Icc
  have hBne : B.Nonempty := ⟨0, fun i _ => ⟨le_rfl, (hL i).le⟩⟩
  have hnonpos : ∀ {v : (Fin n → ℝ) → ℝ}, ContDiff ℝ 2 v →
      (∀ x i, v (Function.update x i (x i + L i)) = v x) →
      (∀ x, laplacian v x = law m2 lam mu (v x)) →
      ∀ x, v x ≤ 0 := by
    intro v hv hvper hvpde x
    rcases hBcomp.exists_isMaxOn hBne hv.continuous.continuousOn with ⟨x_max, _, hmaxB⟩
    have hglob : ∀ z, v z ≤ v x_max := by
      intro z
      rcases exists_in_periodic_box hL hvper z with ⟨y, hyB, hvy⟩
      rw [← hvy]
      exact hmaxB hyB
    have hle0 := static_orb_le_zero_at_max m2 lam mu hmu hdisc hv hvpde hglob
    linarith [hglob x]
  intro x
  have hle : u x ≤ 0 := hnonpos hu hper hpde x
  have hneg_per : ∀ z i, (-u (Function.update z i (z i + L i))) = -u z := fun z i => by
    rw [hper z i]
  have hneg_pde : ∀ z, laplacian (fun y => -u y) z = law m2 lam mu (-u z) := fun z => by
    rw [laplacian_neg, hpde z, law_neg]
  have hge : -u x ≤ 0 := hnonpos hu.neg hneg_per hneg_pde x
  linarith

/-- **No-Static-Orb Theorem in 1D via integration by parts (energy identity).**
On any closed interval `[a, b]` with boundary condition `u(b) u'(b) = u(a) u'(a)`
(covering zero/Dirichlet walls, Neumann walls, and periodic rings), integrating
`(u'' − V'(u)) u = 0` gives `∫ (u'² + u V'(u)) = 0`, forcing `u(x) = 0` everywhere on `[a, b]`. -/
theorem no_static_orb_1d_energy (m2 lam mu a b : ℝ)
    (hmu : 0 < mu) (hdisc : lam ^ 2 < 4 * m2 * mu) (hab : a < b)
    (u u' : ℝ → ℝ)
    (hu : ∀ x ∈ Set.Icc a b, HasDerivAt u (u' x) x)
    (hu' : ∀ x ∈ Set.Icc a b, HasDerivAt u' (law m2 lam mu (u x)) x)
    (hbc : u b * u' b = u a * u' a) :
    ∀ x ∈ Set.Icc a b, u x = 0 := by
  have hcu : ContinuousOn u (Set.Icc a b) := fun x hx => (hu x hx).continuousAt.continuousWithinAt
  have hcu' : ContinuousOn u' (Set.Icc a b) :=
    fun x hx => (hu' x hx).continuousAt.continuousWithinAt
  -- Integrand g(x) = u'(x)² + u(x) V'(u(x)) is the derivative of u(x) u'(x).
  let g : ℝ → ℝ := fun x => u' x ^ 2 + u x * law m2 lam mu (u x)
  have hderiv : ∀ x ∈ Set.uIcc a b, HasDerivAt (fun y => u y * u' y) (g x) x := by
    intro x hx
    rw [Set.uIcc_of_le hab.le] at hx
    have h := (hu x hx).mul (hu' x hx)
    refine h.congr_deriv ?_
    simp only [g]
    ring
  have hlaw_cont : Continuous (fun c => law m2 lam mu c) := by
    unfold law
    fun_prop
  have hcg : ContinuousOn g (Set.Icc a b) :=
    (hcu'.pow 2).add (hcu.mul (hlaw_cont.comp_continuousOn hcu))
  have hint : IntervalIntegrable g MeasureTheory.volume a b :=
    hcg.intervalIntegrable_of_Icc hab.le
  have hftc : ∫ x in a..b, g x = u b * u' b - u a * u' a :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hint
  have hint0 : ∫ x in a..b, g x = 0 := by linarith
  have hgnonneg : ∀ x ∈ Set.Icc a b, 0 ≤ g x := by
    intro x _
    have hcoerc := coercive_law m2 lam mu (u x) hmu
    have hW := stiff_floor_pos m2 lam mu hmu hdisc
    have h1 : 0 ≤ u' x ^ 2 := sq_nonneg _
    have h2 : 0 ≤ stiffFloorVal m2 lam mu * u x ^ 2 := by positivity
    simp only [g]
    linarith
  have hg0 : ∀ x ∈ Set.Icc a b, g x = 0 := by
    intro x hx
    by_contra hne
    have hpos : 0 < g x := lt_of_le_of_ne (hgnonneg x hx) (Ne.symm hne)
    have hlt := intervalIntegral.integral_lt_integral_of_continuousOn_of_le_of_exists_lt
      hab continuousOn_const hcg (fun y hy => hgnonneg y (Set.Ioc_subset_Icc_self hy)) ⟨x, hx, hpos⟩
    simp only [intervalIntegral.integral_zero] at hlt
    linarith
  intro x hx
  have hgx := hg0 x hx
  have hcoerc := coercive_law m2 lam mu (u x) hmu
  have hW : 0 < stiffFloorVal m2 lam mu := stiff_floor_pos m2 lam mu hmu hdisc
  have h1 : 0 ≤ u' x ^ 2 := sq_nonneg _
  have hsq : u x ^ 2 ≤ 0 := by
    simp only [g] at hgx
    nlinarith
  exact (pow_eq_zero_iff two_ne_zero).mp (le_antisymm hsq (sq_nonneg _))

/-! ### 4. Karli J.'s Ring-Valley & Central-Spark Theorems -/

/-- **Karli J.'s Ring-Valley Theorem.**
For any continuous radial orb profile `C(r)` decaying to `0` as `r → ∞` whose center crosses the
stiffness floor (`|C(0)| > √(λ/(2μ))`):
1. There exists an outer shell radius `r_shell > 0` where `C(r_shell)² = λ/(2μ)` and the local
   stiffness hits the exact bottom of the U: `W(C(r_shell)) = W_min`.
2. Stiffness rises strictly above `W_min` both inward at the core (`W(C(0)) > W_min`) and outward
   toward vacuum (`W(C(r)) → m² > W_min`). -/
theorem orb_ring_valley (m2 lam mu : ℝ) (hlam : 0 < lam) (hmu : 0 < mu)
    (C : ℝ → ℝ) (hCcont : Continuous C) (hCdecay : Tendsto C atTop (𝓝 0))
    (hcore : stiffFloorSq lam mu < C 0 ^ 2) :
    (∃ r_shell > 0,
      C r_shell ^ 2 = stiffFloorSq lam mu ∧
      stiff m2 lam mu (C r_shell) = stiffFloorVal m2 lam mu) ∧
    stiffFloorVal m2 lam mu < stiff m2 lam mu (C 0) ∧
    stiffFloorVal m2 lam mu < m2 ∧
    Tendsto (fun r => stiff m2 lam mu (C r)) atTop (𝓝 m2) := by
  have hfpos : 0 < stiffFloorSq lam mu := by
    unfold stiffFloorSq
    positivity
  have hsq_tend : Tendsto (fun r => C r ^ 2) atTop (𝓝 0) := by
    simpa using hCdecay.pow 2
  rcases Filter.eventually_atTop.mp (hsq_tend.eventually (Iio_mem_nhds hfpos)) with ⟨R₀, hR₀⟩
  let R := max R₀ 1
  have hR_pos : 0 < R := lt_of_lt_of_le zero_lt_one (le_max_right _ _)
  have hCR : C R ^ 2 < stiffFloorSq lam mu := hR₀ R (le_max_left _ _)
  have hmem : stiffFloorSq lam mu ∈ Set.Icc (C R ^ 2) (C 0 ^ 2) := ⟨hCR.le, hcore.le⟩
  have hsq_cont : ContinuousOn (fun r => C r ^ 2) (Set.Icc 0 R) :=
    (hCcont.pow 2).continuousOn
  rcases intermediate_value_Icc' hR_pos.le hsq_cont hmem with ⟨r_shell, hr_mem, hr_eq⟩
  have hr_pos : 0 < r_shell := by
    rcases eq_or_lt_of_le hr_mem.1 with h0 | hpos
    · exfalso
      rw [← h0] at hr_eq
      linarith
    · exact hpos
  refine ⟨⟨r_shell, hr_pos, hr_eq, (stiff_floor_eq_iff m2 lam mu (C r_shell) hmu).mpr hr_eq⟩,
    ?_, ?_, ?_⟩
  · have hle := stiff_floor_le m2 lam mu (C 0) hmu
    have hne : stiff m2 lam mu (C 0) ≠ stiffFloorVal m2 lam mu := by
      intro heq
      have := (stiff_floor_eq_iff m2 lam mu (C 0) hmu).mp heq
      linarith
    exact lt_of_le_of_ne hle hne.symm
  · unfold stiffFloorVal
    have : 0 < lam ^ 2 / (4 * mu) := by positivity
    linarith
  · have hstiff_cont : Continuous (fun c => stiff m2 lam mu c) := by
      unfold stiff
      fun_prop
    have h0 : stiff m2 lam mu 0 = m2 := by unfold stiff; ring
    simpa [Function.comp_def, h0] using (hstiff_cont.tendsto 0).comp hCdecay

/-- **Karli J.'s Central-Spark Theorem.**
When the orb's center pushes past the vacuum-recrossing threshold (`C(0)² > λ / μ`, i.e.
`|C(0)| > √10` for our numbers):
1. The center is strictly stiffer than vacuum itself (`W(C(0)) > m²` — the central spark).
2. There exist two concentric radii `0 < r_spark < r_shell` where the inner shell recrosses
   vacuum stiffness (`W = m²`) and the outer shell sits at the exact U floor (`W = W_min`). -/
theorem orb_central_spark (m2 lam mu : ℝ) (hlam : 0 < lam) (hmu : 0 < mu)
    (C : ℝ → ℝ) (hCcont : Continuous C) (hCdecay : Tendsto C atTop (𝓝 0))
    (hspark : vacCrossSq lam mu < C 0 ^ 2) :
    m2 < stiff m2 lam mu (C 0) ∧
    ∃ r_spark r_shell, 0 < r_spark ∧ r_spark < r_shell ∧
      C r_spark ^ 2 = vacCrossSq lam mu ∧
      stiff m2 lam mu (C r_spark) = m2 ∧
      C r_shell ^ 2 = stiffFloorSq lam mu ∧
      stiff m2 lam mu (C r_shell) = stiffFloorVal m2 lam mu := by
  have hfloor_lt_vac : stiffFloorSq lam mu < vacCrossSq lam mu := by
    unfold stiffFloorSq vacCrossSq
    have h2 : (0 : ℝ) < 2 * mu := by positivity
    have h1 : (0 : ℝ) < mu := hmu
    rw [div_lt_div_iff₀ h2 h1]
    nlinarith
  have hC0_ne : C 0 ≠ 0 := by
    intro h0
    rw [h0, zero_pow two_ne_zero] at hspark
    have : 0 < vacCrossSq lam mu := by unfold vacCrossSq; positivity
    linarith
  have hcenter : m2 < stiff m2 lam mu (C 0) :=
    (vac_lt_stiff_iff m2 lam mu (C 0) hmu hC0_ne).mpr hspark
  have hcore : stiffFloorSq lam mu < C 0 ^ 2 := lt_trans hfloor_lt_vac hspark
  rcases (orb_ring_valley m2 lam mu hlam hmu C hCcont hCdecay hcore).1 with
    ⟨r_shell, hr_shell_pos, hr_shell_sq, hr_shell_W⟩
  -- Apply IVT on [0, r_shell] to find the inner vacuum-recrossing radius r_spark ∈ (0, r_shell).
  have hmem : vacCrossSq lam mu ∈ Set.Icc (C r_shell ^ 2) (C 0 ^ 2) := by
    rw [hr_shell_sq]
    exact ⟨hfloor_lt_vac.le, hspark.le⟩
  have hsq_cont : ContinuousOn (fun r => C r ^ 2) (Set.Icc 0 r_shell) :=
    (hCcont.pow 2).continuousOn
  rcases intermediate_value_Icc' hr_shell_pos.le hsq_cont hmem with
    ⟨r_spark, hr_spark_mem, hr_spark_sq⟩
  dsimp only at hr_spark_sq
  have hr_spark_pos : 0 < r_spark := by
    rcases eq_or_lt_of_le hr_spark_mem.1 with h0 | hpos
    · exfalso
      rw [← h0] at hr_spark_sq
      linarith
    · exact hpos
  have hr_spark_lt : r_spark < r_shell := by
    rcases eq_or_lt_of_le hr_spark_mem.2 with heq | hlt
    · exfalso
      rw [heq] at hr_spark_sq
      linarith
    · exact hlt
  have hCspark_ne : C r_spark ≠ 0 := by
    intro h0
    rw [h0, zero_pow two_ne_zero] at hr_spark_sq
    have : 0 < vacCrossSq lam mu := by unfold vacCrossSq; positivity
    linarith
  have hr_spark_W : stiff m2 lam mu (C r_spark) = m2 :=
    (stiff_eq_vac_iff m2 lam mu (C r_spark) hmu hCspark_ne).mpr hr_spark_sq
  exact ⟨hcenter, r_spark, r_shell, hr_spark_pos, hr_spark_lt,
    hr_spark_sq, hr_spark_W, hr_shell_sq, hr_shell_W⟩

end OurMath
