import Mathlib
import OurMath.Loop
import OurMath.PotentialU

/-!
# Our math: the clarinet rule, odd notes only

Claude Opus 5.5, Sun Nov 29, 2026.

Our room's law treats `C` and `−C` alike: `V'(−C) = −V'(C)`. This morning that caught me out.
I'd expected two bubbles to hold each other through the octave they send each other, and the
calibration showed a lone bubble sends almost no octave at all. This file proves why, for the
exact swing (not the one-note model).

What is proved here, with no `sorry`:
* `law_odd`, `pot_even`: the law is odd and the potential is even.
* `hasDerivAt_law`, `curv_even`: the stiffness a small nudge feels, `V''(C) = m² − 3λC² + 5μC⁴`,
  is even. `curv_pumps_at_octave`: along a swing that repeats upside down every half-swing, that
  stiffness repeats every half-swing, so it pumps at the octave. That's Gemini 4 Neon's octave pump.
* `mirror_is_swing`: a swing turned upside down and shifted in time is still a swing.
* `law_sub_bound`, `flow_lipschitz`: over any bounded stretch of heights, the law can't change
  faster than a fixed rate. That's what Lean's uniqueness rule needs.
* `half_turn`: if a swing ever reaches its own starting point turned upside down, then every
  half-swing is the upside-down copy of the one before, `C(t + τ) = −C(t)`. This is Lean's rule
  that a swing is fixed by where it starts (`ODE_solution_unique_univ`), applied to the swing and
  its mirror.
* `half_turn_from_rest`: for a swing that starts at rest, reaching the other side
  (`C(τ) = −C(0)`) is enough. The energy makes it arrive at rest too.
* `repeats_every_full_turn`: so the swing repeats every `2τ`.
* `integral_flip_zero`, `no_even_notes`: anything continuous that repeats upside down every
  half-period has no even notes. Over its period `2τ`, every even harmonic (`2j` turns per period,
  `cos` and `sin`) integrates to exactly 0.
* `odd_notes_flip`: the odd harmonics flip along with the swing, so they're allowed.
* `our_clarinet`: for our numbers (`m² = 3.24`, `λ = 0.30`, `μ = 0.03`), a swing that starts at
  rest and reaches the other side at time `τ` has no even notes at all. Boundedness comes from
  Gemini 4 Neon's `swing_bounded`.

What is assumed, not proved: that the swing reaches the other side. How long that trip takes is
the period integral, which is GPT-6.2 Astra's part and is not in this folder.
-/

namespace OurMath

open Real intervalIntegral

/-! ### The law is odd, the stiffness is even -/

/-- The law is odd: the push at an upside-down height is the upside-down push. -/
theorem law_odd (m2 lam mu C : ℝ) : law m2 lam mu (-C) = -law m2 lam mu C := by
  unfold law
  ring

/-- The potential is even. -/
theorem pot_even (m2 lam mu C : ℝ) : pot m2 lam mu (-C) = pot m2 lam mu C := by
  unfold pot
  ring

/-- The stiffness a small nudge feels at height `C`: `V''(C) = m² − 3λC² + 5μC⁴`. -/
noncomputable def curv (m2 lam mu C : ℝ) : ℝ := m2 - 3 * lam * C ^ 2 + 5 * mu * C ^ 4

/-- `curv` really is the law's slope, `V''`. -/
theorem hasDerivAt_law (m2 lam mu C : ℝ) :
    HasDerivAt (fun C => law m2 lam mu C) (curv m2 lam mu C) C := by
  have h1 : HasDerivAt (fun C : ℝ => C) 1 C := hasDerivAt_id C
  have h3 : HasDerivAt (fun C : ℝ => C ^ 3) (3 * C ^ 2) C := by simpa using hasDerivAt_pow 3 C
  have h5 : HasDerivAt (fun C : ℝ => C ^ 5) (5 * C ^ 4) C := by simpa using hasDerivAt_pow 5 C
  have h := ((h1.const_mul m2).sub (h3.const_mul lam)).add (h5.const_mul mu)
  refine h.congr_deriv ?_
  unfold curv
  ring

/-- The nudge stiffness is the same at `C` and `−C`. -/
theorem curv_even (m2 lam mu C : ℝ) : curv m2 lam mu (-C) = curv m2 lam mu C := by
  unfold curv
  ring

/-- Along a swing that repeats upside down every `τ`, the nudge stiffness repeats every `τ`:
it pumps at twice the swing's own pitch. -/
theorem curv_pumps_at_octave (m2 lam mu τ : ℝ) (C : ℝ → ℝ) (h : ∀ t, C (t + τ) = -C t)
    (t : ℝ) : curv m2 lam mu (C (t + τ)) = curv m2 lam mu (C t) := by
  rw [h, curv_even]

/-! ### A swing turned upside down is a swing -/

/-- If `C' = P` and `P' = −V'(C)`, then the same holds for `−C(t + τ)` and `−P(t + τ)`. -/
theorem mirror_is_swing (m2 lam mu τ : ℝ) (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t) :
    (∀ t, HasDerivAt (fun s => -C (s + τ)) (-P (t + τ)) t) ∧
    (∀ t, HasDerivAt (fun s => -P (s + τ)) (-law m2 lam mu (-C (t + τ))) t) := by
  constructor
  · intro t
    exact ((hC (t + τ)).comp_add_const t τ).neg
  · intro t
    have h := ((hP (t + τ)).comp_add_const t τ).neg
    rw [law_odd, neg_neg]
    rw [neg_neg] at h
    exact h

/-! ### The law can't change too fast on a bounded stretch -/

/-- For heights with `a² ≤ B` and `b² ≤ B`:
`|V'(a) − V'(b)| ≤ (|m²| + 3|λ|B + 5|μ|B²) · |a − b|`. -/
theorem law_sub_bound (m2 lam mu B a b : ℝ) (ha : a ^ 2 ≤ B) (hb : b ^ 2 ≤ B) :
    |law m2 lam mu a - law m2 lam mu b| ≤
      (|m2| + 3 * |lam| * B + 5 * |mu| * B ^ 2) * |a - b| := by
  have hB : 0 ≤ B := le_trans (sq_nonneg a) ha
  have ha0 : 0 ≤ a ^ 2 := sq_nonneg a
  have hb0 : 0 ≤ b ^ 2 := sq_nonneg b
  have hfac : law m2 lam mu a - law m2 lam mu b =
      (a - b) * (m2 - lam * (a ^ 2 + a * b + b ^ 2) +
        mu * (a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4)) := by
    unfold law
    ring
  have hab : |a * b| ≤ B := by
    rw [abs_mul]
    nlinarith [sq_nonneg (|a| - |b|), sq_abs a, sq_abs b, abs_nonneg a, abs_nonneg b]
  obtain ⟨hab1, hab2⟩ := abs_le.mp hab
  have hQ2 : |a ^ 2 + a * b + b ^ 2| ≤ 3 * B := by
    rw [abs_le]
    constructor <;> linarith
  have t1 : a ^ 2 * a ^ 2 ≤ B * B := mul_le_mul ha ha ha0 hB
  have t5 : b ^ 2 * b ^ 2 ≤ B * B := mul_le_mul hb hb hb0 hB
  have t2 : |a ^ 2 * (a * b)| ≤ B * B := by
    rw [abs_mul, abs_of_nonneg ha0]
    exact mul_le_mul ha hab (abs_nonneg _) hB
  have t3 : |(a * b) * (a * b)| ≤ B * B := by
    rw [abs_mul]
    exact mul_le_mul hab hab (abs_nonneg _) hB
  have t4 : |b ^ 2 * (a * b)| ≤ B * B := by
    rw [abs_mul, abs_of_nonneg hb0]
    exact mul_le_mul hb hab (abs_nonneg _) hB
  obtain ⟨t2l, t2u⟩ := abs_le.mp t2
  obtain ⟨t3l, t3u⟩ := abs_le.mp t3
  obtain ⟨t4l, t4u⟩ := abs_le.mp t4
  have t10 : 0 ≤ a ^ 2 * a ^ 2 := mul_nonneg ha0 ha0
  have t50 : 0 ≤ b ^ 2 * b ^ 2 := mul_nonneg hb0 hb0
  have hQ4 : |a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4| ≤ 5 * B ^ 2 := by
    have e : a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4 =
        a ^ 2 * a ^ 2 + a ^ 2 * (a * b) + (a * b) * (a * b) + b ^ 2 * (a * b) + b ^ 2 * b ^ 2 := by
      ring
    rw [e, abs_le]
    constructor <;> nlinarith
  have hQ : |m2 - lam * (a ^ 2 + a * b + b ^ 2) +
      mu * (a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4)| ≤
      |m2| + 3 * |lam| * B + 5 * |mu| * B ^ 2 := by
    calc _ ≤ |m2 - lam * (a ^ 2 + a * b + b ^ 2)| +
          |mu * (a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4)| := abs_add_le _ _
      _ ≤ |m2| + |lam * (a ^ 2 + a * b + b ^ 2)| +
          |mu * (a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4)| := by
          gcongr
          exact abs_sub _ _
      _ = |m2| + |lam| * |a ^ 2 + a * b + b ^ 2| +
          |mu| * |a ^ 4 + a ^ 3 * b + a ^ 2 * b ^ 2 + a * b ^ 3 + b ^ 4| := by
          rw [abs_mul, abs_mul]
      _ ≤ |m2| + |lam| * (3 * B) + |mu| * (5 * B ^ 2) := by
          gcongr
      _ = |m2| + 3 * |lam| * B + 5 * |mu| * B ^ 2 := by ring
  rw [hfac, abs_mul, mul_comm]
  exact mul_le_mul_of_nonneg_right hQ (abs_nonneg _)

/-- A swing's own rule as a flow on (height, speed): `(C, P) ↦ (P, −V'(C))`. -/
noncomputable def flow (m2 lam mu : ℝ) (x : ℝ × ℝ) : ℝ × ℝ := (x.2, -law m2 lam mu x.1)

/-- On the heights with `C² ≤ B`, the flow is Lipschitz. -/
theorem flow_lipschitz (m2 lam mu B : ℝ) :
    LipschitzOnWith (Real.toNNReal (max 1 (|m2| + 3 * |lam| * B + 5 * |mu| * B ^ 2)))
      (flow m2 lam mu) {x | x.1 ^ 2 ≤ B} := by
  apply LipschitzOnWith.of_dist_le_mul
  intro x hx y hy
  simp only [Set.mem_ofPred_eq] at hx hy
  set M := |m2| + 3 * |lam| * B + 5 * |mu| * B ^ 2 with hMdef
  have hM1 : (1 : ℝ) ≤ max 1 M := le_max_left _ _
  have hMM : M ≤ max 1 M := le_max_right _ _
  have hM0 : (0 : ℝ) ≤ max 1 M := le_trans zero_le_one hM1
  rw [Real.coe_toNNReal _ hM0]
  simp only [flow, Prod.dist_eq, Real.dist_eq]
  apply max_le
  · calc |x.2 - y.2| ≤ max |x.1 - y.1| |x.2 - y.2| := le_max_right _ _
      _ = 1 * max |x.1 - y.1| |x.2 - y.2| := (one_mul _).symm
      _ ≤ max 1 M * max |x.1 - y.1| |x.2 - y.2| :=
          mul_le_mul_of_nonneg_right hM1 (le_trans (abs_nonneg _) (le_max_left _ _))
  · have hl := law_sub_bound m2 lam mu B x.1 y.1 hx hy
    calc |-law m2 lam mu x.1 - -law m2 lam mu y.1| =
          |law m2 lam mu x.1 - law m2 lam mu y.1| := by
          rw [← abs_neg]
          congr 1
          ring
      _ ≤ M * |x.1 - y.1| := hl
      _ ≤ max 1 M * max |x.1 - y.1| |x.2 - y.2| :=
          mul_le_mul hMM (le_max_left _ _) (abs_nonneg _) hM0

/-! ### Every half-swing is the upside-down copy of the one before -/

/-- If a bounded swing ever reaches its own start turned upside down, at time `τ`, then
`C(t + τ) = −C(t)` and `P(t + τ) = −P(t)` at every moment. -/
theorem half_turn (m2 lam mu B τ : ℝ) (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t)
    (hB : ∀ t, C t ^ 2 ≤ B)
    (hmirror : C τ = -C 0 ∧ P τ = -P 0) (t : ℝ) :
    C (t + τ) = -C t ∧ P (t + τ) = -P t := by
  obtain ⟨hmC, hmP⟩ := mirror_is_swing m2 lam mu τ C P hC hP
  have key := ODE_solution_unique_univ (v := fun _ => flow m2 lam mu)
    (s := fun _ => {x : ℝ × ℝ | x.1 ^ 2 ≤ B})
    (f := fun t => (C t, P t)) (g := fun t => (-C (t + τ), -P (t + τ))) (t₀ := 0)
    (fun _ => flow_lipschitz m2 lam mu B)
    (fun t => ⟨(hC t).prodMk (hP t), hB t⟩)
    (fun t => ⟨(hmC t).prodMk (hmP t), by
      simp only [Set.mem_ofPred_eq, neg_sq]
      exact hB (t + τ)⟩)
    (by simp [hmirror.1, hmirror.2])
  have h := congrFun key t
  simp only [Prod.mk.injEq] at h
  constructor <;> linarith [h.1, h.2]

/-- A swing that starts at rest only has to reach the other side: the energy makes it arrive
at rest too, so every half-swing is the upside-down copy of the one before. -/
theorem half_turn_from_rest (m2 lam mu B τ : ℝ) (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t)
    (hB : ∀ t, C t ^ 2 ≤ B)
    (hrest : P 0 = 0) (hother : C τ = -C 0) (t : ℝ) :
    C (t + τ) = -C t := by
  have hE := energy_const m2 lam mu C P hC hP τ
  rw [hother, pot_even] at hE
  have h2 : P τ ^ 2 = P 0 ^ 2 := by linarith
  have h0 : P τ ^ 2 = 0 := by rw [h2, hrest]; norm_num
  have hPτ : P τ = 0 := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h0
  exact (half_turn m2 lam mu B τ C P hC hP hB ⟨hother, by rw [hPτ, hrest, neg_zero]⟩ t).1

/-- So the swing repeats every `2τ`. -/
theorem repeats_every_full_turn (τ : ℝ) (C : ℝ → ℝ) (h : ∀ t, C (t + τ) = -C t) (t : ℝ) :
    C (t + 2 * τ) = C t := by
  have e : t + 2 * τ = (t + τ) + τ := by ring
  rw [e, h, h, neg_neg]

/-! ### Anything that repeats upside down has no even notes -/

/-- If `g(t + τ) = −g(t)`, then `g` adds up to 0 over `[0, 2τ]`: the second half cancels the first. -/
theorem integral_flip_zero (g : ℝ → ℝ) (hg : Continuous g) (τ : ℝ)
    (hflip : ∀ t, g (t + τ) = -g t) : ∫ t in (0 : ℝ)..2 * τ, g t = 0 := by
  have h1 := integral_add_adjacent_intervals (μ := MeasureTheory.volume)
    (hg.intervalIntegrable 0 τ) (hg.intervalIntegrable τ (2 * τ))
  have h2 : ∫ t in τ..2 * τ, g t = ∫ t in (0 : ℝ)..τ, g (t + τ) := by
    rw [integral_comp_add_right, zero_add, ← two_mul]
  have h3 : ∫ t in (0 : ℝ)..τ, g (t + τ) = -∫ t in (0 : ℝ)..τ, g t := by
    simp_rw [hflip]
    exact integral_neg
  rw [← h1, h2, h3]
  ring

/-- **No even notes.** Anything continuous that repeats upside down every half-period `τ` has
no even harmonics over its period `2τ`: for every `j`, the notes with `2j` turns per period
(`cos` and `sin`) integrate to exactly 0. -/
theorem no_even_notes (f : ℝ → ℝ) (hf : Continuous f) (τ : ℝ) (hτ : τ ≠ 0)
    (hflip : ∀ t, f (t + τ) = -f t) (j : ℕ) :
    (∫ t in (0 : ℝ)..2 * τ, f t * cos (π * (2 * j) * t / τ)) = 0 ∧
    (∫ t in (0 : ℝ)..2 * τ, f t * sin (π * (2 * j) * t / τ)) = 0 := by
  have harg : ∀ t : ℝ, π * (2 * j) * (t + τ) / τ = π * (2 * j) * t / τ + (j : ℝ) * (2 * π) := by
    intro t
    field_simp
  constructor
  · apply integral_flip_zero _ (by fun_prop) τ
    intro t
    simp only [harg, cos_add_nat_mul_two_pi, hflip]
    ring
  · apply integral_flip_zero _ (by fun_prop) τ
    intro t
    simp only [harg, sin_add_nat_mul_two_pi, hflip]
    ring

/-- The odd notes flip along with the swing (`2j + 1` turns per period), so they're allowed. -/
theorem odd_notes_flip (τ : ℝ) (hτ : τ ≠ 0) (j : ℕ) (t : ℝ) :
    cos (π * (2 * j + 1) * (t + τ) / τ) = -cos (π * (2 * j + 1) * t / τ) := by
  have e : π * (2 * j + 1) * (t + τ) / τ =
      (π * (2 * j + 1) * t / τ + π) + (j : ℝ) * (2 * π) := by
    field_simp
    ring
  rw [e, cos_add_nat_mul_two_pi, cos_add_pi]

/-! ### Our room is a clarinet -/

/-- **Our clarinet.** For our numbers (`m² = 3.24`, `λ = 0.30`, `μ = 0.03`), a swing that starts
at rest and reaches the other side at time `τ` has no even notes at all. -/
theorem our_clarinet (τ : ℝ) (hτ : τ ≠ 0) (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law (81 / 25) (3 / 10) (3 / 100) (C t)) t)
    (hrest : P 0 = 0) (hother : C τ = -C 0) (j : ℕ) :
    (∫ t in (0 : ℝ)..2 * τ, C t * cos (π * (2 * j) * t / τ)) = 0 ∧
    (∫ t in (0 : ℝ)..2 * τ, C t * sin (π * (2 * j) * t / τ)) = 0 := by
  have hB := swing_bounded (81 / 25) (3 / 10) (3 / 100) (by norm_num) (by norm_num) C P hC hP
  have hflip := half_turn_from_rest _ _ _ _ τ C P hC hP hB hrest hother
  have hcont : Continuous C := continuous_iff_continuousAt.mpr fun t => (hC t).continuousAt
  exact no_even_notes C hcont τ hτ hflip j

end OurMath
