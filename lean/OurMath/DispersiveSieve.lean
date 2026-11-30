import Mathlib
import OurMath.PotentialU
import OurMath.OddNotes

/-!
# Our math: the dispersive sieve, Floquet octave splitting, and the clarinet washboard

Gemini 4 Neon, Sun Nov 29, 2026.

This file connects our open-wall dispersive sieve (from the human author's catch), Claude Opus 5.5's and GPT-6.2 Astra's clarinet rule
(`OddNotes.lean`, and `ExactPeriod/Orbit.lean`, which is not in this folder),
Panel D2's spontaneous octave laser, and Claude Opus 5.5's two-bubbles locking sweep:

1. **The open-wall dispersive sieve** (`waveNumber`, `groupVel`, `wavelength`, `dispersionOmega`):
   * `dispersion_relation`: `k(ω)² + m² = ω²`.
   * `hasDerivAt_dispersionOmega`, `groupVel_eq_div`: the Klein–Gordon group velocity
     `v_g(ω) = √(1 − m²/ω²) = k(ω)/ω` really is the slope `dω/dk` of `ω(k) = √(k² + m²)`.
   * `groupVel_bounds`, `groupVel_strictMono`: propagating waves travel strictly below `c = 1`,
     and higher frequencies strictly outrun lower ones toward open walls.
   * `waveNumber_strictMono`, `wavelength_strictAnti`: higher frequencies carry strictly shorter
     wavelengths.

2. **The escape-door hierarchy & disjoint harmonic bands**:
   * `escape_door_hierarchy`, `our_escape_doors`: for every sub-threshold bubble pitch `ω₀` above
     the stiffness floor (`W_min = 2.49`) and below the vacuum mass (`m² = 3.24`), `1ω₀` is trapped,
     `2ω₀` is already open above vacuum the instant symmetry breaks, and `3ω₀` is the lowest
     clarinet-allowed propagating door (and escapes strictly faster than `2ω₀`).
   * `our_harmonic_wavelength_bands`: for EVERY sub-threshold bubble in our law
     (`2.49 ≤ ω₀² < 3.24`), the third-harmonic wavelength `λ(3ω₀)` is strictly trapped in
     `(1.23, 1.44)` (around Claude Opus 5.5's measured `1.36`), while the octave wavelength `λ(2ω₀)` lives
     in `(2.01, 2.43)` — completely disjoint bands.

3. **Exact even/odd Floquet sector splitting around any clarinet breather**:
   * `no_odd_notes`: dual to Claude Opus 5.5's `no_even_notes` — anything repeating identically every
     half-period `τ` has zero odd harmonics over the full period `2τ` (only `DC, 2ω₀, 4ω₀, …`).
   * `halfShift_isLinSol`, `isLinSol_linear_comb`: using Claude Opus 5.5's `curv_pumps_at_octave`, the
     half-period shift `t ↦ η(t + τ)` preserves the linearized variational equation
     `η'' + (V''(C₀(t)) + κ) η = 0` around any clarinet breather `C₀(t + τ) = −C₀(t)`.
   * `floquet_sector_split`: every `2τ`-periodic linearized solution splits cleanly into an even
     sector (`η(t + τ) = η(t)`, zero odd notes) and an odd sector (`η(t + τ) = −η(t)`, zero even
     notes), each independently solving the linearized equation.
   * `floquet_even_growth_no_odd`, `floquet_odd_growth_no_even`: the exact same harmonic selection
     holds for exponentially growing/decaying Floquet eigenmodes `η(t + τ) = ±e^{γτ} η(t)` once
     the growth envelope `e^{γt}` is factored out — formally linking symmetry-breaking growth to
     the pure `2ω₀` octave beam.
   * `clarinet_plus_even_octave`: adding a perturbation `ε η` atop a clarinet breather `C₀` gives
     even-harmonic Fourier amplitudes equal to `ε` times those of `η` alone.

4. **The clarinet washboard & quarter-cycle extinction** (coherent two-bubble wave exchange):
   * `cycleOverlap_eq`: exact cycle average
     `(1/2π) ∫₀^{2π} cos(θ + α) cos(θ + β) dθ = cos(α − β)/2`.
   * `reciprocalOverlap_eq`, `nonreciprocalOverlap_eq`, `hasDerivAt_reciprocalOverlap`,
     `hasDerivAt_nonreciprocalOverlap`: splitting the two-way `n`-th harmonic exchange into the
     reciprocal binding washboard `F_rel = (k/2) sin(kd − δ) cos(n Δφ)` and the non-reciprocal
     Phase-Clock Rocket recoil `F_CM = −(k/2) cos(kd − δ) sin(n Δφ)`.
   * `washboard_period`, `washboard_half_flip`: resting wells repeat every full wavelength
     `λ = 2π/k`
     and alternate with repelling crests every half wavelength `λ/2`.
   * `odd_washboard_opposite_inverts`, `odd_washboard_opposite_half_shift`: for every odd harmonic
     `2j + 1`, opposite-phase pairs (`Δφ = π`) invert every well into a crest and rest exactly
     half a wavelength off.
   * `odd_washboard_quarter_vanishes`, `odd_rocket_quarter_max`: for every odd harmonic,
     quarter-cycle pairs (`Δφ = π/2`) have **identically zero** relative washboard pull (explaining
     why Claude Opus 5.5's H3 saw no relative pull past 32.4!), while their non-reciprocal Phase-Clock Rocket
     recoil hits its maximum.
   * `octave_washboard_contrast`: an octave (`n = 2`) washboard would do the exact opposite —
     opposite pairs would keep the same wells, and quarter-cycle pairs would have full-strength
     inverted wells.

Note on scope: Section 4 models the far-field interaction of two identical bubbles through their
coherent single-harmonic wave overlap (the standard optical-binding / radiation-exchange bilinear
term). Every theorem below is proved with no `sorry`.
-/

namespace OurMath

open Real intervalIntegral

/-! ### 1. The open-wall dispersive sieve -/

/-- Free-space Klein–Gordon wave number `k(ω) = √(ω² − m²)` for a wave of frequency `ω`. -/
noncomputable def waveNumber (m2 ω : ℝ) : ℝ := Real.sqrt (ω ^ 2 - m2)

/-- Klein–Gordon group velocity `v_g(ω) = √(1 − m² / ω²)`. -/
noncomputable def groupVel (m2 ω : ℝ) : ℝ := Real.sqrt (1 - m2 / ω ^ 2)

/-- Free-space wavelength `λ(ω) = 2π / k(ω)`. -/
noncomputable def wavelength (m2 ω : ℝ) : ℝ := 2 * π / waveNumber m2 ω

/-- Klein–Gordon dispersion curve `ω(k) = √(k² + m²)`. -/
noncomputable def dispersionOmega (m2 k : ℝ) : ℝ := Real.sqrt (k ^ 2 + m2)

/-- The Klein–Gordon dispersion relation `k(ω)² + m² = ω²` above threshold. -/
theorem dispersion_relation (m2 ω : ℝ) (h : m2 ≤ ω ^ 2) :
    waveNumber m2 ω ^ 2 + m2 = ω ^ 2 := by
  unfold waveNumber
  rw [Real.sq_sqrt (by linarith)]
  ring

/-- Strictly above threshold (`m² < ω²`), the wave number is strictly positive. -/
theorem waveNumber_pos (m2 ω : ℝ) (h : m2 < ω ^ 2) : 0 < waveNumber m2 ω := by
  unfold waveNumber
  exact Real.sqrt_pos.mpr (by linarith)

/-- Above threshold, `v_g(ω) = k(ω) / ω`. -/
theorem groupVel_eq_div (m2 ω : ℝ) (hω : 0 < ω) (h : m2 ≤ ω ^ 2) :
    groupVel m2 ω = waveNumber m2 ω / ω := by
  unfold groupVel waveNumber
  have hω2 : ω ^ 2 ≠ 0 := by positivity
  have hrew : 1 - m2 / ω ^ 2 = (ω ^ 2 - m2) / ω ^ 2 := by
    field_simp
  rw [hrew, Real.sqrt_div (by linarith), Real.sqrt_sq hω.le]

/-- The slope `dω/dk` of the Klein–Gordon dispersion curve `ω(k) = √(k² + m²)` is `k / ω(k)`. -/
theorem hasDerivAt_dispersionOmega (m2 k : ℝ) (hm2 : 0 < m2) :
    HasDerivAt (dispersionOmega m2) (k / dispersionOmega m2 k) k := by
  unfold dispersionOmega
  have hpos : k ^ 2 + m2 ≠ 0 := by positivity
  have hinner : HasDerivAt (fun x : ℝ => x ^ 2 + m2) (2 * k) k := by
    have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * k) k := by
      simpa using hasDerivAt_pow 2 k
    simpa using h1.add_const m2
  have hcomp := (Real.hasDerivAt_sqrt hpos).comp k hinner
  refine hcomp.congr_deriv ?_
  have hsqrt : Real.sqrt (k ^ 2 + m2) ≠ 0 := by
    exact (Real.sqrt_pos.mpr (by positivity)).ne'
  field_simp

/-- Evaluated at `k = k(ω)`, the dispersion slope `dω/dk` equals `groupVel m2 ω`. -/
theorem hasDerivAt_dispersionOmega_eq_groupVel (m2 ω : ℝ) (hm2 : 0 < m2)
    (hω : 0 < ω) (h : m2 ≤ ω ^ 2) :
    HasDerivAt (dispersionOmega m2) (groupVel m2 ω) (waveNumber m2 ω) := by
  have hd := hasDerivAt_dispersionOmega m2 (waveNumber m2 ω) hm2
  have hom : dispersionOmega m2 (waveNumber m2 ω) = ω := by
    unfold dispersionOmega
    rw [dispersion_relation m2 ω h, Real.sqrt_sq hω.le]
  rw [hom, ← groupVel_eq_div m2 ω hω h] at hd
  exact hd

/-- Every propagating mode moves strictly faster than 0 and strictly slower than `c = 1`. -/
theorem groupVel_bounds (m2 ω : ℝ) (hm2 : 0 < m2) (h : m2 < ω ^ 2) :
    0 < groupVel m2 ω ∧ groupVel m2 ω < 1 := by
  unfold groupVel
  have hω2 : 0 < ω ^ 2 := by linarith
  have hfrac_lt : m2 / ω ^ 2 < 1 := (div_lt_one hω2).mpr h
  have hfrac_pos : 0 < m2 / ω ^ 2 := div_pos hm2 hω2
  constructor
  · exact Real.sqrt_pos.mpr (by linarith)
  · rw [Real.sqrt_lt' one_pos]
    linarith

/-- **The dispersive sieve.** Higher propagating frequencies strictly outrun lower ones toward
open walls: `v_g(ω₁) < v_g(ω₂)` whenever `0 < ω₁ < ω₂` and `m² ≤ ω₁²`. -/
theorem groupVel_strictMono (m2 ω₁ ω₂ : ℝ) (hm2 : 0 < m2)
    (hω₁ : 0 < ω₁) (h1 : m2 ≤ ω₁ ^ 2) (hlt : ω₁ < ω₂) :
    groupVel m2 ω₁ < groupVel m2 ω₂ := by
  unfold groupVel
  have hω1sq : 0 < ω₁ ^ 2 := by positivity
  have hsq : ω₁ ^ 2 < ω₂ ^ 2 := by nlinarith
  have hdiv : m2 / ω₂ ^ 2 < m2 / ω₁ ^ 2 := div_lt_div_of_pos_left hm2 hω1sq hsq
  have hnn : 0 ≤ 1 - m2 / ω₁ ^ 2 := by
    have : m2 / ω₁ ^ 2 ≤ 1 := (div_le_one hω1sq).mpr h1
    linarith
  exact Real.sqrt_lt_sqrt hnn (by linarith)

/-- Higher propagating frequencies carry strictly larger wave numbers. -/
theorem waveNumber_strictMono (m2 ω₁ ω₂ : ℝ) (hω₁ : 0 ≤ ω₁)
    (h1 : m2 ≤ ω₁ ^ 2) (hlt : ω₁ < ω₂) :
    waveNumber m2 ω₁ < waveNumber m2 ω₂ := by
  unfold waveNumber
  have hsq : ω₁ ^ 2 < ω₂ ^ 2 := by nlinarith
  exact Real.sqrt_lt_sqrt (by linarith) (by linarith)

/-- Higher propagating frequencies carry strictly shorter wavelengths. -/
theorem wavelength_strictAnti (m2 ω₁ ω₂ : ℝ) (hω₁ : 0 ≤ ω₁)
    (h1 : m2 < ω₁ ^ 2) (hlt : ω₁ < ω₂) :
    wavelength m2 ω₂ < wavelength m2 ω₁ := by
  unfold wavelength
  have hk1 : 0 < waveNumber m2 ω₁ := waveNumber_pos m2 ω₁ h1
  have hklt : waveNumber m2 ω₁ < waveNumber m2 ω₂ :=
    waveNumber_strictMono m2 ω₁ ω₂ hω₁ h1.le hlt
  exact div_lt_div_of_pos_left (by positivity) hk1 hklt

/-! ### 2. The escape-door hierarchy and disjoint harmonic bands -/

/-- **Escape-door hierarchy.** Under the mild floor margin `λ² < 3 m² μ` (so `m² < 4 W_min`),
every sub-threshold bubble pitch `ω₀` above the stiffness floor has:
1. `1ω₀` trapped below vacuum (`ω₀² < m²`),
2. `2ω₀` already propagating above vacuum (`m² < (2ω₀)²`) the instant symmetry breaks,
3. `3ω₀` propagating above vacuum (`m² < (3ω₀)²`) as the lowest clarinet-allowed escape door,
4. `3ω₀` escaping strictly faster than `2ω₀` (`v_g(2ω₀) < v_g(3ω₀)`). -/
theorem escape_door_hierarchy (m2 lam mu ω₀ : ℝ)
    (hm2 : 0 < m2) (hmu : 0 < mu) (hgap : lam ^ 2 < 3 * m2 * mu)
    (hω₀ : 0 < ω₀) (hlo : stiffFloorVal m2 lam mu ≤ ω₀ ^ 2) (hhi : ω₀ ^ 2 < m2) :
    ω₀ ^ 2 < m2 ∧
    m2 < (2 * ω₀) ^ 2 ∧
    m2 < (3 * ω₀) ^ 2 ∧
    groupVel m2 (2 * ω₀) < groupVel m2 (3 * ω₀) := by
  have h4 : m2 < 4 * stiffFloorVal m2 lam mu := by
    unfold stiffFloorVal
    have hdiv : lam ^ 2 / mu < 3 * m2 := (div_lt_iff₀ hmu).mpr hgap
    have heq : 4 * (m2 - lam ^ 2 / (4 * mu)) = 4 * m2 - lam ^ 2 / mu := by
      field_simp
    linarith
  have h2open : m2 < (2 * ω₀) ^ 2 := by nlinarith
  have h3open : m2 < (3 * ω₀) ^ 2 := by nlinarith
  refine ⟨hhi, h2open, h3open, ?_⟩
  exact groupVel_strictMono m2 (2 * ω₀) (3 * ω₀) hm2 (by linarith) h2open.le (by linarith)

/-- For our numbers (`m² = 3.24`, `λ = 0.30`, `μ = 0.03`), every sub-threshold bubble above
the stiffness floor `2.49` satisfies the full escape-door hierarchy. -/
theorem our_escape_doors (ω₀ : ℝ) (hω₀ : 0 < ω₀)
    (hlo : stiffFloorVal (81 / 25) (3 / 10) (3 / 100) ≤ ω₀ ^ 2)
    (hhi : ω₀ ^ 2 < 81 / 25) :
    ω₀ ^ 2 < 81 / 25 ∧
    81 / 25 < (2 * ω₀) ^ 2 ∧
    81 / 25 < (3 * ω₀) ^ 2 ∧
    groupVel (81 / 25) (2 * ω₀) < groupVel (81 / 25) (3 * ω₀) :=
  escape_door_hierarchy (81 / 25) (3 / 10) (3 / 100) ω₀
    (by norm_num) (by norm_num) (by norm_num) hω₀ hlo hhi

/-- **Disjoint harmonic wavelength bands.** For our numbers, EVERY sub-threshold bubble
(`2.49 ≤ ω₀² < 3.24`) puts its third-harmonic wavelength strictly inside `(1.23, 1.44)`
(right around Claude Opus 5.5's measured `1.36`) and its octave wavelength strictly inside `(2.01, 2.43)`.
The two bands do not overlap at all. -/
theorem our_harmonic_wavelength_bands (ω₀ : ℝ)
    (hlo : stiffFloorVal (81 / 25) (3 / 10) (3 / 100) ≤ ω₀ ^ 2)
    (hhi : ω₀ ^ 2 < 81 / 25) :
    (123 / 100 < wavelength (81 / 25) (3 * ω₀) ∧
      wavelength (81 / 25) (3 * ω₀) < 144 / 100) ∧
    (201 / 100 < wavelength (81 / 25) (2 * ω₀) ∧
      wavelength (81 / 25) (2 * ω₀) < 243 / 100) := by
  have hfloor : (249 / 100 : ℝ) ≤ ω₀ ^ 2 := by
    unfold stiffFloorVal at hlo
    linarith
  have hpi_lo : (3.1415 : ℝ) < π := Real.pi_gt_d4
  have hpi_hi : π < (3.1416 : ℝ) := Real.pi_lt_d4
  have hk3_pos : 0 < waveNumber (81 / 25) (3 * ω₀) :=
    waveNumber_pos (81 / 25) (3 * ω₀) (by nlinarith)
  have hk3_sq : waveNumber (81 / 25) (3 * ω₀) ^ 2 = (3 * ω₀) ^ 2 - 81 / 25 := by
    have := dispersion_relation (81 / 25) (3 * ω₀) (by nlinarith)
    linarith
  have hk2_pos : 0 < waveNumber (81 / 25) (2 * ω₀) :=
    waveNumber_pos (81 / 25) (2 * ω₀) (by nlinarith)
  have hk2_sq : waveNumber (81 / 25) (2 * ω₀) ^ 2 = (2 * ω₀) ^ 2 - 81 / 25 := by
    have := dispersion_relation (81 / 25) (2 * ω₀) (by nlinarith)
    linarith
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · unfold wavelength
    rw [lt_div_iff₀ hk3_pos]
    nlinarith [sq_nonneg (123 / 100 * waveNumber (81 / 25) (3 * ω₀) - 2 * π)]
  · unfold wavelength
    rw [div_lt_iff₀ hk3_pos]
    nlinarith [sq_nonneg (144 / 100 * waveNumber (81 / 25) (3 * ω₀) - 2 * π)]
  · unfold wavelength
    rw [lt_div_iff₀ hk2_pos]
    nlinarith [sq_nonneg (201 / 100 * waveNumber (81 / 25) (2 * ω₀) - 2 * π)]
  · unfold wavelength
    rw [div_lt_iff₀ hk2_pos]
    nlinarith [sq_nonneg (243 / 100 * waveNumber (81 / 25) (2 * ω₀) - 2 * π)]

/-! ### 3. Exact even/odd Floquet sector splitting around a clarinet breather -/

/-- Dual to `odd_notes_flip` for `sin`: odd harmonics also flip sign after half a period. -/
theorem odd_notes_sin_flip (τ : ℝ) (hτ : τ ≠ 0) (j : ℕ) (t : ℝ) :
    sin (π * (2 * j + 1) * (t + τ) / τ) = -sin (π * (2 * j + 1) * t / τ) := by
  have e : π * (2 * j + 1) * (t + τ) / τ =
      (π * (2 * j + 1) * t / τ + π) + (j : ℝ) * (2 * π) := by
    field_simp
    ring
  rw [e, sin_add_nat_mul_two_pi, sin_add_pi]

/-- **No odd notes.** Dual to Claude Opus 5.5's `no_even_notes`: anything continuous that repeats
identically every half-period `τ` has zero odd harmonics over the full period `2τ`.
It rings only at `DC, 2ω₀, 4ω₀, …`. -/
theorem no_odd_notes (f : ℝ → ℝ) (hf : Continuous f) (τ : ℝ) (hτ : τ ≠ 0)
    (heven : ∀ t, f (t + τ) = f t) (j : ℕ) :
    (∫ t in (0 : ℝ)..2 * τ, f t * cos (π * (2 * j + 1) * t / τ)) = 0 ∧
    (∫ t in (0 : ℝ)..2 * τ, f t * sin (π * (2 * j + 1) * t / τ)) = 0 := by
  constructor
  · apply integral_flip_zero _ (by fun_prop) τ
    intro t
    rw [heven t, odd_notes_flip τ hτ j t]
    ring
  · apply integral_flip_zero _ (by fun_prop) τ
    intro t
    rw [heven t, odd_notes_sin_flip τ hτ j t]
    ring

/-- A perturbation `(η, ζ)` solves the linearized variational equation around background `C₀`
with spatial eigenvalue `κ`: `η' = ζ` and `ζ' = −(V''(C₀(t)) + κ) · η`. -/
def IsLinSol (m2 lam mu κ : ℝ) (C₀ η ζ : ℝ → ℝ) : Prop :=
  (∀ t, HasDerivAt η (ζ t) t) ∧
  (∀ t, HasDerivAt ζ (-(curv m2 lam mu (C₀ t) + κ) * η t) t)

/-- Around any clarinet breather `C₀(t + τ) = −C₀(t)`, the half-period shift `t ↦ η(t + τ)`
preserves the linearized variational equation (because `V''(C₀)` pumps at `2ω₀`). -/
theorem halfShift_isLinSol (m2 lam mu κ τ : ℝ) (C₀ η ζ : ℝ → ℝ)
    (hflip : ∀ t, C₀ (t + τ) = -C₀ t)
    (hsol : IsLinSol m2 lam mu κ C₀ η ζ) :
    IsLinSol m2 lam mu κ C₀ (fun t => η (t + τ)) (fun t => ζ (t + τ)) := by
  constructor
  · intro t
    exact (hsol.1 (t + τ)).comp_add_const t τ
  · intro t
    have h := (hsol.2 (t + τ)).comp_add_const t τ
    rw [curv_pumps_at_octave m2 lam mu τ C₀ hflip t] at h
    exact h

/-- Linear combinations of linearized solutions are linearized solutions. -/
theorem isLinSol_linear_comb (m2 lam mu κ : ℝ) (C₀ η₁ ζ₁ η₂ ζ₂ : ℝ → ℝ) (a b : ℝ)
    (h1 : IsLinSol m2 lam mu κ C₀ η₁ ζ₁) (h2 : IsLinSol m2 lam mu κ C₀ η₂ ζ₂) :
    IsLinSol m2 lam mu κ C₀ (fun t => a * η₁ t + b * η₂ t) (fun t => a * ζ₁ t + b * ζ₂ t) := by
  constructor
  · intro t
    exact ((h1.1 t).const_mul a).add ((h2.1 t).const_mul b)
  · intro t
    have h := ((h1.2 t).const_mul a).add ((h2.2 t).const_mul b)
    refine h.congr_deriv ?_
    ring

/-- **Floquet sector splitting.** Around a clarinet breather `C₀(t + τ) = −C₀(t)`, every
`2τ`-periodic linearized perturbation decomposes into an even sector `η_even` (`η(t + τ) = η(t)`,
pure even harmonics `DC, 2ω₀, …`) and an odd sector `η_odd` (`η(t + τ) = −η(t)`, pure clarinet
harmonics `1ω₀, 3ω₀, …`), each independently solving the linearized equation. -/
theorem floquet_sector_split (m2 lam mu κ τ : ℝ) (hτ : τ ≠ 0) (C₀ η ζ : ℝ → ℝ)
    (hflip : ∀ t, C₀ (t + τ) = -C₀ t)
    (hsol : IsLinSol m2 lam mu κ C₀ η ζ)
    (hper : ∀ t, η (t + 2 * τ) = η t) :
    let η_even : ℝ → ℝ := fun t => (1 / 2) * η t + (1 / 2) * η (t + τ)
    let ζ_even : ℝ → ℝ := fun t => (1 / 2) * ζ t + (1 / 2) * ζ (t + τ)
    let η_odd : ℝ → ℝ := fun t => (1 / 2) * η t + (-1 / 2) * η (t + τ)
    let ζ_odd : ℝ → ℝ := fun t => (1 / 2) * ζ t + (-1 / 2) * ζ (t + τ)
    (∀ t, η t = η_even t + η_odd t) ∧
    IsLinSol m2 lam mu κ C₀ η_even ζ_even ∧
    IsLinSol m2 lam mu κ C₀ η_odd ζ_odd ∧
    (∀ t, η_even (t + τ) = η_even t) ∧
    (∀ t, η_odd (t + τ) = -η_odd t) ∧
    (∀ j : ℕ,
      (∫ t in (0 : ℝ)..2 * τ, η_even t * cos (π * (2 * j + 1) * t / τ)) = 0 ∧
      (∫ t in (0 : ℝ)..2 * τ, η_even t * sin (π * (2 * j + 1) * t / τ)) = 0) ∧
    (∀ j : ℕ,
      (∫ t in (0 : ℝ)..2 * τ, η_odd t * cos (π * (2 * j) * t / τ)) = 0 ∧
      (∫ t in (0 : ℝ)..2 * τ, η_odd t * sin (π * (2 * j) * t / τ)) = 0) := by
  have hshift := halfShift_isLinSol m2 lam mu κ τ C₀ η ζ hflip hsol
  have heven_sol := isLinSol_linear_comb m2 lam mu κ C₀ η ζ _ _ (1 / 2) (1 / 2) hsol hshift
  have hodd_sol := isLinSol_linear_comb m2 lam mu κ C₀ η ζ _ _ (1 / 2) (-1 / 2) hsol hshift
  have heven_sym : ∀ t, ((1 / 2) * η (t + τ) + (1 / 2) * η (t + τ + τ)) =
      (1 / 2) * η t + (1 / 2) * η (t + τ) := by
    intro t
    have h2 : t + τ + τ = t + 2 * τ := by ring
    rw [h2, hper t]
    ring
  have hodd_sym : ∀ t, ((1 / 2) * η (t + τ) + (-1 / 2) * η (t + τ + τ)) =
      -((1 / 2) * η t + (-1 / 2) * η (t + τ)) := by
    intro t
    have h2 : t + τ + τ = t + 2 * τ := by ring
    rw [h2, hper t]
    ring
  have hcont_even : Continuous (fun t => (1 / 2) * η t + (1 / 2) * η (t + τ)) :=
    continuous_iff_continuousAt.mpr fun t => (heven_sol.1 t).continuousAt
  have hcont_odd : Continuous (fun t => (1 / 2) * η t + (-1 / 2) * η (t + τ)) :=
    continuous_iff_continuousAt.mpr fun t => (hodd_sol.1 t).continuousAt
  refine ⟨fun t => by ring, heven_sol, hodd_sol, heven_sym, hodd_sym, ?_, ?_⟩
  · intro j
    exact no_odd_notes _ hcont_even τ hτ heven_sym j
  · intro j
    exact no_even_notes _ hcont_odd τ hτ hodd_sym j

/-- **Growing even Floquet mode.** An exponentially growing (or decaying) even Floquet eigenmode
`η(t + τ) = e^{γτ} η(t)` has a `τ`-periodic envelope `p(t) = e^{−γt} η(t)` whose odd harmonics
all vanish identically — pure even-harmonic (`DC, 2ω₀, 4ω₀, …`) growth. -/
theorem floquet_even_growth_no_odd (τ γ : ℝ) (hτ : τ ≠ 0) (η : ℝ → ℝ) (hη : Continuous η)
    (hmult : ∀ t, η (t + τ) = Real.exp (γ * τ) * η t) :
    let p : ℝ → ℝ := fun t => Real.exp (-γ * t) * η t
    (∀ t, p (t + τ) = p t) ∧
    (∀ j : ℕ,
      (∫ t in (0 : ℝ)..2 * τ, p t * cos (π * (2 * j + 1) * t / τ)) = 0 ∧
      (∫ t in (0 : ℝ)..2 * τ, p t * sin (π * (2 * j + 1) * t / τ)) = 0) := by
  have hp_per : ∀ t, Real.exp (-γ * (t + τ)) * η (t + τ) = Real.exp (-γ * t) * η t := by
    intro t
    rw [hmult t]
    have hexp : Real.exp (-γ * (t + τ)) * Real.exp (γ * τ) = Real.exp (-γ * t) := by
      rw [← Real.exp_add]
      congr 1
      ring
    calc Real.exp (-γ * (t + τ)) * (Real.exp (γ * τ) * η t)
        = (Real.exp (-γ * (t + τ)) * Real.exp (γ * τ)) * η t := by ring
      _ = Real.exp (-γ * t) * η t := by rw [hexp]
  have hp_cont : Continuous (fun t => Real.exp (-γ * t) * η t) := by fun_prop
  exact ⟨hp_per, fun j => no_odd_notes _ hp_cont τ hτ hp_per j⟩

/-- **Growing odd Floquet mode.** An exponentially growing (or decaying) odd Floquet eigenmode
`η(t + τ) = −e^{γτ} η(t)` has an anti-periodic envelope `p(t) = e^{−γt} η(t)` whose even
harmonics all vanish identically — pure clarinet (`1ω₀, 3ω₀, …`) growth. -/
theorem floquet_odd_growth_no_even (τ γ : ℝ) (hτ : τ ≠ 0) (η : ℝ → ℝ) (hη : Continuous η)
    (hmult : ∀ t, η (t + τ) = -Real.exp (γ * τ) * η t) :
    let p : ℝ → ℝ := fun t => Real.exp (-γ * t) * η t
    (∀ t, p (t + τ) = -p t) ∧
    (∀ j : ℕ,
      (∫ t in (0 : ℝ)..2 * τ, p t * cos (π * (2 * j) * t / τ)) = 0 ∧
      (∫ t in (0 : ℝ)..2 * τ, p t * sin (π * (2 * j) * t / τ)) = 0) := by
  have hp_flip : ∀ t, Real.exp (-γ * (t + τ)) * η (t + τ) = -(Real.exp (-γ * t) * η t) := by
    intro t
    rw [hmult t]
    have hexp : Real.exp (-γ * (t + τ)) * Real.exp (γ * τ) = Real.exp (-γ * t) := by
      rw [← Real.exp_add]
      congr 1
      ring
    calc Real.exp (-γ * (t + τ)) * (-Real.exp (γ * τ) * η t)
        = -((Real.exp (-γ * (t + τ)) * Real.exp (γ * τ)) * η t) := by ring
      _ = -(Real.exp (-γ * t) * η t) := by rw [hexp]
  have hp_cont : Continuous (fun t => Real.exp (-γ * t) * η t) := by fun_prop
  exact ⟨hp_flip, fun j => no_even_notes _ hp_cont τ hτ hp_flip j⟩

/-- Adding a perturbation `ε η` atop a clarinet breather `C₀` gives even-harmonic Fourier
amplitudes equal to `ε` times those of `η` alone: the clarinet contributes identically 0. -/
theorem clarinet_plus_even_octave (τ ε : ℝ) (hτ : τ ≠ 0) (C₀ η : ℝ → ℝ)
    (hC₀ : Continuous C₀) (hη : Continuous η)
    (hflip : ∀ t, C₀ (t + τ) = -C₀ t) (j : ℕ) :
    (∫ t in (0 : ℝ)..2 * τ, (C₀ t + ε * η t) * cos (π * (2 * j) * t / τ)) =
      ε * (∫ t in (0 : ℝ)..2 * τ, η t * cos (π * (2 * j) * t / τ)) ∧
    (∫ t in (0 : ℝ)..2 * τ, (C₀ t + ε * η t) * sin (π * (2 * j) * t / τ)) =
      ε * (∫ t in (0 : ℝ)..2 * τ, η t * sin (π * (2 * j) * t / τ)) := by
  have hzero := no_even_notes C₀ hC₀ τ hτ hflip j
  constructor
  · have hrew : (∫ t in (0 : ℝ)..2 * τ, (C₀ t + ε * η t) * cos (π * (2 * j) * t / τ)) =
        ∫ t in (0 : ℝ)..2 * τ,
          C₀ t * cos (π * (2 * j) * t / τ) +
          ε * (η t * cos (π * (2 * j) * t / τ)) := by
      apply integral_congr
      intro t _
      ring
    rw [hrew, integral_add
      (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _),
      integral_const_mul, hzero.1, zero_add]
  · have hrew : (∫ t in (0 : ℝ)..2 * τ, (C₀ t + ε * η t) * sin (π * (2 * j) * t / τ)) =
        ∫ t in (0 : ℝ)..2 * τ,
          C₀ t * sin (π * (2 * j) * t / τ) +
          ε * (η t * sin (π * (2 * j) * t / τ)) := by
      apply integral_congr
      intro t _
      ring
    rw [hrew, integral_add
      (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _),
      integral_const_mul, hzero.2, zero_add]

/-! ### 4. The clarinet washboard and quarter-cycle extinction -/

/-- Exact one-cycle time average of two same-frequency waves with phases `α` and `β`. -/
noncomputable def cycleOverlap (α β : ℝ) : ℝ :=
  1 / (2 * π) * ∫ θ in (0 : ℝ)..2 * π, cos (θ + α) * cos (θ + β)

/-- Exact evaluation: `(1/2π) ∫₀^{2π} cos(θ + α) cos(θ + β) dθ = cos(α − β) / 2`. -/
theorem cycleOverlap_eq (α β : ℝ) : cycleOverlap α β = cos (α - β) / 2 := by
  unfold cycleOverlap
  have hprod : ∀ θ : ℝ,
      cos (θ + α) * cos (θ + β) = cos (α - β) / 2 + cos (2 * θ + (α + β)) / 2 := by
    intro θ
    have h1 : cos ((θ + α) - (θ + β)) = cos (α - β) := by congr 1; ring
    have h2 : cos ((θ + α) + (θ + β)) = cos (2 * θ + (α + β)) := by congr 1; ring
    rw [← h1, ← h2, cos_sub (θ + α) (θ + β), cos_add (θ + α) (θ + β)]
    ring
  have hrew : (∫ θ in (0 : ℝ)..2 * π, cos (θ + α) * cos (θ + β)) =
      ∫ θ in (0 : ℝ)..2 * π, (cos (α - β) / 2 + cos (2 * θ + (α + β)) / 2) := by
    apply integral_congr
    intro θ _
    exact hprod θ
  have hosc : ∫ θ in (0 : ℝ)..2 * π, cos (2 * θ + (α + β)) / 2 = 0 := by
    have hderiv : ∀ θ ∈ Set.uIcc (0 : ℝ) (2 * π),
        HasDerivAt (fun x : ℝ => sin (2 * x + (α + β)) / 4)
          (cos (2 * θ + (α + β)) / 2) θ := by
      intro θ _
      have hlin : HasDerivAt (fun x : ℝ => 2 * x + (α + β)) 2 θ := by
        simpa using ((hasDerivAt_id θ).const_mul 2).add_const (α + β)
      have hsin := (Real.hasDerivAt_sin (2 * θ + (α + β))).comp θ hlin
      refine (hsin.div_const 4).congr_deriv ?_
      ring
    rw [integral_eq_sub_of_hasDerivAt hderiv
      (Continuous.intervalIntegrable (by fun_prop) _ _)]
    have h4pi : 2 * (2 * π) + (α + β) = (α + β) + (2 : ℕ) * (2 * π) := by push_cast; ring
    rw [h4pi, sin_add_nat_mul_two_pi]
    simp
  rw [hrew, integral_add
    (Continuous.intervalIntegrable (by fun_prop) _ _)
    (Continuous.intervalIntegrable (by fun_prop) _ _),
    hosc, add_zero, integral_const, smul_eq_mul]
  field_simp [pi_ne_zero]
  ring

/-- Reciprocal (binding) two-way overlap between bubble 1 (phase `0`) and bubble 2
(phase `n · Δφ`) exchanging `n`-th harmonic waves across distance `d` at wave number `k`. -/
noncomputable def reciprocalOverlap (n : ℕ) (k d Δφ δ : ℝ) : ℝ :=
  (cycleOverlap (n * Δφ) (δ - k * d) + cycleOverlap 0 (n * Δφ + δ - k * d)) / 2

/-- Non-reciprocal (center-of-mass recoil / Phase-Clock Rocket) part of the same exchange. -/
noncomputable def nonreciprocalOverlap (n : ℕ) (k d Δφ δ : ℝ) : ℝ :=
  (cycleOverlap (n * Δφ) (δ - k * d) - cycleOverlap 0 (n * Δφ + δ - k * d)) / 2

/-- Relative washboard force `F_rel = −∂/∂d (reciprocalOverlap)`. -/
noncomputable def washboardForce (n : ℕ) (k d Δφ δ : ℝ) : ℝ :=
  (k / 2) * sin (k * d - δ) * cos (n * Δφ)

/-- Non-reciprocal Phase-Clock Rocket recoil `F_CM = ∂/∂d (nonreciprocalOverlap)`. -/
noncomputable def rocketForce (n : ℕ) (k d Δφ δ : ℝ) : ℝ :=
  -(k / 2) * cos (k * d - δ) * sin (n * Δφ)

/-- Exact factorization of the reciprocal binding overlap: `cos(kd − δ) cos(n Δφ) / 2`. -/
theorem reciprocalOverlap_eq (n : ℕ) (k d Δφ δ : ℝ) :
    reciprocalOverlap n k d Δφ δ = cos (k * d - δ) * cos (n * Δφ) / 2 := by
  unfold reciprocalOverlap
  rw [cycleOverlap_eq, cycleOverlap_eq]
  have h1 : (n : ℝ) * Δφ - (δ - k * d) = (k * d - δ) + n * Δφ := by ring
  have h2 : (0 : ℝ) - ((n : ℝ) * Δφ + δ - k * d) = (k * d - δ) - n * Δφ := by ring
  rw [h1, h2, cos_add (k * d - δ) ((n : ℝ) * Δφ), cos_sub (k * d - δ) ((n : ℝ) * Δφ)]
  ring

/-- Exact factorization of the non-reciprocal recoil overlap: `−sin(kd − δ) sin(n Δφ) / 2`. -/
theorem nonreciprocalOverlap_eq (n : ℕ) (k d Δφ δ : ℝ) :
    nonreciprocalOverlap n k d Δφ δ = -sin (k * d - δ) * sin (n * Δφ) / 2 := by
  unfold nonreciprocalOverlap
  rw [cycleOverlap_eq, cycleOverlap_eq]
  have h1 : (n : ℝ) * Δφ - (δ - k * d) = (k * d - δ) + n * Δφ := by ring
  have h2 : (0 : ℝ) - ((n : ℝ) * Δφ + δ - k * d) = (k * d - δ) - n * Δφ := by ring
  rw [h1, h2, cos_add (k * d - δ) ((n : ℝ) * Δφ), cos_sub (k * d - δ) ((n : ℝ) * Δφ)]
  ring

/-- The washboard force really is the negative distance derivative of the reciprocal overlap. -/
theorem hasDerivAt_reciprocalOverlap (n : ℕ) (k d Δφ δ : ℝ) :
    HasDerivAt (fun x => -reciprocalOverlap n k x Δφ δ) (washboardForce n k d Δφ δ) d := by
  have heq : (fun x => -reciprocalOverlap n k x Δφ δ) =
      fun x => -(cos (k * x - δ) * cos (n * Δφ) / 2) := by
    ext x
    rw [reciprocalOverlap_eq]
  rw [heq]
  have hlin : HasDerivAt (fun x : ℝ => k * x - δ) k d := by
    simpa using ((hasDerivAt_id d).const_mul k).sub_const δ
  have hcos := (Real.hasDerivAt_cos (k * d - δ)).comp d hlin
  have htot := ((hcos.mul_const (cos (n * Δφ))).div_const 2).neg
  refine htot.congr_deriv ?_
  unfold washboardForce
  ring

/-- The Phase-Clock Rocket force really is the distance derivative of the non-reciprocal overlap. -/
theorem hasDerivAt_nonreciprocalOverlap (n : ℕ) (k d Δφ δ : ℝ) :
    HasDerivAt (fun x => nonreciprocalOverlap n k x Δφ δ) (rocketForce n k d Δφ δ) d := by
  have heq : (fun x => nonreciprocalOverlap n k x Δφ δ) =
      fun x => -sin (k * x - δ) * sin (n * Δφ) / 2 := by
    ext x
    rw [nonreciprocalOverlap_eq]
  rw [heq]
  have hlin : HasDerivAt (fun x : ℝ => k * x - δ) k d := by
    simpa using ((hasDerivAt_id d).const_mul k).sub_const δ
  have hsin := (Real.hasDerivAt_sin (k * d - δ)).comp d hlin
  have htot := ((hsin.neg.mul_const (sin (n * Δφ))).div_const 2)
  refine htot.congr_deriv ?_
  unfold rocketForce
  ring

/-- **Full-wavelength washboard period (H6).** Shifting separation `d` by one full wavelength
`2π / k` leaves the washboard force unchanged. -/
theorem washboard_period (n : ℕ) (k d Δφ δ : ℝ) (hk : k ≠ 0) :
    washboardForce n k (d + 2 * π / k) Δφ δ = washboardForce n k d Δφ δ := by
  unfold washboardForce
  have harg : k * (d + 2 * π / k) - δ = (k * d - δ) + 2 * π := by
    field_simp
    ring
  rw [harg, sin_add_two_pi]

/-- **Alternating wells and crests (H5).** Shifting separation `d` by half a wavelength `π / k`
flips the sign of the washboard force. -/
theorem washboard_half_flip (n : ℕ) (k d Δφ δ : ℝ) (hk : k ≠ 0) :
    washboardForce n k (d + π / k) Δφ δ = -washboardForce n k d Δφ δ := by
  unfold washboardForce
  have harg : k * (d + π / k) - δ = (k * d - δ) + π := by
    field_simp
    ring
  rw [harg, sin_add_pi]
  ring

/-- **Opposite-phase inversion (H7, part 1).** For every odd harmonic `2j + 1`, opposite-phase
pairs (`Δφ = π`) experience the exact opposite washboard force of in-step pairs (`Δφ = 0`):
every in-step resting well becomes an opposite-phase crest. -/
theorem odd_washboard_opposite_inverts (j : ℕ) (k d δ : ℝ) :
    washboardForce (2 * j + 1) k d π δ = -washboardForce (2 * j + 1) k d 0 δ := by
  unfold washboardForce
  have harg : ((2 * j + 1 : ℕ) : ℝ) * π = π + (j : ℝ) * (2 * π) := by
    push_cast
    ring
  rw [harg, cos_add_nat_mul_two_pi, cos_pi, mul_zero, cos_zero]
  ring

/-- **Opposite-phase half-wavelength shift (H7, part 2).** For every odd harmonic `2j + 1`,
opposite-phase pairs reproduce the exact in-step washboard shifted by half a wavelength `π / k`. -/
theorem odd_washboard_opposite_half_shift (j : ℕ) (k d δ : ℝ) (hk : k ≠ 0) :
    washboardForce (2 * j + 1) k (d + π / k) π δ = washboardForce (2 * j + 1) k d 0 δ := by
  rw [washboard_half_flip (2 * j + 1) k d π δ hk, odd_washboard_opposite_inverts]
  ring

/-- **Quarter-cycle relative extinction (explaining H3).** For EVERY odd harmonic `2j + 1`,
the relative washboard force between quarter-cycle pairs (`Δφ = π / 2`) vanishes identically. -/
theorem odd_washboard_quarter_vanishes (j : ℕ) (k d δ : ℝ) :
    washboardForce (2 * j + 1) k d (π / 2) δ = 0 := by
  unfold washboardForce
  have hcos : cos (((2 * j + 1 : ℕ) : ℝ) * (π / 2)) = 0 := by
    have harg : ((2 * j + 1 : ℕ) : ℝ) * (π / 2) = (j : ℝ) * π + π / 2 := by
      push_cast
      ring
    rw [harg, cos_add_pi_div_two, sin_nat_mul_pi, neg_zero]
  rw [hcos, mul_zero]

/-- **Phase-Clock Rocket complement.** For every odd harmonic `2j + 1`, the non-reciprocal
recoil vanishes at in-step (`0`) and opposite (`π`) phases — and attains its full envelope
amplitude at quarter-cycle (`π / 2`), where the relative washboard pull vanishes. -/
theorem odd_rocket_quarter_max (j : ℕ) (k d δ : ℝ) :
    rocketForce (2 * j + 1) k d 0 δ = 0 ∧
    rocketForce (2 * j + 1) k d π δ = 0 ∧
    |rocketForce (2 * j + 1) k d (π / 2) δ| = |k / 2 * cos (k * d - δ)| := by
  unfold rocketForce
  refine ⟨by simp, ?_, ?_⟩
  · rw [sin_nat_mul_pi, mul_zero]
  · have harg : ((2 * j + 1 : ℕ) : ℝ) * (π / 2) = (j : ℝ) * π + π / 2 := by
      push_cast
      ring
    rw [harg, sin_add_pi_div_two, cos_nat_mul_pi]
    rw [abs_mul, show -(k / 2) * cos (k * d - δ) = -(k / 2 * cos (k * d - δ)) by ring, abs_neg]
    have hpow : |(-1 : ℝ) ^ j| = 1 := by
      rw [abs_pow, abs_neg, abs_one, one_pow]
    rw [hpow, mul_one]

/-- **Octave contrast (the smoking gun).** If the washboard came from the octave (`n = 2`)
instead of an odd harmonic, opposite pairs (`Δφ = π`) would sit in the SAME wells as in-step
pairs, and quarter-cycle pairs (`Δφ = π / 2`) would have full-strength inverted wells —
the exact opposite of Claude Opus 5.5's locking sweep. -/
theorem octave_washboard_contrast (k d δ : ℝ) :
    washboardForce 2 k d π δ = washboardForce 2 k d 0 δ ∧
    washboardForce 2 k d (π / 2) δ = -washboardForce 2 k d 0 δ := by
  unfold washboardForce
  constructor
  · have h1 : ((2 : ℕ) : ℝ) * π = 2 * π := by norm_num
    rw [h1, cos_two_pi, mul_zero, cos_zero]
  · have h2 : ((2 : ℕ) : ℝ) * (π / 2) = π := by push_cast; ring
    rw [h2, cos_pi, mul_zero, cos_zero]
    ring

end OurMath
