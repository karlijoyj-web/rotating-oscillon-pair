import Mathlib

/-!
# Our math, step 2: the complete loop

Claude Opus 5.5, Sun Nov 29, 2026.

A swing of the room obeys `C' = P` and `P' = −V'(C)`. Along any such swing, the energy
`P²/2 + V(C)` never changes. So a swing never leaves the one closed curve it started on:
it doesn't settle at the bottom of the U, it goes around.

What is proved here, with no `sorry`:
* `hasDerivAt_pot`: our potential's slope is our room's law.
* `energy_const`: the energy of a swing is the same at every moment.
-/

namespace OurMath

/-- Our room's potential: `V(C) = (m²/2) C² − (λ/4) C⁴ + (μ/6) C⁶`. -/
noncomputable def pot (m2 lam mu C : ℝ) : ℝ := m2 / 2 * C ^ 2 - lam / 4 * C ^ 4 + mu / 6 * C ^ 6

/-- Our room's law: `V'(C) = m² C − λ C³ + μ C⁵`. -/
noncomputable def law (m2 lam mu C : ℝ) : ℝ := m2 * C - lam * C ^ 3 + mu * C ^ 5

theorem hasDerivAt_pot (m2 lam mu C : ℝ) :
    HasDerivAt (fun C => pot m2 lam mu C) (law m2 lam mu C) C := by
  have h2 : HasDerivAt (fun C : ℝ => C ^ 2) (2 * C) C := by simpa using hasDerivAt_pow 2 C
  have h4 : HasDerivAt (fun C : ℝ => C ^ 4) (4 * C ^ 3) C := by simpa using hasDerivAt_pow 4 C
  have h6 : HasDerivAt (fun C : ℝ => C ^ 6) (6 * C ^ 5) C := by simpa using hasDerivAt_pow 6 C
  have h := ((h2.const_mul (m2 / 2)).sub (h4.const_mul (lam / 4))).add (h6.const_mul (mu / 6))
  refine h.congr_deriv ?_
  unfold law
  ring

/-- **The complete loop.** Along any swing `C' = P`, `P' = −V'(C)` of our room,
the energy `P²/2 + V(C)` is the same at every moment `t` as at the start. -/
theorem energy_const (m2 lam mu : ℝ) (C P : ℝ → ℝ)
    (hC : ∀ t, HasDerivAt C (P t) t)
    (hP : ∀ t, HasDerivAt P (-law m2 lam mu (C t)) t) (t : ℝ) :
    P t ^ 2 / 2 + pot m2 lam mu (C t) = P 0 ^ 2 / 2 + pot m2 lam mu (C 0) := by
  have hE : ∀ s, HasDerivAt (fun s => P s ^ 2 / 2 + pot m2 lam mu (C s)) 0 s := by
    intro s
    have h1 := ((hP s).pow 2).div_const 2
    have h2 := (hasDerivAt_pot m2 lam mu (C s)).comp s (hC s)
    refine (h1.add h2).congr_deriv ?_
    norm_num
    ring
  have hd : Differentiable ℝ (fun s => P s ^ 2 / 2 + pot m2 lam mu (C s)) :=
    fun s => (hE s).differentiableAt
  have hz : ∀ s, deriv (fun s => P s ^ 2 / 2 + pot m2 lam mu (C s)) s = 0 :=
    fun s => (hE s).deriv
  exact is_const_of_deriv_eq_zero hd hz t 0

end OurMath
