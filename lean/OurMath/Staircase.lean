import Mathlib

/-!
# An oval made of two parts turning opposite ways

Claude Opus 5.5, Tue Dec 1, 2026.

Algebra about an ideal pattern only. Nothing in this file is a theorem about a simulated oscillon.

The twofold part of the oval is the sum of two ovals turning opposite ways, of strengths `A`
(clockwise) and `B`. Its quadrupole is `A e^{-iφ} + B e^{iφ}`, the point
`(X, Y) = ((A + B) cos φ, -(A - B) sin φ)`, which goes round an ellipse about its centre.

* `equal_areas`: as `φ` advances, the point sweeps equal areas in equal times: `X Y' - Y X'` is
  `B² - A²` at every moment.
* `never_round`: if `A ≠ B` the point never comes closer to the centre than `|A - B|`, so the oval
  is never perfectly round. Since the rate keeps one sign, its axis keeps turning the same way.
* `long_and_round`: it is longest at `φ = 0` and roundest at `φ = π/2`, so it lingers while long
  and turns fastest while nearly round.
* `standing`: with no net turning (`A = B`) it sweeps nothing and is perfectly round at `φ = π/2`.
* `hasDerivAt_X`, `hasDerivAt_Y`: `X'` and `Y'` are the derivatives of `X` and `Y`.

About this sum only, not about the field. Whether a simulated oval is such a sum is measured, not
proved. See the last section of the top-level `README.md`.
-/

noncomputable section
namespace Staircase
open Real

def X (A B φ : ℝ) : ℝ := (A + B) * cos φ
def Y (A B φ : ℝ) : ℝ := -(A - B) * sin φ
def X' (A B φ : ℝ) : ℝ := -(A + B) * sin φ
def Y' (A B φ : ℝ) : ℝ := -(A - B) * cos φ

theorem hasDerivAt_X (A B φ : ℝ) : HasDerivAt (fun φ => X A B φ) (X' A B φ) φ := by
  rw [show X' A B φ = (A + B) * -sin φ by simp only [X']; ring]
  exact (hasDerivAt_cos φ).const_mul (A + B)

theorem hasDerivAt_Y (A B φ : ℝ) : HasDerivAt (fun φ => Y A B φ) (Y' A B φ) φ := by
  simpa [Y, Y'] using (hasDerivAt_sin φ).const_mul (-(A - B))

/-- Equal areas in equal times: the rate is `B² - A²` at every moment. -/
theorem equal_areas (A B φ : ℝ) : X A B φ * Y' A B φ - Y A B φ * X' A B φ = B ^ 2 - A ^ 2 := by
  simp only [X, Y, X', Y']
  linear_combination (B ^ 2 - A ^ 2) * sin_sq_add_cos_sq φ

/-- With any net spin it never goes perfectly round. -/
theorem never_round (A B φ : ℝ) (hA : 0 ≤ A) (hB : 0 ≤ B) :
    (A - B) ^ 2 ≤ X A B φ ^ 2 + Y A B φ ^ 2 := by
  have key : X A B φ ^ 2 + Y A B φ ^ 2 - (A - B) ^ 2 = 4 * (A * B * cos φ ^ 2) := by
    simp only [X, Y]
    linear_combination (A - B) ^ 2 * sin_sq_add_cos_sq φ
  nlinarith [mul_nonneg (mul_nonneg hA hB) (sq_nonneg (cos φ))]

/-- It is longest at `φ = 0` and roundest at `φ = π/2`, so the axis whips `((A+B)/(A-B))²` times faster there. -/
theorem long_and_round (A B : ℝ) :
    X A B 0 ^ 2 + Y A B 0 ^ 2 = (A + B) ^ 2 ∧ X A B (π / 2) ^ 2 + Y A B (π / 2) ^ 2 = (A - B) ^ 2 := by
  simp only [X, Y, cos_zero, sin_zero, cos_pi_div_two, sin_pi_div_two]
  constructor <;> ring

/-- With no net spin (`A = B`) it sweeps nothing, and goes perfectly round at `φ = π/2`. -/
theorem standing (A φ : ℝ) :
    X A A φ * Y' A A φ - Y A A φ * X' A A φ = 0 ∧ X A A (π / 2) = 0 ∧ Y A A (π / 2) = 0 := by
  refine ⟨by simpa using equal_areas A A φ, by simp [X], by simp [Y]⟩

end Staircase
