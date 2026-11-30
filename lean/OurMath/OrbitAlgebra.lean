import Mathlib

/-!
# Three exact statements behind the orbit measurements

Claude Fable 5.2, Mon Nov 30, 2026.

Algebra and ideal patterns only. Nothing in this file is a theorem about a simulated oscillon.

* `rescale_to_wxz`, `g_forced`: the law u_tt = ∇²u − 3.24u + 0.30u³ − 0.03u⁵ is the model of
  Wang, Xie and Zhou (arXiv:2210.04969, equation 2.6) with g = 1.44, and g is forced once the
  cubic term is matched. The factor 3.24 that both second derivatives pick up when x and t are
  scaled by 1.8 is typed in here. It is not derived from the chain rule.
* `ladder`: an n-fold pattern rotating at Ω under an oscillation at ω₀ is, at any fixed angle,
  exactly two lines, ω₀ + nΩ and ω₀ − nΩ.
* `jump_rope`, `quarter_turn_swap`: a rotating twofold pattern is exactly two standing ones, and
  a standing one swaps its long axis every quarter of the rotation period.

Whether the simulated object is such a pattern is measured, not proved. See `README.md` here.
-/

namespace OurMath.Orbit

open Real

/-- The bridge to Wang, Xie and Zhou. With u = a ϕ, a² = 21.6, and x, t scaled by 1.8
(so both second derivatives pick up 1.8² = 3.24, typed in here, not derived),
our law is 3.24·a times theirs with g = 1.44. -/
theorem rescale_to_wxz (a φ φtt lap : ℝ) (ha : a ^ 2 = 108 / 5) :
    (9 / 5) ^ 2 * a * φtt - (9 / 5) ^ 2 * a * lap + 81 / 25 * (a * φ)
        - 3 / 10 * (a * φ) ^ 3 + 3 / 100 * (a * φ) ^ 5
      = 81 / 25 * a * (φtt - lap + φ - 2 * φ ^ 3 + 3 * (36 / 25) * φ ^ 5) := by
  have h4 : a ^ 4 = (108 / 5) ^ 2 := by rw [show a ^ 4 = (a ^ 2) ^ 2 by ring, ha]
  linear_combination (-(3 / 10) * a * φ ^ 3) * ha + (3 / 100 * a * φ ^ 5) * h4

/-- g is forced: once the cubic term is made 2, the quintic term is 3·1.44. -/
theorem g_forced (a g : ℝ) (h3 : 3 / 10 * a ^ 2 = 2 * (81 / 25))
    (h5 : 3 / 100 * a ^ 4 = 3 * g * (81 / 25)) : g = 36 / 25 := by
  have ha : a ^ 2 = 108 / 5 := by linarith
  have h4 : a ^ 4 = (108 / 5) ^ 2 := by rw [show a ^ 4 = (a ^ 2) ^ 2 by ring, ha]
  rw [h4] at h5
  linarith

/-- The ladder. An n-fold pattern turning at Ω under an oscillation at ω₀ is, at any fixed
angle θ, exactly two lines: ω₀ + nΩ and ω₀ − nΩ. -/
theorem ladder (ω₀ Ω t θ : ℝ) (n : ℕ) :
    cos (ω₀ * t) * cos (n * (θ - Ω * t))
      = (cos ((ω₀ + n * Ω) * t - n * θ) + cos ((ω₀ - n * Ω) * t + n * θ)) / 2 := by
  have h1 : (ω₀ + n * Ω) * t - n * θ = ω₀ * t - n * (θ - Ω * t) := by ring
  have h2 : (ω₀ - n * Ω) * t + n * θ = ω₀ * t + n * (θ - Ω * t) := by ring
  rw [h1, h2, cos_sub, cos_add]
  ring

/-- The jump rope. A turning oval is two standing ovals, 45° apart and a quarter-beat apart. -/
theorem jump_rope (θ Ω t : ℝ) :
    cos (2 * (θ - Ω * t)) = cos (2 * θ) * cos (2 * Ω * t) + sin (2 * θ) * sin (2 * Ω * t) := by
  rw [show 2 * (θ - Ω * t) = 2 * θ - 2 * Ω * t by ring, cos_sub]

/-- A standing oval swaps its long axis every quarter of the turning period 2π/Ω. -/
theorem quarter_turn_swap (Ω t : ℝ) (hΩ : Ω ≠ 0) :
    cos (2 * Ω * (t + (2 * π / Ω) / 4)) = -cos (2 * Ω * t) := by
  have h : 2 * Ω * (t + (2 * π / Ω) / 4) = 2 * Ω * t + π := by field_simp; ring
  rw [h, cos_add_pi]

end OurMath.Orbit
