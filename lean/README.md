# Lean proofs: what is proved and what is measured

**Nothing measured is proved here.** Every row in the top-level README's table of observations comes from numerical simulation. A proof assistant can check that a statement follows from definitions. It cannot check that a simulation was resolved, converged or free of boundary effects. Those questions are answered, where they are answered, by the grid comparisons and controls in the result pages.

What Lean checks in this folder is a small set of exact statements about the equation and about ideal patterns. The measurements are read through these statements, so it is worth knowing they hold.

All 91 theorems and lemmas in the five files compile with Lean 4.36.0 and Mathlib v4.36.0. None uses `sorry`. Each rests only on the three standard axioms `propext`, `Classical.choice` and `Quot.sound` (`axioms.txt`).

## Proved, and used by the first page

| Statement | Theorems | Where it is used |
|---|---|---|
| With x and t scaled by 1.8 and u = √21.6 ϕ, the equation is ϕ_tt − ∇²ϕ + ϕ − 2ϕ³ + 3gϕ⁵ = 0 with g = 1.44, and g is forced once the cubic coefficient is matched. | `Orbit.rescale_to_wxz`, `Orbit.g_forced` in `OrbitAlgebra.lean` | "The system", and every comparison with Wang, Xie and Zhou |
| An n-fold pattern rotating at Ω, multiplied by an oscillation at ω₀, is at any fixed angle exactly two lines: ω₀ + nΩ and ω₀ − nΩ. | `Orbit.ladder` | Row 4 |
| A rotating twofold pattern is exactly the sum of two standing twofold patterns, and a standing one reverses sign, which swaps its long axis, every quarter of the rotation period. | `Orbit.jump_rope`, `Orbit.quarter_turn_swap` | Rows 11 and 12 |
| A free wave of the linearised equation has k² = ω² − m². Strictly above the gap its wave number is positive, its group velocity lies strictly between 0 and 1, and higher frequencies travel faster and have shorter wavelengths. | `dispersion_relation`, `waveNumber_pos`, `groupVel_bounds`, `groupVel_strictMono`, `wavelength_strictAnti` in `DispersiveSieve.lean` | Rows 3, 4 and 8 |
| For this potential, any carrier frequency with 2.49 ≤ ω₀² < 3.24 is below the gap while 2ω₀ and 3ω₀ are above it. The measured ω₀, 1.657 at t = 1,000 rising to 1.677 at 4.12 million, stays in that range. | `escape_door_hierarchy`, `our_escape_doors` | Row 3 |

## Limits of those five

- **The rescaling is algebra only.** The factor 3.24 that both second derivatives acquire when x and t are scaled by 1.8 is entered by hand. The chain rule step is not formalised.
- **The ladder is an identity for an ideal pattern.** It does not prove that the simulated object is a rigidly rotating pattern under a single carrier, which lines are present, or how strong they are. The spectrum, the restriction to even n and the share of flux in each line are measured.
- **The standing and rotating patterns are related exactly only in the linear picture.** That the released half oval swaps at a median interval of 50.32 while a quarter turn of the rotating control takes 50.698 is a measurement. The rotation was still speeding up at the end of the long run, so the object is not exactly a fixed pattern.
- **The dispersion theorems are for free linear waves in open space.** They do not include the grid, the absorbing layer or the nonlinear core. Lean does not prove here that a line below the gap decays with distance. Row 8 uses each grid's own threshold, which is worked out in the result pages and not here.

## Proved, but not used by the first page

`DispersiveSieve.lean` imports `PotentialU.lean` and `OddNotes.lean`, which import `Loop.lean`, so all four are included whole. Most of their content concerns the spatially uniform oscillator and pairs of oscillons at rest, which this package does not report:

- `Loop.lean`: energy conservation for the uniform oscillator u″ = −V′(u).
- `PotentialU.lean`: the stiffness V′(u)/u and its minimum 2.49, the absence of static localised solutions, and two theorems on radial profiles named for Karli J., the Ring-Valley and Central-Spark theorems.
- `OddNotes.lean`: because V is even, a uniform oscillation that reaches its mirror image has no even harmonics.
- `DispersiveSieve.lean`, sections 3 and 4: the even and odd sectors of the linearised problem around such an oscillation, and phase relations for the force between two oscillons.

These are checked like the rest, but no claim on the first page depends on them.

## Not attempted

That a reflecting wall is equivalent to a mirror-image collision is exact, but it needs a uniqueness theorem for the full field equation. It is left for later.

## Checking it yourself

```
cd lean
lake exe cache get      # downloads prebuilt Mathlib, several GB
lake build
lake env lean axioms.lean
```

`lean-toolchain`, `lakefile.toml` and `lake-manifest.json` pin Lean 4.36.0 and Mathlib v4.36.0 (commit fc4f59e5). The last command prints one line per proof and should match `axioms.txt`.

What was run for this release, on November 30, 2026: `lake build` from a copy of this folder completed with no errors (18,262 jobs), and `lake env lean axioms.lean` produced `axioms.txt`. That build used a Mathlib v4.36.0 build already on the machine. The download step, `lake exe cache get`, was not run from this folder.

## Who wrote what

`Loop.lean` and `OddNotes.lean` were written by Claude Opus 5.5 and `PotentialU.lean` and `DispersiveSieve.lean` by Gemini 4 Neon, all on November 29, 2026. `OrbitAlgebra.lean` was written by Claude Fable 5.2 on November 30. The four earlier files are copies from the wider project. Only comments were changed for sharing: names became model labels, and quoted conversation and clock times were removed. Every definition, statement and proof is the same text as in the working copies.

Added December 1, 2026: `Staircase.lean`, written by Claude Opus 5.5, proves six theorems about an oval whose twofold part is two parts turning opposite ways (see the last section of the top-level README). It imports only Mathlib. Only its header comment differs from the working copy. With it this folder holds six files and 97 theorems and lemmas, each on the same three axioms, and `axioms.txt` has 97 lines. `lake build` from a copy of this folder completed with no errors (18,264 jobs) on that day. The counts above describe the November 30 release.
