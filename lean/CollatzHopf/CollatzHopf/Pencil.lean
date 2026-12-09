import Mathlib

/-!
# Paper 2's Stopping Circles form coaxal pencils

Within an affine subgroup the dropping destination is `d = m n + C`, so the
stopping point `S(n) = (d − n, d) = ((m − 1) n + C, m n + C)` moves along a
line `L`. The Stopping Circle of `n` is the circle with diameter `[0, S(n)]`.
By Thales, a point `P` lies on that circle iff `P · (P − S(n)) = 0`. The foot
`F` of the perpendicular from the origin to `L` satisfies this for every `n`,
so every Stopping Circle of the subgroup passes through both `0` and `F`.

Everything is over `ℚ` (the data are rational); the same proofs work over any
field in which `2m² − 2m + 1 ≠ 0`.
-/

namespace CollatzHopf

/-- Stopping point of `n` in a subgroup with slope `m` and intercept `C`. -/
def stoppingPoint (m C n : ℚ) : ℚ × ℚ := ((m - 1) * n + C, m * n + C)

/-- The projection coefficient `t(m) = (2m − 1)/(2m² − 2m + 1)`. -/
def tcoef (m : ℚ) : ℚ := (2 * m - 1) / (2 * m ^ 2 - 2 * m + 1)

/-- Direction `G(m) = (1, 1) − t(m) (m − 1, m)` of the pencil-point ray: `F = C • G(m)`. -/
def rayDir (m : ℚ) : ℚ × ℚ := (1 - tcoef m * (m - 1), 1 - tcoef m * m)

/-- The pencil point `F = C • G(m)`: foot of the perpendicular from `0` to the line `L`. -/
def pencilPoint (m C : ℚ) : ℚ × ℚ := (C * (rayDir m).1, C * (rayDir m).2)

theorem denom_pos (m : ℚ) : 0 < 2 * m ^ 2 - 2 * m + 1 := by
  nlinarith [sq_nonneg (2 * m - 1)]

theorem denom_ne (m : ℚ) : 2 * m ^ 2 - 2 * m + 1 ≠ 0 := (denom_pos m).ne'

/-- The one relation everything below uses: `t(m) · (2m² − 2m + 1) = 2m − 1`. -/
theorem tcoef_spec (m : ℚ) : tcoef m * (2 * m ^ 2 - 2 * m + 1) = 2 * m - 1 :=
  div_mul_cancel₀ _ (denom_ne m)

/-- `F` is perpendicular to the direction `(m − 1, m)` of `L`. -/
theorem pencilPoint_perp (m C : ℚ) :
    (pencilPoint m C).1 * (m - 1) + (pencilPoint m C).2 * m = 0 := by
  simp only [pencilPoint, rayDir]
  linear_combination (-C) * tcoef_spec m

/-- `F` lies on `L`: `F − (C, C)` is parallel to `(m − 1, m)`. -/
theorem pencilPoint_on_line (m C : ℚ) :
    ((pencilPoint m C).1 - C) * m = ((pencilPoint m C).2 - C) * (m - 1) := by
  simp only [pencilPoint, rayDir]
  ring

/-- **Pencil theorem (Thales).** For every `n`, `F · (F − S(n)) = 0`, i.e. `F` lies
on the circle with diameter `[0, S(n)]`. So all Stopping Circles of the subgroup
pass through `0` and `F`. -/
theorem pencil (m C n : ℚ) :
    (pencilPoint m C).1 * ((pencilPoint m C).1 - (stoppingPoint m C n).1)
      + (pencilPoint m C).2 * ((pencilPoint m C).2 - (stoppingPoint m C n).2) = 0 := by
  simp only [pencilPoint, rayDir, stoppingPoint]
  linear_combination (C ^ 2 * tcoef m + C * n) * tcoef_spec m

/-- The same statement in centre/radius form: `|F − S/2|² = |S|²/4`. -/
theorem pencil_circle_form (m C n : ℚ) :
    ((pencilPoint m C).1 - (stoppingPoint m C n).1 / 2) ^ 2
      + ((pencilPoint m C).2 - (stoppingPoint m C n).2 / 2) ^ 2
      = ((stoppingPoint m C n).1 ^ 2 + (stoppingPoint m C n).2 ^ 2) / 4 := by
  have h := pencil m C n
  linear_combination h

/-- `|F|² = C² / (2m² − 2m + 1)`. -/
theorem pencilPoint_normSq (m C : ℚ) :
    (pencilPoint m C).1 ^ 2 + (pencilPoint m C).2 ^ 2 = C ^ 2 / (2 * m ^ 2 - 2 * m + 1) := by
  rw [eq_div_iff (denom_ne m)]
  simp only [pencilPoint, rayDir]
  linear_combination (C ^ 2 * (tcoef m * (2 * m ^ 2 - 2 * m + 1) - (2 * m - 1))) * tcoef_spec m

/-- **Ray lattice.** Pencil points of two subgroups with the same slope are collinear
with the origin. -/
theorem pencilPoints_collinear (m C₁ C₂ : ℚ) :
    (pencilPoint m C₁).1 * (pencilPoint m C₂).2 = (pencilPoint m C₁).2 * (pencilPoint m C₂).1 := by
  simp only [pencilPoint]
  ring

/-- Stopping Class 3: `m = 3/4`, `C = 1/4`, `F = (3/10, 1/10)`. -/
theorem class3_pencilPoint : pencilPoint (3 / 4) (1 / 4) = (3 / 10, 1 / 10) := by
  simp only [pencilPoint, rayDir, tcoef]
  norm_num

end CollatzHopf
