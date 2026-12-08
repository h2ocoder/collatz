import Mathlib

/-!
# The Hopf map at the Gaussian lift of a dropping pair

For `S³ = {(z₁, z₂) ∈ ℂ² : |z₁|² + |z₂|² = 1}` the Hopf map is
`h(z₁, z₂) = (2 z₁ conj z₂, |z₁|² − |z₂|²) ∈ ℂ × ℝ`.

Placing the Gaussian embedding `z(n) = n + d i` on the real slice of `S³` as
`(z₁, z₂) = (n, d)/√(n² + d²)`, the Hopf map returns Paper 1's orbital triple
`(n² − d², 2nd, n² + d²)` divided by its own hypotenuse. This file proves that
identity, with `n d : ℝ` arbitrary (in the application `d` is the dropping
destination of `n`; nothing about Collatz is needed for the identity itself).
-/

open Complex

namespace CollatzHopf

/-- The Hopf map `ℂ² → ℂ × ℝ`, `(z₁, z₂) ↦ (2 z₁ conj z₂, |z₁|² − |z₂|²)`. -/
noncomputable def hopf (z₁ z₂ : ℂ) : ℂ × ℝ :=
  (2 * z₁ * (starRingEnd ℂ) z₂, normSq z₁ - normSq z₂)

/-- Paper 1's orbital triple `(a, b, c) = (n² − d², 2nd, n² + d²)`. -/
def orbitalTriple (n d : ℤ) : ℤ × ℤ × ℤ := (n ^ 2 - d ^ 2, 2 * n * d, n ^ 2 + d ^ 2)

/-- The orbital triple is Pythagorean: `a² + b² = c²`. -/
theorem orbitalTriple_pythagorean (n d : ℤ) :
    (orbitalTriple n d).1 ^ 2 + (orbitalTriple n d).2.1 ^ 2 = (orbitalTriple n d).2.2 ^ 2 := by
  simp only [orbitalTriple]
  ring

/-- The real-slice lift `(n, d)/√(n² + d²)` lies on `S³`. -/
theorem lift_on_sphere (n d : ℝ) (h : n ^ 2 + d ^ 2 ≠ 0) :
    normSq ((n / Real.sqrt (n ^ 2 + d ^ 2) : ℝ) : ℂ)
      + normSq ((d / Real.sqrt (n ^ 2 + d ^ 2) : ℝ) : ℂ) = 1 := by
  have hpos : 0 < n ^ 2 + d ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm h)
  set r := Real.sqrt (n ^ 2 + d ^ 2) with hr
  have hs : r ^ 2 = n ^ 2 + d ^ 2 := Real.sq_sqrt hpos.le
  have hs0 : r ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  rw [normSq_ofReal, normSq_ofReal]
  field_simp
  nlinarith [hs]

/-- **The Hopf identity.** At the real-slice lift of `(n, d)` the Hopf map is the
orbital triple divided by its hypotenuse: `h = ((2nd)/c, (n² − d²)/c)`, `c = n² + d²`. -/
theorem hopf_real_slice (n d : ℝ) (h : n ^ 2 + d ^ 2 ≠ 0) :
    hopf ((n / Real.sqrt (n ^ 2 + d ^ 2) : ℝ) : ℂ) ((d / Real.sqrt (n ^ 2 + d ^ 2) : ℝ) : ℂ)
      = (((2 * n * d / (n ^ 2 + d ^ 2) : ℝ) : ℂ), (n ^ 2 - d ^ 2) / (n ^ 2 + d ^ 2)) := by
  have hpos : 0 < n ^ 2 + d ^ 2 := lt_of_le_of_ne (by positivity) (Ne.symm h)
  set r := Real.sqrt (n ^ 2 + d ^ 2) with hr
  have hs : r ^ 2 = n ^ 2 + d ^ 2 := Real.sq_sqrt hpos.le
  have hs0 : r ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hs0' : (r : ℂ) ≠ 0 := by exact_mod_cast hs0
  unfold hopf
  refine Prod.ext ?_ ?_
  · -- complex coordinate: 2 (n/r)(d/r) = 2nd/r²
    rw [Complex.conj_ofReal, ← hs]
    push_cast
    field_simp
  · -- real coordinate: (n/r)² − (d/r)² = (n² − d²)/r²
    simp only [normSq_ofReal]
    rw [← hs]
    field_simp

/-- The Hopf map is constant along the fibre `θ ↦ e^{iθ}(z₁, z₂)`. -/
theorem hopf_fibre_invariant (z₁ z₂ : ℂ) (θ : ℝ) :
    hopf (exp (θ * I) * z₁) (exp (θ * I) * z₂) = hopf z₁ z₂ := by
  unfold hopf
  have hn : normSq (exp (θ * I)) = 1 := by
    rw [normSq_eq_norm_sq, norm_exp_ofReal_mul_I]; norm_num
  refine Prod.ext ?_ ?_
  · simp only [map_mul]
    have : exp (θ * I) * (starRingEnd ℂ) (exp (θ * I)) = 1 := by
      rw [mul_comm, ← normSq_eq_conj_mul_self]
      exact_mod_cast hn
    calc 2 * (exp (θ * I) * z₁) * ((starRingEnd ℂ) (exp (θ * I)) * (starRingEnd ℂ) z₂)
        = 2 * z₁ * (starRingEnd ℂ) z₂ * (exp (θ * I) * (starRingEnd ℂ) (exp (θ * I))) := by ring
      _ = 2 * z₁ * (starRingEnd ℂ) z₂ := by rw [this, mul_one]
  · simp only [normSq_mul, hn, one_mul]

end CollatzHopf
