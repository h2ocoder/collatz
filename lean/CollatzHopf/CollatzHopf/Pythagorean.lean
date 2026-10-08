import Mathlib
import CollatzHopf.Dropping

/-!
# Pythagorean lifts

`n` has a *Pythagorean lift* when `n² + d(n)²` is a perfect square, i.e. when the
real-slice lift `(n, d)/√(n² + d²)` is a rational point of `S³`.

* Even `n` never do: `d = n/2`, so `n² + d² = 5n²/4`.
* Within a subgroup `d = (p n + c)/q`, `p = 3^s`, `q = 2^(k−s)`, the condition is
  the Pell-type equation `X² − D Y² = −(cq)²` with `D = p² + q²`, `X = D n + p c`.
  `(X, Y) = (cp, c)` is always a solution (it is `n = 0`).
* `D` is a perfect square only for `(k − s, s) = (2, 1)`, i.e. Set₃; there the
  equation is degenerate and has no solution with `n ≥ 1`.
* The smallest `n > 1` with a Pythagorean lift is `241145955` (Set₆), found by
  solving the Pell equation and confirmed minimal by exhaustive search to 3·10⁸.
-/

namespace CollatzHopf

/-- `5 n² = m²` has no solution with `n ≠ 0`: `√5` would be rational. -/
theorem five_mul_sq_ne_sq (n m : ℕ) (hn : n ≠ 0) : 5 * n ^ 2 ≠ m ^ 2 := by
  intro h
  have hirr : Irrational (Real.sqrt 5) := by
    have := Nat.Prime.irrational_sqrt (p := 5) (by norm_num)
    simpa using this
  apply hirr
  refine ⟨(m : ℚ) / n, ?_⟩
  have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn
  have h' : ((5 * n ^ 2 : ℕ) : ℝ) = ((m ^ 2 : ℕ) : ℝ) := by rw [h]
  push_cast at h' ⊢
  rw [eq_comm, Real.sqrt_eq_iff_mul_self_eq (by norm_num) (by positivity)]
  field_simp
  nlinarith [h']

/-- Even `n` halves once: `d = n/2`, so `n² + d² = 5 n²/4` is never a square.
Stated for `n = 2 a`, `d = a`: `(2a)² + a² = 5a² ≠ m²`. -/
theorem even_no_lift (a m : ℕ) (ha : a ≠ 0) : (2 * a) ^ 2 + a ^ 2 ≠ m ^ 2 := by
  have : (2 * a) ^ 2 + a ^ 2 = 5 * a ^ 2 := by ring
  rw [this]
  exact five_mul_sq_ne_sq a m ha

/-- The trivial Pell solution: `(cp)² − (p² + q²) c² = −(cq)²`. -/
theorem trivial_pell (p q c : ℤ) : (c * p) ^ 2 - (p ^ 2 + q ^ 2) * c ^ 2 = -(c * q) ^ 2 := by
  ring

/-! ### The norm forms `Q_λ(n, d) = n² + λ n d + d²` -/

/-- `Q_λ(n, d) = n² + λ n d + d²`. -/
def Q (lam n d : ℤ) : ℤ := n ^ 2 + lam * n * d + d ^ 2

/-- `Q_λ` has discriminant `λ² − 4`, which is negative (the form is positive definite)
exactly for `λ ∈ {-1, 0, 1}` — the norm forms of `ℤ[i]` and `ℤ[ω]`. -/
theorem disc_neg_iff (lam : ℤ) : lam ^ 2 - 4 < 0 ↔ lam = -1 ∨ lam = 0 ∨ lam = 1 := by
  constructor
  · intro h
    have h1 : lam ≤ 1 := by nlinarith [sq_nonneg (lam - 2)]
    have h2 : -1 ≤ lam := by nlinarith [sq_nonneg (lam + 2)]
    omega
  · rintro (rfl | rfl | rfl) <;> norm_num

/-- The two degenerate cases `|λ| = 2` are perfect squares outright. -/
theorem Q_two (n d : ℤ) : Q 2 n d = (n + d) ^ 2 := by unfold Q; ring

theorem Q_neg_two (n d : ℤ) : Q (-2) n d = (n - d) ^ 2 := by unfold Q; ring

/-- Discriminant identity behind the reduction: `B² − 4Ac² = c²q²(λ² − 4)` for
`A = p² + λpq + q²`, `B = c(λq + 2p)`. -/
theorem disc_identity (p q c lam : ℤ) :
    (c * (lam * q + 2 * p)) ^ 2 - 4 * (p ^ 2 + lam * p * q + q ^ 2) * c ^ 2
      = c ^ 2 * q ^ 2 * (lam ^ 2 - 4) := by
  ring

/-- Clearing denominators: `q² Q_λ(n, (pn + c)/q) = A n² + B n + c²`, stated multiplicatively
so no division is needed. -/
theorem q_sq_mul_Q (p q c lam n d : ℤ) (hd : q * d = p * n + c) :
    q ^ 2 * Q lam n d
      = (p ^ 2 + lam * p * q + q ^ 2) * n ^ 2 + c * (lam * q + 2 * p) * n + c ^ 2 := by
  unfold Q
  linear_combination (q * d + p * n + c + lam * q * n) * hd

/-- Completing the square. -/
theorem complete_square (A B c n : ℤ) :
    4 * A * (A * n ^ 2 + B * n + c ^ 2) = (2 * A * n + B) ^ 2 - (B ^ 2 - 4 * A * c ^ 2) := by
  ring

/-- **The congruence is vacuous.** With `A = p² + λpq + q²`, `B = c(λq + 2p)` and
`q W₀ = 2Aρ + B`, one has `q²(W₀² − c²(λ²−4)) = 4A · q² Q_λ(ρ, d̃(ρ))`; in particular
`W₀² ≡ c²(λ²−4) (mod 2A)` holds identically, so no affine subgroup is ruled out by that
congruence. -/
theorem vacuous_congruence (p q c lam rho W0 : ℤ)
    (hW : q * W0 = 2 * (p ^ 2 + lam * p * q + q ^ 2) * rho + c * (lam * q + 2 * p)) :
    q ^ 2 * (W0 ^ 2 - c ^ 2 * (lam ^ 2 - 4))
      = 4 * (p ^ 2 + lam * p * q + q ^ 2)
          * ((p ^ 2 + lam * p * q + q ^ 2) * rho ^ 2 + c * (lam * q + 2 * p) * rho + c ^ 2) := by
  linear_combination
    (q * W0 + 2 * (p ^ 2 + lam * p * q + q ^ 2) * rho + c * (lam * q + 2 * p)) * hW

/-- Substitution: `n² + ((pn + c)/q)² = Y²/q²` with `Y² = D n² + 2pc n + c²`. -/
theorem pell_substitution (p q c n : ℚ) (hq : q ≠ 0) :
    n ^ 2 + ((p * n + c) / q) ^ 2 = ((p ^ 2 + q ^ 2) * n ^ 2 + 2 * p * c * n + c ^ 2) / q ^ 2 := by
  field_simp
  ring

/-- Completing the square: `(D n + pc)² − D (D n² + 2pc n + c²) = −(cq)²`. -/
theorem pell_complete_square (p q c n : ℚ) :
    ((p ^ 2 + q ^ 2) * n + p * c) ^ 2
      - (p ^ 2 + q ^ 2) * ((p ^ 2 + q ^ 2) * n ^ 2 + 2 * p * c * n + c ^ 2) = -(c * q) ^ 2 := by
  ring

/-- Powers of `3` are `1` or `3` modulo `8`. -/
theorem three_pow_mod_eight (b : ℕ) : 3 ^ b % 8 = 1 ∨ 3 ^ b % 8 = 3 := by
  induction b with
  | zero => left; norm_num
  | succ k ih =>
    rcases ih with ih | ih
    · right; rw [pow_succ, Nat.mul_mod, ih]
    · left; rw [pow_succ, Nat.mul_mod, ih]

/-- `4^i − 1 = 3^b` forces `i ≤ 1` (look mod 8). -/
theorem four_pow_sub_one_eq_three_pow {i b : ℕ} (hi : 1 ≤ i) (h : 4 ^ i - 1 = 3 ^ b) : i = 1 := by
  by_contra hne
  have hi2 : 2 ≤ i := by omega
  have h8 : 4 ^ i % 8 = 0 := by
    obtain ⟨j, rfl⟩ : ∃ j, i = j + 2 := ⟨i - 2, by omega⟩
    rw [pow_add]
    norm_num [Nat.mul_mod]
  have hpos : 1 ≤ 4 ^ i := Nat.one_le_pow _ _ (by norm_num)
  have h3 := three_pow_mod_eight b
  omega

/-- Set₃ (`d = (3n + 1)/4`): `25 n² + 6 n + 1` is never a square for `n ≥ 1`. -/
theorem set3_no_lift (n y : ℤ) (hn : 1 ≤ n) : 25 * n ^ 2 + 6 * n + 1 ≠ y ^ 2 := by
  intro h
  -- (25n + 3)² + 16 = (5y)²
  have key : (25 * n + 3) ^ 2 + 16 = (5 * y) ^ 2 := by linear_combination 25 * h
  set Y := |5 * y| with hY
  have hy : 0 ≤ Y := abs_nonneg _
  have habs : (25 * n + 3) ^ 2 + 16 = Y ^ 2 := by rw [hY, sq_abs]; exact key
  -- Y > 25n + 3, hence Y ≥ 25n + 4, hence Y² ≥ (25n+3)² + 50n + 7 > (25n+3)² + 16
  have hgt : 25 * n + 3 < Y := by
    by_contra hle
    push_neg at hle
    have := mul_le_mul hle hle hy (by omega)
    nlinarith [this, habs]
  have hge : 25 * n + 4 ≤ Y := by omega
  have := mul_le_mul hge hge (by omega) hy
  nlinarith [this, habs]

/-- The Set₃ Pell discriminant is a square: `3² + 4² = 5²`. -/
theorem set3_D_square : (3 : ℕ) ^ 2 + 4 ^ 2 = 5 ^ 2 := by norm_num

/-- **The smallest Pythagorean lift.** `241145955² + 135644600² = 276678205²`. -/
theorem smallest_lift_square : (241145955 : ℕ) ^ 2 + 135644600 ^ 2 = 276678205 ^ 2 := by
  norm_num

/-- `135644600` is the dropping destination of `241145955`
(orbit: odd, even, odd, even, even, even — the Set₆ word `d = (9n + 5)/16`). -/
theorem smallest_lift_dest : droppingDest 241145955 10 = some 135644600 := by decide

/-- It is a Set₆ member: `d = (9 n + 5)/16`. -/
theorem smallest_lift_affine : (9 * 241145955 + 5) / 16 = (135644600 : ℕ) := by norm_num

end CollatzHopf
