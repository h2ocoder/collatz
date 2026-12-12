import Collatz.Statement

/-!
# Barriers: three things any proof must get past, each machine-checked

A proof attempt can be tested before it is finished: if the same argument would also prove a
false statement, it cannot be right.  This file records three such tests as theorems.

1. **The mirror** (`Tm`, the `3x − 1` map).  `Tm n = -T (-n)` (`Tm_eq_neg_T_neg`), so the mirror
   map on the positive integers *is* the Terras map on the negative integers.  It has three
   positive cycles (`mirror_cycles`), so "no nontrivial cycle" is false for it
   (`mirror_noCycle_false`).  Every lemma of this library that holds on all of `ℤ` holds for the
   mirror.  So a proof of `NoCycle` must use the sign of `n`, or equivalently the `+` in `3x + 1`.

2. **The cousin** (`T5`, the `5x + 1` map).  It has the cycles through `13` and `17`
   (`cousin_cycles`), and its orbits appear to diverge.  So a proof must use that the multiplier
   is `3`: not just that it is odd, and not just the residue structure, which is the same.

3. **No finite stage suffices.**  `2 ^ K - 1` rises for `K` consecutive steps
   (`iterate_two_pow_sub_one`), so for every `K` there is an integer above `1` that has not dropped
   after `K` steps (`exists_no_drop_within`).  Together with `PoSW.exists_itin` (every finite
   parity word occurs) this says: no argument that looks at a bounded number of steps, or at
   residues modulo a fixed `2 ^ K`, can prove that every integer drops.

All three are classical.  They are here so that later files can be checked against them.
-/

namespace Collatz

open PoSW

/-! ### 1. The mirror: `3x − 1` -/

/-- The mirror map `3x − 1`, in Terras form. -/
def Tm (n : ℤ) : ℤ := if n % 2 = 0 then n / 2 else (3 * n - 1) / 2

/-- The mirror map is the Terras map conjugated by negation. -/
theorem Tm_eq_neg_T_neg (n : ℤ) : Tm n = -T (-n) := by
  rcases Int.emod_two_eq_zero_or_one n with h | h
  · have h' : (-n) % 2 = 0 := by omega
    have e1 : Tm n = n / 2 := by simp [Tm, h]
    rw [e1, T_even h']; omega
  · have h' : (-n) % 2 = 1 := by omega
    have e1 : Tm n = (3 * n - 1) / 2 := by simp [Tm, h]
    rw [e1, T_odd h']; omega

/-- Orbits of the mirror map are the negatives of Terras orbits of `-n`. -/
theorem Tm_iterate (k : ℕ) (n : ℤ) : Tm^[k] n = -T^[k] (-n) := by
  induction k generalizing n with
  | zero => simp
  | succ k ih =>
    rw [Function.iterate_succ_apply, Function.iterate_succ_apply, ih, Tm_eq_neg_T_neg, neg_neg]

/-- The mirror map has three positive cycles: `1`; `5 → 7 → 10`; and the one through `17`. -/
theorem mirror_cycles : Tm^[1] 1 = 1 ∧ Tm^[3] 5 = 5 ∧ Tm^[11] 17 = 17 := by decide

/-- "No nontrivial positive cycle" is false for the mirror map. -/
theorem mirror_noCycle_false :
    ¬ ∀ (n : ℤ) (k : ℕ), 0 < n → 0 < k → Tm^[k] n = n → n = 1 ∨ n = 2 := by
  intro h
  have h5 := h 5 3 (by norm_num) (by norm_num) (by decide)
  omega

/-- "Every positive integer reaches 1" is false for the mirror map: `5` never does, because its
orbit is the cycle `5 → 7 → 10 → 5`. -/
theorem mirror_conjecture_false : ¬ ∀ n : ℤ, 0 < n → ∃ k : ℕ, Tm^[k] n = 1 := by
  intro h
  obtain ⟨k, hk⟩ := h 5 (by norm_num)
  have key : ∀ j : ℕ, Tm^[j] 5 = 5 ∨ Tm^[j] 5 = 7 ∨ Tm^[j] 5 = 10 := by
    intro j
    induction j with
    | zero => left; rfl
    | succ j ih =>
      rw [Function.iterate_succ_apply']
      rcases ih with e | e | e <;> rw [e]
      · right; left; decide
      · right; right; decide
      · left; decide
  rcases key k with e | e | e <;> omega

/-! ### 2. The cousin: `5x + 1` -/

/-- The cousin map `5x + 1`, in Terras form. -/
def T5 (n : ℤ) : ℤ := if n % 2 = 0 then n / 2 else (5 * n + 1) / 2

/-- The `5x + 1` map has two nontrivial positive cycles, through `13` and through `17`. -/
theorem cousin_cycles : T5^[7] 13 = 13 ∧ T5^[7] 17 = 17 := by decide

/-! ### 3. No finite stage suffices -/

/-- `2 ^ K - 1` takes `K` odd steps in a row: `T^[j] (2 ^ K - 1) = 3 ^ j * 2 ^ (K - j) - 1`. -/
theorem iterate_two_pow_sub_one (K j : ℕ) (hj : j ≤ K) :
    T^[j] ((2 : ℤ) ^ K - 1) = 3 ^ j * 2 ^ (K - j) - 1 := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply', ih (by omega)]
    obtain ⟨d, hd⟩ : ∃ d, K - j = d + 1 := ⟨K - j - 1, by omega⟩
    have hd' : K - (j + 1) = d := by omega
    rw [hd, hd']
    have e : (3 : ℤ) ^ j * 2 ^ (d + 1) - 1 = 2 * (3 ^ j * 2 ^ d) - 1 := by ring
    have hodd : ((3 : ℤ) ^ j * 2 ^ (d + 1) - 1) % 2 = 1 := by rw [e]; omega
    rw [T_odd hodd, e]
    have e2 : (3 : ℤ) ^ (j + 1) * 2 ^ d - 1 = 3 * (3 ^ j * 2 ^ d) - 1 := by ring
    rw [e2]
    omega

/-- **No finite stage suffices.**  For every `K` there is an integer above `1` that has not
dropped below itself after `K` steps. -/
theorem exists_no_drop_within (K : ℕ) : ∃ n : ℤ, 1 < n ∧ ∀ j, j ≤ K → n ≤ T^[j] n := by
  refine ⟨2 ^ (K + 2) - 1, ?_, ?_⟩
  · have : (4 : ℤ) ≤ 2 ^ (K + 2) := by
      have h := pow_le_pow_right₀ (by norm_num : (1 : ℤ) ≤ 2) (show 2 ≤ K + 2 by omega)
      simpa using h
    omega
  · intro j hj
    rw [iterate_two_pow_sub_one (K + 2) j (by omega)]
    have h1 : (2 : ℤ) ^ j ≤ 3 ^ j := pow_le_pow_left₀ (by norm_num) (by norm_num) j
    have h2 : (0 : ℤ) ≤ 2 ^ (K + 2 - j) := by positivity
    have h3 : (2 : ℤ) ^ (K + 2) = 2 ^ j * 2 ^ (K + 2 - j) := by
      rw [← pow_add]; congr 1; omega
    have h4 := mul_le_mul_of_nonneg_right h1 h2
    linarith

/-- In particular `Drops` cannot be proved with a uniform bound on the number of steps. -/
theorem no_uniform_drop_time (K : ℕ) : ¬ ∀ n : ℤ, 1 < n → ∃ j, j ≤ K ∧ T^[j] n < n := by
  intro h
  obtain ⟨n, hn, hrise⟩ := exists_no_drop_within K
  obtain ⟨j, hj, hlt⟩ := h n hn
  have := hrise j hj
  omega

end Collatz
