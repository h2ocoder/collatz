import Collatz.Cycle

/-!
# A cycle is a closed tuning: the tempered-fifths identity and the cycle inequality

An odd step at `x` multiplies by `(3 + 1/x) / 2`: a pure fifth `3/2`, *tempered* by the factor
`1 + 1/(3x)`.  An even step multiplies by `1/2`.

* `prod_temper_mul` — for every integer `n` and every `k`,
  `(∏_{i<k} temper (T^[i] n)) * n = 2 ^ k * T^[k] n`.
* `tempered_fifths_close` — on a cycle the tempered fifths close exactly on octaves:
  `∏ temper = 2 ^ k`  (Böhm–Sontacchi 1978; `research/orbits-as-scales/Cycles as Temperaments.md`,
  a vault on `main`).
* `cycle_inequality` — **the cycle inequality.**  A positive cycle with `k` steps, `s` odd steps
  and all elements `≥ m` satisfies

      `3 ^ s < 2 ^ k`   and   `2 ^ k * m ^ s ≤ (3 m + 1) ^ s`,

  i.e. `1 < 2^k / 3^s ≤ (1 + 1/(3m))^s`.  The comma must be absorbed by the `+1`s, and `s` odd
  steps at elements `≥ m` can absorb at most `(1 + 1/(3m))^s`.  This is the inequality behind
  Crandall (1978) and Eliahou (1993); it is the precise, provable content of
  "bit destruction versus the `+1`s".

The inequality is sign-sensitive: its proof uses `m ≤ x` for positive `x`.  For the negative
cycles the corresponding statement runs the other way (the fifths are flattened).
-/

namespace Collatz

open PoSW

/-- The tempering of one step at `x`: `3 + 1/x` at an odd `x`, `1` at an even `x`. -/
noncomputable def temper (x : ℤ) : ℚ := if x % 2 = 1 then 3 + 1 / (x : ℚ) else 1

theorem temper_mul (x : ℤ) : temper x * (x : ℚ) = 2 * (T x : ℚ) := by
  rcases Int.emod_two_eq_zero_or_one x with h | h
  · have e := two_mul_T_even h
    have h' : ¬ x % 2 = 1 := by omega
    rw [temper, ite_eq_right h', one_mul]
    exact_mod_cast e.symm
  · have e := two_mul_T_odd h
    have hx : (x : ℚ) ≠ 0 := by
      have : x ≠ 0 := by rintro rfl; simp at h
      exact_mod_cast this
    have eq : (2 : ℚ) * (T x : ℚ) = 3 * x + 1 := by exact_mod_cast e
    rw [temper, ite_eq_left h, eq, add_mul, one_div, inv_mul_cancel₀ hx]

/-- The product of the temperings is the exact growth factor, for every integer. -/
theorem prod_temper_mul (k : ℕ) (n : ℤ) :
    (∏ i ∈ Finset.range k, temper (T^[i] n)) * (n : ℚ) = 2 ^ k * (T^[k] n : ℚ) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.prod_range_succ, Function.iterate_succ_apply', pow_succ]
    have e := temper_mul (T^[k] n)
    calc (∏ i ∈ Finset.range k, temper (T^[i] n)) * temper (T^[k] n) * (n : ℚ)
        = temper (T^[k] n) * ((∏ i ∈ Finset.range k, temper (T^[i] n)) * (n : ℚ)) := by ring
      _ = temper (T^[k] n) * (2 ^ k * (T^[k] n : ℚ)) := by rw [ih]
      _ = 2 ^ k * (temper (T^[k] n) * (T^[k] n : ℚ)) := by ring
      _ = 2 ^ k * 2 * (T (T^[k] n) : ℚ) := by rw [e]; ring

/-- **Tempered fifths close on octaves.**  On a cycle through `n ≠ 0`, the product of the
temperings is exactly `2 ^ k`. -/
theorem tempered_fifths_close {n : ℤ} {k : ℕ} (hn : n ≠ 0) (h : T^[k] n = n) :
    ∏ i ∈ Finset.range k, temper (T^[i] n) = 2 ^ k := by
  have e := prod_temper_mul k n
  rw [h] at e
  have hn' : (n : ℚ) ≠ 0 := by exact_mod_cast hn
  exact mul_right_cancel₀ hn' e

/-- Upper bound on growth along an orbit that stays `≥ m > 0`: each odd step multiplies by at
most `(3 m + 1) / (2 m)`. -/
theorem two_pow_mul_iterate_le {m : ℤ} (hm : 0 < m) :
    ∀ (k : ℕ) (n : ℤ), (∀ i, i < k → m ≤ T^[i] n) →
      2 ^ k * T^[k] n * m ^ odds k n ≤ (3 * m + 1) ^ odds k n * n := by
  intro k
  induction k with
  | zero => intro n _; simp [odds, itin, ones]
  | succ k ih =>
    intro n h
    have hmn : m ≤ n := by simpa using h 0 (Nat.succ_pos k)
    have ih' := ih (T n) (fun i hi => by
      have := h (i + 1) (Nat.succ_lt_succ hi)
      rwa [Function.iterate_succ_apply] at this)
    rw [Function.iterate_succ_apply]
    have hq : (0 : ℤ) ≤ (3 * m + 1) ^ odds k (T n) := pow_nonneg (by linarith) _
    rcases Int.emod_two_eq_zero_or_one n with h2 | h2
    · rw [odds_succ_even h2]
      have e := two_mul_T_even h2
      calc 2 ^ (k + 1) * T^[k] (T n) * m ^ odds k (T n)
          = 2 * (2 ^ k * T^[k] (T n) * m ^ odds k (T n)) := by ring
        _ ≤ 2 * ((3 * m + 1) ^ odds k (T n) * T n) := by linarith
        _ = (3 * m + 1) ^ odds k (T n) * (2 * T n) := by ring
        _ = (3 * m + 1) ^ odds k (T n) * n := by rw [e]
    · rw [odds_succ_odd h2]
      have e := two_mul_T_odd h2
      have h1 : m * (3 * n + 1) ≤ (3 * m + 1) * n := by nlinarith
      calc 2 ^ (k + 1) * T^[k] (T n) * m ^ (odds k (T n) + 1)
          = 2 * m * (2 ^ k * T^[k] (T n) * m ^ odds k (T n)) := by ring
        _ ≤ 2 * m * ((3 * m + 1) ^ odds k (T n) * T n) :=
            mul_le_mul_of_nonneg_left ih' (by linarith)
        _ = (3 * m + 1) ^ odds k (T n) * (m * (2 * T n)) := by ring
        _ = (3 * m + 1) ^ odds k (T n) * (m * (3 * n + 1)) := by rw [e]
        _ ≤ (3 * m + 1) ^ odds k (T n) * ((3 * m + 1) * n) :=
            mul_le_mul_of_nonneg_left h1 hq
        _ = (3 * m + 1) ^ (odds k (T n) + 1) * n := by ring

/-- **The cycle inequality** (Crandall 1978, Eliahou 1993).  A positive cycle of `k` steps with
`s = odds k n` odd steps, all of whose elements are at least `m > 0`, has
`3 ^ s < 2 ^ k ≤ (3 + 1/m) ^ s`. -/
theorem cycle_inequality {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k)
    (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (3 : ℤ) ^ odds k n < 2 ^ k ∧ 2 ^ k * m ^ odds k n ≤ (3 * m + 1) ^ odds k n := by
  have hn : 0 < n := lt_of_lt_of_le hm (by simpa using hmin 0 hk)
  refine ⟨pos_cycle_sharp hn hk h, ?_⟩
  have key := two_pow_mul_iterate_le hm k n hmin
  rw [h] at key
  have h' : 2 ^ k * m ^ odds k n * n ≤ (3 * m + 1) ^ odds k n * n := by linarith
  exact le_of_mul_le_mul_right h' hn

/-- The trivial cycle meets the inequality with equality: `2 ^ 2 * 1 ^ 1 = (3 * 1 + 1) ^ 1`. -/
example : (2 : ℤ) ^ 2 * 1 ^ odds 2 1 = (3 * 1 + 1) ^ odds 2 1 := by decide

end Collatz
