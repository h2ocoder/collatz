import PoSW.Certificate

/-!
# Basic facts about the Terras map, on top of the certificate theorem

`PoSW.T` is the Terras map on `ℤ`: `T n = n / 2` for even `n`, `(3 n + 1) / 2` for odd `n`.
For `k` steps from `n` write

* `odds k n`  — the number of odd steps (the number of *fifths*, in the music reading),
* `carry k n` — the accumulated contribution of the `+1`s.

The certificate theorem of `PoSW.Certificate` then reads

  `3 ^ odds k n * n + carry k n = 2 ^ k * T^[k] n`        (`orbit_formula`)

for every integer `n` and every `k`.  Everything in this library is a consequence of that one
identity.  Nothing here is new mathematics: the formula is Terras (1976) / Böhm–Sontacchi (1978).
-/

namespace Collatz

open PoSW

/-- Number of odd steps among the first `k` steps from `n`. -/
abbrev odds (k : ℕ) (n : ℤ) : ℕ := ones (itin k n)

/-- The accumulated `+1`s of the first `k` steps from `n`:
`carry k n = ∑_{j : step j is odd} 3 ^ (odd steps after j) * 2 ^ j`. -/
abbrev carry (k : ℕ) (n : ℤ) : ℤ := cc (itin k n)

/-- **Orbit formula** (Terras; Böhm–Sontacchi).  Holds on all of `ℤ`. -/
theorem orbit_formula (k : ℕ) (n : ℤ) :
    3 ^ odds k n * n + carry k n = 2 ^ k * T^[k] n := by
  have h := accepts_true k n
  unfold Accepts at h
  rwa [length_itin] at h

theorem two_mul_T_even {n : ℤ} (h : n % 2 = 0) : 2 * T n = n := by
  rw [T_even h]; omega

theorem two_mul_T_odd {n : ℤ} (h : n % 2 = 1) : 2 * T n = 3 * n + 1 := by
  rw [T_odd h]; omega

theorem T_pos {n : ℤ} (h : 0 < n) : 0 < T n := by
  rcases Int.emod_two_eq_zero_or_one n with h2 | h2
  · rw [T_even h2]; omega
  · rw [T_odd h2]; omega

theorem iterate_pos {n : ℤ} (h : 0 < n) (k : ℕ) : 0 < T^[k] n := by
  induction k with
  | zero => simpa using h
  | succ k ih => rw [Function.iterate_succ_apply']; exact T_pos ih

theorem T_neg {n : ℤ} (h : n < 0) : T n < 0 := by
  rcases Int.emod_two_eq_zero_or_one n with h2 | h2
  · rw [T_even h2]; omega
  · rw [T_odd h2]; omega

theorem iterate_neg {n : ℤ} (h : n < 0) (k : ℕ) : T^[k] n < 0 := by
  induction k with
  | zero => simpa using h
  | succ k ih => rw [Function.iterate_succ_apply']; exact T_neg ih

theorem itin_succ (k : ℕ) (n : ℤ) : itin (k + 1) n = decide (n % 2 = 1) :: itin k (T n) := rfl

theorem odds_zero (n : ℤ) : odds 0 n = 0 := rfl

theorem odds_succ_even {n : ℤ} (h : n % 2 = 0) (k : ℕ) : odds (k + 1) n = odds k (T n) := by
  have h' : ¬ n % 2 = 1 := by omega
  simp [odds, itin_succ, ones, h']

theorem odds_succ_odd {n : ℤ} (h : n % 2 = 1) (k : ℕ) : odds (k + 1) n = odds k (T n) + 1 := by
  simp [odds, itin_succ, ones, h]

theorem odds_le (k : ℕ) (n : ℤ) : odds k n ≤ k := by
  induction k generalizing n with
  | zero => simp [odds, itin, ones]
  | succ k ih =>
    rcases Int.emod_two_eq_zero_or_one n with h2 | h2
    · rw [odds_succ_even h2]; exact Nat.le_succ_of_le (ih _)
    · rw [odds_succ_odd h2]; exact Nat.succ_le_succ (ih _)

/-- The `+1`s never contribute negatively. -/
theorem cc_nonneg (v : List Bool) : 0 ≤ cc v := by
  induction v with
  | nil => simp [cc]
  | cons b v ih =>
    have h3 : (0 : ℤ) < 3 ^ ones v := by positivity
    cases b
    · simp only [cc, Bool.false_eq_true, ite_false]; omega
    · simp only [cc, ite_true]; omega

/-- With no odd step there is no `+1`. -/
theorem cc_eq_zero_of_ones_eq_zero {v : List Bool} (h : ones v = 0) : cc v = 0 := by
  induction v with
  | nil => simp [cc]
  | cons b v ih =>
    cases b
    · have hv : ones v = 0 := by simpa [ones] using h
      simp [cc, ih hv]
    · simp [ones] at h

/-- With at least one odd step the `+1`s contribute something. -/
theorem cc_pos_of_ones_pos {v : List Bool} (h : 0 < ones v) : 0 < cc v := by
  induction v with
  | nil => simp [ones] at h
  | cons b v ih =>
    have h3 : (0 : ℤ) < 3 ^ ones v := by positivity
    have h0 := cc_nonneg v
    cases b
    · have hv : 0 < ones v := by simpa [ones] using h
      have := ih hv
      simp only [cc, Bool.false_eq_true, ite_false]; omega
    · simp only [cc, ite_true]; omega

theorem carry_nonneg (k : ℕ) (n : ℤ) : 0 ≤ carry k n := cc_nonneg _

/-- For `n ≥ 0`: the orbit is at least the pure "fifths and octaves" value `3^s n / 2^k`. -/
theorem three_pow_mul_le {n : ℤ} (k : ℕ) : 3 ^ odds k n * n ≤ 2 ^ k * T^[k] n := by
  have h := orbit_formula k n
  have hc := carry_nonneg k n
  omega

end Collatz
