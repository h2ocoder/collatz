import Collatz.Comma

/-!
# Cycles, drops, and the comma

All statements are about the Terras map `T` on **all of `ℤ`**.

* `iterate_add_two_pow_mul` — `k` steps read exactly the low `k` bits: adding `2 ^ k * t` to `n`
  leaves the first `k` parities unchanged and adds `3 ^ s * t` to the result.  (Terras 1976.  This
  is the exact sense in which `k` steps "destroy" `k` low bits and pass the rest through,
  multiplied by `3 ^ s`.)
* `drop_iff`, `fixed_iff`, `rise_iff` — the **trichotomy**: `T^[k] n` is below, equal to, or above
  `n` exactly as `n * (2 ^ k - 3 ^ s)` is above, equal to, or below `carry k n`.  On the sharp
  side (`3 ^ s < 2 ^ k`) this compares `n` with the rational number `carry / (2 ^ k - 3 ^ s)`,
  the unique rational cycle point of the parity word (Böhm–Sontacchi 1978, Lagarias 1990).
* `cycle_equation` — on a cycle, `n * (2 ^ k - 3 ^ s) = carry k n`.
* `pos_cycle_sharp`, `neg_cycle_flat` — **the sign theorem**: a positive cycle needs
  `3 ^ s < 2 ^ k` (the fifths must be sharpened), a negative one `2 ^ k < 3 ^ s` (flattened).
* `cycle_one`, `cycle_neg_one`, `cycle_neg_five`, `cycle_neg_seventeen` — the four known cycles
  of nonzero integers (besides them there is the fixed point `0`), checked by the kernel.

**The −1 test, machine-checked.**  Every general theorem in this file and in `Comma.lean` holds
for negative `n` too, and the negative cycles exist.  So no argument that uses only these facts
can prove that positive cycles do not exist.  Whatever proves that must use the sign.
-/

namespace Collatz

open PoSW

/-- `k` steps depend only on `n mod 2 ^ k`, and the rest passes through multiplied by `3 ^ s`. -/
theorem iterate_add_two_pow_mul (k : ℕ) (n t : ℤ) :
    itin k (n + 2 ^ k * t) = itin k n ∧
      T^[k] (n + 2 ^ k * t) = T^[k] n + 3 ^ odds k n * t := by
  have h1 := orbit_formula k n
  have h3 : Accepts (n + 2 ^ k * t) (itin k n) (T^[k] n + 3 ^ odds k n * t) := by
    unfold Accepts
    rw [length_itin]
    linear_combination h1
  have h4 := (accepts_iff _ _ _).mp h3
  rw [length_itin] at h4
  exact h4

theorem odds_add_two_pow_mul (k : ℕ) (n t : ℤ) : odds k (n + 2 ^ k * t) = odds k n := by
  unfold odds
  rw [(iterate_add_two_pow_mul k n t).1]

/-- `T^[k] n < n` iff the comma beats the carry. -/
theorem drop_iff (k : ℕ) (n : ℤ) :
    T^[k] n < n ↔ carry k n < n * (2 ^ k - 3 ^ odds k n) := by
  have e := orbit_formula k n
  have hp : (0 : ℤ) < 2 ^ k := by positivity
  constructor
  · intro h
    have := mul_lt_mul_of_pos_left h hp
    linarith
  · intro h
    by_contra hc
    have := mul_le_mul_of_nonneg_left (not_lt.mp hc) hp.le
    linarith

/-- `T^[k] n = n` iff `n` is the rational cycle point of its own parity word. -/
theorem fixed_iff (k : ℕ) (n : ℤ) :
    T^[k] n = n ↔ carry k n = n * (2 ^ k - 3 ^ odds k n) := by
  have e := orbit_formula k n
  have hp : (0 : ℤ) < 2 ^ k := by positivity
  constructor
  · intro h
    rw [h] at e
    linear_combination e
  · intro h
    have : 2 ^ k * T^[k] n = 2 ^ k * n := by linear_combination -e + h
    exact mul_left_cancel₀ hp.ne' this

theorem rise_iff (k : ℕ) (n : ℤ) :
    n < T^[k] n ↔ n * (2 ^ k - 3 ^ odds k n) < carry k n := by
  have e := orbit_formula k n
  have hp : (0 : ℤ) < 2 ^ k := by positivity
  constructor
  · intro h
    have := mul_lt_mul_of_pos_left h hp
    linarith
  · intro h
    by_contra hc
    have := mul_le_mul_of_nonneg_left (not_lt.mp hc) hp.le
    linarith

/-- **Cycle equation.** -/
theorem cycle_equation {n : ℤ} {k : ℕ} (h : T^[k] n = n) :
    n * (2 ^ k - 3 ^ odds k n) = carry k n :=
  ((fixed_iff k n).mp h).symm

/-- **Sign theorem, positive side.**  A positive cycle lives in a sharp cell: `3 ^ s < 2 ^ k`. -/
theorem pos_cycle_sharp {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) :
    (3 : ℤ) ^ odds k n < 2 ^ k := by
  have e := cycle_equation h
  have hc := carry_nonneg k n
  have hne := two_pow_ne_three_pow hk (odds k n)
  by_contra hlt
  have h1 : (2 : ℤ) ^ k < 3 ^ odds k n := lt_of_le_of_ne (not_lt.mp hlt) hne
  have h2 : n * (2 ^ k - 3 ^ odds k n) < 0 := mul_neg_of_pos_of_neg hn (by linarith)
  linarith

/-- **Sign theorem, negative side.**  A negative cycle lives in a flat cell: `2 ^ k < 3 ^ s`. -/
theorem neg_cycle_flat {n : ℤ} {k : ℕ} (hn : n < 0) (hk : 0 < k) (h : T^[k] n = n) :
    (2 : ℤ) ^ k < 3 ^ odds k n := by
  have e := cycle_equation h
  have hc := carry_nonneg k n
  have hne := two_pow_ne_three_pow hk (odds k n)
  by_contra hlt
  have h1 : (3 : ℤ) ^ odds k n < 2 ^ k := lt_of_le_of_ne (not_lt.mp hlt) (Ne.symm hne)
  have h2 : n * (2 ^ k - 3 ^ odds k n) < 0 := mul_neg_of_neg_of_pos hn (by linarith)
  linarith

/-- A positive cycle has at least one odd step. -/
theorem pos_cycle_odds_pos {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) :
    0 < odds k n := by
  by_contra h0
  have hz : odds k n = 0 := by omega
  have e := cycle_equation h
  have hc : carry k n = 0 := cc_eq_zero_of_ones_eq_zero hz
  rw [hz, hc] at e
  have h2 : (1 : ℤ) < 2 ^ k := one_lt_pow₀ (by norm_num) (by omega)
  have e' : n * (2 ^ k - 1) = 0 := by simpa using e
  rcases mul_eq_zero.mp e' with h1 | h1
  · omega
  · linarith

/-- If `r` drops after `k` steps then so does every larger member of its class mod `2 ^ k`.
(Upward closure only.  That a dropping class is a full residue class, down to its smallest
members, is the coefficient stopping time conjecture; see `Collatz/Stopping.lean`.) -/
theorem drop_of_class {r : ℤ} {k : ℕ} (hr : 0 < r) (h : T^[k] r < r) {t : ℤ} (ht : 0 ≤ t) :
    T^[k] (r + 2 ^ k * t) < r + 2 ^ k * t := by
  rw [(iterate_add_two_pow_mul k r t).2]
  have hs : (3 : ℤ) ^ odds k r < 2 ^ k := by
    have e := orbit_formula k r
    have hc := carry_nonneg k r
    have hp : (0 : ℤ) < 2 ^ k := by positivity
    have h1 := mul_lt_mul_of_pos_left h hp
    by_contra hge
    have h2 := mul_le_mul_of_nonneg_right (not_lt.mp hge) hr.le
    linarith
  have := mul_le_mul_of_nonneg_right hs.le ht
  linarith

/-! ### The four known cycles -/

/-- `1 → 2 → 1`. -/
theorem cycle_one : T^[2] 1 = 1 := by decide

/-- `-1 → -1`. -/
theorem cycle_neg_one : T^[1] (-1) = -1 := by decide

/-- `-5 → -7 → -10 → -5`. -/
theorem cycle_neg_five : T^[3] (-5) = -5 := by decide

/-- The cycle through `-17`: eleven Terras steps, seven of them odd. -/
theorem cycle_neg_seventeen : T^[11] (-17) = -17 := by decide

/-- The cells of the four cycles: `(2,1)` is sharp; `(1,1)`, `(3,2)`, `(11,7)` are flat. -/
theorem cells_of_known_cycles :
    odds 2 1 = 1 ∧ odds 1 (-1) = 1 ∧ odds 3 (-5) = 2 ∧ odds 11 (-17) = 7 := by decide

end Collatz
