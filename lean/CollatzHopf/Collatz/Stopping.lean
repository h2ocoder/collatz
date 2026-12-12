import Collatz.Statement

/-!
# Word drops and integer drops: where the `+1`s can still matter

After `k` steps with `s` odd ones, `T^[k] n = (3 ^ s * n + carry) / 2 ^ k`.  Call the step count
`k` a **word drop** for `n` if the coefficient is below one, `3 ^ s < 2 ^ k`.  A word drop is a
statement about the parity word alone; an integer drop `T^[k] n < n` also involves the carry.

* `coef_lt_of_drop` — an integer drop is a word drop (for `n > 0`).  Terras 1976.
* `carry_le` — the carry is at most `2 ^ (k - s) * (3 ^ s - 2 ^ s)`: what it would be if all the
  odd steps came last.
* `drop_of_coef_of_large` — **above `3 ^ k`, a word drop is an integer drop.**  So for each `k`
  the two notions can differ only for the finitely many `n < 3 ^ k`.
* `CST` — Terras's *coefficient stopping time conjecture*: for `n > 1`, by the time the word has
  dropped the integer has dropped.  Open.
* `WordDrops` — every `n > 1` has a word drop: its parity word leaves the "survivor set" of
  never-dropping words (`research/what-is-the-shape-of-the-proof`, on `main`).  Open.
* `conjecture_of_cst_of_wordDrops` — `CST ∧ WordDrops → Conjecture`, and
  `wordDrops_of_conjecture` — `Conjecture → WordDrops`.
* `neg_one_never_word_drops` — at the cycle `-1` the word never drops: the negative cycles sit
  inside the survivor set.

So the conjecture splits a second way: a statement about parity words alone (`WordDrops`), and a
statement that the `+1`s cannot hold a small integer up after its word has dropped (`CST`).
Both halves are open; the split itself is classical (Terras 1976; Lagarias's survey).
-/

namespace Collatz

open PoSW

theorem ones_cons_true (v : List Bool) : ones (true :: v) = ones v + 1 := rfl

theorem ones_cons_false (v : List Bool) : ones (false :: v) = ones v := rfl

theorem cc_cons_true (v : List Bool) : cc (true :: v) = 3 ^ ones v + 2 * cc v := rfl

theorem cc_cons_false (v : List Bool) : cc (false :: v) = 2 * cc v := by simp [cc]

theorem ones_le_length (v : List Bool) : ones v ≤ v.length := by
  induction v with
  | nil => simp [ones]
  | cons b v ih =>
    cases b
    · rw [ones_cons_false, List.length_cons]; omega
    · rw [ones_cons_true, List.length_cons]; omega

/-- The `+1`s contribute at most what they would if all the odd steps came last. -/
theorem cc_le (v : List Bool) :
    cc v ≤ 2 ^ (v.length - ones v) * (3 ^ ones v - 2 ^ ones v) := by
  induction v with
  | nil => simp [cc, ones]
  | cons b v ih =>
    have hle := ones_le_length v
    have h3 : (0 : ℤ) < 3 ^ ones v := by positivity
    have hD : (1 : ℤ) ≤ 2 ^ (v.length - ones v) := one_le_pow₀ (by norm_num)
    cases b
    · have e1 : (false :: v).length - ones (false :: v) = (v.length - ones v) + 1 := by
        rw [ones_cons_false, List.length_cons]; omega
      rw [e1, ones_cons_false, cc_cons_false, pow_succ]
      linarith
    · have e1 : (true :: v).length - ones (true :: v) = v.length - ones v := by
        rw [ones_cons_true, List.length_cons]; omega
      rw [e1, ones_cons_true, cc_cons_true, pow_succ, pow_succ]
      linarith [mul_le_mul_of_nonneg_right hD h3.le]

theorem carry_le (k : ℕ) (n : ℤ) :
    carry k n ≤ 2 ^ (k - odds k n) * (3 ^ odds k n - 2 ^ odds k n) := by
  have h := cc_le (itin k n)
  rwa [length_itin] at h

/-- An integer drop is a word drop. -/
theorem coef_lt_of_drop {n : ℤ} {k : ℕ} (hn : 0 < n) (h : T^[k] n < n) :
    (3 : ℤ) ^ odds k n < 2 ^ k := by
  have e := orbit_formula k n
  have hc := carry_nonneg k n
  have hp : (0 : ℤ) < 2 ^ k := by positivity
  have h1 := mul_lt_mul_of_pos_left h hp
  by_contra hge
  have h2 := mul_le_mul_of_nonneg_right (not_lt.mp hge) hn.le
  linarith

/-- **Above `3 ^ k`, a word drop is an integer drop.** -/
theorem drop_of_coef_of_large {n : ℤ} {k : ℕ} (hc : (3 : ℤ) ^ odds k n < 2 ^ k)
    (hn : 3 ^ k ≤ n) : T^[k] n < n := by
  rw [drop_iff]
  have h1 := carry_le k n
  have hs := odds_le k n
  have hA : (0 : ℤ) < 2 ^ (k - odds k n) := by positivity
  have hB : (0 : ℤ) < 2 ^ odds k n := by positivity
  have hC : (0 : ℤ) < 3 ^ odds k n := by positivity
  have h2 : (2 : ℤ) ^ (k - odds k n) ≤ 3 ^ (k - odds k n) :=
    pow_le_pow_left₀ (by norm_num) (by norm_num) _
  have h3 : (3 : ℤ) ^ (k - odds k n) * 3 ^ odds k n = 3 ^ k := by
    rw [← pow_add, Nat.sub_add_cancel hs]
  have h4 := mul_le_mul_of_nonneg_right h2 hC.le
  have h5 := mul_pos hA hB
  have hn0 : (0 : ℤ) ≤ n := le_trans (by positivity) hn
  have hg : (1 : ℤ) ≤ 2 ^ k - 3 ^ odds k n := by omega
  have h6 := mul_le_mul_of_nonneg_left hg hn0
  linarith

/-- **Coefficient stopping time conjecture** (Terras 1976).  Open. -/
def CST : Prop :=
  ∀ n : ℤ, 1 < n → ∀ k : ℕ, (3 : ℤ) ^ odds k n < 2 ^ k → ∃ j, j ≤ k ∧ T^[j] n < n

/-- Every parity word of an integer above `1` eventually drops.  Open. -/
def WordDrops : Prop := ∀ n : ℤ, 1 < n → ∃ k : ℕ, (3 : ℤ) ^ odds k n < 2 ^ k

theorem wordDrops_of_conjecture (h : Conjecture) : WordDrops := by
  intro n hn
  obtain ⟨k, hk⟩ := drops_of_conjecture h n hn
  exact ⟨k, coef_lt_of_drop (by omega) hk⟩

theorem drops_of_cst_of_wordDrops (hc : CST) (hw : WordDrops) : Drops := by
  intro n hn
  obtain ⟨k, hk⟩ := hw n hn
  obtain ⟨j, _, hj⟩ := hc n hn k hk
  exact ⟨j, hj⟩

/-- `CST` and `WordDrops` together give the conjecture. -/
theorem conjecture_of_cst_of_wordDrops (hc : CST) (hw : WordDrops) : Conjecture :=
  conjecture_of_drops (drops_of_cst_of_wordDrops hc hw)

/-- `CST` can only fail below `3 ^ k`: it holds for every `n ≥ 3 ^ k` at step `k`. -/
theorem cst_above {n : ℤ} {k : ℕ} (hn : 3 ^ k ≤ n) (hc : (3 : ℤ) ^ odds k n < 2 ^ k) :
    ∃ j, j ≤ k ∧ T^[j] n < n :=
  ⟨k, le_refl k, drop_of_coef_of_large hc hn⟩

theorem odds_neg_one (k : ℕ) : odds k (-1) = k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have h : (-1 : ℤ) % 2 = 1 := by decide
    have hT : T (-1) = -1 := by decide
    rw [odds_succ_odd h, hT, ih]

/-- At the cycle `-1` the word never drops: `3 ^ k < 2 ^ k` is false for every `k`. -/
theorem neg_one_never_word_drops (k : ℕ) : ¬ (3 : ℤ) ^ odds k (-1) < 2 ^ k := by
  rw [odds_neg_one]
  have h : (2 : ℤ) ^ k ≤ 3 ^ k := pow_le_pow_left₀ (by norm_num) (by norm_num) k
  omega

end Collatz
