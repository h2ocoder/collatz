import Collatz.Stopping

/-!
# The stopping time spectrum: `k = ⌈s · log₂ 3⌉`

The repository's "Odd Stopping Time Spectrum" (`docs/`, Paper 2) says that a dropping class with
`s` odd steps has `k = ⌈s · log₂ 3⌉` Terras steps.  Formalising it shows exactly what is a theorem
and what is not.

* `word_drop_time_eq_kOf` — at the **first word drop** the cell is `(kOf s, s)`: if the word has
  dropped after `k ≥ 2` steps and had not after `k - 1`, then `k = kOf (odds k n)`.
  This is the spectrum, as a theorem about parity words.  (Terras 1976.)
* `stopping_time_of_large` — for `n ≥ 3 ^ k` the first integer drop is the first word drop.
  So the spectrum is a theorem about **integers** above `3 ^ k`.
* Below `3 ^ k` the statement "first integer drop = first word drop" is `CST`
  (`Collatz/Stopping.lean`), which is open.  No exception is known.

So "every dropping class is a set of residue classes mod `2 ^ k` with `k = ⌈s · log₂ 3⌉`" is
proved for the coefficient stopping time, and for the actual stopping time it is proved for all
but finitely many members of each class and conjectured for the rest.
-/

namespace Collatz

open PoSW

/-- The parity word grows at the end: one more step adds the parity of `T^[j] n`. -/
theorem odds_succ_last (j : ℕ) (n : ℤ) :
    odds (j + 1) n = odds j n + (if T^[j] n % 2 = 1 then 1 else 0) := by
  induction j generalizing n with
  | zero =>
    rcases Int.emod_two_eq_zero_or_one n with h | h
    · have h' : ¬ n % 2 = 1 := by omega
      rw [odds_succ_even h]; simp [odds, itin, ones, h']
    · rw [odds_succ_odd h]; simp [odds, itin, ones, h]
  | succ j ih =>
    rcases Int.emod_two_eq_zero_or_one n with h | h
    · rw [odds_succ_even h, odds_succ_even h, ih (T n), Function.iterate_succ_apply]
    · rw [odds_succ_odd h, odds_succ_odd h, ih (T n), Function.iterate_succ_apply]
      exact Nat.add_right_comm _ _ _

/-- The number of odd steps is nondecreasing in the number of steps. -/
theorem odds_le_succ (j : ℕ) (n : ℤ) : odds j n ≤ odds (j + 1) n := by
  rw [odds_succ_last]; exact Nat.le_add_right _ _

/-- **The spectrum, for words.**  At a first word drop that comes at step `k ≥ 2`,
`k = ⌈s · log₂ 3⌉` (in integer form: `k = kOf s`, the least `k` with `3 ^ s < 2 ^ k`).  The
hypothesis `2 ≤ k` is needed: every even `n` has its first word drop at `k = 1` with `s = 0`,
where `kOf 0 = 0`.  Every odd `n` has `k ≥ 2`. -/
theorem word_drop_time_eq_kOf {n : ℤ} {k : ℕ} (hk : 2 ≤ k)
    (hdrop : (3 : ℤ) ^ odds k n < 2 ^ k)
    (hprev : ¬ (3 : ℤ) ^ odds (k - 1) n < 2 ^ (k - 1)) :
    k = kOf (odds k n) := by
  obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
  simp only [Nat.add_sub_cancel] at hprev
  have hmono : odds j n ≤ odds (j + 1) n := odds_le_succ j n
  have h1 : (2 : ℤ) ^ j ≤ 3 ^ odds j n := not_lt.mp hprev
  have h2 : (3 : ℤ) ^ odds j n ≤ 3 ^ odds (j + 1) n := pow_le_pow_right₀ (by norm_num) hmono
  have hne := two_pow_ne_three_pow (show 0 < j by omega) (odds (j + 1) n)
  have h3 : (2 : ℤ) ^ j < 3 ^ odds (j + 1) n := lt_of_le_of_ne (le_trans h1 h2) hne
  have h3' : 2 ^ j < 3 ^ odds (j + 1) n := by exact_mod_cast h3
  have h4' : 3 ^ odds (j + 1) n < 2 ^ (j + 1) := by exact_mod_cast hdrop
  have hle := kOf_le_of_lt h4'
  by_contra hne'
  have hlt : kOf (odds (j + 1) n) ≤ j := by omega
  have h5 : 3 ^ odds (j + 1) n ≤ 2 ^ kOf (odds (j + 1) n) := Nat.le_pow_clog (by norm_num) _
  have h6 : 2 ^ kOf (odds (j + 1) n) ≤ 2 ^ j := Nat.pow_le_pow_right (by norm_num) hlt
  omega

/-- **The spectrum, for integers above `3 ^ k`.**  If the word first drops at step `k` and
`n ≥ 3 ^ k`, then `n` first drops below itself at step `k`. -/
theorem stopping_time_of_large {n : ℤ} {k : ℕ} (hn : 3 ^ k ≤ n)
    (hdrop : (3 : ℤ) ^ odds k n < 2 ^ k)
    (hprev : ∀ j, 0 < j → j < k → ¬ (3 : ℤ) ^ odds j n < 2 ^ j) :
    T^[k] n < n ∧ ∀ j, 0 < j → j < k → n ≤ T^[j] n := by
  have hn0 : 0 < n := lt_of_lt_of_le (by positivity) hn
  refine ⟨drop_of_coef_of_large hdrop hn, fun j hj hjk => ?_⟩
  by_contra hlt
  exact hprev j hj hjk (coef_lt_of_drop hn0 (not_le.mp hlt))

/-- `27` first drops at Terras step `59`, with `37` odd steps, and `59 = kOf 37`. -/
example : odds 59 27 = 37 ∧ kOf 37 = 59 ∧ T^[59] 27 = 23 := by
  refine ⟨by decide +kernel, ?_, by decide +kernel⟩
  simp [kOf]; norm_num [Nat.clog]

end Collatz
