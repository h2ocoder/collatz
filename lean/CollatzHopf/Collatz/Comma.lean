import Collatz.Basic

/-!
# The comma: a power of two is never a power of three

`k` Terras steps of which `s` are odd multiply by `3 ^ s / 2 ^ k`, up to the `+1`s.  The *comma*
of the cell `(k, s)` is `2 ^ k / 3 ^ s`.  In the music reading an odd step is a fifth up and an
even step an octave down, and the comma is the interval by which `s` fifths miss `k - s` octaves
(`(19, 12)` is the Pythagorean comma).

"Bit destruction" (`docs/Conjectures/Bit Destruction Bound.md`) is the base-2 logarithm of the
comma of the cell `(kOf s, s)`, where for `s ≥ 1`, `kOf s = ⌈s · log₂ 3⌉` is the first `k` with
`3 ^ s < 2 ^ k` (and `kOf 0 = 0`).

* `two_pow_ne_three_pow` — the comma is never `1`.  (Parity.  This is the statement
  "bit destruction is strictly positive", and it is the irrationality of `log₂ 3`.)
* `drop_ratio_window` — `1/2 < 3 ^ s / 2 ^ kOf s < 1` for `s ≥ 1`: a block of `s` fifths and
  `kOf s` halvings multiplies by a ratio strictly between `1/2` and `1`.  It destroys more than
  no bit and less than one.

Known since antiquity.  What matters for the Collatz problem is *how close* to `1` the ratio can
come, and that is not provable by parity: it needs Baker's theorem (Rhin 1987), or the abc
inequality as a hypothesis (`Collatz/Abc.lean`).
-/

namespace Collatz

open PoSW

theorem two_pow_ne_three_pow_nat {k : ℕ} (hk : 0 < k) (s : ℕ) : 2 ^ k ≠ 3 ^ s := by
  intro h
  have h2 : 2 ^ k % 2 = 0 := by
    obtain ⟨j, rfl⟩ : ∃ j, k = j + 1 := ⟨k - 1, by omega⟩
    rw [pow_succ]; omega
  have h3 : 3 ^ s % 2 = 1 := by
    have : Odd (3 ^ s) := Odd.pow (by decide)
    exact Nat.odd_iff.mp this
  omega

/-- **The comma never vanishes**: `2 ^ k ≠ 3 ^ s` for `k > 0`. -/
theorem two_pow_ne_three_pow {k : ℕ} (hk : 0 < k) (s : ℕ) : (2 : ℤ) ^ k ≠ 3 ^ s := by
  intro h
  exact two_pow_ne_three_pow_nat hk s (by exact_mod_cast h)

/-- `kOf s = ⌈s · log₂ 3⌉`: the least `k` with `3 ^ s ≤ 2 ^ k`. -/
def kOf (s : ℕ) : ℕ := Nat.clog 2 (3 ^ s)

theorem one_lt_three_pow {s : ℕ} (hs : 0 < s) : 1 < 3 ^ s :=
  Nat.one_lt_pow (by omega) (by norm_num)

theorem kOf_pos {s : ℕ} (hs : 0 < s) : 0 < kOf s :=
  Nat.clog_pos (by norm_num) (one_lt_three_pow hs)

theorem three_pow_lt_two_pow_kOf {s : ℕ} (hs : 0 < s) : 3 ^ s < 2 ^ kOf s := by
  have h1 : 3 ^ s ≤ 2 ^ kOf s := Nat.le_pow_clog (by norm_num) _
  exact lt_of_le_of_ne h1 (Ne.symm (two_pow_ne_three_pow_nat (kOf_pos hs) s))

theorem two_pow_pred_kOf_lt {s : ℕ} (hs : 0 < s) : 2 ^ (kOf s - 1) < 3 ^ s :=
  Nat.pow_pred_clog_lt_self (by norm_num) (one_lt_three_pow hs)

/-- `kOf s` is the least exponent on the sharp side. -/
theorem kOf_le_of_lt {s k : ℕ} (h : 3 ^ s < 2 ^ k) : kOf s ≤ k :=
  (Nat.clog_le_iff_le_pow (by norm_num)).mpr h.le

/-- **Bit destruction window.**  For `s ≥ 1` the ratio `3 ^ s / 2 ^ kOf s` lies strictly between
`1/2` and `1`. -/
theorem drop_ratio_window {s : ℕ} (hs : 0 < s) :
    (1 : ℚ) / 2 < 3 ^ s / 2 ^ kOf s ∧ (3 : ℚ) ^ s / 2 ^ kOf s < 1 := by
  have hlt := three_pow_lt_two_pow_kOf hs
  have hgt := two_pow_pred_kOf_lt hs
  have e : 2 ^ kOf s = 2 * 2 ^ (kOf s - 1) := by
    obtain ⟨j, hj⟩ : ∃ j, kOf s = j + 1 := ⟨kOf s - 1, by have := kOf_pos hs; omega⟩
    rw [hj, Nat.add_sub_cancel, pow_succ, mul_comm]
  have hltQ : (3 : ℚ) ^ s < 2 ^ kOf s := by exact_mod_cast hlt
  have hgtQ : (2 : ℚ) ^ kOf s < 2 * 3 ^ s := by
    have : 2 ^ kOf s < 2 * 3 ^ s := by omega
    exact_mod_cast this
  have hpos : (0 : ℚ) < 2 ^ kOf s := by positivity
  constructor
  · rw [lt_div_iff₀ hpos]; linarith
  · rw [div_lt_one hpos]; exact hltQ

/-- The first cells: `kOf 1 = 2`, `kOf 5 = 8`, `kOf 12 = 20`, `kOf 41 = 65`. -/
example : kOf 1 = 2 ∧ kOf 5 = 8 ∧ kOf 7 = 12 ∧ kOf 12 = 20 ∧ kOf 41 = 65 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> simp [kOf] <;> norm_num [Nat.clog]

end Collatz
