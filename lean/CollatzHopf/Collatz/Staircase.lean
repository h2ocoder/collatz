import Collatz.Statement

/-!
# The staircase: an integer written on the grid of powers of two and three

Put the number `2 ^ a * 3 ^ b` at the point `(a, b)` of a grid: powers of two across, powers of
three up.  (For a musician this is the lattice of Pythagorean tuning: a step across is an
octave, a step up is a twelfth.)  The certificate theorem of `PoSW/Certificate.lean` writes the
first `k` steps of `n` as

  `3 ^ s * n + cc v = 2 ^ k * T^[k] n`,

where `v` is the parity word, `s` its number of odd steps, and the carry `cc v` is a sum of grid
points, one for each odd step: the odd step at position `i` contributes `2 ^ i * 3 ^ (number of
odd steps after it)`.  Read in order the points go right and down, so they form a staircase.
`cc_snoc_false` and `cc_snoc_true` say how it grows: an even step changes nothing, an odd step
moves every point up one row and adds the point `2 ^ k` in the bottom row.

* `Staircase n`: there is a parity word `v` with `3 ^ s * n + cc v = 2 ^ k`.  That is,
  `n = (2 ^ k - staircase) / 3 ^ s`: the integer is a pure power of two minus a staircase,
  divided by a pure power of three.
* `staircase_iff`: `n` has a staircase exactly when `n` reaches `1`.
* `conjecture_iff_staircase`: **the Collatz conjecture says that every positive integer has a
  staircase.**
* `staircase_word`, `staircase_unique`: the word of a staircase is the parity word of `n`, so
  for a given length it is unique.  (A remark, not a separate theorem: two words of the same
  integer differ only by laps of `1 → 2 → 1`.)
* `staircase_injective`: the word determines the integer.  The word is the staircase together
  with its length `k`, that is with its corner `2 ^ k`.
* `staircase_points_shared`: the points alone do not determine the integer.  `5` and `21` have
  the same one-point staircase `1`, under the corners `2 ^ 4` and `2 ^ 6`.
* `staircase_seven`: `3 ^ 5 * 7 + (81 + 54 + 36 + 48 + 128) = 2 ^ 11`.

## Status

This is a restatement and nothing more.  The formula is classical: it is the one Böhm and
Sontacchi (1978) and Terras (1976) wrote down, and it is the certificate theorem already in this
package.  The equivalences hold on all of `ℤ` (a negative integer has no staircase because it
never reaches `1`), so they say nothing about *which* integers have one.  On this grid
multiplication by `2` or `3` is a shift, but addition is not an operation of the grid: the sum
of two grid points is in general not a grid point.  The `+1` is an addition.  That is why writing
the problem this way does not make it easier.  The Collatz conjecture is **not** proved here.
-/

namespace Collatz

open PoSW

/-- `n` has a staircase: a parity word `v` with `3 ^ s * n + cc v = 2 ^ k`, where `k` is the
length of `v`, `s` its number of odd steps and `cc v` its carry, a sum of numbers
`2 ^ a * 3 ^ b`. -/
def Staircase (n : ℤ) : Prop := ∃ v : List Bool, 3 ^ ones v * n + cc v = 2 ^ v.length

/-- An even step leaves the staircase alone. -/
theorem cc_snoc_false (v : List Bool) : cc (v ++ [false]) = cc v := by
  have h1 : ones [false] = 0 := rfl
  have h2 : cc [false] = 0 := by norm_num [cc]
  rw [cc_append, h1, h2]
  ring

/-- An odd step moves every point of the staircase up one row (times `3`) and adds the point
`2 ^ k` in the bottom row. -/
theorem cc_snoc_true (v : List Bool) : cc (v ++ [true]) = 3 * cc v + 2 ^ v.length := by
  have h1 : ones [true] = 1 := rfl
  have h2 : cc [true] = 1 := by norm_num [cc, ones]
  rw [cc_append, h1, h2]
  ring

/-- A staircase of length `k` is the parity word of `n`, and `n` reaches `1` in `k` steps. -/
theorem staircase_word {n : ℤ} {v : List Bool} (h : 3 ^ ones v * n + cc v = 2 ^ v.length) :
    v = itin v.length n ∧ T^[v.length] n = 1 := by
  have h' : (3 : ℤ) ^ ones v * n + cc v = 2 ^ v.length * 1 := by rw [mul_one]; exact h
  have hc := (certificate v n 1).mp h'
  exact ⟨hc.1.symm, hc.2⟩

/-- **An integer has a staircase exactly when it reaches `1`.** -/
theorem staircase_iff (n : ℤ) : Staircase n ↔ ∃ k : ℕ, T^[k] n = 1 := by
  constructor
  · rintro ⟨v, hv⟩
    exact ⟨v.length, (staircase_word hv).2⟩
  · rintro ⟨k, hk⟩
    refine ⟨itin k n, ?_⟩
    rw [length_itin]
    exact until_one hk

/-- **The conjecture on the grid.**  The Collatz conjecture holds if and only if every positive
integer has a staircase.  A restatement: it is not a step towards a proof. -/
theorem conjecture_iff_staircase : Conjecture ↔ ∀ n : ℤ, 0 < n → Staircase n := by
  constructor
  · intro h n hn
    exact (staircase_iff n).mpr (h n hn)
  · intro h n hn
    exact (staircase_iff n).mp (h n hn)

/-- **For a given length the word of a staircase is unique.** -/
theorem staircase_unique {n : ℤ} {v w : List Bool} (hlen : v.length = w.length)
    (hv : 3 ^ ones v * n + cc v = 2 ^ v.length) (hw : 3 ^ ones w * n + cc w = 2 ^ w.length) :
    v = w := by
  rw [(staircase_word hv).1, (staircase_word hw).1, hlen]

/-- **The word determines the integer.**  The word is the staircase together with its length,
that is with its corner `2 ^ k`; the points alone are not enough (`staircase_points_shared`). -/
theorem staircase_injective {n m : ℤ} {v : List Bool}
    (hn : 3 ^ ones v * n + cc v = 2 ^ v.length) (hm : 3 ^ ones v * m + cc v = 2 ^ v.length) :
    n = m := by
  have h3 : (3 : ℤ) ^ ones v ≠ 0 := pow_ne_zero _ (by norm_num)
  have h : (3 : ℤ) ^ ones v * n = 3 ^ ones v * m := by linarith
  exact mul_left_cancel₀ h3 h

/-- A negative integer has no staircase. -/
theorem not_staircase_of_neg {n : ℤ} (hn : n < 0) : ¬ Staircase n := by
  rw [staircase_iff]
  rintro ⟨k, hk⟩
  have := iterate_neg hn k
  omega

/-- The points alone do not determine the integer: `5` and `21` have the same one-point
staircase `1`, under the corners `2 ^ 4` and `2 ^ 6`. -/
theorem staircase_points_shared :
    cc (itin 4 5) = 1 ∧ cc (itin 6 21) = 1 ∧
      (3 : ℤ) ^ ones (itin 4 5) * 5 + cc (itin 4 5) = 2 ^ 4 ∧
      (3 : ℤ) ^ ones (itin 6 21) * 21 + cc (itin 6 21) = 2 ^ 6 := by
  decide

/-- The staircase of `7`: eleven steps, five of them odd, at positions `0, 1, 2, 4, 7`.  Its
points are `3 ^ 4`, `2 * 3 ^ 3`, `4 * 3 ^ 2`, `16 * 3` and `128`. -/
theorem staircase_seven :
    itin 11 7 = [true, true, true, false, true, false, false, true, false, false, false] ∧
      cc (itin 11 7) = 81 + 54 + 36 + 48 + 128 ∧
      (3 : ℤ) ^ 5 * 7 + (81 + 54 + 36 + 48 + 128) = 2 ^ 11 := by
  decide

end Collatz
