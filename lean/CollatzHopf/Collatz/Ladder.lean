import Mathlib

/-!
# The ladder lemma: a sharp-side tuning is a chain of dropping words

`research/orbits-as-scales/Cycles as Temperaments.md` (M2; that vault is on `main`) reads a cyclic
parity word as a walk:
an odd step goes up by `log₂ 3 - 1`, an even step down by `1`.  Continue the walk periodically.
On the sharp side each lap of `k` steps ends lower than it began: `P (t + k) = P t - c`, `c > 0`.

A *dropping start* is a position from which the walk stays above its starting height for the
next `k - 1` steps (the rotation of the word starting there is a dropping word).  A *record* is a
position lower than everything before it.

* `droppingStart_unique` — **at most one dropping start per lap.**  ("On the sharp side each
  temperament appears at most once", M2, *Proved here*.)
* `piece_between_records` — **between two consecutive records the walk stays above the first and
  ends below it**: the piece is a dropping word.  (First half of the factorisation theorem of M2.
  It needs the heights to be distinct, which for Collatz words is the irrationality of `log₂ 3`.)

The word-level versions are in `Collatz/DroppingWords.lean`, proved directly on lists with no
real numbers: the chain of dropping words exists and is unique up to rotation
(`sharp_cyclic_word_chain`), and the counts satisfy the first-crossing recursion
(`droppingCount_first_crossing`).  No bridge between the real walk of this file and those lists
is formalised, and the circular (necklace) recursion of the note is not proved.

As the note says, this is the classical ladder decomposition of random-walk theory (Sparre
Andersen, Spitzer, Feller) and the cycle lemma (Dvoretzky–Motzkin 1947), applied to these words.
The statements are about a real sequence; they never mention the `+1`, so they hold verbatim for
`3x - 1` and say nothing about which words belong to integer cycles.
-/

namespace Collatz

/-- From position `i` the walk stays strictly above `P i` for the next `k - 1` steps. -/
def DroppingStart (P : ℤ → ℝ) (k : ℕ) (i : ℤ) : Prop :=
  ∀ j : ℤ, 0 < j → j < k → P i < P (i + j)

/-- Position `t` is lower than everything before it. -/
def IsRecord (P : ℤ → ℝ) (t : ℤ) : Prop := ∀ u : ℤ, u < t → P t < P u

/-- **At most one dropping start per lap**, when each lap ends lower than it began. -/
theorem droppingStart_unique {P : ℤ → ℝ} {k : ℕ} {c : ℝ} (hc : 0 < c)
    (hper : ∀ t : ℤ, P (t + k) = P t - c) {i i' : ℤ}
    (hi : DroppingStart P k i) (hi' : DroppingStart P k i')
    (h1 : i ≤ i') (h2 : i' < i + k) : i = i' := by
  by_contra hne
  have hlt : i < i' := lt_of_le_of_ne h1 hne
  have a := hi (i' - i) (by omega) (by omega)
  have b := hi' (i + k - i') (by omega) (by omega)
  have e1 : i + (i' - i) = i' := by ring
  have e2 : i' + (i + k - i') = i + k := by ring
  rw [e1] at a
  rw [e2, hper] at b
  linarith

/-- **Between consecutive records the walk is a dropping piece**: it stays above the first record
and ends below it. -/
theorem piece_between_records {P : ℤ → ℝ} (hinj : Function.Injective P) {r r' : ℤ}
    (hr : IsRecord P r) (hr' : IsRecord P r') (hlt : r < r')
    (hcons : ∀ u : ℤ, r < u → u < r' → ¬ IsRecord P u) :
    (∀ u : ℤ, r < u → u < r' → P r < P u) ∧ P r' < P r := by
  refine ⟨?_, hr' r hlt⟩
  have key : ∀ (d : ℕ) (u : ℤ), r < u → u < r' → u - r ≤ d → P r < P u := by
    intro d
    induction d with
    | zero => intro u h1 _ h3; omega
    | succ d ih =>
      intro u h1 h2 h3
      by_contra hnot
      have hne : P u ≠ P r := fun h => by
        have := hinj h
        omega
      have hlt' : P u < P r := lt_of_le_of_ne (not_lt.mp hnot) hne
      apply hcons u h1 h2
      intro w hw
      rcases lt_trichotomy w r with hwr | hwr | hwr
      · exact lt_trans hlt' (hr w hwr)
      · rw [hwr]; exact hlt'
      · exact lt_trans hlt' (ih w hwr (by omega) (by omega))
  intro u h1 h2
  exact key (u - r).toNat u h1 h2 (by omega)

end Collatz
