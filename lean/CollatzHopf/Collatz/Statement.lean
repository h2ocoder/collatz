import Collatz.Cycle

/-!
# The Collatz conjecture and three exact reformulations

`Conjecture` is the Collatz conjecture for the Terras map on the positive integers.
It is **not proved here** (nor anywhere).  This file proves that it is *equivalent* to:

* `Drops` — every `n > 1` eventually falls below itself (`conjecture_iff_drops`; classical);
* `CommaBeatsCarry` — for every `n > 1` there is a `k` with
  `carry k n < n * (2 ^ k - 3 ^ odds k n)` (`conjecture_iff_commaBeatsCarry`).

The second is the exact form of the "bit destruction" idea: Collatz holds iff, along every orbit,
the comma eventually beats the accumulated `+1`s.  It replaces a statement about dynamics by a
statement about the two integer sequences `odds k n` and `carry k n`.  It is a restatement, not
progress: no one knows how to prove it.

`Collatz/Divergence.lean` adds the third: `Conjecture ↔ NoCycle ∧ Bounded`.
-/

namespace Collatz

open PoSW

/-- **The Collatz conjecture** (Terras form): every positive integer reaches `1`. -/
def Conjecture : Prop := ∀ n : ℤ, 0 < n → ∃ k : ℕ, T^[k] n = 1

/-- Every integer above `1` eventually falls below itself. -/
def Drops : Prop := ∀ n : ℤ, 1 < n → ∃ k : ℕ, T^[k] n < n

/-- Along every orbit the comma eventually beats the accumulated `+1`s. -/
def CommaBeatsCarry : Prop :=
  ∀ n : ℤ, 1 < n → ∃ k : ℕ, carry k n < n * (2 ^ k - 3 ^ odds k n)

theorem drops_of_conjecture (h : Conjecture) : Drops := by
  intro n hn
  obtain ⟨k, hk⟩ := h n (by omega)
  exact ⟨k, by omega⟩

theorem conjecture_of_drops (h : Drops) : Conjecture := by
  have key : ∀ (b : ℕ) (n : ℤ), 0 < n → n ≤ b → ∃ k : ℕ, T^[k] n = 1 := by
    intro b
    induction b with
    | zero => intro n h0 hb; omega
    | succ b ih =>
      intro n h0 hb
      rcases eq_or_lt_of_le (show (1 : ℤ) ≤ n by omega) with h1 | h1
      · exact ⟨0, by simpa using h1.symm⟩
      · obtain ⟨k, hk⟩ := h n h1
        have hpos := iterate_pos h0 k
        obtain ⟨j, hj⟩ := ih (T^[k] n) hpos (by omega)
        exact ⟨j + k, by rw [Function.iterate_add_apply]; exact hj⟩
  intro n hn
  exact key n.toNat n hn (by omega)

/-- Collatz ⟺ every `n > 1` drops below itself.  (Classical.) -/
theorem conjecture_iff_drops : Conjecture ↔ Drops :=
  ⟨drops_of_conjecture, conjecture_of_drops⟩

theorem drops_iff_commaBeatsCarry : Drops ↔ CommaBeatsCarry := by
  constructor
  · intro h n hn
    obtain ⟨k, hk⟩ := h n hn
    exact ⟨k, (drop_iff k n).mp hk⟩
  · intro h n hn
    obtain ⟨k, hk⟩ := h n hn
    exact ⟨k, (drop_iff k n).mpr hk⟩

/-- **Collatz ⟺ the comma eventually beats the carry.** -/
theorem conjecture_iff_commaBeatsCarry : Conjecture ↔ CommaBeatsCarry :=
  conjecture_iff_drops.trans drops_iff_commaBeatsCarry

/-- On the negative side the comma never beats the carry at `n = -1`: the carry equals
`n * (2 ^ k - 3 ^ k)` for every `k`, so `-1` never falls below itself. -/
theorem carry_neg_one_never_beaten (k : ℕ) : ¬ T^[k] (-1) < -1 := by
  have h : T^[k] (-1 : ℤ) = -1 := by
    induction k with
    | zero => rfl
    | succ k ih => rw [Function.iterate_succ_apply', ih]; decide
  omega

end Collatz
