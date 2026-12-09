import Mathlib

/-!
# The forward counterpart: `4 (mod 6)` is "two consecutive halvings"

`T` is the Terras map. For odd `n`, some `T^i(n)` with `1 ≤ i ≤ m - 1` is `≡ 4 (mod 6)` if and
only if the parity word of `n` of length `m` contains two consecutive `0`s (Proposition 4 of the
note). This is what turns the "avoid `4 (mod 6)`" condition of Reyes Jiménez into a condition on
parity words.

The equivalence is between the *existence* of such an `i` and the *existence* of a factor `00`;
it is not true position by position: see `not_pointwise`.
-/

namespace MirrorMap

/-- The Terras map. -/
def T (n : ℕ) : ℕ := if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

theorem T_even {n : ℕ} (h : n % 2 = 0) : T n = n / 2 := by
  unfold T; rw [if_pos h]

/-- After an odd step the value is `2 (mod 3)`. -/
theorem T_odd_mod_three {n : ℕ} (h : n % 2 = 1) : T n % 3 = 2 := by
  unfold T; rw [if_neg (by omega)]; omega

/-- **Proposition 4.** For odd `n`: some iterate `T^i(n)`, `1 ≤ i ≤ m - 1`, is `≡ 4 (mod 6)`
iff the parity word `(T^i(n) mod 2)_{0 ≤ i < m}` contains two consecutive zeros. -/
theorem four_mod_six_iff_double_halving (n : ℕ) (hn : n % 2 = 1) (m : ℕ) :
    (∃ i, 1 ≤ i ∧ i + 1 ≤ m ∧ T^[i] n % 6 = 4) ↔
      (∃ i, i + 2 ≤ m ∧ T^[i] n % 2 = 0 ∧ T^[i + 1] n % 2 = 0) := by
  constructor
  · rintro ⟨i, hi1, him, h4⟩
    obtain ⟨k, rfl⟩ : ∃ k, i = k + 1 := ⟨i - 1, by omega⟩
    refine ⟨k, by omega, ?_, by omega⟩
    rw [Function.iterate_succ_apply'] at h4
    rcases Nat.mod_two_eq_zero_or_one (T^[k] n) with h0 | h1
    · exact h0
    · have := T_odd_mod_three h1; omega
  · rintro ⟨i, him, h0, h1⟩
    have hex : ∃ i, T^[i] n % 2 = 0 ∧ T^[i + 1] n % 2 = 0 := ⟨i, h0, h1⟩
    classical
    have hspec := Nat.find_spec hex
    have hle : Nat.find hex ≤ i := Nat.find_min' hex ⟨h0, h1⟩
    rcases Nat.eq_zero_or_pos (Nat.find hex) with hz | hpos
    · have h00 := hspec.1
      rw [hz] at h00
      simp only [Function.iterate_zero, id_eq] at h00
      omega
    · obtain ⟨k, hk⟩ : ∃ k, Nat.find hex = k + 1 := ⟨Nat.find hex - 1, by omega⟩
      have hmin : ¬(T^[k] n % 2 = 0 ∧ T^[k + 1] n % 2 = 0) := Nat.find_min hex (by omega)
      rw [hk] at hspec
      have hodd : T^[k] n % 2 = 1 := by
        rcases Nat.mod_two_eq_zero_or_one (T^[k] n) with a | a
        · exact absurd ⟨a, hspec.1⟩ hmin
        · exact a
      have h3 : T^[k + 1] n % 3 = 2 := by
        rw [Function.iterate_succ_apply']; exact T_odd_mod_three hodd
      have hT : T^[k + 2] n = T^[k + 1] n / 2 := by
        rw [Function.iterate_succ_apply' T (k + 1)]; exact T_even hspec.1
      have h2 : T^[k + 2] n % 2 = 0 := hspec.2
      refine ⟨k + 2, by omega, by omega, ?_⟩
      rw [hT] at h2 ⊢
      omega

/-- The equivalence is not pointwise: in `3 → 5 → 8 → 4 → 2`, the value `2 = T^4(3)` is produced
by a halving and followed by a halving, yet it is `2`, not `4`, modulo `6`. Only the *first*
double halving after an odd step lands on `4 (mod 6)`. -/
theorem not_pointwise : T^[3] 3 % 2 = 0 ∧ T^[4] 3 % 2 = 0 ∧ T^[4] 3 % 6 ≠ 4 := by
  decide

end MirrorMap
