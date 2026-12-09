import Collatz.Statement

/-!
# The Collatz conjecture splits into "no cycle" and "no divergence"

For the Terras map `T` on the positive integers, an orbit can fail to reach `1` in exactly two
ways: it can run into a cycle other than `1 → 2 → 1`, or it can grow without bound.  This file
machine-checks the classical statement that these are the only two ways:

  `Conjecture ↔ NoCycle ∧ Bounded`                    (`conjecture_iff_noCycle_and_bounded`)

where

* `NoCycle` — the only positive cycle is `1 → 2 → 1`;
* `Bounded` — every positive orbit is bounded (no divergent orbit).

**Status.**  This decomposition is a known, elementary fact (folklore; it is the standard way the
problem is split, see e.g. Lagarias, *The 3x+1 problem and its generalizations*, 1985).  The proof
is the pigeonhole principle: a bounded orbit of positive integers must repeat a value, a repeated
value lies on a cycle, and the only cycle allowed is `1 → 2 → 1`.

**Both halves are open.**  Nothing in this file, and nothing in this repository, proves either
`NoCycle` or `Bounded`, and so nothing here proves the conjecture.  The file only shows that the
conjecture is *equivalent* to the conjunction of the two.

* The repository's cycle results (`Collatz/Temperament.lean`, `Collatz/SmallCycles.lean`) bear
  only on `NoCycle`: they restrict what a positive cycle could look like, they do not exclude it.
* Nothing in the repository excludes a divergent orbit.  `Bounded` is equivalent to a statement
  about counts of odd steps (`bounded_iff_energyBounded` in `Collatz/Energy.lean`).  The finite
  sieve stages (`Collatz/Sieve.lean`) and density statements are about "almost all" starting
  values and say nothing about any single orbit.

**The decomposition is sign-specific.**  On the negative integers the "no cycle" half is false:
besides the fixed point `-1` there are the cycles through `-5` and `-17` (`neg_cycles_exist`,
`not_noCycle_neg`).  So any argument for `NoCycle` has to use positivity.
-/

namespace Collatz

open PoSW

/-- No positive cycle other than `1 → 2 → 1`.  (An open problem; a definition, not a theorem.) -/
def NoCycle : Prop := ∀ (n : ℤ) (k : ℕ), 0 < n → 0 < k → T^[k] n = n → n = 1 ∨ n = 2

/-- No positive orbit is unbounded.  (An open problem; a definition, not a theorem.) -/
def Bounded : Prop := ∀ n : ℤ, 0 < n → ∃ B : ℤ, ∀ k : ℕ, T^[k] n ≤ B

/-! ### The trivial cycle -/

/-- One Terras step from `1` gives `2`.  (Arithmetic.) -/
theorem T_one : T 1 = 2 := by decide

/-- One Terras step from `2` gives `1`.  (Arithmetic.) -/
theorem T_two : T 2 = 1 := by decide

/-- The orbit of `1` stays in `{1, 2}`: this is the trivial cycle `1 → 2 → 1`.  (Elementary.) -/
theorem iterate_one (j : ℕ) : T^[j] 1 = 1 ∨ T^[j] 1 = 2 := by
  induction j with
  | zero => exact Or.inl rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with h | h
    · exact Or.inr (by rw [h]; exact T_one)
    · exact Or.inl (by rw [h]; exact T_two)

/-- The orbit of `2` stays in `{1, 2}`.  (Elementary.) -/
theorem iterate_two (j : ℕ) : T^[j] 2 = 1 ∨ T^[j] 2 = 2 := by
  induction j with
  | zero => exact Or.inr rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with h | h
    · exact Or.inr (by rw [h]; exact T_one)
    · exact Or.inl (by rw [h]; exact T_two)

/-! ### Two general lemmas -/

/-- A point fixed by `k` steps is fixed by every multiple of `k` steps.  (Elementary; holds on all
of `ℤ`.) -/
theorem iterate_mul_of_fixed {n : ℤ} {k : ℕ} (h : T^[k] n = n) (t : ℕ) : T^[k * t] n = n := by
  induction t with
  | zero => rfl
  | succ t ih => rw [Nat.mul_succ, Function.iterate_add_apply, h, ih]

/-- Finitely many integers have a common upper bound: the first `j + 1` terms of any integer
sequence are bounded above.  (Elementary; nothing about Collatz.) -/
theorem exists_bound_initial (f : ℕ → ℤ) (j : ℕ) : ∃ B : ℤ, ∀ i : ℕ, i ≤ j → f i ≤ B := by
  induction j with
  | zero =>
    refine ⟨f 0, fun i hi => ?_⟩
    rw [Nat.le_zero.mp hi]
  | succ j ih =>
    obtain ⟨B, hB⟩ := ih
    refine ⟨max B (f (j + 1)), fun i hi => ?_⟩
    rcases Nat.lt_or_ge i (j + 1) with h | h
    · exact le_trans (hB i (by omega)) (le_max_left _ _)
    · have hi' : i = j + 1 := by omega
      rw [hi']
      exact le_max_right _ _

/-! ### The conjecture implies both halves -/

/-- If every positive integer reaches `1`, then the only positive cycle is `1 → 2 → 1`.
(Known and elementary: a point on a cycle returns to itself forever, and after reaching `1` the
orbit stays in `{1, 2}`.)  This is an implication *from* the conjecture; it does not establish
that there are no other cycles. -/
theorem noCycle_of_conjecture (h : Conjecture) : NoCycle := by
  intro n k hn hk hfix
  obtain ⟨j, hj⟩ := h n hn
  have hper : T^[k * j] n = n := iterate_mul_of_fixed hfix j
  have hle : j ≤ k * j := Nat.le_mul_of_pos_left j hk
  have hsplit : T^[k * j] n = T^[k * j - j] (T^[j] n) := by
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel hle]
  rw [hper, hj] at hsplit
  rcases iterate_one (k * j - j) with h1 | h2
  · exact Or.inl (hsplit.trans h1)
  · exact Or.inr (hsplit.trans h2)

/-- If every positive integer reaches `1`, then every positive orbit is bounded.
(Known and elementary: the finitely many values before reaching `1` have a maximum, and
afterwards the orbit stays in `{1, 2}`.)  This is an implication *from* the conjecture; it does
not establish that orbits are bounded. -/
theorem bounded_of_conjecture (h : Conjecture) : Bounded := by
  intro n hn
  obtain ⟨j, hj⟩ := h n hn
  obtain ⟨B, hB⟩ := exists_bound_initial (fun i => T^[i] n) j
  refine ⟨max B 2, fun i => ?_⟩
  rcases Nat.le_total i j with hij | hij
  · exact le_trans (hB i hij) (le_max_left _ _)
  · have hsplit : T^[i] n = T^[i - j] (T^[j] n) := by
      rw [← Function.iterate_add_apply, Nat.sub_add_cancel hij]
    rw [hsplit, hj]
    have h2 : T^[i - j] 1 ≤ 2 := by
      rcases iterate_one (i - j) with h1 | h1 <;> omega
    exact le_trans h2 (le_max_right _ _)

/-! ### The two halves together imply the conjecture -/

/-- If a positive orbit takes the same value at two different times, and the only positive cycle
is `1 → 2 → 1`, then the orbit reaches `1`.  (Elementary.) -/
theorem reaches_one_of_repeat (hc : NoCycle) {n : ℤ} (hn : 0 < n) {i j : ℕ} (hij : i < j)
    (heq : T^[i] n = T^[j] n) : ∃ k : ℕ, T^[k] n = 1 := by
  have hx : 0 < T^[i] n := iterate_pos hn i
  have hfix : T^[j - i] (T^[i] n) = T^[i] n := by
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel hij.le]
    exact heq.symm
  rcases hc (T^[i] n) (j - i) hx (by omega) hfix with h1 | h2
  · exact ⟨i, h1⟩
  · exact ⟨i + 1, by rw [Function.iterate_succ_apply', h2]; exact T_two⟩

/-- If there is no positive cycle other than `1 → 2 → 1` and no positive orbit is unbounded, then
every positive integer reaches `1`.  (Known and elementary: the pigeonhole principle.  An orbit
of positive integers bounded by `B` takes at most `B` values, so two of its first `B + 1` terms
coincide; that value lies on a cycle, hence is `1` or `2`.)  Both hypotheses are open problems,
so this proves nothing about the conjecture itself. -/
theorem conjecture_of_noCycle_of_bounded (hc : NoCycle) (hb : Bounded) : Conjecture := by
  intro n hn
  obtain ⟨B, hB⟩ := hb n hn
  have hmaps : Set.MapsTo (fun i : ℕ => T^[i] n)
      (Finset.range (B.toNat + 1)) (Finset.Icc (1 : ℤ) B) := by
    intro i _
    have hpos := iterate_pos hn i
    have h1 : (1 : ℤ) ≤ T^[i] n := by omega
    exact Finset.mem_coe.mpr (Finset.mem_Icc.mpr ⟨h1, hB i⟩)
  have hcard : (Finset.Icc (1 : ℤ) B).card < (Finset.range (B.toNat + 1)).card := by
    rw [Int.card_Icc, Finset.card_range]
    omega
  obtain ⟨i, _, j, _, hne, heq⟩ := Finset.exists_ne_map_eq_of_card_lt_of_maps_to hcard hmaps
  rcases Nat.lt_or_gt_of_ne hne with hlt | hlt
  · exact reaches_one_of_repeat hc hn hlt heq
  · exact reaches_one_of_repeat hc hn hlt heq.symm

/-- **The classical decomposition.**  The Collatz conjecture holds if and only if there is no
positive cycle other than `1 → 2 → 1` *and* no positive orbit is unbounded.  (Known, elementary,
folklore.)  This is an equivalence between open statements: it reduces the conjecture to two
problems, both of which remain open, and proves neither. -/
theorem conjecture_iff_noCycle_and_bounded : Conjecture ↔ NoCycle ∧ Bounded :=
  ⟨fun h => ⟨noCycle_of_conjecture h, bounded_of_conjecture h⟩,
   fun h => conjecture_of_noCycle_of_bounded h.1 h.2⟩

/-! ### The mirror remark: the negative integers -/

/-- The three known negative cycles: the fixed point `-1`, the cycle through `-5` (three Terras
steps) and the cycle through `-17` (eleven Terras steps).  (Known; checked by the kernel.) -/
theorem neg_cycles_exist :
    T^[1] (-1 : ℤ) = -1 ∧ T^[3] (-5 : ℤ) = -5 ∧ T^[11] (-17 : ℤ) = -17 := by decide

/-- The mirror image of `NoCycle` is false: on the negative integers it is *not* true that the
only cycle is the fixed point `-1`, because `-5 → -7 → -10 → -5` is a cycle.  (Known.)  So the
"no cycle" half of the decomposition is specific to the positive integers, and no argument that
works equally well for negative `n` can establish it. -/
theorem not_noCycle_neg :
    ¬ ∀ (n : ℤ) (k : ℕ), n < 0 → 0 < k → T^[k] n = n → n = -1 := by
  intro h
  have h5 := h (-5) 3 (by norm_num) (by norm_num) neg_cycles_exist.2.1
  omega

end Collatz
