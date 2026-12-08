import Collatz.Statement
import Collatz.Divergence
import Collatz.Stopping
import Collatz.CstCycles
import Collatz.Spectrum
import Collatz.Sieve
import Collatz.Temperament
import Collatz.SmallCycles
import Collatz.Barriers
import Collatz.Abc
import Collatz.Divisibility

/-!
# The attack on the Collatz conjecture, assembled

**The conjecture is not proved here.**  This file is the map of a systematic attempt: every
arrow below is a theorem checked by the Lean kernel, and every place where the attempt stops is
a named proposition, stated exactly, with no `sorry` and no axiom standing in for it.

```
                         Conjecture   (every positive integer reaches 1)
        ┌──────────────────┬──────────┴───────────┬────────────────────┐
        ⇕                  ⇕                      ⇕                    ⇕
      Drops         CommaBeatsCarry       NoCycle ∧ Bounded       SurvivorFree
                                              ⇕       ▲
                           DivisibilityObstruction    └── nothing in the repository
                                                          bears on this half

      Sufficient:   CST ∧ WordDrops ⇒ Conjecture       CST ∧ Bounded ⇒ Conjecture
                    CST ⇒ NoCycle
```

## What is proved about each open statement

* `NoCycle` (no positive cycle but `1 → 2 → 1`).  Proved: the cycle equation, the sign theorem,
  the cycle inequality `3^s < 2^k ≤ (3 + 1/m)^s`, and from it `no_small_cycle`: a nontrivial
  positive cycle has at least 306 odd steps, at least 485 steps in all, and no element below
  `2 ^ 16` (Eliahou's method in toy size; `Collatz/SmallCycles.lean`).  Conditional on the abc
  inequality: `Collatz/Abc.lean`.  Not proved: that there is none.
* `DivisibilityObstruction` (no parity word has its carry equal to `n > 2` times its gap; this
  repository's conjecture).  Proved: it is equivalent to `NoCycle`, so it is the same problem;
  and it holds for every word of length at most 12 (`Collatz/Divisibility.lean`).
* `Bounded` (no divergent orbit).  Nothing in this repository bears on it: the finite sieve
  stages are statements about "almost all" integers and say nothing about a single orbit.
* `CST` (the `+1`s cannot hold an integer up once its word has dropped).  Proved above `3 ^ k`
  (`cst_above`).  Not proved below.
* `Drops` and `WordDrops` (every integer `> 1`, respectively its parity word, drops).  Proved:
  the finite stages of the sieve (`sieve_stage_16`: all but 2114 of the 65536 classes mod
  `2 ^ 16` have dropped within 16 steps).  Not proved: that every integer leaves some stage.
  The survivor sets are never empty.

## Why each line stops (`Collatz/Barriers.lean`)

Every general lemma used above holds for negative integers and for the mirror map `3x − 1`, where
cycles exist; the residue structure is the same for `5x + 1`, where cycles exist and orbits
appear to diverge; and for every `K` some integer rises for `K` steps.  A proof has to use the
sign, the multiplier `3`, and unboundedly many steps, all at once.  None of the results in this
repository does that.
-/

namespace Collatz

open PoSW

/-- **Five exact reformulations** of the conjecture. -/
theorem equivalent_forms :
    (Conjecture ↔ Drops) ∧ (Conjecture ↔ CommaBeatsCarry) ∧
      (Conjecture ↔ NoCycle ∧ Bounded) ∧ (Conjecture ↔ SurvivorFree) ∧
      (Conjecture ↔ DivisibilityObstruction ∧ Bounded) :=
  ⟨conjecture_iff_drops, conjecture_iff_commaBeatsCarry,
    conjecture_iff_noCycle_and_bounded, conjecture_iff_survivorFree,
    conjecture_iff_divisibilityObstruction_and_bounded⟩

/-- Sufficient: the coefficient stopping time conjecture, and every word drops. -/
theorem conjecture_of_cst_and_wordDrops (h : CST ∧ WordDrops) : Conjecture :=
  conjecture_of_cst_of_wordDrops h.1 h.2

/-- Sufficient: the coefficient stopping time conjecture, and no divergent orbit. -/
theorem conjecture_of_cst_and_bounded (h : CST ∧ Bounded) : Conjecture :=
  conjecture_of_noCycle_of_bounded (noCycle_of_cst h.1) h.2

/-- **Under the coefficient stopping time conjecture the three problems coincide.**  Given `CST`,
the Collatz conjecture is equivalent to "every parity word drops", and also to "no orbit
diverges".  So `CST` is sufficient to identify the word-level problem (which the sieve and the
comma see) with the integer-level one.  It is not known to be necessary. -/
theorem equivalent_forms_of_cst (h : CST) :
    (Conjecture ↔ WordDrops) ∧ (Conjecture ↔ Bounded) :=
  ⟨⟨wordDrops_of_conjecture, conjecture_of_cst_of_wordDrops h⟩,
    ⟨bounded_of_conjecture, conjecture_of_noCycle_of_bounded (noCycle_of_cst h)⟩⟩

/-- Necessary: each of the open statements except `CST` follows from the conjecture.
(Whether the conjecture implies `CST` is not known to us.) -/
theorem necessary_conditions (h : Conjecture) :
    Drops ∧ CommaBeatsCarry ∧ NoCycle ∧ Bounded ∧ WordDrops ∧ SurvivorFree :=
  ⟨conjecture_iff_drops.mp h, conjecture_iff_commaBeatsCarry.mp h,
    (conjecture_iff_noCycle_and_bounded.mp h).1, (conjecture_iff_noCycle_and_bounded.mp h).2,
    wordDrops_of_conjecture h, conjecture_iff_survivorFree.mp h⟩

/-- **What is proved towards `NoCycle`.**  A positive cycle other than `1 → 2 → 1` has at least
306 odd steps and at least 485 steps in all, lives in a sharp cell, and has no element below
`2 ^ 16`.  (Kernel verification to `2 ^ 16` plus the cycle inequality.  With verification to
`2 ^ 10` alone the bound is 41 odd steps: `nontrivial_cycle_odds_ge_41`.) -/
theorem no_small_cycle {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n)
    (hnt : n ≠ 1 ∧ n ≠ 2) :
    306 ≤ odds k n ∧ 485 ≤ k ∧ (3 : ℤ) ^ odds k n < 2 ^ k ∧ ∀ i : ℕ, 65536 ≤ T^[i] n :=
  ⟨nontrivial_cycle_odds_ge_306 hn hk h hnt, nontrivial_cycle_period_ge_485 hn hk h hnt,
    pos_cycle_sharp hn hk h, cycle_elements_ge reachesOne_below_65536 hn hk h hnt⟩

/-- **What is proved towards `Drops`.**  Every integer above `1` outside 2114 residue classes
modulo `2 ^ 16` falls below itself within 16 steps: 96.77 % of all integers.  The survivor set
of every stage is non-empty, so no stage finishes. -/
theorem sieve_stage_16 :
    (∀ n : ℤ, 1 < n → (n % 2 ^ 16).toNat ∉ survivors 16 → ∃ j, 0 < j ∧ j ≤ 16 ∧ T^[j] n < n) ∧
      (survivors 16).length = 2114 ∧ ∀ K : ℕ, survivors K ≠ [] :=
  ⟨sieve_16, survivors_16_length, survivors_ne_nil⟩

/-- **The barriers.**  The mirror map `3x − 1` has a nontrivial positive cycle; so does the
cousin `5x + 1`; and no bounded number of steps makes every integer drop. -/
theorem barriers :
    (Tm^[3] 5 = 5) ∧ (T5^[7] 13 = 13) ∧
      (∀ K : ℕ, ∃ n : ℤ, 1 < n ∧ ∀ j, j ≤ K → n ≤ T^[j] n) :=
  ⟨mirror_cycles.2.1, cousin_cycles.1, exists_no_drop_within⟩

end Collatz
