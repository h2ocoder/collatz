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
import Collatz.Energy
import Collatz.CopyLevels
import Collatz.Density
import Collatz.Rhin
import Collatz.DroppingWords
import Collatz.Verify
import Collatz.Staircase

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
                                              ⇕       ⇕
                           DivisibilityObstruction   EnergyBounded
                                                     (counts of odd steps only)

      Also:         Conjecture ⇔ NoCycle ∧ EnergyDrops
      Sufficient:   CST ∧ WordDrops ⇒ Conjecture       CST ∧ Bounded ⇒ Conjecture
                    CST ⇒ NoCycle
```

## What is proved about each open statement

* `NoCycle` (no positive cycle but `1 → 2 → 1`).  Proved: the cycle equation, the sign theorem,
  the cycle inequality `3^s < 2^k ≤ (3 + 1/m)^s`, and from it `no_small_cycle`: a nontrivial
  positive cycle has at least 2966 odd steps, at least 4701 steps in all, and no element below
  `2 ^ 20` (Eliahou's method in toy size; `Collatz/SmallCycles.lean` to `2 ^ 16`,
  `Collatz/Verify.lean` to `2 ^ 20`).  Conditional on the abc
  inequality: `Collatz/Abc.lean`.  Conditional on Rhin's bound for linear forms in `log 2` and
  `log 3`: a cycle with `k` steps and `s` odd steps has an element at most `s · k^13.3 / 3`, for
  every `k` at once (`Collatz/Rhin.lean`).  Not proved: that there is none.
* `DivisibilityObstruction` (no parity word has its carry equal to `n > 2` times its gap; this
  repository's conjecture).  Proved: it is equivalent to `NoCycle`, so it is the same problem;
  and it holds for every word of length at most 12 (`Collatz/Divisibility.lean`).
* `Bounded` (no divergent orbit).  Proved: it is equivalent to `EnergyBounded`, a statement
  about how many of the first `k` steps are odd and nothing else (`bounded_iff_energyBounded`).
  The reason is the energy cap: along an orbit that has not repeated a value, the `+1`s have
  multiplied the size by at most the cube root of `2 s + 1` after `s` odd steps
  (`Collatz/Energy.lean`).  So the `+1` cannot make an orbit diverge by what it adds; it could
  only do so by which steps it makes odd.  Also proved: the positive integers that never fall
  below themselves have density zero (Terras 1976, Everett 1977; `Collatz/Density.lean`), which
  says nothing about any single orbit.  Not proved: `Bounded`, for even one divergence-free
  class of integers beyond those already known to reach `1`.
* `CST` (the `+1`s cannot hold an integer up once its word has dropped).  Proved above `3 ^ k`
  (`cst_above`).  Proved, with a drop at step `k` itself, for every `n` whose first `k` iterates
  are distinct when the word has dropped with margin, `(2 s + 1) * 27 ^ s < 8 ^ k`
  (`drop_of_energy`).  Not proved with no margin.
* `Drops` and `WordDrops` (every integer `> 1`, respectively its parity word, drops).  Proved:
  the finite stages of the sieve (`sieve_stage_16`: all but 2114 of the 65536 classes mod
  `2 ^ 16` have dropped within 16 steps), and how one stage of the word-level sieve grows into
  the next: stage `K + 1` is stage `K` drawn twice exactly when no power of three lies between
  `2 ^ K` and `2 ^ (K + 1)` (`copy_level_iff` in `Collatz/CopyLevels.lean`).  Not proved: that
  every integer leaves some stage.  The survivor sets are never empty.
* The conjecture is also the statement that every positive integer has a *staircase* on the grid
  of numbers `2 ^ a * 3 ^ b` (`conjecture_iff_staircase` in `Collatz/Staircase.lean`).  That is
  the certificate theorem read as a representation; it is a restatement.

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

/-- **The `+1` as energy: three more exact statements** (`Collatz/Energy.lean`).  The conjecture
is equivalent to "no nontrivial cycle, and every parity word eventually drops with the margin
`(2 s + 1) * 27 ^ s < 8 ^ k`"; it is equivalent to "no nontrivial cycle, and every orbit's words
stay within a constant of that margin"; and boundedness of all orbits is equivalent to the
latter condition on words.  In each, the half that is not `NoCycle` mentions only the number of
odd steps.  All of these are open. -/
theorem energy_forms :
    (Conjecture ↔ NoCycle ∧ EnergyDrops) ∧ (Conjecture ↔ NoCycle ∧ EnergyBounded) ∧
      (Bounded ↔ EnergyBounded) :=
  ⟨conjecture_iff_noCycle_and_energyDrops, conjecture_iff_noCycle_and_energyBounded,
    bounded_iff_energyBounded⟩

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

/-- Necessary: each of these open statements follows from the conjecture.
(`DivisibilityObstruction` does too, by `equivalent_forms`.  Whether the conjecture implies `CST`
is not known to us.) -/
theorem necessary_conditions (h : Conjecture) :
    Drops ∧ CommaBeatsCarry ∧ NoCycle ∧ Bounded ∧ WordDrops ∧ SurvivorFree ∧
      EnergyDrops ∧ EnergyBounded :=
  ⟨conjecture_iff_drops.mp h, conjecture_iff_commaBeatsCarry.mp h,
    (conjecture_iff_noCycle_and_bounded.mp h).1, (conjecture_iff_noCycle_and_bounded.mp h).2,
    wordDrops_of_conjecture h, conjecture_iff_survivorFree.mp h,
    energyDrops_of_conjecture h, (conjecture_iff_noCycle_and_energyBounded.mp h).2⟩

/-- **What is proved towards `NoCycle`.**  A positive cycle other than `1 → 2 → 1` has at least
2966 odd steps and at least 4701 steps in all, lives in a sharp cell, and has no element below
`2 ^ 20`.  (Kernel verification to `2 ^ 20` plus the cycle inequality; `Collatz/Verify.lean`.
With verification to `2 ^ 16` the bounds are 306 and 485, and with `2 ^ 10` alone 41 odd steps:
`nontrivial_cycle_odds_ge_306`, `nontrivial_cycle_odds_ge_41`.) -/
theorem no_small_cycle {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n)
    (hnt : n ≠ 1 ∧ n ≠ 2) :
    2966 ≤ odds k n ∧ 4701 ≤ k ∧ (3 : ℤ) ^ odds k n < 2 ^ k ∧ ∀ i : ℕ, 1048576 ≤ T^[i] n :=
  ⟨nontrivial_cycle_odds_ge_2966 hn hk h hnt, nontrivial_cycle_period_ge_4701 hn hk h hnt,
    pos_cycle_sharp hn hk h, nontrivial_cycle_elements_ge_1048576 hn hk h hnt⟩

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
