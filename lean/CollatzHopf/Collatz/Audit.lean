import Collatz.Attack
import Collatz.Ladder

/-!
# Axiom audit

Elaborating this file prints, for every headline theorem of the library, the axioms it depends
on.  The expected output is the three standard axioms of Lean/Mathlib and nothing else:
`propext`, `Classical.choice`, `Quot.sound` (or "does not depend on any axioms").

In particular `sorryAx` must not appear (nothing is left unproved), and `Lean.ofReduceBool` must
not appear (no `native_decide`: every computation is checked by the kernel itself).

The conjecture itself, and the open statements `NoCycle`, `Bounded`, `CST`, `WordDrops`, are
*definitions* of propositions.  They are not asserted anywhere.

CI (`.github/workflows/lean.yml`) fails if this output contains anything else.
-/

-- The orbit formula and the comma
#print axioms Collatz.orbit_formula
#print axioms Collatz.two_pow_ne_three_pow
#print axioms Collatz.drop_ratio_window
#print axioms Collatz.iterate_add_two_pow_mul

-- Cycles
#print axioms Collatz.drop_iff
#print axioms Collatz.fixed_iff
#print axioms Collatz.cycle_equation
#print axioms Collatz.pos_cycle_sharp
#print axioms Collatz.neg_cycle_flat
#print axioms Collatz.cycle_neg_seventeen
#print axioms Collatz.tempered_fifths_close
#print axioms Collatz.cycle_inequality
#print axioms Collatz.cycle_elements_ge
#print axioms Collatz.reachesOne_below_1024
#print axioms Collatz.nontrivial_cycle_odds_ge_41
#print axioms Collatz.reachesOne_below_65536
#print axioms Collatz.nontrivial_cycle_odds_ge_306
#print axioms Collatz.nontrivial_cycle_period_ge_485

-- Reformulations of the conjecture
#print axioms Collatz.conjecture_iff_drops
#print axioms Collatz.conjecture_iff_commaBeatsCarry
#print axioms Collatz.conjecture_iff_noCycle_and_bounded
#print axioms Collatz.conjecture_iff_survivorFree
#print axioms Collatz.conjecture_of_cst_of_wordDrops
#print axioms Collatz.noCycle_of_cst
#print axioms Collatz.noCycle_iff_divisibilityObstruction

-- The divisibility criterion
#print axioms Collatz.word_cycle_iff_dvd
#print axioms Collatz.no_nontrivial_cycle_period_le_12
#print axioms Collatz.no_cycle_in_cell_8_5
#print axioms Collatz.flat_divisibility_succeeds

-- Words and integers
#print axioms Collatz.coef_lt_of_drop
#print axioms Collatz.carry_le
#print axioms Collatz.drop_of_coef_of_large
#print axioms Collatz.word_drop_time_eq_kOf
#print axioms Collatz.stopping_time_of_large

-- The sieve
#print axioms Collatz.drop_of_class
#print axioms Collatz.drops_of_not_survivor
#print axioms Collatz.survivors_10_length
#print axioms Collatz.survivors_length_table
#print axioms Collatz.sieve_16
#print axioms Collatz.survivors_ne_nil

-- Barriers
#print axioms Collatz.Tm_eq_neg_T_neg
#print axioms Collatz.mirror_noCycle_false
#print axioms Collatz.cousin_cycles
#print axioms Collatz.exists_no_drop_within

-- The ladder lemma
#print axioms Collatz.droppingStart_unique
#print axioms Collatz.piece_between_records

-- Conditional on the abc inequality (a hypothesis of each theorem, not an axiom)
#print axioms Collatz.comma_gap_sharp
#print axioms Collatz.comma_gap_flat
#print axioms Collatz.irrational_logb_two_three

-- The assembled map
#print axioms Collatz.equivalent_forms
#print axioms Collatz.conjecture_of_cst_and_wordDrops
#print axioms Collatz.conjecture_of_cst_and_bounded
#print axioms Collatz.equivalent_forms_of_cst
#print axioms Collatz.necessary_conditions
#print axioms Collatz.no_small_cycle
#print axioms Collatz.sieve_stage_16
#print axioms Collatz.barriers
