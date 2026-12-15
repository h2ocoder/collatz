import Collatz.Attack
import Collatz.Ladder
import Collatz.Circuits
import Collatz.OpenAIAbc
import Collatz.Liouville
import Collatz.OpenAIExponent
import Collatz.SieveMirror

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
#print axioms Collatz.reachesOne_below_1048576
#print axioms Collatz.nontrivial_cycle_elements_ge_1048576
#print axioms Collatz.nontrivial_cycle_odds_ge_2966
#print axioms Collatz.nontrivial_cycle_period_ge_4701
#print axioms Collatz.arith_1048576_fails_at_2966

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

-- The `+1` as energy
#print axioms Collatz.prod_stretch_mul
#print axioms Collatz.prod_cube_le
#print axioms Collatz.totalStretch_cube_le
#print axioms Collatz.iterate_cube_le
#print axioms Collatz.iterate_cube_le_fails_neg_one
#print axioms Collatz.totalStretch_le_one_of_neg
#print axioms Collatz.totalStretch_neg_one
#print axioms Collatz.drop_of_energy
#print axioms Collatz.conjecture_iff_noCycle_and_energyDrops
#print axioms Collatz.bounded_of_energyBounded
#print axioms Collatz.energyBounded_of_bounded
#print axioms Collatz.bounded_iff_energyBounded
#print axioms Collatz.conjecture_iff_noCycle_and_energyBounded
#print axioms Collatz.logb_iterate
#print axioms Collatz.energy_cycle
#print axioms Collatz.energy_le
#print axioms Collatz.T_add_one_of_odd
#print axioms Collatz.prod_stretchEven_mul
#print axioms Collatz.run_of_fifths
#print axioms Collatz.odds_of_two_pow_dvd_succ

-- Copy levels of the sieve
#print axioms Collatz.wordSurvives_add
#print axioms Collatz.parity_flip
#print axioms Collatz.copy_level
#print axioms Collatz.stamp_level
#print axioms Collatz.card_survivorSet_succ_of_emptyOctave
#print axioms Collatz.emptyOctave_5
#print axioms Collatz.survivorSet_six
#print axioms Collatz.mem_survivors_of_wordSurvives
#print axioms Collatz.exists_stamped
#print axioms Collatz.copy_level_iff

-- The staircase on the grid of powers of two and three
#print axioms Collatz.staircase_iff
#print axioms Collatz.conjecture_iff_staircase
#print axioms Collatz.staircase_unique
#print axioms Collatz.staircase_injective
#print axioms Collatz.not_staircase_of_neg
#print axioms Collatz.staircase_seven

-- The Terras–Everett density theorem
#print axioms Collatz.sum_two_pow_ones_words
#print axioms Collatz.countP_not_word_drop_eight_mul
#print axioms Collatz.card_notDropped_eight_mul
#print axioms Collatz.drop_iff_not_mem_notDropped
#print axioms Collatz.terras_everett_count
#print axioms Collatz.almost_all_drop
#print axioms Collatz.terras_everett_density
#print axioms Collatz.terras_everett_count_neg

-- Dropping words: the chain, its uniqueness, the counts
#print axioms Collatz.IsDroppingWord.eq_of_prefix
#print axioms Collatz.existsUnique_factorization
#print axioms Collatz.IsDroppingWord.length_eq_kOf
#print axioms Collatz.dropping_rotation_unique
#print axioms Collatz.sharp_cyclic_word_chain
#print axioms Collatz.exists_dropping_rotation_iff
#print axioms Collatz.isDroppingWord_itin_iff
#print axioms Collatz.stopping_time_of_droppingWord
#print axioms Collatz.droppingCount_eq_ncard
#print axioms Collatz.droppingCount_table
#print axioms Collatz.choose_eq_sum_droppingCount
#print axioms Collatz.droppingCount_recursion
#print axioms Collatz.droppingCount_first_crossing

-- Conditional on Rhin's bound (a hypothesis of each theorem, not an axiom)
#print axioms Collatz.cycle_log_gap_le
#print axioms Collatz.comma_gap_of_rhin
#print axioms Collatz.cycle_min_le_of_rhin
#print axioms Collatz.nontrivial_cycle_of_rhin_of_verified

-- Circuits: Steiner's theorem.  Rhin's bound and the abc inequality are hypotheses, not axioms
#print axioms Collatz.isCircuit_one
#print axioms Collatz.mirror_circuit
#print axioms Collatz.IsCircuit.equation
#print axioms Collatz.IsCircuit.two_pow_le
#print axioms Collatz.IsCircuit.odd_steps_ge
#print axioms Collatz.steiner_of_rhin
#print axioms Collatz.circuit_unique_of_rhin
#print axioms Collatz.circuit_bound_of_abc
#print axioms Collatz.steiner_of_abc

-- OpenAI's effective abc statement (a hypothesis of each theorem, not an axiom)
#print axioms Collatz.OpenAI.naturalInequalityAt_of_explicitAbcBound
#print axioms Collatz.OpenAI.comma_gap_sharp_of_openai
#print axioms Collatz.OpenAI.comma_log_gap_of_logRadicalBound
#print axioms Collatz.OpenAI.odd_step_abc
#print axioms Collatz.OpenAI.odd_step_of_openai
#print axioms Collatz.OpenAI.circuit_bound_of_openai
#print axioms Collatz.OpenAI.circuit_beyond_cutoff_of_openai

-- OpenAI's two-point Chowla statement (a hypothesis of each theorem, not an axiom)
#print axioms Collatz.OpenAI.class_forms_not_proportional
#print axioms Collatz.OpenAI.stepCorr_two_pow_mul
#print axioms Collatz.OpenAI.liouville_class_of_logSaving
#print axioms Collatz.OpenAI.liouville_iterate_average_of_logSaving
#print axioms Collatz.OpenAI.elliott_class_of_affineCorrectedElliott
#print axioms Collatz.OpenAI.log_average_class_of_tao
#print axioms Collatz.OpenAI.liouville_odd_step_of_logSaving
#print axioms Collatz.OpenAI.liouville_mirror_odd_step_of_logSaving
#print axioms Collatz.OpenAI.liouville_cousin_odd_step_of_logSaving

-- An irrationality exponent for log 2 / log 3 (OpenAI family 382; a hypothesis, not an axiom)
#print axioms Collatz.OpenAI.log_gap_ge_of_exponent
#print axioms Collatz.OpenAI.cycle_min_le_of_exponent
#print axioms Collatz.OpenAI.cycle_min_le_of_exponentTwo
#print axioms Collatz.OpenAI.nontrivial_cycle_of_exponent_of_verified

-- Lower-path certificates (S22, written by ChatGPT Astra; compiled here)
#print axioms Collatz.PrimeOrbit.lowerMerge_of_certificates
#print axioms Collatz.PrimeOrbit.conjecture_iff_mergeCoverage
#print axioms Collatz.PrimeOrbit.lowerMerge_iff_inverseFiber
#print axioms Collatz.PrimeOrbit.conjecture_iff_inverseFiberCoverage
#print axioms Collatz.PrimeOrbit.self_observation
#print axioms Collatz.PrimeOrbit.dvd_landing_iff_dvd_start
#print axioms Collatz.PrimeOrbit.lowerMerge_64t15
#print axioms Collatz.PrimeOrbit.lowerMerge_16384t4123

-- Where the sign shows in the lower-path sieve (S25)
#print axioms Collatz.LowerPath.certificates_relation
#print axioms Collatz.LowerPath.steep_abs_lt
#print axioms Collatz.LowerPath.tie_lt_iff
#print axioms Collatz.LowerPath.tie_abs_pos
#print axioms Collatz.LowerPath.tie_abs_neg
#print axioms Collatz.LowerPath.sizeMerge_iff_lowerMerge
#print axioms Collatz.LowerPath.not_sizeMerge_neg_five
#print axioms Collatz.LowerPath.steep_two_sided_and_neg_five_alone
#print axioms Collatz.LowerPath.reaches_of_sizeCoverage
#print axioms Collatz.LowerPath.conjecture_of_coverage_above
#print axioms Collatz.LowerPath.steep_pos
#print axioms Collatz.LowerPath.steep_neg
#print axioms Collatz.LowerPath.reaches_of_coverage_on
#print axioms Collatz.LowerPath.reaches_of_sizeCoverage_neg
#print axioms Collatz.LowerPath.wHigh_wLow_survivors
#print axioms Collatz.LowerPath.tie34_words
#print axioms Collatz.LowerPath.tie34_meet
#print axioms Collatz.LowerPath.tie34_pos
#print axioms Collatz.LowerPath.tie34_neg

-- The assembled map
#print axioms Collatz.equivalent_forms
#print axioms Collatz.energy_forms
#print axioms Collatz.conjecture_of_cst_and_wordDrops
#print axioms Collatz.conjecture_of_cst_and_bounded
#print axioms Collatz.equivalent_forms_of_cst
#print axioms Collatz.necessary_conditions
#print axioms Collatz.no_small_cycle
#print axioms Collatz.sieve_stage_16
#print axioms Collatz.barriers
