# CollatzHopf — Lean 4 / Mathlib formalisation

Formal statements accompanying `docs/Explorations/Hopf Fibration.md` and the paper draft in
`my-writings/2026-hopf-dropping-classes/`.

| File | Contents |
|------|----------|
| `CollatzHopf/Dropping.lean` | Collatz `step`, fuelled `droppingDest`; `droppingDest 3 = 2`, `droppingDest 27 = 23` by `decide`. |
| `CollatzHopf/Hopf.lean` | Hopf map `h(z₁,z₂) = (2 z₁ conj z₂, ‖z₁‖² − ‖z₂‖²)`; orbital triple is Pythagorean; the real-slice lift `(n,d)/√(n²+d²)` lies on `S³`; **Hopf identity** `h = ((2nd)/c, (n²−d²)/c)`; `h` is constant along `θ ↦ e^{iθ}(z₁,z₂)`. |
| `CollatzHopf/Pencil.lean` | Stopping point `S(n)`, pencil point `F = C·G(m)`; `F ⊥ (m−1, m)`; `F ∈ L`; **pencil theorem** `F·(F − S(n)) = 0` and its centre/radius form; `|F|² = C²/(2m²−2m+1)`; pencil points of a class are collinear; `F = (3/10, 1/10)` for Class 3. |
| `CollatzHopf/Pythagorean.lean` | The norm forms `Q λ n d = n² + λnd + d²`: `λ² − 4 < 0 ↔ λ ∈ {−1, 0, 1}` (the three positive-definite cases, i.e. the norm forms of ℤ[i] and ℤ[ω]), and `Q (±2) = (n ± d)²`. The reduction: `q² Q λ n d = A n² + B n + c²` (multiplicative form, hypothesis `q*d = p*n + c`), the completed square, and the discriminant identity `B² − 4Ac² = c²q²(λ²−4)`. **`vacuous_congruence`**: `q²(W₀² − c²(λ²−4)) = 4A·q²Q λ ρ d̃(ρ)` given `q W₀ = 2Aρ + B` — the congruence never obstructs. Plus `5n² ≠ m²` (even `n` never lift), `4^i − 1 = 3^b ⇒ i = 1`, Set₃ has no lift (`25n² + 6n + 1 ≠ y²` for `n ≥ 1`), and `241145955² + 135644600² = 276678205²` with `droppingDest 241145955 = 135644600` by kernel computation. |

## Build

```
cd lean/CollatzHopf
lake exe cache get   # once, fetches Mathlib oleans
lake build
```

Toolchain and Mathlib version are pinned in `lean-toolchain` / `lakefile.toml`.
Not formalised: the classical facts about the Hopf fibration (fibres are great circles, pairwise
linking number 1), the countable-base triviality lemma, the Pythagorean-triple step of the
"D is a square only for Set₃" lemma, and the Pell orbit-periodicity theorem.

## MirrorMap — the Fibonacci age law

Second library in this package (`lake build MirrorMap`), accompanying
`research/investigate-pinball-analogy/paper/fibonacci-age-law.tex` (branch
`feature/SCRUM-30_InvestigatePinballAnalogy`).

| File | Contents |
|------|----------|
| `MirrorMap/Basic.lean` | Mirror map `G q d e` (`c = d - e = ±1`, `q` odd `≥ 3`): `lt_G`, `G_injective`, `range_G` (Proposition 1), `valuation_transfer` (Proposition 2). |
| `MirrorMap/AgeLaw.lean` | `Aged t m` = `m` is in the image of `G^t` (`aged_iff_iterate`); `no_BB`; `aged_mod` (depends only on `m mod 2q^t`); **`age_law`**: exactly `fib (t+3)` residues mod `2q^t` have age `≥ t`; `mirror_age_law` for `q = 3`, `c = -1`. |
| `MirrorMap/Dual.lean` | Terras map `T`; `four_mod_six_iff_double_halving` (Reyes Jiménez v3, Remark 4.9); `not_pointwise`. |

Not formalised: every BB-free word occurs, natural density, mean age `11/10`, the
Terras–Everett bijection (proved in the `PoSW` library below, as a corollary of the certificate
theorem), and the `2^60` / `2·3^36` searches.

## PoSW — the Certificate Theorem

Third library (`lake build PoSW`), accompanying `research/proof-of-sequential-work/`.

| File | Contents |
|------|----------|
| `PoSW/Certificate.lean` | Terras map `T` on `ℤ`, itinerary `itin`, constant `cc`; **`certificate`**: `3^(ones v)·n + cc v = 2^(len v)·y ↔ itin (len v) n = v ∧ T^[len v] n = y` (holds on all of `ℤ`; no use of the Collatz conjecture); `accepts_true` / `accepts_sound` (completeness and soundness of the verifier predicate); `cc_append` and `compose` (the monoid rule: certificates of consecutive segments compose); `itin_eq_iff_modEq` (Terras: `itin k n = itin k m ↔ n ≡ m [ZMOD 2^k]`); `exists_itin` (every bit list occurs, so `ℤ/2^k → {0,1}^k` is a bijection); `itin_iff_dvd` (planted puzzles); `until_one`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. |

## Collatz — a systematic attack on the conjecture, with every gap named

Fourth library (`lake build Collatz`), accompanying `docs/Explorations/Lean Attack on Collatz.md`
(SCRUM-103). **The conjecture is not proved.** The library states it, proves exact
reformulations, machine-checks the partial results that bear on it, and records each place
where the attempt stops as a named proposition. No `sorry`, no added axioms.

| File | Contents |
|------|----------|
| `Collatz/Basic.lean` | `odds k n`, `carry k n`; **`orbit_formula`**: `3^odds · n + carry = 2^k · T^k n` on all of `ℤ`; positivity and sign preservation; `cc_nonneg`. |
| `Collatz/Comma.lean` | **`two_pow_ne_three_pow`** (the comma is never 1); `kOf s = ⌈s log₂ 3⌉`; **`drop_ratio_window`**: `1/2 < 3^s / 2^kOf(s) < 1` (bit destruction). |
| `Collatz/Cycle.lean` | `iterate_add_two_pow_mul` (`k` steps read the low `k` bits); the trichotomy `drop_iff` / `fixed_iff` / `rise_iff`; `cycle_equation`; **sign theorem** `pos_cycle_sharp`, `neg_cycle_flat`; `drop_of_class`; the cycles of `1`, `-1`, `-5`, `-17` by kernel computation. |
| `Collatz/Temperament.lean` | `prod_temper_mul`, **`tempered_fifths_close`** (on a cycle `∏ (3 + 1/x) = 2^k` over the odd elements); **`cycle_inequality`**: `3^s < 2^k` and `2^k · m^s ≤ (3m+1)^s` (Crandall, Eliahou). |
| `Collatz/Statement.lean` | `Conjecture`, `Drops`, `CommaBeatsCarry`; **`conjecture_iff_drops`**, **`conjecture_iff_commaBeatsCarry`**. |
| `Collatz/Divergence.lean` | `NoCycle`, `Bounded`; **`conjecture_iff_noCycle_and_bounded`** (pigeonhole). |
| `Collatz/Stopping.lean` | `coef_lt_of_drop`, `carry_le`, **`drop_of_coef_of_large`** (above `3^k` a word drop is an integer drop); `CST`, `WordDrops`; `conjecture_of_cst_of_wordDrops`. |
| `Collatz/CstCycles.lean` | **`noCycle_of_cst`**: Terras's coefficient stopping time conjecture rules out nontrivial cycles. |
| `Collatz/Spectrum.lean` | **`word_drop_time_eq_kOf`** (`k = ⌈s log₂ 3⌉` at a first word drop at step `k ≥ 2`, which covers every odd `n`); `stopping_time_of_large`. |
| `Collatz/Sieve.lean` | `survivors K`; **`drops_of_not_survivor`**; `survivors_length_table` (survivor counts for `K = 0 … 16` by kernel computation: OEIS A076227); **`sieve_16`** (all but 2114 of the 65536 classes mod `2^16` drop within 16 steps); `survivors_ne_nil`; `conjecture_iff_survivorFree`. |
| `Collatz/SmallCycles.lean` | `cycle_elements_ge`, `odds_ge_of_verified`; kernel verification that every `n < 2^16` reaches `1` (`reachesOne_below_65536`, no `native_decide`); **`nontrivial_cycle_odds_ge_306`**, `nontrivial_cycle_period_ge_485` (and `nontrivial_cycle_odds_ge_41` from verification to `2^10`). Eliahou's method in toy size. |
| `Collatz/Divisibility.lean` | **`word_cycle_iff_dvd`** (Böhm–Sontacchi: a word carries a positive cycle iff its gap `2^k − 3^s` is positive and divides its carry); `DivisibilityObstruction`; **`noCycle_iff_divisibilityObstruction`**; `no_nontrivial_cycle_period_le_12` (all 8190 non-empty words, kernel computation); `no_cycle_in_cell_8_5` (gap 13); `flat_divisibility_succeeds` (the cycles at −5, −17). |
| `Collatz/Abc.lean` | The abc inequality **as a hypothesis** (transcribed from L. Alpöge's `statements_only` release, December 2026, where it is stated without proof): `comma_gap_sharp`, `comma_gap_flat`, and bounds on a cycle's smallest element; `irrational_logb_two_three`. |
| `Collatz/Barriers.lean` | The mirror `3x − 1` is `T` on the negatives and has three cycles; `5x + 1` has cycles; **`exists_no_drop_within`** (no bounded number of steps suffices). |
| `Collatz/Ladder.lean` | `droppingStart_unique`, `piece_between_records` (the ladder lemma of *Cycles as Temperaments*). |
| `Collatz/Energy.lean` | The `+1` as energy. `stretch`, `totalStretch`; **`prod_stretch_mul`** (the ledger: `3^s · stretch · n = 2^k · T^k n`), `logb_iterate` (height = word drift + energy), `energy_cycle` (on a cycle the energy is the comma). **`totalStretch_cube_le`** / `energy_le` / `iterate_cube_le` (the cap: while the iterates are distinct, `(total stretch)³ ≤ 2s + 1`), `totalStretch_le_one_of_neg`, `totalStretch_neg_one` (on the negative side the `+1` removes size, and at −1 the total stretch is `(2/3)^k`; the cap does not tell `n` from `−n`). **`drop_of_energy`** (a word drop with margin `(2s+1)·27^s < 8^k` is a drop at step `k`, for every positive `n` whose first `k` iterates are distinct). `EnergyDrops`, `EnergyBounded`; **`conjecture_iff_noCycle_and_energyDrops`**, **`bounded_iff_energyBounded`**. The coordinate `n + 1`: `T_add_one_of_odd` (an odd step is exactly `×3/2`), `run_of_fifths`, `odds_of_two_pow_dvd_succ`, `prod_stretchEven_mul` (the second ledger). |
| `Collatz/CopyLevels.lean` | How one stage of the word-level sieve (a box is marked when its parity word has dropped) grows into the next. `WordSurvives`, `EmptyOctave`; `wordSurvives_add` (period `2^K`), `parity_flip`; **`copy_level`**, **`copy_level_iff`** (stage `K + 1` is stage `K` drawn twice exactly when no power of three lies in `[2^K, 2^(K+1))`), **`stamp_level`**, `exists_stamped`, `card_survivorSet_succ_of_emptyOctave`; `emptyOctave_2`, `_5`, `_8`, `_10`, `_13`, `_16`; `survivorSet_five`, `survivorSet_six` by kernel computation; `mem_survivors_of_wordSurvives`. Classical (Terras; OEIS A076227, A100982). |
| `Collatz/Density.lean` | **`terras_everett_density`**: the positive integers that never fall below themselves have upper density zero (Terras 1976, Everett 1977), by integer arithmetic only. `sum_two_pow_ones_words` (`∑ 2^ones = 3^K`), `countP_not_word_drop_eight_mul` (at most a `(6561/8192)^j` share of words of length `8j` have not dropped), `drop_iff_not_mem_notDropped`, `terras_everett_count`, `almost_all_drop`; `terras_everett_count_neg` (the same count holds on the negative integers, where cycles exist). |
| `Collatz/Rhin.lean` | Rhin's 1987 bound `|u₀ + u₁ log 2 + u₂ log 3| ≥ H^(−13.3)` **as a hypothesis** (`RhinBound`, transcribed from quotations of it; not formalized). `cycle_log_gap_le` (unconditional: `k log 2 − s log 3 ≤ s/(3m)` on a cycle above `m`), `comma_gap_of_rhin`, **`cycle_min_le_of_rhin`** (a cycle with `k` steps, `s` of them odd, has an element that is at most `s·k^13.3/3`, for every `k` at once), `nontrivial_cycle_of_rhin_of_verified`. |
| `Collatz/DroppingWords.lean` | Dropping words (parity words whose multiplier is below 1 at the end and at no earlier prefix). `IsDroppingWord.eq_of_prefix` (prefix-free); **`existsUnique_factorization`** (every word is, in one way only, a chain of dropping words plus an undropped remainder); `dropping_rotation_unique`; **`sharp_cyclic_word_chain`** (a sharp cyclic word is a chain of dropping words, uniquely up to rotation); `exists_dropping_rotation_iff`; `isDroppingWord_itin_iff`; `droppingCount_table` (1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045 for `s = 0 … 13`, kernel computation; OEIS A100982 from `s = 1`); **`droppingCount_recursion`**, `droppingCount_first_crossing`. |
| `Collatz/Verify.lean` | Kernel verification that every `n < 2^20` reaches `1` (`reachesOne_below_1048576`; sixteen blocks of 65536 integers; in each, the 16384 members that are 3 mod 4 are packed into one natural number so that one Terras step on all of them is seven big-number operations; about 5 s of kernel time, no `native_decide`). **`nontrivial_cycle_odds_ge_2966`**, `nontrivial_cycle_period_ge_4701`, `nontrivial_cycle_elements_ge_1048576`; `arith_1048576_fails_at_2966` (2966 is the best this range gives). |
| `Collatz/Staircase.lean` | The integer on the grid of numbers `2^a·3^b`. `Staircase n`: a parity word `v` with `3^s·n + cc v = 2^k`, the carry `cc v` being a sum of grid points that step right and down. **`staircase_iff`** (an integer has a staircase exactly when it reaches 1), **`conjecture_iff_staircase`**, `staircase_unique`, `staircase_injective` (the word, that is the staircase with its corner `2^k`, determines the integer), `staircase_points_shared` (the points alone do not: 5 and 21), `staircase_seven` (`3^5·7 + (81 + 54 + 36 + 48 + 128) = 2^11`). A restatement of the certificate theorem (Terras 1976; Böhm and Sontacchi 1978), not a step towards a proof. |
| `Collatz/PrimeOrbit.lean` | Lower-path certificates (S22 of `research/orbits-on-spec-z`; written by ChatGPT Astra, compiled 15 December 2026). `LowerMerge n`: a smaller positive start whose path meets the path of `n`. `lowerMerge_of_certificates`, **`conjecture_iff_mergeCoverage`** and `conjecture_iff_inverseFiberCoverage` (the conjecture restated, not a weaker problem), `lowerMerge_iff_inverseFiber`, `self_observation`, `dvd_landing_iff_dvd_start`, and two residue classes struck out for every member (`lowerMerge_64t15`, `lowerMerge_16384t4123`). The sieve itself is Barina's (2025). |
| `Collatz/SieveMirror.lean` | Where the sign shows in that sieve (S25). `certificates_relation`; **`steep_abs_lt`** (above the constant term a steeper path gives a start smaller in size, for negative `n` as for positive `n`), `steep_pos`, `steep_neg` (there the partner has the sign of `n`); **`tie_lt_iff`** (equal length and equal odd steps: the start with the larger carry is the smaller integer), `tie_abs_pos`, `tie_abs_neg`; `SizeMerge`, `sizeMerge_iff_lowerMerge`, **`not_sizeMerge_neg_five`** (no start smaller in size merges with `-5`), `steep_two_sided_and_neg_five_alone` (those two facts stated together); **`reaches_of_coverage_on`** (coverage above a bound on a set of starts, plus a finite check, gives "every orbit enters `P`"), applied in `reaches_of_sizeCoverage` (all non-zero starts) and `reaches_of_sizeCoverage_neg` (the negative side alone); `conjecture_of_coverage_above` (the positive side, same shape, its own induction); two words that have not dropped and that tie at depth 34: `wHigh_wLow_survivors`, `tie34_words`, **`tie34_meet`**, `tie34_pos` (on the positive side the word with the smaller carry gets the smaller partner), `tie34_neg` (on the negative side the other word does). That no two such words tie before depth 34 is a computation of S25, not a Lean theorem. |
| `Collatz/Attack.lean` | The map: `equivalent_forms`, `energy_forms`, `equivalent_forms_of_cst`, `necessary_conditions`, `conjecture_of_cst_and_wordDrops`, `conjecture_of_cst_and_bounded`, **`no_small_cycle`** (at least 2966 odd steps, 4701 steps, no element below `2^20`), `sieve_stage_16`, `barriers`. |
| `Collatz/Audit.lean` | `#print axioms` for every headline theorem. |

Open, and stated exactly in the library: `Conjecture`, `Drops`, `CommaBeatsCarry`, `NoCycle`, `Bounded`, `CST`, `WordDrops`, `SurvivorFree`, `DivisibilityObstruction`, `EnergyDrops`, `EnergyBounded`.
Not formalised: Baker–Rhin lower bounds for `|2^k − 3^s|` (not in Mathlib; Rhin's bound appears
only as the hypothesis `RhinBound`), the circular recursion for the dropping-word counts, the
comma comb.

Numerical cross-checks of the headline statements, on positive and negative integers:
`tests/test_lean_statements.py` and `tests/test_lean_energy.py`, `test_lean_copy_levels.py`,
`test_lean_density.py`, `test_lean_rhin.py`, `test_lean_dropping_words.py`,
`test_lean_verify.py`, `test_lean_staircase.py`, `test_lean_sieve_mirror.py`.

Two checks guard the "no `sorry`, no added axioms" claim, and CI runs both
(`.github/workflows/lean.yml`): `Collatz/Audit.lean` prints the axioms of the 180 headline
theorems, and `python scripts/check_sources.py` scans all four libraries for `sorry`, `admit`,
axiom declarations and `native_decide` outside comments.

### Building in a second worktree without a second copy of Mathlib

`.lake` is 7 GB. In another worktree, make `.lake/packages` a junction to the main checkout's and
compile single files directly while iterating; the first `lake build` there re-checks 9,000
dependency traces and takes several minutes.

```
New-Item -ItemType Junction -Path lean\CollatzHopf\.lake\packages -Target <main checkout>\lean\CollatzHopf\.lake\packages
cd lean/CollatzHopf
lake env lean -o .lake/build/lib/lean/Collatz/Basic.olean Collatz/Basic.lean
```

Never run `lake update`, `lake clean` or `lake exe cache get` through the junction.
