---
tags: [lean, formalization, cycles, comma, bit-destruction, status]
created: 2026-12-08
---

# Lean Attack on Collatz

**Question.** Can we formalize a proof of the Collatz conjecture in Lean, using the results in this repository?

**Answer.** No, and this note says exactly why not. What we can do, and did, is state the conjecture in Lean, prove a set of exact reformulations of it, machine-check the partial results that bear on it, and name each place where the attempt stops as a precise open statement. Nothing in the Lean library rests on `sorry` or on an added axiom.

If you want the gap in pictures first, go to [[#Where the gap is, in three pictures]]. For what the `+1` contributes, measured exactly, go to [[#The +1 as energy]].

Code: `lean/CollatzHopf/Collatz/` (24 files, about 445 theorems and lemmas, on top of the certificate theorem in `PoSW/Certificate.lean`). Numerical cross-checks of the headline statements, on positive and negative integers: the eight files `tests/test_lean_*.py` (452 tests). Ticket: SCRUM-103.

## The map

Every arrow is a theorem checked by the Lean kernel. Every box is a statement about the Terras map `T` (halve an even number; send an odd `n` to `(3n+1)/2`).

```
                     Conjecture  (every positive integer reaches 1)
      ┌─────────────────┬──────────┴──────────┬───────────────────┐
      ⇕                 ⇕                     ⇕                   ⇕
    Drops        CommaBeatsCarry      NoCycle ∧ Bounded      SurvivorFree
                                          ⇕        ⇕
                       DivisibilityObstruction    EnergyBounded  (counts of odd steps only)

    Also:        Conjecture ⇔ NoCycle ∧ EnergyDrops
    Sufficient:  CST ∧ WordDrops ⇒ Conjecture      CST ∧ Bounded ⇒ Conjecture
                 CST ⇒ NoCycle
```

| Statement | In words | Status |
|---|---|---|
| `Conjecture` | Every positive integer reaches 1. | Open |
| `Drops` | Every integer above 1 eventually falls below itself. | Open; equivalent (classical) |
| `CommaBeatsCarry` | For every `n > 1` there is a `k` with `carry < n·(2^k − 3^s)`. | Open; equivalent (the exact form of "bit destruction") |
| `NoCycle` | No positive cycle except 1 → 2 → 1. | Open |
| `Bounded` | No positive orbit grows without bound. | Open; equivalent to `EnergyBounded` |
| `EnergyBounded` | Along every positive orbit, `(2s + 1)·27^s ≤ C·8^k` for some constant `C`. Only the count of odd steps appears. | Open; equivalent to `Bounded` |
| `EnergyDrops` | For every `n > 1` some `k` has `(2s + 1)·27^s < 8^k`: the word drops with a margin. | Open; with `NoCycle`, equivalent to the conjecture |
| `CST` | Once the parity word has dropped, the integer has dropped (Terras's coefficient stopping time conjecture). | Open; proved for `n ≥ 3^k`. With the margin above, a drop at step `k` itself is proved for every `n` whose first `k` iterates are distinct |
| `WordDrops` | The parity word of every integer above 1 eventually drops. | Open; implied by the conjecture |
| `SurvivorFree` | Every integer above 1 leaves some stage of the residue sieve. | Open; equivalent |
| `DivisibilityObstruction` | No parity word has its carry equal to `n > 2` times its gap `2^k − 3^s`. | Open; equivalent to `NoCycle` |

Here `s` is the number of odd steps among the first `k`, and `carry` is the accumulated effect of the `+1`s. The whole library rests on one identity, which holds for every integer, negative ones included:

    3^s · n + carry = 2^k · T^k(n)                 (orbit_formula)

## The comma and bit destruction are the same thing

`k` steps with `s` odd ones multiply by `3^s / 2^k`, give or take the `+1`s. The **comma** of the cell `(k, s)` is `2^k / 3^s`: in the music reading of the *Orbits as Scales* vault (`research/orbits-as-scales/`, on `main`), the interval by which `s` fifths miss `k − s` octaves. **Bit destruction** ([[Bit Destruction Bound]]) is the base-2 logarithm of the comma at `k = ⌈s·log₂3⌉`.

| Lean theorem | What it says | Known? |
|---|---|---|
| `two_pow_ne_three_pow` | `2^k ≠ 3^s`: the comma is never 1. Bit destruction is never zero. | Antiquity |
| `drop_ratio_window` | At `k = ⌈s·log₂3⌉` the ratio `3^s/2^k` lies strictly between 1/2 and 1. | Elementary |
| `irrational_logb_two_three` | `log₂3` is irrational. | Elementary |
| `iterate_add_two_pow_mul` | `k` steps read exactly the low `k` bits of `n`; the rest passes through multiplied by `3^s`. | Terras 1976 |
| `word_drop_time_eq_kOf` | At a first word drop at step `k ≥ 2` (every odd `n`), `k = ⌈s·log₂3⌉`. This is the repo's "odd stopping time spectrum". | Terras 1976 |

Lean states these in integer form: for `s ≥ 1`, `kOf s` is the least `k` with `3^s < 2^k`, and the theorems say `2^(k−1) < 3^s < 2^k`. The real number `β(s)` is never defined in the library.

## Why bit destruction does not rule out cycles, and what it does give

The hope was: every block of steps destroys a positive amount of information, so nothing can come back to where it started. The formalization shows where this breaks.

**The trichotomy** (`drop_iff`, `fixed_iff`, `rise_iff`). After `k` steps, `n` has fallen, returned, or risen exactly as `n·(2^k − 3^s)` is above, equal to, or below `carry`. A cycle is the case of equality. Bit destruction says `2^k − 3^s ≠ 0`. It says nothing about whether the carry can match it.

**The sign theorem** (`pos_cycle_sharp`, `neg_cycle_flat`). A positive cycle needs `3^s < 2^k`; a negative cycle needs `2^k < 3^s`. And negative cycles exist: the kernel checks `T^1(−1) = −1`, `T^3(−5) = −5`, `T^11(−17) = −17`. Every general lemma about the comma holds on the negative side too. So no argument that uses only those lemmas can prove there are no positive cycles. This is the −1 test of the *Orbits as Scales* vault, now machine-checked.

**What is true: the cycle inequality** (`cycle_inequality`). A positive cycle with `k` steps, `s` odd steps and smallest element `m` satisfies

    3^s  <  2^k  ≤  (3 + 1/m)^s        that is,     1 < comma ≤ (1 + 1/(3m))^s.

The comma has to be absorbed by the `+1`s, and `s` odd steps at elements of size at least `m` can absorb at most `(1 + 1/(3m))^s`. In the words of *Cycles as Temperaments* (same vault): the tempered fifths must close on octaves (`tempered_fifths_close`), and large notes temper very little. This is the inequality behind Crandall (1978) and Eliahou (1993).

**The theorem it yields** (`no_small_cycle`; parts: `nontrivial_cycle_odds_ge_2966`, `nontrivial_cycle_period_ge_4701`, `reachesOne_below_1048576`). A positive cycle other than 1 → 2 → 1 has at least **2966 odd steps**, at least **4701 steps** in all, and no element below 2^20. (The first version of this branch had 306, 485 and 2^16; those theorems are still there.)

How: the Lean kernel itself verifies that every integer below 2^20 reaches 1 (`Collatz/Verify.lean`: about 5 seconds of kernel time, no `native_decide`), so every element of a nontrivial cycle is at least 2^20; then no cell with fewer than 2966 odd steps has a comma small enough to be absorbed. The check packs the 16384 members of a block of 65536 that are 3 mod 4 into one natural number, so that one Terras step on all of them is seven big-number operations; the other residues fall below themselves within two steps. With verification to 2^16 the bound is 306 (`nontrivial_cycle_odds_ge_306`, 22 seconds by the plain method), and to 2^10 it is 41 (`nontrivial_cycle_odds_ge_41`). The bound fails first at 41 and 306 because 65/41 and 485/306 are continued-fraction convergents of `log₂3`: that is where the comma is smallest. At 2^20 it fails first at 2966, which is 306 plus four times 665, with 4701/2966 an intermediate fraction of the same expansion. Unconditional, no axioms beyond the standard three. It is Eliahou's method in toy size: he had verification to 2^40 and got 17,087,915 elements.

**What would finish it, and why we cannot.** The bound grows with the verification limit and never becomes "no cycles". For that one needs a lower bound on the comma for every cell, `2^k − 3^s > 2^k / k^C` (Baker's theorem; Rhin 1987), which is not in Mathlib, and then an argument that handles all sizes at once, which nobody has.

## The divisibility obstruction is the no-cycles problem

The repo's *Divisibility Obstruction Conjecture* (`docs/plans/path-to-proof.md`) says the gap `2^k − 3^s` never divides the carry of a parity word, apart from the trivial cycle. `Collatz/Divisibility.lean` pins down its exact logical status.

| Lean theorem | What it says |
|---|---|
| `word_cycle_iff_dvd` | A parity word with an odd step is the itinerary of a positive cycle point exactly when its gap is positive and divides its carry. (Böhm and Sontacchi, 1978.) |
| `noCycle_iff_divisibilityObstruction` | "No word has carry = `n` × gap with `n > 2`" is **equivalent** to `NoCycle`. |
| `no_nontrivial_cycle_period_le_12` | The obstruction holds for all 8,190 non-empty words of length at most 12, by kernel computation. |
| `no_cycle_in_cell_8_5` | The cell with gap 13 holds no cycle: 13 divides the carry of none of its 56 words ("no 13-step cycle"). |
| `flat_divisibility_succeeds` | On the flat side the divisibility *does* happen: the cycles at −5 and −17 are solutions, with gaps −1 and −139. |

So the obstruction is a restatement of the no-cycles problem, in both directions. It is not a route around it.

The old roadmap called the cycle question closed. For the cell `(41, 65)` it reported an exhaustive search; `no_small_cycle` now excludes that cell, the cell `(306, 485)`, and every other cell with fewer than 2966 odd steps, by a machine-checked proof. The roadmap's own argument for `(306, 485)` and beyond compared the number of words with the size of the gap. That is an expected count, and an expected count below 1 is not a proof that the count is 0. Cycles with 2966 or more odd steps are not excluded. The roadmap now carries a correction.

## The second split: words and integers

A **word drop** at step `k` means `3^s < 2^k`: the pure fifths-and-octaves multiplier is below 1. It depends only on the parity word.

| Lean theorem | What it says |
|---|---|
| `coef_lt_of_drop` | An integer drop is a word drop. |
| `carry_le` | `carry ≤ 2^(k−s)·(3^s − 2^s)`. |
| `drop_of_coef_of_large` | For `n ≥ 3^k`, a word drop is an integer drop. |
| `stopping_time_of_large` | For `n ≥ 3^k`, the stopping time is the coefficient stopping time. |
| `conjecture_of_cst_of_wordDrops` | `CST` and `WordDrops` together give the conjecture. |
| `noCycle_of_cst` | `CST` alone rules out nontrivial cycles. |
| `equivalent_forms_of_cst` | Given `CST`, the conjecture is equivalent to `WordDrops`, and also to `Bounded`. So `CST` is enough to identify the word-level problem with the integer-level one. It is not known to be necessary. |
| `neg_one_never_word_drops` | At the cycle −1 the word never drops. |

This corrects a claim the repo has made loosely: "a dropping class is a set of residue classes mod 2^k with `k = ⌈s·log₂3⌉`". That is a theorem for the coefficient stopping time. For the actual stopping time it is a theorem for all members of the class above `3^k`, and for the finitely many below it is `CST`, which is open (no exception is known; the test suite checks it below 20,000). The threshold `3^k` is what is formalized here; sharper thresholds are in the literature (see Lagarias's 1985 survey).

## The sieve

`drop_of_class`: if `r` drops after `k` steps, so does every larger member of its class mod `2^k`. So finite stages of the Terras–Everett sieve can be checked by the kernel. `survivors K` is the list of residues mod `2^K` whose representative has not dropped within `K` steps.

| K | 4 | 8 | 10 | 12 | 16 |
|---|---|---|---|---|---|
| survivors (of `2^K` classes) | 3 | 19 | 64 | 226 | 2114 |
| share of integers already dropped | 81.25% | 92.58% | 93.75% | 94.48% | 96.77% |

`sieve_16`: every integer above 1 outside 2114 classes mod 65536 falls below itself within sixteen steps. That is 96.77% of all integers, and the theorem says nothing about the other 3.23%. The whole table for K = 0 to 16 is one kernel-checked theorem (`survivors_length_table`); the counts are the terms of OEIS A076227, and the Python tests reproduce them. The survivor set is never empty (`survivors_ne_nil`: `2^K − 1` is always in it), so no finite stage finishes. The statement that every integer leaves *some* stage is `SurvivorFree`, and it is equivalent to the conjecture (`conjecture_iff_survivorFree`).

Terras (1976) and Everett (1977) proved that the surviving share tends to zero, so almost every integer drops. That density theorem is now formalized (`terras_everett_density` in `Collatz/Density.lean`), alongside the finite stages.

## The three barriers

`Collatz/Barriers.lean` records three tests that any proof must pass, as theorems.

1. **The mirror.** The map `3x − 1` is the Terras map on the negative integers (`Tm_eq_neg_T_neg`). It has three positive cycles (`mirror_cycles`). A proof must use the sign.
2. **The cousin.** The map `5x + 1` has cycles through 13 and 17 (`cousin_cycles`). A proof must use that the multiplier is 3.
3. **No finite stage suffices.** `2^K − 1` rises for `K` steps (`iterate_two_pow_sub_one`), so for every `K` some integer has not dropped after `K` steps (`exists_no_drop_within`). A proof must handle unboundedly many steps.

None of the results in this repository does all three at once. That is the honest summary of the attack.

## The abc bridge

Levent Alpöge released, in December 2026, Lean *statements* of an effective abc inequality and forty related results. Every file ends in `sorry`: the archive is named `statements_only`, and the announcement says the proofs will follow. Until they are public and checked, these are claims. We use one of them, the abc inequality over the natural numbers, **as a hypothesis**.

Applied to `3^s + (2^k − 3^s) = 2^k`, whose radical is at most `6·(2^k − 3^s)`:

| Lean theorem | What it says (given abc with exponent `1 + ε` and constant `K`) |
|---|---|
| `comma_gap_sharp` | If `3^s < 2^k` then `2^k ≤ K·(6·(2^k − 3^s))^(1+ε)`. |
| `comma_gap_flat` | If `2^k < 3^s` then `3^s ≤ K·(6·(3^s − 2^k))^(1+ε)`. |
| `cycle_abc_min` and relatives | For a positive cycle, an upper bound on its smallest element in terms of its length. |

The transcription of the hypothesis was checked to be definitionally equal to the released statement. Two caveats. For this particular problem Rhin's unconditional bound is already stronger than what abc gives. And the constant in the released statement is a tower of three exponentials, so nothing numerical follows. The other released statements (effective Roth, Ridout, Mordell, Vojta, …) do not bear on `2^k` against `3^s`: Roth and Ridout are stated for algebraic numbers of degree at least 2. The released files themselves are not committed to this repository.

## What else in the repository was looked at

| Repo result | Lean status |
|---|---|
| Certificate theorem / affine orbit formula | Proved earlier (`PoSW/Certificate.lean`); the base of everything here |
| Terras bijection (parity words ↔ residues mod 2^k) | Proved earlier (`PoSW`) |
| Mirror map and the Fibonacci age law | Proved earlier (`MirrorMap`) |
| Hopf map, pencils, Pythagorean lifts | Proved earlier (`CollatzHopf`); not on the path to the conjecture |
| Bit destruction identity | Proved here in integer form (`2^(k−1) < 3^s < 2^k`); the "conditional convergence bound" in the old note was wrong and is corrected there |
| Odd stopping time spectrum `k = ⌈s·log₂3⌉` | Proved here for words; for integers above `3^k` |
| Cycles as temperaments: the product identity | Proved here (`Temperament.lean`) |
| Cycles as temperaments: at most one dropping rotation, pieces between records | Proved for an abstract walk (`Ladder.lean`) and, separately, for parity words (`dropping_rotation_unique` in `DroppingWords.lean`); the bridge between the two is not formalized |
| Divisibility obstruction; "first convergent eliminated" (gap 13) | Proved here: equivalent to `NoCycle`; checked for every word up to length 12 (`Divisibility.lean`) |
| Ascending convergent elimination (`3^S > 2^E` gives no positive cycle) | Proved here, for every cell and not only convergents (`pos_cycle_sharp`) |
| Uniqueness of the chain of dropping words; the counting recursion | Formalized (`existsUnique_factorization`, `sharp_cyclic_word_chain`, `droppingCount_recursion` in `DroppingWords.lean`); the circular recursion is not |
| The comma comb | Needs Roosendaal's residue bound as a hypothesis; next |
| Pair chain rules (Hilbert thread, M7) | Statements about pairs of orbits; next |
| Logarithmic Escape, spectral gap 5/6, "no cycles: complete" | The first and the third are false as stated. The second is a numerical observation about residue classes, the same for `3x − 1`, and decides nothing. Nothing to formalize |
| Mixing, densities, consonance profile, 137 | Measurements, not theorems |

## What is missing

Three layers. Only the first is a real gap.

### 1. Mathematics nobody has

| Open statement | What Lean has | What is missing |
|---|---|---|
| `NoCycle` | No nontrivial cycle with fewer than 2966 odd steps, or with an element below `2^20`. | Every longer cycle. The method compares the comma with the largest correction the `+1`s could supply. It stops working where the comma gets small, and the comma gets small infinitely often. |
| `Bounded` | It is equivalent to a statement about counts of odd steps alone (`bounded_iff_energyBounded`): the `+1`s add at most `log₂(2s + 1)/3` bits to an orbit that has not repeated. | Control of the parity word of a single integer: that for every integer `s·log₂3 − k + log₂(2s + 1)/3` stays bounded above (`EnergyBounded`). In particular the proportion of odd steps must not stay above 63.09%. |
| `CST` | True for `n ≥ 3^k`. With the margin `(2s + 1)·27^s < 8^k`, a drop at step `k` itself for every `n` whose first `k` iterates are distinct (`drop_of_energy`). | A drop at some step `j ≤ k`, with no margin and no lower bound on `n`. |

Behind all three is one object. The identity `3^s·n + carry = 2^k·T^k(n)` has two terms on the left. Everything the repository knew before this branch is about the first: `3^s` against `2^k`, the comma, the residue classes, the sieve. The carry is what the `+1`s contributed, each one scaled by the steps that came after it. It depends on the *order* of the odd and even steps, not only on how many there are.

The section [[#The +1 as energy]] now splits the carry's work in two. Its *size* is controlled for every positive integer: along an orbit that has not repeated a value it multiplies the orbit by at most `(2s + 1)^(1/3)`. What is not controlled is its other job, deciding which steps are odd. On a cycle the size has to match the comma exactly, and whether it ever can is `NoCycle`. Off the cycles the size no longer matters, and what remains is a question about parity words of integers.

### 2. Known mathematics that is not in Lean

These would improve the numbers. None would close the gap.

| Known result | Why it is not here | What it would give |
|---|---|---|
| Baker's theory in Rhin's form: `\|k·log 2 − s·log 3\| ≥ k^(−13.3)` for `k ≥ 2` | Not in Mathlib; a large formalization project of its own. **Now used as a named hypothesis** (`Collatz/Rhin.lean`, `RhinBound`, transcribed from quotations of Rhin's proposition; the 1987 paper itself was not consulted). | Proved from the hypothesis: a cycle with `k` steps and `s` odd steps contains an element that is at most `s·k^13.3/3`, for every `k` at once (`cycle_min_le_of_rhin`). Not that there is none. Used this way it never beats the cycle inequality: read as a bound on the length it excludes cycles of at most 3 steps with verification to `2^20`, and at most 34 steps even with `2^71`, where the cycle inequality gives 4701 and about `1.1 × 10^11`. What it adds is one closed form for every length. In the literature Rhin's bound does its work in the arguments about cycles with few local minima (Steiner 1977; Simons and de Weger 2005), which are not formalized here. |
| Verification of the conjecture below `2^71` (Barina) | The kernel now checks `2^20` in about 5 seconds (`Collatz/Verify.lean`); `2^24` looks reachable by the same method; `2^71` is out of reach for a proof checker | The same inequality then excludes every cell up to about `1.1 × 10^11` steps, in place of 4701. (Computed outside Lean. At `2^40` the same computation returns Eliahou's 17,087,915.) Still a finite bound. |
| Terras–Everett: almost every integer drops | **Now in Lean** (`Collatz/Density.lean`, `terras_everett_density`), by integer arithmetic only: `∑ 2^(odd steps) = 3^K` over all words of length `K`, a Markov count, and the Terras bijection. | The positive integers that never fall below themselves have upper density zero; above `3^(8j)` at most a `(6561/8192)^j` share of integers have not dropped at step `8j`. A statement about almost all integers. The same count holds on the negative integers, where cycles exist (`terras_everett_count_neg`), so it cannot exclude a cycle. |
| Steiner 1977: no cycle with one ascending block | **Now in Lean** (`Collatz/Circuits.lean`, `steiner_of_rhin`), from the hypothesis `RhinBound` and the 2966 bound. | The only cycle that rises once and falls once is `1 → 2 → 1`. Holds for every length. The mirror cycle `−5 → −7 → −10 → −5` shows the sign is used. See `research/openai-math-results/Steiner's Theorem in Lean.md`. |
| Simons–de Weger, Hercher: no cycle with 2 to 91 ascending blocks | Rests on Rhin's bound and large computations (as secondary sources describe Simons and de Weger; Hercher extends the computation). Not formalized here. | More cycle shapes excluded. |
| Tao 2019: almost all orbits attain almost bounded values | Far beyond what has been formalized anywhere | Again almost all. |
| Alpöge's effective abc | Released as statements without proofs | Used here as a hypothesis only. |
| OpenAI's effective abc (December 2026, family 383 of `github.com/openai/math`) | An unrefereed manuscript with a Lean proof in OpenAI's repository, not rebuilt here | Transcribed as hypotheses in `Collatz/OpenAIAbc.lean`. It implies the free-constant abc hypothesis `Abc.NaturalInequalityAt`, with a constant that is a tower of exponentials. It does not give Alpöge's statement, whose constants are smaller. On the gap `2^k − 3^s` it never gives more than the better of Rhin's bound and the trivial bound `d ≥ 2^(k−1)`. See `research/openai-math-results/The abc Paper.md`. |
| OpenAI's two-point Chowla statement (family 007, manuscript "Ordinary two-point correlations of multiplicative functions") | The same release, same status | Transcribed as a hypothesis in `Collatz/Liouville.lean`. Gives: the average of `λ(n)·λ(T^k n)` tends to `(−1)^k / 2^k`. Holds for `3x − 1` too, so it cannot bear on the conjecture. |
| OpenAI's irrationality exponent 2 for numbers built from integrals on curves (family 382, stated on its Lean page) | The same release, same status; that `log 2 / log 3` is covered was checked on paper against their definition, not formalized | Stated directly for `log 2 / log 3` as the hypothesis `OpenAI.LogRatioExponentTwo` in `Collatz/OpenAIExponent.lean`. Gives: beyond an unnamed length, a cycle with `k` steps and `s` odd steps has an element below `s·k^(1+ε)/3` (`cycle_min_le_of_exponentTwo`); with Rhin the exponent is 13.3, from length 2 on. No smaller exponent is possible (Dirichlet), so used through the smallest element no bound on the gap can say more; for cycles with few rising stretches gap bounds do more (the rows for Steiner and for Simons and de Weger above). Excludes no cycle, and cannot tell `3x + 1` from `3x − 1`. See `research/openai-math-results/Tensor Geometry.md`. |
| The coefficient stopping time conjecture on restricted ranges: stopping time = coefficient stopping time for `2 ≤ n ≤ 2.8 × 10^19` (Rozier and Terracol, by computation); for every `n` whose coefficient stopping time is at most 2593 (Terras) or below 105,000 (Garner), by continued fractions and a finite check, as reported in Lagarias's annotated bibliography | Large computations and proofs for bounded stopping times | `CST` on those ranges. Lean has it above `3^k`, and with a margin for orbits that have not repeated a value. |

### 3. Repository results not yet formalized

**Now in Lean** (`Collatz/DroppingWords.lean`): dropping words are prefix-free; every parity word is, in exactly one way, a chain of dropping words followed by an undropped remainder (`existsUnique_factorization`); a sharp cyclic word is a chain of dropping words, uniquely up to rotation (`sharp_cyclic_word_chain`); it has a dropping rotation exactly when the chain has one link; the counts for `s = 0 … 13` (1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045, kernel-checked) and the first-crossing recursion that determines them (`droppingCount_recursion`, `droppingCount_first_crossing`). These were the "Proved here" claims of *Cycles as Temperaments* that no review had checked; all of them held.

One clarification and one correction. The factorization theorem is about cyclic words (the note says "every tuning"). A word read from left to right needs a remainder: `1001` has `9 < 16` and splits as `10 · 0` with the remainder `1`. And the count sequence quoted in *Orbits as Melodies* as "1, 1, 1, 2, 3, 7, … (OEIS A100982)" has one term too many at the front: A100982 starts 1, 1, 2, 3, 7, and the extra leading 1 is the single halving step, which is not an OEIS term.

Still not formalized: the circular (necklace) recursion `k·d(s) = C(k, s) − …` of the same note (true numerically for `s ≤ 54`), the comma comb, the pair chain rules, a bridge from the real-valued ladder lemmas to the word-level proofs, and `β(s)` as a real number. These are bookkeeping. None bears on the gap.

## Where the gap is, in three pictures

These are pictures of where the attempt stops. They are not arguments, and none of them suggests a way through. The numbers in them are computed.

### 1. The stretched fifth

In Terras form an odd step multiplies by about 3/2, a fifth up, and an even step halves, an octave down. So `k` steps with `s` odd ones go up `s` fifths and down `k − s` octaves, and miss the starting note by the comma `2^k/3^s`.

A stack of pure fifths never lands on an octave. Twelve of them overshoot seven octaves by the Pythagorean comma, 23.5 cents. In Lean that is `two_pow_ne_three_pow`.

Collatz does not play pure fifths. The odd step is `(3n+1)/2`, which is `n` times `(3 + 1/n)/2`. Every fifth is stretched, and the note itself decides by how much:

| Note `n` | 1 | 27 | 1000 | 65536 |
|---|---|---|---|---|
| Stretch of the fifth, in cents | 498 | 21 | 0.58 | 0.009 |

Low notes bend a lot. High notes hardly bend at all.

A cycle is a circle of stretched fifths that closes: the stretches add up to exactly the comma (`tempered_fifths_close` in `Temperament.lean`). That is a temperament. On a guitar the frets decide how the comma is spread over the fifths. Here nobody decides. Each note fixes its own stretch, and the stretches fix the next notes.

The known cycles are intervals you know:

| Cycle | Fifths | Comma it closes | How |
|---|---|---|---|
| 1 → 2 → 1 | 1 | the fourth, 4/3 (498 cents) | one fifth stretched |
| −1 | 1 | the fifth itself, 3/2 | one fifth narrowed |
| through −5 | 2 | the whole tone, 9/8 | two fifths narrowed |
| through −17 | 7 | the apotome, 2187/2048 | seven fifths narrowed |
| (none) | 5 | the limma, 256/243 | cannot be closed (`no_cycle_in_cell_8_5`) |

On the negative side the `+1` narrows the fifth, the way real tempering does, and circles close. On the positive side it stretches.

**What Lean proves.** If every note of the circle is above `2^16`, each fifth stretches by at most 0.009 cents. Forty-one fifths miss by 19.8 cents and have at most 0.36 cents of stretch to spend. They cannot close. The first circle whose stretch budget covers its comma has 306 fifths: 2.69 cents available against 1.77 needed. That is `nontrivial_cycle_odds_ge_306`. With every note above `2^20` (`Collatz/Verify.lean`) the first such circle has 2966 fifths, which is `no_small_cycle`.

**What is missing.** At the first such count (306 for notes above `2^16`, 2966 above `2^20`), and at infinitely many larger counts, the budget is large enough, and nothing says the forced stretches cannot add up to the comma exactly. Verifying further moves that number outward. It never removes it, because `log₂3` has better and better rational approximations forever. (Baker's bound does not move it either. It turns the comparison into one statement for every length at once.) To finish one would have to know the actual stretches, which means the actual notes, which is the carry.

The same picture covers `CST`. A word drop says the pure fifths and octaves have come down. Whether the actual note has come down depends on the accumulated stretch, and that is known to be negligible for notes above `3^k`.

### 2. Plucking at the twelfth fret

Pluck a string exactly at its midpoint, over the twelfth fret, and the even harmonics are silent. The pluck is symmetric about the middle. The even harmonics are antisymmetric. A symmetric cause cannot excite an antisymmetric mode: in group language the pluck sits in the trivial representation of the reflection, the octave harmonic in the sign representation, and the two are orthogonal. Plucking harder in the same place does not help. You have to move your hand.

The Collatz tools have a mirror of their own, `n ↦ −n`. It turns `3x+1` into `3x−1` (`Tm_eq_neg_T_neg`). The orbit formula, `2^k ≠ 3^s`, the comma lemmas and the residue-class structure are all unchanged by it. The truth is not: on the mirrored side there are cycles (5 → 7 → 10 → 5, and the one through 17). So an argument made only of mirror-symmetric lemmas cannot prove "no cycles". It would prove it on the other side too, where it is false.

The library has one off-centre pluck: for positive `n` the `+1` pushes up, so the carry is positive. Every result here that restricts a cycle comes from that one fact: the sign theorem (`pos_cycle_sharp`), the cycle inequality and `no_small_cycle`.

**What is missing.** A stronger asymmetric fact, one that separates stretched fifths from narrowed fifths at every length and not only at short ones. There is a second test of the same kind: replace 3 by 5. The residue structure is the same, and `5x+1` has cycles through 13 and 17 and orbits that appear to diverge. The library hears the 3 side of this, and only on average: the sieve empties in density for 3, because 3 < 4 (`Collatz/Density.lean`). For 5 the same count does not empty, because 5 > 4; that side is computed outside Lean and is not formalized. A proof must hear the difference for every integer.

### 3. The archive and the primes

Picture an archive in which every integer is a document, filed in boxes by its last `K` binary digits. Level `K` has `2^K` boxes. The sieve is an archivist who stamps a whole box "falls below itself within `K` steps" when the last `K` digits are enough to decide it.

| Level `K` | 8 | 10 | 12 | 16 |
|---|---|---|---|---|
| Boxes | 256 | 1,024 | 4,096 | 65,536 |
| Not yet stamped | 19 | 64 | 226 | 2,114 |
| Share not yet stamped | 7.4% | 6.3% | 5.5% | 3.2% |

One level deeper each unstamped box splits in two, and some of the halves get stamped. The unstamped *share* shrinks toward zero (Terras and Everett). The *number* of unstamped boxes grows, and it is never zero: the box of `2^K − 1` is unstamped at every level (`survivors_ne_nil`).

The conjecture is not about shares. It says every single document lands in a stamped box at some level (`SurvivorFree`, which is equivalent to the conjecture). The catalogue can tell us that documents which never do are rare. It cannot tell us there are none.

The primes are in the same position. They have density zero: among large numbers almost none is prime. That says nothing about whether a particular number is prime, and it does not say there are no primes. "Almost all" and "all" are different kinds of statement, and a sieve produces the first kind. The sieve of Eratosthenes never finishes either.

**What is missing.** A reason why a positive integer cannot sit in an unstamped box at every level. Among infinite binary strings such things exist: `…1111`, which is `−1`, is in the box of `2^K − 1` at every level. The question is whether a string that is eventually all zeros, an ordinary positive integer, can do the same. The boxes cannot see "eventually all zeros". That is a fact about size, and the boxes only know last digits.

### What the three have in common

The comma, the residue classes and the sieve are all about `3^s` against `2^k`: the multiplier, without the `+1`s. That part of the problem cannot tell `n` from `−n`, and it cannot tell a positive integer from a typical infinite binary string. (It can tell 3 from 5, on average. At level 16 the sieve of parity words leaves 3.2% of the classes for `3x+1` and 23% for `5x+1`, and the second share does not shrink to zero.) The conjecture is about every single positive integer. What is different for those enters only through the carry, and the carry is what no one can control.

## The +1 as energy

The idea: the `+1` is energy put into the orbit. An odd step is a pure multiplication by 3 and then a little extra. This section makes that exact and measures the extra. Lean file: `Collatz/Energy.lean`.

### The ledger

At an odd `x`, one step multiplies by `(3x + 1)/(2x) = (3/2)·(1 + 1/(3x))`. Call `1 + 1/(3x)` the **stretch** of that step (an even step has stretch 1). Multiplying over the first `k` steps, with `s` of them odd:

```
T^k(n) = n · (3^s / 2^k) · (total stretch)
log₂ T^k(n) = log₂ n + (s·log₂ 3 − k) + energy,       energy = log₂(total stretch)
```

This is `prod_stretch_mul` (every integer) and `logb_iterate` (positive integers). The height of an orbit changes by the word-level drift `s·log₂ 3 − k`, which depends only on how many steps were odd, plus the energy of the `+1`s, and by nothing else. It is the classical product formula (Eliahou 1993 for cycles; Rozier 2017, Lemma 2.5, in general), written as a ledger.

On a cycle the height returns to where it started, so the energy must equal the comma exactly: `energy = k − s·log₂ 3` (`energy_cycle`). That is `tempered_fifths_close` in bits.

### The cap

**Theorem (`totalStretch_cube_le`, `energy_le`).** If the first `k` iterates of a positive integer are pairwise distinct, then

```
(total stretch)³ ≤ 2s + 1,        energy ≤ log₂(2s + 1) / 3 bits.
```

The proof is short. The odd iterates are `s` different odd positive integers. The product of `1 + 1/(3x)` over `s` different odd numbers is largest when they are `1, 3, 5, …, 2s − 1`, and `(1 + 1/(3(2j − 1)))³ ≤ (2j + 1)/(2j − 1)`, which telescopes to `2s + 1`. Nothing about `n` being large is used.

How small this is:

| odd steps `s` | cap on the energy |
|---|---|
| 37 (the orbit of 27 at its first drop) | 2.08 bits; the actual energy is 0.125 bits |
| 306 | 3.09 bits |
| 2966 (the cycle bound from verification to 2²⁰) | 4.18 bits |
| 7.2 × 10¹⁰ (the cycle bound from verification to 2⁷¹) | 12.4 bits |

So after `s` fifths the `+1`s have moved the orbit by at most a third of `log₂(2s + 1)` octaves in total. Each fifth, by comparison, moves it 0.585 octaves.

In integers (`iterate_cube_le`): `(2^k · T^k n)³ ≤ (2s + 1)·(3^s · n)³`. Together with the old lower bound `3^s·n ≤ 2^k·T^k n` this pins `T^k n` to its word-level value within the factor `(2s + 1)^(1/3)`.

### What it buys

1. **A word drop with margin is a real drop** (`drop_of_energy`). If `(2s + 1)·27^s < 8^k`, that is `3^s/2^k < (2s + 1)^(−1/3)`, and the orbit has not repeated a value in its first `k` steps, then `T^k(n) < n`. The no-repeat condition is needed: at `n = 1`, `k = 4` the margin holds and `T^4(1) = 1`. The coefficient stopping time conjecture `CST` has no margin and asks for less: only that the integer has dropped at some step `j ≤ k`, not necessarily at `k`. (7 has `243 < 256` at `k = 8` and `T^8(7) = 8`; it had dropped to 5 one step earlier.) `cst_above` proves `CST` for `n ≥ 3^k`. This theorem needs no lower bound on `n`, at the price of the margin and the no-repeat condition.

2. **The conjecture, with the carry confined to the cycles** (`conjecture_iff_noCycle_and_energyDrops`).

   > Collatz holds ⟺ there is no nontrivial positive cycle, and for every `n > 1` some `k` has `(2s + 1)·27^s < 8^k`.

3. **Boundedness is a statement about counts of odd steps** (`bounded_iff_energyBounded`).

   > Every positive orbit is bounded ⟺ along every positive orbit, `(2s + 1)·27^s ≤ C·8^k` for some constant `C`.

   The left side is about sizes of iterates. The right side mentions only how many of the first `k` steps are odd. Until now the note said "nothing in this repository bears on `Bounded`". That is no longer true: `Bounded` is now exactly a word-count statement.

### What it does not do

The `+1` has two jobs.

- **Energy**: how much it adds to the size. This is now capped by a logarithm. The `+1` cannot make an orbit diverge by what it adds, and on an orbit that has not repeated a value it can hold the integer above its word-level value by at most the factor `(2s + 1)^(1/3)`. Whether it can hold an integer up through the whole of a word drop is `CST`, still open.
- **Steering**: which steps are odd. This is untouched. The conditions in items 2 and 3 are about the parity word of `n`, and the parity word of `n` is decided by the `+1` at every step. Whether every integer's word eventually has few enough odd steps is the open problem, restated.

So the intuition "the `+1` is energy" is right as far as it goes, and it goes exactly this far: the energy is real, it is positive, on a cycle it must equal the comma to the last digit, and it is small. What is left of the conjecture outside the cycles is a question about the rudder, not the engine.

The three tests:

- **Sign.** The cap does not tell `n` from `−n`. On the negative side every stretch factor is at most 1, so the total stretch is at most 1 and the cap holds trivially (`totalStretch_le_one_of_neg`). Only the signed integer form reverses (`iterate_cube_le_fails_neg_one`: it would say `−8 ≤ −81`), and that is just the sign of a cube. What does differ between the two sides is the sign of the energy. A positive orbit gains size from the `+1`. A negative orbit loses size, and at `−1` each step loses exactly the fifth it was given: the total stretch after `k` steps is `(2/3)^k` (`totalStretch_neg_one`). The statement whose mirror image is false is `EnergyDrops`: starting from −5 or −17, the elements of smallest absolute value in their cycles, the word never drops. So the cap itself passes no sign test. A proof of `EnergyDrops` would have to.
- **Multiplier.** The same argument caps the carry of `5x + 1`. What differs there is the word-level statement, which is expected to fail for `5x + 1` (on average its words rise, because 5 > 4; no orbit of `5x + 1` has been proved to diverge). So this is a statement about the carry, as intended, and it cannot by itself tell 3 from 5.
- **Unboundedly many steps.** The cap holds for every `k`.

**Prior art (checked 2026-12-08).** None of this is new mathematics.

- The cap is in print with the same proof and a better exponent. O. Rozier, "The 3x+1 problem: a lower bound hypothesis", *Funct. Approx. Comment. Math.* 56 (2017), [arXiv:1510.01610](https://arxiv.org/abs/1510.01610), Theorem 2.6 and its proof: for distinct iterates the product is at most `j^(1/6)` in the number of steps `j`, by the same harmonic sum over distinct odd numbers. (He states the theorem as a lower bound on `n`.) He assumes the proportion of odd steps is at most `log 2/log 3`; the Lean version has no such hypothesis and the weaker exponent 1/3.
- The usual bounds use the smallest or the harmonic mean of the iterates (Eliahou 1993; Monks and Yazinski 2004; Rozier and Terracol, [arXiv:2502.00948](https://arxiv.org/abs/2502.00948)). The usual conclusion is that a divergent orbit has at least `log 2/log 3 = 63.09%` of its steps odd in the lower limit (Lagarias 1985, eq. 2.31).
- Eliahou and Verger-Gaugry (*C. R. Math.* 363, 2025, [arXiv:2504.13716](https://arxiv.org/abs/2504.13716), Prop. 2.6) prove that the conjecture is equivalent to the proportion of even iterates tending to 1/2. That is a close cousin of item 2, and it has been formalized in Lean elsewhere (the Collatz-Map-Basics project).
- Items 1 to 3 are one-line corollaries of Rozier's inequality and are routine. A brief search found no reference that states them in this exact finite form. That is not a claim that they are new.

**How far the margin is from the hard case.** Item 1 needs `3^s/2^k` below `(2s + 1)^(−1/3)`, which is far below 1. The stretches of orbit that make `CST` hard have `3^s/2^k` just below 1 while the value is still at or above the start. Rozier and Terracol call these paradoxical sequences and list 593 of them, with ratios between 0.925 and 0.988; they also verify that the stopping time equals the coefficient stopping time for every `n` from 2 to `2.8 × 10^19`. The margin theorem does not reach those cases.

### The same thing in the coordinate n + 1

Write `u = n + 1`. Then (`T_add_one_of_odd`, `T_add_one_of_even`):

- at an odd `n`: `T(n) + 1 = (3/2)·(n + 1)`. In the coordinate `u` an odd step is a **pure fifth**, with no stretch at all;
- at an even `n`: `T(n) + 1 = ((n + 1) + 1)/2`. The `+1` is paid on the halving step.

So there are two ledgers for the same energy. Booked at the odd steps it is `∏(1 + 1/(3x))` over odd `x`. Booked at the even steps it is `∏(1 + 1/(x + 1))` over even `x`, and the bottom line is `T^k(n) + 1` in place of `T^k(n)`. The two differ by a boundary term. The second ledger is `prod_stretchEven_mul`.

A run of odd steps is then transparent (`run_of_fifths`, `odds_of_two_pow_dvd_succ`): if `n + 1 = 2^a·m`, the next `a` steps are all odd and `T^a(n) + 1 = 3^a·m`. Each fifth turns one factor 2 of `n + 1` into a factor 3 and leaves the rest of `n + 1` alone.

## Copy levels: how the sieve picture grows

Observation (from looking at the archive figure on the review page, the picture described in [[#Where the gap is, in three pictures]]): going from 32 boxes to 64, the picture is copied, not changed. Lean file: `Collatz/CopyLevels.lean`.

**Theorem (`copy_level`, `copy_level_iff`).** Level `K + 1` of the word-level sieve is level `K` drawn twice exactly when no power of three lies in the octave from `2^K` to `2^(K+1)`. In that case box `r` and box `r + 2^K` both look exactly like box `r` did. If a power of three does lie in the octave, at least one box is newly stamped (`exists_stamped`).

"Word-level" means a box is stamped when its parity word has dropped (`WordSurvives`). That is how the figure is drawn. The sieve of the earlier section stamps a box when its representative has fallen below itself. Lean has one inclusion between the two (`mem_survivors_of_wordSurvives`); that they agree at every level is `CST` for the representatives. Their counts agree for every level up to 16, by computation.

**Theorem (`stamp_level`).** If `3^s₀` lies in that octave, the newly stamped boxes are exactly the halves that take an even step at step `K` and have exactly `s₀` odd steps so far.

The reason is three lines. A box splits into `r` and `r + 2^K`. The two halves take different steps at step `K`, one odd and one even (`parity_flip`: their `K`-th iterates differ by the odd number `3^s`). The odd half always survives. The even half survives exactly when `3^s` is still at least `2^(K+1)`. An unstamped box has `3^s ≥ 2^K`, so the even half can only be stamped if `3^s` sits inside the octave.

| level `K + 1` | boxes | octave `[2^K, 2^(K+1))` holds | unstamped | |
|---|---|---|---|---|
| 3 | 8 | nothing | 1 → 2 | copy |
| 4 | 16 | 9 | 3 | 1 stamped |
| 5 | 32 | 27 | 4 | 2 stamped |
| **6** | **64** | **nothing** | **4 → 8** | **copy** |
| 7 | 128 | 81 | 13 | 3 stamped |
| 8 | 256 | 243 | 19 | 7 stamped |
| 9 | 512 | nothing | 19 → 38 | copy |
| 10 | 1024 | 729 | 64 | 12 stamped |
| 11 | 2048 | nothing | 64 → 128 | copy |

Level 5 is `{7, 15, 27, 31}` and level 6 is those four and the same four plus 32 (`survivorSet_five`, `survivorSet_six`, kernel-checked). At a copy level the count exactly doubles (`card_survivorSet_succ_of_emptyOctave`). At a stamp level the number stamped is the dropping-word count 1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476 (`droppingCount_table` in `Collatz/DroppingWords.lean`; from the second entry on this is OEIS A100982, the first entry being the single halving). That the two counts agree is checked numerically to level 16, not proved in Lean.

The copy levels are 3, 6, 9, 11, 14, 17, 19, 22, …: the integers `⌊j·log 3 / log(3/2)⌋ + 1`. They are 36.9% of all levels (`1 − log₃ 2`), with gaps of 2 or 3 only. They are also exactly the values a coefficient stopping time never takes; for the stopping time itself that is `CST` once more. (This description is checked numerically for the first 300, not formalized.)

**The same picture as the Hilbert-curve study.** `research/hilbert-trajectories` (on `main`) coloured each residue by its stopping class and left the undecided ones orange. The archive figure is that colouring with every decided class merged into one colour. The orange set is the same set, and a box stamped at level `k` is a box with coefficient stopping time `k`, which is the stopping time for every integer checked so far. The match in shape is not a coincidence.

**Stretching against the levels.** The sieve is drawn with pure fifths: a box is stamped when `3^s < 2^K`, and no `+1` appears anywhere in it. A real integer in a box differs from its box by the total stretch, which the energy cap bounds by `(2s + 1)^(1/3)`. So a stamp is binding for every integer in the box whose orbit has not repeated a value, as soon as it is deeper than `log₂(2s + 1)/3` octaves. `CST` is the statement that a stamp at any depth means the integer has dropped by then.

All of this is classical. The recursion is stated in OEIS [A076227](https://oeis.org/A076227) (formula of V. M. Zarubin, 2019: the count doubles at the levels that are not a bit-length of a power of 3, and otherwise drops by the A100982 term), and a comment there (P. Cochin, 2026) says that the recursion behind the related Pascal-type theorem appears already in Terras 1976, Theorem 1.14, which I have not read. It holds word for word for negative integers, so it cannot decide the conjecture.

## Which factorization matters

Question: can a number be placed in the picture by some aspect of its prime factorization?

**The prime factors of `n` itself carry no information about its box.** A box is a class modulo `2^K`. By the Chinese remainder theorem, every class modulo an odd number meets every box equally often. Computed at level 14 over a full period: every class modulo 3, 5, 7 and 15 contains exactly 734 unstamped boxes. Among odd `n < 2^20`, the unstamped share is 8.96% whether the smallest prime factor is 3, 5, 7, 11, 13, or `n` is prime (8.93% to 8.97%; the differences are finite-range deviations).

**The factorization of `n + 1` does.** The power of 2 in `n + 1` is the number of odd steps queued up. At level 14:

| power of 2 in `n + 1` | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 and up |
|---|---|---|---|---|---|---|---|---|---|---|
| unstamped | 0% | 0% | 6.9% | 13.9% | 27.7% | 43.8% | 64.1% | 81.3% | 93.8% | 100% |

The orange column in the in-order layout of that figure lies mostly in "`n + 1` divisible by 8".

**The power of 3 in `n + 1` records the past, not the future.** It counts odd steps that could just have happened. The unstamped share is 4.48% in every class of it, exactly.

So the address that works is the pair (2-adic digits of `n`, 3-adic digits of `n`), which is the Halton square of the Hilbert-curve study: the 2-adic side is the future, the 3-adic side is the past, and the other primes are spectators. This agrees with the one sentence of [[The +1 Perturbation]] that is a theorem: `gcd(n, 3n + 1) = 1`, so the `+1` destroys the factorization of `n` and only the 2-3 scaffold survives. The rest of that note claims more than is proved and now opens with a correction.

## A two-axis picture: the staircase on the grid of 2 and 3

Question (2026-12-08): can an integer be placed on a plane with one axis for 2 and one axis for 3, the way a complex number sits on a plane, by some unique decomposition into twos and threes?

Put `2^a·3^b` at the point `(a, b)`: powers of two across, powers of three up. For a musician this is the lattice of Pythagorean tuning: a step across is an octave, a step up is a twelfth (a fifth plus an octave).

**As a product, no.** `n = 2^a·3^b·m` gives an address only to the part of `n` made of twos and threes. The rest, `m`, has none, and for `n` itself that part carries nothing (previous section). For `n + 1` it is what a run of odd steps moves: `n + 1 = 2^a·m` becomes `3^a·m` after `a` steps (`run_of_fifths`). Each odd step turns one unit of the 2-axis into one unit of the 3-axis. That is the nearest thing here to multiplying by `i`.

**As a sum of grid points, yes, but not uniquely.** `7 = 1 + 6 = 3 + 4 = 1 + 2 + 4`. Sums of numbers `2^a·3^b` are a studied number system, the double-base number system (Dimitrov, Jullien and Miller, *IEEE Trans. Computers* 48, 1999), and it is known to be very redundant: Berthé and Imbert (2009) count 783 such representations of 127. Erdős asked whether every integer is such a sum with no term dividing another. It is, by a short induction (Erdős 1992, *Le Matematiche* 47, Problem 21; Erdős and Lewin 1996).

**The Collatz orbit picks one sum: a staircase** (`Collatz/Staircase.lean`). The certificate theorem writes the first `k` steps of `n` as `3^s·n + carry = 2^k·T^k(n)`. The carry is a sum of grid points, one for each odd step: the odd step at position `i` contributes `2^i·3^(number of odd steps after it)`. Read in order, the points go right and down. For 7, which reaches 1 in eleven steps with odd steps at positions 0, 1, 2, 4 and 7:

```
3^5 · 7  =  2^11 − (81 + 54 + 36 + 48 + 128)

 power of 3
     4 |  81
     3 |      54
     2 |          36
     1 |                  48
     0 |                              128
       +---------------------------------------------- power of 2
          0   1   2   3   4   5   6   7   8   9  10  11
```

So `7 = (2^11 − staircase)/3^5`: a pure power of two, minus a staircase, divided by a pure power of three.

- `staircase_iff`: an integer has a staircase exactly when it reaches 1.
- `conjecture_iff_staircase`: **the conjecture says that every positive integer has a staircase.**
- `staircase_unique`, `staircase_injective`: for a given length the word of the staircase is unique (it is the parity word of `n`), and the word determines the integer. The word is the staircase **together with its length `k`**, that is with its corner `2^k`. The points alone do not determine the integer: 5 and 21 share the one-point staircase `1`, under the corners `2^4` and `2^6` (`3·5 + 1 = 16`, `3·21 + 1 = 64`; Lean: `staircase_points_shared`), and 3 and 227 share `3 + 2`. Computed: from 2 to 2999 the 2998 words, each taken up to the first arrival at 1, are all different, and they give 2962 different sets of points. (A remark, not a separate theorem: two words of the same integer differ only by laps of 1 → 2 → 1.)
- `cc_snoc_true`, `cc_snoc_false`: an odd step moves every point up one row and adds a point in the bottom row; an even step changes nothing.
- A cycle is the same picture closed up: `n·(2^k − 3^s) = staircase` (`cycle_equation`).

**Why this does not make the problem easier.** On the grid, multiplying by 2 or by 3 is a shift. Adding is not an operation of the grid: the sum of two grid points is usually not a grid point. The complex plane works because addition and multiplication are both geometric there. Here the `+1` is the addition. Asking which staircases add up to `2^k − 3^s·n` is asking how the base-2 and base-3 expansions of one number constrain each other, and that is a known hard question (Furstenberg's ×2 ×3 problem; Erdős's question about the ternary digits of powers of 2).

The Lean statements are restatements. They hold on all of ℤ (a negative integer has no staircase because it never reaches 1, `not_staircase_of_neg`), so they pass none of the three tests and are not a step towards a proof.

**Prior art (checked 2026-12-08).** This reading is in print.

- Böhm and Sontacchi (*Atti Accad. Naz. Lincei Rend.* (8) 64, 1978, 260–264) wrote an element of a cycle as such a sum divided by `2^k − 3^s`. Tao's blog post of 25 August 2011 states the no-cycles problem in exactly that form and credits them.
- Blecksmith, McCallum and Selfridge, "3-smooth representations of integers" (*Amer. Math. Monthly* 105, 1998, 529–543), note that `m` iterates to 1 exactly when some positive `2^e − 3^f·m` is a sum of `f` numbers `2^a·3^b`, none dividing another, with one term exactly divisible by each power of three from `3^0` to `3^(f−1)`. That is the content of `staircase_iff`. (Lean also allows the empty staircase, with no odd step, for 1 and the powers of two.) (Quoted from Lagarias's annotated bibliography, [arXiv:math/0309224](https://arxiv.org/abs/math/0309224); the paper itself was not opened.)
- That such a representation is unique once the number of terms is fixed is in Lagarias, "The set of rational cycles for the 3x+1 problem" (*Acta Arith.* 56, 1990), who credits the proof to Coppersmith (as reported in Chamberland's survey "An update on the 3x+1 problem"). The Lean file proves a different statement: the word is unique once the integer and the length are fixed.

## Not the zeta zeros

A question raised while looking at the figure: is the rhythm of copy and stamp levels the correlation with the zeros of the Riemann zeta function that earlier notes looked for? As far as I can tell, no.

- The rhythm is set by one number, `log₂ 3`. It is a Beatty sequence with gaps 2 and 3 only: a quasi-crystal. The zeta zeros have gaps that vary continuously, with random-matrix statistics (the Montgomery–Odlyzko law, conjectural and supported numerically) and no such rhythm.
- The zeta zeros encode all primes together. Here every prime other than 2 and 3 carries exactly no information (the 734-per-class computation above).
- What does exist is the two-prime version. The Euler factors `1/(1 − 2^(−s))` and `1/(1 − 3^(−s))` each have an evenly spaced ladder of poles on the line `Re s = 0`, at heights `2πm/log 2` and `2πm/log 3`. Two rungs nearly coincide exactly when a power of 2 is close to a power of 3. The commas are the near-collisions of the two ladders. That is a true statement about 2 and 3. It is not a statement about the zeros of ζ.

This is an argument, not a theorem, and it is not in Lean.

## Corrections this work forced

1. [[Bit Destruction Bound]] applied Roth's theorem to `log₂3`, which is transcendental. The bound `β(s) > c/s` is not known and not expected; what is expected is `c_ε/s^(1+ε)`. The right tool is Baker's theory, which gives a power of `s`.
2. The same note's "conditional convergence bound" assumed a `B`-bit number only visits classes with `s ≤ B/log₂3`. `27` has five bits and its class has `s = 37`. Its table of slow sets also had a wrong row: `β(53)` is 0.997, not 0.003.
3. "Dropping classes are residue classes" is exact for the coefficient stopping time. For the actual stopping time it depends on `CST` below `3^k`.
4. `docs/plans/path-to-proof.md` said "Front 1: No Cycles (COMPLETE)". It is not. `no_small_cycle` settles every cell with fewer than 2966 odd steps (306 in the first version), which includes `(41, 65)` and `(306, 485)`. The roadmap's own argument for the rows from `(306, 485)` on is an expected count, and cycles with 2966 or more odd steps are not excluded. The same roadmap reduced no-divergence to a "One-Bit Mixing Lemma" that is true and elementary and does not imply the conjecture. The roadmap now opens with these corrections.
5. [[Logarithmic Escape Theorem]] was still marked "Proved". It is false as stated (`294583` makes five consecutive Set₈ self-transitions, six drops in a row, where the bound allows 2.63). Its status line now says so.
6. [[The +1 Perturbation]] said "We proved the +1 destroys all tori (= no cycles, Front 1)". No-cycles is not proved. The note now opens with a correction.

## Reproduce

```bash
cd lean/CollatzHopf
lake exe cache get                      # once
lake build                              # all four libraries
lake env lean Collatz/Audit.lean        # prints the axioms of every headline theorem

cd ../..                                # back to the repository root
.venv/Scripts/python.exe -m pytest tests/ -k test_lean      # the eight test_lean_*.py files, 452 tests
```

## Related

[[Bit Destruction Bound]] · [[Logarithmic Escape Theorem]] · `lean/CollatzHopf/README.md` · on `main`: `research/orbits-as-scales/` (*Cycles as Temperaments*, *The Comma Comb*)
