---
tags: [lean, formalization, cycles, comma, bit-destruction, status]
created: 2026-12-08
---

# Lean Attack on Collatz

**Question.** Can we formalize a proof of the Collatz conjecture in Lean, using the results in this repository?

**Answer.** No, and this note says exactly why not. What we can do, and did, is state the conjecture in Lean, prove a set of exact reformulations of it, machine-check the partial results that bear on it, and name each place where the attempt stops as a precise open statement. Nothing in the Lean library rests on `sorry` or on an added axiom.

If you want the gap in pictures first, go to [[#Where the gap is, in three pictures]].

Code: `lean/CollatzHopf/Collatz/` (17 files, nearly 200 theorems, on top of the certificate theorem in `PoSW/Certificate.lean`). Numerical cross-checks of the headline statements, on positive and negative integers: `tests/test_lean_statements.py`. Ticket: SCRUM-103.

## The map

Every arrow is a theorem checked by the Lean kernel. Every box is a statement about the Terras map `T` (halve an even number; send an odd `n` to `(3n+1)/2`).

```
                     Conjecture  (every positive integer reaches 1)
      ┌─────────────────┬──────────┴──────────┬───────────────────┐
      ⇕                 ⇕                     ⇕                   ⇕
    Drops        CommaBeatsCarry      NoCycle ∧ Bounded      SurvivorFree
                                          ⇕        ▲
                       DivisibilityObstruction     └── nothing in the repo bears on this

    Sufficient:  CST ∧ WordDrops ⇒ Conjecture      CST ∧ Bounded ⇒ Conjecture
                 CST ⇒ NoCycle
```

| Statement | In words | Status |
|---|---|---|
| `Conjecture` | Every positive integer reaches 1. | Open |
| `Drops` | Every integer above 1 eventually falls below itself. | Open; equivalent (classical) |
| `CommaBeatsCarry` | For every `n > 1` there is a `k` with `carry < n·(2^k − 3^s)`. | Open; equivalent (the exact form of "bit destruction") |
| `NoCycle` | No positive cycle except 1 → 2 → 1. | Open |
| `Bounded` | No positive orbit grows without bound. | Open |
| `CST` | Once the parity word has dropped, the integer has dropped (Terras's coefficient stopping time conjecture). | Open; proved for `n ≥ 3^k` |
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

**The theorem it yields** (`no_small_cycle`; parts: `nontrivial_cycle_odds_ge_306`, `nontrivial_cycle_period_ge_485`, `reachesOne_below_65536`). A positive cycle other than 1 → 2 → 1 has at least **306 odd steps**, at least **485 steps** in all, and no element below 2^16.

How: the Lean kernel itself verifies that every integer below 2^16 reaches 1 (22 seconds, no `native_decide`), so every element of a nontrivial cycle is at least 2^16; then no cell with fewer than 306 odd steps has a comma small enough to be absorbed. With verification to 2^10 alone the bound is 41 (`nontrivial_cycle_odds_ge_41`). The bound fails first at 41 and 306 because 65/41 and 485/306 are continued-fraction convergents of `log₂3`: that is where the comma is smallest. Unconditional, no axioms beyond the standard three. It is Eliahou's method in toy size: he had verification to 2^40 and got 17,087,915 elements.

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

The old roadmap called the cycle question closed. For the cell `(41, 65)` it reported an exhaustive search; `no_small_cycle` now excludes that cell, and every cell with fewer than 306 odd steps, by a machine-checked proof. For `(306, 485)` and beyond it compared the number of words with the size of the gap. That is an expected count, and an expected count below 1 is not a proof that the count is 0. The roadmap now carries a correction.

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

Terras (1976) and Everett (1977) proved that the surviving share tends to zero, so almost every integer drops. That density theorem is not formalized here; only the finite stages are.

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
| Cycles as temperaments: at most one dropping rotation, pieces between records | Proved here for an abstract walk (`Ladder.lean`); the application to parity words is not formalized |
| Divisibility obstruction; "first convergent eliminated" (gap 13) | Proved here: equivalent to `NoCycle`; checked for every word up to length 12 (`Divisibility.lean`) |
| Ascending convergent elimination (`3^S > 2^E` gives no positive cycle) | Proved here, for every cell and not only convergents (`pos_cycle_sharp`) |
| Uniqueness of the chain of dropping words; the counting recursion | Not formalized; a good next step |
| The comma comb | Needs Roosendaal's residue bound as a hypothesis; next |
| Pair chain rules (Hilbert thread, M7) | Statements about pairs of orbits; next |
| Logarithmic Escape, spectral gap 5/6, "no cycles: complete" | False or retracted; nothing to formalize |
| Mixing, densities, consonance profile, 137 | Measurements, not theorems |

## What is missing

Three layers. Only the first is a real gap.

### 1. Mathematics nobody has

| Open statement | What Lean has | What is missing |
|---|---|---|
| `NoCycle` | No nontrivial cycle with fewer than 306 odd steps, or with an element below `2^16`. | Every longer cycle. The method compares the comma with the largest correction the `+1`s could supply. It stops working where the comma gets small, and the comma gets small infinitely often. |
| `Bounded` | Nothing. | Everything. No result in the repository says anything about a single orbit that never comes down. |
| `CST` | True for `n ≥ 3^k`. | The finitely many smaller members of each class. |

Behind all three is one object. The identity `3^s·n + carry = 2^k·T^k(n)` has two terms on the left. Everything the repository knows is about the first: `3^s` against `2^k`, the comma, the residue classes, the sieve. The carry is what the `+1`s contributed, each one scaled by the steps that came after it. It depends on the *order* of the odd and even steps, not only on how many there are. For `n` large compared with the length of the word it is negligible, which is why the density results work. For small `n` it decides the outcome. No theorem here, and none in the literature, controls it for every integer.

### 2. Known mathematics that is not in Lean

These would improve the numbers. None would close the gap.

| Known result | Why it is not here | What it would give |
|---|---|---|
| Baker's theory in Rhin's form: `\|k·log 2 − s·log 3\| > k^(−13.3)` | Not in Mathlib; a large formalization project of its own | The cycle bound for every cell at once: a cycle with `s` odd steps contains an element below a fixed power of `s`. Not that there is none. |
| Verification of the conjecture below `2^71` (Barina) | The kernel checks `2^16` in 22 seconds; `2^71` is out of reach for a proof checker | The same inequality then excludes every cell up to about `1.1 × 10^11` steps, in place of 485. (Computed outside Lean. At `2^40` the same computation returns Eliahou's 17,087,915.) Still a finite bound. |
| Terras–Everett: almost every integer drops | Needs the Terras bijection plus a counting estimate; a feasible next step | The share of survivors tends to 0. A statement about almost all integers. |
| Steiner, Simons–de Weger, Hercher: no cycle with few ascending blocks | Rests on Baker | More cycle shapes excluded. |
| Tao 2019: almost all orbits attain almost bounded values | Far beyond what has been formalized anywhere | Again almost all. |
| Alpöge's effective abc | Released as statements without proofs | Used here as a hypothesis only. |

### 3. Repository results not yet formalized

The uniqueness of the chain of dropping words and its counting recursion, the comma comb, the pair chain rules, the application of the ladder lemmas to parity words, and `β(s)` as a real number. These are bookkeeping. None bears on the gap.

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

**What Lean proves.** If every note of the circle is above `2^16`, each fifth stretches by at most 0.009 cents. Forty-one fifths miss by 19.8 cents and have at most 0.36 cents of stretch to spend. They cannot close. The first circle whose stretch budget covers its comma has 306 fifths: 2.69 cents available against 1.77 needed. That is `no_small_cycle`.

**What is missing.** At 306 fifths, and at infinitely many larger counts, the budget is large enough, and nothing says the forced stretches cannot add up to the comma exactly. Verifying further moves the number 306 outward. It never removes it, because `log₂3` has better and better rational approximations forever. (Baker's bound does not move it either. It turns the comparison into one statement for every length at once.) To finish one would have to know the actual stretches, which means the actual notes, which is the carry.

The same picture covers `CST`. A word drop says the pure fifths and octaves have come down. Whether the actual note has come down depends on the accumulated stretch, and that is known to be negligible for notes above `3^k`.

### 2. Plucking at the twelfth fret

Pluck a string exactly at its midpoint, over the twelfth fret, and the even harmonics are silent. The pluck is symmetric about the middle. The even harmonics are antisymmetric. A symmetric cause cannot excite an antisymmetric mode: in group language the pluck sits in the trivial representation of the reflection, the octave harmonic in the sign representation, and the two are orthogonal. Plucking harder in the same place does not help. You have to move your hand.

The Collatz tools have a mirror of their own, `n ↦ −n`. It turns `3x+1` into `3x−1` (`Tm_eq_neg_T_neg`). The orbit formula, `2^k ≠ 3^s`, the comma lemmas and the residue-class structure are all unchanged by it. The truth is not: on the mirrored side there are cycles (5 → 7 → 10 → 5, and the one through 17). So an argument made only of mirror-symmetric lemmas cannot prove "no cycles". It would prove it on the other side too, where it is false.

The library has one off-centre pluck: for positive `n` the `+1` pushes up, so the carry is positive. Every result here that restricts a cycle comes from that one fact: the sign theorem (`pos_cycle_sharp`), the cycle inequality and `no_small_cycle`.

**What is missing.** A stronger asymmetric fact, one that separates stretched fifths from narrowed fifths at every length and not only at short ones. There is a second test of the same kind: replace 3 by 5. The residue structure is the same, and `5x+1` has cycles through 13 and 17 and orbits that appear to diverge. The library does hear this difference, but only on average: the sieve empties in density for 3 and does not for 5, because 3 < 4 < 5. A proof must hear it for every integer.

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

## Corrections this work forced

1. [[Bit Destruction Bound]] applied Roth's theorem to `log₂3`, which is transcendental. The bound `β(s) > c/s` is not known and not expected; what is expected is `c_ε/s^(1+ε)`. The right tool is Baker's theory, which gives a power of `s`.
2. The same note's "conditional convergence bound" assumed a `B`-bit number only visits classes with `s ≤ B/log₂3`. `27` has five bits and its class has `s = 37`. Its table of slow sets also had a wrong row: `β(53)` is 0.997, not 0.003.
3. "Dropping classes are residue classes" is exact for the coefficient stopping time. For the actual stopping time it depends on `CST` below `3^k`.
4. `docs/plans/path-to-proof.md` said "Front 1: No Cycles (COMPLETE)". It is not. `no_small_cycle` settles every cell with fewer than 306 odd steps; beyond that the roadmap's rows are an expected count. The same roadmap reduced no-divergence to a "One-Bit Mixing Lemma" that is true and elementary and does not imply the conjecture. The roadmap now opens with these corrections.
5. [[Logarithmic Escape Theorem]] was still marked "Proved". It is false as stated (`294583` makes five consecutive Set₈ self-transitions, six drops in a row, where the bound allows 2.63). Its status line now says so.

## Reproduce

```bash
cd lean/CollatzHopf
lake exe cache get                      # once
lake build                              # all four libraries
lake env lean Collatz/Audit.lean        # prints the axioms of every headline theorem

cd ../..                                # back to the repository root
.venv/Scripts/python.exe -m pytest tests/test_lean_statements.py
```

## Related

[[Bit Destruction Bound]] · [[Logarithmic Escape Theorem]] · `lean/CollatzHopf/README.md` · on `main`: `research/orbits-as-scales/` (*Cycles as Temperaments*, *The Comma Comb*)
