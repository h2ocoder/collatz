---
tags: [music, cycles, temperament, necklaces, dropping-class]
status: verified
created: 2026-12-05
---

# Cycles as Temperaments (M2)

**Question.** If an orbit is a melody of fifths and octaves ([[Orbits as Melodies, Classes as Scales]]), what is a cycle?

**Answer.** A closed tuning. Twelve pure fifths overshoot seven octaves by the Pythagorean comma, so a keyboard has to shave a little off the fifths to close the circle; how the shaving is shared out is called a temperament. A Collatz cycle does the same thing: its odd elements say exactly how much each fifth is tempered. And the dropping classes turn out to be lists of temperaments.

Script: `scripts/m02_temperaments.py`. Numbers: `results/m02_temperaments.json`.

![[results/m02_temperaments.png]]

## The identity — Known

Take a cyclic parity word w with k steps, s of them odd. It has exactly one rational cycle, starting at x(w) = C(w)/(2^k − 3^s) (Böhm and Sontacchi 1978; Lagarias 1990). Going once around,

    ∏ over the odd elements x_i of  (3/2)·(1 + 1/(3x_i))  =  2^(k−s).

Read it as music: s fifths, the i-th one tempered by 1200·log₂(1 + 1/(3x_i)) cents, close exactly on k − s octaves. The comma 2^k/3^s is shared out among the fifths, and the shares are fixed by the word. The script checks the identity in exact fractions for every necklace of the cells (3,2), (5,3), (8,5), (11,7) and (19,12).

Calling a cyclic word a temperament is an **Analogy**. The arithmetic is exact.

## The integer cycles as tunings — Verified

| cycle | fifths | size of each tempered fifth (cents) | equal temperament |
|---|---|---|---|
| 1 → 2 → 1 | 1 | 1200.0 | 1200 |
| −1 | 1 | 0.0 | 0 |
| −5 → −7 → −10 | 2 | 582.5, 617.5 | 600 |
| the −17 cycle | 7 | 667.7, 678.7, 686.3, 691.4, 687.8, 692.5, 695.6 | 685.7 |

The trivial cycle sharpens its one fifth by a fourth, into an octave. The −17 cycle is a seven-note tuning: it shares the apotome (113.7 cents) among seven fifths, the fifth at −17 losing 34 cents and the fifth at −91 losing 6.

## The 2652 twelve-note temperaments — Verified

The cell (19, 12) is 12 fifths against 7 octaves. It has 2652 necklaces, so there are 2652 ways for a rational Collatz cycle to share out the Pythagorean comma (−23.46 cents). None of them is an integer: the denominators divide 7153 = 23 × 311, and no numerator is a multiple of it.

- **Most equal:** the maximally even word (the Euclidean rhythm of 12 onsets in 19 beats). Its fifths are flattened by between 1.39 and 2.63 cents. Twelve-tone equal temperament flattens every fifth by 1.955.
- **Least equal:** twelve fifths in a row, then seven octaves. The first fifth loses 7.85 cents and the last 0.1.
- In every cell tried the most equal temperament is the maximally even word.

**What decides evenness.** The log-sizes of a cycle's elements follow the word's walk, so the tuning is equal when the fifths are spread evenly through the word. The discrepancy of the word (how far its count of fifths strays from even spacing) predicts the unevenness of the temperament with r = +0.92 on a log scale. The Sphere of Fifths' depth coordinate, the size of the word's 12th Fourier coefficient, is a much weaker proxy (r = −0.18), although the most equal temperament does sit at the largest depth. So the ball's skin is the right place, but depth is not the right ruler.

## How big must the notes be — Known

Since ln(1 + 1/(3x)) ≈ 1/(3x), the identity gives the harmonic mean of the odd elements:

    H ≈ s / (3·ln(2^k/3^s)).

For (19, 12) that is −295.2; the 2652 actual values lie between −295.35 and −295.59. The smaller the comma, the larger the numbers.

- **Sharp side** (2^k > 3^s: the fifths must be sharpened, so the elements are positive): cells (2,1), (5,3), (8,5), (27,17), (46,29), (65,41), (485,306).
- **Flat side** (the fifths must be flattened, elements negative): (3,2), (11,7), (19,12), (84,53), (1054,665).

The known integer cycles sit in the first cells: −1 in (1,1), 1 in (2,1), −5 in (3,2), −17 in (11,7).

A positive cycle whose elements all exceed X needs a sharp cell with 0 < k − s·log₂3 < s/(3X ln 2). This is Eliahou's inequality (1993). The script finds the smallest such cell with 70-digit arithmetic:

| every n below … reaches 1 | fifths s at least | Terras steps k at least |
|---|---|---|
| 2⁴⁰ | 10,781,274 | 17,087,915 |
| 2⁶⁸ | 72,057,431,991 | 114,208,327,604 |
| 2⁷¹ | 72,057,431,991 | 114,208,327,604 |

The first row is Eliahou's published bound and the second is the figure quoted with the 2⁶⁸ verification, so the script reproduces the literature. In these words: **a nontrivial cycle would be a temperament with at least 72 billion notes.**

## Dropping classes are lists of temperaments

Give an odd step the weight +0.585 and an even step −1 (octaves). A dropping word of class s is a word of length k = ⌈s·log₂3⌉ whose running total stays above 0 until the last step, which takes it below.

**On the flat side every temperament appears.** Drop the final halving. What is left is a word of the cell (k−1, s), which is on the flat side, and its running total stays positive throughout. By the cycle lemma every necklace of that cell has at least one rotation with that property (**Known**; this is how Winkler, arXiv:2609.22303, gets the lower bound on the counts). So every temperament of the cell contributes at least one dropping word.

**On the sharp side each temperament appears at most once. — Proved here.** Let w be a word of the cell (k, s) with total S < 0, and P its running total continued periodically. A rotation starting at i is a dropping word iff P(i+j) > P(i) for 0 < j < k. If i < i′ were two such starts within one period, then P(i′) > P(i), and also P(i+k) > P(i′) because i+k−i′ < k. But P(i+k) = P(i) + S < P(i). Contradiction.

Verified by enumeration for s = 1 … 13:

| s | k | dropping words | flat cell (k−1, s): necklaces, good rotations each | sharp cell (k, s): necklaces with a dropping rotation |
|---|---|---|---|---|
| 5 | 8 | 7 | 3 necklaces, 2 to 3 | 7 of 7 |
| 7 | 12 | 30 | **30 necklaces, exactly 1** | 30 of 66 |
| 10 | 16 | 476 | 201 necklaces, 1 to 4 | 476 of 504 |
| 12 | 20 | 2652 | **2652 necklaces, exactly 1** | 2652 of 6310 |
| 13 | 21 | 8045 | 3876 necklaces, 2 to 4 | 8045 of 9690 |

So:

- **Dropping class 12 is the set of 2652 twelve-note temperaments**, each played in its one mode that never dips below the starting note, followed by one more octave down.
- **Dropping class 7 is the set of 30 seven-note temperaments.** One of them is the −17 cycle.
- Class 5 is all 7 necklaces of five fifths in eight steps (the sharp side), each in its one dropping rotation.

That is the exact form of "dropping classes with different shapes are different scales": at the record classes, the shapes *are* the tunings.

## The shadow of the −17 cycle — Verified

The −17 cycle has the parity word 1111 0 111 000. Add one halving and it is a dropping word of class 7. The positive integers that follow it are n ≡ 2031 (mod 4096), because 2031 ≡ −17 (mod 2¹¹):

    2031 → 3047 → 4571 → 6857 → 10286 → 5143 → 7715 → 11573 → 17360 → 8680 → 4340 → 2170 → 1085.

For eleven steps 2031 does exactly what −17 does. Then −17 has returned to itself, and 2031 has arrived at 2170 and drops. In general the residue of a dropping class is the cycle's rational starting point read as a 2-adic integer and cut off after k−1 bits; the script checks this for all 2652 words of class 12. More in [[Closed Timelike Curves]].

## The −1 test

This is the one note in the folder where the sign matters. Whether a cycle exists in a cell depends on whether tempering by exactly (1 + 1/(3x_i)) at the cycle's own elements can close the circle, and that is different for positive and negative x. The reading does not help decide it. It restates the cycle problem; it does not attack it.

## Prior art

Rational cycles: Böhm and Sontacchi (1978); Lagarias, *The set of rational cycles for the 3x+1 problem*, Acta Arith. 56 (1990). Cycles and convergents of log₂3: Crandall (1978); Eliahou, Discrete Math. 118 (1993). Extremal cycles are Christoffel words: Halbeisen and Hungerbühler (1997). Counts of dropping words against necklaces: Winkler, arXiv:2609.22303, and `scripts/thirty_six/nicomachus_paths/README.md` in this repo. The ladder of cells with necklace counts 1, 1, 1, 1, 2, 7, 30, 2652 and the check ∏(1 + 1/(3x)) = 2^k/3^s on the known cycles are already in `scripts/thirty_six/harmonic_cycles/`. Maximally even sets: Clough and Douthett (1991); their Fourier characterisation: Amiot. What I have not seen elsewhere is the reading of the temperings as a temperament and of class 12 as the list of twelve-note temperaments; both are relabellings of known objects.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m02_temperaments.py
```

## Related

[[Orbits as Melodies, Classes as Scales]] · [[Closed Timelike Curves]] · [[The Comma Comb]] · [[00 Index]]
