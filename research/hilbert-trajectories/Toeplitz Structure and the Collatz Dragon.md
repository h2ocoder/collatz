---
tags: [toeplitz, paperfolding, dragon-curve, never-dropping-set]
status: verified-with-dead-end
created: 2026-11-30
---

# Toeplitz Structure and the Collatz Dragon (H9)

**Question.** In natural order the dropping classes look like texture, not like a fractal ([[The Hilbert Layouts]]). What kind of sequence is n → dropping time, and does it draw a fractal curve the way the paperfolding sequence draws the dragon?

**Answer.** Wherever it is finite it is built the way a Toeplitz sequence is: by filling positions periodically, stage by stage, with periods 2^e. Whether every positive position gets filled is the open question itself. The paperfolding sequence is the simplest sequence of this kind, and there is a canonical Collatz analogue of it. But its turtle curve is **not** a dragon. It looks like a random walk. The integer points of the never-dropping set between −10⁶ and 2²⁴ are exactly −1, −5 and −17.

Script: `scripts/h09_toeplitz.py`. Numbers: `results/h09_toeplitz.json`.

## 1. The dropping time has Toeplitz structure — Proved here, conditionally

A sequence is Toeplitz if every position lies on an arithmetic progression along which the sequence is constant (Jacobs and Keane 1969). What is proved here is one line: the coefficient stopping time τ, where it is finite, is constant on n + 2^τ(n) ℤ, because it depends only on the first τ(n) parities. So:

- every position with finite τ is filled at stage τ, with period 2^τ;
- the share still unfilled after stage b is the undecided share, about 10.8 · b^(−3/2) · 2^(−0.05 b), which tends to 0;
- **every position of the positive integers gets filled iff every positive integer has a finite coefficient stopping time**, which the Collatz conjecture implies (a true drop forces the coefficient below 1, and τ(1) = 2). So "the sequence is Toeplitz on the positive integers" is a consequence of the conjecture, not something shown here. Over all of ℤ it is not Toeplitz: the positions −1, −5, −17 are never filled (§3).

Jacobs and Keane's theory (zero entropy, the 2-adic odometer as the underlying rotation in the regular case, where the unfilled share tends to 0) is about sequences over a finite alphabet. τ is unbounded, so the theory applies to a capped version min(τ, B), or to the binary sequence g of §2, and to those only once every position is filled. I have stated it from memory and not checked the hypotheses in detail. *Known, applicable with those provisos.*

![[results/h09_toeplitz_stages.png]]

## 2. The Collatz paperfolding sequence and its turtle — Verified; a dead end as a fractal

The paperfolding sequence reads n from the low end, stops at the first 1-bit, and outputs the next bit. Replace its stopping rule by the Collatz one:

    g(n) = bit number τ(n) of n     (the first bit the drop did not use)

It is constant on n + 2^(τ(n)+1) ℤ (checked on 2,042,496 pairs, no exception) and exactly balanced on every decided class. Among n < 2²² the share of ones is 0.4889, which is (1 − undecided share)/2.

Turtle rule: forward one unit, then turn left on 0 and right on 1.

![[results/h09_dragons.png]]

| sequence | diameter after N steps | distinct points in 2²⁰ steps |
|---|---|---|
| paperfolding | N^0.50 | 559,117 |
| Collatz g(n) | N^0.45 | 247,912 |
| coin flips | N^0.51 | 226,744 |

The dragon curve never crosses itself, so it visits about N/2 points. The Collatz curve revisits points as often as a random walk does. **The Toeplitz structure does not produce a self-similar curve.** The reason is in [[The Escape-Time Fractal]] §4: paperfolding's stopping rule has one codeword per length and a finite-state description, while the Collatz rule has about 2^(0.95 e) codewords of length e. *Dead end* as a route to a fractal curve. The exponent 0.45 is a fit on one curve and I would not read anything into its distance from ½.

## 3. Integer points of the never-dropping set — Verified

For a negative integer the coefficient 3^o/2^j can stay above 1 for ever. Whether it does is decidable once the orbit enters a cycle: all three known negative cycles have multiplier above 1, so one further period settles it. Exact search over −10⁶ ≤ n ≤ −1:

    never-dropping negative integers: −1, −5, −17

These are the elements of smallest absolute value in the three cycles. With the self-test (every 2 ≤ n < 2²⁴ has finite τ, equal to its true stopping time) the integer points of K in [−10⁶, 2²⁴) are exactly these three.

## The −1 test

This note is the −1 test made concrete. The dropping structure is 2-adic and sign-blind, K has dimension 0.95 and measure zero, and it does contain integers: the negative ones that anchor the negative cycles. The conjecture says it contains no positive one.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h09_toeplitz.py     # about 5 minutes
```

## Prior art

Jacobs and Keane 1969 (Toeplitz sequences); Downarowicz 2005 (survey); Dekking, Mendès France and van der Poorten 1982 (*Folds!*); Terras 1976. The repo's `site/explore/sturmian-fractals.md` draws turtle curves of meta-sequences indexed by class; g(n) is indexed by n itself.

## Related

[[The Hilbert Layouts]] · [[The Escape-Time Fractal]] · [[00 Index]]
