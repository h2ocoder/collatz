---
tags: [de-bruijn, rational-cycles, space-filling, hamiltonian]
status: verified
created: 2026-11-30
---

# De Bruijn Cycles: Trajectories That Fill Space (H8)

**Question.** Can a trajectory itself be space-filling, the way a Hilbert curve visits every cell once?

**Answer.** Yes, literally, but not with integers. For every k there are periodic Collatz orbits in the rationals that visit **every residue class mod 2^k exactly once per period**. There are 2^(2^(k−1) − k) of them and they come from De Bruijn sequences. Real integer orbits fill residue space at the rate of random visits, not at this optimal rate.

Script: `scripts/h08_debruijn_cycles.py`. Numbers: `results/h08_debruijn_cycles.json`.

![[results/h08_debruijn.png]]

## The construction — Proved here

A binary De Bruijn sequence of order k is a cyclic word of length L = 2^k in which every k-bit window appears exactly once. Read one as a periodic parity sequence. It has L/2 odd steps.

1. **There is exactly one rational with odd denominator that follows it**, and it is periodic (Lagarias 1990, *The set of rational cycles for the 3x+1 problem*):

       x = C(w) / (2^L − 3^(L/2)),   C(w) = Σ_j 3^(L/2 − 1 − j) 2^(d_j),

   with d_j the positions of the odd steps. The denominator is positive, so the cycle is positive.
2. **The residue of an orbit point mod 2^k is fixed by its next k parities** (Terras 1976).
3. Every window occurs once. So the L orbit points have L different residues mod 2^k. ∎

Equivalently the numerators form an integer cycle of x → x/2 or (3x + D)/2 with D = 2^L − 3^(L/2), and that cycle is a Hamiltonian cycle of the Collatz graph mod 2^k, which is the De Bruijn graph (Laarhoven and de Weger 2013).

This is a two-line corollary of known results and may be folklore. I have not seen it written down.

## The cycles — Verified in exact arithmetic

| k | period | cycles | D | smallest element | largest element |
|---|---|---|---|---|---|
| 1 | 2 | 1 | 1 | 1 | 2 |
| 2 | 4 | 1 | 7 | 0.714 | 2.857 |
| 3 | 8 | 2 | 175 | 0.417 | 4.709 |
| 4 | 16 | 16 | 58,975 | 0.171 | 9.415 |
| 5 | 32 | 2048 | 4,251,920,575 | 0.039 | 25.83 |

Every one of the 2068 cycles was built as an exact fraction, iterated once round, and checked to visit each class mod 2^k once.

- **k = 1 is the trivial cycle 1 → 2 → 1.** It is the order-1 De Bruijn cycle. The only integer cycle in the family.
- **k = 2:** 20/7 → 10/7 → 5/7 → 11/7, residues mod 4: 0, 2, 3, 1. As integers, the cycle 5 → 11 → 20 → 10 of 3x+7.
- **k = 3:** numerators over 175: (824, 412, 206, 103, 242, 121, 269, 491) with residues mod 8: 0, 4, 2, 1, 6, 7, 3, 5; and (584, 292, 146, 73, 197, 383, 662, 331) with residues 0, 4, 6, 7, 3, 1, 2, 5.

Two of the 16 cycles for k = 4 and 788 of the 2048 for k = 5 have a fraction that reduces.

## Integers shadow them — Verified

An integer that agrees with a cycle point in enough low bits follows it for a while. The smallest positive integer whose first 2^k iterates hit every class mod 2^k exactly once:

| k | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| n | 1 | 6 | 37 | 3281 | 2,980,791 |

For example 6 → 3 → 5 → 8 has residues 2, 3, 1, 0 mod 4, and 37 → 56 → 28 → 14 → 7 → 11 → 17 → 26 has residues 5, 0, 4, 6, 7, 3, 1, 2 mod 8.

## How fast real orbits fill residue space — Verified

One random 4000-bit integer takes 20,290 Terras steps to reach 1. Share of classes mod 2^k visited after t·2^k steps:

| | t = 1 | t = 3 | t = 8 |
|---|---|---|---|
| mod 2⁸ | 0.621 | 0.945 | 1.000 |
| mod 2¹⁰ | 0.615 | 0.962 | 0.998 |
| mod 2¹² | 0.642 | 0.950 | |
| random visits, 1 − e^(−t) | 0.632 | 0.950 | 0.9997 |
| De Bruijn cycle | 1 | | |

**This orbit visits residue classes like a sequence of random draws.** That is what Terras's theorem predicts for the first log₂n steps, and for this one orbit it continues to hold well beyond them.

## The −1 test

The cycles are 2-adic and rational objects. For each De Bruijn word the same construction with 3x−1 gives the negative of the cycle. Nothing here concerns integer orbits reaching 1.

## Prior art

Terras 1976; Lagarias 1990 (rational cycles); Laarhoven and de Weger 2013 (*The Collatz conjecture and De Bruijn graphs*, Indag. Math. 24, 971–983); Karras and de Weger 2026 on modular Collatz graphs.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h08_debruijn_cycles.py
```

## Related

[[The Hilbert Layouts]] · [[How Far From a Hilbert Curve]] · [[00 Index]]
