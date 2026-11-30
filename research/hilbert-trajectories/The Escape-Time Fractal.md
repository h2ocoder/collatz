---
tags: [fractal, escape-time, dimension, ballot, sturmian]
status: verified
created: 2026-11-30
---

# The Escape-Time Fractal (H2)

**Question.** The hunch: the dropping classes are fractal. In what exact sense, and what are the numbers?

**Answer.** In parity coordinates the dropping time is an *escape time*, like the colouring of a Julia set. A parity word is alive while its lattice path stays above the line of slope log₃2. The dropping classes are the escape-time level sets and the never-dropping set K is what is left: a Cantor set of box dimension H(log₃2) = 0.94996 in ℤ₂, so 1.8999 of 2 on the Hilbert square. Each class is a finite union of squares. The fractal is the whole family and the set it closes in on.

The dimension, the comparison with 5x+1 and the barrier are **already in the repo**: `Nesting and the Never-Drain Fractal.md` on the SCRUM-30 branch (dimension 0.94996 to depth 800, 5x+1 fat, the −1 barrier), and the rate is Lagarias 1985. What this note adds is listed under each heading.

Script: `scripts/h02_escape_fractal.py` (about two minutes). Numbers: `results/h02_escape_fractal.json`.

![[results/h02_escape_q357.png]]

## 1. Exact survivor counts — Verified

S(j) is the number of parity words of length j that are still alive. A big-integer DP gives it exactly to j = 20,000. The first-drop counts reproduce OEIS A100982 (1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045) and the Kraft sum is 1 to float precision.

| depth j | log₂S(j)/j | with j^(−3/2) removed | two-point slope j → 2j, corrected |
|---|---|---|---|
| 100 | 0.87967 | 0.97933 | |
| 125 | | | 0.950958 |
| 500 | | | 0.950102 |
| 1000 | 0.93842 | 0.95337 | 0.949991 |
| 5000 | 0.94695 | 0.95064 | 0.949954 |
| 10000 | | | 0.949961 |
| 20000 | 0.94906 | 0.95013 | |
| theory | | | **0.9499555** |

So S(j) = G · 2^(0.94996 j) · j^(−3/2) with G between 10.35 and 11.20 for 10,000 ≤ j ≤ 20,000. The exponent 3/2 is the ballot (first-passage) factor. Numerically it is 1.5 ± 0.05.

**New here:** depth 20,000 (the earlier note stops at 800) and five-digit agreement with theory.

## 2. The prefactor and the rotation phase — Conjecture, with one failed prediction

Put φ(j) = ⌈j log₃2⌉ − j log₃2, the phase of the rotation by log₃2. I guessed that G depends on φ alone and predicted a closed form from a ballot factor linear in the margin: G ∝ ρ^φ (φ/(1−ρ) + ρ/(1−ρ)²) with ρ = log₂3 − 1.

- **The closed form is wrong.** It misses by up to 11% and has the wrong shape. *Dead end.*
- **Dependence on the phase alone looks right in the limit.** The spread of G inside a phase bin (50 bins) shrinks as depth grows:

| depth range | 300–999 | 1000–2999 | 3000–9999 | 10000–20000 |
|---|---|---|---|---|
| median spread within a bin | 7.4% | 2.8% | 1.4% | 0.75% |

That is consistent with G(j) → g(φ(j)) for some function g that varies by about 8% over the circle, with a correction of order 1/j. *Conjecture.* It matches in spirit the step function found for N(s) in `research/investigate-ternary-llms/Winkler Tail Bound.md`.

![[results/h02_survivors.png]]

## 3. Only the slope matters — Proved here (trivial), Verified

The escape rule never mentions the +1. So the picture is identical for 3x+1 and 3x−1, and for qx+1 it depends on q only through log_q 2.

| map | barrier slope | dimension of K | Haar measure of K | alive at 20 steps |
|---|---|---|---|---|
| 3x+1 (and 3x−1) | 0.6309 | 0.94996 | 0 | 2.6% |
| 5x+1 | 0.4307 | 1 | **0.17603** | 22.2% |
| 7x+1 | 0.3562 | 1 | **0.30075** | 31.0% |
| 9x+1 | 0.3155 | 1 | 0.38613 | |
| 11x+1 | 0.2891 | 1 | 0.40028 | |
| 13x+1 | 0.2702 | 1 | 0.41722 | |

The dimension is H(1/log₂q) below multiplier 4 and 1 above it. **New here:** the exact measures (the earlier note records only "a positive fraction" for q = 5).

![[results/h02_dimension_vs_multiplier.png]]

## 4. A fractal that is not self-similar: subtree complexity — Proved here, Verified

A self-similar fractal such as the Sierpinski gasket has finitely many distinct sub-pieces: below any node of its address tree you see one of a fixed list of subtrees. The Hilbert curve has 4. For the survivor tree the subtree below a node depends only on the node's altitude a = o·log₂3 − j, and it grows with a.

**Claim.** The number of distinct depth-d subtrees of the survivor tree is

    p(d) = 1 + #{(x, y) : x ≥ 0, y ≥ 1, x + y ≤ d, 2^(x+y) > 3^x}  ~  d² / (2 log₂3) = 0.3155 d².

**Proof.** A word w survives from altitude a iff a exceeds the threshold −min(prefix altitudes of w). The thresholds of words of length ≤ d are the positive numbers y − x(log₂3 − 1) with x + y ≤ d (take x odd steps then y even steps), all distinct because log₂3 is irrational. Altitudes realised by nodes are dense, so every gap between consecutive thresholds is occupied. ∎

Brute force over every realised node to level 700 agrees for d ≤ 10: 2, 4, 6, 9, 13, 17, 22, 28, 34, 41. At d = 128 the count is 5273 = 0.3218 d².

If log₂3 is replaced by a rational p/q the thresholds fall on a lattice and the count is linear in d:

| slope | d = 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| 3/2 | 16 | 32 | 64 | 128 | 256 |
| 8/5 | 27 | 67 | 147 | 307 | 627 |
| 19/12 | 28 | 95 | 286 | 670 | 1438 |
| log₂3 | 28 | 95 | 350 | 1345 | 5273 |

So the dropping fractal is the least complicated kind of fractal that is not self-similar: quadratic subtree complexity, driven by one irrational rotation. Its rational approximants are one-counter (ballot or Dyck-like) languages. The convergent 19/12 gives the same counts as log₂3 up to depth 16 and has parted from it by depth 32; 8/5 and 3/2 have already parted by depth 8.

## The −1 test

Sign-blind, as §3 says. K contains −1, −5 and −17 ([[Toeplitz Structure and the Collatz Dragon]] finds that these are its only integer points between −10⁶ and 2²⁴). A set of measure zero and dimension 0.95 can contain any particular point, so nothing here excludes a positive integer. This is the barrier already stated in the SCRUM-30 note.

## Prior art

Terras 1976 and Everett 1977 (almost every integer drops); Lagarias 1985 (the rate); OEIS A100982; Winkler; the SCRUM-30 note named above.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h02_escape_fractal.py
```

## Related

[[The Hilbert Layouts]] · [[How Far From a Hilbert Curve]] · [[00 Index]]
