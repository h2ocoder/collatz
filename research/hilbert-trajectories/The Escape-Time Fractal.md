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

S(j) is the number of parity words of length j that are still alive. A big-integer DP gives it exactly to j = 20,000. The first-drop counts are 1 for the even class followed by OEIS A100982 (1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045), and the Kraft sum is 1 to float precision.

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

So S(j) = G · 2^(0.94996 j) · j^(−3/2) with G between 10.35 and 11.20 for 10,000 ≤ j ≤ 20,000. The exponent 3/2 is the ballot (first-passage) factor one expects. Measured from pairs (j, 2j) with 5000 ≤ j ≤ 10,000 it is 1.496, with a spread of 0.03 across j that comes from G.

**New here:** depth 20,000 (the earlier note stops at 800) and five-digit agreement with theory.

## 2. The prefactor and the rotation phase — Conjecture, with one failed prediction

Put φ(j) = ⌈j log₃2⌉ − j log₃2, the phase of the rotation by log₃2. I guessed that G depends on φ alone and predicted a closed form from a ballot factor linear in the margin: G ∝ ρ^φ (φ/(1−ρ) + ρ/(1−ρ)²) with ρ = log₂3 − 1.

- **The closed form is wrong.** It misses by up to 13% and has the wrong shape. *Dead end.*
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

The dimension is H(1/log₂q) below multiplier 4 and 1 above it. **New here:** the measures (the earlier note records only "a positive fraction" for q = 5). They are the share still alive at depth 600, which is the limit to five digits.

![[results/h02_dimension_vs_multiplier.png]]

## 4. A fractal that is not self-similar: subtree complexity — Proved here, Verified

A self-similar fractal such as the Sierpinski gasket has finitely many distinct sub-pieces: below any node of its address tree you see one of a fixed list of subtrees. The Hilbert curve has 4. For the survivor tree the subtree below a node depends only on the node's altitude a = o·log₂3 − j, and it grows with a.

**Claim.** The number of distinct depth-d subtrees of the survivor tree is

    p(d) = 1 + #{(x, y) : x ≥ 0, y ≥ 1, x + y ≤ d, 2^(x+y) > 3^x}  ~  d² / (2 log₂3) = 0.3155 d².

**Proof.** A word w survives from altitude a iff a exceeds its threshold −min(prefix altitudes of w). Altitudes of nodes are ≥ 0, so only positive thresholds matter. A prefix with x odd and y even steps has altitude x(log₂3 − 1) − y, so the positive thresholds of words of length ≤ d are exactly the numbers y − x(log₂3 − 1) > 0 with x + y ≤ d: each is attained by the word 1^x 0^y, which has length ≤ d. They are distinct because log₂3 is irrational. Two altitudes give the same depth-d subtree iff no threshold lies between them (if one does, the word 1^x 0^y attaining it survives from one altitude and not from the other). The alive nodes 1^o 0^(j−o), o ≤ j < o·log₂3, have altitudes o·log₂3 − j, which are dense in (0, ∞), so every gap between consecutive thresholds is occupied, and the root lies in the lowest one. That gives one subtree per gap. ∎

(The four clarifying steps were asked for by the independent review.)

Brute force over every realised node to level 700 agrees for d ≤ 10: 2, 4, 6, 9, 13, 17, 22, 28, 34, 41. At d = 128 the count is 5273 = 0.3218 d².

If log₂3 is replaced by a rational p/q the thresholds fall on a lattice and the count is linear in d:

| slope | d = 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|
| 3/2 | 17 | 33 | 65 | 129 | 257 |
| 8/5 | 28 | 68 | 148 | 308 | 628 |
| 19/12 | 28 | 95 | 287 | 671 | 1439 |
| log₂3 | 28 | 95 | 350 | 1345 | 5273 |

(For a rational slope p/q a word of length p has threshold exactly 0, which sets the root apart from every other node, so the formula gains 1 once d ≥ p. My first table missed that; the review's brute force caught it, and the script now checks the rational formula by brute force at d = 4, 8, 10.)

So the dropping fractal is not self-similar, and it is only mildly not: it has polynomially many kinds of sub-piece, about 0.32 d², driven by one irrational rotation. Its rational approximants are one-counter (ballot or Dyck-like) languages with linearly many. The convergent 8/5 gives the same count as log₂3 at depth 8 and has parted by depth 16; 19/12 agrees to depth 16 and has parted by depth 32.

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
