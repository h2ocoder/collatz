---
tags: [summary, hilbert, locality, fractal]
status: complete
created: 2026-11-30
---

# Summary — What the Night Found

**No proof of the Collatz conjecture is claimed or approached here.** Everything below is either known mathematics redrawn, a short elementary argument, or a computation with its bound stated. Almost all of it is sign-blind: it holds just as well for −1, −5 and −17, so it cannot decide the conjecture. Each note says so.

An independent reviewer re-derived and recomputed the main claims from scratch before this summary was finalised. What it changed is listed at the end.

## The four questions, answered

**1. Map Collatz trajectories onto a Hilbert curve.** Done, four ways. The order in which integers are laid along the curve is the whole story. In natural order the dropping classes are a texture that is *less* clustered than a random shuffle. Reverse the bits, or use the parity vector as the address, and they become nested squares closing in on a fractal. Order the residues by the map's own tree and a Collatz step becomes short instead. → [[The Hilbert Layouts]]

**2. Is there a Hilbert-curve-like object underneath?** Yes, two, and they can be ranked against the Hilbert curve by how many states their machine needs at depth d:

| Hilbert curve | dropping (escape-time) tree | parity-vector conjugacy Q |
|---|---|---|
| 4 | ≈ 0.32 d² | 4^(d−1) |

The dropping classes are the escape-time level sets of a Cantor set of dimension 0.94996 (1.90 on the Hilbert square): a fractal that is not self-similar, with only polynomially many kinds of sub-piece. → [[The Escape-Time Fractal]], [[How Far From a Hilbert Curve]]

The hunch about "vectors mod p" is right for p = 3 and empty for other primes. In ℤ₂ × ℤ₃ the integers are the Halton points and a Collatz step is a baker-type map. → [[The Halton Square and the 3-adic Law]]

Trajectories that literally fill space exist: rational cycles that visit every class mod 2^k once. → [[De Bruijn Cycles]]

**3. What is locality here?** Two different things. Agreement in low bits gives a shared *past* (parallel orbits for exactly that many steps). Closeness in the ordinary sense gives a shared *future*: n and n+1 merge, at a step that ignores the size of n, 48% of the time within 60 steps, and the merging keeps accumulating. The object that measures the gap between two orbits is an affine map y = 3^d x + c. The idea "magnitude and direction, maybe a rotation matrix" survives in an exact form: orbit = magnitude × direction + offset, a word is a 2 × 2 affine matrix, and its action is a squeeze. → [[Coalescence and the Pair Chain]], [[Magnitude and Direction]]

**4. Is arXiv:2611.34924 relevant?** By analogy only. It is a quantum-gravity paper with no arithmetic in it. Its vocabulary (diamond, corner frame, relative boost) fits what was found tonight and extends the SCRUM-65 Schwarzschild dictionary. → [[Light Cones and the Null-Cone Paper]]

## Findings, ranked by how much I would stand behind them

| # | finding | label |
|---|---|---|
| 1 | The relative position of two orbits is an affine map (d, c) evolving as an explicit Markov chain; it reproduces the exhaustive densities mod 2²² exactly for six values of δ. Two neighbours merge when the difference of their word masses equals their distance | Proved here, Verified (and re-derived by the review) |
| 2 | Exact density of n merging with n+1 by step j, for all residues mod 2³²: 1/8, 3/16, 1/4, …, 0.4357 at j = 32 | Verified |
| 3 | The Collatz transducer's state is an affine map; Q has exactly 2^(2d−2) sections at depth d ≥ 3 (Hilbert: 4) | Proved here (the "every pair occurs" half is the review's argument), Verified to d = 6 |
| 4 | The survivor tree has 1 + #{x ≥ 0, y ≥ 1, x + y ≤ d, 2^(x+y) > 3^x} ≈ 0.3155 d² distinct depth-d subtrees; linear for any rational slope | Proved here, Verified to d = 10 |
| 5 | De Bruijn rational cycles visit every class mod 2^k exactly once; 2068 cycles checked exactly for k ≤ 5 | Proved here (corollary of Terras, Lagarias 1990), Verified |
| 6 | The share of integers with the same total stopping time as their successor is 61%, 74%, 84%, 90% at 64, 256, 1024, 2048 bits, each within 0.015 of what the pair chain predicts | Verified |
| 7 | The 3-adic stationary (Syracuse) law: squared norm of the density grows 0.47 per level to level 17; power-law singularities of local dimension log₃2 at −1 and at every −2^(−k), a dense set | Verified at those levels. "Not square-integrable" is a **Conjecture** |
| 8 | For qx+1 the q-adic law has D₂ = log 3/log q and D₃ = log 7/(2 log q) to three or four digits, and D₁ consistent with 2/log₂q: a fractal dust for q ≥ 5. Filling the 3-adic direction ⟺ q < 4 ⟺ negative drift (one fact, by the product formula) | Verified for q = 3, 5, 7; the formula is a heuristic with a rigorous upper bound |
| 9 | Box dimension of the never-dropping set to five digits at depth 20,000; measures 0.17603 (5x+1) and 0.30075 (7x+1) | Verified. The dimension itself is in the SCRUM-30 note and Lagarias 1985 |
| 10 | A layout in which a Collatz step is short: depth-first order of the residue map. 0.26 of the side and 34% unit steps, against 0.51 and 0% | Verified. Found by the review |
| 11 | Integer points of the never-dropping set in [−10⁶, 2²⁴): exactly −1, −5, −17 | Verified |
| 12 | One flipped bit is a wave packet whose edges move at the dictionary's c = 1 and g = 0.2075 | Verified. The bottom edge is the SCRUM-65 causal cone |
| 13 | The unmerged share of (n, n+1) in the pair chain decays like C·j^(−1/2), C = 11 ± 0.5 (exponent 0.485 on 12,000–100,000 steps), so merging is certain and the share in item 6 tends to 1 like 1 − C′/√(log n) | **Conjecture**, from simulation; a heuristic reason is in the note |
| 14 | The parity-vector portrait is biased at every level k ≤ 34. The bias splits exactly into a positive term from negative integers already in the cycles at −1, −5, −17 and a negative remainder | The split is Verified; that the cycles are the cause is a **Conjecture** |
| 15 | The survivor-count prefactor converges to a function of the rotation phase | **Conjecture**; within-bin spread 7.4% → 0.75% |

## Negative results

- **No continuity.** In mean jump length the Collatz-scrambled curve is within 0.2% of a random tree automorphism (1.652 against 1.655 ± 0.001 cells).
- **No dragon.** The canonical Collatz analogue of the paperfolding sequence draws a random-walk-like curve, not a self-similar one.
- **Natural order is not fractal.** It is hyperuniform texture. The fractal lives in the low bits.
- **No layout found that makes both the class and the step local.** The 2-adic orders do the first, the tree order does the second.
- **Other primes add nothing** beyond the Chinese remainder theorem.
- **A closed form I guessed for the survivor prefactor is wrong** by up to 13%.
- **The null-cone paper transfers no theorem.**

## What is new and what is not

Already in the repo or the literature: the conjugacy with the shift, the dimension 0.95, the 5x+1 contrast, the causal cone, the Schwarzschild dictionary, the Syracuse law and its entropy to level 13, De Bruijn graphs, rational cycles, Toeplitz sequences, and the notion of structurally merging neighbours (Garner 1985; LaTourette 2007 and Elia and Tucker 2015 under the name "corresponding stems").

New to this repo, as far as I can tell: the Markov chain on (d, c) with its densities and tail, the state counts, the subtree count, the De Bruijn cycles, the behaviour of the 3-adic density, the portrait split, the Hilbert, Peano and Halton pictures, and the reading of the null-cone paper. The literature search was brief, so "new" means "not found tonight", and items 3–5 are short enough to be folklore.

## The one thing I would look at first

The pair chain ([[Coalescence and the Pair Chain]]). It is exact and small, and it predicts something checkable about real integers that then checks out: bigger integers share a total stopping time with their neighbour more often, at the rate the chain gives.

## Open, concrete

1. Prove that the pair chain is recurrent to (0, 0). The note reduces it to a reflected fair walk in d carrying an offset ρ = c/3^d that follows the random 3x−1 recursion; what is missing is control of the parity of c and of the dependence between ρ and d.
2. Prove that the 3-adic density is not square-integrable. The review's identity writes each increment of the squared norm as a weighted sum of overlaps of the density with rigid motions of itself; a lower bound on those overlaps would do it.
3. The limit function g(φ) of the survivor prefactor.
4. Explain the negative remainder in the portrait bias, and find where E_k first changes sign. It is already below one σ at k = 33–35.
5. Is there a layout in which both the dropping class and the step are local, or a reason there cannot be?
6. Read Elia and Tucker (2015) and LaTourette (2007) properly and place the pair chain against them.

## What the independent review changed

The reviewer wrote its own code for every major claim. The pair chain, the densities, the section and subtree counts, the De Bruijn cycles, the escape-time numbers and the 3-adic tables all reproduced exactly. It also found these, all now corrected in the notes:

- **A false statement.** I wrote that −1 is the only singular point of the 3-adic density. Every −2^(−k) is equally singular, and they are dense.
- **A false generalisation.** I wrote that no layout can make a Collatz step short. The review built one that does.
- **Two wrong explanations.** The shortfall from ½ after a flipped bit decouples is not caused by re-merging. And a "late meeting" statistic of mine counted two orbits parked at 1 as meeting.
- **An arithmetic slip.** The σ column in the portrait table was half the right size, which made the bias look twice as significant and put a predicted sign change at k ≈ 50 instead of 40.
- **An off-by-one** in the subtree counts for rational slopes.
- **Labels that were too strong.** "Not square-integrable" and "the negative cycles explain the bias" were marked Verified and are conjectures. "Toeplitz sequence — Proved here" was conditional on the conjecture itself.
- **Half a proof missing.** The section count 2^(2d−2) was proved only as an upper bound; the review supplied the other half.
- **Prior art I had missed** on merging neighbours (Elia and Tucker 2015).

## Interactive pages

In `web/`, self-contained, and published as private artifacts: see [[00 Index]].
