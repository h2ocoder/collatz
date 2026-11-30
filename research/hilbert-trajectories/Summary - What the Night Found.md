---
tags: [summary, hilbert, locality, fractal]
status: complete
created: 2026-11-30
---

# Summary — What the Night Found

**No proof of the Collatz conjecture is claimed or approached here.** Everything below is either known mathematics redrawn, a short elementary argument, or a computation with its bound stated. Almost all of it is sign-blind: it holds just as well for −1, −5 and −17, so it cannot decide the conjecture. Each note says so.

## The four questions, answered

**1. Map Collatz trajectories onto a Hilbert curve.** Done, three ways. The order in which integers are laid along the curve is the whole story. In natural order the dropping classes are a texture that is *less* clustered than a random shuffle. Reverse the bits, or use the parity vector as the address, and they become nested squares closing in on a fractal. → [[The Hilbert Layouts]]

**2. Is there a Hilbert-curve-like object underneath?** Yes, two, and they can be ranked against the Hilbert curve by how many states their machine needs at depth d:

| Hilbert curve | dropping (escape-time) tree | parity-vector conjugacy Q |
|---|---|---|
| 4 | ≈ 0.32 d² | 4^(d−1) |

The dropping classes are the escape-time level sets of a Cantor set of dimension 0.94996 (1.90 on the Hilbert square): a fractal that is not self-similar, and the mildest kind there is. The conjugacy is as scrambled as a random prefix-preserving map. → [[The Escape-Time Fractal]], [[How Far From a Hilbert Curve]]

The hunch about "vectors mod p" is right for p = 3 and empty for other primes. In ℤ₂ × ℤ₃ the integers are the Halton points and a Collatz step is a baker-type map. → [[The Halton Square and the 3-adic Law]]

Trajectories that literally fill space exist: rational cycles that visit every class mod 2^k once. → [[De Bruijn Cycles]]

**3. What is locality here?** Two different things. Agreement in low bits gives a shared *past* (parallel orbits for exactly that many steps). Closeness in the ordinary sense gives a shared *future*: n and n+1 merge, at a step that ignores the size of n, 48% of the time within 60 steps, and the merging keeps accumulating. The object that measures the gap between two orbits is an affine map y = 3^d x + c. The idea "magnitude and direction, maybe a rotation matrix" survives in an exact form: orbit = magnitude × direction + offset, a word is a 2 × 2 affine matrix, and its action is a squeeze. → [[Coalescence and the Pair Chain]], [[Magnitude and Direction]]

**4. Is arXiv:2611.34924 relevant?** By analogy only. It is a quantum-gravity paper with no arithmetic in it. Its vocabulary (diamond, corner frame, relative boost) fits what was found tonight and extends the SCRUM-65 Schwarzschild dictionary. → [[Light Cones and the Null-Cone Paper]]

## Findings, ranked by how much I would stand behind them

| # | finding | label |
|---|---|---|
| 1 | The relative position of two orbits is an affine map (d, c) evolving as an explicit Markov chain; it reproduces the exhaustive densities mod 2²² exactly for six values of δ | Proved here, Verified |
| 2 | Exact density of n merging with n+1 by step j, for all residues mod 2³²: 1/8, 3/16, 1/4, …, 0.4357 at j = 32 | Verified |
| 3 | The Collatz transducer's state is an affine map; Q has exactly 2^(2d−2) sections at depth d ≥ 3 (Hilbert: 4) | Proved here, Verified to d = 6 |
| 4 | The survivor tree has 1 + #{x ≥ 0, y ≥ 1, x + y ≤ d, 2^(x+y) > 3^x} ≈ 0.3155 d² distinct depth-d subtrees; linear for any rational slope | Proved here, Verified to d = 10 |
| 5 | De Bruijn rational cycles visit every class mod 2^k exactly once; 2068 cycles checked exactly for k ≤ 5 | Proved here (corollary of Terras, Lagarias 1990), Verified |
| 6 | The 3-adic stationary (Syracuse) law has a density that is not square-integrable: squared norm grows 0.47 per level to level 17; singular point −1 with local dimension log₃2 | Verified |
| 7 | For qx+1 the q-adic law has D₁ → 2/log₂q, D₂ = log 3/log q, D₃ = log 7/(2 log q): a fractal dust for q ≥ 5. Filling the 3-adic direction ⟺ q ≤ 4 ⟺ non-positive drift | Verified (q = 3, 5, 7), heuristic derivation |
| 8 | Box dimension of the never-dropping set to five digits at depth 20,000; exact measures 0.17603 (5x+1) and 0.30075 (7x+1) | Verified. The dimension itself is in the SCRUM-30 note and Lagarias 1985 |
| 9 | The parity-vector portrait is biased at every level k ≤ 34, and the bias is the footprint of the negative cycles | Verified to k = 28 for the explanation |
| 10 | Integer points of the never-dropping set in [−10⁶, 2²⁴): exactly −1, −5, −17 | Verified |
| 11 | One flipped bit is a wave packet whose edges move at the dictionary's c = 1 and g = 0.2075 | Verified. The bottom edge is the SCRUM-65 causal cone |
| 12 | The unmerged share of (n, n+1) decays like 11.3·j^(−1/2) (measured exponent 0.485 on 12,000–100,000 steps), so the share of n with the same total stopping time as n+1 should tend to 1 like 1 − C/√(log n). On real integers the share is 61%, 74%, 84%, 90% at 64, 256, 1024, 2048 bits, each within 0.015 of the chain's prediction | **Conjecture** for the limit; the figures are Verified |
| 13 | The survivor-count prefactor converges to a function of the rotation phase | **Conjecture**; within-bin spread 7.4% → 0.75% |

## Negative results

- **No continuity.** The Collatz-scrambled curve is as discontinuous as a random tree automorphism (mean jump 1.652 against 1.655 ± 0.001 cells). No layout makes a single Collatz step short.
- **No dragon.** The canonical Collatz analogue of the paperfolding sequence draws a random-walk-like curve, not a self-similar one.
- **Natural order is not fractal.** It is hyperuniform texture. The fractal lives in the low bits.
- **Other primes add nothing** beyond the Chinese remainder theorem.
- **A closed form I guessed for the survivor prefactor is wrong** by up to 11%.
- **The null-cone paper transfers no theorem.**

## What is new and what is not

Already in the repo or the literature: the conjugacy with the shift, the dimension 0.95, the 5x+1 contrast, the causal cone, the Schwarzschild dictionary, the Syracuse law and its entropy to level 13, De Bruijn graphs, rational cycles, Toeplitz sequences.

New to this repo, as far as I can tell: items 1–7, 9 and 12 above, the Hilbert, Peano and Halton pictures, and the reading of the null-cone paper. I searched the literature only briefly, so "new" means "not found tonight", and items 3–5 are short enough to be folklore.

## The one thing I would look at first

The pair chain ([[Coalescence and the Pair Chain]]). It is exact, small, and nobody seems to have written it down. It turns "nearby integers behave alike" into a random walk with a reflecting barrier, and it predicts something checkable about real integers: the share of consecutive integers with equal total stopping time should rise slowly toward 1.

## Open, concrete

1. Prove that the pair chain is recurrent to (0, 0). The note reduces it to a reflected fair walk in d carrying an offset ρ = c/3^d that follows the random 3x−1 recursion; what is missing is control of the parity of c and of the dependence between ρ and d.
2. Does 3^m Σπ² grow exactly linearly? Identify the slope 0.47 as a cross-correlation constant of the 3-adic density.
3. The limit function g(φ) of the survivor prefactor.
4. Does E_k change sign past k ≈ 50, as the (4/3)^k versus 2^(k/2) comparison predicts?
5. A proper literature search on consecutive equal stopping times (Garner 1985, LaDue 2018) before calling item 1 new.

## Interactive pages

In `web/`, self-contained, and published as private artifacts: see [[00 Index]].
