---
tags: [research, openai-math, negative-results]
status: verified
created: 2026-12-12
---

# What does not help, and what would

Part of [[00 Index|OpenAI's maths results against this repo]].

Sixteen of the 379 families sit close to something in this repo without applying to it. This note says, for each group, what the statement is, why it does not apply as written, and what would have to be different. The full table is in [[Catalogue]]. Every statement of OpenAI's is **Claimed (OpenAI)**; the reasons are our reading of the descriptions and abstracts, not of the proofs.

## Sizes of gaps between powers of 2 and 3

How far the exclusion of cycles reaches is governed by one number: how close a power of 2 can come to a power of 3. The library uses Rhin's 1987 bound in the form that holds at every size, with exponent 13.3. No bound of this kind proves there are no cycles on its own. It turns into "a cycle of length k has an element below a fixed power of k", which still leaves every length to be searched ([[Lean Attack on Collatz]]).

| Family | What it states | Why it does not apply |
|---|---|---|
| 017 | The irrationality exponent of π | It is about π. Cycle bounds need the same kind of statement for log₂ 3. Family 382 is the one that claims it. |
| 022 | A metric statement about how well q·x approximates a target, for almost every x | "Almost every x" can never be applied to the single number log₂ 3. |
| 382 | Algebraic independence of real and p-adic logarithms (Schanuel-type, Leopoldt); and, on its Lean page, irrationality exponent 2 for numbers that include log 2 / log 3 | The first part is qualitative. The second applies, so this family is now counted as bearing on our work: beyond an unnamed length, a cycle of length k would have an element below about k². Used through the smallest element, no bound on \|k·log 2 − s·log 3\| can say more, and it excludes no cycle. An earlier version of this row called the whole family qualitative; that was wrong. See [[Tensor Geometry]]. |
| 383 | Effective abc | Applies, and never says more than the better of Rhin's bound and the trivial bound d ≥ 2^(k−1). See [[The abc Paper]]. |

**What would change something:** a bound of Rhin's kind with a smaller exponent, valid at every size, would shorten the searches. Family 382 claims the smallest exponent there can be, but only from an unnamed size on, so it shortens nothing as it stands. (Rhin's own exponent for large sizes is already smaller than 13.3; we recall 7.616 and did not check it in this session.) An abc inequality at exponent 2 with a constant below about 10^368 would re-prove Steiner's theorem without Rhin (`steiner_of_abc`). That number comes from this library's own 2966-step verification, not from the problem, and a longer verification would allow a larger constant. Neither would prove there are no cycles.

## Primes and factorisations

| Family | What it states | Why it does not apply |
|---|---|---|
| 011 | How p − 1 factors for primes p (Poisson–Dirichlet law, smooth shifted primes) | An odd Collatz step from a prime p leads to 3p + 1, a different shifted form. |
| 012 | The largest prime factors of n and n + 1 are independent | Stated for all n and the pair (n, n + 1). A Collatz step needs the pair (2m + 1, 3m + 2). This is the nearest miss in the collection. |
| 020 | Squarefree values of polynomials of degree ≥ 4 | Collatz iterates on a residue class are linear forms, where the squarefree density is classical. |
| 021, 026 | Gaps between primes, and between numbers coprime to a modulus | No statement about residue classes modulo 2^k, which is where the dropping class of a prime lives. |
| 028 | Bounded-step walks on Gaussian primes | The Z[i] analogue of prime gaps; nothing about Collatz-type maps on Z[i]. |
| 029 | Artin's conjecture on primitive roots, for integer bases | The cycle structure of the step modulo p depends on the multiplicative order of the fraction 3/2, which the statement does not cover. |
| 007 | Two-point Chowla for the Liouville function | **Applies.** See [[Liouville Across a Step]]. |
| 003, 384 | Zero-free half-plane; the Riemann hypothesis for Dirichlet characters | **Apply** to the prime counts of the Spec Z vault. See the index. |

**What would help:** 012 in residue classes or for general pairs of linear forms (it would say the largest prime factor of n and of its Collatz successor are independent); Chowla with constants uniform in the coefficients (the present statement handles a fixed number of steps, not a number of steps growing with n).

## Measures on fractals

| Family | What it states | Why it does not apply |
|---|---|---|
| 148 | Dimension of self-similar measures | Requires every map to contract. The Collatz pair x/2 and (3x+1)/2 has one expanding branch (ratio 3/2). The gap is the one already named in `docs/Conjectures/Proof Attempt - Adelic IFS Bridge.md`. |
| 153 | Absolute continuity of Bernoulli convolutions | One contraction ratio λ. The Collatz measure mixes the ratios 1/2 and 3/2. |

**What would help:** a dimension or absolute-continuity theorem for iterated function systems that contract only on average.

## Computation

| Family | What it states | Why it does not apply |
|---|---|---|
| 004, 242 | Statements about Diophantine equations and Diophantine encodings of enumerable sets | The set of n that reach 1 is enumerable, so these apply formally. They re-encode the question; they say nothing about whether every n is in the set. |
| 137 | Simulating a one-tape machine for time T in space T^(2/5) | A bound on the cost of a capped simulation. The open question for Collatz-like machines is halting with no cap. |
| 138 | Subset Sum faster than 2^(n/2) | The cycle equation is not a subset sum: the power of 3 attached to each term depends on the later odd steps. |
| 378 | A refutation of the exponential time hypothesis | Checked in an earlier session (note not on this branch): the gain appears only at sizes far beyond any computation, and none of the searches in this repo depends on the hypothesis. |
| 107, 379 | Matrix multiplication exponent 9/4 | Checked earlier ([[Matrix Multiplication Exponent]]): the 3 and the 2 count different things. Marked "no bearing" in the catalogue. |

## The pattern

Three kinds of statement recur in the near misses.

1. **About a different number.** π instead of log₂ 3; integer bases instead of 3/2; n + 1 instead of 3n + 1.
2. **About almost all, or all at once.** Metric statements and enumerability statements cannot be aimed at one orbit.
3. **Blind to the sign.** Everything that does apply (abc, Chowla, the Riemann hypothesis for characters, the irrationality exponent of log 2 / log 3) holds equally for 3x − 1 and usually for 5x + 1. This is the mirror test of [[Lean Attack on Collatz]]: such a statement cannot settle the conjecture, whatever else it gives.

## A watch list for the next release

If any of these appears in a later update, it is worth a second pass:

- an irrationality measure or a linear-forms bound for log 2 and log 3 with an explicit threshold (family 382 claims the exponent, with none);
- abc with a constant one can write down;
- Chowla or Elliott with uniformity in the coefficients, or a three-point version;
- the distribution of (3/2)^k modulo 1, Mahler's Z-numbers, or the digits of powers (the open item at the end of "Two Circles and a Gear" in the Spec Z vault);
- S-unit equations in the primes 2 and 3 with effective bounds;
- anything that tells +1 from −1.

`scripts/build_catalogue.py` rebuilds the catalogue from the release's table of contents, so a new release needs only new rows in `scripts/verdicts.json`.
