---
tags: [research, openai-math, liouville, chowla, lean, factorisation]
status: verified
created: 2026-12-12
---

# Liouville across a step

Part of [[00 Index|OpenAI's maths results against this repo]].

**The question.** Suppose you know one thing about the prime factorisation of n: whether it has an even or an odd number of prime factors. Does that tell you anything about the number the Collatz map sends n to?

**The answer, conditional on one statement in OpenAI's release.** Only what the halvings tell you. After k steps, the average of λ(n)·λ(T^k n) tends to (−1)^k / 2^k. All of that comes from the numbers divisible by 2^k, whose k steps are all halvings. On every other residue class modulo 2^k the average tends to zero. This is now a machine-checked consequence of OpenAI's statement.

**What it is not.** The same holds for 3x − 1 and for 5x + 1. So it says nothing about whether orbits fall.

## The Liouville function

λ(n) is +1 when n has an even number of prime factors, counted with repetition, and −1 when it has an odd number.

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| factors | – | 2 | 3 | 2·2 | 5 | 2·3 | 7 | 2·2·2 | 3·3 | 2·5 | 11 | 2·2·3 |
| λ(n) | + | − | − | + | − | + | − | − | + | + | − | − |

It is the simplest record of a factorisation that multiplies: λ(a·b) = λ(a)·λ(b). Multiplying or dividing by a prime flips it. So halving flips λ, and tripling flips λ.

## What a step does to λ

- **Even step, n → n/2.** One prime factor fewer. λ flips. No uncertainty.
- **Odd step, n → (3n + 1)/2.** Tripling flips λ, halving flips it back, and in between there is the + 1. Nobody knows what adding 1 does to a factorisation. Chowla's conjecture (1965) says: nothing systematic. The signs of λ(m) and λ(m + 1) behave like independent coin flips.

So the whole question is the + 1, as everywhere in this repo.

## What OpenAI claims

Everything in this section is **Claimed (OpenAI)**: family 007, manuscript "Ordinary two-point correlations of multiplicative functions" (24 September 2026). The manuscript is unrefereed and was written by a model.

> **Theorem 1.1 of the manuscript; `liouville_log_saving` in Lean.** There is an absolute c > 0 such that for whole numbers a₁, a₂ ≥ 1 and b₁, b₂ ≥ 0 with a₁·b₂ ≠ a₂·b₁ there is a C with
> \|Σ_{n ≤ X} λ(a₁n + b₁)·λ(a₂n + b₂)\| ≤ C · X / (log X)^c for all X ≥ 3.

Things to know:

- The condition a₁·b₂ ≠ a₂·b₁ says the two forms are **not proportional**. If they were, the product would be the constant λ(a₁)·λ(a₂) and nothing could cancel.
- The exponent c is absolute but tiny. The manuscript gives it as a product of its constants; they force c ≤ 1/12,000,000.
- The constant C depends on all four coefficients, and the manuscript says the implied constants "need not be effective, and no uniformity for coefficients growing with X is asserted".
- Earlier work, as the manuscript describes it: Tao (2016) proved the result for a logarithmic average with no rate; Helfgott and Radziwiłł, and Pilatte, gave rates for logarithmic averages; for ordinary averages, Matomäki and Radziwiłł showed that each such correlation stays a fixed amount below its trivial size at every large cutoff, and Tao and Teräväinen, and Klurman, Mangerel and Teräväinen, proved cancellation outside an exceptional set of cutoffs. The claimed new content is an ordinary average at every cutoff.
- Lean: the challenge statement matches Theorem 1.1 in quantifiers and ranges. The release's `lean/docs/007.md` says the family is formalized, but its `lean/formalization.yaml` has no entry for this paper. We did not rebuild the proof.

The same family states a version of Elliott's conjecture for two forms (`affine_corrected_elliott`): for any two bounded multiplicative functions, one of which stays far from every Dirichlet character, the average tends to zero. No rate.

## Why the Collatz map fits the statement exactly

Fix k and a residue r modulo 2^k. Terras (1976): on the class n = 2^k·t + r the k-th iterate is a straight line in t,

> T^k(2^k·t + r) = 3^s·t + d,   s = the number of odd steps of r in k steps,   d = T^k(r).

So λ(n)·λ(T^k n) along the class is exactly a two-point sum of the forms 2^k·t + r and 3^s·t + d. Are they proportional? The orbit formula says 2^k·d − 3^s·r is the carry: the accumulated contribution of the + 1s. It is positive as soon as there is one odd step (`class_forms_not_proportional`). And the only class with no odd step is r = 0.

For k = 2:

| class r mod 4 | steps | n | T²(n) | proportional? |
|---|---|---|---|---|
| 0 | even, even | 4t | t | yes: λ(4t)·λ(t) = +1 always |
| 1 | odd, even | 4t + 1 | 3t + 1 | no |
| 2 | even, odd | 4t + 2 | 3t + 2 | no |
| 3 | odd, odd | 4t + 3 | 9t + 8 | no |

**The + 1 is what makes the two forms independent.** For the map n → 3n/2 with the + 1 deleted, every class would be proportional and λ would be remembered perfectly.

## What is proved here

File `lean/CollatzHopf/Collatz/Liouville.lean`. OpenAI's statements are transcribed as propositions (`LiouvilleLogSaving`, `AffineCorrectedElliott`) and used only as hypotheses. All theorems pass the axiom audit.

| Lean theorem | In words | Label |
|---|---|---|
| `class_forms_not_proportional` | With an odd step among the first k, the forms 2^k·t + r and 3^s·t + d are not proportional. | Proved here, unconditional |
| `stepCorr_two_pow_mul` | On multiples of 2^k, λ(n)·λ(T^k n) = (−1)^k exactly. | Proved here, unconditional |
| `liouville_class_of_logSaving` | On every class with an odd step, \|Σ_{t ≤ X} λ(n)·λ(T^k n)\| ≤ C · X / (log X)^c. One c for all classes; C depends on k and r. | Proved here, conditional on `LiouvilleLogSaving` |
| `liouville_iterate_average_of_logSaving` | \|Σ_{n < 2^k·M} λ(n)·λ(T^k n) − (−1)^k·(M − 1)\| ≤ C · M / (log M)^c + 2^(k+1). Divide by 2^k·M: the average tends to (−1)^k / 2^k. | Proved here, conditional on `LiouvilleLogSaving` |
| `elliott_class_of_affineCorrectedElliott` | Same classes, any two bounded multiplicative functions f, g with one of them far from every character: the average of f(n)·g(T^k n) tends to zero. | Proved here, conditional on `AffineCorrectedElliott` |
| `log_average_class_of_tao` | Same classes, with weights 1/t in place of equal weights: Σ_{t ≤ N} λ(n)·λ(T^k n)/t = o(log N). | Proved here, conditional on `TaoLogChowla`, which is a **published theorem** (Tao 2016), not a claim of OpenAI's |
| `liouville_odd_step_of_logSaving` | One odd step, n = 2t + 1 → 3t + 2. | Proved here, conditional |
| `liouville_mirror_odd_step_of_logSaving`, `liouville_cousin_odd_step_of_logSaving` | The same bound for 3x − 1 (2t + 1 → 3t + 1) and for 5x + 1 (2t + 1 → 5t + 3). | Proved here, conditional |

In Lean the ordinary-average results are bounds with OpenAI's rate, not limits: "tends to" in this note is what the bound gives after dividing by the number of terms. Only the form resting on Tao's theorem is stated as a limit.

Exact cross-checks of every unconditional identity: `tests/test_lean_liouville.py`.

### What does not depend on OpenAI

The qualitative statement, read with a logarithmic average, was already within reach. Tao proved in 2016 that for two forms that are not proportional, Σ_{n ≤ x} λ(a₁n + b₁)·λ(a₂n + b₂)/n = o(log x). That is a refereed theorem. Applied to a residue class it gives `log_average_class_of_tao`: λ is forgotten across any fixed number of steps containing an odd one, in the logarithmic sense. We did not find this application written down, and we did not search for it thoroughly; it is a one-line consequence of Terras's affine form and Tao's theorem, so it may well be folklore.

What OpenAI's statement would add is the ordinary average (every n counts the same) and a rate. In Lean, Tao's theorem enters the same way Rhin's does: as a named hypothesis, transcribed from the theorem as it is commonly quoted and restricted to non-negative shifts. The paper was not consulted in this session.

## Measured

**Verified** by `scripts/liouville_step.py`, numbers in `results/liouville_step.json`. A measurement is not a proof of an asymptotic statement; it shows what the numbers do in range.

The sum is S_k(N) = Σ_{n < N} λ(n)·λ(T^k n) with N = 2^26 = 67,108,864. The prediction for S_k/N is (−1)^k / 2^k. D is what is left after subtracting the exact contribution (−1)^k·(M − 1) of the multiples of 2^k. If the remaining signs were independent coin flips, D would be of the size of √N.

| k | S_k / N | (−1)^k / 2^k | D | D / √N |
|---|---|---|---|---|
| 1 | −0.500043 | −0.500000 | −2,884 | −0.35 |
| 2 | +0.250164 | +0.250000 | +11,032 | +1.35 |
| 3 | −0.125006 | −0.125000 | −392 | −0.05 |
| 4 | +0.062382 | +0.062500 | −7,896 | −0.96 |
| 5 | −0.031178 | −0.031250 | +4,800 | +0.59 |
| 6 | +0.015600 | +0.015625 | −1,662 | −0.20 |
| 7 | −0.007695 | −0.007813 | +7,876 | +0.96 |
| 8 | +0.003893 | +0.003906 | −892 | −0.11 |

Out of 67 million terms, the part not explained by the halvings is a few thousand. The eight rows are not eight independent trials: the class of 2r modulo 2^k at N is exactly minus the class of r modulo 2^(k−1) at N/2, so part of each row repeats the row above. Its root-mean-square size over the eight rows is 0.72·√N. A control that replaces λ(T^k n) by pseudo-random signs gives 0.96·√N (16 seeds). The Collatz sums are no larger than noise.

Class by class, for k ≤ 3 (each class has about N / 2^k members):

| k | class | n → T^k(n) | class sum | sum / √size |
|---|---|---|---|---|
| 1 | 0 | 2t → t | −33,554,431 | exact: every term is −1 |
| 1 | 1 | 2t + 1 → 3t + 2 | −2,884 | −0.50 |
| 2 | 0 | 4t → t | +16,777,215 | exact: every term is +1 |
| 2 | 1 | 4t + 1 → 3t + 1 | +4,100 | +1.00 |
| 2 | 2 | 4t + 2 → 3t + 2 | +7,064 | +1.72 |
| 2 | 3 | 4t + 3 → 9t + 8 | −132 | −0.03 |
| 3 | 0 | 8t → t | −8,388,607 | exact: every term is −1 |
| 3 | 1 … 7 | seven classes with an odd step | between −2,180 and +2,228 | between −0.75 and +0.77 |

Over all 502 classes with an odd step for k = 1 … 8, the root-mean-square of sum / √size is 0.96; the control gives 1.00.

**The mirror and the cousin behave the same**, as the Lean theorems say they must:

| map | largest \|S_k/N − (−1)^k/2^k\| over k = 1 … 8 | largest \|D\| / √N |
|---|---|---|
| 3x + 1 | 0.00016 | 1.35 |
| 3x − 1 | 0.00015 | 1.27 |
| 5x + 1 | 0.00051 (smaller N for k ≥ 4) | 1.53 |

The sieve behind these numbers agrees with the published values (OEIS A090410; Tanaka 1980, quoted from memory, not fetched) of the summatory function L(x) = Σ_{n ≤ x} λ(n) at 10⁶, 10⁷, 10⁸ and 10⁹ (−530, −842, −3,884, −25,216) and the first x ≥ 2 with L(x) > 0, which is 906,150,257 (Pólya's conjecture fails there).

## The three barrier tests

- **Mirror (3x − 1).** Fails, and the failure is a theorem: `liouville_mirror_odd_step_of_logSaving`. The proof never asks which odd branch it is, only that the two forms are not proportional.
- **Cousin (5x + 1).** Fails the same way: `liouville_cousin_odd_step_of_logSaving`.
- **No finite stage.** Fails. Each number of steps k is a separate statement with its own constant, and nothing is uniform in k. See the next section.

So this is a statement about **independence**, not about descent. It says the multiplicative structure of n, as far as λ sees it, is forgotten after one odd step. The Spec Z vault said in S1 that an orbit "forgets all its odd prime factors at every odd step"; this is the first form of that sentence in this repo with a proof attached: conditional on OpenAI's claim for the ordinary average with a rate, and resting only on Tao's published theorem for the logarithmic average.

## What it does not give

1. **No uniformity in k.** The constant C depends on k. An orbit of n has about log n steps. To say anything along a whole orbit one would need the bound with k growing like log X, and the manuscript states plainly that it asserts no such uniformity.
2. **Two points only.** It covers λ(n)·λ(T^k n). It does not cover three-point products such as λ(n)·λ(T n)·λ(T² n). For an odd number of points the published results are for logarithmic averages (Tao and Teräväinen); family 007 claims nothing for three points.
3. **λ only, with a rate.** For other multiplicative functions the Elliott form gives convergence with no rate, and it excludes exactly the character-like functions. Those are the subject of [[The Multiplicative Picture]].

## Sources

- OpenAI, family 007, *Ordinary two-point correlations of multiplicative functions*, 24 September 2026; Lean statements in `external/openai-math/lean/ComparatorChallenges/OrdinaryTwoPointCorrelations.lean`; commit `0a7d702`.
- S. Chowla, *The Riemann Hypothesis and Hilbert's Tenth Problem*, 1965 (the conjecture).
- T. Tao, *The logarithmically averaged Chowla and Elliott conjectures for two-point correlations*, Forum Math. Pi 4 (2016).
- R. Terras, *A stopping time problem on the positive integers*, Acta Arith. 30 (1976) (the affine form on a residue class).
