---
tags: [collatz-tree, result, number-theory]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# N1: arithmetic along orbits

**Question.** Are the numbers met along an orbit ordinary numbers, arithmetically? And do the prime factors of n leave any trace on them?

**Answer.** Taken as a crowd, they are ordinary: odd, never a multiple of 3, otherwise indistinguishable from matched random numbers. But the factors of n do leave a trace, and it can be computed exactly. A prime factor of n is wiped out at the next odd step, then echoes for a few steps. And when n is prime, the next odd number is prime 0.88 times as often as it should be, where 0.88 is the twin prime constant divided by 3/4.

Script: `scripts/collatz_tree/n1_orbit_arithmetic.py`. Numbers: `results/n1_orbit_arithmetic.json`.

Write S(x) for the next odd number after x: 3x + 1 with every factor of 2 removed. S_j(n) is the j-th odd number after n.

## A. The crowd is ordinary

For every odd n from 1,000,001 to 1,999,999, each of S_1(n) … S_6(n) was compared with a **matched stranger**: a number of the same size with the same remainder mod 6.

| Odd steps after n | Primes: orbit / stranger | Prime factors (with repeats): orbit / stranger | Divisible by 5 |
|---|---|---|---|
| 1 | 21.67% / 21.54% | 2.293 / 2.293 | 20.00% |
| 2 | 22.27% / 22.19% | 2.273 / 2.274 | 20.00% |
| 3 | 22.82% / 22.77% | 2.254 / 2.256 | 20.00% |
| 4 | 23.38% / 23.41% | 2.236 / 2.236 | 20.00% |
| 5 | 23.90% / 24.03% | 2.218 / 2.215 | 20.00% |
| 6 | 24.42% / 24.39% | 2.202 / 2.201 | 19.99% |

No difference exceeds 1.6 standard errors, for these or for squarefree share, distinct prime factors, or divisibility by 7, 11, 13. The prime rate times ln(value) is 3.02 to 3.09; "odd and not a multiple of 3" predicts 3.

Label: **Negative** (no departure from the baseline), with a matched control. This answers the question notebook 06 left open. It is also part of question Q5 of `research/investigate-ternary-llms/Primes and the Circuit.md` on main, which expected a null and asked for one table. (Q5 also asks about the largest prime factor and smoothness. Those were not tested here.)

## B. A prime factor is erased, then echoes

x and 3x + 1 share no factor. So a prime p ≥ 5 that divides n **never** divides S_1(n). Label: **Proved** (one line; already point B of `Primes and the Circuit.md` on main).

After that there is memory. With k₁, k₂, … the numbers of halvings,

> S_j(n) = (3^j · n + c) / 2^(k₁ + … + k_j),  where c depends only on the halving counts.

If p divides n, then p divides S_j(n) exactly when p divides c. For j = 2, c = 3 + 2^k₁. For p = 5 that needs k₁ = 1, 5, 9, …, which has chance 1/2 + 1/32 + … = **8/15**. So if 5 divides n, it divides the second odd number after n more than half the time, against 1 in 5 for a random number.

![[figures/factor_echo.png]]

| p | Chance p divides S_1 … S_5, given p divides n (exact) | Measured |
|---|---|---|
| 5 | 0, 0.5333, 0.0622, 0.3428, 0.1208 | 0, 0.5333, 0.0622, 0.3428, 0.1208 |
| 7 | 0, 0.2857, 0.0816, 0.1283, 0.1358 | 0, 0.2857, 0.0816, 0.1283, 0.1356 |
| 11 | 0, 0.1251, 0.0288, 0.0800, 0.0939 | 0, 0.1251, 0.0288, 0.0801, 0.0940 |
| 13 | 0, 0.0010, 0.0583, 0.1810, 0.0435 | 0, 0.0010, 0.0583, 0.1810, 0.0434 |

Label: **Proved** (the halving counts of a random n are independent of n mod p; this is an exact statement about densities) and verified to three decimals or better (0.1356 measured against 0.1358 exact is the widest gap). The echo dies away geometrically; the rate is the second eigenvalue of the walk on remainders mod p (0.70 for p = 5, 0.53 for 7, 0.55 for 11, 0.62 for 13).

Prior art inside the repo. The mechanism is already on main: `Primes and the Circuit.md` (section 5 and Q1) shows that when p divides n, p divides the first value below n exactly when p divides a constant belonging to n's residue class (its "intercept"), and it tabulates how often that happens. The c in the formula above is that intercept, taken one odd step at a time. What is added here is the chance at each odd step, as exact fractions, and the rate at which the echo dies. The SCRUM-30 work also studied an operator of the same kind (3x + 1 acting on remainders mod p). The concrete echo numbers are not there. I have not checked that the two operators are normalised the same way, so treat the link as a pointer, not as agreement.

## C. Primes after primes

If n is prime, is S_1(n) prime as often as a matched stranger? No: **0.88 times as often.**

*Why.* For S_1(n) to be prime it must avoid every small prime q. A stranger avoids q with chance 1 − 1/q. But n is prime, so n is not a multiple of q, which leaves q − 1 possible remainders, and exactly one of them makes q divide 3n + 1. So S_1(n) avoids q with chance 1 − 1/(q − 1), which is smaller. Multiply the ratios over all primes q ≥ 5:

> ∏ (1 − 1/(q − 1)²) = (twin prime constant) / (3/4) = 0.6602 / 0.75 = **0.8802**

This is the standard prime-pair heuristic (Hardy–Littlewood, Bateman–Horn) applied to the pair (n, S_1(n)).

Each prime q ≥ 5 that *does* divide n turns the argument round: S_1(n) cannot be a multiple of q at all, which multiplies the chance by (q − 1)/(q − 2).

> chance that S_1(n) is prime ≈ (3 / ln S_1(n)) × 0.8802 × ∏ over primes q ≥ 5 dividing n of (q − 1)/(q − 2)

| Group of n | Measured ratio to a matched stranger | Predicted |
|---|---|---|
| n prime, 1M to 10M | 0.8836 ± 0.0034 | 0.8802 |
| n prime, 1M to 6M | 0.8887 ± 0.0045 | 0.8802 |
| 5 divides n (7, 11 do not) | 1.2013 ± 0.0051 | 1.2031 |
| 7 divides n (5, 11 do not) | 1.0836 ± 0.0058 | 1.0828 |
| 35 divides n (11 does not) | 1.4583 ± 0.0143 | 1.4437 |
| 385 divides n | 1.6232 ± 0.0494 | 1.6042 |
| every odd n | 0.9989 ± 0.0018 | 1.0000 |
| n prime, second odd number after | 1.1000 ± 0.0039 | 1.1048 |
| n prime, third odd number after | 0.9518 ± 0.0035 | 0.9522 |

Label: **Heuristic** (it rests on the same unproved assumption as the twin prime conjecture), verified here to within two standard errors in every row. The prime rows sit about 1.5 standard errors high; that is not a discrepancy, but it is the row to watch at larger sizes.

So a multiple of 35 is followed by a prime 1.46 times as often as chance, and a prime is followed by a prime 0.88 times as often. This is the clearest link found in this ticket between the factorisation of n and its orbit. It lasts a few steps and is gone.

A first version of the lag-2 prediction was wrong by 1.5% (four standard errors). It multiplied chances for different q that share the same halving count. The fix was to average over the halving counts first. The script's docstring records the corrected formula.

## What this does and does not say

It does not help with the conjecture. It says the orbit forgets the factorisation of n geometrically fast, with a computable echo. The prime-gaps investigation (SCRUM-74) found Bateman–Horn constants governing stopping *destinations*; this is the same phenomenon one odd step at a time.
