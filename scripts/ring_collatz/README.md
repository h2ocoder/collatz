# Collatz maps in ℤ[i] and ℤ[ω]

Each ring has its own ramified prime, so each has its own Collatz map: divide by the
ramified prime π when you can, otherwise multiply by the smallest available multiplier
and correct by a unit so the result is divisible by π.

| ring | π | N(π) | residues mod π | multiplier | N(mult) |
|---|---|---|---|---|---|
| ℤ | 2 | 2 | {0,1} | 3 | 3 |
| ℤ[i] | 1+i | 2 | {0,1} | 3 | **9** |
| ℤ[ω] | 1−ω | 3 | {0,1,2} | 2 | 4 |

In ℤ[ω] the roles **swap**: 3 is what you divide by and 2 is what you multiply by
(`E(z) = z/(1−ω)` if `z≡0`, `2z+1` if `z≡1`, `2z−1` if `z≡2`; residue is `(a+b) mod 3`).

## The contraction criterion

A step multiplies the norm by `N(mult)` and then divides it by `N(π)` an expected
`E = N(π)/(N(π)−1)` times. So the map contracts iff

> **N(multiplier) < N(π)^(N(π)/(N(π)−1))**

| ring | test | verdict | measured |
|---|---|---|---|
| ℤ | 3 < 4 | contracts | — |
| ℤ[i] | 9 > 4 | **diverges** | 599/624 starts diverge; drift +0.372/step |
| ℤ[ω] | 4 < 5.196 | contracts | **2808/2808 starts terminate**; drift −0.0098/step |

**Why ℤ[i] fails:** there is no Gaussian prime of norm 3. Since 3 ≡ 3 (mod 4) it is inert,
with norm 9 — so the smallest available multiplier jumps straight past the threshold 4.
The margin "3 < 4" that makes rational Collatz work has no Gaussian counterpart.

## ℤ[ω] converges but has six cycles

Over all 2808 starts with |a|,|b| ≤ 26: no divergence, and **6 distinct cycles**
(4 up to `z → −z`):

| min norm | length | basin | note |
|---|---|---|---|
| 1 | 2 | 963 ×2 | `{ω, 1+2ω}` and its negative — the unit cycle, analogue of {1,2,4} |
| 631 | 43 | 27 ×2 | conjugate pair |
| 61 | 64 | 312 | self-negative |
| 67 | 64 | 516 | self-negative |

**Reading.** Contraction gives convergence, never uniqueness. This reproduces, from a new
direction, the conclusion of `research/investigate-ternary-llms/Why 3x+1 is Special.md`:
the single trivial cycle of 3x+1 is a Diophantine accident of `c = 1`, not a consequence of
the drift being negative. A ring can contract perfectly well and still have six attractors.

## Companion: `factor_split.py`

`gcd(3n+1, 3n−1) = 2` always, odd parts coprime always, `gcd(n, 3n±1) = 1` always — the two
sides share no odd prime and neither shares a prime with n. The primes of `9n²−1` partition
between the sides by whether `3n ≡ ±1 (mod p)`, measured at exactly 50/50 (mean 0.5000 over
23 primes). Prime splitting in both rings is governed by `p mod 12` — the conductor of the
compositum ℚ(ζ₁₂), and the same 12 as `A ≡ 1 (mod 12)` for every dropping class.
