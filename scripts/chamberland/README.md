# Chamberland's continuous extension, and what it reads off the 2-adics

`f(x) = [4x + 1 − (2x+1)cos(πx)] / 4` — Chamberland (1996), a real-analytic map agreeing
with the shortened Collatz map `T(n) = n/2 | (3n+1)/2` on every integer (verified n = 0…199).

The **dropping time extends verbatim**: first k with `f^k(x) < x`. So dropping classes stop
being residue classes and become **intervals**. Define `width(n)` = the largest δ with every
real in (n−δ, n+δ) sharing n's dropping time.

## Results (1101 measurements, 11 classes, 596 subgroups, odd n < 30000)

Subgroup counts per class reproduce **A100982** exactly: 1, 1, 2, 3, 7, 12, 30, 85 …

**1. The size law is curvature.** `f''(n) = (2n+1)π²(−1)ⁿ/4` grows linearly, so the linear
approximation holds only for δ ≲ 1/n, predicting `log₂ width ≈ const − log₂ n`.

| | slope |
|---|---|
| predicted from f'' | −1 |
| **observed, median per-subgroup** | **−0.982** |
| global fit (contaminated by between-subgroup spread) | −1.221 |

Mean within-subgroup R² = 0.709.

**2. The prefactor reads the 2-adic residue class.** After the n⁻¹ correction, the subgroup
(= residue class mod 2^k) explains **58.3%** of the remaining variance.

**3. And that effect is monotone in the intercept — the numen.** With
`A = mean(log₂ width + log₂ n)` per subgroup, within a fixed class:

| class | subgroups | Pearson(c, A) | Spearman |
|---|---|---|---|
| (8,5) | 7 | +0.820 | +0.786 |
| (10,6) | 12 | +0.760 | +0.748 |
| (12,7) | 30 | +0.762 | +0.760 |
| (13,8) | 85 | +0.694 | +0.694 |
| **weighted** | **134** | **+0.722** | **+0.718** |

Permutation test (shuffle c within class, 2000 draws): **0/2000 reach |r| ≥ 0.72, p < 0.0005**.

Class (8,5) in full — c = 211, 227, 251, 259, 283, 287, 319 gives A = −4.58, −4.28, −3.64,
−5.01, −3.27, −3.13, −2.31: monotone in 6 of 7, with c = 259 the lone inversion.

**Reading.** Larger intercept → wider interval. An archimedean quantity is ordered by the
numen, the same 2-adic intercept that carries the cycle equation and the sign of the map.

## Caveats
- ~1.39 bits of within-subgroup scatter remain unexplained after the n⁻¹ law.
- Only 4 classes had ≥6 subgroups; everything rests on those.
- The `n mod 8` signal (r = −0.455) is **confounded** — 595/596 subgroups have constant
  n mod 8, and sampling was badly unbalanced (3 points at n≡1,5 vs 855 at n≡7). Not a finding.
- No mechanism is known for why larger c widens the interval.

## Also here
All 40 critical points of f on (0,40) fall into the trivial cycle {1,2}. With Chamberland's
negative-Schwarzian result that gives: **almost every real reaches {1,2}** — the continuous
problem is solved a.e. while the discrete one is open, because measure-1 in ℝ misses ℤ entirely.
`ρ_H = f'(1)·f'(2) = 3/4`, so MH1 says exactly "the trivial cycle is attracting."

Requires high precision (`mpmath`, dps ≥ 30): `cos(πx)` loses accuracy for large float x and
`f'` amplifies it ~160× per step at x = 100.
