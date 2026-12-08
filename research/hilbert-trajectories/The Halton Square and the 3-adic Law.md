---
tags: [3-adic, halton, baker-map, syracuse, multifractal, tao]
status: verified
created: 2026-11-30
---

# The Halton Square and the 3-adic Law (H7)

**Question.** Parity vectors fill 2-adic space exactly once. Is there a second direction, "vectors mod p", in which trajectories fill a space?

**Answer.** Yes, for p = 3 and only there. Put the integers in ℤ₂ × ℤ₃. They become the Halton points. One Collatz step is a baker-type map on that square: it stretches the 2-adic axis and squeezes the 3-adic axis. Along the 3-adic axis orbits settle into one fixed law. For 3x+1 that law fills ℤ₃ (it has a density), and it appears to sit exactly at a threshold: the density looks integrable but not square-integrable. For 5x+1 and 7x+1 the corresponding law is a fractal dust. **The inequality that makes the 3-adic law space-filling, q < 4, is the same inequality that makes orbits shrink on average.** That is the product formula read as a statement about filling space, not an independent fact: see the caveat in §3.

For primes p ≥ 5 there is nothing to find: by the Chinese remainder theorem n mod p is independent of the parity vector, and the repo's `Primes and the Circuit` note already records that odd primes other than 3 are invisible to the dropping class. *Dead end*, stated for completeness.

Scripts: `scripts/h07_halton_square.py`, `scripts/h07b_review_checks.py`. Numbers: `results/h07_halton_square.json`, `results/h07b_review_checks.json`.

## 1. The Halton square — Known, redrawn

Reverse the bits of n about the binary point and its trits about the ternary point. The points (x, y) so obtained are the Halton sequence in bases 2 and 3 (Halton 1960). The first 2^a 3^b integers put exactly one point in every 2^(−a) × 3^(−b) cell. That is the Chinese remainder theorem.

![[results/h07_halton_baker.png]]

One Terras step on this square:

- **n even:** the left half is stretched to full width (one bit is read) and its rows are permuted rigidly, because y → y/2 is an isometry of ℤ₃.
- **n odd:** the right half is stretched to full width and squeezed by 3 into the rows y ≡ 2 mod 3, because y → (3y+1)/2 contracts ℤ₃ by 3.

Average the two branches and a point has 4/3 preimages, the familiar branching rate of the Collatz tree. The squeeze is the repo's "3-adic lock"; the stretch is the causal cone.

## 2. The stationary law — Verified against orbits

On ℤ₃ the chain y → y/2 or (3y+1)/2, each with probability ½, has a unique stationary law π. Conditioning on the last odd step shows π is the law of Tao's Syracuse random variables (2022); its level-1 values are (0, 1/3, 2/3). Its entropy was computed to level 13 in `Information Radius.md` §8 on the SCRUM-65 branch, and the "capacity deficit" column there is reproduced here exactly.

The law mod 3^m is computed exactly, with no sampling, as the fixed point of a contraction, for m ≤ 17 (129 million residues).

**Checks.** 4,000,000 random 45-bit integers, 40 steps each, residues mod 81: χ² = 43.5 on 53 degrees of freedom. For 40 steps of a 45-bit integer the parities are exactly independent, so that is a check of the code. A check of real orbits beyond that regime: 120,000 random 256-bit integers iterated 600 steps, 2.3 times their bit length, give χ² = 48.9 on 53 degrees of freedom, and no residue divisible by 3.

![[results/h07_peano_density.png]]

The picture is π mod 3¹² on a Peano curve, the base-3 cousin of the Hilbert curve: residues mod 3^(2i) are squares of side 3^(−i). The blank third is the multiples of 3.

## 3. What kind of measure it is — Verified at the stated levels

| level m | 1 | 3 | 5 | 7 | 9 | 11 | 13 | 15 | 17 |
|---|---|---|---|---|---|---|---|---|---|
| capacity deficit m·log₂3 − H (bits) | 0.667 | 1.071 | 1.278 | 1.407 | 1.496 | 1.562 | 1.611 | 1.650 | 1.680 |
| 3^m Σπ² (squared L² norm of the density) | 1.667 | 2.604 | 3.534 | 4.466 | 5.398 | 6.334 | 7.273 | 8.214 | 9.157 |
| density at −1 | 2.0 | 4.8 | 11.0 | 24.9 | 56.1 | 126.3 | 284.5 | 640.2 | 1440.6 |

- **It has a density.** This follows from Tao's fine-scale mixing (2022, Proposition 1.14) in two lines that neither Tao nor the SCRUM-65 note writes down. The proposition bounds, by O(m^(−A)), the L¹ distance between the level-n law and its average over the fibres above level m. That distance is ‖f_n − f_m‖₁ for the level densities, so they are Cauchy in L¹ and converge to a density f.
- **Entropy deficit creeps up and flattens.** Its increments fall from 0.24 to 0.015 per level. A finite limit would mean ∫ f log f < ∞.
- **The squared L² norm grows by 0.47 per level** (increments 0.466 to 0.472 from level 5 to level 17), with no sign of stopping. If that continues the density is not square-integrable. Seventeen levels cannot settle a limit, so this is a *Conjecture*. The review found an exact identity that explains the steady growth and may lead to a proof:

      3^n Σπ_n² − 3^(n−1) Σπ_(n−1)² = Σ_{k≠0} 4^(−|k|) c_k,   c_k = 3^m Σ_r π_m(r) π_m(ψ_k r),   ψ_k(y) = 4^k y + (4^k − 1)/3,

  with m = n − 1. Each c_k is the overlap of the density with a rigid motion of itself. Re-checked here for n ≤ 12 to nine decimals; at level 11, c_±1 = 0.724, c₂ = 0.473, c₃ = 1.237. The increment stays near 0.47 as long as these overlaps stay bounded away from 0. My own first estimate of the slope, 0.667, assumed the overlaps were all 1 and was wrong.
- **The heaviest point is −1 at every level**, and the mass of its neighbourhood of radius 3^(−m) falls like 2^(−m): local dimension 0.6309 = log₃2, against 1 for a smooth density. The point −1 is the fixed point of the pure-tripling branch y → (3y+1)/2, so an integer is 3-adically close to −1 exactly while it is in a long run of odd steps: 2^k m − 1 → 3^k m − 1.
- **−1 is not the only singular point.** My draft said it was, and the review corrected it. Halving is an isometry of ℤ₃, so stationarity gives π(B(y/2, r)) ≥ ½ π(B(y, r)): every −2^(−k) is as singular as −1. At level 12 the densities at −1, −1/2, −1/4, −1/8, −1/16 are 190, 95, 142, 71, 36 times uniform, all with local dimension 0.630, while the median density on the units is 0.36. Because 2 is a primitive root mod 3^m these points are dense, so the density is unbounded in every neighbourhood.

**Why the threshold is exact.** Two independent copies of the chain choose the same number of halvings after an odd step with probability Σ 4^(−k) = 1/3, and each odd step contracts ℤ₃ by exactly 1/3. Agreeing codes for i steps cost 3^(−i) in probability and gain 3^i in resolution, so every level contributes the same amount to the squared norm. In terms of Rényi entropies H_r of the geometric law, H_r = log₂(2^r − 1)/(r − 1):

    D_r = min(1, H_r / log₂ q),      and  H₂ = log₂3 exactly.

*Heuristic*, checked numerically below. Only one direction is rigorous: agreeing codes force collisions, so D_r ≤ H_r/log₂q. So r = 2 is the critical order for q = 3 and for no other multiplier.

| multiplier | D₁ measured (last 3 levels) | predicted | D₂ measured | predicted | D₃ measured | predicted | heaviest point, local dim. |
|---|---|---|---|---|---|---|---|
| 3 | 0.9887, 0.9900, 0.9911 | 1 | 0.9463, 0.9492, 0.9518 | 1 | 0.8701, 0.8720, 0.8737 | 0.8856 | −1: 0.6309 (0.6309) |
| 5 | 0.8364, 0.8391, 0.8414 | 0.8614 | 0.6821, 0.6823, 0.6824 | 0.6826 | 0.6044, 0.6045, 0.6045 | 0.6045 | −1/3: 0.4307 (0.4307) |
| 7 | 0.7052, 0.7074, 0.7088 | 0.7124 | 0.5644, 0.5645, 0.5645 | 0.5646 | 0.5000 | 0.5000 | −1/5: 0.3562 (0.3562) |

![[results/h07_dimensions.png]]

D₁ = min(1, 2/log₂q) is the entropy 2 bits of a geometric step divided by the contraction log₂q. It is 1 exactly when q ≤ 4, which among odd multipliers means q = 3. The measured D₁ for q = 5 and 7 is still drifting upward at the last level (0.841 against 0.861, 0.709 against 0.712), so the table is consistent with the formula and does not confirm it to that precision. D₂ and D₃ match to three or four digits.

**So:** for 3x+1 the forward orbits fill the 3-adic direction; for 5x+1 they would occupy a set of dimension at most 0.86 in ℤ₅ and for 7x+1 one of dimension at most 0.71 in ℤ₇. The condition 2 ≥ log₂q for filling is the condition q ≤ 4 for the mean drift to be non-positive. **Caveat:** the two are the same statement by the product formula (see `docs/Conjectures/Proof Attempt - Adelic IFS Bridge.md`), so this is one fact seen from the 3-adic side, not a second one. Tao gives the same entropy count as a heuristic for why his Syracuse variables can be close to uniform (Remark 1.15 of the 2022 paper, according to the review, which read it).

## Labels

- Halton points, CRT, the baker description: **Known**.
- π is Tao's Syracuse law: **Known** (Tao 2022; SCRUM-65 note). That it has a density: **follows from** Tao's Proposition 1.14 by the two lines above.
- Entropy deficit to level 17, squared-norm increments of 0.47 per level to level 17, local dimension log₃2 at −1 and at every −2^(−k), the D_r table, the increment identity to level 12: **Verified** at the stated levels.
- "The density is not square-integrable", and more generally "in L^p exactly for p < 2": **Conjecture**.
- I did not find the L² statement or the Rényi spectrum in a brief search, and the review, which read Tao's paper, did not find them there either. Novelty unverified.

## The −1 test

Sign-blind. The 3-adic law is the same for positive and negative integers. Its heaviest point is −1 itself, and its other singular points are −1/2, −1/4, …: the law is shaped by the negative fixed point and cannot tell which side of zero an integer is on.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h07_halton_square.py     # about 3 minutes, 4 GB
.venv/bin/python research/hilbert-trajectories/scripts/h07b_review_checks.py   # 30 s
```

## Related

[[The Escape-Time Fractal]] · [[Light Cones and the Null-Cone Paper]] · [[Magnitude and Direction]] · [[00 Index]]
