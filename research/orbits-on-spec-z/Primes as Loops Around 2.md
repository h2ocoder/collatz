---
tags: [primes, frobenius, cyclotomic, chebyshev-bias, riemann-hypothesis, dropping-class]
status: verified
created: 2026-12-10
---

# Primes as Loops Around 2 (S4)

**Question.** In the picture where primes are points, what is the dropping class of a prime?

**Answer.** It is the prime's Frobenius element in the tower of number fields that is branched only at the point 2. In the "primes are knots" form of the analogy, it records how p winds around 2. That is a restatement of "the class depends on p mod 2^e", but it puts the question where the Riemann hypothesis speaks: how well do primes fill a set of Frobenius elements? The answer predicts three things about dropping classes, all of which show in the data up to 10⁹. Class 3 runs behind (Chebyshev's bias). The other classes share its deficit in proportion to their size. And every class is filled more evenly than chance, which explains the hyper-uniformity the repo noticed in June.

Script: `scripts/s04_primes_as_loops_around_2.py`. Numbers: `results/s04_primes_as_loops_around_2.json`.

![[results/s04_primes_as_loops_around_2.png]]

## 1. The dictionary — Known

Adjoin the 2^e-th roots of unity to Q. The resulting field is branched over the point 2 and over no other prime, and its symmetry group is (Z/2^e)^×: the residue a acts by ζ → ζ^a. Each odd prime p has a Frobenius element in that group, and it is p mod 2^e. Taking all e at once, the group is Z₂^×, the odd 2-adic integers, and by the Kronecker–Weber theorem this tower is the largest abelian cover of Spec Z branched only at 2 (and ∞).

A dropping class is a finite union of residue classes mod 2^e ([[Three Points]], the tree at 2). So:

> The dropping class of an odd prime p is a function of the Frobenius of p in the cover of Spec Z branched at 2.

In arithmetic topology (Mazur; Morishita, *Knots and Primes*), where Spec Z is compared to a 3-manifold and primes to knots, the Frobenius of p in a cover branched along q is the linking of the two knots. **Analogy.** The first cases, which are theorems:

| class k | residues | the same statement about p |
|---|---|---|
| 3 | p ≡ 1 mod 4 | p splits in the Gaussian integers; p = a² + b²; p is the hypotenuse of a primitive Pythagorean triple (Fermat) |
| 6 | p ≡ 3 mod 16 | a condition on the Frobenius in the field of 16th roots of unity |
| 8 | p ≡ 11, 23 mod 32 | the same in the field of 32nd roots |

**The multiplication table explained.** Sending an odd integer to its residue mod 2^e is multiplicative: the Frobenius of pq is the product of the two. A dropping class is a subset of the group, not a subgroup, except at the first level, where class 3 is the kernel of the character mod 4. That is why [[Primes and the Circuit]] §4 found that the class of a product remembers the classes of its factors "only through the mod-4 wall, and there completely".

## 2. What the Riemann hypothesis predicts for a class — Known theory, applied here

Let D be a dropping class, a set of odd residues mod q = 2^m, and

    E_D(x) = (π_D(x) − density(D)·π(x))·log x / √x,

the excess of primes in D in units of √x/log x. Assume the Riemann hypothesis for the Dirichlet characters mod q, and that their zeros are linearly independent over Q. Then (Rubinstein and Sarnak, 1994) E_D(x) has a limiting distribution in log x with

    mean      μ_D = −(1/φ)·Σ_{a in D} c(a),          c(a) = 3 if a ≡ 1 mod 8, else −1
    variance  V_D = (1/φ²)·Σ_{χ ≠ 1} |D̂(χ)|²·b(χ),    b(χ) = Σ over zeros ½+iγ of 1/(¼+γ²).

D̂(χ) is the Fourier transform of the class over the group, and b(χ) = log(q_χ/π) − γ − (1+χ(−1))·log 2 + 2·Re L′/L(1,χ), with q_χ the conductor. The script computes b(χ) for all 32,767 non-trivial characters mod 2¹⁶ from the Hurwitz zeta function (check: L(1,χ₋₄) = π/4 to 15 digits; b(χ₋₄) = 0.1556).

The mean comes from the squares of primes. A square is 1 mod 8, so residues 1 mod 8 are short of primes. Class 3 holds all of them; every other dropping class lies inside 3 mod 4 and holds none. Hence:

- **class 3:** μ = −1/2. The class of primes with dropping time 3 runs behind. This is Chebyshev's bias of 1853, stated in the repo's vocabulary.
- **every other class:** μ = + its density among odd numbers. The deficit of class 3 is shared out in proportion to size.

## 3. Against the primes below 10⁹ — Verified

50,847,534 primes, counted by residue mod 2¹⁶ at 61 values of x from 10⁶ to 10⁹, evenly spaced in log x.

| class k | residue classes | modulus | density among odd | predicted mean ± spread | observed mean | observed range | chance spread at 10⁹ |
|---|---|---|---|---|---|---|---|
| 3 | 1 | 2² | 0.5000 | −0.500 ± 0.197 | −0.571 | −1.04 to −0.18 | 2.34 |
| 6 | 1 | 2⁴ | 0.1250 | +0.125 ± 0.215 | +0.125 | −0.24 to +0.61 | 1.55 |
| 8 | 2 | 2⁵ | 0.1250 | +0.125 ± 0.287 | +0.253 | −0.40 to +0.73 | 1.55 |
| 11 | 3 | 2⁷ | 0.0469 | +0.047 ± 0.294 | −0.207 | −0.71 to +0.40 | 0.99 |
| 13 | 7 | 2⁸ | 0.0547 | +0.055 ± 0.353 | +0.219 | −0.29 to +0.58 | 1.06 |
| 16 | 12 | 2¹⁰ | 0.0234 | +0.023 ± 0.295 | +0.026 | −0.44 to +0.60 | 0.71 |
| 19 | 30 | 2¹² | 0.0146 | +0.015 ± 0.272 | −0.085 | −0.53 to +0.43 | 0.56 |
| 21 | 85 | 2¹³ | 0.0208 | +0.021 ± 0.338 | −0.324 | −0.89 to +0.07 | 0.67 |
| 24 | 173 | 2¹⁵ | 0.0106 | +0.011 ± 0.272 | −0.151 | −0.54 to +0.08 | 0.48 |
| 26 | 476 | 2¹⁶ | 0.0145 | +0.015 ± 0.328 | −0.194 | −0.73 to +0.19 | 0.56 |

All in units of √x/log x. "Chance spread" is what independent sampling of the primes into classes would give.

- Every observed mean is within about one predicted spread of the predicted mean. The window is three decades, a handful of independent samples, so this is agreement in size and sign, not a precise test.
- Class 3 was behind at all 61 sample points. At 10⁷ it is short by 109 primes, which is the −109.5 in the table of [[Prime Dropping Residues]]. It is known to take the lead briefly now and then (first near 26,861, Leech 1957; from memory); under the same hypotheses it trails for 99.59% of all x in logarithmic measure.
- The predicted spread is far below chance: by a factor 12 for class 3, 7 for class 6, and still 1.7 for class 26.

## 4. Hyper-uniformity — Known, verified

[[Prime Dropping Residues]] found a total χ² of 0.4 across the classes where chance gives about 5, and a mutual information below its shuffled null at z = −5.7, and called it hyper-uniformity. Here is its size. For the φ = 2^(m−1) odd residue classes mod 2^m,

    χ² per degree of freedom  ≈  [x / (π(x)·log²x)] · (B(q) + 3)/(φ − 1),     B(q) = Σ_{χ ≠ 1} b(χ).

Since B(q)/φ grows like log q, the ratio is roughly (log q − 3)/log x, well below 1 whenever q is small against x.

| m | observed at 10⁷ | predicted | observed at 10⁹ | predicted |
|---|---|---|---|---|
| 8 | 0.179 | 0.148 | 0.131 | 0.117 |
| 10 | 0.244 | 0.224 | 0.187 | 0.177 |
| 12 | 0.350 | 0.302 | 0.269 | 0.239 |
| 14 | 0.433 | 0.382 | 0.339 | 0.302 |
| 16 | 0.529 | 0.462 | 0.400 | 0.366 |

The observed values follow the prediction to within about 15% and sit above it throughout. The formula is a leading term; I have not tracked the correction. That primes in progressions are spread more evenly than chance by a factor of this kind is classical (Montgomery, Hooley; from memory).

So the June observation was the Riemann hypothesis for 2-power characters, seen through dropping classes: square-root-sized errors with a variance that only grows like log q.

## 5. What a proof of the Riemann hypothesis would change

By the audit cited in [[The December Announcement]], the Lean proof released on 20 November 2026 covers the Riemann hypothesis and its generalisation to Dirichlet L-functions, which is exactly the family used here. If it stands, the bound

    |π_D(x) − density(D)·π(x)|  ≤  C·√x·log x      for every dropping class D

is a theorem with an explicit C. The mean and spread of section 2 need the further hypothesis that the zeros are linearly independent, which no announced result addresses.

None of this bears on the conjecture. It is the quantitative form of the repo's standing verdict that primes are generic with respect to Collatz: generic, with an error term, a bias and a variance that can now be written down.

## The −1 test

For 3x−1 the dropping classes are different sets of residues, but each is still a union of classes mod 2^e and everything above applies with those sets. In particular class 3 of 3x−1 is p ≡ 3 mod 4 and runs *ahead*. Nothing here bears on the conjecture.

## Prior art

Chebyshev (1853); Littlewood (1914) for the sign changes; Rubinstein and Sarnak, *Chebyshev's bias* (Experimental Mathematics, 1994) for the limiting distribution and the 99.59%; Fiorilli and Martin (2013) for the variance formula in terms of b(χ) (from memory). Arithmetic topology: Mazur's unpublished notes (1960s); Morishita, *Knots and Primes* (2012). The identification of dropping classes with sets of Frobenius elements, and the resulting table, are new here as far as I know; both are immediate.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s04_primes_as_loops_around_2.py
```

## Related

[[The Shape and Its Points]] · [[Three Points]] · [[The December Announcement]] · [[00 Index]]
