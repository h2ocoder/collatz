---
tags: [spec-z, dictionary, shtukas, primes, equidistribution]
status: verified
created: 2026-12-10
---

# The Shape and Its Points (S1)

**Question.** If the integers are a shape and the primes are its points, what does a Collatz orbit look like as a traversal of that shape?

**Answer.** The orbit of n is a sequence of functions on the shape. Drawn against the points, it does three different things. At the point 2 it loses a zero at every even step. It leaves the point 3 at its first odd step and never returns. Every other point it visits at the rate 1/p, exactly as a random integer would, and each odd step wipes its odd prime factors and draws new ones. So the shape that matters to Collatz is not all of Spec Z. It is the three points 2, 3 and ∞.

Script: `scripts/s01_walk_over_the_points.py`. Numbers: `results/s01_walk_over_the_points.json`.

![[results/s01_walk_over_the_points.png]]

## 1. The dictionary — Known

On a curve, a polynomial is a function and the points are where you can evaluate it. Replace the polynomial ring by Z and the same sentences still make sense.

| On a curve over a finite field (ring F_q[x]) | On Spec Z (ring Z) |
|---|---|
| a point: an irreducible polynomial P | a point: a prime p |
| a function: a polynomial f | a function: an integer n |
| the value of f at P: f mod P | the value of n at p: n mod p |
| f vanishes at P to order v_P(f) | p divides n exactly v_p(n) times |
| the Taylor expansion of f at P | the base-p digits of n (its image in Z_p) |
| the point at infinity; size = q^deg f | the "point at infinity"; size = \|n\|, the ordinary absolute value |
| zeros and poles balance: Σ deg(P)·v_P(f) = deg f | the product formula: Σ v_p(n)·log p = log \|n\| |
| Frobenius acts on the curve | nothing known plays this role |
| the surface curve × curve | no "Spec Z × Spec Z" is known |

The last two rows are where the analogy stops. They are also exactly what a shtuka needs.

**What a shtuka is.** Over a curve X over F_q, a shtuka (Drinfeld, 1970s) is a vector bundle on X together with a map from its Frobenius twist to itself that is an isomorphism away from a few chosen points of X, the *legs*, where it has a zero or a pole. The legs are free to move, each on its own copy of X, so the space of shtukas with two legs lives over X × X. Drinfeld (rank 2) and L. Lafforgue (rank n) used these spaces to prove the Langlands correspondence for function fields, and V. Lafforgue used them for general groups. **Known.**

**Why "absolute".** Over Z there is no Frobenius and no product of Spec Z with itself, because there is no field underneath Z to take the product over. Scholze's Berkeley lectures (2014) built the local version at one prime p, where "Spd Q_p × Spd Q_p" does make sense, and Fargues and Scholze (2021) used it for the local Langlands correspondence. A global object over all of Spec Z is what "absolute shtuka" would mean. None has been published; see [[The December Announcement]] for the status of the one announced on 7 December 2026. **Known**, as far as I know.

## 2. The orbit of 27 against the points — Verified

The left panel of the figure marks, for each of the 70 Terras steps of the orbit of 27, the primes below 100 that divide the term.

- **The point 2** (orange): a mark at every even term.
- **The point 3**: 27 itself, then never again. After an odd step the term is (3n+1)/2, which is 2 mod 3, and halving cannot produce a multiple of 3. This is the repo's "3-adic lock" read at the first level.
- **The other points**: scattered marks. A horizontal run (61 at steps 53 to 56) is a prime that survives a run of halvings. It ends at the next odd step, because n and 3n+1 have no common factor: no consecutive pair of terms with an odd first term shares an odd prime (checked on this orbit, 0 cases; it is the fact B of [[Primes and the Circuit]]).

## 3. Long orbits visit every other point at rate 1/p — Known mechanism, verified

For p ≥ 5 both branches, x → x/2 and x → (3x+1)/2, are one-to-one maps of the residues mod p, so the uniform law on residues is stationary, and n mod p is independent of the parities by the Chinese remainder theorem. An orbit should therefore be divisible by p at one term in p.

240 orbits of random 4096-bit integers, 6000 Terras steps each (1,440,000 terms):

| point | 2 | 3 | 5 | 7 | 11 | 13 | 23 | 43 | 97 |
|---|---|---|---|---|---|---|---|---|---|
| share of terms divisible by p, times p | 1.000 | 0 | 1.002 | 1.006 | 0.996 | 1.002 | 0.985 | 0.982 | 0.996 |

Over the 24 primes from 2 to 97 other than 3 the largest deviation from 1 is 2.2 standard errors. For p = 5, 7, 11, 13 every one of the p residue classes is visited at the rate 1/p, the largest deviation among the 36 classes being 2.8 standard errors. Successive terms of one orbit are not independent samples, so the standard errors are taken from the scatter between orbits. The point 3 received no visit in 1,440,000 terms.

## 4. What this says about the shape

The orbit, as a walk over the points p ≥ 5, has no structure at all. That closes off one reading of the prompt (the primes as stations the orbit travels between) and points to the other. The orbit's structure sits at 2, where it reads its digits, at 3, where its landing place is fixed, and at infinity, where it grows or shrinks. [[Three Points]] builds the object those three places share.

It also says where a tool built on the points of Spec Z has no grip. The Langlands side of shtukas is about how functions and Galois representations behave at the primes, one Frobenius per prime. Collatz dynamics is blind to all primes but two (the repo's closed verdict in [[Prime Dropping Residues]] and [[Primes and the Circuit]]). What a prime's Frobenius does see is its dropping class: [[Primes as Loops Around 2]].

## The −1 test

Sections 2 and 3 hold for 3x−1 word for word (the residue after an odd step becomes 1 mod 3 instead of 2). Nothing here bears on the conjecture.

## Prior art

The dictionary between number fields and function fields goes back to Dedekind and Weber and to Weil's 1940 letter to Simone Weil. Shtukas: Drinfeld (1974 onward); L. Lafforgue (2002); V. Lafforgue (2018). Local shtukas in mixed characteristic: Scholze and Weinstein, *Berkeley Lectures on p-adic Geometry* (2020); Fargues and Scholze (2021). The independence of n mod p from the parity vector is the Chinese remainder theorem; the repo recorded it in `Primes and the Circuit` and in the Hilbert thread's H7.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s01_walk_over_the_points.py
```

## Related

[[Three Points]] · [[Deleting the Carries]] · [[Primes as Loops Around 2]] · [[The December Announcement]] · [[00 Index]]
