---
tags: [locality, affine, matrix, half-plane, squeeze-map]
status: verified
created: 2026-11-30
---

# Magnitude and Direction (H6)

**The idea to unpack.** "Dropping orbits are kind of like the same direction, or maybe they define a type of rotation matrix, then the bit length of N is like the magnitude or some scalar."

**What survives, and in what form.**

1. *Same direction* is exact. All integers in one dropping class have orbits that are translates of one profile in log scale.
2. *A matrix* is exact too, but it is an affine matrix [[3^s, C], [0, 2^e]], and its action is a **squeeze**, not a rotation: it stretches the 2-adic direction and compresses the real and 3-adic ones. In the 2-adic world alone it does contain a true rotation, multiplication by the unit 3^s.
3. *Bit length as magnitude* is exact, with one refinement: the low bits are the direction and the high bits are the magnitude, and the dropping round separates them cleanly.

Script: `scripts/h06_magnitude_direction.py`. Numbers: `results/h06_magnitude_direction.json`.

![[results/h06_magnitude_direction.png]]

## 1. Orbit = magnitude × direction + offset — Proved (Affine Orbit Structure), Verified

For n in one residue class mod 2^e, T^j(n) = a_j n + b_j with the same a_j, b_j (the repo's Affine Orbit Structure theorem). For the class n ≡ 39 mod 256 (five odd steps, dropping after eight):

    direction a = (1, 3/2, 9/4, 27/8, 27/16, 81/32, 243/64, 243/128, 243/256)
    offset    b = (0, 1/2, 5/4, 19/8, 19/16, 73/32, 251/64, 251/128, 251/256)

Five members of the class, from 295 to 207,360,039, give parallel curves in log scale (left panel) and one curve after dividing by n (middle panel). The largest relative deviation from the direction falls as 1/n: 3.5·10⁻³, 1.3·10⁻⁴, 4.5·10⁻⁶, 1.5·10⁻⁷, 5.0·10⁻⁹.

So a dropping orbit is a vector n·a + b in ℝ^(e+1): the magnitude n times a direction fixed by the low e bits, plus an offset that is the entire footprint of the +1.

## 2. Words are matrices and points of the half-plane — Known mathematics, assembled here

A parity word w with s odd steps and length e is the map x → (3^s x + C)/2^e, the matrix M_w acting on (x, 1). Words compose by matrix product. An affine map x → a x + b can be identified with the point b + i·a of the upper half-plane, and then every word is a point (right panel):

- one more even step sends z to z/2; one more odd step sends z to (3z + 1)/2;
- both are isometries of the hyperbolic plane. Their fixed points on the real line are 0 and −1, the two trivial fixed points of T;
- **dropping is crossing the horizontal line Im z = 1.** The orange points are the first-drop words: 142 of them up to length 13, with 367 words still above the line at that length.

Their real part b is the intercept of the dropping line of Paper 2, and b/(1 − a) is the word's horizon F in `Word Horizons.md` (SCRUM-65).

## 3. The squeeze — Known (product formula), tabulated

The linear part 3^s/2^e acts on the three completions of ℚ that see it:

| word (s, e) | real | 2-adic | 3-adic | product |
|---|---|---|---|---|
| (1, 2) | 0.7500 | 4 | 1/3 | 1 |
| (2, 4) | 0.5625 | 16 | 1/9 | 1 |
| (3, 5) | 0.8438 | 32 | 1/27 | 1 |
| (5, 8) | 0.9492 | 256 | 1/243 | 1 |
| (7, 12) | 0.5339 | 4096 | 1/2187 | 1 |

The product is 1 for every word of every such map. It is the product formula and carries no information by itself, as `docs/Conjectures/Proof Attempt - Adelic IFS Bridge.md` already warns. What it gives is the right picture: **a dropping round reads e bits out of the 2-adic direction, writes s trits into the 3-adic direction, and leaves the size almost unchanged.** The low bits are spent, the high bits are passed on untouched apart from the frame change m → 3^s m + b ([[Light Cones and the Null-Cone Paper]] §2).

A word's fixed point F(w) is a saddle for this map: attracting on the real line (by 2^(−β)), repelling 2-adically (by 2^e). The dropping class is the 2-adic ball around F times the real half-line above F. That is "One centre, two places" in `Word Horizons.md` §3.

## 4. Where direction ends and locality begins

Two integers with the same direction (same low e bits) are *parallel* for e steps. Two integers with a small difference need not share a direction at all, and yet they often share a future. The object that measures how far apart two orbits are is again an affine map, y = 3^d x + c: d is the mismatch in direction (number of triplings), c the offset. That is [[Coalescence and the Pair Chain]].

| notion | exact form | status |
|---|---|---|
| direction of n | the parity word of its dropping round, i.e. n mod 2^e | Known |
| magnitude of n | n itself; in bits, the part of n above bit e | Known |
| a word as a matrix | M_w = [[3^s, C], [0, 2^e]] | Known |
| a "rotation" | the 2-adic isometry m → 3^s m + b; over all places a squeeze | Proved here (elementary) |
| distance between two orbits | the affine map (d, c), not a number | Proved in H5 |

## The −1 test

Affine structure, matrices and the squeeze hold for every integer and every sign of the offset. The only place the sign enters is the offset b, whose sign decides on which side of the horizon the integers sit.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h06_magnitude_direction.py
```

## Related

[[Coalescence and the Pair Chain]] · [[Light Cones and the Null-Cone Paper]] · [[How Far From a Hilbert Curve]] · [[00 Index]]
