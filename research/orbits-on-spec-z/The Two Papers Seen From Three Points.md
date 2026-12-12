---
tags: [spec-z, pythagorean-triples, stopping-lines, gaussian-integers, carries, papers]
status: verified
created: 2026-12-11
---

# The Two Papers Seen From Three Points (S6)

**Question.** The 2023 and 2024 papers attach a point in the plane, a circle and a Pythagorean triple to every number. Pythagorean triples are a polynomial construction. Is that geometry related to the shtuka, or is it a shadow of the structure in [[Three Points]]?

**Answer.** A shadow, and an exact one. The 2023 paper's plot of stopping points is the three-point object drawn in one real plane. Each dropping word is a line. The line's y-intercept is the word's fixed point, its x-intercept is the Θ of the lemma in S2, and along it the pair (n, d) steps by (2^e, 3^s). The Pythagorean triple of the 2024 paper is that plot followed by squaring in the Gaussian integers, and squaring keeps one thing: the ratio d/n, which is the coordinate at infinity. The link to shtukas is thin, and it is about squaring rather than about Collatz: the even leg 2mn of Euclid's formula is the carry, and without carries the triangle collapses.

Script: `scripts/s06_the_two_papers.py`. Numbers: `results/s06_the_two_papers.json`.

![[results/s06_the_two_papers.png]]

**What was read.** The copies in `my-writings/`: *The Geometric Collatz Correspondence* (28 pages, PDF dated 5 October 2023, viXra 2309.0109) and *The Collatz Conjecture, Pythagorean Triples, and the Riemann Hypothesis* (15 pages, PDF dated 18 March 2024, viXra 2403.0077). vixra.org could not be reached from this session, so I could not confirm that these are the v2 texts.

Notation as in the rest of the thread: n is the start, d its dropping destination, and the dropping word of n has e halvings and s odd steps, so that 2^e·d = 3^s·n + c_w. The papers' class number is k = e + s.

## 1. The 2023 plot is the affine map of the word — Proved (two lines), verified

The 2023 paper plots the stopping point (x, y) = (d − n, d) and observes that each stopping class falls on as many lines as it has stopping offsets (its Conjecture 1). Put n = y − x and d = y into 2^e·d = 3^s·n + c_w:

    3^s·x + (2^e − 3^s)·y = c_w.

So Conjecture 1 is a theorem, with one line for each dropping word. For the first classes this gives 3x + y = 1, 9x + 7y = 5 and 27x + 5y = 23 or 19, as in the paper. Checked on three members of each of the 81,119 dropping words with at most 15 odd steps: 243,357 cases, no failure.

| feature of the line | value | what it is |
|---|---|---|
| slope | −3^s / (2^e − 3^s) | the paper's Table 6, all nine rows; the denominators are the gaps between a power of 3 and the next power of 2 |
| number of lines in a class | N(s) | the number of dropping words (OEIS A100982), the paper's stopping modulus |
| y-intercept | c_w / (2^e − 3^s) | the fixed point of the word, the rational number that would be a cycle if it were an integer. For class 3 it is 1, the trivial cycle |
| x-intercept | c_w / 3^s | the quantity Θ of the lemma in [[Three Points]] §3 |
| step from one point to the next | (n, d) → (n + 2^e, d + 3^s) | a power of 2 in one coordinate and a power of 3 in the other |

**The three coordinates are all in the plot.** The points of one word are the pairs (n, d) with n in one residue class mod 2^e (the coordinate at 2), d in one residue class mod 3^s (the coordinate at 3), lying on one line of slope 3^s/2^e in the (n, d) plane (the coordinate at infinity). The step vector (2^e, 3^s) is the pair of legs of [[Three Points]] §5.

**The lemma of S2 in these coordinates.** Two lines of the same class carry the same landing residue mod 3^s exactly when their x-intercepts differ by a whole number. The lemma says that number would have to be a multiple of 4, and for at most 15 odd steps all the x-intercepts of a class lie in an interval shorter than 4 (2.79 at 15 odd steps). No two lines of a class have x-intercepts a whole number apart, for any s ≤ 15. (Added later the same day: this holds up to s = 21 and fails from s = 22, where two stopping points of one class sit at the same height, 4 apart. See [[Two Numbers With One Drop]].)

**The paper's six closing questions.** Five have exact answers.

1. *Why the stopping classes 1, 3, 6, 8, …?* k = s + e with 2^e the first power of 2 above 3^s (Terras; [[Odd Stopping Time Spectrum]]).
2. *Why does every integer have a stopping point?* This one is the conjecture.
3. and 5. *What are the slopes and intercepts?* The table above.
4. *Why those stopping moduli?* They count the dropping words, which are lattice paths under a line of slope log₂3 ([[Lattice Path Formula]]).
6. *How are n and the members of its stopping orbit related?* Each member is an affine function of n along the word ([[Affine Orbit Structure]]).

The paper ends by asking for a "Cam number", one that behaves as a scalar and as something more. My reading, labelled **Analogy**: the standard object that does this is the point of R × Q₂ × Q₃ used in S2. It has one real coordinate, the size, and two further coordinates that are p-adic rather than imaginary.

## 2. The triple keeps the coordinate at infinity — Proved, verified

The 2024 paper puts (n, d) into Euclid's formula: (a, b, c) = (n² − d², 2nd, n² + d²), which is the square of the Gaussian integer n + di. The 2023 paper squares (d − n) + di instead. Either way the shape of the triangle depends only on d/n: its angle is 2·arctan(d/n). And

    d/n = 3^s/2^e + c_w/(2^e·n)        (exact, checked for every odd n below 200,001).

So the triangles of a class converge in shape to one triangle, and the 2024 paper's complex multiplier is z₀ = ½ + i·(d/n − ½): it settles on the height 3^s/2^e − ½ for each class (right panel). Between 100,000 and 200,000 no d/n is further than 0.00005 from its class height. The triple and z₀ record the size n and the contraction ratio, which is what the word does at infinity. They do not see the trees at 2 and 3.

**Each dropping word is a polynomial triple.** Along a word, n = r + 2^e·t and d = d₀ + 3^s·t, so a, b and c are quadratic polynomials in t with a² + b² = c² identically. Their leading coefficients are the triple of the pair (2^e, 3^s), which is the square of 2^e + 3^s·i:

| class k | (e, s) | limit triple | c − b |
|---|---|---|---|
| 1 | (1, 0) | (3, 4, 5) | 1 |
| 3 | (2, 1) | (7, 24, 25) | 1 |
| 6 | (4, 2) | (175, 288, 337) | 7² |
| 8 | (5, 3) | (295, 1728, 1753) | 5² |
| 11 | (7, 4) | (9823, 20736, 22945) | 47² |
| 13 | (8, 5) | (6487, 124416, 124585) | 13² |

In the limit triple c − b = (2^e − 3^s)² and c + b = (2^e + 3^s)². The gap between hypotenuse and even leg is the square of the number in the denominators of section 1. Checked for all 81,119 words.

A classical remark, **Known**: the cone a² + b² = c² is the light cone of a space with two space directions and one time direction, its rays are the boundary circle of the hyperbolic plane, and Euclid's formula is the usual way to label that circle by fractions. The hyperbolic plane is the space at infinity of S2, and on its boundary, the real line, a dropping word is literally the map n → d. So the triple of n records the ratio of a boundary point to its image.

## 3. Which of the papers' relations use the Collatz map — Verified

Each relation was tested on the 99,999 pairs (n, d) with n odd below 200,001, and again with d replaced by a random integer below n.

| relation in the 2024 paper | with the dropping destination | with a random d < n |
|---|---|---|
| b + c = (n + d)² | always | always |
| incircle and circumcircle proportionality | always | always |
| Re z₀ = ½ | always | always |
| 0 < Im z₀ < ½ | always | fails for 49,878 pairs |

The first three are identities of Euclid's formula; `site/publications.md` already says so for the triples and the real part. The proportionality is the identity "inradius = d·(n − d)". The fourth is the only one that uses the map, and it says n/2 < d < n: the last step of a dropping orbit is a halving of a number that was still at least n.

Two items of the 2023 paper are of the same kind. The golden ratio appears on the stopping circle of 3 because its stopping point is (−1, 2) and 1² + 2² = 5. The hydrogen diagonal 7, 24, 51, 88, … is i·(5i + 2), which is (x² + y²)/2 − (2i + 1)/2 on the line 3x + y = 1: an identity between two quadratic polynomials. I label the hydrogen reading **Numerology** until there is a reason for it other than the match.

## 4. Where polynomials and Frobenius come in — Known; the reading is an Analogy

- **Euclid's formula is squaring.** (m + ni)² = (m² − n²) + 2mn·i. This is the polynomial side of Pythagorean triples: it parametrises the conic a² + b² = c² by a line.
- **The conic is bad at the point 2 and nowhere else.** Mod 2, a² + b² + c² = (a + b + c)², a double line. The Gaussian integers are the first floor of the tower of [[Primes as Loops Around 2]], branched only at 2. An old theorem in the repo's words: every odd prime dividing a primitive hypotenuse has dropping time 3 (checked on the 29,999 triples of the odd numbers below 60,001, 22,621 distinct primes; it is Fermat's theorem and holds for all primitive triples).
- **The even leg is the carry.** Compare

      m + n  = (m XOR n) + 2·(m AND n)          for integers in binary,
      (m + n)² = (m² + n²) + 2·mn               for squares.

  In carry-free arithmetic (F₂[x], the setting of [[Deleting the Carries]]) squaring is the Frobenius and (f + g)² = f² + g² exactly. Over the integers it misses by 2mn, and mn is the carry of the bits m and n. So the hypotenuse is the square of the sum without carries, the even leg is the carry, and the 2024 paper's "Collatz–Pythagorean Convergence" b + c = (n + d)² is that sentence. Over F₂[x] the triple of (f, g) is ((f + g)², 0, (f + g)²): a triangle with no width.
- **What a Frobenius over Z is built from.** The constructions that stand in for a Frobenius on the integers start from this same defect: Witt vectors, Buium's p-derivations, the δ-rings under Bhatt and Scholze's prisms, Borger's Λ-rings. For p = 2 the axiom is δ(x + y) = δ(x) + δ(y) − xy. (From memory.)

**Verdict on the shtuka.** The triple has no Frobenius and no legs. What it shares with the function-field picture is the carry, and that is a fact about every pair of integers. The two legs at 2 and 3 are in the 2023 plot, as the step (2^e, 3^s) along a stopping line. Of the two guesses in the question, "a shadow of its structure" is the right one, and the shadow is the 2023 plot more than the triangle.

## The −1 test

For 3x − 1 the line is 3^s·x + (2^e − 3^s)·y = −c_w, with both intercepts negative, and sections 1 to 4 hold with that change. Nothing here bears on the conjecture.

## Prior art

Terras (1976) for one residue class and one affine map per word. Euclid's formula as squaring in Z[i], and primes of hypotenuses, are classical (Fermat; Hardy and Wright). The light cone and the boundary of the hyperbolic plane are classical. The repo's own [[Affine Orbit Structure]] gives d as an affine function of n; [[Stopping Point Line Conjecture]] lists the first four lines as empirical. The general line, its two intercepts and the limit triples are immediate consequences that I did not find written down in the repo.

## Errata noticed while reading

In case there is a third version.

**2024 paper.** Table 1 lists n = 25 beside the orbit of 21, and Table 2 lists 61 beside the orbit of 67. Section 3 says orbits in dropping set k have "precisely k odd numbers"; Table 5 has the intended statement. The convergence is printed as b + c = n² and should be (n + d)². The proportionality as printed, with the triangle placed as in Figure 3, equals (n − d)/2; without the factor 2 it equals n − d. The imaginary part of z₀ is printed as d/2n; Table 6 uses the correct (2d − n)/2n. An even number does not give a degenerate triangle: it gives a 3 : 4 : 5 triangle, scaled by (n/2)². The caption of Figure 4 belongs to the other paper.

**2023 paper.** In Table 7 the circle for n = 33 is centred at x = −4, printed as (x + 5)². In Table 9 the entry 1647243 should be 99225. The golden ratio is algebraic, not transcendental. The quantity t′ that reproduces Table 11 is (x² + y²)/2. Section 5.7 cites Conjecture 2 where Conjecture 3 is meant.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s06_the_two_papers.py     # a few seconds
```

## Related

[[Three Points]] · [[Deleting the Carries]] · [[Primes as Loops Around 2]] · [[00 Index]] · [[Orbital Triple Mapping]] · [[Complex Multiplier]] · [[Stopping Point]]
