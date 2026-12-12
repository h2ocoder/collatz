---
tags: [spec-z, stopping-circles, gaussian-integers, 2-adic-logarithm, characters, zeta, powers, visual]
status: verified
created: 2026-12-11
---

# Two Circles and a Gear (S12)

**Questions (from the author, after S10).**

1. The stopping circles of the Geometric Collatz Correspondence paper have equations. Look at them for the primes, in the light of S7.
2. S10 said "multiplying by 3 is a slide and adding 1 is a shuffle". Perhaps not. Perhaps adding 1 is a rotation of the points of the circle diagram.
3. Perhaps the route of the powers is related to the imaginary term of the zeta function: a kind of rotation, and a bridge between the algebraic and the analytic.
4. Does the even filling of S7 lead towards a proof?

**Answers.**

1. Every stopping circle is one fixed circle multiplied by a Gaussian integer z_n. For a prime p the squared diameter |z_p|² is a product of primes that are 1 mod 4, and z_p² is a primitive Pythagorean triple. The same holds for every n that shares no factor with its destination, so the circles do not single out the primes. After dividing by n all stopping circles pass through the same two points, and the class decides which circle it is. That choice is the position of s · log₂ 3 on a circle, so the paper's circles already contain a rotation.
2. "Shuffle" was too crude, and the suggestion is half right. On a fine arc of the diagram, adding 1 sends block i to block u · i + constant. That is a turn and a change of gear. The gear u is the odd number n / m, where n + 1 = 2^a · m. It is a pure turn only when u is 1. Seen from infinity instead of from 2, the same gear is n / (n + 1), which is almost 1, so there adding 1 is a rotation to within 1/n.
3. Yes, and this is known mathematics with names attached. A character with conductor a power of 2 turns by the 2-adic logarithm, n^(−it) turns by the ordinary logarithm, and the Euler factor of p is the sum over the route of the powers of p. S7 is the orthogonality of those characters along the route.
4. It gives a theorem: for every odd q, almost every power of q drops, with exact shares. It does not give "every power drops", and the same theorem is true for 3x − 1, where 5 and 17 never drop. What is missing is control of the digits of q^k deeper than about log₂ k, and that is where the two rotations meet.

Two parts of this were in the repo already. [[Log-6 Rotation Duality]] has the rotation at infinity and its small correction, the "wobble", in base 6, and says that the conjecture lives where the two arithmetics meet. [[The Two Papers Seen From Three Points]] has the stopping point as a Gaussian integer and the stopping lines as a theorem. This note adds the other circle, the one at 2, shows what the + 1 does there, and joins the two. A note on a word: [[Gear Spectrum and Wobble Channels]] calls a prime factor a gear. Here a gear is a ratio, the number of blocks a wheel advances per block of another.

Script: `scripts/s12_turning.py`. Numbers: `results/s12_turning.json`.

![[results/s12_turning.png]]

## 1. The stopping circles in one formula — Known (Paper 2, §6), rewritten

Write d for the dropping destination of n. The paper's stopping point is (d − n, d). As a Gaussian integer:

> z_n = (d − n) + d·i.

The stopping circle of n is the circle with diameter from 0 to z_n. Let C₀ be the circle with diameter from 0 to 1. Then

> stopping circle of n = z_n · C₀.

Multiplying by z_n turns C₀ by the angle of z_n and scales it by |z_n|. The centre is z_n / 2 and the squared radius is |z_n|² / 4. The script recomputes the eight circles of the paper's Table 7 from this. Seven agree. For n = 33 the centre is x = −4 and the table prints (x + 5)², the misprint already noted in [[The Two Papers Seen From Three Points]].

**All circles of n pass through two fixed points — Proved here (one line).** z_n lies on the line y = x + n. The foot of the perpendicular from 0 to that line is (−n/2, n/2). A circle whose diameter runs from 0 to a point of a line passes through the foot of the perpendicular (Thales). So the stopping circle of n passes through 0 and (−n/2, n/2), whatever d is. Checked exactly for all odd n below 20,001. The paper's rule "the centre lies where |x| + |y| = n/2" says the same thing: that line is the perpendicular bisector of the two points.

So for each n there is a one-parameter family of circles through two fixed points, and the destination picks one. Divide by n. Then all stopping circles of all numbers pass through 0 and (−½, ½), and the circle is fixed by one real number:

> d / n = 3^s / 2^e + c / (2^e · n).

The first term depends only on the class. So each class has its own circle, up to a correction of size 1/n (panel (b)).

## 2. A road is a line of Gaussian integers — Proved here (short), verified

On the road r + 2^e · t the destination is d₀ + 3^s · t ([[Roads and Houses]]). So

> z = z_r + t · ω,  with ω = (3^s − 2^e) + 3^s·i.

The step ω depends only on the class. The centres of the circles of a road move in equal steps ω/2 (panel (a)). The determinant of z_r and ω is the constant c of the dropping word: checked for all 314 roads with at most 9 odd steps, 1,256 houses. Written out, this is the stopping line 3^s · x + (2^e − 3^s) · y = c, which [[The Two Papers Seen From Three Points]] already proved (the paper's Conjecture 1). Different roads of one class have different c, so they have different parallel lines.

It follows that the squared diameter along a road is a quadratic in the house number, A·t² + 2B·t + C, with B² − A·C = −c². On the road 1 + 4t it is 10t² + 6t + 1: 17, 53, 109, 185, … for n = 5, 9, 13, 17, … These are four times the constants on the right of the paper's Table 7 (4.25, 13.25, 27.25, 46.25).

## 3. The primes on the circles — Proved here (elementary), verified

**Statement.** For every odd n ≥ 3, |z_n|² = g² · N, where g = gcd(n, d) and N is odd with every prime factor 1 mod 4. For a prime p, g = 1.

**Proof.** d − n and d differ by the odd number n, so one is even and one is odd, and the sum of their squares is odd. Divide both by g. The two quotients share no factor, and a sum of two squares with no common factor has no prime factor that is 3 mod 4 (Fermat). For a prime p the destination is smaller than p, so g = 1. ∎

Checked for all 99,999 odd n below 200,000, with no violation. g = 1 for 94,293 of them, including all 17,983 primes.

| p | z_p | \|z_p\|² |
|---|---|---|
| 3 | −1 + 2i | 5 |
| 5 | −1 + 4i | 17 |
| 7 | −2 + 5i | 29 |
| 11 | −1 + 10i | 101 |
| 13 | −3 + 10i | 109 |
| 17 | −4 + 13i | 185 = 5 · 37 |
| 19 | −8 + 11i | 185 = 5 · 37 |
| 23 | −3 + 20i | 409 |
| 29 | −7 + 22i | 533 = 13 · 41 |
| 31 | −8 + 23i | 593 |

For every prime the square z_p² gives a primitive Pythagorean triple with hypotenuse |z_p|² (checked for all 17,983). For p = 5 it is (15, 8, 17), the triple of the paper's §7. The golden ratio in the paper's parametrisation is the first row: |z_3|² = 5.

**What this does not say.** It does not single out the primes. Any n with no factor in common with its destination has the same property. |z_n|² is itself prime for 12.2% of the primes below 200,000 and for 14.4% of the composites with g = 1. The gap has a plain cause: if 5 divides n and g = 1, then |z_n|² ≡ 2d² mod 5 is never divisible by 5, while for the other n it is divisible by 5 in 42.9% of cases. Multiples of 5 are all composite, so the composites get a small head start.

**What S7 adds.** The odd powers of a prime p pick circles from the family with exact frequencies. Panel (b) shows the first 256 odd powers of 3: 128 have the circle of class 6, 64 that of class 8, 16 each for classes 11 and 13, and so on. These are the shares of [[The Powers of a Prime]].

## 4. The class is an angle, and the angle turns — Known ingredients; the reading is new here

A dropping word with s odd steps has e halvings, where 2^e is the first power of 2 above 3^s (Terras). So

> 3^s / 2^e = 2^(frac(s · log₂ 3) − 1).

The number that picks the circle of a class is half the leading binary digits of 3^s. It is the position of s · log₂ 3 on a circle of length 1. Each further odd step turns that position by log₂ 3, which is irrational. The slopes of the lines that carry the centres are −3, −1.286, −5.4, −1.723, −18.692, −2.471, −1.146, −4.023 for s = 1 to 8, and they never repeat.

So the stopping circles were already a picture of a rotation. It is the rotation of [[Log-6 Rotation Duality]], read in base 2 instead of base 6. It is not the rotation of the circle diagram in [[Roads and Houses]]. That one is made from the last binary digits of a number. This one is made from the first. Call them the circle at 2 and the circle at infinity.

## 5. Is adding 1 a rotation of the circle diagram? — Verified, with the reason

The circle diagram places the odd numbers that are 3 mod 4 by their logarithm λ ([[Roads and Houses]] §3). Take a small arc: the numbers whose logarithms agree in the first J binary digits. Cut the arc into 32 blocks by the next 5 digits and number them 0 to 31 in order.

**Statement.** Let n + 1 = 2^a · m with m odd, and let u = n / m mod 32. If J ≥ a + 7, the map n → m (the odd part of n + 1) sends the 32 blocks of the arc of n onto the 32 blocks of an arc around m, and block i goes to block u · i + constant.

**Result.** 2,000 random 50-bit numbers that are 3 mod 4, 0 failures; 2,000 that are 1 mod 4 (where a = 1), 0 failures. The same holds for a whole dropping word, with gear u = 3^s · n / (odd part of d): 3,904 numbers, 0 failures.

**Reason.** In logarithms the map is smooth, and its rate of change is the rate of change of log(n + 1) against log n, which is n / (n + 1) = (n / m) · 2^(−a). On a small enough arc a smooth map is its rate of change.

So adding 1 does three things to the diagram at once (panel (c)):

- it turns the arc (the constant);
- it changes gear: 32 blocks visited in order become a star polygon that steps u blocks at a time;
- it magnifies by 2^a: the arc it lands on is 2^a times longer. These are the a digits that [[Roads and Houses]] found were used up.

It is a pure turn when u is 1. At a depth of 5 digits that happened in 115 of the 2,000 cases, against 125 expected if u were a random odd number mod 32. At greater depth it is rarer.

**So which word is right?** Neither "shuffle" nor "rotation". On a fine scale the + 1 is orderly: a turn with a gear change. What makes it hard to follow is that the gear is different for every n, and that each use magnifies the arc. [[Roads and Houses]] has been corrected.

**The same gear seen from infinity.** n / (n + 1) is an ordinary fraction. As a real number it is almost 1. As a 2-adic number it is large, of size 2^a (panel (d)). On the circle at infinity, where a number is placed by log₂ n mod 1:

- halving does nothing;
- multiplying by 3 turns by log₂ 3;
- adding 1 moves n by log₂(1 + 1/n), about 1.44/n of a turn.

For a whole dropping word, log₂ d − log₂ n = s · log₂ 3 − e + log₂(1 + Θ/n), where Θ = c / 3^s. Checked on 2,000 numbers of 21 to 41 bits to within 10⁻¹⁴. The last term, the only part that is not a rotation, had median 8 · 10⁻¹³ of a turn. Along the whole orbit of 27, with its 41 odd steps, all the + 1 together add 0.262 of a turn, most of it at the end when the numbers are small (panel (e)).

This part is not new. It is the wobble of [[Log-6 Rotation Duality]], which found 0.102 of a turn in base 6 for the orbit of 27; 0.262 turns in base 2 are 0.101 turns in base 6. [[Proof Attempt - Adelic IFS Bridge]] has the matching remark for the multipliers of the map: small at infinity, large at 2, with product 1. What is added here is the other side: the + 1 is orderly at 2 as well, and the number that measures it there is the same fraction.

So the author's guess is right at infinity and half right at 2. At infinity an orbit is a rotation, and the + 1 is nearly invisible. At 2 the + 1 is everything: it decides which steps are odd. The two descriptions are of the same integers.

## 6. The two circles and the zeta function — Known; the dictionary is an Analogy

**Characters turn the circle at 2.** For n odd write n = ±5^λ. Then

> χ(n) = (sign)^δ · exp(2πi · c · λ / 2^j)

is multiplicative with period 2^(j+2). For j = 4 the script builds all 32 of these and checks them. They are all the Dirichlet characters mod 64. So a character with conductor a power of 2 is a way of winding the circle diagram c times around the unit circle.

**The imaginary term turns the circle at infinity.** n^(−it) = exp(−i · t · ln n). It places n by its ordinary logarithm and turns with frequency t.

**A term of an L-function carries both.** χ(n) · n^(−σ−it) has size n^(−σ) and an angle that is the sum of the two turns. This is the precise sense in which the imaginary term is a rotation. The diagram on the interactive map is its 2-adic twin.

**The Euler factor is the route of the powers.** Along the powers of a prime, χ(p^k) · p^(−ks) = (χ(p) · p^(−s))^k. Each power is turned by the same angle and shrunk by the same factor (panel (f)). Summed over the route this is 1 / (1 − χ(p) p^(−s)), the Euler factor at p, and the product over all primes is L(s, χ). Checked for a character mod 16 at s = 2 + 3i: the series over n below 10⁶ and the product over primes below 10⁶ differ by 8.6 · 10⁻¹¹. At that s the k-th term of the factor at 3 is turned by k · (0.2500 − 0.5245) of a turn: a quarter turn from the character and the rest from t.

**S7 in this language.** The sum of χ(p^k) over one period of odd k is zero, unless χ(p²) = 1. Checked for 7 primes and all 32 characters: zero in 120 cases, full size in the other 104. "The odd powers fill the district evenly" and "these sums vanish" are the same statement (orthogonality of characters, Known).

**The bridge has names.**

- Tate's thesis (1950) treats χ and t as one object: a character of the idele class group has a finite part (turns at the primes) and a continuous part (the turn at infinity).
- The 2-adic zeta function of Kubota and Leopoldt (1964) exists because n^k is 2-adically continuous in k. That is the continuity S7 rests on.
- Characters to a prime power modulus behave like n^(it): their phase is a p-adically smooth function. Blomer and Milićević (2015) build "a p-adic version of van der Corput's method" on this, and Milićević (2016) "a p-adic analogue of the method of exponent pairs". The idea goes back to Postnikov (1955); that attribution is from memory.
- For Collatz itself, Tao (2019) proved his almost-all result with Fourier analysis on the residues mod powers of 3.

What stays an Analogy: none of this says that the zeros of the zeta function know about Collatz orbits. The repo has looked for that directly. [[Dropping Zeta Spectrum]] built a zeta-like function from the sizes of the dropping sets and found its zeros off the critical line.

## 7. Where the two circles meet — Known frame; verified for 3^k

Take the binary digits of 3^k.

- The **first** digits are set by the circle at infinity: 3^k / 2^(number of digits − 1) = 2^frac(k · log₂ 3). Checked for odd k below 4,000 to 10⁻¹².
- The **last** digits are set by the circle at 2: 3^k = −5^(k · λ(3)). Checked on the last 16 digits for the same k.

For exponents up to K, each rotation spreads the powers evenly over about log₂ K digits at its own end. But 3^k has 1.585 · k digits. No theorem describes the digits in between. That gap is a known hard area: Furstenberg's ×2 ×3 problem (1967) and Erdős's question whether 2^n in base 3 always has a digit 2 (1979) both live there. [[Log-6 Rotation Duality]] named the same place for the conjecture as a whole.

A Collatz orbit reads a number from the bottom. The first e steps of n use its last e binary digits.

## 8. What the even filling gives towards a proof

**Theorem — Proved here (S7 plus Terras); not found in one search.** Let q ≥ 3 be odd.

1. If q is 1 mod 4, or k is even, then q^k is 1 mod 4 and drops in two steps.
2. If q is 3 mod 4, write q + 1 = 2^a · m with m odd. For every depth e > a, among the odd exponents k ≥ e, the share for which q^k has not dropped after e steps is exactly the share of the district a that has not dropped after e steps.
3. So the exponents k for which q^k never drops have density zero.

**Proof.** A number has "not dropped after e steps" in the sense of the word if 3^(odd steps) > 2^j at every step j ≤ e. This depends only on the number mod 2^e. By S7 the residues q^k mod 2^e, for odd k, run through the district evenly with period 2^(e−a) in k. That gives the equal shares. If the word has dropped at step j and n > 3^e, then the number itself is below n at step j, because the constant c of the word is below 3^j. For k ≥ e, q^k ≥ 3^e. So the share of real drops is at least the share of word drops. The share of a district not dropped after e steps tends to 0 (Terras 1976, Everett 1977). ∎

**Numbers.** For q = 3 and the 32,768 odd k below 2¹⁶, the shares agree exactly at all 16 depths from 3 to 18. The share of the district not yet dropped:

| depth e | 8 | 16 | 32 | 64 | 100 | 200 | 400 |
|---|---|---|---|---|---|---|---|
| share | 0.125 | 0.048 | 0.013 | 0.0020 | 3.2 · 10⁻⁴ | 4.0 · 10⁻⁶ | 1.5 · 10⁻⁹ |

All 32,768 powers drop. Half need at most 4 steps, 99% at most 37. The longest word is 183 steps, for 3^24819, a number of 39,338 binary digits.

**Why this is not a proof for every power.**

- **Density zero is not empty.** This is the gap between Terras's theorem and the conjecture, moved to the exponents.
- **The count reaches depth log₂ K.** For exponents below K the theorem is exact down to depth log₂ K + a. Here that is 18, and 1,386 of the 32,768 powers have longer words. They drop too, but the theorem did not say so. The share not dropped falls like 2^(−0.057 e) at depths 200 to 400 (limit rate 0.0500), so for K exponents about K^0.95 lie past the count.
- **The reason is information.** k has log₂ k binary digits. The route of the powers is a rotation, and a rotation spreads q^k evenly over the last log₂ K digits and no further. A long dropping word reads deeper digits of q^k than that. Those are the digits in between of §7.
- **Characters see roads, not points.** Every tool in §6 measures how a set is spread over residue classes. A proof has to exclude one number from a set of measure zero. [[Roads and Houses]] reached the same wall from the other side.

What would be progress, stated as a problem: show that the last C · log₂ K digits of q^k, for k below K, are spread evenly enough for some C > 1. In the logarithm the powers are an arithmetic progression, so everything hard is in the shape of the set of never-dropping numbers in that chart, and that shape is made by the gear changes of §5.

## What is new here

- The pencil: all stopping circles of n pass through 0 and (−n/2, n/2), and after dividing by n the class picks the circle (§1). Short, and I did not find it in the paper.
- Roads as lines of Gaussian integers with step ω and determinant c, and the quadratic for the squared diameter (§2).
- The norm statement and the primitive triples for primes (§3). Elementary.
- The gear: the exact fine-scale action of + 1, and of a whole dropping word, on the logarithm (§5). This corrects S10.
- The theorem on almost every power (§8), with its exact shares.
- The reading of §4, §6 and §7 as two circles. The ingredients are all known, and the circle at infinity was in the repo ([[Log-6 Rotation Duality]]).

## What this does not do

It does not prove that every power of any q drops. It does not make the stopping circles a test for primes. It does not connect the zeros of the zeta function to Collatz. The link in §6 is that the same two kinds of rotation appear in both subjects, and that S7 is a statement about one of them.

## The −1 test

Everything here holds for 3x − 1 with the signs changed: the district is the power of 2 in n − 1, the gear is n / (n − 1), and the characters are the same. The theorem of §8 holds too. The script checks it for the powers of 5: the 2,048 odd powers below 5^4096 fill the district 5 mod 8 evenly, and the shares not dropped agree exactly at depths 1 to 14. Yet 5 itself never drops under 3x − 1, because it lies on the cycle 5, 7, 10. Among the odd k below 2¹², k = 1 is the only one for which 5^k has not dropped after 380 steps. The same for 17: only k = 1.

So "almost every power drops" is true for 3x − 1 and "every power drops" is false there. No argument that works equally for + 1 and − 1 can close the gap in §8.

## Prior art

- Stopping points and circles: the author's Geometric Collatz Correspondence, §5 to §7. Gaussian-integer form: [[The Two Papers Seen From Three Points]].
- Sums of two squares: Fermat, Euler. Thales's theorem.
- Dropping words, residue classes, density: Terras 1976, Everett 1977, Lagarias 1985.
- Characters mod 2^j through the 2-adic logarithm: standard. Tate 1950. Kubota and Leopoldt 1964.
- V. Blomer, D. Milićević, "p-adic analytic twists and strong subconvexity", Ann. Sci. ENS 2015 (abstract read). D. Milićević, "Sub-Weyl subconvexity for Dirichlet L-functions to prime power moduli", Compositio 2016, arXiv 1407.4100 (abstract read). Postnikov 1955: from memory.
- T. Tao, "Almost all orbits of the Collatz map attain almost bounded values", arXiv 1909.03562.
- H. Furstenberg 1967 (×2 ×3); P. Erdős 1979; J. Lagarias, "Ternary expansions of powers of 2", 2009. From memory.
- The theorem of §8: one web search found Terras, Everett and Tao but no statement about the powers of a fixed number. An absence in one search is weak evidence.

## Reproduce

```bash
cd research/orbits-on-spec-z
../../.venv/bin/python scripts/s12_turning.py     # about 10 seconds
```

## Related

- [[Roads and Houses]] (S10): the circle diagram and the sentence this note corrects.
- [[The Powers of a Prime]] (S7): the even filling.
- [[The Two Papers Seen From Three Points]] (S6): the stopping point as a Gaussian integer.
- [[Log-6 Rotation Duality]]: the rotation at infinity and the wobble, found earlier in this repo.
- [[The +1 Perturbation]], [[Gear Spectrum and Wobble Channels]], [[Proof Attempt - Adelic IFS Bridge]]: the repo's earlier notes on the + 1.
- [[Dropping Zeta Spectrum]], [[Hecke L-Function on Collatz Orbits]]: the repo's earlier zeta and L-function probes.
- [[00 Index]]
