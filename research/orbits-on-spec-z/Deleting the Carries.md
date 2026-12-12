---
tags: [function-fields, F2x, carries, catalan, log2-3, twins]
status: verified
created: 2026-12-10
---

# Deleting the Carries (S3)

**Question.** The analogy says the integers are like a curve. On an actual curve, where shtukas exist, what becomes of the Collatz problem?

**Answer.** It becomes easy, and for a reason that has nothing to do with shtukas. Polynomials over F₂ add without carries. The polynomial version of 3x+1 is the integer map with every carry deleted, and without carries the size of a number can never grow. Every orbit reaches 1 by a two-line argument. What is lost is everything the repo has found about log₂3: on a curve the sizes of all points are whole multiples of one unit, so there is no irrational slope, no comma, no gap classes. The carry out of the top bit is worth exactly {log₂3} = 0.585 bits per odd step, and that fraction is the whole of the difficulty.

Script: `scripts/s03_delete_the_carries.py`. Numbers: `results/s03_delete_the_carries.json`.

![[results/s03_delete_the_carries.png]]

## 1. The twin — Known

Write a polynomial over F₂ as its string of coefficients: 27 = 11011 is x⁴ + x³ + x + 1. Addition is XOR. Then

| | integers | polynomials over F₂ |
|---|---|---|
| "2" | 2 | x |
| "3" | 3 = 2 + 1 | x + 1 |
| even step | n → n/2 | f → f/x |
| odd step | n → (3n+1)/2: shift, add, add 1, shift back | f → ((x+1)f + 1)/x: shift, XOR, XOR 1, shift back |
| size | log₂ n | degree |

The two maps are the same circuit, with and without the carry wire. The polynomial map was introduced by Hicks, Mullen, Yucas and Zavislak (*A polynomial analogue of the 3n+1 problem*, Amer. Math. Monthly, 2008), who proved that every orbit reaches 1. (Citation from memory.)

## 2. Why the twin is a theorem — Proved (two lines), verified

Multiplying by x + 1 raises the degree by exactly 1, and dividing by x lowers it by exactly 1. So an odd step leaves the degree unchanged and an even step lowers it. Put g = f + 1; an odd step sends g to (x+1)g/x, so a run of odd steps lasts exactly as long as x divides g, which is finite unless f = 1. Hence the degree falls again and again until f = 1. ∎

The same computation gives the whole dropping structure:

- the stopping time of an odd f is 1 + (the number of times x divides f + 1);
- the class with stopping time j + 1 is the single residue class f ≡ 1 + x^j mod x^(j+1);
- every stopping time occurs, and each has exactly one dropping word, 1…10.

Checked on all 8,388,606 polynomials of degree at most 22: every one reaches 1, and the stopping-time law has no exception. The longest orbit at degree 22 takes 77 steps; the average is 41.8, close to twice the degree. The bound in the literature is a constant times degree^1.5 (Alon, Behajaina and Paran, 2024; from memory).

Compare the integers. There the dropping word of a class is not 1…10 but any of N(s) = 1, 1, 2, 3, 7, 12, 30, 85, … words, because after s odd steps the number has grown by s·log₂3 bits and needs ⌈s·log₂3⌉ halvings, more than s, to come back. In the twin it needs exactly one.

## 3. What a carry is worth — Verified

At an odd step n → 3n+1 a number gains either 1 bit or 2. Without carries it would always gain 1, the degree of x + 1. The second bit is a carry out of the top.

| map | bits gained without carries | share of odd steps that gain one more | fractional part of log₂q |
|---|---|---|---|
| 3x+1 | 1 | 0.58500 | 0.58496 |
| 5x+1 | 2 | 0.32202 | 0.32193 |
| 7x+1 | 2 | 0.80741 | 0.80735 |

(40 random 3000-bit starts, 1500 steps each, about 30,000 odd steps per map.) So deleting the carries replaces log₂q by its integer part. For q = 3 that turns a multiplier of 1.585 bits into 1 bit, and a problem nobody can solve into a two-line lemma. For 3x+1 the carries are not a complication on top of the dynamics. They are the 0.585.

## 4. On a curve there is no comma — Known

On a curve over F₂ every size is a whole power of 2: the size of f is 2 to the degree. So "how many halvings undo one tripling" is a ratio of two integers. With a two-way choice at each step the dividing point has degree 1, and the ratio is a whole number, the degree of the multiplier. Over the integers the corresponding ratio is log 3 / log 2, which is irrational because 2 and 3 are different primes.

Everything the repo has built on that irrationality is therefore a feature of Spec Z that no curve has: the stopping-time spectrum k = ⌈s·log₂6⌉ and its gap classes ([[Odd Stopping Time Spectrum]]), the lattice paths under a line of slope log₂3 ([[Lattice Path Formula]]), the three-distance structure, the comma comb and the whole of `orbits-as-scales`. In music terms, a curve is equal-tempered by construction: every interval is a whole number of steps. The Pythagorean comma exists because the points 2 and 3 of Spec Z have incommensurable lengths.

The number of dropping words shows it directly (bottom-left panel). Replace x + 1 by a multiplier of degree 2, which is "5x+1 without carries" (x² + 1) or "7x+1 without carries" (x² + x + 1). The dropping words are then the paths that first go below a line of slope exactly 2, and their number is the Catalan sequence:

| length of the dropping word | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 15 | 16 | 17 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| twin of 3 (slope 1) | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| twins of 5 and 7 (slope 2) | 1 | 0 | 1 | 0 | 2 | 5 | 0 | 14 | 0 | 42 | 0 | 132 | 429 | 0 | 1430 |
| 3x+1 over the integers (slope log₂3) | 1 | 1 | 0 | 1 | 2 | 3 | 7 | 0 | 12 | 0 | 30 | 85 | 173 | 476 | 0 |

Counted from the maps themselves, over every residue mod x^e. The integer sequence (OEIS A100982) is the same count for a line of irrational slope. The Catalan numbers have an algebraic generating function; the repo's N(s) is what that count becomes when the slope cannot be a fraction.

## 5. The critical twins: almost all is not all, even on a curve — Verified to the stated caps

For the twin of 3 the pointwise statement is easy because the degree cannot increase. The twins of 5 and 7 have no such luck: an odd step gains one degree, an even step loses one, and the two are equally likely. Their stopping-time law is exactly the fair-coin law of the table above. Their individual orbits are something else.

| twin of | starts (degree ≤ 10) | cycles found | cycle lengths | not in a cycle after 4000 steps |
|---|---|---|---|---|
| 3 | 2047 | 1 | 1 | 0 |
| 5 (x² + 1) | 2047 | 96 | 2, 4, 8, 16, 32, 64, 128 | 517 (25%), degree up to 3241 |
| 7 (x² + x + 1) | 2047 | 85 | 4 to 384 | 126 (6%), degree up to 1037 |

For the twin of 5 and starts of degree at most 8, the unresolved share is the same 24.7% at 1000, 4000 and 16,000 steps, and those orbits have climbed almost one degree per step. They look divergent, with a regular self-similar pattern. A fair coin would bring every one of them back.

That divergence can be real is **Known**: Matthews and Leigh (J. Number Theory, 1987; from memory) proved it for the multiplier (x+1)³ started at 1 + x + x³. Here that orbit has degree 863 after 1000 steps and 15,437 after 20,000, in runs of odd steps of lengths 4, 8, 16, 32, …. I have not checked whether the two critical twins are treated in the literature.

**Added 11 December (S11, [[Climbing Without Carries]]).** They are. For the twin of 5, Matthews and Leigh proved in 1987 that one orbit diverges (as reported by Nichols, arXiv 1610.02545, which I read; their own paper I have not). S11 proves it again and gives a family of such orbits. For the twin of 7 the existence of a divergent orbit is open in Nichols's paper and here. The climbing orbits of the twin of 5 gain 3/5, 15/17, 63/65, … of a degree per step, not "almost one" in general.

The lesson for the integer problem: even where the integers are a curve, a law that holds for almost every start (here an exact one) says nothing about a given start. The twin of 3 is true because of monotonicity, not because of mixing. The repo's assessment of 2026-09-10 says the same of every mixing-type argument for Collatz.

## 6. What this means for shtukas

The function-field setting is where shtukas live, and in that setting the 3x+1 problem needed none of them. The difficulty of the integer problem is not a missing function-field tool waiting to be transported. It is the one feature that fails to transport: the point at infinity of Spec Z is archimedean, addition carries, and the lengths log 2 and log 3 do not fit. An absolute theory would have to speak about that point to say anything here.

## The −1 test

In characteristic 2, +1 = −1. The twin of 3x+1 is also the twin of 3x−1, which over the integers has the cycles through 5 and 17. The twin has only the fixed point 1. So the extra cycles of 3x−1, like the growth of 3x+1, are made entirely of carries. This note fails the −1 test completely, and that is its content: the twin cannot see the sign.

## Prior art

Hicks, Mullen, Yucas, Zavislak (2008); Alon, Behajaina, Paran (2024); Matthews and Leigh (1987), all from memory and worth checking before quoting. OEIS A100982 for N(s) (the repo's `investigate-ternary-llms` summary, finding 1). The carry as the difference between Z₂ and F₂[[x]] is the classical statement that Z₂ is the ring of Witt vectors of F₂. The transducer that carries out 3x+1 digit by digit is the subject of `investigate-ternary-llms` (Experiment E); in these terms its states are the carries. The reading "the carries are the fractional part of log₂3, and a curve has no comma" is, as far as I know, new here.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s03_delete_the_carries.py
```

## Related

[[Three Points]] · [[The Shape and Its Points]] · [[The December Announcement]] · [[00 Index]]
