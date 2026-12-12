---
tags: [spec-z, function-field, carry-free, divergence, cycles, open-question]
status: verified
created: 2026-12-11
---

# Climbing Without Carries (S11)

**Question.** Open question 3 of the thread, from [[Deleting the Carries]]: are the climbing orbits of the carry-free twins of 5 and 7 truly divergent, and is that in the literature?

**Answer.** For the twin of 5, yes on both counts. Divergence of one orbit was proved by Matthews and Leigh in 1987, which S3 did not know. This note gives a short proof of its own and gets a little more: an explicit family of climbing orbits, one for each b ≥ 1, gaining 4^b − 1 in degree every 4^b + 1 steps. For the twin of 7 the question is open here and, as far as I could find, in the literature. What is proved for it is a family of cycles, one of length 2^(j+1) for every j ≥ 1.

Script: `scripts/s11_carry_free_twins.py`. Numbers: `results/s11_carry_free_twins.json`.

![[results/s11_carry_free_twins.png]]

## Setting

Polynomials over F₂, written as bit strings. Call f even if x divides it and odd otherwise. Fix an odd q. The map is

- T(f) = f / x if f is even,
- T(f) = (q·f + 1) / x if f is odd.

The twin of 5 is q = x² + 1, the twin of 7 is q = x² + x + 1. For both, an odd step raises the degree by 1 and a halving lowers it by 1. This is the critical case of S3: an orbit climbs if more than half of its steps are odd.

## 1. What the literature has — Known, read on 11 December

- **Matthews and Leigh, 1987** (J. Number Theory). Not read. Lagarias's annotated bibliography quotes the example ((x+1)³·f + 1)/x and says the paper "proves that divergent trajectories exist for certain such maps". Nichols (below) says they "exhibit a polynomial with a provably divergent trajectory when m = t² + 1", and that the construction extends to t^n + 1 for even n. S3 cited only the (x+1)³ example, from memory. So for the twin of 5 the divergence is known.
- **Nichols, 2018** (Experimental Mathematics 27; arXiv 1610.02545; read in full). Treats both quadratic multipliers. Proves that almost every start has a finite stopping time when deg q ≤ 2. States that divergent starts have density zero (Theorem 2.6; the argument is a few lines of "with probability 1" and I have not verified it). For x² + x + 1 he prints the 8-cycle through x² + 1, reports that x⁶ + x² + x + 1 does not repeat within two billion steps, and leaves the existence of a divergent orbit open. Of the 1,048,576 polynomials of degree below 20, he reports 147,906 with stopping time above 10⁵ for x² + 1 and 104,549 for x² + x + 1.
- **Hicks, Mullen, Yucas, Zavislak, 2008** and **Alon, Behajaina, Paran, 2024** treat only the multiplier x + 1, which S3 used.

A second agent ran this search; I read the Nichols paper myself. Nothing later than 2018 on the twin of 7 was found. oeis.org could not be reached.

## 2. The opening run of odd steps — Proved here (elementary), verified

Let F = 1/(x + q), a power series with constant term 1. For the twin of 5, F = 1/(1 + x + x²) = 1 + x + x³ + x⁴ + x⁶ + x⁷ + … (coefficients 1, 1, 0 repeating). For the twin of 7, F = 1/(1 + x)² = 1 + x² + x⁴ + ….

**Lemma 1.** If f is odd then T(f) + F = (q/x)·(f + F).

*Proof.* (x + q)·F = 1 gives 1 + x·F = q·F. So T(f) + F = (q·f + 1 + x·F)/x = q·(f + F)/x. ∎

F is the fixed point of the odd branch. Since F has constant term 1, f is odd exactly when x divides f + F. Each odd step lowers the power of x in f + F by one. So **the number of odd steps an orbit opens with is the number of low coefficients in which f agrees with F.**

This is the district of [[Roads and Houses]]. For integers the fixed point of the odd branch is −1, and the number of opening odd steps of n is the power of 2 in n + 1.

Checked on 20,000 random odd starts of degree up to 59 for each twin: no failure.

## 3. The twin of 5: a family of orbits that climb for ever — Proved here; the first is surely Matthews and Leigh's

For D divisible by 3 let

f_D = (1 + x^(D+1) + x^(D+2)) / (1 + x + x²),

a polynomial of degree D. It is F cut off after the term x^D.

**Theorem.** Let q = x² + 1 and D = (4^b − 1)·2^k with b ≥ 1 and k ≥ 0. Then T applied D + 2^(k+1) times to f_D gives f_(2D). The steps are D + 1 odd steps, then 2^k − 1 times (halving, odd step), then one halving.

So the orbit of f_D passes through f_(2D), f_(4D), … and its degree tends to infinity. It gains 4^b − 1 in degree every 4^b + 1 steps: slopes 3/5, 15/17, 63/65, …. Orbits with different b never meet, because their slopes differ. For b = 1 and k = 0 the start is f_3 = x³ + x + 1, which is T²(x³ + 1); this is the climbing orbit S3 saw.

*Proof.* Write n = 4^b − 1, M = 2^(k+1) and y = x^M, so 2D = n·M. Note q/x = (1 + x)²/x.

*The run of odd steps.* f_D + F = x^(D+1)·(1 + x)·F. By Lemma 1, after r odd steps the value is F·(1 + x^(D+1−r)·(1 + x)^(2r+1)). For r ≤ D this has constant term 1, so steps 1 to D + 1 are all odd. They end at

g = F·(1 + (1 + x)^(2D+3)),

which is even.

*A second fixed point.* If g ≡ x mod x², then a halving followed by an odd step sends g to U(g) = (q·g + x)/x², and

U(g) + x = (q·g + x + x³)/x² = (q/x²)·(g + x),

because x + x³ = x·q. The polynomial x is the fixed point of U; it is the trivial cycle x → 1 → x. Each pair of steps lowers the power of x in g + x by two.

*The distance from g to x.* Using 1 + x + x² + x³ = (1 + x)³,

g + x = F·((1 + x)³ + (1 + x)^(2D+3)) = F·(1 + x)³·(1 + (1 + x)^(2D)).

Squaring is additive over F₂, so (1 + x)^M = 1 + y and (1 + x)^(2D) = (1 + y)^n. Because n + 1 is a power of 2, (1 + y)^(n+1) = 1 + y^(n+1), hence 1 + (1 + y)^n = y·(1 + y^n)/(1 + y). So

g + x = F·(1 + x)³·y·(1 + y^n)/(1 + y),

and x divides it exactly M times.

*The alternating phase.* After j pairs the value is x + (1 + x)^(2j)·x^(−2j)·(g + x). For j ≤ M/2 − 1 it is still ≡ x mod x², so the next pair is again (halving, odd step). After j = M/2 − 1 = 2^k − 1 pairs it is

x + x²·(1 + x)^(M+1)·F·(1 + y^n)/(1 + y) = x + x²·(1 + x)·F·(1 + y^n).

One more halving gives h = 1 + x·(1 + x)·F·(1 + y^n). Then

h·(1 + x + x²) = 1 + x + x² + (x + x²)·(1 + y^n) = 1 + (x + x²)·x^(2D) = 1 + x^(2D+1) + x^(2D+2).

So h = f_(2D). The number of steps is (D + 1) + 2·(2^k − 1) + 1 = D + 2^(k+1). ∎

The proof uses n + 1 being a power of 2 once, and D divisible by 3 forces that power to be a power of 4.

**Checked.** For b = 1, 2, 3, 4 and every k with D ≤ 40,000 (the largest D are 24,576, 30,720, 32,256 and 32,640), the script follows the orbit from f_D step by step, compares every parity with the predicted pattern, and compares the end with f_(2D): no failure. From x³ + 1 the orbit stands at f_D after exactly 5D/3 − 3 steps for D = 3, 6, 12, …. The odd parts 9, 21, 27 and 45, which are not of the form 4^b − 1, do not reach f_(2D) within 60·D steps.

I have not read Matthews and Leigh's paper. Their example for this multiplier is very likely the case b = 1. I do not know whether the orbits with b ≥ 2 are in print.

## 4. The twin of 5: what small starts do — Verified, with a cap

| starts of degree | number | end in a cycle | reach the orbit of x³ + 1 | neither within 20,000 steps |
|---|---|---|---|---|
| ≤ 10 | 2,047 | 1,531 (74.8%) | 231 (11.3%) | 285 (13.9%) |
| ≤ 12 | 8,191 | 6,072 (74.1%) | 616 (7.5%) | 1,503 (18.3%) |

A start that joins does so within 29 steps (degree ≤ 10) or 36 steps (degree ≤ 12). Cycle lengths seen: 2, 4, 8, …, 2048 and, at degree ≤ 12, also 48. S3 counted 517 starts of degree ≤ 10 not in a cycle after 4,000 steps; with the longer run one of them closes into a cycle of length 2048, leaving 516 = 231 + 285.

So a fixed share of the small starts is now proved to diverge: they reach the orbit of x³ + 1. The starts marked "neither" did not cycle and did not reach that orbit within the cap. Some of them may lie on the orbits with b ≥ 2 or on families not found here.

## 5. The twin of 7: a cycle of every length 2^(j+1) — Proved here

For j ≥ 1 let c_j = (1 + x^(2^j))/(1 + x)² = 1 + x² + x⁴ + … + x^(2^j − 2).

**Theorem.** For q = x² + x + 1, c_j lies on a cycle of length exactly 2^(j+1): 2^j odd steps, then 2^j halvings.

*Proof.* Here F = 1/(1 + x)², and c_j + F = x^(2^j)·F. By Lemma 1 the first 2^j steps are odd and end at F·(1 + q^(2^j)). Squaring is additive, so q^(2^j) = 1 + x^(2^j) + x^(2^(j+1)), and the value is x^(2^j)·(1 + x^(2^j))·F = x^(2^j)·c_j. Then 2^j halvings return to c_j. No value repeats earlier: the values on the way up are odd, and the values on the way down are even until the last. ∎

j = 1 is the trivial cycle 1 → x + 1 → x² → x → 1. j = 2 is the 8-cycle that Nichols prints; the script reproduces his list term by term. The script confirms the period for j = 1 to 13. Nichols observed that nearly all cycle lengths are powers of 2. This family accounts for one cycle of each such length. It does not account for all of them.

## 6. The twin of 7: the climbing orbit — Open

The smallest start that does not cycle is x⁶ + x² + x + 1, the one Nichols followed.

| steps | 1,000 | 10,000 | 60,000 | 100,000 | 200,000 | 300,000 |
|---|---|---|---|---|---|---|
| degree | 264 | 1,954 | 12,168 | 20,072 | 39,806 | 59,810 |
| degree / steps | 0.264 | 0.195 | 0.203 | 0.201 | 0.199 | 0.199 |

The climb per step settles near 1/5, which means three odd steps in every five. The record runs of odd steps have lengths 1, 5, 9, 16, 24, 28, 32, 36, 40, 41, 44, 61, 68, starting at steps 0, 2, 30, 163, 339, 923, 3635, 5739, 34375, 57586, 63435, 111258, 260767.

By Lemma 1 each run of odd steps is as long as the agreement of the current value with F = 1 + x² + x⁴ + …. The record runs come at irregular times. I looked for a state that reproduces itself at a larger scale, as f_D does for the twin of 5, and did not find one. The difference between the two twins is visible in the proofs: for x² + 1 the factor q/x is (1 + x)²/x, a power of one linear factor, and every Frobenius power stays sparse in both fixed-point coordinates. For x² + x + 1 the second fixed point, of (halving, odd step), is x/(1 + x), which is not a polynomial.

Nichols reports that his apparently divergent orbits for this multiplier climb "with slope 2/5". I measure about 1/5 of a degree per step on the same start, with the same map (his 8-cycle is reproduced exactly). I have not resolved the difference; his figure may count steps differently.

Census with the same cap of 20,000 steps: of the 2,047 starts of degree ≤ 10, 1,949 end in a cycle and 98 (4.8%) do not; of the 8,191 of degree ≤ 12, 7,818 and 373 (4.6%). Cycle lengths seen run from 4 to 4096 and include 96, 160, 192 and 384, which are not powers of 2.

## What this corrects

[[Deleting the Carries]] §5 said that divergence was known for one other multiplier and that I had not checked the two critical twins. For the twin of 5 it has been known since 1987. A dated note is added there.

## What this does not do

It does not decide whether any orbit of the twin of 7 diverges. It does not classify the starts of the twin of 5 that neither cycle nor join the orbit of x³ + 1. It does not say what share of all starts diverge; Nichols's Theorem 2.6 says the share tends to zero with the degree, and the census here is far from that limit.

## The −1 test

Over F₂, +1 and −1 are the same, so each statement here is about the twins of qx + 1 and qx − 1 at once. As in S3, nothing over F₂[x] can bear on a conjecture that is false for 3x − 1.

## What it means for the thread

S3 said that without carries there is no size to grow and the 3x + 1 twin is trivial. That stands. The twins of 5 and 7 show the other side: where the degree can grow, the carry-free map has orbits that climb for ever, and for the twin of 5 they can be written down. The integer map 5x + 1 is believed to have divergent orbits and none is proved. The carries are what stand between this proof and that problem.

## Prior art

Section 1. In addition: Gallardo and Rahavandrainy (arXiv 2308.01181, 2510.07530) use x² + x + 1 with division by powers of x and x + 1, a different map that always terminates.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s11_carry_free_twins.py    # under a minute
```

## Related

[[Deleting the Carries]] · [[Roads and Houses]] · [[Three Points]] · [[00 Index]]
