---
tags: [spec-z, arithmetic-geometry, shtukas, function-fields, adeles, index]
status: verified
created: 2026-12-10
---

# Orbits on Spec Z — Index

**The prompt.** "I just read about Spec(Z) and absolute shtukas. The analogy I heard was that the integers are a shape and the primes are points on this shape. I want to investigate our orbits as a kind of traversal of this shape. We even did some work modelling neural nets that might capture some of this in a 'higher dimension'. With the latest work from Alpöge this gets really interesting. Could there be any use for this type of object underlying the orbits and dropping classes?"

**The one-line answer.** Yes, there is a shape under the orbits, and it is small. Of all the points of Spec Z, the Collatz map touches three: 2, 3 and the point at infinity (ordinary size). A dropping word is one element of a group that moves in a tree at 2, a tree at 3 and the half-plane at infinity at the same time. Every other prime is a spectator. Whether an "absolute shtuka" helps depends on one thing only: whether it sees the point at infinity, because that is where the conjecture lives.

## What was found

| # | Note | Result in one sentence | Label |
|---|---|---|---|
| S1 | [[The Shape and Its Points]] | Read n as a function on the primes. An orbit visits every prime p ≥ 5 at rate 1/p, never returns to 3 after its first odd step, and forgets all its odd prime factors at every odd step. The points other than 2 and 3 take no part. | Known dictionary; verified |
| S2 | [[Three Points]] | A dropping word is one affine map over Z[1/6]. It walks e levels down the tree at 2 (the bits it read), s levels down the tree at 3 (the trits it wrote) and moves the half-plane by the bits it destroyed. Its three axes end at the same rational number, the class's fixed point. For s ≤ 21 the N(s) words of a class land in N(s) different 3-adic balls: the class sits one-to-one in both trees. (Proved for s ≤ 15 in S2; S8 settles the rest: it fails from s = 22.) | Known geometry, new reading; one lemma proved here |
| S3 | [[Deleting the Carries]] | Over F₂[x] the integers really are a curve. There the 3x+1 map is the integer map with the carries deleted, and every orbit reaches 1 by a two-line argument. All of the repo's log₂3 structure disappears with the carries: on a curve the sizes of all points are commensurable, so there is no comma. The carry out of the top bit is worth exactly {log₂3} = 0.585 bits per odd step. | Known theorem (Hicks, Mullen, Yucas, Zavislak 2008); verified to degree 22; the reading is new here |
| S4 | [[Primes as Loops Around 2]] | The dropping class of a prime is its Frobenius element in the tower of fields branched only at 2. Class 3 is "p splits in Z[i]". The Riemann hypothesis for the 2-power characters predicts how the primes fill each class: class 3 runs behind by ½·√x/log x (Chebyshev's bias), the others share the surplus, and all classes are filled more evenly than chance. That explains the hyper-uniformity seen in [[Prime Dropping Residues]]. | Known theory (Rubinstein and Sarnak 1994), applied here; verified to 10⁹ |
| S5 | [[The December Announcement]] | What Alpöge announced, what is and is not public, and what each item would give for Collatz. abc says an odd number and its successor cannot both be built from repeated primes; on the cycle equation it is weaker than Baker. Effective Roth does not apply to log₂3. The absolute shtuka is unpublished. | Sourced summary; verified computations; no bearing on the conjecture |
| S6 | [[The Two Papers Seen From Three Points]] | The 2023 paper's stopping lines are the affine maps of the dropping words: 3^s·x + (2^e − 3^s)·y = c_w, with the word's fixed point as y-intercept and the Θ of S2 as x-intercept. The 2024 paper's Pythagorean triple is that plot followed by squaring in Z[i]; it keeps the ratio d/n, the coordinate at infinity. The even leg 2mn is the carry, so the triangle collapses over F₂[x]. | The papers' Conjecture 1 proved; identities sorted from Collatz content; verified for 81,119 words |
| S7 | [[The Powers of a Prime]] | The class of p^k is the k-th power of the Frobenius of p. Even powers are in class 3. The odd powers of p fill the ball of numbers that start with exactly a = v₂(p + 1) odd steps, so the class shares among the powers are exact fractions that depend on p only through a (powers of 3: half in class 6, a quarter in class 8). Counted with Riemann's weights 1/k, prime powers show no lag in class 3. Along orbits p^j divides one term in p^j for p ≥ 5. | Known lemmas, assembled; verified for 11 primes and exponents below 2048, and to 10⁹ |
| S8 | [[Two Numbers With One Drop]] | Open question 1, closed. A dropping class is one-to-one in the tree at 3 up to 21 odd steps and not from 22 (dropping time 57). A collision is two integers with the same dropping time and the same destination. The smallest are 311291 and 311295 (109 steps, to 230812); in class 57 they are 5348744187 and 5348744191. The two numbers are 4 apart because −1 and −5, the two smallest negative cycles, are. | Proved for s ≤ 20; exhaustive search for s = 21 to 30; all n below 2³³ scanned |
| S9 | [[The Powers Determine the Prime]] | Open question from S7, closed. For numbers that are 3 mod 4, the dropping times of q, q³, q⁵, … determine q. Bit m of q is read from a power that is still above its start after m steps. 430 powers separate all 4,194,304 such numbers below 2²⁴. | Proved here; rate measured |
| S10 | [[Roads and Houses]] | The author's picture after S7, made exact. An odd number has a district (the power of 2 in n + 1), a road (its residue class, a linear polynomial r + 2^e·t) and a house t; this is Paper 2's time, page and offset with one level added. Every road has primes, in order of house number. Factoring gives the address by addition of 2-adic logarithms, but a factor's class gives 0.00 of the 3.45 bits about a product's class. No proof follows: the map shows roads, and a number that never dropped would be on no road. Interactive map: https://claude.ai/artifact/3kVnJ2zhB1WoZPhAwsqonp | Known and in the repo already (address, logarithm law); verified again; the district rule, the bit counts and the cost of the + 1 are new |
| S11 | [[Climbing Without Carries]] | Open question 3. The twin of 5 over F₂[x] has orbits that climb for ever: known since Matthews and Leigh (1987), proved again here with an explicit family that gains 4^b − 1 in degree every 4^b + 1 steps. The twin of 7 has a cycle of every length 2^(j+1); whether it has a divergent orbit is open here and in the literature. In both, the opening run of odd steps is the agreement of f with the fixed point 1/(x + q), the polynomial form of the district. | Known for b = 1 (not read in the original); proved here; checked to degree 32,640; twin of 7 open |

## The answers to the prompt

**Is there a geometric object under the orbits and the dropping classes?** Yes: the group of maps x → ax + b with a = ±2^i 3^j and b in Z[1/6], acting on the product of the upper half-plane, the tree of 2-adic balls and the tree of 3-adic balls. It is a standard object (an S-arithmetic group for S = {2, 3, ∞}). The repo's own results are its three shadows: "membership is 2-adic" is the tree at 2, the "3-adic lock" is the tree at 3, the "bit destruction" is the translation length in the half-plane. See S2.

**Orbits as a traversal of the shape.** Taken literally, an orbit does traverse the points: S1 draws it. But the traversal of the points p ≥ 5 is as featureless as it could be, and that is itself the finding. The traversal that carries information is the walk in the two trees.

**Would a shtuka-like object help?** Where shtukas exist (over a function field), the Collatz problem is not hard, and the reason has nothing to do with shtukas: there are no carries, so size can never grow (S3). The whole difficulty of the integer problem is the one thing a curve does not have, an archimedean point whose sizes log 2 and log 3 are incommensurable. A theory over Spec Z would bear on Collatz only if it put the points 2, 3 and ∞ on the same footing. One precise hook, flagged as **Analogy**: a parity word is a modification of the trivial rank-2 lattice Z² at the two points 2 and 3 and nowhere else, which is the shape of a shtuka with two legs minus the Frobenius. If the announced definition allows legs at 2 and 3, that is the first thing to try. See S2 §5 and S5.

**The neural nets and the "higher dimension".** An integer has one coordinate at every point: its 2-adic digits, its 3-adic digits, its 5-adic digits, …, and its size. That list is the number's adele, and it is the natural high-dimensional embedding. The repo's experiments already live in it. A transformer's Collatz accuracy depends on the base because base b shows the model the coordinates at the primes dividing b and nothing else: base 2 shows the point 2, base 3 only the point 3 (where the model could not tell how many halvings to apply), bases 6 and 24 both (finding 5 of `investigate-ternary-llms`). Of the six lenses in [[Collatz Embeddings]], `drop_class`, `alpha_prefix` and `force` are functions of the coordinate at 2, `mod3` of the coordinate at 3, and `slope_log` records the class's motion at infinity. A next experiment, **not done here**: give a model the three coordinates as separate inputs (n mod 2^a, n mod 3^b, log n) and probe which is read where. S2 predicts that the class is read from the first alone, the landing residue is written to the second, and no other prime's coordinate is ever used.

**The Pythagorean triples of the two papers (added 11 December).** They are a shadow of the three-point object, and the 2023 plot is a sharper one than the triangle. Each dropping word is a line in the plot of stopping points; its intercepts are the word's fixed point and the Θ of the lemma in S2; its step is (2^e, 3^s). The triangle keeps only d/n. Its link to the function-field picture is the carry: the even leg 2mn is what squaring misses by when it is not a Frobenius. See S6.

**Have the powers of the primes been investigated? (added 11 December.)** Yes, in September and again in the ternary-LLM thread; both found the class of p^k periodic in k and nothing else. S7 gives the period its reason and its exact shares, and extends S1 and S4 to prime powers. No new pattern was found.

**Are the classes addresses for the primes, and does factoring give a constructive proof? (added 11 December.)** The address picture is exact: district, road, house (S10), which is Paper 2's time, page and offset with the district on top. A road is a linear polynomial in the house number, every road has primes, and they are ordered. Factoring gives a number's address by adding the 2-adic logarithms of its prime factors, so the road can be written down without running the orbit. No proof follows. Every statement on the map is about roads, every road drops by definition, and a number that never dropped would be on no road; −1, −5 and −17 are such addresses. The factorisation of p + 1 gives the opening run of odd steps for free, and then the halvings need the factorisation of a neighbour. The interactive map is at https://claude.ai/artifact/3kVnJ2zhB1WoZPhAwsqonp.

## Labels

Every claim carries one of: **Known** (in the literature, cited), **Proved here**, **Verified** (computed, with the bound), **Conjecture**, **Analogy**, **Dead end**. Citations marked "from memory" were not re-checked against the source in this session.

**The −1 test.** A statement that holds equally for 3x−1 cannot bear on the conjecture. Everything in S1, S2, S4, S5 and S6 passes to 3x−1 unchanged, and S7 and S9 pass with p + 1 and p − 1 exchanged. The collisions of S8 are the same pairs of words for 3x−1 (checked). S10 passes under n → −n, and there 5 and 17 are positive integers on no road, which is why the address picture cannot prove anything. S3 fails the test in the strongest way possible: in characteristic 2, +1 and −1 are the same, so the carry-free twin of 3x+1 *is* the carry-free twin of 3x−1. The sign, like the growth, is carried by the carries.

## What this thread does not do

It proves nothing about the conjecture. It does not use Alpöge's definition, which has not been published. I could not open alpo.ge or the post itself from this session; S5 says exactly what its account rests on.

## Report page

`web/report.html` is the one-page report: the answer, the seven findings with their figures, the prompt scored, corrections and open questions. It is published at https://claude.ai/artifact/Mf8dbGAAHsPfthocJsG9Ec (private to the owner). The page loads its figures from `figs/`, which on publishing are the PNGs in `results/`.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s01_walk_over_the_points.py     # half a minute
.venv/bin/python research/orbits-on-spec-z/scripts/s02_three_points.py
.venv/bin/python research/orbits-on-spec-z/scripts/s03_delete_the_carries.py
.venv/bin/python research/orbits-on-spec-z/scripts/s04_primes_as_loops_around_2.py   # sieve to 10^9, a few seconds
.venv/bin/python research/orbits-on-spec-z/scripts/s05_abc_on_one_step.py          # 300 MB sieve, a quarter of a minute
.venv/bin/python research/orbits-on-spec-z/scripts/s06_the_two_papers.py           # a few seconds
.venv/bin/python research/orbits-on-spec-z/scripts/s07_prime_powers.py             # a quarter of a minute
.venv/bin/python research/orbits-on-spec-z/scripts/s08_collisions_at_3.py          # about a minute, 3 GB of memory
.venv/bin/python research/orbits-on-spec-z/scripts/s09_powers_determine_the_prime.py   # half a minute
.venv/bin/python research/orbits-on-spec-z/scripts/s10_addresses.py                   # ten seconds
.venv/bin/python research/orbits-on-spec-z/scripts/s11_carry_free_twins.py           # under a minute
```

The scripts need `numba` (`pip install -e ".[research]"`) and reuse the plot style of `research/hilbert-trajectories/scripts/hstyle.py`.
