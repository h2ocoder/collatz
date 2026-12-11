---
tags: [spec-z, dropping-words, prefix-code, factorisation, stopping-circles, 2-adic-logarithm, visual]
status: verified
created: 2026-12-11
---

# Two Factorisations (S13)

**Suggestions (from the author, after S12).**

1. Perhaps a number can be represented uniquely by its dropping orbit.
2. Knowing the prime factorisation, one could generate the stopping circle of a number from the "primitive" circles, those of its primes.

**Answers.**

1. Yes. Cut the orbit of n each time it reaches a new lowest value. Each piece is a dropping word, the cut can be made in only one way, and the list of words gives n back. So a number has two factorisations: its value into primes, and its orbit into dropping words. The conjecture says that the second one always exists.
2. In part. The circles of n all pass through two points, and that pair multiplies: it is generated from the pairs of the primes. Which circle through the two points does not come from the circles of the primes. Three primes with the same circle, multiplied by the same fourth prime, give three different circles (panel (c)). What does generate the circle is the 2-adic angle of each prime, because the angles add. A prime's own circle shows only the first digits of its angle. The rest are shown by the circles of its powers. In that sense primitive circles exist: for each prime, the circles of its odd powers.

Script: `scripts/s13_two_factorisations.py`. Numbers: `results/s13_two_factorisations.json`.

![[results/s13_two_factorisations.png]]

## 1. What determines a number, and what does not

| Given | Is n determined? | Where |
|---|---|---|
| the dropping time (the class) | no: infinitely many roads and houses | |
| the dropping word (the road) | no: one number for each house t | [[Roads and Houses]] |
| the dropping time and the destination | no, from 22 odd steps on: 311291 and 311295 | [[Two Numbers With One Drop]] |
| the dropping word and the house | yes: n = r + 2^e · t | [[Roads and Houses]] |
| the dropping word and the destination | yes: n = (2^e · d − c) / 3^s | [[Nested Dropping Sets]] |
| the list of dropping words down to 1 | yes | §2 |
| the dropping times of q, q³, q⁵, … | yes, for q that is 3 mod 4 | [[The Powers Determine the Prime]] |

## 2. The orbit as a product of dropping words — Known pieces, assembled; verified

Take n ≥ 2 and follow it until it is first below n. That is its dropping word w₁, and it lands on d₁. Do the same from d₁, and so on. The values n > d₁ > d₂ > … are the successive lowest values of the orbit. If the orbit reaches 1 the list stops there.

**The words are a prefix code.** No dropping word is the beginning of another, because a word ends at the first moment the orbit is below its start. Checked on the 4,404 words with at most 12 odd steps (the halving of an even number counts as the one-step word). So a sequence of odd and even steps can be cut into dropping words in at most one way.

**The list gives the number back.** Each word is an affine map with a unique inverse, n = (2^e · d − c) / 3^s. This is the backward dictionary of [[Nested Dropping Sets]]. Applying it word by word from 1 returned n for every seventh n up to 200,000.

Example, panel (a):

> 27 = [59 steps, 37 odd] · [5 steps, 3 odd] · [1] · [1] · [2 steps, 1 odd] · [1] · [1], through 27 → 23 → 20 → 10 → 5 → 4 → 2 → 1.

This is a factorisation in the plain sense. The maps x → x/2 and x → (3x + 1)/2 generate a free monoid, the dropping words are its code words, and the orbit of n is one product of them. It is unique, like the prime factorisation, and unlike it the order matters.

**The conjecture in these words.** Every n ≥ 2 has a dropping word if and only if every orbit reaches 1. So the conjecture is the statement that every number has this second factorisation. That equivalence is old.

## 3. How the second factorisation behaves — Known (Terras), measured

**Length.** A dropping word is 3.4927 steps long on average. Each step loses 1 − ½·log₂ 3 = 0.2075 binary digits on average, so a word loses 0.7248 digits, and a number has about 1.38 words per binary digit.

| numbers | words, measured | words, predicted |
|---|---|---|
| 100,000 to 200,000, all | 23.49 | 23.72 |
| 64 bits, 150 random | 88.2 | 88.3 |
| 128 bits, 150 random | 176.3 | 176.6 |
| 256 bits, 150 random | 352.5 | 353.2 |
| 512 bits, 150 random | 705.4 | 706.4 |

A number has far more dynamical factors than prime factors: about 1.38 · log₂ n against about log log n.

**Independence.** Among any 2¹⁶ consecutive numbers, each pair (first word, second word) of total length L ≤ 16 occurs exactly 2^(16 − L) times. There are 1,211 such pairs, all exact. So for a random number the second word is independent of the first, and each word w has probability 2^(−length). This is Terras's theorem that the first E steps of n and n mod 2^E determine each other.

## 4. The circle of a product from the circles of its factors

From [[Two Circles and a Gear]]: the stopping circle of n has its diameter from 0 to z_n = (d − n) + d·i. All circles that n could have pass through 0 and b_n = (−n/2, n/2). The destination d decides which one.

**What multiplies — Proved here (an identity).** b_pq = −(1 + i) · b_p · b_q, as complex numbers. So the pair of common points of a product is generated from those of its prime factors by multiplication.

**What does not — Proved here (two lines), verified.**

> The roads of p and q fix the road of pq exactly when pq is 1 mod 4.

*Proof.* The roads give p mod 2^(e_p) and q mod 2^(e_q), so pq is known mod 2^min(e_p, e_q) and no better. The road of pq is pq mod 2^(e_pq). If pq is 1 mod 4 then e_pq = 2, and every e is at least 2. If pq is 3 mod 4 then one factor is 1 mod 4 and has e = 2, while e_pq ≥ 4. ∎

Checked on all 45,753 pairs of odd primes below 2000 by moving each factor to the next house on its road: the road of the product stays fixed in 22,968 pairs (50.2%), and those are exactly the pairs with pq = 1 mod 4. In that case the answer is trivial, because every number that is 1 mod 4 is on the one road 1 + 4t.

Panel (c) shows a case of the other kind. p = 20231 is on the road 7 + 2⁷·t. The primes 20021, 20029 and 20089 are all 1 mod 4, so they share one road and, after dividing by n, one circle. The three products have classes 6, 8 and 13 and three different circles. [[Roads and Houses]] measured the same thing in bits: the classes of the factors give 0.00 of the 3.45 bits about the class of the product.

**What does generate it — Known (in the repo since September), verified again.** Every odd number is ±5^λ. Read λ as an angle on a dial. Then the angle of n is the sum of the angles of its prime factors (panel (d)), and

> the first e − 2 binary digits of the angle of n, with its sign, fix the road of n, and so its circle. One digit fewer never does.

For all 82,016 odd composites up to 200,000 the angles of the prime factors were added and cut to e − 2 digits, and the road of n came out right every time. With e − 3 digits the road was never fixed. Digits needed: none for the half that is 1 mod 4; for the composites that are 3 mod 4, median 3, 90% at most 19, largest 133.

**A prime's own circle is not enough.** The circle of p shows e_p − 2 digits of the angle of p. For a prime that is 1 mod 4 that is no digit at all: its circle shows only which ring of the dial it is on. Of the 40,994 composites that are 3 mod 4, 39,028 need more digits of some prime factor's angle than that prime's own circle shows.

## 5. Where the other digits are: the circles of the powers — Proved in S9 for one half; verified here for the other

[[The Powers Determine the Prime]] showed that for q that is 3 mod 4 the dropping times of q, q³, q⁵, … read q digit by digit. The dropping time of q^k is the class of its circle. So the circles of the odd powers of q show its angle to any depth.

For q that is 1 mod 4 this fails: every power is on the road 1 + 4t and has the same circle. The mirror image works. Under 3x − 1 the numbers that are 1 mod 4 are the ones with long orbits, and n → −n exchanges the two systems.

| system | numbers | odd powers needed to tell all of them apart below 2¹² |
|---|---|---|
| 3x + 1 | the 1,024 that are 3 mod 4 | 36 (as in S9) |
| 3x − 1 | the 1,023 that are 1 mod 4 | 53 |

So the answer to the second suggestion can be stated exactly.

> **Primitive circles.** For a prime p, take the circles of its odd powers, in the 3x + 1 system if p is 3 mod 4 and in the 3x − 1 system if p is 1 mod 4. They determine the angle of p. The angles of the primes of n add to the angle of n, and that determines the circle of n.

The first step is proved for 3 mod 4 in S9. For 1 mod 4 it follows from the symmetry n → −n and is verified below 2¹². The second and third steps are the addition law and §4.

The cost is real. S9 measured it: a deeper digit of q needs more powers, about one over the share of numbers that have not dropped after that many steps.

## 6. How the two factorisations meet — Interpretation

Start from the primes of n.

1. Add their angles. The first e − 2 digits give the first dropping word. This costs nothing: it is addition.
2. The word lands on d. To get the second word one needs the angle of d, and d = (3^s · n + c) / 2^e contains the + 1. In [[Two Circles and a Gear]] that step was a turn, a change of gear and a magnification by 2^e. The digits that were read are used up, and the gear depends on n.
3. Repeat.

So the multiplicative factorisation hands over the first dynamical factor for free, and each further one costs a change of gear. The independence in §3 says how complete the reset is for a random number: knowing the first word tells nothing about the second.

A constructive proof along these lines would have to carry the angle through infinitely many gear changes. That is the same obstacle as before, seen once more.

## What is new here

- The identity for the common points, b_pq = −(1 + i) · b_p · b_q.
- "The roads of the factors fix the road of the product exactly when the product is 1 mod 4."
- The mirrored form of S9 for numbers that are 1 mod 4, in the 3x − 1 system, and with it the statement on primitive circles.
- The count of 1.38 dropping words per binary digit. It follows from the mean length of a dropping word, which is known.

The prefix code, the unique cutting and the independence are Terras's theorem in other words. The addition of angles is in [[Prime Factorization and Dropping Rate]].

## What this does not do

It does not show that every number has a factorisation into dropping words; that is the conjecture. It does not give a rule that builds the circle of a product from the circles of its factors alone: §4 shows there is none.

## The −1 test

Everything here holds for 3x − 1. The cutting into dropping words works there as well, and for n up to 100,000 the list ends at 1 (33,030 numbers), at 5 (32,104) or at 17 (34,866). The numbers 5 and 17 have no dropping word. So "the orbit factors uniquely into dropping words" is true in both systems wherever the factorisation exists, and nothing in this note can tell whether it always exists.

## Prior art

- Terras 1976 and Everett 1977: the first E steps of n and n mod 2^E determine each other; almost every number has a dropping word. Lagarias 1985. The mean dropping time of about 3.49 steps is a standard figure (from memory).
- In the repo: [[Nested Dropping Sets]] (the backward dictionary), [[Prime Factorization and Dropping Rate]] (angles add), [[Affine Orbit Structure]].
- Prefix codes and Kraft's inequality: standard in coding theory. I did not search for the phrase "prefix code" in the Collatz literature.

## Reproduce

```bash
cd research/orbits-on-spec-z
../../.venv/bin/python scripts/s13_two_factorisations.py     # about 5 seconds
```

## Related

- [[Two Circles and a Gear]] (S12): the stopping circle, its two common points, the gear.
- [[Roads and Houses]] (S10): roads, houses, the dial.
- [[The Powers Determine the Prime]] (S9) and [[The Powers of a Prime]] (S7).
- [[Two Numbers With One Drop]] (S8): what does not determine a number.
- [[00 Index]]
