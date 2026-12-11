---
tags: [spec-z, prime-powers, frobenius, lifting-the-exponent, chebyshev-bias, orbits]
status: verified
created: 2026-12-11
---

# The Powers of a Prime (S7)

**Question.** Have the powers of the primes been investigated for patterns?

**Answer.** Yes, twice before this thread. Both earlier notes found that the dropping class of p^k repeats in k with a period that is a power of 2, and that prime powers show nothing else. This note finishes that question and asks two more.

1. The pattern in p, p², p³, … has a one-line description. Even powers are in class 3. The odd powers of p fill, evenly, the set of numbers that begin with exactly a = v₂(p + 1) odd steps. So the share of the powers of p in each dropping class is an exact fraction, and it depends on p only through a.
2. Counted the way Riemann counted, p^k with weight 1/k, the primes no longer lag in class 3. The lag found in S4 was the prime squares.
3. Along an orbit, p^j divides one term in p^j for every prime p ≥ 5 and every j, whatever the parity word.

No other pattern was found, and items 1 and 3 say why none should be expected. A prime power has no coordinate of its own at the point 2: it has the k-th power of its prime's.

Script: `scripts/s07_prime_powers.py`. Numbers: `results/s07_prime_powers.json`.

![[results/s07_prime_powers.png]]

## What the repo already had

| Where | What it found |
|---|---|
| [[Prime Factorization and Dropping Rate]], finding 4 and "Special families" (September) | Every even power of an odd prime has dropping time 3. For odd b, whether p^b is in class k depends on b mod 2^(k−2). Sequences for 3^b, 7^b, 11^b. |
| the same note, finding 5 | Whole-orbit statistics of prime powers and of squares match random numbers with the same residues (one statistic for squares at 2.4 standard errors on 511 samples, the rest within 1.1). The total stopping times of p and p² are uncorrelated (r = 0.07, control 0.10). |
| `research/investigate-ternary-llms/Primes and the Circuit.md`, items A, B′, C | Multiples of 25, 49, 121 and 343 below 2²⁰ are spread over the classes like all odd numbers (largest deviation 0.0009). The class sequence of p, p², p³, … is periodic. Its question Q3, to prove the period and tabulate the patterns, was left open. |
| the same note, item F | v₂(n + 1) is the number of odd steps at the start of the orbit of n: "the one prime power the circuit reads". |
| [[Primes as Loops Around 2]] (S4) | The lag of class 3 among the primes comes from the prime squares. |
| [[The December Announcement]] (S5) | The 124 odd steps below 10⁸ with abc quality above 1 are rich in repeated primes, for example 6903125 = 5⁵·47² → 2¹⁸·79. |

## 1. The powers of p are the powers of its Frobenius — Proved here from known lemmas; verified

The dropping class of an odd number n with e halvings is fixed by n mod 2^e. For a prime, p mod 2^e is the Frobenius element of p in the field of 2^e-th roots of unity (S4). The residue of p^k is the k-th power of that element. So the classes of p, p², p³, … are read off the subgroup that p generates in the 2-adic units.

**Lifting the exponent (Known).** For odd p: if k is odd then v₂(p^k + 1) = v₂(p + 1) and v₂(p^k − 1) = v₂(p − 1); if k is even then v₂(p^k − 1) = v₂(p² − 1) + v₂(k) − 1. Checked for the odd primes below 400 and k ≤ 200.

Three cases follow.

- **k even.** p^k ≡ 1 mod 8, so p^k is in class 3. (Already in the repo.)
- **p ≡ 1 mod 4.** Every power is 1 mod 4, so every power is in class 3.
- **p ≡ 3 mod 4, k odd.** Write a = v₂(p + 1), so a ≥ 2. Every odd power has v₂(p^k + 1) = a, so its orbit starts with exactly a odd steps and then an even one. More is true. p² = 1 + 2^(a+1)·u with u odd, and the powers of such a number run through every residue that is 1 mod 2^(a+1), once per period, modulo every power of 2. So the odd powers p·(p²)^j run through every residue of the ball

      B_a = { n : v₂(n + 1) = a } = (2^a − 1) + 2^(a+1)·Z₂

  once per period. Checked modulo 2^m, for ten values of m, for 11 primes that are 3 mod 4; the matching statement for p ≡ 1 mod 4 for 4 primes.

**Statement.** Let p ≡ 3 mod 4 and a = v₂(p + 1). Among the odd exponents k, the share with p^k in a given dropping class equals the share of the ball B_a that lies in that class. It is the same for every prime with the same a. For a class with e halvings the pattern repeats in k with period 2^(e−a), which is the order of p modulo 2^e. The odd powers meet exactly the classes with at least a odd steps, every one of them: the word "a odd steps, one even step, s − a more odd steps, then halvings until the drop" is a dropping word inside B_a for every s ≥ a. The first class met is a single word, a odd steps followed by halvings, with share 2^(a+1−e), e = ⌈a·log₂3⌉.

The shares, from the 81,118 dropping words of odd numbers with at most 15 odd steps:

| a | primes | k = 6 | 8 | 11 | 13 | 16 | 19 | 21 | 24 | beyond class 39 |
|---|---|---|---|---|---|---|---|---|---|---|
| 2 | 3, 11, 19, … (3 mod 8) | 1/2 | 1/4 | 1/16 | 1/16 | 3/128 | 7/512 | 19/1024 | 37/4096 | 0.024 |
| 3 | 7, 23, … (7 mod 16) | · | 1/2 | 1/8 | 1/8 | 3/64 | 7/256 | 19/512 | 37/2048 | 0.049 |
| 4 | 47, 79, … (15 mod 32) | · | · | 1/4 | 1/4 | 3/32 | 7/128 | 19/256 | 37/1024 | 0.098 |
| 5 | 31, 223, … (31 mod 64) | · | · | · | 1/4 | 1/8 | 5/64 | 7/64 | 7/128 | 0.159 |
| 6 | 191, … (63 mod 128) | · | · | · | · | 1/8 | 3/32 | 9/64 | 19/256 | 0.244 |
| 7 | 127, … (127 mod 256) | · | · | · | · | · | 1/16 | 1/8 | 5/64 | 0.341 |

Rows 3 and 4 are twice the row above from their first class on. The reason is that the prefixes 1101 and 1110 (and 11101 and 11110) contain the same numbers of odd and even steps, so they have the same continuations. The doubling stops at a = 5.

**Direct check.** For the 11 primes 3, 11, 19, 7, 23, 47, 79, 31, 223, 191, 127 the script computes the dropping time of p^k itself for every odd k below 2048 (numbers of up to 16,000 bits). For every class whose period divides 1024 the count equals 1024 × the share exactly: 67 counts, no exception. The later classes scatter around the expected count, as they should (powers of 3 in class 24: 9 against 9.25 expected). Even powers, and all powers of 5, 13 and 17, are in class 3 up to k = 200.

Same shares, different order. The dropping times of p, p³, p⁵, …:

    3    6, 96, 6, 8, 6, 19, 6, 8, 6, 13, 6, 8, 6, 11, 6, 8
    11   8, 6, 44, 6, 8, 6, 11, 6, 8, 6, 29, 6, 8, 6, 13, 6
    19   6, 8, 6, 13, 6, 8, 6, 13, 6, 8, 6, 11, 6, 8, 6, 16
    7    11, 8, 16, 8, 19, 8, 21, 8, 11, 8, 13, 8, 13, 8, 29, 8
    31   91, 13, 148, 19, 16, 13, 34, 32, 21, 13, 21, 16, 39, 13, 19, 19

Some consequences.

- The powers of 3 meet every dropping class of odd numbers. Half of the odd powers drop in 6 steps, a quarter in 8.
- 3^k follows the 59-step word of 27 (dropping time 96) exactly when k ≡ 3 mod 2⁵⁷. Checked by modular exponentiation: 3^(3+2⁵⁷) ≡ 27 mod 2⁵⁹ and 3^(3+2⁵⁶) is not.
- No odd power of 127 drops in fewer than 19 steps, and one in 16 drops in exactly 19.

**The field-theory reading (Known).** The set of all powers of p, closed up 2-adically, is (1 + 2^(a+1)·Z₂) ∪ B_a when p ≡ 3 mod 4, and 1 + 2^b·Z₂ with b = v₂(p − 1) when p ≡ 1 mod 4. This is the decomposition group of p in the tower of 2-power roots of unity. Its index, 2^(a−1) or 2^(b−1), is the number of primes into which p finally splits in the tower. So the number a that the Collatz map reads off p, the length of the first run of odd steps, is also the number that says how far p splits before it stays whole.

This answers Q3 of `Primes and the Circuit`. The period is the order of p mod 2^e. The patterns are organised by a rather than by p mod 32. The inverse question asked there, what the sequence of classes says about p, is **not done**; the set of classes met determines a and nothing more.

## 2. Riemann's count — Known; verified to 10⁹

Riemann counted prime powers: Π(x) adds 1/k for every p^k ≤ x. That is the count the logarithm of an Euler product makes, log L(s, χ) = Σ_p Σ_k χ(p^k)/(k·p^(ks)), in which χ(p^k) is the character at the k-th power of the Frobenius. The explicit formula is exact for this count, so under the hypotheses of S4 it has mean zero in every residue class. The count of primes differs from it by half the number of prime squares, and less for higher powers. All squares are 1 mod 8.

There are 3,661 odd prime powers with k ≥ 2 below 10⁹, of which 3,400 are squares. Units as in S4: excess over the fair share, times log x/√x, averaged over 61 values of x from 10⁶ to 10⁹.

| residue mod 8 | primes, limit | primes, observed | with powers, observed | behind at (of 61): primes → with powers |
|---|---|---|---|---|
| 1 | −3/4 | −0.871 | −0.007 | 61 → 26 |
| 3 | +1/4 | +0.278 | −0.008 | 3 → 31 |
| 5 | +1/4 | +0.300 | +0.012 | 4 → 27 |
| 7 | +1/4 | +0.293 | +0.003 | 2 → 33 |

The observed prime means are further out than the limits because the prime squares below 10⁹ are still about 14% more numerous than their limiting formula says.

For the dropping classes:

| class k | 3 | 6 | 8 | 11 | 13 | 16 | 19 | 21 | 24 | 26 |
|---|---|---|---|---|---|---|---|---|---|---|
| primes | −0.571 | +0.125 | +0.253 | −0.207 | +0.219 | +0.026 | −0.085 | −0.324 | −0.151 | −0.194 |
| with powers | +0.005 | −0.019 | +0.111 | −0.260 | +0.155 | −0.001 | −0.101 | −0.348 | −0.164 | −0.212 |

Class 3 is behind at all 61 values of x when primes are counted, and at 27 of 61 when their powers are counted. For class 8 and beyond the correction is 0.14 or less, smaller than the class's own wander over three decades of x, so the data cannot show it there. What the data do show is the race mod 8 and class 3.

The size of the shift is arithmetic: it is the count of prime squares. What is tested is that the remainder is centred on zero, and for the four residues mod 8 it is, to within 0.012.

## 3. Orders of vanishing along orbits — Proved for full periods; verified on long orbits

S1 found that an orbit is divisible by p at one term in p. The same holds to every order.

For p ≥ 5 both branches, x → x/2 and x → (3x+1)/2, are one-to-one on the residues mod p^j. Take the numbers n that follow a given word w of e steps: n = r_w + 2^e·t. Then T^e(n) = T^e(r_w) + 3^s·t, which runs once through all residues mod p^j as t does. So among p^j consecutive members of the residue class of the word, exactly one has p^j dividing its e-th term, and this is so for every word. Checked exhaustively for e = 10 and p^j = 5, 25, 125, 49, 343, 121, 169: each of the 1,024 words has exactly one.

At the point 3 the opposite holds. T^e(n) mod 3^s is fixed by the word (the coordinate d_w of [[Three Points]]), and no term after an odd step is divisible by 3. Checked for the same 1,024 words.

On the 240 long orbits of S1 (1,440,000 terms; standard errors from the scatter between orbits):

| | p divides | p² divides | p³ divides |
|---|---|---|---|
| p = 5 | 288,616 (288,000) | 58,118 (57,600) | 11,582 (11,520) |
| p = 7 | 207,033 (205,714) | 30,090 (29,388) | 4,265 (4,198) |
| p = 11 | 130,382 (130,909) | 11,511 (11,901) | 1,117 (1,082) |
| p = 13 | 110,948 (110,769) | 8,724 (8,521) | 617 (655) |

Counts, with the expected number steps/p^j in brackets. The largest deviation is 2.2 standard errors. Three of the twelve are near 2 (7, 49 and 121); the counts for 7 and 49 are not independent. I read this as noise. The exact statement above is for full periods of starting values, and a time average along single orbits is a different thing that it does not prove.

At the point 2, for comparison, the share of odd terms x with v₂(3x + 1) = j is 2^(−j): the ratio to 2^(−j) is between 0.984 and 1.003 for j = 1 to 8 over 719,854 odd terms. (Known.)

## What this does not do

It finds no new pattern in prime powers. The whole-orbit comparison of September (finding 5 above) was not rerun. How often an orbit passes through a perfect power was not counted. Section 2 leans on the generalised Riemann hypothesis for its prediction and on 10⁹ for its data.

## The −1 test

Everything here passes to 3x − 1 with p + 1 and p − 1 exchanged: for 3x − 1 the first run of odd steps has length v₂(n − 1), and the lifting lemma gives v₂(p^k − 1) = v₂(p − 1) for odd k. Section 2 does not mention the map at all. So none of this bears on the conjecture.

## Prior art

Lifting the exponent is classical (the 2-adic case is the structure of Z₂^× = {±1} × (1 + 4Z₂)); cited from memory. Splitting of primes in cyclotomic fields is classical. Riemann (1859) for Π(x); Rubinstein and Sarnak (1994) for the bias. Terras (1976) for the residue class of a word. In the repo: the two notes in the table above, which had the periodicity and the even powers. I did not find in the repo the ball B_a, the exact shares, their dependence on a alone, or the list of classes met.

## Corrections to earlier notes

`Primes and the Circuit`, item C, prints the sequences "3 → 6, 21, 6, 8, …" and "11 → 8, 6, 21, 6, …". Each has one wrong entry: 3³ = 27 has dropping time 96 and 11⁵ = 161051 has 44 (the repo's own `collatz.dropping.dropping_time` agrees). The other printed entries match this run. I have not edited that note.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s07_prime_powers.py     # a quarter of a minute
```

## Related

[[Primes as Loops Around 2]] · [[The Shape and Its Points]] · [[Three Points]] · [[00 Index]] · [[Prime Factorization and Dropping Rate]] · [[Prime Dropping Residues]]
