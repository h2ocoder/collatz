---
tags: [spec-z, prime-powers, frobenius, 2-adic, inverse-problem, open-question-closed]
status: verified
created: 2026-12-11
---

# The Powers Determine the Prime (S9)

**Question.** [[The Powers of a Prime]] showed that the *set* of dropping classes met by p, p³, p⁵, … depends on p only through a = v₂(p + 1). What does the *order* of the classes say about p? (This is also the second half of Q3 in `Primes and the Circuit`.)

**Answer.** Everything. For numbers that are 3 mod 4, the sequence of dropping times of q, q³, q⁵, … determines q. The proof is short. In practice the sequence reads q from its last bit upwards: a few powers fix the low bits, and each further bit costs a little more. The first 430 terms tell apart all 4,194,304 integers that are 3 mod 4 below 2²⁴. For numbers that are 1 mod 4 the sequence is constant (every power drops in 3 steps) and says nothing.

Script: `scripts/s09_powers_determine_the_prime.py`. Numbers: `results/s09_powers_determine_the_prime.json`.

![[results/s09_powers_determine_the_prime.png]]

## 1. The theorem — Proved here

**Theorem.** Let q ≠ q′ be integers that are 3 mod 4. Then for some j ≥ 0 the numbers q^(2j+1) and q′^(2j+1) have different dropping times.

*Proof.* Let m = v₂(q − q′), so m ≥ 2. For odd k, q^k − q′^k = (q − q′)·(an odd number of odd terms), so v₂(q^k − q′^k) = m. Hence the k-th powers agree in their last m bits and differ in the next one: their orbits share the first m parity steps and take different branches at step m + 1.

Let a = v₂(q + 1). If q′ has a different a, the two sequences differ already as sets (S7): the class with exactly min(a, a′) odd steps is met by one and never by the other. So assume both lie in the ball B_a of numbers that start with exactly a odd steps; then m ≥ a + 1.

Take the word u = "a odd steps, one even step, then odd steps", cut to length m. It stays above its start. Let w be u followed by halvings until the drop; w is a dropping word in B_a with as many odd steps as u, say i. The odd powers of q are dense in B_a (S7), so some q^(2j+1) follows w and has exactly i odd steps before its drop. The same power of q′ follows u and then takes the other branch, an odd step. So it has at least i + 1 odd steps before its drop, and a different dropping time. ∎

The proof uses nothing about primes. It also shows where the information sits: bit m of q is read from a power whose orbit is still above its start after m steps.

## 2. How many powers it takes — Verified

Dropping classes are computed exactly from the residue mod 2⁶⁴; a power that has not dropped after 62 Terras steps is given the symbol "late". That can only make two sequences look alike, never different. (Checked against exact dropping of the powers themselves in 2,000 cases.)

**To tell apart every integer that is 3 mod 4 below 2^B:**

| B | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 |
|---|---|---|---|---|---|---|---|---|---|---|
| numbers | 16 | 64 | 256 | 1,024 | 4,096 | 16,384 | 65,536 | 262,144 | 1,048,576 | 4,194,304 |
| odd powers needed | 4 | 10 | 21 | 36 | 73 | 109 | 191 | 232 | 325 | 430 |

For the primes alone the numbers are a little smaller: 36, 83, 197 and 296 powers separate all primes that are 3 mod 4 below 2¹², 2¹⁶, 2²⁰ and 2²⁴ (539,107 primes in the last case).

**To notice one flipped bit.** For 4,000 random q, flip bit m and count the powers until the two sequences differ (middle panel). The median is 2 powers for m = 6, 4 for m = 12, 15 for m = 24, 36 for m = 36 and 114 for m = 50. It follows the reciprocal of the share of numbers that have not dropped after m steps (2.0, 4.5, 14.6, 32.6, 75), as the proof suggests: one needs a power that survives m steps. Above m ≈ 45 the "late" symbol starts to cost information, so the last figures are upper bounds.

**Some numbers are read almost at once.** Because 3³ = 27 takes 59 Terras steps to drop, the second term alone separates 3 from 3 + 2^m for every m from 4 to 50 except m = 43, where the other branch happens to end in the same class and 290 powers are needed. Because 31 itself takes 56 Terras steps, the first term separates 31 from 31 + 2^m for every m from 6 to 50.

## 3. A worked decoding — Verified

A hidden prime, 104723. Its odd powers have dropping times

    6, 8, 6, 13, 6, 8, 6, 13, 6, 8, 6, 11, 6, 8, 6, late, 6, 8, 6, 19, 6, 8, 6, 37, 6, 8, 6, 11, 6, 8, 6, 29, …

Among the 4,194,304 integers that are 3 mod 4 below 2²⁴, the number that agree with this sequence so far is

    1,048,576 after 1 term · 131,072 after 4 · 65,536 after 8 · 758 after 16 · 5 after 24 · 1 after 32.

The survivor is 104723. The sequence has the shape of a ruler: every second term is 6, every fourth is 8, and the new information comes at the terms j = 3, 7, 15, 31, …. That is the 2-adic continuity in the exponent found in September, read in the other direction.

## What this does not do

It gives no way to compute with the sequence other than search. It says nothing for numbers that are 1 mod 4. The count of powers needed as a function of B is measured, not proved; it grows roughly like a power of B in this range.

## The −1 test

For 3x − 1 the same holds with 3 mod 4 and 1 mod 4 exchanged and q − 1 in place of q + 1. Not run. Nothing here bears on the conjecture.

## Prior art

The lemma v₂(q^k − q′^k) = v₂(q − q′) for odd k is the easy case of lifting the exponent. Terras (1976) for words and residues. The periodicity of the sequence in the exponent is in the repo's September note and in `Primes and the Circuit`, whose Q3 asked this question. I did not find the theorem in the repo.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s09_powers_determine_the_prime.py     # half a minute
```

## Related

[[The Powers of a Prime]] · [[Primes as Loops Around 2]] · [[00 Index]] · [[Prime Factorization and Dropping Rate]]
