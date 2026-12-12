---
tags: [spec-z, 3-adic, dropping-destination, collisions, negative-cycles, open-question-closed]
status: verified
created: 2026-12-11
---

# Two Numbers With One Drop (S8)

**Question.** [[Three Points]] proved that for up to 15 odd steps no two dropping words of a class land on the same residue mod 3^s, and left the rest open. Does a dropping class stay one-to-one in the tree at 3?

**Answer.** No. It stays one-to-one up to 21 odd steps and fails at 22, which is dropping time 57. Every class from there on has collisions. In plain numbers, a collision is two different integers with the same dropping time and the same dropping destination. The smallest such integers are

    311291 and 311295:  both first drop after 109 steps, to 230812.

In the first class that has any, the smallest are 5348744187 and 5348744191: both drop after 57 steps, to 4885056415. The two numbers of a pair are 4 apart, and their orbits meet before either has dropped. Collisions turn up about as often as chance predicts.

Script: `scripts/s08_collisions_at_3.py`. Numbers: `results/s08_collisions_at_3.json`.

![[results/s08_collisions_at_3.png]]

## 1. A collision is two integers with one drop — Proved

A dropping word w with s odd steps at Terras positions k₀ < k₁ < … has the map

    T_w(x) = (3^s·x + c_w)/2^e = (3^s/2^e)·(x + Θ_w),     c_w = Σ 3^(s−1−i)·2^(k_i),   Θ_w = c_w/3^s.

Two words of one class land on the same residue mod 3^s exactly when c_w ≡ c_w′ mod 3^s, that is, when δ = Θ_w − Θ_w′ is a whole number other than 0. Then T_w(x) = T_w′(x + δ) for every x. If the integer n follows w, the left side is an integer, so the right side is, and an affine map of a word takes an integer value only on the numbers that follow that word. So n + δ follows w′, has the same number of steps to its first drop, and drops to the same place. The converse is the same computation backwards. Hence:

**Two words of a class collide at 3 if and only if two different integers have the same dropping time and the same dropping destination.** Their difference is Θ_w − Θ_w′, which the lemma of S2 shows is a multiple of 4.

In the plot of the 2023 paper ([[The Two Papers Seen From Three Points]]) a collision is two stopping points at the same height, δ apart.

## 2. No collision up to 20 odd steps — Proved

Θ is smallest when all odd steps come first, where it is 1 − (2/3)^s. It is largest when every odd step comes as late as the walk allows, at position ⌊i·log₂3⌋ for the i-th. Both are exact rationals.

| odd steps s | 15 | 20 | 21 | 22 | 30 | 36 | 37 |
|---|---|---|---|---|---|---|---|
| dropping time | 39 | 52 | 55 | 57 | 78 | 94 | 96 |
| largest Θ − smallest Θ | 2.794 | 3.959 | 4.164 | 4.438 | 6.312 | 7.737 | 8.057 |

A collision needs a difference of at least 4, so none exists for s ≤ 20. The bound in S2 (3.89 at s = 15) was cruder than this and stopped five classes too early. The difference stays below 8 up to s = 36, so through dropping time 94 the two numbers of a pair are exactly 4 apart.

## 3. The search — Verified, exhaustive in the stated range

For s ≥ 21 the script lists every word with Θ ≥ smallest + 4, depth first, cutting a branch when even its best completion falls short. From each it subtracts 4·3^s from c and tries to read the result back as a word: the position of each odd step is the power of 2 dividing what is left.

| s | dropping time | words in the class | words with Θ high enough | colliding pairs |
|---|---|---|---|---|
| 21 | 55 | 13,472,296 | 12 | 0 |
| 22 | 57 | 39,993,895 | 362 | 5 |
| 23 | 60 | 87,986,917 | 1,993 | 20 |
| 24 | 63 | 257,978,502 | 21,001 | 267 |
| 25 | 65 | 820,236,724 | 259,255 | 2,523 |
| 26 | 68 | 1,899,474,678 | 1,042,059 | 6,623 |
| 27 | 70 | 5,723,030,586 | 6,737,183 | 36,260 |
| 28 | 73 | 12,809,477,536 | 20,041,915 | 79,799 |
| 29 | 75 | 38,036,848,410 | 96,312,211 | 331,001 |
| 30 | 78 | 84,141,805,077 | 247,194,065 | 686,564 |

So the lemma of S2 holds for s ≤ 21 and is false from s = 22.

**Every class from 22 on has a collision (Proved).** The two orbits of a pair meet while both are still above their starts (after 34 Terras steps for the five pairs of class 57, where the walk stands at 3²²/2³⁴ = 1.83). From there they are one orbit. Append any number of odd steps and then halvings to both words: both remain dropping words, of a higher class, with the same destination.

Even at s = 30 only 16 words in a million take part. The share grows with s.

## 4. The pairs as integers — Verified by direct iteration

The five pairs of class 57 (22 odd steps, 35 halvings):

| n | n + 4 | both drop to |
|---|---|---|
| 5348744187 | 5348744191 | 4885056415 |
| 7435082747 | 7435082751 | 6790528279 |
| 11843133435 | 11843133439 | 10816440814 |
| 15231450875 | 15231450879 | 13911021757 |
| 32437795835 | 32437795839 | 29625732127 |

Checked by iterating the map on these numbers and on the same residues plus 2³⁵ and 5·2³⁵. The repo's own `dropping_time` and `dropping_destination` agree.

**An independent scan.** Every n ≡ 3 mod 4 below 2³³ was iterated to its first drop. 75,958,974 of them have at least 22 odd steps. Sorting those by time and destination gives 660 pairs. The scan finds the two class-57 pairs that lie below 2³³ and no other pair in that class, as the word search says it should. All 660 pairs are 4 apart, with the smaller number 11 mod 16. Their dropping times run from 57 to 339.

Since no class with fewer than 22 odd steps has a collision, the list is complete: **311291 and 311295 are the two smallest integers with the same dropping time and the same destination.** They take 109 steps (42 odd, 67 halvings), land on 230812, and their orbits meet after 56 Terras steps. In binary 311295 is 1001011111111111111, that is 19·2¹⁴ − 1.

## 5. Why 4, and why about as often as chance — Proved (the identity), verified (the rate)

4 is (−1) − (−5). The 3x+1 map has cycles on the negative integers: −1 is a fixed point with parity pattern 1, 1, 1, …, and −5 → −7 → −10 is a cycle with pattern 1, 1, 0. A number n agrees with −5 in its last a bits exactly when n + 4 agrees with −1 in its last a bits. In all 660 pairs the smaller number agrees with −5 in at least its last 5 bits (14 bits for 311291), so it starts by following the cycle of −5, while its partner starts with a run of odd steps.

This is also where the two ends of the range of Θ come from. If a word follows the orbit of −g for its first t steps, taking σ odd steps, then

    Θ_w = g + (2^t/3^σ)·(Θ_rest − g′),     g′ = −T^t(−g).

For −1 the factor is (2/3)^t, so a word that begins with a long run of odd steps has Θ close to 1, the minimum. For −5 the factor is (8/9)^(t/3): the pattern 1, 1, 0 stays just above the boundary, which is what the words of largest Θ do, and it pulls Θ towards 5. The five pairs of class 57 have one member near Θ = 1.2 and one near 5.2 (middle panel).

**The rate.** Treat the constants c of a class as scattered at random among the numbers in their residue class mod 4, with the measured distribution of Θ. That predicts 0.07, 0.44 and 4.7 pairs for s = 22, 23, 24. The search found 5, 20 and 267. The estimate forgets the tie between the two numbers: if n agrees with −5 to exactly a bits, then n + 4 agrees with −1 to exactly a bits, and the constants of such words fill one residue class mod 2^(a+1), not mod 4. With that put in, the prediction is 4.0, 20.5 and 161. So collisions are neither forced nor suppressed.

## What this corrects

- [[Three Points]] §3: "one-to-one in both trees" holds for s ≤ 21, not beyond. The class is always one-to-one in the tree at 2. In the tree at 3 it is at most two-to-one up to s = 36.
- The word is still determined by its three coordinates together: c_w itself determines w, and c_w is known from its residue mod 3^s once Θ is known to within 4.
- [[The Two Papers Seen From Three Points]] §1: two lines of one class can have x-intercepts a whole number apart, from class 57 on.

## What this does not do

It says nothing about whether every number drops. The search stops at s = 30 and the scan at 2³³. Differences of 8 and more become possible at s = 37 and were not searched. The third negative cycle, through −17, would play the same part for Θ near 17; that needs about 70 odd steps and was not looked at.

## The −1 test

The same pairs of words collide for 3x − 1, on the numbers −n mod 2^e. Checked: for each of the five pairs the mirror numbers (for example 97730470913 and 97730470917) have the same dropping time and destination under 3x − 1. So this is a fact about the affine maps and does not bear on the conjecture.

## Prior art

Terras (1976) for one residue class and one affine map per word. That orbits of nearby numbers coalesce is classical (for example 8k + 4 and 8k + 5 meet after three steps). The negative cycles −1, −5, −17 are classical. I did not find the statement "two integers with the same stopping time and the same first value below the start" or the pair 311291, 311295 in the repo.

**Literature check (a second agent, 11 December).** Not found in print, neither an example nor a statement that none exists. Searched in full text: Lagarias's two annotated bibliographies (arXiv math/0309224, math/0608208; the entries for Terras, Everett and Garner) and Winkler's two papers on stopping-time residue classes (arXiv 1504.00212, 1709.03385), which treat the classes mod 2^e and say nothing about the value reached. Not accessible from this session, so not checked: the originals of Terras and Everett, Lagarias 1985, Wirsching's book, Roosendaal's tables, OEIS. Closest known results: Garner (1985, via Lagarias) on consecutive integers whose orbits coalesce after equal times; and "balanced coalescence" (same number of steps and of odd steps, without the first-drop condition), stated to hold almost surely for every fixed shift in Petojević and Tamura, arXiv 2611.39424 (introduction read only). The agent re-derived the class-57 pair 5348744187, 5348744191 on its own by direct iteration. So the result may be new, but an absence in the sources that could be read is weak evidence.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s08_collisions_at_3.py     # about a minute, 3 GB of memory
```

## Related

[[Three Points]] · [[The Two Papers Seen From Three Points]] · [[00 Index]] · [[Dropping Destination]] · [[Affine Orbit Structure]]
