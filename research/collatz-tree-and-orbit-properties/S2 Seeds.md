---
tags: [collatz-tree, result, orbit-sets]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# S2: seeds

**Question.** Which numbers up to N lie on the orbit of no other number up to N? Those are the **seeds**: the smallest set of starting points whose orbits cover everything up to N.

**Answer.** About 19% of the numbers are seeds: between 18.9% and 19.2% at every N from a thousand to four million, and 0.1900 to four figures from a million up. A sixth of all numbers are seeds for a simple reason (the multiples of 3 in the upper half). The remaining 2.3% are numbers that leave remainder 1 mod 6 and lie in the top quarter. One quantity, the lowest number above n in the tree, explains both this and the pure numbers of OEIS A061641.

Script: `scripts/collatz_tree/s2_seeds.py`. Numbers: `results/s2_seeds.json`. Function: `collatz.tree.seeds`.

## As a data structure

To store every orbit that starts at or below N you need only store the orbits of the seeds. Every other number already lies on one of them. Four fifths of the starting points are redundant.

## One quantity

> L(n) = the smallest number other than n whose orbit passes through n.

It is the lowest point of the tree above n. L(n) ≤ 2n, because 2n always works.

- n is **pure** (on no orbit of a smaller number) exactly when L(n) > n.
- n is a **seed for N** exactly when L(n) > N.

One table of L gives the seeds at every N at once.

If L(n)/n is spread the same way among large numbers as among small ones, the seed density is the average of max(0, 1 − n/L(n)). That "if" is not proved. It holds in the numbers: the average is 0.18999 over the top half of the range and 0.19000 over the quarter below it. Label: **Heuristic**, checked.

## Results

| N | Seeds | Density |
|---|---|---|
| 1,000 | 190 | 0.19000 |
| 10,000 | 1,898 | 0.18980 |
| 100,000 | 19,001 | 0.19001 |
| 1,000,000 | 190,011 | 0.19001 |
| 2,000,000 | 380,019 | 0.19001 |
| 3,000,000 | 569,971 | 0.18999 |
| 4,000,000 | 759,980 | 0.18999 |

The counts from the L table agree with the direct definition at 1,000, 10,000 and 100,000.

The proved lines hold for every N from 3 up. (At N = 2 the number 2 is a seed, because the tree cuts the loop 1 → 4 → 2 and so 1 does not cover it. The script checks every N up to 3,000 and finds no other exception.)

| Claim | Label | Why |
|---|---|---|
| Every seed lies above N/2 | Proved | 2n steps to n |
| Every multiple of 3 above N/2 is a seed | Proved | Only its own doublings lie above it in the tree |
| No number with remainder 2 mod 3 is a seed | Proved | (2n − 1)/3 is smaller and steps to 2n, then n |
| No number with remainder 4 mod 6 is a seed | Proved | (n − 1)/3 steps to n |
| Every other seed has remainder 1 mod 6 and lies above 3N/4 | Proved | (4n − 1)/3 reaches n in three steps, so it must exceed N |
| So in the long run the density is between 1/6 and 5/24 (0.1667 and 0.2083) | Proved | The seeds number between N/6 − 1 and 5N/24 + 2. At a small N the rounding shows: N = 14 has 2 seeds, 0.143 |
| The density is 0.1900 = 1/6 + 0.0233 | Verified | At every N from 10^6 to 4 × 10^6 it lies between 0.18997 and 0.19002. From 10^5 it lies between 0.18989 and 0.19010, from 10^4 between 0.1895 and 0.1906, and from 10^3 between 0.1886 and 0.1919. So four figures hold from a million up |
| 56.0% of the candidates in the top quarter are seeds | Verified | The others have a still lower number above them. Example: remainder 4 mod 9 gives (8n − 5)/9, below n |

All five proved lines were also checked on every seed at N = 4,000,000.

## How far down the tree above n reaches

![[figures/lowest_ancestor.png]]

L(n)/n takes values 2^a/3^b. A third of all numbers have ratio 2 (the multiples of 3). 8.6% have 4/3. These two bars, plus a few rarer values just above 1, are the pure numbers.

| Measure | Value |
|---|---|
| Density of pure numbers, n ≤ 4,000,000 | 0.43234 |
| OEIS A061641 (a(n)/n → about 2.311) | 1 / 2.311 = 0.4327 |
| Seed density recomputed from the ratios | 0.18999 |

Label: **Known** for the pure numbers (Shaw 2006; OEIS A061641). The two-sided version, the seed, and its density are **verified** here; I found no source for them and did not search hard, so no novelty is claimed.

## Open

An exact expression for 0.1900…. It is 1/6 plus a sum over an infinite family of conditions on n mod 3^k, each with a threshold on n/N. The first term is 1/24 × (share of remainder-1-mod-6 numbers with nothing lower than 4n/3 above them); the rest refine it.
