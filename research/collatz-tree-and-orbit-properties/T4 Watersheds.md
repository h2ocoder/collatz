---
tags: [collatz-tree, result]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# T4: watersheds and the trunk

**Question.** How much of the integers drains through each number? Which branches near the root carry the traffic?

**Answer.** 93.8% of all numbers reach 1 through 5. The rest come through 341 (3.8%) and 85 (2.4%); every other entrance is negligible (the next, 21845, carries 0.05%). The shares hold steady from a hundred thousand to ten million. The order is set by remainders mod 3, and so is the size of the watershed above any number: for an odd number that is not a multiple of 3, its remainder mod 729 explains 78% of the spread of its watershed size, measured on a log scale.

Script: `scripts/collatz_tree/t4_watersheds.py`. Numbers: `results/t4_watersheds.json`.

The **traffic** of a number a is the count of starting numbers up to N whose orbit passes through a. `collatz.tree.traffic(N)` computes it for every a at once.

![[figures/watersheds.png]]

## The trunk

Every orbit finishes by landing on a power of 4 and halving down to 1. The odd number just before that landing is one of 5, 21, 85, 341, 1365, 5461, … (each is 4 times the last plus 1). Call it the orbit's **entrance**.

| Entrance | N = 10^4 | N = 10^5 | N = 10^6 | N = 10^7 | Remainder mod 3 |
|---|---|---|---|---|---|
| 5 | 94.000% | 93.743% | 93.771% | 93.791% | 2 |
| 341 | 3.370% | 3.691% | 3.791% | 3.773% | 2 |
| 85 | 2.350% | 2.472% | 2.374% | 2.376% | 1 |
| 21845 | 0 | 0.041% | 0.046% | 0.047% | 2 |
| 5461 | 0.020% | 0.015% | 0.010% | 0.008% | 1 |
| 21, 1365 | tiny, shrinking | | | | 0 |

**Already in the repo.** Main has the same shares, measured on numbers near 2^27 to 2^28: 93.77%, 3.79%, 2.38%, 0.048% and 0.008% (`research/orbits-as-scales/review/Second Review.md`, checking the section on the endgame in `The Comma Comb.md`). That note also finds that the 6.2% of numbers that never pass through 5 are about 30 halved steps quicker than others of their size. So this table reproduces a known result at smaller N, and the two agree.

Label: **Verified** (measured), and known in the repo. From 10^5 up the share through 5 holds to three figures (93.7% to 93.8%). The shares through 341 and 85 hold to two (3.7% to 3.8%, and 2.4% to 2.5%). At 10^4 all three are a little off: 94.0%, 3.4% and 2.35%.

**Why this order.** Look at what sits above each entrance in the odd tree ([[T1 The Tree and the Odd Tree]]).

- 21 and 1365 are multiples of 3. Nothing odd leads to them. Only their own doublings pass through.
- 341 and 21845 leave remainder 2. The first odd number above 341 is 227, two thirds of its size.
- 85 leaves remainder 1. Its first odd number above is 113, four thirds of its size.

A smaller first number above means the whole watershed starts lower and catches more. That is why 341 beats 85 although it is four times larger.

## The same rule for every number

For odd numbers a between 1,001 and 40,001 that are not multiples of 3, with N = 10^7, take the scaled watershed a × traffic(a) / N and its logarithm. Half the numbers fit the class averages and the other half score them. The table is about the logarithm.

| Known about a | Share of the spread explained (held out) | Shuffled control |
|---|---|---|
| a mod 3 | 10% | 0% |
| a mod 9 | 47% | 0% |
| a mod 27 | 62% | 0% |
| a mod 81 | 70% | 0% |
| a mod 243 | 75% | −2.5% |
| a mod 729 | 78% | −7.4% |

(The control goes slightly negative at the end because few numbers are left in each class.)

**What the 78% is, and is not.**

- It is on a log scale. On the raw scale a few very large watersheds carry most of the spread, and a mod 729 explains much less of it: 19% on average over 40 different splits. In 39 of them it lies between 13% and 25%; in one it falls below zero, which means worse than no prediction at all.
- It leaves out the multiples of 3. They have no odd numbers above them, so their watersheds are tiny. With them left in, a mod 3 alone explains 89% and a mod 729 explains 96%. That is a larger number for a less interesting reason.
- Remainders that should not matter do not: a mod 512, a mod 625 and a mod 343 score −6%, −13% and −7%, like the shuffled control (below zero means worse than knowing nothing).

![[figures/watershed_by_residue.png]]

The median scaled watershed is 6.99 for remainder 2 mod 3 and 3.53 for remainder 1: a factor of two, the same factor as between "first number above is 2a/3" and "first number above is 4a/3".

Label: **Verified**. The mechanism is **Known** ([[T3 Two Trees]], Applegate–Lagarias): the shape of the tree above a depends only on a mod 3^k.

## Against the literature

Krasikov and Lagarias (2003) proved that when a is not a multiple of 3, at least N^0.84 numbers below N pass through a, once N is large enough (how large depends on a). Here a × traffic / N stays of order 1 across the range, which is what the conjectured rate N/a would give. This is a measurement, not a bound.

## Limits

One range of a, one N. The log-6 "gateway" note on another branch reached a related conclusion by a different route; the two have not been compared line by line.
