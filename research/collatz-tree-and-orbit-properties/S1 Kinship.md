---
tags: [collatz-tree, result, orbit-sets]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# S1: kinship

**Question.** Any two orbits meet and then travel together. Which numbers meet early, and does arithmetic predict it?

**Answer.** Four relations make numbers close in the tree: doubling, the rule 4a + 1, being neighbours, and tripling. Tripling was not in the repo before; 6a, 9a and 27a inherit it. Multiplying by 5, 7, 11 or 13 does not, at the level of one step in a hundred. Below that level the picture is unsettled: small differences appear, and most of them change sign when the control changes. Sharing the last ten bits or the remainder mod 729 does nothing that being near a does not already do.

Scripts: `scripts/collatz_tree/s1_kinship.py`, `s1_controls.py`. Numbers: `results/s1_kinship.json`, `results/s1_controls.json`. Functions: `collatz.tree.coalescence`, `merge_point`, `kinship`, `tree_distance`, `kinship_table`.

## Three words

- **Merge point** of a and b: the first value both orbits reach.
- **Kinship**: the level of the merge point, which is how many steps of the road to 1 the two share.
- **Tree distance**: steps from a to the merge point plus steps from b to it. It is a true distance (tested: it satisfies the four-point rule of tree metrics).

## The table

![[figures/kinship_table.png]]

Left: numbers in counting order. The table is striped noise. Right: the same numbers sorted so that each branch of the tree stays together. The noise becomes nested blocks, families inside families. The large dark block is the family of 27: the numbers below 256 whose orbits join the long road through 9,232. Two members of it share up to 119 steps.

The lesson for the project: the number line is the wrong order for seeing orbit structure. The tree order is `sorted(numbers, key=lambda n: orbit(n)[::-1])`.

## Does arithmetic predict kinship?

50,000 numbers a between 100,000 and 200,000. For each relation, the tree distance from a to its relative, against the distance from a to a **matched stranger**: a number with the same remainder mod 96 as the relative and within 5% of its size. The test is paired: the same a sits in both pairs, so its own depth cancels.

| Relative | Median distance | Stranger | Mean difference in steps | Merged within 10 steps | Verdict |
|---|---|---|---|---|---|
| 2a | 1 | 195 | −198.6 ± 0.3 | 100.0% | Proved: 2a steps to a |
| 4a + 1 (a odd) | 4 | 207 | −208.6 ± 0.5 | 100.0% | Proved: 3(4a + 1) + 1 = 4(3a + 1) |
| a + 1 | 120 | 194 | −75.9 ± 0.5 | 30.1% | Known (Garner 1985; the pair chain on main) |
| 3a | 165 | 205 | −49.4 ± 0.5 | 9.0% | **Verified, new to the repo**; three exact families proved |
| 6a | 166 | 206 | −49.7 ± 0.5 | 9.0% | Follows from 3a: 6a steps to 3a |
| 9a | 202 | 215 | −17.6 ± 0.5 | 0.0% | Verified: closer, but no longer within ten steps |
| 27a | 219 | 228 | −12.0 ± 0.5 | 0.0% | Verified: closer still, and fading |
| 5a | 209 | 210 | −1.5 ± 0.4 | 0.0% | Depends on the control (below) |
| 7a | 215 | 213 | −0.2 ± 0.4 | 0.0% | Negative |
| 11a | 218 | 218 | +1.2 ± 0.4 | 0.0% | Depends on the control |
| 13a | 218 | 219 | −1.4 ± 0.4 | 0.0% | About one step closer; small and not settled (below) |
| a + 1024 (same last 10 bits) | 192 | 194 | +0.6 ± 0.4 | 0.0% | Nothing beyond being near a (below) |
| a + 729 (same remainder mod 729) | 195 | 194 | +1.3 ± 0.4 | 0.0% | Nothing beyond being near a |

No stranger merged within 10 steps in any row (largest share: 0.01%).

### Tripling

9.0% of numbers merge with their triple within ten steps. For odd a it happens in exactly three families, and in each the two orbits arrive at the same value by different routes:

| If a leaves remainder | then a and 3a both reach | after |
|---|---|---|
| 23 mod 32 | (27a + 19) / 16 | 7 and 6 steps |
| 15 mod 64 | (81a + 65) / 32 | 9 and 8 steps |
| 59 mod 128 | (81a + 85) / 64 | 10 and 9 steps |

> 23 → 70 → 35 → 106 → 53 → 160 → 80 → **40** and 69 → 208 → 104 → 52 → 26 → 13 → **40**

That is 1/16 + 1/32 + 1/64 = 10.9% of odd numbers (measured: 10.94%; by a mod 32 the shares are 100%, 50% and 25% for remainders 23, 15 and 27, and 0 elsewhere). Even numbers halve first, which brings the figure for all numbers to 9%.

Label: **Proved** for the three families (each is a few lines of algebra; the script checks every member between 200,000 and 400,000, and `tests/test_tree.py` the first 300 of each). That there are no others within ten steps is **verified** on the same range. It is the same kind of coincidence as the neighbour rule (8k + 4 and 8k + 5 always merge): two routes whose arithmetic happens to agree. No such family can exist for 5a or 7a: it would need 5 × 3^i × 2^j to equal 3^k × 2^l. I did not search the literature for the 3a case beyond the Garner-style neighbour results, so "new to the repo" is all that is claimed.

## How much the weak rows depend on the control

The rows for 5a, 11a, 13a, a + 729 and a + 1024 show differences of about one step in 200, some of them three or four standard errors from zero. Before believing them I repeated the test in three windows, with two kinds of stranger and with a row where nothing can be found. 50,000 numbers per window. Each cell is the mean difference in tree distance, relative minus stranger, with its z-score in brackets. Negative means the relative is closer.

**Stranger within 5% of the relative's size**

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 |
|---|---|---|---|
| 5a | −1.3 (−3.4) | −1.3 (−3.1) | −1.1 (−2.5) |
| 7a | +0.2 (+0.5) | 0.0 (0.0) | +0.1 (+0.2) |
| 11a | +0.8 (+1.9) | +1.0 (+2.4) | +0.3 (+0.7) |
| 13a | −0.9 (−2.1) | −1.4 (−3.2) | −0.5 (−1.2) |
| a + 729 | +1.9 (+5.1) | −4.6 (−11.2) | −7.5 (−17.4) |
| a + 1024 | +0.1 (+0.2) | −4.5 (−11.0) | −7.5 (−17.6) |
| one stranger against another | −0.1 (−0.3) | −0.3 (−0.6) | −0.8 (−2.0) |

**Stranger within 0.1% of the relative's size**

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 |
|---|---|---|---|
| 5a | +0.2 (+0.6) | +1.6 (+3.7) | +0.6 (+1.4) |
| 7a | +0.4 (+1.1) | +0.4 (+1.0) | +0.1 (+0.3) |
| 11a | −0.8 (−2.1) | +0.4 (+1.0) | −1.5 (−3.6) |
| 13a | −0.7 (−1.6) | −0.7 (−1.6) | +0.2 (+0.4) |
| a + 729 | +0.3 (+0.8) | +1.7 (+4.0) | −2.2 (−5.1) |
| a + 1024 | −0.4 (−1.2) | +1.8 (+4.2) | −1.2 (−2.8) |

What this shows:

- **The test is honest.** One stranger against another gives differences within two standard errors of zero in all three windows.
- **7a shows nothing**, in any window, against either stranger.
- **5a depends on the control.** It is about 1.2 steps closer than a wide stranger in all three windows, and 0.2 to 1.6 steps farther than a tight one. An effect of multiplying by 5 would not care how the stranger was chosen.
- **11a has no steady sign.** Slightly farther than a wide stranger, and anywhere from 1.5 closer to 0.4 farther than a tight one.
- **13a is the most consistent.** It is closer in five of the six cells, by half a step to a step and a half. Each cell alone is between one and three standard errors. I have no explanation and do not claim an effect; it is the one row worth a larger test.
- **a + 729 and a + 1024 behave alike** against the wide stranger, and the effect grows with a: at a near 3.5 million each is 7.5 steps closer. That is nearness. The two numbers differ from a by a few hundredths of a percent, and close neighbours tend to merge sooner. Against the tight stranger, which is just as near, the signs are mixed. So neither the shared bits nor the shared remainder is shown to matter. (One cell does not fit: near 150,000, a + 729 is two steps *farther* than the wide stranger.)

Verdict for multiplying by 5, 7, 11 or 13: **Negative at the level of one step in a hundred.** Below that, unsettled.

The useful lesson is about controls. At this precision the result changes with how tightly the stranger is matched in size, so the tree distance between two numbers seems to depend on the exact ratio of their sizes. I do not know why. One candidate is the size effect of [[P3 What n Captures]]: two orbits that share a tail have step counts tied to the ratio of their sizes through the product ledger. That is a guess, not a result, and it is a wave 2 question.

## Neighbours

For n from 1,000,000 to 2,000,000:

| Measure | Value |
|---|---|
| n and n + 1 have the same number of steps | 48.9% |
| n and a random number in the range do | 1.2% |
| …when n leaves remainder 4 mod 8 | 100% |
| Neighbours merged within 3 / 8 / 20 / 80 steps | 12.4% / 26.6% / 37.5% / 48.6% |
| Longest run of consecutive numbers with one step count | 36 |

Label: **Known**. The share with equal step counts was 43% in the planning probe on 1,000 to 21,000; it rises slowly with n, as the literature says.

## Limits

- "Negative" here means no difference as large as one step in a hundred. It is not a proof of none, and the 13a row is not settled.
- The first draft of this note called 5a and 7a null on 10,000 unpaired pairs. An independent review with a paired test and five times the sample found small differences for 5a, 11a and 13a. The controls section is the follow-up.
- Kinship with a number's own divisors was probed in planning and was also null; it was not repeated here.
