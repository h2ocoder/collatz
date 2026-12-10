---
tags: [collatz-tree, result, orbit-sets]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# S1: kinship

**Question.** Any two orbits meet and then travel together. Which numbers meet early, and does arithmetic predict it?

**Answer.** Three relations make numbers close in the tree: doubling, the rule 4a + 1, and being neighbours. A fourth, weaker one turned up: tripling. Multiplying by 5 or 7, sharing the last ten bits, or sharing the remainder mod 729 does nothing.

Script: `scripts/collatz_tree/s1_kinship.py`. Numbers: `results/s1_kinship.json`. Functions: `collatz.tree.coalescence`, `merge_point`, `kinship`, `tree_distance`, `kinship_table`.

## Three words

- **Merge point** of a and b: the first value both orbits reach.
- **Kinship**: the level of the merge point, which is how many steps of the road to 1 the two share.
- **Tree distance**: steps from a to the merge point plus steps from b to it. It is a true distance (tested: it satisfies the four-point rule of tree metrics).

## The table

![[figures/kinship_table.png]]

Left: numbers in counting order. The table is striped noise. Right: the same numbers sorted so that each branch of the tree stays together. The noise becomes nested blocks, families inside families. The large dark block is the family of 27: the numbers below 256 whose orbits join the long road through 9,232. Two members of it share up to 119 steps.

The lesson for the project: the number line is the wrong order for seeing orbit structure. The tree order is `sorted(numbers, key=lambda n: orbit(n)[::-1])`.

## Does arithmetic predict kinship?

10,000 numbers a between 100,000 and 200,000. For each relation, the tree distance from a to its relative, against the distance from a to a **matched stranger**: a number with the same remainder mod 96 as the relative and within 5% of its size.

| Relative | Median distance | Stranger | Merged within 10 steps | Verdict |
|---|---|---|---|---|
| 2a | 1 | 195 | 100% | Proved: 2a steps to a |
| 4a + 1 (a odd) | 4 | 208 | 100% | Proved: 3(4a + 1) + 1 = 4(3a + 1) |
| a + 1 | 119 | 194 | 30.3% | Known (Garner 1985; the pair chain on main) |
| 3a | 165 | 206 | 9.0% | **Verified, new to the repo** |
| 5a | 210 | 208 | 0% | Negative |
| 7a | 215 | 214 | 0% | Negative |
| a + 1024 (same last 10 bits) | 192 | 194 | 0% | Negative |
| a + 729 (same remainder mod 729) | 197 | 195 | 0% | Negative |

No stranger merged within 10 steps in any row.

### Tripling

About 9% of numbers merge with their triple within ten steps. One family: if a leaves remainder 23 mod 32, then a and 3a both arrive at (27a + 19)/16, after 7 and 6 steps.

> 23 → 70 → 35 → 106 → 53 → 160 → 80 → **40** and 69 → 208 → 104 → 52 → 26 → 13 → **40**

It is the same kind of coincidence as the neighbour rule (8k + 4 and 8k + 5 always merge): two different routes whose arithmetic happens to agree. I did not search the literature for the 3a case beyond the Garner-style neighbour results, so "new to the repo" is all that is claimed.

## Neighbours

For n from 1,000,000 to 2,000,000:

| Measure | Value |
|---|---|
| n and n + 1 have the same number of steps | 48.9% |
| n and a random number in the range do | 1.2% |
| …when n leaves remainder 4 mod 8 | 100% |
| Neighbours merged within 3 / 8 / 20 / 80 steps | 12.2% / 26.2% / 37.2% / 48.3% |
| Longest run of consecutive numbers with one step count | 36 |

Label: **Known**. The share with equal step counts was 43% in the planning probe on 1,000 to 21,000; it rises slowly with n, as the literature says.

## Limits

One window, one sample. "Negative" means no difference from the matched stranger at this sample size (differences under 2 standard errors), not a proof of none. Kinship with a number's own divisors was probed in planning and was also null; it was not repeated here with the matched control.
