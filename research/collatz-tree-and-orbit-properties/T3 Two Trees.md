---
tags: [collatz-tree, result]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# T3: two trees

**Question.** The dropping classes come from reading a number's last bits. Is there a matching rule for the tree above a number?

**Answer.** Yes, and it is the mirror image. The last k bits of n fix the k steps below it. The remainder of n on division by 3^k fixes the k levels of branches above it. Powers of 2 look down, powers of 3 look up.

Script: `scripts/collatz_tree/t3_two_trees.py`. Numbers: `results/t3_two_trees.json`.

![[figures/two_trees.png]]

Both statements use the halved map: n/2 if n is even, (3n + 1)/2 if n is odd.

## Results

| Claim | Label | Evidence |
|---|---|---|
| n mod 2^k fixes the first k up-or-down moves, and each of the 2^k patterns belongs to exactly one remainder | Known (Terras 1976) | Verified for k = 1 to 14 |
| a mod 3^k fixes the pattern of branches in the k levels above a | Known (Applegate–Lagarias 1995) | Verified for k = 1 to 8 on three full periods; one period for k = 9, 10 |
| One power fewer is not enough in either direction | Verified | k = 6 forward, k = 4 backward |
| The average number of branches k levels up is exactly (4/3)^k | Known (same paper) | Exact in fractions for k = 1 to 10 |
| For the unhalved map the modulus is 2 · 3^⌈k/2⌉ | Verified, follows from the line above | k = 1 to 10 |

The number of different branch patterns that occur, for k = 1 to 10:

**2, 4, 7, 12, 20, 34, 60, 108, 197, 363**

The fewest branches is always 1 (a multiple of 3: only its doublings). The most is 2, 3, 5, 7, 10, 14, 20, 26, 36, 48.

## Why this matters for the project

The stopping classes of Paper 2 are the forward half of this picture: classes of n mod 2^k. The backward half says that the size of the crowd arriving at a number is a property of its remainders mod 3, 9, 27, … [[T4 Watersheds]] measures exactly that and finds it.

It also explains a result that keeps recurring in this repo: properties read forward along an orbit are blind to n mod 3^k, and properties of the tree above n are blind to n mod 2^k. They are independent by the Chinese remainder theorem. [[P3 What n Captures]] shows the forward half of that blindness as a row of zeros.

## Open

The pattern counts 2, 4, 7, 12, 20, 34, 60, 108, 197, 363 are not identified. That is roadmap item T6.
