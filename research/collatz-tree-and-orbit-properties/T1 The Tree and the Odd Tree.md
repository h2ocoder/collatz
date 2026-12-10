---
tags: [collatz-tree, result]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# T1 and T2: the tree, the odd tree, and the address of a number

**Question.** What does the tree of all orbits look like, level by level, and how do you write down where a number sits in it?

**Answer.** The tree is now a library (`collatz/tree.py`) and four pictures. Its level sizes match the published sequence exactly. Every number has an address in it, and the address rebuilds the number.

Script: `scripts/collatz_tree/t1_tree.py`. Numbers: `results/t1_tree.json`.

## The tree (T1)

Put 1 at the bottom. Above every number n sits 2n, because 2n halves to n. Above n also sits (n − 1)/3, when that is a whole odd number, because 3 times it plus 1 is n. That happens exactly when n leaves remainder 4 on division by 6. The loop 1 → 4 → 2 → 1 is cut at 4, so 1 is the root.

The **level** of a number is its number of steps to reach 1 (its total stopping time).

![[figures/tree_levels.png]]

| Claim | Label | Evidence |
|---|---|---|
| Level sizes are 1, 1, 1, 1, 1, 2, 2, 4, 4, 6, 6, 8, 10, 14, 18, 24, 29, … | Known (OEIS A005186) | Reproduced exactly through level 40 |
| Each level is about 1.2638 times the last | Known as a conjecture (OEIS A176014: (3 + √21)/6 = 1.26376. Merlini and Sala gave the value in 1999; OEIS A005186 has a heuristic argument by D. W. Wilson and a note by M. Sigg) | Ten-level ratio at level 60 is 1.26372. Level 60 holds 823,238 numbers |
| Level d of the tree = the set of numbers with d steps to 1 | Proved (it is the definition, turned around) | Tested against brute force in `tests/test_tree.py` |

![[figures/level_sizes.png]]

![[figures/tree_silhouette.png]]

## The odd tree (T2)

Keep only the odd numbers. One "odd step" takes an odd m to the next odd number: 3m + 1 with all its factors of 2 removed. Turned around, the odd numbers above m are (m·2^k − 1)/3 for every k that gives a whole number.

![[figures/odd_tree.png]]

| Claim | Label | Evidence |
|---|---|---|
| A multiple of 3 has no odd numbers above it | Proved (3m + 1 is never a multiple of 3) | Tested |
| If m leaves remainder 1 mod 3 the allowed k are even; remainder 2, odd | Proved | Tested |
| Each sibling is 4 times the previous one plus 1 | Proved | Tested on all odd numbers below 100,000 |
| About a third of the odd tree's members are multiples of 3 | Verified | 9,928 of the 29,802 odd numbers below 100,000 that are joined to 1 without leaving that bound (0.3331) |

## The address

Walking from n down to 1, write down the number of halvings after each odd step. That list is the repo's existing `alpha_sequence`. Reversed, it is the route from 1 up to n: the **tree address**. `from_address` rebuilds n from it (the Böhm–Sontacchi formula, 1978), and the round trip holds for every n up to 20,000.

A second, shorter name for a number is its **tree signature**: (level, position within the level). `tree_signature(27) = (111, …)`. It sits beside Dropping Genus and Stopping Signature as a third way to index the integers.

## What is new here

Nothing in the counts. The news is that the project has the object: before this ticket no code on any branch built or drew the one-step tree. See [[Inventory]] section 5.

## Next

[[T3 Two Trees]] asks what fixes the shape of the tree above a number. [[V1 Explorer]] lets you walk it.
