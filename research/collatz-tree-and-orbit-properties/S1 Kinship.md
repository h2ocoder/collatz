---
tags: [collatz-tree, result, orbit-sets]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# S1: kinship

**Question.** Any two orbits meet and then travel together. Which numbers meet early, and does arithmetic predict it?

**Answer.** Four relations make numbers close in the tree: doubling, the rule 4a + 1, being neighbours, and tripling. All four were known, the last from this project's own work on main. Multiplying by 5, 7, 11 or 13 gives no kinship at the level of one step in a hundred. Below that level there are small differences, clearest for 5 and 11, whose sign depends on how the control is chosen. Sharing the remainder mod 729 does nothing that being near a does not do. Sharing the last ten bits may add a fraction of one level.

What this note adds to the repo: kinship measured as distance in the tree against a control, and the tree order that turns the kinship table into blocks. It also meets, in the tree, a problem with controls that main's comma comb note had already met in step counts.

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
| 3a | 165 | 205 | −49.4 ± 0.5 | 9.0% | Known in the repo (the pair chain of m and 3m, on main); measured here as tree distance |
| 6a | 166 | 206 | −49.7 ± 0.5 | 9.0% | Follows from 3a: 6a steps to 3a |
| 9a | 202 | 215 | −17.6 ± 0.5 | 0.0% | Known in the repo (same note): the kinship fades with each tripling |
| 27a | 219 | 228 | −12.0 ± 0.5 | 0.0% | As for 9a |
| 5a | 209 | 210 | −1.5 ± 0.4 | 0.0% | No kinship at the level of one step in a hundred; small differences below that (see the controls) |
| 7a | 215 | 213 | −0.2 ± 0.4 | 0.0% | As for 5a |
| 11a | 218 | 218 | +1.2 ± 0.4 | 0.0% | As for 5a |
| 13a | 218 | 219 | −1.4 ± 0.4 | 0.0% | As for 5a |
| a + 1024 (same last 10 bits) | 192 | 194 | +0.6 ± 0.4 | 0.0% | No closer than this stranger in this window (see the controls) |
| a + 729 (same remainder mod 729) | 195 | 194 | +1.3 ± 0.4 | 0.0% | As for a + 1024 |

Strangers almost never merge within ten steps (at most 0.01% of pairs in any row).

### Tripling

This is not new to the project. `research/orbits-as-scales/The Fifth as a Pair Chain.md` on main (2026-12-05) follows the pair m, 3m as a chain. It finds that the first merge is for m ≡ 23 mod 32, counts the classes that merge at each later step (1, 2, 4, 7, 11, …), does the same for 9m and 27m, and shows that the share of m taking exactly as many steps as 3m grows with size (51% at 64 bits). `The Consonance Profile.md` beside it treats p·m against q·m in general. An earlier draft of this note called tripling new to the repo. It was not, and a review caught it.

What is added here is the tree-distance measurement in the table above, and the meeting values written out in plain steps:

| If a leaves remainder | then a and 3a both reach | after |
|---|---|---|
| 23 mod 32 | (27a + 19) / 16 | 7 and 6 steps |
| 15 mod 64 | (81a + 65) / 32 | 9 and 8 steps |
| 59 mod 128 | (81a + 85) / 64 | 10 and 9 steps |

> 23 → 70 → 35 → 106 → 53 → 160 → 80 → **40** and 69 → 208 → 104 → 52 → 26 → 13 → **40**

Main's note follows the same pair, 23 and 69, in halved steps (an odd step and its halving counted as one) and has them meet at 20 after five. A halved step goes from 13 straight to 20, so it never sees 40.

Among odd a, these three families are the only ones that meet 3a within ten steps of each: 1/16 + 1/32 + 1/64 = 10.9% of odd numbers (measured: 10.94%; by a mod 32 the shares are 100%, 50% and 25% for remainders 23, 15 and 27, and 0 elsewhere). Even numbers halve first, which brings the figure for all numbers to 9.0%.

Label: the three meeting values are **Proved** (a few lines of algebra each; the script checks every member between 200,000 and 400,000, and `tests/test_tree.py` the first 300 of each). That there are no others within ten steps is **Verified** on the same range. No such family can exist for 5a or 7a: it would need 5 × 3^i × 2^j to equal 3^k × 2^l.

## How much the weak rows depend on the control

The rows for 5a, 11a, 13a, a + 729 and a + 1024 show differences of about one step in 200, some of them three or four standard errors from zero. Before believing them I repeated the test in three windows, with more than one kind of stranger and with a row where nothing can be found. 50,000 numbers per window.

How to read the tables:

- Each cell is a difference in **merge depth**: how many more levels of road the relative shares with a than the stranger does. Positive means the relative is the closer kin.
- The number in brackets is the z-score: the difference divided by its standard error. Beyond about 3 it is unlikely to be chance.
- "All three together" combines the three windows, which are separate samples: the three z-scores are added and divided by √3.
- Merge depth is used because it is the less noisy measure. Tree distance is minus twice the merge depth plus the other number's own depth, and that last part is only noise here: it makes the standard error 1.13 to 1.38 times larger. The distance figures are in the result file.

### The multipliers

**Relative against a stranger within 5% of its size**

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 | All three together |
|---|---|---|---|---|
| 5a | +0.84 (+5.2) | +0.68 (+4.1) | +0.86 (+5.2) | z = +8.3 |
| 7a | −0.21 (−1.3) | −0.09 (−0.6) | −0.02 (−0.1) | z = −1.1 |
| 11a | −0.34 (−2.1) | −0.41 (−2.5) | −0.34 (−2.1) | z = −3.9 |
| 13a | +0.41 (+2.5) | +0.68 (+4.1) | +0.76 (+4.6) | z = +6.5 |
| one stranger against another | −0.03 (−0.2) | −0.03 (−0.2) | +0.16 (+1.0) | |

**Relative against a stranger within 0.1% of its size**

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 | All three together |
|---|---|---|---|---|
| 5a | −0.39 (−2.4) | −0.47 (−2.8) | −0.13 (−0.8) | z = −3.5 |
| 7a | −0.49 (−3.1) | −0.22 (−1.4) | −0.15 (−0.9) | z = −3.1 |
| 11a | +0.37 (+2.4) | +0.22 (+1.4) | +0.46 (+2.9) | z = +3.9 |
| 13a | +0.30 (+1.9) | +0.33 (+2.0) | +0.13 (+0.8) | z = +2.7 |

**The two strangers against each other** (wide minus tight)

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 | All three together |
|---|---|---|---|---|
| 5a | −1.24 (−7.5) | −1.15 (−6.8) | −0.99 (−5.9) | z = −11.7 |
| 7a | −0.28 (−1.7) | −0.13 (−0.8) | −0.13 (−0.8) | z = −1.9 |
| 11a | +0.71 (+4.4) | +0.63 (+3.9) | +0.80 (+5.0) | z = +7.7 |
| 13a | −0.11 (−0.7) | −0.34 (−2.1) | −0.63 (−3.8) | z = −3.8 |

- **The test is honest.** One stranger against another gives nothing beyond 2.5 standard errors in any window, on either measure.
- **5a.** Against the wide stranger it shares more road with a, by 0.68 to 0.86 levels. Against the tight one it shares a little less (z = −3.5 together). The two strangers differ from each other by 0.99 to 1.24 levels, at 5.9 to 7.5 standard errors in every window. So for 5a the answer changes sign with the control, and that is not noise.
- **11a.** The mirror image: less road than the wide stranger (by 0.34 to 0.41), a little more than the tight one (z = +3.9), and the two strangers differ by 0.63 to 0.80 levels (3.9 to 5.0 standard errors).
- **13a.** More road than either stranger: clearly against the wide one (0.41 to 0.76 levels), weakly against the tight one (z = +2.7).
- **7a.** Nothing against the wide stranger (z = −1.1). Against the tight one a little less road, z = −3.1 together. That is thin: it rests on that one combined figure.

One caution on the middle table. Each multiplier keeps one sign across its three windows, but that alone happens by chance one time in four. The last column is the evidence.

None of the differences between a relative and a stranger is large: every one is under one level of merge depth, and at most 1.56 steps of tree distance in about 210. Verdict for multiplying by 5, 7, 11 or 13: **no kinship at the level of one step in a hundred** (Negative). Below that level there is structure for 5, 11 and 13, and it is not explained here.

**Main has met this problem before.** The section "Two numbers an interval apart" of `research/orbits-as-scales/The Comma Comb.md` compares m with p·m through their step counts. Its control replaces p·m by p·m′, with m′ a stand-in from the same narrow window as m. It reports the same three things found here: the answer changes as the stand-in is brought closer (from 0.2% to 0.0003%); a small real dependence remains for 5 and 7; and it is not fully explained ("For 5 I have not found the cause"). It gives one cause. m and p·m share their low binary digits, which decide the first steps of both orbits: over the first 14 halved steps, the numbers of odd steps of m and of p·m are correlated by +0.09, +0.25, −0.06 and +0.11 for p = 5, 7, 11 and 13. The signs for 5, 11 and 13 are the signs in the first table above. For 7 they disagree: it is the strongest there and shows nothing here. I have not tested whether this is the cause of anything here. The strangers here already share the relative's last five bits (through the remainder mod 96), which removes part of that effect.

**A second lead, also on main.** `The Comma Comb.md` and `The Consonance Profile.md` show that the step counts of two numbers are tied to the ratio of their sizes: the difference in halved steps, less the difference in odd steps times log₂3, lies within 0.3256 of log₂ of the ratio. This is proved there given Roosendaal's bound, the conjecture that the stretch never exceeds 1.2532 ([[P2 Orbit Ledgers]]). One consequence is that m and 5m never take the same number of halved steps, nor do m and 7m. A stranger 5% away from 5a has a size ratio to a that is off by up to 0.07 in log₂, a fifth of that allowance, so the step counts open to it are not quite those open to 5a. That would make a wide stranger and a tight one differ. I have not derived the sizes and signs above from it. Both leads are roadmap item S7.

### The offsets

**a + 729 and a + 1024 against the same two strangers**

| Relative | Stranger | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 |
|---|---|---|---|---|
| a + 729 | within 5% | −0.73 (−4.5) | +2.23 (+13.0) | +3.66 (+20.7) |
| a + 1024 | within 5% | −0.24 (−1.5) | +2.54 (+14.7) | +3.81 (+21.3) |
| a + 729 | within 0.1% | −0.14 (−0.9) | −0.54 (−3.0) | +1.16 (+6.4) |
| a + 1024 | within 0.1% | +0.42 (+2.7) | −0.43 (−2.4) | +0.85 (+4.6) |

- **In the two larger windows the relative shares 2.2 to 3.8 more levels of road with a than the wide stranger does**, and a + 729 and a + 1024 gain about the same. There the offset is under a tenth of a percent of a, and the stranger is up to 5% away. That is nearness.
- **In the first window there is no gain**, and a + 729 shares 0.73 levels less road than its wide stranger (4.5 standard errors). I have no explanation for that.
- **The tight stranger controls for nearness only in the first window.** There it is the relative plus or minus 96 or 192, so it lies 537 to 921 away from a against 729 for the relative: the same distance, give or take 192. In the other two windows it lies 39 to 2,649 and 39 to 4,665 away. It is sometimes much nearer than the relative and sometimes much farther, so its mixed signs there say nothing about shared bits or shared remainders. (An earlier draft said the tight stranger was "just as near" throughout. It is not.)

So the first-window stranger was used in every window: the relative plus or minus 96 or 192, **at the same distance from a**. It keeps the remainder mod 96. It shares only the last five or six bits with a where a + 1024 shares ten, and only the remainder mod 3 where a + 729 shares the remainder mod 729. Because the question is a fine one, it was run on two separate samples of 50,000 numbers per window.

| Relative | 100,000 to 200,000 | 1,000,000 to 2,000,000 | 3,000,000 to 4,000,000 | All six together |
|---|---|---|---|---|
| a + 729, first sample | −0.04 (−0.3) | −0.23 (−1.4) | −0.24 (−1.4) | |
| a + 729, second sample | −0.36 (−2.3) | +0.08 (+0.5) | −0.11 (−0.6) | z = −2.2 |
| a + 1024, first sample | +0.24 (+1.5) | +0.53 (+3.2) | +0.54 (+3.0) | |
| a + 1024, second sample | +0.05 (+0.3) | +0.15 (+0.9) | +0.64 (+3.6) | z = +5.1 |

For scale: a and such a stranger share about 22 to 26 levels of road, and a climbs down about 99 to 129 steps before they meet.

- **Sharing the remainder mod 729 adds nothing that shows.** The six cells run from −0.36 to +0.08, z = −2.2 together: no gain, and not enough to call a loss.
- **Sharing the last ten bits may add a fraction of a level.** Against a stranger that already shares five or six bits, all six cells are positive, z = +5.1 together. Their sizes scatter widely, from 0.05 to 0.64 levels (mean 0.36), and only three of the six pass 3 standard errors on their own. A reviewer's separate rerun gave +0.29, +0.34 and +0.14 (z = +2.7; not in the result file). So the sign is supported and the size is not pinned down better than "a fraction of one level". In the first window the tight rows above are a third draw of this same stranger (−0.14 and +0.42), and they fit. Label: **Verified** in sign, small, size uncertain.
- I have no derivation of that sign. Sharing ten bits means the two orbits make the same odd-or-even choices for their first ten halved steps (Terras's theorem). But while two orbits make the same choices they cannot merge, so the theorem by itself predicts nothing here.

## Neighbours

For n from 1,000,000 to 2,000,000:

| Measure | Value |
|---|---|
| n and n + 1 have the same number of steps | 48.9% |
| n and a random number in the range do | 1.2% |
| …when n leaves remainder 4 mod 8 | 100% |
| Neighbours merged within 3 / 8 / 20 / 80 steps | 12.4% / 26.6% / 37.5% / 48.6% |
| Longest run of consecutive numbers with one step count | 36 |

Label: **Known** (Garner 1985; `research/hilbert-trajectories/Coalescence and the Pair Chain.md` on main). The share with equal step counts was 43% in the planning probe on 1,000 to 21,000; it rises slowly with n, as the literature says.

## Limits

- "Negative" here means no difference as large as one step in a hundred. It is not a proof of none, and below that level there are differences that are real and unexplained.
- This note went through three reviews. The first draft called 5a and 7a null on 10,000 unpaired pairs; a paired test on five times the sample found small differences. The second draft read the controls on tree distance alone, called 7a null and singled out 13a; on merge depth the clear cases are 5a and 11a. It also called tripling new to the repo. The third draft contradicted itself about the tight stranger, put the last-ten-bits gain at half a level on the strength of one sample, and offered Terras's theorem as its explanation.
- The steps in the pair chain note on main are halved steps, and these are plain steps. Its five halved steps for 23 and 69 are eight and seven plain steps, ending at 20; the plain orbits already meet one step earlier, at 40.
- Kinship with a number's own divisors was probed in planning and was also null; it was not repeated here.
