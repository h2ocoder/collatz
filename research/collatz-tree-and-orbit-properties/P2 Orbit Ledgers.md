---
tags: [collatz-tree, result, orbit-properties]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# P2: orbit ledgers

**Question.** An orbit has a length, a count of odd steps, a sum, a sum of its odd values, a peak. Which of these are fixed by the others?

**Answer.** Two exact identities tie them together. Once you know n, the number of odd steps and the sum of the odd values, you know the length and the whole sum. (The length part needs the stretch to stay below 2. It has, for every number checked, and by a wide margin: the largest is 1.2531.) So an orbit has fewer independent totals than it seems, and later investigations need only test the free ones.

Script: `scripts/collatz_tree/p2_ledgers.py`. Numbers: `results/p2_ledgers.json`. Functions: `collatz.properties.sum_ledger`, `product_ledger`.

"Odd steps" counts the 3x + 1 steps. "Halvings" counts the divisions by 2. The orbit includes n and the final 1.

## The sum ledger

> sum of the even values = 4 × (sum of the odd values) + 2 × (odd steps) − 6 + 2n

For 27: 81,178 = 4 × 20,262 + 2 × 41 − 6 + 54.

*Why.* Every even value is either n itself, or 3x + 1 for the odd x before it, or half of the even value before it. Add those three cases over the whole orbit and the sums telescope.

Label: **Proved** (elementary). Verified for every n up to 1,000,000.

## The product ledger

> 2^(halvings) = 3^(odd steps) × n × stretch
>
> stretch = the product of (1 + 1/(3x)) over the odd values x > 1 on the orbit

*Why.* Each odd step multiplies by 3 and adds 1, which is the same as multiplying by 3 × (1 + 1/(3x)). Each halving divides by 2. The orbit ends at 1.

Label: **Proved** (elementary; this is the Böhm–Sontacchi orbit formula). Exact in fractions for every n up to 20,000.

**Already in the repo.** The same identity is on main in `research/orbits-as-scales/The Comma Comb.md` (2026-12-05), written with logarithms: halvings − odd steps × log₂3 − log₂n = δ(n), where δ is the log of the stretch. (That note counts an odd step and its halving as one step, so its step count is the number of halvings here.) That note calls δ the detuning, verifies the bound below for every n under 2^28, and draws the consequences for step counts. This note adds the sum ledger and the list of independent totals.

**The stretch is small, and that is prior art.** Over every n up to 1,000,000 the largest stretch is 1.2531, at n = 993. Eric Roosendaal calls the same quantity the *residue* of n and conjectures that 993 holds the record for ever; he has checked it far beyond this range. The Lean work in this repo (SCRUM-103) has the proved cap stretch³ ≤ 2 × (odd steps) + 1, due to Rozier. The cap also holds on all of this data.

Label: **Open** (Roosendaal's strong residue conjecture). Verified here to 10^6.

## What follows

If the stretch is below 2, the product ledger pins the halvings:

> halvings = ⌈ (odd steps) × log₂3 + log₂n ⌉

Label: **Proved given stretch < 2**. Checked in exact integers for n up to 200,000 and in floating point to 1,000,000.

So:

| To rebuild | You need |
|---|---|
| halvings, and so the total number of steps | n and the odd steps |
| the sum of the even values, and so the whole sum | n, the odd steps, the sum of the odd values |

Both rebuilds were run for every n up to 1,000,000 and are exact.

## A short list of independent orbit totals

**n, odd steps, sum of the odd values, peak.** Everything else in the table above follows. Peak and odd sum are close cousins (rank correlation 0.92 between peak/n and odd-sum/n in the top half of the range), so in practice an orbit has about three numbers of its own: where it starts, how many odd steps it takes, and how high it goes.

## A consequence worth knowing

Because halvings = ⌈odd steps × 1.585 + log₂n⌉ and the stretch is below 1.2532, only some step counts are possible for a number of a given size. [[P3 What n Captures]] measures this: in a thin slice of sizes, roughly one step count in nine occurs at all.

## Sources

- Roosendaal, "More on 3x+1 residues": https://ericr.nl/wondrous/residues.html
- Luo, "Iteration steps of 3x+1 problem" (2025): https://arxiv.org/abs/2506.23070
