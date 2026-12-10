---
tags: [collatz-tree, result, orbit-properties]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# P3: what n captures

**Question.** For each property of an orbit, how much does each simple description of n tell you?

**Answer.** Three things about n matter, and each matters for a different part of the orbit. Its last bits fix the start of the orbit. Its size fixes which step counts are possible. Nothing else tested carries anything: not primality, not the number of divisors, not σ, φ, μ, the radical or the largest prime factor, not the remainder mod 3, 9, …, 243.

Script: `scripts/collatz_tree/p3_capture.py`. Numbers: `results/p3_capture.json`. Window: the 1,048,576 numbers from 2^20 to 2^21 − 1.

## How it is measured

The orbit is a function of n, so n always "contains" it. The useful question is how much uncertainty about an orbit property disappears when you are told **one simple fact** about n. That is the mutual information, as a percentage of the property's entropy, minus the same number after shuffling the property (the control). 0 means no more than the shuffled control.

- **Panel A:** every number, one fact at a time.
- **Panel B:** odd numbers only, and only what the fact adds once n mod 96 is known. (n mod 96 is the last five bits and the remainder mod 3.)

![[figures/capture_matrix.png]]

## Reading the matrix

**1. The last bits fix the start of the orbit.** Twelve bits remove 99% of the uncertainty about the dropping time, 77% for the peak, 72% for the number of record highs, 49% for the orbit sum. This is Terras's theorem. Label: **Known**, verified.

**2. They say almost nothing about the whole length.** Twelve bits remove 3% of the uncertainty about the total number of steps. Label: **Verified**.

**3. Factorisation looks informative and is not.** In panel A, σ(n)/n removes 40% of the uncertainty about the dropping time, φ(n)/n 44%, the number of divisors 12%. In panel B every one of those cells is 0. All of it was the power of 2 in n: an even number drops at once, and an even number has more divisors. Label: **Negative**, with control. This settles, for these descriptors, the question the roadmap raised: σ, τ, μ, the radical, ω, Ω and the largest prime factor had never been tested, and they carry nothing.

**4. Remainders mod 3, 9, 27, 81, 243 carry nothing forward.** Every cell is 0 in both panels. They describe the tree *above* n instead ([[T3 Two Trees]], [[T4 Watersheds]]). Label: **Negative**, with control; expected from the Chinese remainder theorem.

**5. Digit sums are a trap.** The base-3 digit sum removes 50% for the dropping time in panel A. So does the base-7 digit sum, a base the map never uses. The reason: in any odd base the digit sum is odd exactly when n is. In panel B both drop to 0.

**6. Which entrance the orbit uses (5, 85 or 341) is predicted by nothing.** That column is 0 throughout, even for twelve bits. It is decided at the far end of the orbit.

## The size of n and the step count

One row behaves differently: the size of n (its place in the window, in 16 slices) removes 6.7% for the total steps, more than any other fact, and nothing for anything else.

The cause is the product ledger in [[P2 Orbit Ledgers]]: halvings = ⌈odd steps × 1.585 + log₂n⌉, with the stretch below 1.2532. At a given size only some step counts can occur.

| Measure | Value |
|---|---|
| Entropy of the exact step count in the window | 6.61 bits |
| Information from the size of n (64 slices of the window) | 2.64 bits, 40% |
| Information from the last 8 bits of n | 0.08 bits, 1.3% |
| Step counts that occur in one slice, as a share of its central range | 10.9% |
| Predicted share for one exact size (0.3256 / 2.585) | 12.6% |

So the leading digits of n say thirty times more about the exact step count than its last eight bits do. This is the banding visible in any plot of total stopping time. Label: **Known** in substance (it is the ledger plus Roosendaal's residue bound, which is conjectural); the measurement is new to the repo.

A consequence for method: any description that depends on the leading digits (digit sums in any base, for example) will show a small spurious link with the step count. In the control that holds both n mod 96 and the size slice fixed, the base-3, base-10 and base-7 digit sums show 0.5%, 0.3% and 0.5%: a size effect, not a base-3 effect. Every multiplicative row stays at 0 there too.

## How fast the bits tell

![[figures/capture_bits.png]]

Here half the numbers fit an average per class and the other half are scored against it. The dashed line is exact knowledge: the share of numbers whose dropping time is completely fixed by their last k bits. It runs 50%, 75%, 75%, 81%, 88%, 88%, 90%, 93%, 93%, 94%, 94%, 94.5% for k = 1 to 12 (Terras's densities).

## Size across scales

Over 1 to 2,097,151 the step count grows by 7.18 per doubling of n (the random-walk model says 7.23). The size of n explains only 3.2% of the spread of the step count across that range.

## Limits

- One window. The percentages will drift slowly with the size of n.
- "One fact at a time": pairs of facts were not tested, apart from the two conditioning sets.
- Mutual information on binned values. The bins are 16 for orbit properties and at most 32 for facts with many values.
- Two leaks were found and removed during the work: for a prime, σ(n)/n = 1 + 1/n encodes the size of n, and for many odd n the peak is 3n + 1, which does the same. Both are now rounded before binning. The script comments mark them.
