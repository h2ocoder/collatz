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

**1. The last bits fix the start of the orbit.** Twelve bits fix the dropping time exactly for 94.5% of numbers, and remove about 91% of the uncertainty about it. (Counted plainly the figure is 91.4%. With the shuffled control subtracted it is 87.5%, but the control over-corrects here: it puts ten bits, at 88.1%, above twelve, which cannot be. A reviewer's run on a window sixteen times larger gave 91.1% and 90.6%; those two figures are not in the result file. The matrix shows 99 in that cell because its dropping-time column is a coarse version with six groups: 1, 3, 6, 8, 11 to 16, and 19 or more.) Twelve bits remove 77% for the peak, 72% for the number of record highs, 49% for the orbit sum. This is Terras's theorem. Label: **Known**, verified.

**2. They say almost nothing about the whole length.** Twelve bits remove 3% of the uncertainty about the total number of steps. Label: **Verified**.

**3. Factorisation looks informative and is not.** In panel A, σ(n)/n removes 40% of the uncertainty about the dropping time, φ(n)/n 44%, the number of divisors 12%. In panel B every one of those cells is 0. All of it was the power of 2 in n: an even number drops at once, and an even number has more divisors. Label: **Negative**, with control. The matrix is a coarse screen, so these rows were tested again without bins (next section). Together the two settle, for these descriptors, the question the roadmap raised: σ, τ, μ, the radical, ω, Ω and the largest prime factor had never been tested, and they carry nothing that either test can see.

**4. Remainders mod 3, 9, 27, 81, 243 carry nothing forward.** Every cell is 0 in both panels. They describe the tree *above* n instead ([[T3 Two Trees]], [[T4 Watersheds]]). Label: **Negative**, with control; expected from the Chinese remainder theorem.

**5. Digit sums are a trap.** The base-3 digit sum removes 50% for the dropping time in panel A. So does the base-7 digit sum, a base the map never uses. The reason: in any odd base the digit sum is odd exactly when n is. In panel B both drop to 0.

**6. Which entrance the orbit uses (5, 85 or 341) is predicted by almost nothing.** The size of n removes 0.4% of the uncertainty: the share of numbers that enter through 341 or 85 shifts a little from one size slice to the next. (A related effect is on main: finding 21 of `docs/Explorations/Log-6 Rotation Duality.md`. Its gateway is the first odd value below 100, a finer label than the entrance here, and it depends slightly on where n sits between powers of 6.) The digit sums show 0.1% to 0.2%, which is the same size effect at second hand. Every other cell is 0, even for twelve bits. The entrance is decided at the far end of the orbit.

## A sharper test for the factorisation rows

The matrix bins its values and subtracts a shuffled control, so a 0 there cannot rule out a very small effect (see Limits). This test has no bins.

Take the odd numbers in the window. Group them by n mod 96 and by size (64 slices), 3,072 groups in all. Inside each group subtract the group average from the fact about n and from the orbit property, and correlate what is left. If there is no relation, each result is a z-score: mostly within 2, almost never beyond 4.

| | |
|---|---|
| Facts tested | prime or not, ω, Ω, τ, σ(n)/n, φ(n)/n, μ, squarefree, radical, largest prime factor, 5 divides n, 7 divides n, 11 divides n |
| Orbit properties | total steps, dropping time, peak, record highs |
| Comparisons | 52 |
| Largest z-score, either sign | 1.85 |
| Extra steps a prime takes over a composite of the same group | −0.03 ± 0.24 |
| z-score the test would show if primes took one step more | 4.0 |

So an effect as small as one step in about 150 would have been seen, and none was. Label: **Negative**, with a test that could have detected it.

The number of odd steps has no column of its own. Inside one size slice it moves in lockstep with the total steps, so it would only repeat those comparisons.

## The size of n and the step count

One row behaves differently: the size of n (its place in the window, in 16 slices) removes 6.7% for the total steps, more than any other fact, 0.4% for the entrance, and nothing for the rest.

The cause is the product ledger in [[P2 Orbit Ledgers]]: halvings = ⌈odd steps × 1.585 + log₂n⌉, with the stretch below 1.2532. At a given size only some step counts can occur.

| Measure | Value |
|---|---|
| Entropy of the exact step count in the window | 6.61 bits |
| Information from the size of n (64 slices of the window) | 2.64 bits, 40% |
| The same with 4, 16, 64, 256, 1,024 slices | 22%, 34%, 40%, 45%, 49% |
| Without the shuffled control subtracted | 22%, 34%, 40%, 45%, 51% |
| Information from the last 8 bits of n | 0.08 bits, 1.3% |
| Step counts that occur in one slice, as a share of its central range | 10.9% |
| Predicted share for one exact size (0.3256 / 2.585) | 12.6% |

The share depends on how finely size is cut: a fifth with four slices, nearly a half with a thousand. (With nearly empty cells the plain count leans high and the control over-corrects, so the true figure for the finest cut lies between 49% and 51%.) "40%" elsewhere in this vault means the 64-slice figure.

So the leading digits of n say thirty times more about the exact step count than its last eight bits do. This is the banding visible in any plot of total stopping time.

**Already in the repo.** `research/orbits-as-scales/The Comma Comb.md` on main (2026-12-05) has this result in a sharper form: at one exact size only 20.5% of step counts are allowed, counted in halved steps, with gaps of 3, 5 and 8. The 12.6% in the table above is the same number counted in plain steps (0.3256 / 2.585 against 0.3256 / 1.585). That note also checks it on every number below 2^28. Label: **Known given Roosendaal's bound** (the stretch never exceeds 1.2532, which is still a conjecture: [[P2 Orbit Ledgers]]), and known in the repo. What this note adds is the same fact as a share of information, set beside every other description of n in one table.

A consequence for method: any description that depends on the leading digits (digit sums in any base, for example) will show a small spurious link with the step count. In the control that holds both n mod 96 and the size slice fixed, the base-3, base-10 and base-7 digit sums show 0.5%, 0.3% and 0.5%: a size effect, not a base-3 effect. Every multiplicative row stays at 0 there too.

## How fast the bits tell

![[figures/capture_bits.png]]

Here half the numbers fit an average per class and the other half are scored against it. The dashed line is exact knowledge: the share of numbers whose dropping time is completely fixed by their last k bits. It runs 50%, 75%, 75%, 81%, 88%, 88%, 90%, 93%, 93%, 94%, 94%, 94.5% for k = 1 to 12 (Terras's densities).

## Size across scales

Over 1 to 2,097,151 the step count grows by 7.18 per doubling of n (the random-walk model says 7.23). The size of n explains only 3.2% of the spread of the step count across that range.

## Limits

- One window. The percentages will drift slowly with the size of n.
- "One fact at a time": pairs of facts were not tested, apart from the two conditioning sets.
- Mutual information on binned values. Orbit properties are cut into at most 16 groups and facts with many values into at most 32. Ties leave fewer: the dropping time has six groups, the record highs eight, the longest halving run seven, the peak eleven.
- Subtracting the shuffled value corrects slightly too much. Consecutive whole numbers spread their remainders more evenly than a shuffle does, so a true cell can sit below the control. The lowest cells are −0.3% in panel A, −0.6% in panel B and −6.1% in the third control (remainder mod 243 against dropping time). All are drawn as 0. The matrix cannot invent an effect, but a 0 in it cannot rule out one smaller than the control's own level. The sharper test is what settles the factorisation rows.
- In panel B the dropping-time column has little left to explain, because n mod 96 already fixes most of it. Its zeros are weak evidence on their own.
- The largest-prime-factor row still carries a faint trace of size (for n = 3p it equals 1 − ln 3 / ln n). It is below what the matrix displays.
- Two leaks were found and removed during the work: for a prime, σ(n)/n = 1 + 1/n encodes the size of n, and for many odd n the peak is 3n + 1, which does the same. Both are now rounded before binning. The script comments mark them.
