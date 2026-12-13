---
tags: [research, openai-math, tensors, transcendence, cycles, lean, mirror]
status: verified
created: 2026-12-12
---

# Tensor geometry and orbits

Part of [[00 Index|OpenAI's maths results against this repo]].

**The question.** Family 382 of OpenAI's release is called "Arithmetic tensor geometry". We have a geometry over a whole collection of orbits, and orbits can be written as tensors. Did that family really give us no tools?

**The short answer.**

1. The first verdict on this family was too quick and one line of it was wrong. It was judged from its headline theorems. The method papers and the Lean page had not been read. That is corrected here.
2. The family contains one statement that bears on cycles: how closely a power of 2 can approach a power of 3. It is sharper than the published bound this repo uses (Rhin 1987). It is now a named hypothesis in our Lean library with a theorem under it. It would improve "a cycle has an element below length^14.3" (valid from length 2) to "below about length²" (valid only beyond a length that is not given). Through the smallest element of a cycle, length² is as far as any such bound can go. It gives no number and excludes no cycle.
3. Orbits can be written as tensors in more than one way. In the two simplest, the tensor of 3x − 1 is the tensor of 3x + 1 after a relabelling or one change of sign. Ranks and OpenAI's costs cannot see that change, and 3x − 1 has cycles through 5 and 17. So those measurements, on those two encodings, cannot rule out cycles.
4. A finer encoding, with one slot for each binary digit, is not blind in that way: ranks differ between 3x + 1 and 3x − 1 from two steps on. That is the version to play with. The whole difference is a carry running up the digits: across any cut the two ranks stay within a factor of k of each other after k steps, within a factor of 2 on the natural cuts, and within 1 on a family we followed to larger sizes. OpenAI's own price behaves the same way: under their rules the two problems can never differ by more than one bit passed along the digits (added 13 December). What it means for cycles is not known.
5. In the chain, what separates the two problems is the sign of the entries. Its first consequence is a theorem already in the Lean library.

Every statement of OpenAI's below is **Claimed (OpenAI)**: unrefereed, written by a model, proofs not rebuilt here. For this note we read the introduction, the main theorems and the number-theory section of "Arithmetic tensor geometry", the introduction of "Schanuel's conjecture", and the Lean page of the family. We did not check any proof.

## What the tool is

A **tensor** is a table of numbers with several index slots. A matrix is the case of two slots (row and column). OpenAI's theory puts each slot at a point of a plane and asks what it costs to make several points agree on the same label.

- A **wire** joins two points and forces them to carry the same label. Its cost is its length times the number of bits in the label.
- A label shared by three or more points costs **half the perimeter** of the shape they span, per bit. For three points at the corners of a triangle with sides of length 1, that is 3/2 per bit.

In guitar terms: two players a metre apart who must stay on the same note need one cable. Three players in a triangle who must all be on the same note cannot do it with one cable's worth. The theory says any arrangement costs at least one and a half.

The new theorem of the paper (their Theorem "Planar spectral functionals and the two-error bound") says this cost survives two kinds of error at once:

- an error that is **small in size**, and
- an error whose entries are **divisible by a high power of 2**.

That pair is why the word "arithmetic" is in the title. A whole number can be small in two different ways: small in ordinary size, or divisible by a high power of 2. It cannot be both unless it is zero: a non-zero whole number divisible by 2^q is at least 2^q. Classical proofs about numbers such as log 2 run on that one sentence. The paper proves a version of it for tables in place of single numbers.

This is also why the family looked relevant. Collatz sits between exactly those two notions of size. Halving is about divisibility by 2. Whether an orbit grows is about ordinary size.

**How OpenAI use it.** Not on any map that is iterated. The method paper itself does not mention periods or path integrals: it is about tensors and how well they can be approximated in the two senses above. The next paper (Adelic comparison for tensors and Hodge filtrations) builds on it, the one after that (Monodromy and algebraic relations among periods) bounds relations among periods, which are integrals of algebraic expressions, and the Schanuel paper writes a number z as the integral of du/u from 1 to e^z and uses those estimates. Each paper cites the one before it. We did not trace how an integral becomes a tensor. So the output of the tool, as they use it, is a set of facts about particular numbers.

## Correction: the family does bound the gap between 2^k and 3^s

The catalogue row for family 382 said: "States algebraic independence of real and p-adic logarithms, which is qualitative and gives no lower bound for |k log 2 − s log 3|." The second half is wrong.

The Lean page of the family (`external/openai-math/lean/docs/382.md`) lists a statement that is not among the headline results: every irrational real number built from integrals along paths on curves, between points with algebraic coordinates, has **irrationality exponent exactly 2**. The statement is `irrationality_exponent`; the file `lean/ComparatorChallenges/CurvePeriodApproximation.lean` holds it as a challenge (with `sorry` in place of the proof), and the proof they claim is in `lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean`. The irrationality exponent of a number says how well fractions can approximate it. Exponent 2 means: for every w above 2, only finitely many fractions s/k come within k^(−w) of the number.

Both log 2 and log 3 are integrals of that kind, so their ratio is in the field the statement covers. Applied to log 2 / log 3 it implies:

> for every ε > 0 there is a threshold N such that |log 2 / log 3 − s/k| ≥ k^(−2−ε) for every k ≥ N and every s.

What was and was not checked:

- **Claimed (OpenAI).** The proof is in their Lean library, which we have not rebuilt.
- **Proved here on paper, not formalized:** that log 2 / log 3 lies in the field their statement is about. The witness is the curve u ≠ 0, the path u = 2^s for s from 0 to 1, and the form du/u, whose integral is log 2; the same with 3^s gives log 3; a field contains the ratio. The ratio is irrational because 2^k = 3^s has no solution with k > 0.
- **On the Lean page only.** A word search of the eight manuscripts of the family (irrationality, approximation exponent, rational approximation) did not find this statement in their prose.
- **No threshold.** The statement says "from some point on" and does not say from where.

### What it would give for cycles

A cycle with k steps and s odd steps needs 2^k to sit just above 3^s. Write the gap as Λ = k·log 2 − s·log 3. The repo already proves that a positive cycle whose elements are all at least m has 0 < Λ ≤ s/(3m) (`cycle_log_gap_pos`, `cycle_log_gap_le`). A lower bound for Λ therefore becomes an upper bound for m.

| Lower bound for the gap | Source | What it gives for the smallest element m |
|---|---|---|
| Λ ≥ k^(−13.3), from k = 2 on | Rhin 1987, **Known**, a hypothesis in `Collatz/Rhin.lean` | 3m ≤ s·k^13.3 (`cycle_min_le_of_rhin`) |
| Λ ≥ k^(−1−ε), from a threshold that is not given | **Claimed (OpenAI)**, family 382, a hypothesis in `Collatz/OpenAIExponent.lean` | 3m ≤ s·k^(1+ε) (`cycle_min_le_of_exponentTwo`, **Proved here** from the hypothesis) |
| no bound Λ ≥ k^(−x) with x below 1 can hold | **Known** (Dirichlet 1842: every irrational number has infinitely many fractions s/k within 1/k²; the best fractions fall alternately on either side, so infinitely many of them have 2^k above 3^s) | — |

So, if OpenAI's statement is true: beyond some length, **a cycle of length k must contain a number below about k²**. With Rhin it is k^14.3, but from length 2 on. The two are not on equal terms: Rhin's own exponent for large sizes is smaller than 13.3 (see [[What Does Not Help]]).

The last row sets a limit. At the best fractions the gap really is below log 3 / k, so the inequality 0 < Λ ≤ s/(3m) allows m up to about 0.19·k² there. **Through the smallest element alone, no bound on the gap can give a bound in terms of the length that beats about length².** Excluding cycles by this route would need the opposite inequality from somewhere else: a reason why the smallest element must be *larger* than length². Nobody has one, and for 3x − 1 it is false (the cycle through 5 has length 3, the one through 17 has length 11).

Gap bounds do more for cycles of special shape. Steiner's theorem (`steiner_of_rhin`) and the results of Simons and de Weger use Rhin's bound for cycles with few rising stretches, where the gap is exponentially small. A sharper exponent with an explicit threshold would lengthen those lists. It would still not reach every cycle.

**The mirror and the cousin.** The hypothesis is about log 2 and log 3 only, so it cannot tell 3x + 1 from 3x − 1. For the negative cycles of 3x + 1 the matching inequality is |Λ| ≤ s/(3m − 1) with m the smallest absolute value; that version is not formalized, and was checked numerically on the cycles through −5 and −17. By the same witness log 2 / log 5 is in OpenAI's field, so the same kind of bound would hold for 5x + 1, whose cycles through 13 and 17 have length 7 and sit below 49.

### What it gives in numbers: nothing new

The gap can be computed directly for any length we can reach. A selection of the cells where 2^k is just above 3^s (the best fractions, called convergents):

| Steps k | Odd steps s | Gap Λ | Measured exponent | Largest m the gap allows, s/(3Λ) | …as a power of k |
|---:|---:|---:|---:|---:|---:|
| 8 | 5 | 0.0521 | 2.47 | 32 | 1.67 |
| 65 | 41 | 0.0115 | 2.09 | 1,192 | 1.70 |
| 485 | 306 | 0.00102 | 2.13 | 99,781 | 1.86 |
| 24,727 | 15,601 | 1.82 × 10⁻⁵ | 2.09 | 2.86 × 10⁸ | 1.92 |
| 125,743 | 79,335 | 3.66 × 10⁻⁶ | 2.07 | 7.22 × 10⁹ | 1.93 |
| 301,994 | 190,537 | 6.45 × 10⁻⁸ | 2.32 | 9.85 × 10¹¹ | 2.19 |
| 17,087,915 | 10,781,274 | 1.22 × 10⁻⁸ | 2.10 | 2.94 × 10¹⁴ | 2.00 |
| 217,976,794,617 | 137,528,045,312 | 8.99 × 10⁻¹³ | 2.07 | 5.10 × 10²² | 2.00 |

**Verified** (`scripts/tensor_orbits.py`, 120-digit arithmetic; the full list is in `results/tensor_orbits.json`). Over the 16 such cells with k between 485 and 7.4 × 10¹⁸ the measured exponent stays between 2.003 and 2.32. That agrees with the claim and is no evidence for it: almost every real number behaves this way.

Suppose the conjecture has been verified below a bound M. Then k/s for a cycle has to lie in a short interval just above log 3 / log 2, so a cycle has at least as many odd steps as the smallest denominator of a fraction in that interval (Eliahou's method, 1993; **Known**). Computed exactly:

| Verified below | Odd steps at least | Steps at least | Rhin's closed form 3M ≤ k^14.3 gives k ≥ | √(3M), for scale |
|---:|---:|---:|---:|---:|
| 2^16 | 306 | 485 | 3 | 443 |
| 2^20 | 2,966 | 4,701 | 3 | 1,774 |
| 2^40 | 10,781,274 | 17,087,915 | 8 | 1.8 × 10⁶ |
| 2^60 | 397,573,379 | 630,138,897 | 20 | 1.9 × 10⁹ |
| 2^68 | 72,057,431,991 | 114,208,327,604 | 30 | 3.0 × 10¹⁰ |
| 2^71 | 72,057,431,991 | 114,208,327,604 | 34 | 8.4 × 10¹⁰ |

The first two rows are the numbers already machine-checked in this repo (`nontrivial_cycle_odds_ge_306` with `nontrivial_cycle_period_ge_485`, and `nontrivial_cycle_odds_ge_2966`). The computation uses only the smallest element of the cycle, so it is not the sharpest bound in print.

Exponent 2 + ε would give, beyond its threshold, k above roughly (3M)^(1/(2+ε)). The column √(3M) is there for scale. It is not a bound: the row for 2^60 lies below it, because that cell's measured exponent is 2.14. The direct computation lands within a factor of ten of √(3M) in every row. A proved exponent 2 with an explicit threshold would replace the computation by a formula for large M. It would not move any row.

### In Lean

`lean/CollatzHopf/Collatz/OpenAIExponent.lean` (new):

| Name | What it says |
|---|---|
| `OpenAI.LogRatioExponent w N` | The hypothesis with an explicit exponent w and threshold N. |
| `OpenAI.LogRatioExponentTwo` | Every exponent above 2 holds from some threshold on. OpenAI's claim for log 2 / log 3 implies this. |
| `OpenAI.cycle_min_le_of_exponent` | Under `LogRatioExponent w N`, a positive cycle with k ≥ N steps has 3m ≤ s·k^(w−1). |
| `OpenAI.cycle_min_le_of_exponentTwo` | Under `LogRatioExponentTwo`, for every ε > 0 there is a threshold beyond which 3m ≤ s·k^(1+ε). |
| `OpenAI.nontrivial_cycle_of_exponent_of_verified` | The same against a verification bound M: 3M ≤ s·k^(w−1). |

The proof is the one in `Collatz/Rhin.lean` with the exponent left as a letter. No `sorry`, no new axiom. OpenAI's own definition of the field of periods is not transcribed: the hypothesis is stated directly for log 2 / log 3.

## Orbits as tensors

### First way: the table of residues and itineraries

Take the first k steps of every orbit and record, for each number, whether each step was odd or even. Call that string of k bits the **itinerary**. Terras proved in 1976 that the itinerary depends only on the number modulo 2^k, and that every one of the 2^k possible itineraries occurs exactly once.

As a tensor this is a table with one slot for the residue and k slots for the k parity bits, with a 1 wherever a residue has that itinerary.

The same holds for any odd multiplier and odd shift, by the same induction (**Proved here**, as in Terras). If two numbers differ by a multiple of 2^k with k at least 1, they have the same parity, so they take the same branch, and one step leaves them differing by a multiple of 2^(k−1). If they differ by exactly 2^j times an odd number with j < k, then after j steps they differ by an odd number and take different branches. So numbers in the same class modulo 2^k have the same itinerary, different classes have different itineraries, and there are 2^k of each. **Verified** for k up to 14, negative numbers included. So the table is a one-to-one matching between residues and itineraries for 3x + 1, for 3x − 1 and for 5x + 1 alike. After renaming the residues it is the same table for all three: k separate one-bit wires. At k = 8 the ranks across the cuts that split off the last 8, 7, …, 1, 0 parity bits are 256, 128, …, 2, 1 for all three maps.

Two things follow.

- This table is a product of two-point wires. For such a product OpenAI's cost is the total wire length, which the ranks already give. Their new theorem is about labels shared by three or more points and about approximations to them. There are none here.
- Renaming the residues is an invertible change at one slot. Ranks and OpenAI's costs are unchanged by that. So they have the same value on 3x + 1, on 3x − 1 and on 5x + 1.

In guitar terms: three guitars in three different tunings, all playing from the same tablature. The tab is identical. The pitches that come out are not. These measurements read the tab.

The sameness comes from putting the whole residue in one slot, where every one-to-one matching looks alike. It is a fact about this encoding. The third way below shows it is not a fact about tensors.

### Second way: a chain of 2 × 2 blocks

One step acts on the pair (n, 1) by a 2 × 2 matrix:

- even step: A₀ = [[1/2, 0], [0, 1]], which sends n to n/2;
- odd step: A₁ = [[3/2, 1/2], [0, 1]], which sends n to (3n + 1)/2.

Following an itinerary v for k steps multiplies the blocks in order. The product is

> M_v = [[3^s / 2^k, c_v / 2^k], [0, 1]]

with s the number of odd steps and c_v a whole number. **Verified** against the map itself for |n| ≤ 300 and k ≤ 12, for all three maps. This is the classical way of writing the map as ax + b (**Known**).

This is the "geometry over a collection of orbits" of the question, in exact form: one chain, and every orbit segment is the slice of it picked out by an itinerary. It has the same outward form as an object in OpenAI's paper. Their section "Spectral bounds for matrix products" studies a product of matrices with one label read out per step, and slices indexed by those labels. For us the label read out at each step is the parity. The approximating tensors in their theorem have entries that are whole numbers divided by a power of 2, and so do ours. The match stops there. In their setting the label is a coordinate of a large memory that the matrices act on; here the parity only chooses between two fixed 2 × 2 blocks. No theorem of theirs is applied here.

A cycle is a slice with a whole-number fixed point: M_v sends (n, 1) to itself exactly when n = c_v / (2^k − 3^s).

### The mirror test for the chain

Let D = [[−1, 0], [0, 1]], the change of sign of the first coordinate. Then

> D·A₀·D = A₀  and  D·A₁·D = [[3/2, −1/2], [0, 1]],

and the right-hand side is the odd step of 3x − 1. Since D·D is the identity, the D's cancel along any product: **the chain of 3x − 1 is the chain of 3x + 1 with a D at each end.** (**Proved here**, in those two lines; **Verified** on all 8,190 itineraries of length up to 12. It is the classical fact that n → −n turns one problem into the other.)

D is an invertible change at the two ends of the chain. It changes no rank, no cost in OpenAI's sense, no absolute value of any entry and no denominator.

Now look at the cycles. Searching every itinerary of length up to 16 (**Verified**; the cycles themselves are **Known**):

| Itinerary (steps, odd steps) | Fixed point for 3x + 1 | Fixed point for 3x − 1 |
|---|---:|---:|
| (1, 0) | 0 | 0 |
| (2, 1) | 1 | −1 |
| (1, 1) | −1 | 1 |
| (3, 2) | −5 | 5 |
| (11, 7) | −17 | 17 |

The same itineraries close up in both, with opposite sign (compared itinerary by itinerary up to length 12; beyond that it follows from the identity above).

That gives an argument with a clear scope.

1. In this encoding the chain of 3x − 1 is the chain of 3x + 1 with D at each end.
2. Ranks, OpenAI's costs, absolute values and denominators do not change under D.
3. The chain has whole-number fixed points besides the trivial one: the itineraries (3, 2) and (11, 7).
4. Whether those count as cycles of our problem depends only on their sign: negative for 3x + 1, positive for 3x − 1.
5. So no measurement of that kind, made on this chain, can show that 3x + 1 has no other positive cycle.

In guitar terms: a left-handed and a right-handed guitar. Every string length, every interval, every chord shape measures the same. Only which hand is which differs. The two Collatz problems are that pair, and one of them has extra cycles.

**The cousin test.** For 5x + 1 the first table is identical again. The chain differs (5/2 in place of 3/2), and the same search finds its positive cycles through 1, 13 and 17. The formalism holds cycles without complaint.

**The third test.** A chain of length k says nothing about itineraries longer than k. Nothing here is a finite stage that settles the question.

### Where the sign comes in

One thing in the chain does see D: the sign of the entries. For 3x + 1 neither block has a negative entry. For 3x − 1 the odd block contains −1/2.

A matrix with no negative entries can fix a vector whose entries are all positive only if 1 is its largest eigenvalue (a standard fact of Perron–Frobenius theory; **Known**). The eigenvalues of M_v are 1 and 3^s/2^k, and they are never equal. So a positive cycle of 3x + 1 needs 3^s < 2^k. That is the sign theorem already in the Lean library (`pos_cycle_sharp`), and it is why a cycle needs 2^k just above 3^s in the first place.

The formula for the fixed point says the same and a little more. For 3x + 1, c_v is positive as soon as the itinerary has an odd step, so n = c_v / (2^k − 3^s) is positive exactly when 3^s < 2^k. For 3x − 1, c_v is negative, so the fixed point is positive exactly when 3^s > 2^k (`neg_cycle_flat` in the Lean library, seen through n → −n). Its cycles through 5 and 17 have 9 > 8 and 2187 > 2048. **Verified** on all 8,178 itineraries of length up to 12 that have an odd step.

So positivity sees the mirror. It does not see the cousin: the blocks of 5x + 1 also have no negative entry, and 5x + 1 has positive cycles. And its first consequence is something we already have.

There is a standard theory of tables with no negative entries, compared only by maps that keep them so (non-negative rank; Cohen and Rothblum 1993), in which D is not allowed. OpenAI's theory is not of that kind: its costs cannot increase under any linear map at a point, with complex numbers allowed. Whether a positivity-preserving version says anything beyond the sign theorem is **open**. We have no evidence either way. The question concerns the chain only: the table of itineraries stays blind, since a relabelling keeps entries non-negative.

### Third way: one slot per binary digit

Split the residue slot into k slots, one for each binary digit, and keep one slot for each parity bit: 2k slots of size 2. This finding came from the independent review of the first draft of this note.

In this encoding n → −n is no longer a change at one slot. In binary, negating a number flips every digit and then adds 1, and the carry runs across slots. And the tensors do differ. **Verified**, every cut, k up to 5:

| Steps k | Cuts | Cuts where the rank differs: 3x + 1 against 3x − 1 | 3x + 1 against 5x + 1 | 3x − 1 against 5x + 1 |
|---:|---:|---:|---:|---:|
| 2 | 7 | 1 | 1 | 0 |
| 3 | 31 | 7 | 3 | 5 |
| 4 | 127 | 39 | 38 | 40 |
| 5 | 511 | 202 | 166 | 205 |

The smallest example is at k = 2. Put the lowest digit and the first parity on one side, the top digit and the second parity on the other. The rank is 1 for 3x + 1 and 2 for 3x − 1. (For 3x + 1 the two parities of a number are its own two lowest digits. For 3x − 1 the second parity is the sum of the two digits modulo 2.) At k = 3, with the two lowest digits and the first parity on one side, it is 3 against 2.

So this is an encoding in which a plain tensor measurement tells the two problems apart. It is also not a bundle of two-point wires (a rank of 3 occurs), so OpenAI's cost theory has something to measure. Their price is worked out for it in the section [[#OpenAI's price on the digit tensor]]: in two small cases, with a bound in general.

**How big can the difference be?** There are two bounds, and both come from the sentence about negation above.

*Any cut.* The flip is a change at each slot, which no rank sees. Adding 1 starts a carry at the lowest digit, and the carry runs upward until it stops. Count the places where two neighbouring digits fall on different sides of the cut, and call that number b. The only thing that passes from one side to the other is whether the carry is still running at each of those places, and since a carry that has stopped stays stopped, there are b + 1 possibilities. So each of the two ranks is at most b + 1 times the other, on every cut and for every k (**Proved here on paper**, not formalized; the case b = 1 is the reviewer's argument).

- With all the digits on one side (b = 0) the two ranks are equal.
- With the lowest i digits on one side and the rest on the other (b = 1), wherever the parities are placed, each rank is at most twice the other.
- Since b is below k, no rank differs between the mirror pair by more than a factor of k, while the ranks themselves go up to 2^k.

**Verified** on every cut for k up to 5. The largest ratio is 1 when b = 0. When b = 1 it is 2, 1.5, 1.33 and 1.43 for k = 2, 3, 4, 5. Over all cuts it is 2, and the two ranks at k = 5 differ by between −2 and +8.

*Past against future.* One family of cuts can be followed to larger sizes: the first j digits and first j parities on one side, the next q digits and parities on the other. There the rank depends only on which combinations of "power of 3 so far" and "value reached so far" (both modulo 2^q) the first j steps can produce. Each combination is one way of shuffling the 2^q possible continuations, and the rank counts the independent shuffles. Computed at 132 sizes (q from 1 to 6, j from 1 to 22):

- The two ranks never differ by more than 1 (**Proved here on paper**, not formalized; the argument is the reviewer's). Leaving out the number 0, the two maps produce the same set of shuffles after one fixed relabelling. The number 0 then adds "leave everything in place" for 3x + 1 and "move everything up by one" for 3x − 1. One extra shuffle changes the number of independent shuffles by at most one.
- They differ at 12 of the 132 sizes, each time with 3x − 1 one higher (**Verified**). For each q the first such j is the first j with 3^j ≡ 1 modulo 2^q (j = 1, 2, 2, 4, 8, 16 for q = 1 to 6), and the difference lasts one to three steps. At that j the all-odd itinerary of 3x + 1 (the one of its fixed point −1) lands on "leave everything in place". So that shuffle is already in the common set: the number 0 adds nothing for 3x + 1, and adds "move everything up by one" for 3x − 1. That this last shuffle is independent of the rest is **Verified**, not proved.
- Once every combination occurs, the two ranks are equal, because it is then the same set for both. **Verified**: that happens from j = 2, 6, 8, 9, 13 and 22 for q = 1 to 6, with ranks 2, 6, 14, 46, 174 and 686.
- 5x + 1 differs from 3x + 1 at 100 of the 132 sizes, and its ranks once every combination occurs are 2, 4, 12, 44, 172 and 684. The powers of 5 modulo 2^q are not the powers of 3.

So on this family the ranks see the multiplier (3 against 5) and do not separate the mirror pair.

**What is open.** Whether any rank really moves apart by the factor the bound allows (the largest ratio seen is 2), and whether a measurement other than a rank separates 3x + 1 from 3x − 1 as k grows. In any case these are measurements at a fixed number of steps, and no finite stage says anything about cycles.

## OpenAI's price on the digit tensor

*Added 2026-12-13.* The repo owner sent a post from X that describes OpenAI's rule and says all twelve papers of the 11 December release run on it. This section checks the post against the papers and then applies the rule to our table, which the sections above had not done.

### What the rule says, and what it does not

The rule comes from an earlier paper, "Euclidean geometry in the asymptotic spectrum of tensors" (24 November 2026), Theorem 1.1. **Claimed (OpenAI)**; we read the abstract, the introduction and that statement, and no proof. Every slot of a table is pinned to a point. The claim is that a price H can be given to every pinned table so that four things hold.

1. A change made at one point never raises the price. Renaming the labels at a point, merging them or throwing some away is free.
2. Two tables side by side cost the sum of their prices.
3. A label with q values that the points of a set S must all agree on costs W(S) · log₂ q. Here W(S) is the distance for two points and half the perimeter for a triangle. For any set of points in a plane it is half the perimeter of the rubber band stretched round them.
4. Anything that lives at one point only costs nothing.

The December papers credit the half-perimeter in rule 3 to Bryant and Tupper, who call it the mean-width diversity. The paper has a fifth rule, for a table that is a choice between alternatives. Nothing proved below uses it. It appears once, to show that the cut average is not OpenAI's price.

Three things the post does not say.

- **The theorem says a price exists. It gives no formula.** For a table that is not built from shared labels, nothing in the parts we read determines the price. The paper speaks of "a compatible assignment", and does not say there is only one. Its proof first shows by contradiction that a certain kind of geometry, which they call a spectral flat, exists in every dimension (their Theorem 1.2; the heading in the introduction is "Assume there is a largest flat"). The price then comes from those flats by a limit. Neither step produces a formula.
- **Averaging ranks over cuts is not their price, and it obeys the four rules above.** Cut the plane with every straight line, take the logarithm of the table's rank across each cut, and add these up over all the lines (half the integral, in the usual measure on lines). Call this the cut average. The introduction of the paper says it gives the right answer for a wire and for a shared label; that is the classical Crofton formula (**Known**). It obeys rules 1, 2 and 4 because a rank cannot rise under a change at one point and multiplies when tables are set side by side (**Known**). The introduction also shows, with two cuts of a square, how averaging ranks breaks the fifth rule. We checked the same example for the average over all lines. A wire along the bottom of a unit square costs 1 and a wire up its left side costs 1. The fifth rule then needs "one or the other" to cost exactly 3 (with the choice known at all four corners, as in their example), and the cut average gives 3.12 (**Verified**; the reviewer's computation, repeated in the script). So the cut average obeys rules 1 to 4 with no help from OpenAI's theorem, and it is not OpenAI's price.
- **So everything proved below from rules 1 to 4 holds for that measurement unconditionally.** OpenAI's claim is needed only for a price that obeys the fifth rule as well.

The post against the sources in `external/openai-math`:

| The post says | What the files say |
|---|---|
| One planar rule: pin a tensor's indices to dots in a plane and charge half the perimeter of their convex hull, times the log of the number of values, for a shared index | Matches the two papers' own summaries. The November paper states it for points in any Euclidean space, the December paper "Arithmetic tensor geometry" in a plane. **Claimed (OpenAI)**. |
| Built for complexity theory on 24 November | Yes. The November abstract names lower bounds for arithmetic circuits and a sunflower bound. |
| All 12 papers of the release run on it | Twelve manuscript folders carry the edition date 11 December. Seven of them state the half-perimeter or cite the November paper. Four more name "arithmetic tensor geometry" without stating the rule. The twelfth, on odd zeta values, cites one of those four. This is a word search of the LaTeX sources. We did not trace any proof, so we cannot say how much each result leans on the rule. |
| It gave the 9/4 lower bound for matrix multiplication | Not the planar rule, by the papers' own account. The paper on the exponent (24 November) says prices from Euclidean geometry give the bound 2, and that "a different geometry is needed to reach 9/4". The December paper says which: a tripod, three unit arms meeting at a point. We read those sentences and no more of that paper; the 9/4 is **Claimed (OpenAI)**. |
| It proved RH, abc, Schanuel and Vojta | Those are what four of the twelve papers claim. Every one is **Claimed (OpenAI)**: written by a model, not refereed, and not rebuilt here. See [[The abc Paper]] and [[What Does Not Help]]. |

### The mirror costs at most one carried bit

Put the digit r_i at a point x_i. The parities can be anywhere.

The table of 3x − 1 is the table of 3x + 1 with −r in place of r (**Known**: n → −n turns one problem into the other). In binary, negating a number means: find its lowest digit that is 1, leave that digit and everything below it alone, and flip every digit above it (**Known**: the textbook rule for two's complement). So negation is a sum of k pieces, and each piece is a separate change at each digit. There is one piece for each place below the top where the lowest 1 can be. The last piece covers the two numbers that negation leaves alone, 0 and 2^(k−1). (**Verified**: as matrices for k up to 9; on the tables themselves for k up to 6 in the script and k up to 9 in the tests.)

Under the four rules there are two ways to pay for that.

- Tell every digit point which piece applies. That is one label with k values shared by the digit points, and by rule 3 it costs W(digit points) · log₂ k.
- Or pass one bit up the line of digits: "have we passed the lowest 1 yet?" That is one binary wire from each digit point to the next, and it costs the length of the path x₀ → x₁ → … → x₍k−1₎.

Either way, the table of 3x − 1 is obtained from the table of 3x + 1 plus that extra label, by changes at single points. Rules 1 and 2 then give price(3x − 1) ≤ price(3x + 1) + the cost of the label. Negation undoes itself, so the same holds with the two swapped.

The first way is not our idea. The November introduction states it in general: a sum of m alternatives on the points S costs at most the dearest of them plus W(S) · log₂ m. Their S is every point the table uses, and they get the bound from the fifth rule. The label argument above needs only the digit points and rules 1 to 3, which is why it also holds for the cut average. What is added here is that turning 3x + 1 into 3x − 1 is such a sum with only k alternatives, and that it is also a chain.

> **For every placement of the slots:**
> |price(3x + 1) − price(3x − 1)| ≤ the smaller of W(digit points) · log₂ k and the length of the path through the digit points in order.

**Proved here** from rules 1 to 4, on paper, not formalized. It holds for any measurement that obeys those rules: for the cut average with no assumption, and for OpenAI's price if their theorem is true. At two steps the first bound is the distance between the two digit points, and the next subsection shows that it is reached.

In guitar terms: two players read mirror-image tabs of the same piece. To turn one tab into the other, each fret position needs one thing from the position before it: has the turning point been passed yet? One cable between neighbours carries that. However long the piece, no second cable is needed.

Three readings.

- **All the digits at one point.** Both bounds are zero. That is the first encoding again: with the whole residue in one slot the two problems cost the same.
- **Digits on one short line, parities on another.** Say the digit points sit in order on a segment of length ℓ and the parity points on a parallel segment a distance D away. The paper states that squashing a placement flat along a direction never raises the price. Squash along the two segments: all the digits land on one point and all the parities on another, a distance D apart. A table on two points is a matrix, and this one is a one-to-one matching of 2^k residues with 2^k itineraries, so the price is at least k · D for both problems. The difference between them is at most ℓ. The sign of the 1 is then worth at most ℓ/(kD) of the price. (**Proved here** from the rules plus that one extra statement of theirs.)
- **Digits spread out, each parity pinned on its own digit.** Here the bound and the price can be the same size, and the next subsection shows the two problems really do get different prices.

Nothing in the argument uses the multiplier 3. The same bound holds, word for word, for 5x + 1 against 5x − 1 (**Verified** for k up to 6 in the script and 9 in the tests).

### Small cases where the rules force the price

Pin the parity of each step on the digit with the same index: v₁ on r₀ at x₀, v₂ on r₁ at x₁, and so on. Then the price measures how much each step needs to know about the digits below it.

**Two steps.** For 3x + 1 the two parities are the number's own two lowest digits. Nothing is shared between the two points, and the price is 0. For 3x − 1 the second parity is r₀ + r₁ modulo 2, so the second point has to know r₀. That is one wire, and the price is the distance from x₀ to x₁. At two steps 5x + 1 gives the same table as 3x − 1. (**Verified**, all three.)

**Three steps.** For 3x + 1 the third parity is r₂ plus one bit computed from the two digits below ("r₀ is 1 and r₁ is 0"). The table turns out to be exactly one bit shared by the three points. For 3x − 1 the second point needs r₀ and the third needs r₀ + r₁, which is one wire from x₀ to x₁ and one from x₁ to x₂. Both statements are **Verified** by explicit changes at the points in both directions, in whole numbers (`price_case_witnesses`). By rule 3:

- three steps of 3x + 1 cost **half the perimeter** of the triangle x₀x₁x₂;
- three steps of 3x − 1 cost **two of its sides**, |x₀x₁| + |x₁x₂|.

For 5x + 1 the three-step table is neither of those. The rank at the middle point is 3, and a three-valued label would have to show at a second point. The rules squeeze it instead. It contains the shared bit of 3x + 1 and it is contained in the two wires of 3x − 1 (**Verified** by explicit changes at the points). So its price lies between the other two, and equals both when the three points are in a line in order.

| Triangle of digit points | 3x + 1 | 3x − 1 | Difference | 5x + 1 lies between | 5x + 1, by the cut average |
|---|---:|---:|---:|---:|---:|
| Equal sides of length 1 | 1.5 | 2 | 0.5 | 1.5 and 2 | 1.79 |
| Sides 3, 4, 5 with the right angle at x₁ | 6 | 7 | 1 | 6 and 7 | 6.58 |
| In a line, in order, spacing 1 | 2 | 2 | 0 | 2 and 2 | 2 |

The difference between the first two is (|x₀x₁| + |x₁x₂| − |x₀x₂|) / 2: how far the middle point sits off the straight road between the outer two. It is never negative, and it is inside both bounds of the last subsection. This is close to the first figure of OpenAI's November paper. There, one common bit on a triangle costs half the perimeter, and a separate bit along each of the three edges costs the whole perimeter. Three steps of 3x + 1 are the first of those. Three steps of 3x − 1 have a bit along two of the edges.

The last column is the cut average, the one rule-abiding measurement we can compute. For 3x + 1 and 3x − 1 it returns the forced values, as it must (**Verified**: by the closed formula on 200 random triangles, and by direct integration over the lines on one). For 5x + 1 it is one possible value, and OpenAI's price need not agree with it.

**Where this stops.** In this placement, for four to eight steps, none of the three tables is a product of shared labels (**Verified** for k = 4 to 8 by a rank test, `shared_label_obstruction`; not proved for every k). The test uses two facts about a product of shared labels. A prime that divides the rank at one point divides the rank at a second point, because the label that carries it reaches a second point. And a prime that divides the rank across any cut divides the rank at some point. The first thing the test finds to fail, case by case:

| Steps | 3x + 1 | 3x − 1 | 5x + 1 |
|---|---|---|---|
| 4 | a 3 at one point only (the ranks at the points are 2, 2, 3, 2) | rank 6 with x₀, x₂ on one side (ranks at the points 2, 4, 4, 2) | rank 5 with x₀, x₂ on one side (ranks at the points 2, 3, 3, 2) |
| 5 | a 3 at one point only (2, 2, 4, 3, 2) | rank 6 with x₀, x₃ on one side | rank 5 with x₀, x₂ on one side |
| 6, 7, 8 | rank 6 with x₀, x₂ on one side (the ranks at the points are powers of 2) | rank 6 with x₀, x₃ on one side (the ranks at the points are powers of 2) | a 3 at one point only |

So the route used above gives no value there. Whether some other combination of the rules forces one is **open**; we could not derive a value, and did not work out bounds.

### What this does and does not give

- **It is the first place in this note where OpenAI's rule itself gives the two problems different values.** In the placement above, two steps of the two problems cost different amounts whenever the two points are apart. So do three steps, unless the middle point lies on the straight segment between the outer two.
- **The sign is worth one carried bit.** Whatever the placement and however many steps, the two prices differ by at most one bit passed from digit to digit. Its cost is the length of the path through the digit points, which grows with the number of steps when the digits are spread out. This is the price version of the rank bound in the section above, and it has the same cause. In binary +1 is …0001 and −1 is …1111, and the difference between them is a carry.
- **The mirror test.** A proof of "no cycles" that reads only this price would have to rest on a difference between 3x + 1 and 3x − 1, because 3x − 1 has cycles through 5 and 17. The bound says how large that difference can be: one bit along the digits. Whether one bit can carry such a proof is **open**. We have no evidence that it can.
- **The cousin test.** The bound does not know about the 3: it is the same for 5x + 1 against 5x − 1. With each parity pinned on its digit, three steps of 5x + 1 cost between three steps of 3x + 1 and three steps of 3x − 1. In other placements the rules do not force that. With the six slots at six different places (`SIX_SLOT_EXAMPLE` in the script), the cut average gives 5.48 for 3x + 1, 5.33 for 3x − 1 and 5.68 for 5x + 1 (**Verified**; the placement is the reviewer's). There 3x + 1 also costs more than 3x − 1, the other way round from the triangle table. We have no general comparison between the price of 5x + 1 and the others.
- **The third test.** Every table here covers a fixed number of steps. No finite stage says anything about cycles.
- **It is not a computation of the price.** In the placement with each parity on its digit and the points in general position, we have a value at two and three steps only.

## What changed in the repo

- **Catalogue.** Family 382 moves from "adjacent" to "bears on our work". The counts are now 5, 16 and 358.
- **13 December.** The section on OpenAI's price: `T9` in `scripts/tensor_orbits.py`, the key `T9_price` in `results/tensor_orbits.json`, fifteen more tests.
- **Lean.** `Collatz/OpenAIExponent.lean`, four more lines in the audit (153 in all).
- **Computation.** `scripts/tensor_orbits.py`, `results/tensor_orbits.json`, `tests/test_openai_math_tensor.py`.

## Labels

| Statement | Label |
|---|---|
| The cost of a shared label is half the perimeter, and it survives the two errors | Claimed (OpenAI) |
| Irrationality exponent 2 for numbers built from integrals on curves | Claimed (OpenAI), on the Lean page only |
| log 2 / log 3 is such a number | Proved here on paper (witness: the curve u ≠ 0, the path u = 2^s, the form du/u); not formalized |
| Under that claim, a long cycle has an element below s·k^(1+ε)/3 | Proved here (Lean), conditional |
| No exponent below 2 is possible, and infinitely many of the best fractions have 2^k above 3^s | Known (Dirichlet 1842; convergents alternate sides) |
| Through the smallest element, no gap bound beats about length² | Proved here, from the line above and `cycle_log_gap_le` |
| Itineraries and residues match one to one, for any odd multiplier and odd shift | Known for 3x + 1 (Terras 1976); Proved here in general by the same induction; Verified for k ≤ 14 |
| The chain of 2 × 2 blocks reproduces the map | Known (the ax + b form); Verified |
| The chain of 3x − 1 is the chain of 3x + 1 with D at each end | Proved here (the classical n → −n restated); Verified on 8,190 itineraries |
| The cycles found from itineraries up to length 16 | Verified; the cycles are Known |
| In these two encodings, ranks, OpenAI's costs, absolute values and denominators are the same for 3x + 1 and 3x − 1 | Proved here, from the lines above |
| A positive fixed point needs 3^s < 2^k for 3x + 1, and 3^s > 2^k for 3x − 1 | Known (3x + 1: Perron–Frobenius theory, `pos_cycle_sharp`; 3x − 1: the same through n → −n, `neg_cycle_flat`); "exactly when" follows from the formula for the fixed point; Verified on 8,178 itineraries |
| With one slot per binary digit, ranks across cuts differ between the three maps | Verified, every cut for k ≤ 5; found in review |
| On every cut, each rank of the mirror pair is at most b + 1 times the other, with b the number of places where the cut separates neighbouring digits (twice, when the low digits are kept together) | Proved here on paper, not formalized (b = 1 is the reviewer's argument); Verified on every cut for k ≤ 5 |
| On the cuts "first j against next q", the ranks of the mirror pair differ by at most 1 | Proved here on paper, not formalized (the reviewer's argument); Verified at 132 sizes (q ≤ 6, j ≤ 22), where they differ at 12 |
| A price obeying all of OpenAI's rules, the one for alternatives included, exists | Claimed (OpenAI), Theorem 1.1 of the November paper; statement read, proof not checked |
| The cut average (log-ranks added up over all straight lines) obeys the four rules used here | Known (ranks under changes at a point and under products; Crofton's formula for the shared label) |
| The cut average breaks OpenAI's rule for alternatives, so it is not their price | The November introduction shows it for an average over two cuts; Verified here for all lines on the unit square (3.12 where the rule needs 3; the reviewer's computation, repeated in the script) |
| Negation modulo 2^k is a sum of k pieces, each a separate change at each digit, and equally a chain along the digits carrying one bit | Known (the textbook two's-complement rule, and the two-state machine that negates a number digit by digit), restated as changes at the digits; Verified for k ≤ 9. Whether fewer than k pieces can do it was not examined |
| For every placement, the prices of the mirror pair differ by at most the smaller of W(digit points) · log₂ k and the path through the digit points; the same for 5x + 1 against 5x − 1 | Proved here on paper from the four rules, not formalized. Unconditional for the cut average; for OpenAI's price it needs their theorem |
| With each parity pinned on its digit: two steps cost 0 against one wire, three steps cost half the perimeter against two sides | Proved here from the rules; the identities between tables are Verified by explicit whole-number maps in both directions |
| In the same placement, three steps of 5x + 1 cost at least half the perimeter and at most two sides | Proved here from the rules; the two containments are Verified by explicit maps |
| With the six slots at six different places, the cut average can put 5x + 1 above both 3x + 1 and 3x − 1, and 3x + 1 above 3x − 1 | Verified at one placement (the reviewer's) |
| In the same placement, none of the three tables is a product of shared labels at four to eight steps | Verified for k = 4 to 8 by a rank test; not proved for every k |
| The price of the orbit table beyond three steps, with each parity on its digit and the points in general position | Open; not computed, and we could not derive a value from the rules |
| One carried bit is enough to separate the two problems in a proof about cycles | Open; no evidence |
| Some measurement of the digit-level tensor, or a positivity-preserving theory, says something about cycles | Open; no evidence |

## How to rerun

```bash
.venv/Scripts/python.exe research/openai-math-results/scripts/tensor_orbits.py
.venv/Scripts/python.exe -m pytest tests/test_openai_math_tensor.py
```
