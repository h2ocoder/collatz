---
tags: [collatz-tree, summary]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# Findings: what an orbit has that the number does not show

**The question behind the ticket.** What is in an orbit that is not captured by simple facts about the number it starts from?

**The answer in one paragraph.** A number shows three faces to its orbit, and each face controls a different part. Its **last bits** fix how the orbit starts. Its **size** fixes which lengths the orbit can have. Its **remainders mod 3, 9, 27, …** fix nothing about its own orbit, but fix the shape of the tree above it, the crowd of other orbits that arrive. Its **prime factors** are forgotten within a few steps, with a short echo that can be computed exactly. What is left over, and belongs to the orbit alone, is roughly three numbers: how many odd steps it takes, how high it climbs, and which entrance it uses to reach 1.

None of this is a step towards a proof. Wave 1 was about building the object and finding out what is worth measuring.

## What each fact about n controls

| Fact about n | What it controls | How strongly | Note |
|---|---|---|---|
| Last k bits | The first steps: dropping time, peak, record highs | 12 bits fix the dropping time exactly for 94.5% of numbers | [[P3 What n Captures]] |
| Size (leading digits) | Which step counts are possible | 40% of the information in the exact step count; in a thin slice of sizes only 1 step count in 9 occurs | [[P3 What n Captures]], [[P2 Orbit Ledgers]] |
| Remainder mod 3^k | The tree above n: how many numbers pass through it | n mod 729 explains 78% of the spread of watershed size | [[T3 Two Trees]], [[T4 Watersheds]] |
| Prime factors | The next few odd values only | A factor p never divides the next odd value; 5 divides the one after with chance 8/15 | [[N1 Arithmetic Along Orbits]] |
| Being prime | Whether the next odd value is prime | 0.88 times as often as chance (twin prime constant ÷ ¾) | [[N1 Arithmetic Along Orbits]] |
| σ, τ, μ, φ, radical, ω, Ω, largest prime factor | Nothing, once the power of 2 is set aside | 0 in every cell, with control | [[P3 What n Captures]] |

## What belongs to the orbit alone

| Orbit property | Why n does not show it | Note |
|---|---|---|
| Number of odd steps (and so the length) | 12 bits remove 3% of the uncertainty; size narrows the options but does not choose | [[P3 What n Captures]] |
| Entrance (5, 341 or 85) | Predicted by nothing tested: 0 in every cell | [[T4 Watersheds]] |
| Kinship with unrelated numbers | Only 2a, 4a + 1, a + 1 and, weakly, 3a are close in the tree | [[S1 Kinship]] |

An orbit's totals are not all free. Two identities tie length, odd steps, sum and odd sum together, so the list of independent coordinates is short: **n, odd steps, sum of the odd values, peak**. [[P2 Orbit Ledgers]].

## Ten results, with their status

1. The tree is built, drawn and tested; its level sizes match OEIS A005186 through level 40. *Known.* [[T1 The Tree and the Odd Tree]]
2. Every number has a tree address (its reversed alpha sequence) and a tree signature (level, rank). *Known formula, new to the repo.*
3. Bits look down, powers of 3 look up. *Known (Terras; Applegate–Lagarias), verified.* [[T3 Two Trees]]
4. 93.8% of numbers reach 1 through 5, 3.8% through 341, 2.4% through 85, stable to 10^7; the order follows from remainders mod 3. *Verified.* [[T4 Watersheds]]
5. Sum ledger and product ledger. *Proved (elementary).* The stretch never exceeds 1.2532 (at 993). *Open: Roosendaal's conjecture.* [[P2 Orbit Ledgers]]
6. Factorisation descriptors carry nothing about the orbit once the power of 2 is set aside. *Negative, with control.* [[P3 What n Captures]]
7. The size of n says thirty times more about the exact step count than its last eight bits. *Known in substance, measured here.*
8. A prime factor of n is erased at the next odd step and echoes with exact, computable chances. *Proved, verified to four decimals.* [[N1 Arithmetic Along Orbits]]
9. A prime is followed by a prime 0.88 times as often as chance; a multiple of 35, 1.46 times. *Heuristic (Bateman–Horn), verified.*
10. 19.0% of numbers are seeds; the density lies between 1/6 and 5/24. *Bounds proved, value verified.* [[S2 Seeds]]

Also: tripling keeps a number closer in the tree than a stranger (9% merge within ten steps). *Verified, elementary.* [[S1 Kinship]]

## What to look at first

1. Open `explorer.html` and type 27 into Find. [[V1 Explorer]]
2. The two-panel table in [[P3 What n Captures]].
3. The echo chart in [[N1 Arithmetic Along Orbits]].

## What I would do next

From [[Roadmap]] wave 2, in this order:

1. **P4, the leftover.** Odd steps is the orbit's own number. After removing what size allows, is its spread the bell curve the random-walk model predicts, and is the remainder truly patternless?
2. **C1, the 3x − 1 forest.** Rerun T3, T4, N1 and S2 there. Everything local should come out the same; whatever differs is about the global structure, which is where the conjecture lives.
3. **T6, the pattern count** 2, 4, 7, 12, 20, 34, 60, 108, 197, 363.
4. **S3, peak classes**, starting from the 27 family that shows up as the dark block in the kinship table.
