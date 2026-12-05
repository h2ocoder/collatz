---
tags: [coalescence, pair-chain, fifth, total-stopping-time, markov-chain]
status: verified
created: 2026-12-05
---

# The Fifth as a Pair Chain (M7)

**Question.** [[The Consonance Profile]] found that m and 3m very often have the same total stopping time, more often the larger m is. Why, how often exactly, and what happens in the limit? ([[Looking for 137]] left the last part open.)

**Answer.** The pair (m, 3m) is the pair chain of the Hilbert thread ([[Coalescence and the Pair Chain]]) with a different starting state. That one Markov chain, with nothing fitted, gives the share of m that agree with 3m from 128 to 16,384 bits to within 0.007, and from 512 bits on to within the sampling error. At 64 bits and below it is biased in a known direction, by 0.010 at 64 bits. It gives the shares for 9m, 27m, …, 2187m as well. In the limit the share that disagree falls like the square root of the bit length: about 6.4/√bits, from somewhere between 4,000 and 8,000 bits on.

Script: `scripts/m07_fifth_chain.py`. Numbers: `results/m07_fifth_chain.json`.

![[results/m07_fifth_chain.png]]

## 1. The reduction — Proved here

Follow two orbits x and y step by step. At every step y = 3^d·x + c for integers d ≥ 0 and c that depend only on the parities so far (swap the names if d would go negative). d is the difference in the number of triplings and c is the offset. The pair has merged when d = 0 and c = 0.

- Neighbours n, n+1 start at (d, c) = (0, 1). That is the Hilbert thread's case.
- **The pair m, 3^a·m starts at (a, 0).** The four rules are the same.

| c | x | new state |
|---|---|---|
| even | even | (d, c/2) |
| even | odd | (d, (3c + 1 − 3^d)/2) |
| odd | even | (d + 1, (3c + 1)/2) |
| odd | odd | (d − 1, (c − 3^(d−1))/2), or (1, (1 − 3c)/2) with roles swapped when d = 0 |

The parity of x is a fair coin at every step, by Terras's theorem, for the same reason as before: adding 2^j to m flips the j-th parity of both orbits.

**What the first steps look like for a fifth.** While m is even nothing happens: (m, 3m) becomes (m/2, 3m/2). At the first odd step the state becomes (1, −1). Then:

- if the next step of x is odd, the state is (0, 1): **the two numbers are now neighbours.** In full: for m = 4t + 3, T²(m) = 9t + 8 and T²(3m) = 9t + 7. From here on the fifth *is* the neighbour problem.
- if it is even, the state is (2, −1): for m = 4t + 1, T²(m) = 3t + 1 and T²(3m) = 9(3t + 1) − 1.

**The first merge.** The earliest that m and 3m can fall into step is after five steps, and it happens for one residue class in 32: m ≡ 23 mod 32. For example 23 → 35 → 53 → 80 → 40 → **20** and 69 → 104 → 52 → 26 → 13 → **20**.

**Exact counts — Verified.** The number of residue classes mod 2^i whose pair first merges at step i:

| pair | i = 1, 2, 3, … | merged within 8 / 16 / 30 steps |
|---|---|---|
| m, 3m | 0, 0, 0, 0, 1, 2, 4, 7, 11, 18, 30, 51, 88, 154, 273, 487, … | 12.1% / 22.3% / 28.5% |
| m, 9m | 0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 9, 22, 47, 94, 185, 367, … | 0 / 3.7% / 10.2% |
| m, 27m | 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 9, 19, 39, 82, 176, … | 0 / 1.8% / 5.9% |

These come from running the chain over every parity word of length up to 30. Two checks. Started at (0, 1), the same code gives the Hilbert thread's neighbour counts 0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, … exactly, to step 30. And the counts for 3m (to step 16) and 9m (to step 14) equal a brute-force count on integers, in which each residue class is represented by a number with 80 random high bits. The second review recounted all four rows to step 30 from integers, by two methods that do not use the chain, and got the same numbers (`review/second/a_rules_counts.py`).

## 2. The prediction, tested on integers — Verified

A number of B bits lasts about 4.82·B steps. So the share of B-bit m whose total stopping time differs from that of 3m should be the chain's unmerged share after 4.82·B steps. The chain was simulated with exact integer states: 560,000 walks from (1, 0) to 2,467 steps, 160,000 of them on to 157,900 steps. The integers are random, Python big integers, each pair run until it merges or one orbit reaches 1.

| size of m (bits) | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16,384 |
|---|---|---|---|---|---|---|---|---|---|
| samples | 400,000 | 200,000 | 100,000 | 50,000 | 24,000 | 12,000 | 8,000 | 4,000 | 2,400 |
| total stopping times of m and 3m differ | 0.4888 | 0.4034 | 0.3232 | 0.2462 | 0.187 | 0.142 | 0.096 | 0.065 | 0.046 |
| its standard error | 0.0008 | 0.0011 | 0.0015 | 0.0019 | 0.003 | 0.003 | 0.003 | 0.004 | 0.004 |
| chain started at (1, 0), at 4.82 × bits steps | 0.4789 | 0.3990 | 0.3198 | 0.2470 | 0.186 | 0.136 | 0.098 | 0.070 | 0.050 |
| integers minus chain | +0.010 | +0.004 | +0.003 | −0.001 | +0.002 | +0.007 | −0.003 | −0.005 | −0.004 |

The chain's own values carry a standard error of 0.0007 up to 512 bits and at most 0.001 beyond. From 512 bits on the differences are what sampling error would give. Below that the integers sit above the chain: by 0.010 at 64 bits, 0.004 at 128 and 0.003 at 256. That is a real bias, with a known sign.

**Where the bias comes from.** The race between the two orbits is over when the first of them reaches 1, and that is earlier than 4.82 × bits: on average 21 steps earlier at 64 bits, 25 at 128 and 29 at 256. Read at that step the chain gives 0.4865, 0.4036 and 0.3224, against the measured 0.4888, 0.4034 and 0.3232. So from 128 bits up the length of the race accounts for the whole difference, and at 64 bits for three quarters of it. The rest belongs to the end of the orbit, where the numbers are small and their parities are no longer coin flips.

Reading the chain at the *mean* length of the race is a shortcut. The length varies a great deal from pair to pair (standard deviation 59 steps at 64 bits), and it is driven by the same parities as the chain. The second review built a model in which the same coins drive both. It attributes less to the length of the race and more to the end of the orbit: real orbits merge less often in their last 80 steps than the chain allows. I have not reproduced that model, so the split between the two causes is not settled. Their sum is.

**Below 64 bits the prediction is poorer.** The integers sit 0.013 above the chain at 48 bits and 0.021 at 32 bits (400,000 samples each). The end of the orbit is a larger part of a short orbit. Against the size tables of [[The Consonance Profile]] I had found up to 0.08 below 12 bits; the review, counting every integer of each size from 6 to 11 bits, finds 0.09 to 0.12. I have not reconciled the two. Both say the chain is no guide for numbers that small.

So: **51% of 64-bit integers, 75% of 512-bit integers and 95% of 16,384-bit integers reach 1 in exactly as many steps as their triple.**

**Merging within the first 60 steps does not depend on size, and that is exact.** Whether m and 3m have fallen into step within 60 steps is decided by the last 60 binary digits of m. So the share is one number for every size from 61 bits up. It is 34.92% ± 0.03 from the chain (2.56 million walks) and 34.96% ± 0.05 from integers of 64 to 16,384 bits (800,000 samples). Everything beyond that is slow, late merging.

**The whole chain of fifths.** Start the same chain at (a, 0) and it gives the pair (m, 3^a·m). At 64 bits, with 100,000 integers and 100,000 walks for each ratio beyond 3:

| ratio | 3 | 9 | 27 | 81 | 243 | 729 | 2187 |
|---|---|---|---|---|---|---|---|
| equal total stopping time, measured | 0.511 | 0.389 | 0.339 | 0.294 | 0.262 | 0.228 | 0.206 |
| chain started at (a, 0) | 0.521 | 0.399 | 0.346 | 0.300 | 0.265 | 0.235 | 0.205 |
| chain minus measured | 0.010 | 0.010 | 0.008 | 0.006 | 0.003 | 0.007 | −0.001 |

The differences carry a standard error of 0.002 (0.001 for the ratio 3). The chain is high by 0.010 for 3 and 9 and by less further along. That is the bias described above. At 256 and 512 bits the ratios 9 and 27 agree with the chain within 0.007, with standard errors of 0.004. So the slow fading of consonance along the chain of fifths in [[The Consonance Profile]] is one function: the absorption probability of the pair chain, as a function of how many triplings apart it starts.

**What an earlier version of this section got wrong.** Its samples were ten to twenty times smaller, and three of its sentences did not survive the second review. It put the bias at 64 bits at "about 0.008" and explained half of it by "reading the chain ten steps early", a figure that came from nothing. It called a difference of 0.009 at 1,024 bits "the largest gap" and one of 0.014 at the ratio 27 likewise; both were noise. And it quoted four percentages for merging within 60 steps "from 40,000 samples each" that the script never produced: they came from a scratch run. The numbers above are from the script as it now stands.

## 3. The limit — Verified by simulation; the law itself is a Conjecture

Multiply the chain's unmerged share by the square root of the number of steps:

| steps | 116 | 308 | 617 | 1234 | 2467 | 4934 | 9869 | 19,737 | 39,475 | 78,950 | 157,900 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| bits | 24 | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16,384 | 32,768 |
| unmerged share × √steps | 6.3 | 8.4 | 9.9 | 11.2 | 12.3 | 13.0 | 13.5 | 13.8 | 13.8 | 14.0 | 14.0 |
| its standard error | | | | | 0.03 | 0.07 | 0.08 | 0.10 | 0.13 | 0.15 | 0.18 |

It rises and then levels off near 14.0. The local exponent of the unmerged share is −0.28 between 24 and 512 bits, −0.45 between 512 and 4096 bits, and −0.49 ± 0.01 both between 4096 and 16,384 bits and between 8192 and 32,768 bits. The second review ran its own simulator further, to 65,536 bits: 14.1 ± 0.15 there, and an exponent of −0.50 ± 0.01 over the last octave.

That settles the question left open in [[Looking for 137]]. The exponent −0.29 measured there on integers up to 512 bits was the early slope. **The square-root law takes over between 4,000 and 8,000 bits** (at 4,096 bits the product is 13.8, still 2% below where it settles), and there the share of m that disagree with 3m is 14.0/√steps, which is 6.4/√bits. For neighbours the constant is 11.3, or 5.1/√bits: the same law with a constant about 20% smaller.

**Conjecture** (the Hilbert thread's, extended to every starting state): the pair chain started at (a, 0) is absorbed with probability 1, and its unmerged share is asymptotic to C_a/√steps. For a = 1 the simulation shows this over a factor of eight in step count, with C₁ = 14.0 ± 0.2. It is not proved. For integers it is one step further removed: it assumes both orbits reach 1.

## What this adds to the music

The fifth is the one interval, apart from the octave, that the Collatz map itself plays. A number and its triple begin one fifth apart, and the pair chain's d counts how many fifths apart they are at each moment. They agree on a total stopping time exactly when d returns to 0 with no offset left over. The larger the numbers, the longer they have to do it, and in the end almost every number agrees with its triple. The slow power law of [[Looking for 137]], the "dark" share that weakens with scale, is this chain's first-return law.

## The −1 test

The chain is a statement about residue classes. It holds for 3x − 1 with the signs of the +1 terms reversed, and for negative m. "Equal total stopping time" presumes both orbits reach 1. Nothing here bears on the conjecture.

## Prior art

Coalescence of consecutive integers is classical: Garner (1985), LaTourette (2007), Elia and Tucker (Integers 15, 2015, arXiv:1511.09141), LaDue (2017–18); see [[Coalescence and the Pair Chain]] for what I checked there. I did not find the chain on (d, c), nor the pair (m, 3m), in a brief search for that note, and I have not searched again for this one. The step from neighbours to m and 3m is one line once the chain is written down. Treat novelty as unverified.

## Reviewed

The second independent review ([[Second Review]]) recomputed this note with its own code: the four rules on 12,000 real orbit pairs, the first-merge counts to step 30 by brute force on integers, the integer shares with samples up to twenty times what mine then were, and the tail to 65,536 bits. Every exact statement reproduced. What it found wrong is listed at the end of section 2.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m07_fifth_chain.py     # about five minutes, four processes
```

## Related

[[The Consonance Profile]] · [[Looking for 137]] · [[Coalescence and the Pair Chain]] · [[00 Index]]
