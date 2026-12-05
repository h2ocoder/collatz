---
tags: [coalescence, pair-chain, fifth, total-stopping-time, markov-chain]
status: verified
created: 2026-12-05
---

# The Fifth as a Pair Chain (M7)

**Question.** [[The Consonance Profile]] found that m and 3m very often have the same total stopping time, more often the larger m is. Why, how often exactly, and what happens in the limit? ([[Looking for 137]] left the last part open.)

**Answer.** The pair (m, 3m) is the pair chain of the Hilbert thread ([[Coalescence and the Pair Chain]]) with a different starting state. That one Markov chain, with nothing fitted, gives the share of m that agree with 3m at every size from 64 to 16,384 bits to within 0.009, and the shares for 9m, 27m, …, 2187m as well. In the limit the share that disagree falls like the square root of the bit length: about 6.3/√bits, from roughly 4,000 bits on.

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

These come from running the chain over every parity word of length up to 30. Two checks. Started at (0, 1), the same code gives the Hilbert thread's neighbour counts 0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, … exactly, to step 30. And the counts for 3m (to step 16) and 9m (to step 14) equal a brute-force count on integers, in which each residue class is represented by a number with 80 random high bits.

## 2. The prediction, tested on integers — Verified

A number of B bits lasts about 4.82·B steps. So the share of B-bit m whose total stopping time differs from that of 3m should be the chain's unmerged share after 4.82·B steps. The chain was simulated with exact integer states (24,000 walks from (1, 0), 79,000 steps). The integers are random, Python big integers, each pair run until it merges or one orbit reaches 1.

| size of m (bits) | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16,384 |
|---|---|---|---|---|---|---|---|---|---|
| samples | 24,000 | 20,000 | 12,000 | 8,000 | 6,000 | 4,000 | 3,000 | 2,000 | 1,200 |
| total stopping times of m and 3m differ | 0.487 | 0.405 | 0.326 | 0.243 | 0.195 | 0.138 | 0.099 | 0.062 | 0.049 |
| chain started at (1, 0), at 4.82 × bits steps | 0.479 | 0.399 | 0.322 | 0.250 | 0.186 | 0.136 | 0.099 | 0.069 | 0.050 |

Standard errors of the measured shares are 0.003 to 0.006, and the chain's own values carry about 0.003. The largest gap is 0.009. At 64 bits the integers sit about 0.008 above the chain, here and for the other powers of 3 below; taken together that is a small real bias. Two things push that way and are not in the prediction. One is the spread of stopping times around 4.82 × bits, worth 0.002 at 64 bits. The other is the end of an orbit, where the numbers are small and a pair can no longer merge as the chain would: reading the chain ten steps early is worth about 0.004. I have not modelled either.

**Below 48 bits the prediction is poorer.** Against the size tables of [[The Consonance Profile]] the chain overestimates the agreeing share by 0.02 to 0.03 at 24 to 32 bits and by up to 0.08 below 12 bits. The end of the orbit is a larger part of a short orbit. From 48 bits up every measured value in that note and this one is within 0.02 of the chain, and the well-sampled ones within 0.01.

So: **51% of 64-bit integers, 76% of 512-bit integers and 95% of 16,384-bit integers reach 1 in exactly as many steps as their triple.**

Merging within the first 60 steps does not depend on size, as it should not: 35.1%, 35.1%, 34.6% and 35.1% at 64, 1024, 8192 and 16,384 bits (40,000 samples each), against 35.05% from the chain. Everything beyond that is slow, late merging.

**The whole chain of fifths.** Start the same chain at (a, 0) and it gives the pair (m, 3^a·m). At 64 bits, 20,000 to 24,000 samples each:

| ratio | 3 | 9 | 27 | 81 | 243 | 729 | 2187 |
|---|---|---|---|---|---|---|---|
| equal total stopping time, measured | 0.513 | 0.390 | 0.338 | 0.289 | 0.261 | 0.229 | 0.206 |
| chain started at (a, 0) | 0.521 | 0.399 | 0.352 | 0.300 | 0.270 | 0.232 | 0.204 |

The largest gap is 0.014, at 27, and all the gaps but the last have the sign just described. At 256 and 512 bits the ratios 9 and 27 agree with the chain within 0.016. So the slow fading of consonance along the chain of fifths in [[The Consonance Profile]] is one function: the absorption probability of the pair chain, as a function of how many triplings apart it starts.

## 3. The limit — Verified by simulation; the law itself is a Conjecture

Multiply the chain's unmerged share by the square root of the number of steps:

| steps | 116 | 308 | 617 | 1234 | 2467 | 4934 | 9869 | 19,737 | 39,475 | 78,950 |
|---|---|---|---|---|---|---|---|---|---|---|
| bits | 24 | 64 | 128 | 256 | 512 | 1024 | 2048 | 4096 | 8192 | 16,384 |
| unmerged share × √steps | 6.3 | 8.4 | 9.9 | 11.3 | 12.4 | 13.1 | 13.5 | 13.9 | 13.7 | 14.1 |

It rises and then levels off near 13.9. The local exponent of the unmerged share is −0.28 between 24 and 512 bits, −0.45 between 512 and 4096 bits, and −0.49 between 4096 and 16,384 bits.

That settles the question left open in [[Looking for 137]]. The exponent −0.29 measured there on integers up to 512 bits was the early slope. **The square-root law takes over at about 4,000 bits**, and there the share of m that disagree with 3m is 13.9/√steps, which is 6.3/√bits. For neighbours the constant is 11.3, or 5.1/√bits: the same law with a constant about 19% smaller.

**Conjecture** (the Hilbert thread's, extended to every starting state): the pair chain started at (a, 0) is absorbed with probability 1, and its unmerged share is asymptotic to C_a/√steps. For a = 1 the simulation shows this over a factor of five in step count, with C₁ = 13.9 ± 0.3. It is not proved. For integers it is one step further removed: it assumes both orbits reach 1.

## What this adds to the music

The fifth is the one interval, apart from the octave, that the Collatz map itself plays. A number and its triple begin one fifth apart, and the pair chain's d counts how many fifths apart they are at each moment. They agree on a total stopping time exactly when d returns to 0 with no offset left over. The larger the numbers, the longer they have to do it, and in the end almost every number agrees with its triple. The slow power law of [[Looking for 137]], the "dark" share that weakens with scale, is this chain's first-return law.

## The −1 test

The chain is a statement about residue classes. It holds for 3x − 1 with the signs of the +1 terms reversed, and for negative m. "Equal total stopping time" presumes both orbits reach 1. Nothing here bears on the conjecture.

## Prior art

Coalescence of consecutive integers is classical: Garner (1985), LaTourette (2007), Elia and Tucker (Integers 15, 2015, arXiv:1511.09141), LaDue (2017–18); see [[Coalescence and the Pair Chain]] for what I checked there. I did not find the chain on (d, c), nor the pair (m, 3m), in a brief search for that note, and I have not searched again for this one. The step from neighbours to m and 3m is one line once the chain is written down. Treat novelty as unverified.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m07_fifth_chain.py     # about a minute, four processes
```

## Related

[[The Consonance Profile]] · [[Looking for 137]] · [[Coalescence and the Pair Chain]] · [[00 Index]]
