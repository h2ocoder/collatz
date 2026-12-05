---
tags: [music, consonance, total-stopping-time, correlation]
status: verified
created: 2026-12-05
---

# The Consonance Profile (M3)

**Question.** "Perhaps chords can be mapped to our stopping orbits." Take two numbers a musical interval apart, p·m and q·m. Do their total stopping times know about the interval?

**Answer.** Only if the interval is built from octaves and fifths. The octave is exact, the fifth is strong and gets stronger with size, each further fifth along the chain is weaker, and every interval that needs a 5 or a 7 (thirds, sixths, sevenths of just intonation) shows nothing at all. The Collatz map hears Pythagorean tuning and is deaf to the rest.

Script: `scripts/m03_consonance.py`. Numbers: `results/m03_consonance.json`.

![[results/m03_consonance.png]]

## What is measured

σ(n) is the number of Terras steps to 1 and O(n) the number of odd ones. Put D(n) = 2·O(n) − σ(n), the excess of fifths over octaves. Then, exactly,

    σ(n) = μ·log₂n + (μ − 1)·D(n) + μ·δ(n),    μ = 1/(1 − ½·log₂3) = 4.819,

where δ(n) is the detuning of [[The Comma Comb]], between 0 and 0.326. So D is the total stopping time with the size taken out. The identity holds with a remainder of at most 1.57 = μ·0.326 for every odd m in the window (**Verified**).

The profile is the correlation of D(p·m) with D(q·m) over odd m, for coprime odd p, q ≤ 45.

## Results — Verified

**The octave is exact.** D(2n) = D(n) − 1 for every n.

**The chain of fifths**, 16,000 independent 64-bit m:

| ratio | 3 | 9 | 27 | 81 | 243 | 729 | 2187 | 5 | 7 | 15 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| correlation of D | 0.392 | 0.263 | 0.198 | 0.172 | 0.144 | 0.108 | 0.101 | −0.003 | 0.014 | −0.009 | 0.014 |
| P(same σ) | 0.510 | 0.386 | 0.336 | 0.290 | 0.261 | 0.229 | 0.200 | 0 | 0 | 0 | 0.012 |

The standard error of each correlation is 0.008. The powers of 3 are 13 to 58 standard errors from zero; the four ratios with a 5 or 7 are all within two.

**The fifth grows with size; the third stays at zero.**

| bits of m | 8 | 14 | 20 | 32 | 64 | 128 | 256 | 512 |
|---|---|---|---|---|---|---|---|---|
| correlation for ratio 3 | 0.07 | 0.18 | 0.24 | 0.31 | 0.42 | 0.51 | 0.57 | 0.65 |
| P(σ(3m) = σ(m)) | 0.26 | 0.33 | 0.37 | 0.42 | 0.52 | 0.61 | 0.69 | 0.74 |
| correlation for ratio 5 | | | | 0.00 | −0.01 | −0.02 | −0.02 | −0.02 |

**Chords, with the octaves taken out.** An octave adds exactly one step, so a chord is compared through the odd parts of its notes. Two stacked fifths, 4 : 6 : 9, reduce to m, 3m, 9m; all three have the same total stopping time for 11.7% of odd m between 2¹⁸ and 2¹⁹. The major triad 4 : 5 : 6 reduces to m, 5m, 3m, and it, the minor triad and the dominant seventh never agree: 0 cases in 131,072.

Taken literally, with the octaves left in, no chord ever agrees: 4m, 6m and 9m never share a stopping time, because the ratio 3 : 2 is 0.585 octaves, further than 0.326 from every multiple of log₂3 (see "Why the third is silent" below). (An earlier version of this note gave the 11.7% for "numbers in the proportion 4 : 6 : 9" without saying that the octaves had been removed. An independent review caught it.)

## Why

**The map's own twelfth is 3m + 1.** For odd m the orbit of m passes through (3m + 1)/2, which is also where 3m + 1 goes next. So σ(3m + 1) = σ(m), and the pure twelfth 3m is the neighbour of 3m + 1: **m and 3m have the same total stopping time exactly when the neighbours 3m and 3m + 1 do.** The consonance of the fifth is the question of whether two consecutive integers fall into step, which is the subject of [[Coalescence and the Pair Chain]]. [[The Fifth as a Pair Chain]] makes this quantitative: that note's Markov chain, started one tripling apart, predicts the "same σ" rows of both tables above from 64 bits up to within about 0.01, which is the sampling error of those tables, with nothing fitted. With the larger samples of that note the agreement is 0.010 at 64 bits and within 0.005 from 128 bits to 16,384 bits. For smaller numbers it overestimates, by 0.02 to 0.03 at 24 to 32 bits and by up to 0.08 below 12 bits: the last steps of an orbit, among small numbers, are not fair coins.

- At 18 bits, 35.9% of the pairs (m, 3m) have fallen into step: from some step on the two orbits coincide, and they reach 1 together. For every one of them D(3m) = D(m) − 2 exactly.
- The other 64.1% reach 1 at different times, and they are **anti-correlated**: −0.117. Before they merge, two neighbouring orbits tend to move in contrary motion.
- Their stopping times still differ only by comma numbers: 19 steps (3.6% and 3.0%), 38, 27, 46, 57, 8. 99.93% of all pairs differ by a comma number below 190; the rest by larger ones.

**Why the third is silent, and never equal. — Proved here, given the residue bound.** For any two integers a, b that reach 1,

    σ(a) − σ(b) − (O(a) − O(b))·log₂3 = log₂(a/b) + δ(a) − δ(b),

and the last two terms lie between −0.326 and 0.326 (Roosendaal's bound, verified below 2²⁸). Equal stopping times therefore require log₂(a/b) to be within 0.326 of a multiple of log₂3. For a/b = 5 the nearest is 0.74 away and for 7 it is 0.36 away, so **m and 5m never have the same total stopping time, nor do m and 7m**; for 25 the distance is 0.11 and equality happens 1.2% of the time. In musical terms: two numbers can share a stopping time only if their interval is within about a major third of a stack of pure fifths.

**What a third does instead.** [[The Comma Comb]] (*Two numbers an interval apart*) follows the same identity through for fifteen intervals and every difference, not only 0. A fifth apart, 2m and 3m never take equally long, and 39.6% of the time they differ by exactly one step. A major third apart, the commonest difference between 4m and 5m is 13 steps: the spelling of the third by eight fifths, which misses by the schisma. Against a control it is no commoner than chance would make it. The map hears stacks of fifths.

## Controls

- Random pairs of the same sizes: −0.003.
- **The −1 test.** The map 3x−1 has the same profile (17-bit window): 0.185, 0.093, 0.034 for ratios 3, 9, 27, and −0.018 for 5. The profile is sign-blind and says nothing about the conjecture.
- **Multiplier.** For 5x+1 the comb sits on the commas of the major third instead: see [[The Comma Comb]].

## A caution about error bars

In the 18-bit window the 208 ratios that are not powers of 3 scatter around zero with standard deviation 0.016 (mean −0.002, extremes ±0.04). A block jackknife gives error bars of 0.003, and 132 of the 208 lie beyond three of them. The jackknife is wrong here, not the null: orbits of small numbers coalesce, including between integers far apart in the window, so 131,072 integers hold far fewer independent orbits than that. The independent 64-bit samples above are the trustworthy test. I have left the jackknife numbers in the JSON so that the problem is visible.

A first version also carried a "fixed-horizon" control for the multiplier that returned only noise; it was badly designed and has been removed in favour of `m04b_multiplier_control.py`. My first guess for the fifth was a correlation near 0.5 at 18 bits; the measurement is 0.23, for the reason above (unmerged pairs pull the other way).

## Prior art

Coalescence of nearby orbits and equal stopping times of neighbours: Garner (1985), Lagarias's survey, LaDue (2018), Elia and Tucker (2015); see the list in [[Coalescence and the Pair Chain]]. Roosendaal's residue; Luo, arXiv:2506.23070. I did not find the profile over musical ratios anywhere; it is a consequence of the above rather than a new phenomenon.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m03_consonance.py
```

## Related

[[The Fifth as a Pair Chain]] · [[The Comma Comb]] · [[Orbits as Melodies, Classes as Scales]] · [[Coalescence and the Pair Chain]] · [[00 Index]]
