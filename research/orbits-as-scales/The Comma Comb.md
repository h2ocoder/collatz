---
tags: [music, commas, total-stopping-time, quasicrystal, acoustic-peaks]
status: verified
created: 2026-12-05
---

# The Comma Comb (M4)

**Question.** The Sphere of Fifths "reminds me of Baryonic Acoustic Oscillations". Is there an acoustic-peak structure in Collatz: a preferred separation, with harmonics?

**Answer.** Yes, in the total stopping times. Take all integers of one size. Their total stopping times do not fill a range; they sit on a comb, with gaps of 3, 5 and 8 steps only. Two such integers differ in stopping time by 0, or by a *comma number*: a number of steps k for which some number of fifths s nearly cancels it. (That is exact for equal sizes. A difference in size loosens it a little, by a known amount: among all 3.6 × 10¹³ pairs below 2²⁸ that agree in size to 0.1%, one further difference occurs, 155 steps.) The commonest differences are the best commas of music theory, in order: 19 steps (the Pythagorean comma), 38, 27, 46, 57, 8 (the limma), 65, 11 (the apotome), 84 (Mercator's comma). The Fourier transform of the comb has sharp peaks at the multiples of log₃2. The height of every tooth and every peak is predicted, to about 2%, from statistics of smaller integers.

Scripts: `scripts/m04_comma_comb.py`, `scripts/m04b_multiplier_control.py`, `scripts/m04c_joint_law.py`, `scripts/m04d_all_pairs.py`. Numbers: the JSON files of the same names in `results/`.

![[results/m04_comma_comb.png]]

## Where the comb comes from — Proved here, given one bound

Let n reach 1 in k Terras steps, o of them odd. Each odd step multiplies by (3/2)(1 + 1/(3x)) and each even step by 1/2, so

    k − o·log₂3 − log₂n = δ(n),    δ(n) = Σ over odd x on the orbit of log₂(1 + 1/(3x)).

δ(n) is the total detuning of the melody ([[Orbits as Melodies, Classes as Scales]]); 2^δ is Roosendaal's residue. It is positive, and Roosendaal's strong residue conjecture says it never exceeds its value at n = 993:

    0 ≤ δ(n) ≤ 0.325550.

**Verified** here for every n < 2²⁸ (maximum at 993, as conjectured). Given the bound, the rest is two lines:

- **At a fixed size L = log₂n**, the pair (k, o) must be an integer point with 0 ≤ k − o·log₂3 − L ≤ 0.3256. That is a strip of irrational slope cutting through the integer lattice: a cut-and-project set, the construction behind quasicrystals. Only 20.5% of all k are allowed, and by the three-gap theorem the gaps between allowed values are 3, 5 and 8 (that is 5, 8 and 13 steps of the original 3x+1 map).
- **For two integers a < b**, subtracting gives Δk − Δo·log₂3 = δ(a) − δ(b) − log₂(b/a), where Δ = (value at a) − (value at b). So

      −0.3256 − log₂(b/a) ≤ Δk − Δo·log₂3 ≤ 0.3256 − log₂(b/a).

  If the sizes are equal this is |Δk − Δo·log₂3| ≤ 0.3256, so Δk must be a comma number: 0, 3, 5, 8, 11, 13, 14, 16, 19, 22, 24, 27, 30, … A difference in size shifts the whole window down by exactly that difference. For all the pairs with b ≤ r·a taken together, that widens the tolerance by log₂r on the lower side and not at all on the upper side.

## What the data shows — Verified, n < 2²⁸

**The comb.** In 64 windows of integers within 0.1% of each other near 2²⁷, an average of 43 different stopping times occur, out of 79 allowed, and **none outside the allowed set**. Their stopping times span a range about 386 wide (mean 131, standard deviation 42); 79 of those values are allowed and 43 occur.

**The differences.** Probability that two integers from the same window differ by k steps (each sign):

| k (Terras) | fifths s | 3x+1 steps | the comma | size (cents) | probability |
|---|---|---|---|---|---|
| 0 | 0 | 0 | unison | 0 | 0.0961 |
| 19 | 12 | 31 | Pythagorean comma | −23.5 | 0.0412 |
| 38 | 24 | 62 | two of them | −46.9 | 0.0363 |
| 27 | 17 | 44 | | +66.8 | 0.0295 |
| 46 | 29 | 75 | | +43.3 | 0.0272 |
| 57 | 36 | 93 | three Pythagorean commas | −70.4 | 0.0249 |
| 8 | 5 | 13 | limma 256/243 | +90.2 | 0.0245 |
| 65 | 41 | 106 | | +19.8 | 0.0211 |
| 11 | 7 | 18 | apotome 2187/2048 | −113.7 | 0.0179 |
| 84 | 53 | 137 | Mercator's comma | −3.6 | 0.0175 |

99.42% of all pairs differ by a comma number up to 174. The mass on every other difference below 174 is **exactly zero** in these windows.

**Every pair, not a sample — Verified exhaustively below 2²⁸** (`scripts/m04d_all_pairs.py`).

| pairs a < b below 2²⁸ with | number of pairs | breaking the inequality above | differences that are not equal-size comma numbers |
|---|---|---|---|
| b ≤ 1.001·a | 3.6 × 10¹³ | none | 155 (17,412 pairs) |
| b ≤ 1.01·a | 3.6 × 10¹⁴ | none | 6 (221 pairs), 78, 155, 162, 239, 246, 330 |

That no pair breaks the inequality is not a separate finding. It follows from the bound on δ, which is verified for every n below 2²⁸. (The scan keeps only Δk, so what it tests directly is the weaker statement that some whole number of fifths fits.) What the scan adds is which of the allowed differences actually occur, and how often.

The extra differences are the ones for which some number of fifths misses by a hair more than 0.3256: 155 steps against 98 fifths misses by 0.3263, so it needs sizes more than 0.054% apart; 6 steps against 4 fifths misses by 0.3399 and needs 0.996%. So within 1% no two integers below 2²⁸ differ by 1, 2, 4, 7, 9, 10, 12, 15, 17 or 18 steps, and they differ by 6 in exactly 221 pairs. In every one of those the larger number is 993·2^j, the number with the largest detuning, and the smaller is a number with almost none. The smallest case is 32,217,481 (82 steps) and 32,538,624 = 993·2¹⁵ (76 steps), 0.997% apart.

(An earlier version of this note said that integers within 1% never differ by 6. That was wrong, and an independent review found the pair above. The inequality was right; I had dropped the size term from it.)

**The detuning has a fixed shape.** The density of δ is lumpy, the same at every size (L¹ distance 0.006 between neighbouring octaves), with mean 0.221. 6.2% of integers have δ below 0.0146 and the rest have δ above 0.0931: those 6.2% never pass through 5, and passing through 5 alone costs log₂(16/15) = 0.0931. Below 2²⁸ the only integers in between are 21·2^j (δ = 0.0227) and 75·2^j (δ = 0.0163), which also miss 5. (An earlier version said there were none in between.)

## How tall each peak is — Verified, out of sample

![[results/m04c_joint_law.png]]

**First attempt: the detuning alone.** Suppose the detuning is independent of how many odd steps the orbit takes. Then the share of integers of one size with a given stopping time is (a smooth envelope) × f(δ), where f is the density of the detuning and δ is where that lattice point sits in the strip; and a comma is common in proportion to A(κ), the overlap of f with itself slid by the comma's size κ. This *product law* has the right shape and the wrong heights. It misses the share of a single stopping time in a single window by 57% on average (correlation 0.88) and the peak heights by 17%. (My first write-up quoted a correlation of 0.98 for it. That was after averaging in bins of the detuning, which hides the problem.)

**What was missing: the endgame.** Write D = 2o − k, the number of fifths minus the number of octaves. The detuning is made almost entirely by the last few odd numbers of an orbit, and those same last steps are part of D. So the two are tied together:

- 6.2% of integers never pass through 5; their orbits end through 85 or 341 instead. They have δ below 0.023, and a D that is 7.3 below the average, which makes them about **30 steps quicker** than other integers of the same size.
- Over all integers the correlation between D and δ is 0.16. Across bands of δ the mean of D runs from 9 below the average to 5 above it (left panel; the spread of D is 11).

**The corrected law.** From the identity above, log₂n = o·(2 − log₂3) − D − δ. So at a fixed size L, an integer D can occur with exactly one detuning,

    δ_D(L) = −(D + L)  mod (2 − log₂3),

and only if that is at most 0.3256. Let ρ(D, δ) be the joint density of D and δ over a range of sizes. Then at size L

    P(D) = (2 − log₂3) · ρ(D, δ_D(L)).

In words: the comb at one size is a fixed two-dimensional density, sliced along a lattice. This is the cut-and-project picture with a weighted window in place of a sharp strip.

**The test.** ρ was measured on the 92 million integers between 2^25.34 and 2^27. It was then used to predict the 64 windows above 2²⁷, which contain none of those integers.

| | product law | joint law |
|---|---|---|
| share of one stopping time in one window: mean error; correlation | 57%; 0.88 | 7.9%; 0.998 |
| heights of the 24 commonest peaks: mean error; worst | 17%; 69% | 2.2%; 5.0% |
| P(0), measured 0.0961 | 0.0767 | 0.1000 |
| P(19), measured 0.0412 | 0.0429 | 0.0424 |
| P(8), measured 0.0245 | 0.0285 | 0.0249 |
| P(84), measured 0.0175 | 0.0194 | 0.0168 |

Two further checks. With ρ taken from the same octave as the windows the peak heights come out to 0.6% (worst 1.5%). With ρ taken from integers four to ten times smaller still (2^23.7 to 2^25.3) the error is 5%: the density drifts slowly with size, because the spread of D grows like the square root of the size (10.4, 10.8 and 11.1 in the three ranges).

One detail matters when measuring ρ. The sample must be uniform in log n over a whole number of periods of 2 − log₂3. Otherwise some lattice positions are counted more often than others and every peak comes out about 4% too high.

Whether ρ, with D suitably rescaled, settles to a limit as the size grows is not addressed here. **Open.**

## The acoustic peaks

The Fourier transform of the stopping-time histogram of one window has sharp peaks at the frequencies j·log₃2 (mod 1). Their heights, averaged over the 64 windows:

| j | frequency (cycles per step) | measured | joint law | detuning density alone |
|---|---|---|---|---|
| 1 | 0.3691 | 0.920 | 0.920 | 0.914 |
| 2 | 0.2619 | 0.725 | 0.725 | 0.706 |
| 3 | 0.1072 | 0.514 | 0.515 | 0.487 |
| 4 | 0.4763 | 0.362 | 0.363 | 0.334 |
| 5 | 0.1546 | 0.272 | 0.274 | 0.248 |
| 6 | 0.2144 | 0.207 | 0.209 | 0.182 |
| 7 | 0.4165 | 0.141 | 0.144 | 0.109 |

The joint law, out of sample as above, gives all seven to within 0.003. The last column is |f̂(j·log₃2)|², the formula of my first write-up. It is the square of the average amplitude, and the measurement is the average of the squared amplitude, which also contains the scatter from window to window; that is why it falls short, more so for the weak peaks. (I first put that shortfall down to contamination from neighbouring peaks. That was wrong.)

This is a diffraction pattern, with one fundamental and its harmonics.

**The comparison with baryon acoustic oscillations — Analogy.** In cosmology a sound wave in the early plasma froze at one radius, so galaxies are slightly more likely to be about 150 megaparsecs apart, and the power spectrum shows a fundamental and its overtones. Here the frozen scale is log₂3: integers of one size are more likely to differ by 19 steps, or 38, or 57, and the spectrum shows the overtones of log₃2. The two share the mathematics of a preferred separation seen as harmonic peaks. They share nothing physical, and the Collatz comb has many preferred separations, one for every comma, where the cosmological one has a single scale.

## Controls

**The −1 test.** For 3x−1 the argument is the same with flattening instead of sharpening. In the basin of the cycle {1} the commonest differences are 0, 19, 27, 65, 38, 84, 46, 57: the same comma numbers. The detuning ranges are [−0.170, 0], [−0.117, 0] and [−0.062, 0] in the basins of 1, of the 5-cycle and of the 17-cycle. **The comb is sign-blind. It says nothing about whether orbits reach 1; it describes those that do.**

**The multiplier.** For 5x+1 an odd step is a major third instead of a fifth, and the comma is the diesis 128/125, by which three major thirds miss an octave. Among the 0.17% of n < 2²⁴ that reach 1 under 5x+1, take pairs within 1.1% of each other in size. 43% have equal stopping times, and the commonest differences are 21, 65, 137, 44, 51, 202 and 116 steps (6.6%, 4.6%, 4.0%, 3.2%, 2.5%, 1.9% and 1.7% each way). Every difference that occurs, up to the largest, 390, is a comma number of log₂5; the mass on every other difference is exactly zero, and on 19 it is zero. The comb belongs to the multiplier.

The 137 there is a coincidence worth knowing about: 5⁵⁹ is within 0.43% of 2¹³⁷. See [[Looking for 137]]. (The first version of the script stopped counting at 120 steps. That hid 17% of the pairs, the difference 137 among them, and overstated every other probability by a fifth. The independent review caught it.)

## What is new and what is not

The residue and its conjectured bound are Roosendaal's (**Known**); Luo, arXiv:2506.23070, studies the weak form and the resulting relation between O and the stopping time; Ruggiero (2019); OEIS A304174. The comb is a two-line corollary of the bound. Three searches (same-size differences 5, 8, 13; Pythagorean comma and Collatz; cut-and-project or three-gap for stopping times) found no statement of it, of the comma numbers, of the laws for the heights or of the diffraction pattern. It may be folklore. Conditional on the bound it is **Proved here**; unconditionally it is **Verified** for n < 2²⁸, on every pair within 1% (see above).

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m04_comma_comb.py
.venv/bin/python research/orbits-as-scales/scripts/m04b_multiplier_control.py
.venv/bin/python research/orbits-as-scales/scripts/m04c_joint_law.py         # 20 seconds once the sieve exists
.venv/bin/python research/orbits-as-scales/scripts/m04d_all_pairs.py         # every pair within 1%: four minutes on four cores
```

## Related

[[The Consonance Profile]] · [[Orbits as Melodies, Classes as Scales]] · [[Looking for 137]] · [[The Sphere of Fifths]] · [[00 Index]]
