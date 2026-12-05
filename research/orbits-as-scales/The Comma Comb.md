---
tags: [music, commas, total-stopping-time, quasicrystal, acoustic-peaks]
status: verified
created: 2026-12-05
---

# The Comma Comb (M4)

**Question.** The Sphere of Fifths "reminds me of Baryonic Acoustic Oscillations". Is there an acoustic-peak structure in Collatz: a preferred separation, with harmonics?

**Answer.** Yes, in the total stopping times. Take all integers of one size. Their total stopping times do not fill a range; they sit on a comb, with gaps of 3, 5 and 8 steps only. Two such integers differ in stopping time by 0, or by a *comma number*: a number of steps k for which some number of fifths s nearly cancels it. The commonest differences are the best commas of music theory, in order: 19 steps (the Pythagorean comma), 38, 27, 46, 57, 8 (the limma), 65, 11 (the apotome), 84 (Mercator's comma). The Fourier transform of the comb has sharp peaks at the multiples of log₃2.

Scripts: `scripts/m04_comma_comb.py`, `scripts/m04b_multiplier_control.py`. Numbers: `results/m04_comma_comb.json`, `results/m04b_multiplier_control.json`.

![[results/m04_comma_comb.png]]

## Where the comb comes from — Proved here, given one bound

Let n reach 1 in k Terras steps, o of them odd. Each odd step multiplies by (3/2)(1 + 1/(3x)) and each even step by 1/2, so

    k − o·log₂3 − log₂n = δ(n),    δ(n) = Σ over odd x on the orbit of log₂(1 + 1/(3x)).

δ(n) is the total detuning of the melody ([[Orbits as Melodies, Classes as Scales]]); 2^δ is Roosendaal's residue. It is positive, and Roosendaal's strong residue conjecture says it never exceeds its value at n = 993:

    0 ≤ δ(n) ≤ 0.325550.

**Verified** here for every n < 2²⁸ (maximum at 993, as conjectured). Given the bound, the rest is two lines:

- **At a fixed size L = log₂n**, the pair (k, o) must be an integer point with 0 ≤ k − o·log₂3 − L ≤ 0.3256. That is a strip of irrational slope cutting through the integer lattice: a cut-and-project set, the construction behind quasicrystals. Only 20.5% of all k are allowed, and by the three-gap theorem the gaps between allowed values are 3, 5 and 8 (that is 5, 8 and 13 steps of the original 3x+1 map).
- **For two integers of the same size**, subtracting gives |Δk − Δo·log₂3| ≤ 0.3256. So Δk must be a comma number: 0, 3, 5, 8, 11, 13, 14, 16, 19, 22, 24, 27, 30, …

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

99.42% of all pairs differ by a comma number up to 174. The mass on every other difference below 174 is **exactly zero**. Given the bound this is forced for every pair, not only the sampled windows: no two integers below 2²⁸ whose sizes agree to within 1% differ by 1, 2, 4, 6, 7, 9, 10, 12, 15, 17 or 18 steps.

**The detuning has a fixed shape.** The density of δ is lumpy, the same at every size (L¹ distance 0.006 between neighbouring octaves), with mean 0.221. 6.2% of integers have δ below 0.02 and none lie between 0.02 and 0.093: those 6.2% never pass through 5, and passing through 5 alone costs log₂(16/15) = 0.0931.

## How tall each peak is — approximate

Two laws with no free parameter:

- **One number.** P(o odd steps) = (smooth envelope) × f(δ_o), where f is the density of the detuning and δ_o is where the lattice point sits in the strip. Correlation with the data: 0.982.
- **Two numbers.** P(difference of s fifths) = (envelope of the difference) × A(κ_s), where A is the autocorrelation of f and κ_s = k − s·log₂3 is the size of the comma. One curve explains all the peaks (bottom left of the figure): a comma is common in proportion to how much of the strip survives when it is slid by the comma's size.

The second law is only roughly right: R² = 0.87, typical error 15%. It predicts P(0) = 0.084 against 0.096 measured, P(19) = 0.0407 against 0.0412, P(84) = 0.0208 against 0.0175. I tried a Gaussian and an empirical envelope; neither closes the gap. The likely cause is that it treats the detuning as independent of the number of odd steps. **Open.**

## The acoustic peaks

The Fourier transform of the stopping-time histogram of one window has sharp peaks at the frequencies j·log₃2 (mod 1), with heights |f̂(j·log₃2)|² fixed by the detuning density:

| j | frequency (cycles per step) | predicted | measured |
|---|---|---|---|
| 1 | 0.3691 | 0.914 | 0.920 |
| 2 | 0.2619 | 0.707 | 0.725 |
| 3 | 0.1072 | 0.488 | 0.514 |
| 4 | 0.4763 | 0.335 | 0.362 |
| 5 | 0.1546 | 0.248 | 0.272 |
| 6 | 0.2144 | 0.182 | 0.207 |
| 7 | 0.4165 | 0.109 | 0.141 |

(The weak peaks from j = 7 on are contaminated by their neighbours.) This is a diffraction pattern, with one fundamental and its harmonics.

**The comparison with baryon acoustic oscillations — Analogy.** In cosmology a sound wave in the early plasma froze at one radius, so galaxies are slightly more likely to be about 150 megaparsecs apart, and the power spectrum shows a fundamental and its overtones. Here the frozen scale is log₂3: integers of one size are more likely to differ by 19 steps, or 38, or 57, and the spectrum shows the overtones of log₃2. The two share the mathematics of a preferred separation seen as harmonic peaks. They share nothing physical, and the Collatz comb has many preferred separations, one for every comma, where the cosmological one has a single scale.

## Controls

**The −1 test.** For 3x−1 the argument is the same with flattening instead of sharpening. In the basin of the cycle {1} the commonest differences are 0, 19, 27, 65, 38, 84, 46, 57: the same comma numbers. The detuning ranges are [−0.170, 0], [−0.117, 0] and [−0.062, 0] in the basins of 1, of the 5-cycle and of the 17-cycle. **The comb is sign-blind. It says nothing about whether orbits reach 1; it describes those that do.**

**The multiplier.** For 5x+1 an odd step is a major third instead of a fifth, and the comma is the diesis 128/125, by which three major thirds miss an octave. Among the 0.17% of n < 2²⁴ that reach 1 under 5x+1, same-size integers differ by 0, 21, 65, 44, 51, 116, 86, 72, 93 or 7 steps, all of them comma numbers of log₂5; the mass on every other difference is exactly zero, and on 19 it is zero. The comb belongs to the multiplier.

## What is new and what is not

The residue and its conjectured bound are Roosendaal's (**Known**); Luo, arXiv:2506.23070, studies the weak form and the resulting relation between O and the stopping time; Ruggiero (2019); OEIS A304174. The comb is a two-line corollary of the bound. Three searches (same-size differences 5, 8, 13; Pythagorean comma and Collatz; cut-and-project or three-gap for stopping times) found no statement of it, of the comma numbers, of the pair law or of the diffraction pattern. It may be folklore. Conditional on the bound it is **Proved here**; unconditionally it is **Verified** for n < 2²⁸.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m04_comma_comb.py
.venv/bin/python research/orbits-as-scales/scripts/m04b_multiplier_control.py
```

## Related

[[The Consonance Profile]] · [[Orbits as Melodies, Classes as Scales]] · [[Looking for 137]] · [[The Sphere of Fifths]] · [[00 Index]]
