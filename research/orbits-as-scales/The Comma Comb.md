---
tags: [music, commas, total-stopping-time, quasicrystal, acoustic-peaks]
status: verified
created: 2026-12-05
---

# The Comma Comb (M4)

**Question.** The Sphere of Fifths "reminds me of Baryonic Acoustic Oscillations". Is there an acoustic-peak structure in Collatz: a preferred separation, with harmonics?

**Answer.** Yes, in the total stopping times. Take all integers of one size. Their total stopping times do not fill a range; they sit on a comb, with gaps of 3, 5 and 8 steps only. Two such integers differ in stopping time by 0, or by a *comma number*: a number of steps k for which some number of fifths s nearly cancels it. (That is exact for equal sizes. A difference in size loosens it a little, by a known amount: among all 3.6 × 10¹³ pairs below 2²⁸ that agree in size to 0.1%, one further difference occurs, 155 steps.) The commonest differences are the best commas of music theory, in order: 19 steps (the Pythagorean comma), 38, 27, 46, 57, 8 (the limma), 65, 11 (the apotome), 84 (Mercator's comma). The Fourier transform of the comb has sharp peaks at the multiples of log₃2. The heights obey a scaling law: the comb at three quarters of the size is the same comb, two steps earlier, with the heights of the common peaks agreeing to about 1%. The error grows with the ratio of the two sizes, in a known direction.

Two things were added later. The positions of the teeth are exact, but their heights depend on how strictly "the same size" is meant: the share of pairs with equal stopping time keeps growing as the two sizes are brought closer, because close pairs have merged. And two numbers a fixed interval apart sit on the same comb, slid by that interval: a fifth apart they never take equally long, and a major third apart their commonest difference is the spelling of the third that misses by the schisma.

Scripts: `scripts/m04_comma_comb.py`, `scripts/m04b_multiplier_control.py`, `scripts/m04c_joint_law.py`, `scripts/m04d_all_pairs.py`, `scripts/m04e_interval_combs.py`, `scripts/m04f_unison_and_window.py`. Numbers: the JSON files of the same names in `results/`.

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

These heights belong to windows 0.1% wide. The positions of the teeth do not depend on the width of the window. The heights do, and the tooth at 0 most of all: see *The unison tooth counts merged pairs* below.

**Every pair, not a sample — Verified exhaustively below 2²⁸** (`scripts/m04d_all_pairs.py`).

| pairs a < b below 2²⁸ with | number of pairs | breaking the inequality above | differences that are not equal-size comma numbers |
|---|---|---|---|
| b ≤ 1.001·a | 3.6 × 10¹³ | none | 155 (17,412 pairs) |
| b ≤ 1.01·a | 3.6 × 10¹⁴ | none | 6 (221 pairs), 78, 155, 162, 239, 246, 330 |

That no pair breaks the inequality is not a separate finding. It follows from the bound on δ, which is verified for every n below 2²⁸. (The scan keeps only Δk, so what it tests directly is the weaker statement that some whole number of fifths fits.) What the scan adds is which of the allowed differences actually occur, and how often.

The extra differences are the ones for which some number of fifths misses by a hair more than 0.3256: 155 steps against 98 fifths misses by 0.3263, so it needs sizes more than 0.054% apart; 6 steps against 4 fifths misses by 0.3399 and needs 0.996%. So within 1% no two integers below 2²⁸ differ by 1, 2, 4, 7, 9, 10, 12, 15, 17 or 18 steps, and they differ by 6 in exactly 221 pairs. In every one of those the larger number is 993·2^j, the number with the largest detuning, and the smaller is a number with almost none. The smallest case is 32,217,481 (82 steps) and 32,538,624 = 993·2¹⁵ (76 steps), 0.997% apart.

(An earlier version of this note said that integers within 1% never differ by 6. That was wrong, and an independent review found the pair above. The inequality was right; I had dropped the size term from it.)

**The unison tooth counts merged pairs — Verified** (`scripts/m04f_unison_and_window.py`).

![[results/m04f_unison_and_window.png]]

How often do two integers of the same size take equally long? There is no single answer. It depends on how strictly "the same size" is meant, and it keeps growing as the two sizes are brought closer.

| two integers from one window near 2²⁷, window width | 1% | 0.3% | 0.1% | 0.02% | 0.005% | 0.001% |
|---|---|---|---|---|---|---|
| equal stopping time | 6.7% | 7.9% | 9.5% | 12.2% | 14.9% | 18.6% |
| differ by 19 steps, each sign | 4.4% | 4.2% | 4.2% | 4.2% | 4.0% | 3.7% |

| two 100-bit numbers n and n + d, with d/n about | 10⁻² | 10⁻³ | 10⁻⁴ | 10⁻⁶ | 10⁻⁸ | 10⁻¹⁰ | 10⁻¹² | 10⁻¹⁵ |
|---|---|---|---|---|---|---|---|---|
| equal stopping time | 2.7% | 3.7% | 4.4% | 7.6% | 9.8% | 12.4% | 14.8% | 18.8% |

(20,000 pairs per column, ±0.1 to 0.3.) In the second table the two numbers are 2⁵⁰ apart even in the last column. So this is not about neighbouring integers. It is about the ratio of the two sizes. The other teeth lose what the unison gains and keep their proportions to within about 10% (middle panel).

**Why.** Suppose the orbits of n and n′ both pass through a value v, after t and t′ steps with o and o′ odd ones. Then exactly

    log₂(n′/n) = (t′ − t) − (o′ − o)·log₂3 + (δ − δ′),

where δ and δ′ are the detunings each orbit picks up before v. They are small when v is large: of the order of 1/v. If the two sizes are closer than the miss of any comma the orbits have room for, the right side can only be that small with t′ = t and o′ = o. The two numbers then reach v together and are one orbit from there on, so their stopping times are equal. And they can only have met at v if their sizes differ by no more than δ − δ′. So:

- two numbers whose sizes differ by the fraction ε can have merged at any value up to the order of 1/ε, and not above;
- every factor of ten in that value contributes about the same share of merged pairs (right panel);
- so the unison tooth grows like the logarithm of 1/ε.

Checked on the 160,000 pairs of the second table. Every pair with equal stopping times first met at the same step in both orbits. For ε = 10⁻¹⁵ the first shared value is spread over every power of ten from 10 to 10¹⁶, between 0.7% and 2.1% of all pairs in each. The largest first shared value in any column is 240/ε. No pair with unequal stopping times shares a value of 10⁵ or more, at any ε.

The growth is measured over thirteen powers of ten and shows no sign of levelling off. Whether it goes on for ever is **open**; for numbers of a fixed size it must stop at ε = 1/n.

This is the merging of [[Coalescence and the Pair Chain]], seen in relative size. There the two integers were a fixed distance apart; here what counts is the ratio. Like the comb it is sign-blind.

**The detuning has a fixed shape.** The density of δ is lumpy, the same at every size (L¹ distance 0.006 between neighbouring octaves), with mean 0.221. 6.2% of integers have δ below 0.0146 and the rest have δ above 0.0931: those 6.2% never pass through 5, and passing through 5 alone costs log₂(16/15) = 0.0931. Below 2²⁸ the only integers in between are 21·2^j (δ = 0.0227) and 75·2^j (δ = 0.0163), which also miss 5. (An earlier version said there were none in between.)

## Two numbers an interval apart: the comb slides — Verified, every m with p·m < 2²⁸

Script: `scripts/m04e_interval_combs.py`. Numbers: `results/m04e_interval_combs.json`.

![[results/m04e_interval_combs.png]]

The inequality does not need the two integers to be the same size. Take a = q·m and b = p·m, an interval p/q apart. With k the difference of their stopping times and s the difference of their odd steps (a's minus b's),

    k − s·log₂3 + log₂(p/q) = δ(q·m) − δ(p·m),    so    |k − s·log₂3 + log₂(p/q)| ≤ 0.3256.

Read as music: the interval p/q is s fifths up and k octaves down, plus a remainder of at most 391 cents. Each tooth of the comb is one way of spelling the interval with fifths and octaves, and the remainder is the comma by which that spelling misses. Call it the *lag*.

For fifteen intervals, on every m with p·m < 2²⁸ (1.1 to 89 million pairs each): the identity holds for every pair, no difference falls outside the slid comb, and every allowed difference between −9 and 9 occurs.

| interval | pair | allowed differences from −9 to 9 | tallest tooth: steps, fifths | its lag (cents) | share | control |
|---|---|---|---|---|---|---|
| fifth 3/2 | 2m, 3m | −7, −4, −2, 1, 4, 6, 9 | 1, 1 | 0 | 39.6% | 12.5% |
| fourth 4/3 | 3m, 4m | −7, −5, −2, 1, 3, 6, 9 | −2, −1 | 0 | 39.4% | 12.8% |
| whole tone 9/8 | 8m, 9m | −8, −5, −2, 0, 3, 6, 8 | 3, 2 | 0 | 23.6% | 12.2% |
| Pythagorean sixth 27/16 | 16m, 27m | −9, −7, −4, −1, 1, 4, 7, 9 | 4, 3 | 0 | 17.3% | 11.2% |
| Pythagorean third 81/64 | 64m, 81m | −8, −7, −5, −2, 1, 3, 6, 9 | 6, 4 | 0 | 11.4% | 9.7% |
| Pythagorean seventh 243/128 | 128m, 243m | −9, −7, −6, −4, −1, 2, 4, 7 | 7, 5 | 0 | 8.4% | 7.9% |
| major third 5/4 | 4m, 5m | −8, −5, −2, 0, 1, 3, 6, 9 | −13, −8 | +1.95 | 7.47% | 7.47% |
| minor third 6/5 | 5m, 6m | −8, −5, −2, 0, 1, 3, 6, 9 | 14, 9 | −1.95 | 7.07% | 7.05% |
| major sixth 5/3 | 3m, 5m | −7, −4, −2, −1, 1, 4, 7, 9 | −15, −9 | +1.95 | 7.02% | 7.01% |
| semitone 16/15 | 15m, 16m | −8, −5, −3, −2, 0, 3, 6, 8 | 11, 7 | −1.95 | 7.86% | 7.83% |
| syntonic comma 81/80 | 80m, 81m | −8, −5, −3, 0, 3, 5, 6, 8 | 19, 12 | −1.95 | 5.40% | 5.46% |
| harmonic seventh 7/4 | 4m, 7m | −9, −7, −4, −1, 1, 4, 7, 9 | −23, −14 | −3.80 | 6.72% | 6.54% |
| septimal third 7/6 | 6m, 7m | −8, −5, −2, 0, 3, 6, 8, 9 | −24, −15 | −3.80 | 6.19% | 6.04% |
| eleventh harmonic 11/8 | 8m, 11m | −7, −5, −2, 1, 3, 4, 6, 9 | −29, −18 | −13.5 | 5.19% | 5.18% |
| thirteenth harmonic 13/8 | 8m, 13m | −7, −4, −2, −1, 1, 4, 7, 9 | −7, −4 | +48.4 | 5.16% | 5.13% |

(Shares are over the top two octaves of m. The control replaces the larger number p·m by p·m′, where m′ is another integer from the same 0.02% window as m.)

**1. The comb slides.** A fifth apart, 0 is outside the window: 2m and 3m never take the same number of steps, and neither do 3m and 4m. A major third apart the steps can differ by 1, which never happens between numbers of the same size.

**2. Thirds land on the schisma.** 5 is not a power of 3 over a power of 2, so the comb of a major third has no tooth with lag 0. Its tallest tooth is the spelling that comes closest: eight fifths down, 8192/6561, which falls short of 5/4 by the schisma, 32805/32768 = 1.95 cents. The next is four fifths up, 81/64, which overshoots by the syntonic comma, 81/80 = 21.5 cents. The two after that miss by 25.4 and 45.0 cents: one Pythagorean comma further out on each side. So the three classical commas are the layout of this comb: its two tallest teeth are a schisma flat and a syntonic comma sharp of the just third, and schisma + syntonic comma = Pythagorean comma is the distance between them. Every interval with a 5 in it has the schisma tooth as its tallest. For 7 the tallest tooth is fourteen fifths, off by the septimal schisma (3.8 cents), and the next is two fifths, 16/9, off by the septimal comma 64/63 (27.3 cents). 13 has no close short spelling; its tallest tooth misses by 48 cents. That the tallest tooth is a spelling both short and close is what the peak-height law below says, read for an interval.

**3. The map hears stacks of fifths.** For the six stacks of fifths the true pair stands far above the control on one tooth, the one with lag 0: 39.6% against 12.5% for one fifth, 23.6% against 12.2% for two, then 17.3 against 11.2, 11.4 against 9.7 and 8.4 against 7.9. On that tooth m and 3^j·m take equally long, once the octaves are allowed for: it is the merging of [[The Fifth as a Pair Chain]]. (The control's own level, 12.5%, is the unison tooth of same-size numbers at that window width.) For the nine other intervals the tallest tooth of the true pair is within 3% of the control's, and equal to it for the major third.

The control has two flaws, and they pull in opposite directions. Its size ratio is off by up to the width of the window, which blurs the fine structure of the heights. And m′ is close enough to m to have merged with it sometimes, which makes the control resemble the true pair. Narrowing the window from 0.2% to 0.0003% brings the total variation between the true comb and the control from 0.021 down to 0.003 for the major third, against 0.001 between two controls, and from 0.021 to 0.010 for the harmonic seventh. So most of the difference at 0.02% is blur. What remains is a small real dependence: 0.3% of pairs for 5 and 1.0% for 7. For 7 it shows on the tallest tooth, which stays about 3% above the control at widths of 0.02% and below. (At the narrowest width the stand-in takes exactly as long as the number it replaces in 22% of pairs, so these are, if anything, underestimates.)

Part of it, at least for 7, is something the comb does not see. m and p·m share their low binary digits, and those decide the first steps of both orbits. Over the first 14 steps the numbers of odd steps of m and of 7m have correlation +0.25, and of m and 5m +0.09 (exact, over all residues mod 2¹⁴; for 11 it is −0.06 and for 13 +0.11). If the stand-in m′ is also made to agree with m in its last six binary digits, what is left for 7 halves, from 1.07% to 0.51% at a width of 0.002%. For 5 it does not move: 0.40% and 0.38%. So for 7 at least half of the leftover is this shared beginning. That is an effect of the octave, not of the interval. For 5 I have not found the cause.

This is the comb's version of "the map hears fifths and octaves and is deaf to thirds" in [[The Consonance Profile]], and the rule there for equal stopping times is the case k = 0 here. Like the comb it is sign-blind.

## How tall each peak is — Verified: a scaling law, good to a few percent

![[results/m04c_joint_law.png]]

**First attempt: the detuning alone.** Suppose the detuning is independent of how many odd steps the orbit takes. Then the share of integers of one size with a given stopping time is (a smooth envelope) × f(δ), where f is the density of the detuning and δ is where that lattice point sits in the strip; and a comma is common in proportion to A(κ), the overlap of f with itself slid by the comma's size κ. This *product law* has the right shape and the wrong heights. It misses the share of a single stopping time in a single window by 57% on average (correlation 0.88) and the heights of the 24 commonest peaks by 14%. (My first write-up quoted a correlation of 0.98 for it. That was after averaging in bins of the detuning, which hides the problem.)

**What was missing: the endgame.** Write D = 2o − k, the number of fifths minus the number of octaves. The detuning is made almost entirely by the last few odd numbers of an orbit, and those same last steps are part of D. So the two are tied together:

- 6.2% of integers never pass through 5; 99% of those end through 85 or 341 instead. They have δ below 0.023, and a D that is 7.3 below the average, which makes them about **30 steps quicker** than other integers of the same size.
- Over all integers the correlation between D and δ is 0.16. Across bands of δ the mean of D runs from 9 below the average to 5 above it (left panel; the spread of D is 11).

**The corrected law.** From the identity above, log₂n = o·(2 − log₂3) − D − δ. So at a fixed size L, an integer D can occur with exactly one detuning,

    δ_D(L) = −(D + L)  mod (2 − log₂3),

and only if that is at most 0.3256. Let ρ(D, δ) be the joint density of D and δ over a range of sizes. Then at size L

    P(D) = (2 − log₂3) · ρ(D, δ_D(L)).

In words: the comb at one size is a two-dimensional density, sliced along a lattice. This is the cut-and-project picture with a weighted window in place of a sharp strip.

**The same law without ρ.** 2 − log₂3 is log₂(4/3). So the sizes at which a given D sits at the same detuning are L, L less one factor of 4/3, L less two factors, and so on, and at each of them the stopping time is 2 smaller than at the one before. The law therefore says

    the comb of a window  =  the comb of the same window scaled by 3/4, moved up by two steps.

The second independent review found this form. It needs no ρ and no bins, and it shows what kind of law this is. It is a **scaling law**: it does not derive the heights, it carries them from one size to another. Nor are the two windows independent. The integers ≡ 1 mod 4, a quarter of the window, land in the scaled window after two steps of the map (n → (3n + 1)/4), and they make up a third of it.

**The test, one scaling at a time.** Each of the 64 windows above 2²⁷ is compared with one copy of itself, t factors of 3/4 smaller.

| the copy's size, as a fraction of the window's | 0.75 | 0.56 | 0.42 | 0.32 | 0.18 | 0.10 | 0.03 |
|---|---|---|---|---|---|---|---|
| heights of the 24 commonest differences: mean error (worst) | 0.8% (2.6%) | 1.6% (5.2%) | 2.4% (7.8%) | 3.2% (10%) | 4.9% (15%) | 6.6% (21%) | 10% (31%) |
| all 47 differences commoner than 0.001: mean error (worst) | 1.3% (5.3%) | 2.6% (10%) | 4.0% (15%) | 5.4% (19%) | 8.2% (29%) | 11% (37%) | 17% (53%) |
| single stopping times holding over 1% of a window: mean error | 2.0% | 3.9% | 5.9% | 8.1% | 13% | 17% | 28% |

The error grows in proportion to the number of scalings, 0.8% for each on the common peaks. It is systematic, and its direction is known. The comb widens slowly as the size grows (the spread of D is 10.4, 10.8 and 11.1 in three successive ranges), so a copy taken from smaller integers is too narrow: the near peaks come out too high and the far ones too low (right panel).

**The test with ρ.** ρ was measured on the 92 million integers between 2^25.34 and 2^27. For each window that range holds four copies, between 0.18 and 0.75 of its size, and ρ is their average. It was used to predict the 64 windows, which contain none of those integers.

| | product law | joint law, ρ in bins | joint law, no bins |
|---|---|---|---|
| single stopping times holding over 1% of a window (1,022 of them): mean error; correlation | 57%; 0.88 | 7.9%; 0.998 | 6.4%; 0.999 |
| heights of the 24 commonest differences: mean error; worst | 14%; 44% | 2.5%; 8.3% | 2.5%; 8.0% |
| all 47 differences commoner than 0.001: mean error; worst | 26%; 78% | 4.3%; 16% | 4.3%; 15% |
| P(0), measured 0.0961 | 0.0767 | 0.1000 | 0.1009 |
| P(19), measured 0.0412 | 0.0429 | 0.0424 | 0.0419 |
| P(8), measured 0.0245 | 0.0285 | 0.0249 | 0.0248 |
| P(84), measured 0.0175 | 0.0194 | 0.0168 | 0.0168 |

The joint law is 5% too high at 0 and too low further out: by 4% at 84 steps, 8% at 122, 10% at 141, 15% at 168. With ρ taken from integers four to ten times smaller still (2^23.7 to 2^25.3) the 24 commonest peaks are off by 5.9% (worst 18%).

Two statements in earlier versions of this section were wrong, and the second review caught both.

1. "The 24 commonest peaks: 2.2%, worst 5.0%." Those were the 24 commonest differences *of at most 95 steps*. The script stopped there. It left out 103, 111 and 122 steps, which are among the 24 commonest and among the worst predicted. And the 7.9% for single stopping times covers only those that hold more than 1% of a window; over 0.1% it is 13%.
2. "With ρ from the same octave as the windows: 0.6%." That range contains the windows themselves. The figure measured the binning and nothing else.

One detail matters when measuring ρ. The sample must be uniform in log n over a whole number of factors of 4/3. Otherwise some lattice positions are counted more often than others and the heights shift by several percent, in a direction that depends on the range: between 3% too low and 7% too high, on average, for four ranges tried. (I had written "about 4% too high". That was one range.)

**The law does not depend on the width of the window.** The copy has the same relative width as the window, so it follows the unison tooth as that grows (*The unison tooth counts merged pairs*, above). At widths of 1%, 0.1%, 0.01% and 0.001% the unison is 6.7%, 9.4%, 13.5% and 18.4% in the window and 6.8%, 9.6%, 13.7% and 18.8% in its 3/4 copy: higher by 1.2% to 2.3% of itself each time, the same slow drift. In the ρ form this is hidden. The merged pairs are fine structure in ρ, lumps about 1/v wide just above the detuning of every value v, and ρ would have to be binned more finely than the window is wide to follow them.

Two things are **open**. Whether the comb, with D suitably rescaled, settles to a limit shape as the size grows. And whether correcting the copy for the slow widening removes most of the remaining error; that is the obvious next step and I have not taken it.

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

The joint law, with ρ from the smaller integers as above, gives all seven to within 0.003. The last column is |f̂(j·log₃2)|², the formula of my first write-up. It is the square of the average amplitude, and the measurement is the average of the squared amplitude, which also contains the scatter from window to window; that is why it falls short, more so for the weak peaks. (I first put that shortfall down to contamination from neighbouring peaks. That was wrong.)

This is a diffraction pattern, with one fundamental and its harmonics.

**The comparison with baryon acoustic oscillations — Analogy.** In cosmology a sound wave in the early plasma froze at one radius, so galaxies are slightly more likely to be about 150 megaparsecs apart, and the power spectrum shows a fundamental and its overtones. Here the frozen scale is log₂3: integers of one size are more likely to differ by 19 steps, or 38, or 57, and the spectrum shows the overtones of log₃2. The two share the mathematics of a preferred separation seen as harmonic peaks. They share nothing physical, and the Collatz comb has many preferred separations, one for every comma, where the cosmological one has a single scale.

## Controls

**The −1 test.** For 3x−1 the argument is the same with flattening instead of sharpening. In the basin of the cycle {1} the commonest differences are 0, 19, 27, 65, 38, 84, 46, 57: the same comma numbers. The detuning ranges are [−0.170, 0], [−0.117, 0] and [−0.062, 0] in the basins of 1, of the 5-cycle and of the 17-cycle. **The comb is sign-blind. It says nothing about whether orbits reach 1; it describes those that do.**

**The multiplier.** For 5x+1 an odd step is a major third instead of a fifth, and the comma is the diesis 128/125, by which three major thirds miss an octave. Among the 0.17% of n < 2²⁴ that reach 1 under 5x+1, take pairs within 1.1% of each other in size. 43% have equal stopping times, and the commonest differences are 21, 65, 137, 44, 51, 202 and 116 steps (6.6%, 4.6%, 4.0%, 3.2%, 2.5%, 1.9% and 1.7% each way). Every difference that occurs, up to the largest, 390, is a comma number of log₂5; the mass on every other difference is exactly zero, and on 19 it is zero. The comb belongs to the multiplier.

The 137 there is a coincidence worth knowing about: 5⁵⁹ is within 0.43% of 2¹³⁷. See [[Looking for 137]]. (The first version of the script stopped counting at 120 steps. That hid 17% of the pairs, the difference 137 among them, and overstated every other probability by a fifth. The independent review caught it.)

## What is new and what is not

The residue and its conjectured bound are Roosendaal's (**Known**); Luo, arXiv:2506.23070, studies the weak form and the resulting relation between O and the stopping time; Ruggiero (2019); OEIS A304174. The comb is a two-line corollary of the bound. Three searches (same-size differences 5, 8, 13; Pythagorean comma and Collatz; cut-and-project or three-gap for stopping times) found no statement of it, of the comma numbers, of the scaling law for the heights or of the diffraction pattern. I have not searched for the comb of an interval or for the growth of the unison tooth; treat their novelty as unverified. It may all be folklore. Conditional on the bound the comb is **Proved here**; unconditionally it is **Verified** for n < 2²⁸, on every pair within 1% (see above).

**Reviewed.** A second independent review recomputed three sections with its own code and its own table of stopping times: *Every pair, not a sample* (reproduced exactly, pair counts included), *How tall each peak is* and *The acoustic peaks* (every table entry reproduced; two summary claims were wrong and are corrected above). The interval combs and the unison tooth were written after that review began and have not been independently checked.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m04_comma_comb.py
.venv/bin/python research/orbits-as-scales/scripts/m04b_multiplier_control.py
.venv/bin/python research/orbits-as-scales/scripts/m04c_joint_law.py         # about a minute once the sieve exists
.venv/bin/python research/orbits-as-scales/scripts/m04d_all_pairs.py         # every pair within 1%: four minutes on four cores
.venv/bin/python research/orbits-as-scales/scripts/m04e_interval_combs.py    # fifteen intervals, every m: seven minutes
.venv/bin/python research/orbits-as-scales/scripts/m04f_unison_and_window.py # under a minute
```

## Related

[[The Consonance Profile]] · [[The Fifth as a Pair Chain]] · [[Coalescence and the Pair Chain]] · [[Orbits as Melodies, Classes as Scales]] · [[Looking for 137]] · [[The Sphere of Fifths]] · [[00 Index]]
