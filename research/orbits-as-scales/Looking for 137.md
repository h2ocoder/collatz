---
tags: [fine-structure-constant, numerology, look-elsewhere, commas]
status: verified
created: 2026-12-05
---

# Looking for 137 (M6)

**Question.** "It would be cool if we could look for 1/137 (the fine structure constant), maybe by analyzing dark matter and its apparent weakening."

**Answer.** I looked, with controls. No Collatz constant matches 1/137.036 better than chance would. The *integer* 137 does appear, structurally: it is the number of 3x+1 steps in Mercator's comma, the tightest almost-closed loop shorter than 791 steps. That is a fact about log₂3 and has no known link to physics. Something does weaken with scale in Collatz, slowly and as a power law, and it is described at the end.

Script: `scripts/m06_alpha_search.py`. Numbers: `results/m06_alpha_search.json`.

![[results/m06_alpha_search.png]]

## The rule of the search

The fine structure constant is measured to eleven digits: 1/α = 137.035999177(21) (CODATA 2022). Any large family of "natural" numbers will contain something near any target. So every family below was also tested against thousands of control targets, random numbers of the same general size, and a hit counts only if the controls rarely do as well.

## Three families — Verified null

| family | members | best match | off by | controls doing at least as well |
|---|---|---|---|---|
| A. exact probabilities: the share of integers in each dropping class, and the share not yet dropped after k steps | 150 | class s = 7: 30/4096 = 1/136.53 | 0.37% | 9.7% |
| B. closed forms (p/q)·b₁^e₁·b₂^e₂ in the constants of the problem (log₂3, ln 2, ln 3, μ, the residue bound, …) | 124,124 | (5/7)·(ln 2)²/γ² = 137.028 | 0.0055% | 16.9% |
| C. 137 + m × (a comma), m ≤ 24 | 288 | 137 + (46 − 29·log₂3) = 137.036087 | 0.000064% | 12.1% |

In words: in every family, between one control in six and one in ten is matched as well as 1/137 is. Nothing here is evidence of anything.

**Family A.** The two nearest are the densities of classes s = 7 and s = 10: one integer in 136.53 and one in 137.68. They bracket 137.036 and miss it by a third and a half of a percent. The share of integers not yet dropped passes 1/137 between step 36 (1/130.2) and step 37 (1/142.1) without stopping there.

**Family C deserves a careful statement, because it looks striking.**

    137 + (46 − 29·log₂3) = 137.0360875        1/α = 137.0359992

The integer part is 84 + 53, the length of Mercator's comma. The correction is the comma of 29 fifths against 46 octaves. They agree to 0.64 parts per million. A second one, 137 + 12 × (53·log₂3 − 84) = 137.03615, agrees to 1.1 parts per million. Three reasons this is **Numerology**:

1. **It is excluded by measurement.** The difference is 4,200 times the experimental uncertainty (7,200 for the second).
2. **It is not rare.** There are 288 corrections of the form m × comma. A random fractional part between 0 and 0.1 is matched this closely by one of them 12% of the time (3% for a random fraction between 0 and 1).
3. **The family was chosen after seeing 137.** I noticed 84 + 53 = 137 first and then asked what could supply 0.036. The honest look-elsewhere factor is larger than the 12% above, by an amount I cannot compute.

There is a history of this. Eddington argued that 1/α was exactly 136, and then exactly 137. And 1/α is not a fixed number: it runs with energy, to about 128 at the mass of the Z boson. A formula for "137.036" would have to explain why the low-energy value is the special one.

## Where the integer 137 does appear — Known mathematics, verified

- **137 = 84 + 53.** 53 fifths exceed 31 octaves by Mercator's comma, 3⁵³/2⁸⁴ = 1.00209, or 3.6 cents. In Collatz terms: 53 triplings and 84 halvings, 137 steps of the original map, return a large number to within 0.21% of itself.
- **It is the tightest almost-closed loop shorter than 791 steps** (the next record is 485 halvings and 306 triplings). See [[Closed Timelike Curves]].
- **It is one of the commonest gaps between integers of the same size.** At 27 bits, 1.75% of pairs differ by exactly +137 steps and 1.75% by −137; that is the ninth commonest non-zero difference. See [[The Comma Comb]].
- It is the only comma with 137 steps.
- **A second 137, from a different map and for a different reason.** Under 5x+1 the commonest gaps between same-size integers are 21, 65 and then **137** steps (4.0% of pairs each way; [[The Comma Comb]], multiplier control). The cause is that 5⁵⁹ is within 0.43% of 2¹³⁷. This 137 counts steps of the shortcut map, the one above counts steps of the original 3x+1 map, and the two have nothing to do with each other. With two maps and two ways of counting steps there were four chances for a 137 to turn up, and it turned up twice. That is the look-elsewhere effect in miniature, and a reason to give the first one no weight either.

The reason is that 53 is a denominator of a convergent of log₂(3/2): the same reason a 53-note keyboard plays nearly pure fifths. That the sum 84 + 53 lands on the integer part of 1/α is a coincidence of the same kind as 31 = 19 + 12 being a Mersenne prime.

## "Dark matter and its apparent weakening"

I am not sure which result you had in mind. The recent claim I know of is from the DESI galaxy survey (2024–25): its baryon-acoustic-oscillation measurements favour dark *energy* that weakens over time, at a significance that is still debated. Nothing in Collatz computes a cosmological parameter. What I can offer is the list of things that weaken with scale here, and how.

**The unmerged share of a fifth.** Take m and 3m ([[The Consonance Profile]]). Some pairs fall into step: from some point on their orbits coincide and they reach 1 together. That is visible, shared history. The others reach 1 at different times and are still tied by the comb: their stopping times differ by a comma number. Call the second kind dark. Its share falls with the size of m:

| bits | 24 | 32 | 48 | 64 | 96 | 128 | 192 | 256 | 384 | 512 |
|---|---|---|---|---|---|---|---|---|---|---|
| unmerged share | 0.608 | 0.580 | 0.515 | 0.477 | 0.438 | 0.394 | 0.334 | 0.309 | 0.282 | 0.256 |

That is a power law with exponent −0.29 over this range (**Verified**). It is the early slope. [[The Fifth as a Pair Chain]] carries the measurement to 16,384 bits and predicts every value from one Markov chain: the dark share is 0.098 at 4,096 bits and 0.050 at 16,384, and from somewhere between 4,000 and 8,000 bits on it follows **6.4/√bits** (**Verified** to 32,768 bits in the chain and, within sampling error, on integers to 16,384 bits; the law in the limit is a **Conjecture**). So the weakening is a square-root law in the bit length, that is, in the logarithm of the size. Meanwhile the correlation of the fifth rises by 0.086 for every doubling of the bit length up to 512 bits: it runs with the logarithm of the scale, as a coupling constant does. That last comparison is an **Analogy** and nothing more.

**The share not yet dropped.** After k steps the share of integers that have not yet fallen below their start is 2.6% at k = 20, 0.38% at k = 46 and 0.056% at k = 84. It decays like 2^(−0.05004·k) times a power of k (**Known**; the exponent is 1 minus the binary entropy of log₃2), so it halves every 20 steps in the long run. Fitted between k = 60 and 140 the rate is 0.069 per step, the difference being the power of k.

Neither of these has anything to do with 1/137.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m06_alpha_search.py
```

It reads the results of m01, m03 and m04, so run those first.

## Related

[[The Comma Comb]] · [[Closed Timelike Curves]] · [[The Consonance Profile]] · [[The Fifth as a Pair Chain]] · [[00 Index]]
