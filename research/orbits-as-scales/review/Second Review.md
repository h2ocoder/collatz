---
tags: [review, pair-chain, comma-comb]
status: record
created: 2026-12-05
---

# Second Review

A second agent was given [[The Fifth as a Pair Chain]], three sections of [[The Comma Comb]] (*Every pair, not a sample*, *How tall each peak is*, *The acoustic peaks*) and the two scripts. It was told to treat every number as an unverified assertion and to recompute everything with its own code, written from the definitions. It did not see my reasoning. Its report is reproduced below exactly as it came back.

Its code, logs and results are in `review/second/` (the report's sections 2 and 11 give paths in its own working folder; these are copies). To re-run it, start with `t_tables_pairs.py`, which builds the tables the others load, and run each script from inside that folder. About ten minutes in all. Two of its scripts read `stop_28.npz` from the cache of this folder's scripts, only to compare its tables with mine.

## What I did with it

I recomputed each point it raised with my own code before changing anything. Every one held. The notes it reviewed have since been corrected, so the report describes them as they were, not as they are.

| its finding (section 9 of the report) | my check | what changed |
|---|---|---|
| 1. The "24 commonest peaks" were the 24 commonest of at most 95 steps; the tooth error covered only teeth above 1% of a window; the summary "to about 2%" was not supported | The same three differences (103, 111, 122) are missing from the scored set. On the true 24: 2.5%, worst 8.0% without bins, 8.3% with | `m04c_joint_law.py` now scores three named sets and three tooth thresholds. The section of M4 is rewritten around the scaling form |
| 2. Pair chain: the bias at 64 bits is 0.011, not 0.008, and is half explained | 400,000 integers and 560,000 walks: 0.0099 ± 0.0010 at 64 bits, 0.0129 at 48, 0.0044 at 128 | `m07_fifth_chain.py` runs samples ten to twenty times larger and measures how long the race lasts. Section 2 of M7 is rewritten |
| 3. The 60-step percentages were not produced by the script | The JSON held different numbers from smaller samples | The script now computes them: 34.92% ± 0.03 (chain), 34.96% ± 0.05 (integers). The note gives the reason the number cannot depend on size, which is the review's |
| 4. "Out of sample" holds only in a narrow sense; the nearest copy is tied to the window by n → (3n + 1)/4 | The identity holds on every n ≡ 1 mod 4 of a window; the error per scaling step is 0.67%, 1.35%, 2.0%, … as it reports | M4 now states the dependence and gives the error one scaling at a time |
| 5. Sentences resting on noise ("largest gap 0.009", "0.014 at 27", "76%") | With the larger samples: −0.001 ± 0.002 at 512 bits, 0.008 ± 0.002 at 27, 75% | Removed or replaced |
| 6. The plateau is 14.1, not 13.9; the square-root law takes over nearer 8,000 bits | 160,000 walks to 32,768 bits: 14.05 ± 0.18 | M7 now says 14.0, 6.4/√bits, between 4,000 and 8,000 bits |
| 7. The joint-law column is a binned approximation; the same-octave check is in sample | Without bins: P(0) = 0.1009, P(19) = 0.0419, as it reports | Both columns are now in the table; the in-sample figure is withdrawn |
| 8. "About 4% too high" for partial periods is not general | Four ranges: −3% to +7% on average | Reworded |
| 9. "End through 85 or 341" covers 99% | Two million random integers between 2²⁷ and 2²⁸: 6.2% never pass through 5, and 99.1% of those end through 85 or 341 | M4 now says 99% |

The form of the peak-height law that needs no bins (the comb of a window is the comb of the window scaled by 3/4, two steps earlier) is the review's. So is the observation that merging within 60 steps is decided by the last 60 binary digits of m.

Two things in the report I did not reproduce and do not rely on: its model of the bias, in which the same coins drive the chain and the sizes of both orbits, and its chain run to 65,536 bits. Both are quoted in M7 as the review's.

One interim remark of the review, that the inequality of M4 was not sharp, was right about the wording I then had. The note was corrected before the final report, which is why the report withdraws it.

---

# Independent numerical review: "The Fifth as a Pair Chain" and three sections of "The Comma Comb"

All numbers below come from my own code, written from the definitions. Nothing was imported from the authors' scripts or `mlib.py`; I read them only to learn what was computed. Working folder: `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/`.

## 1. Verdict in brief

The exact statements all hold. The pair-chain rules, the first-merge counts to step 30, the all-pairs scan below 2^28, the 221 difference-6 pairs and the detuning bound reproduce exactly, by exhaustive computation. Every table entry in both notes reproduces, exactly or within sampling error, as the scripts compute it. I found no wrong theorem and no dropped term; the inequality in "Every pair, not a sample" carries the size term correctly.

What does not hold up is a handful of descriptions and summary claims. The three that matter:

1. **Comma Comb, peak heights.** The row "heights of the 24 commonest peaks: 2.2%; worst 5.0%" is not computed on the 24 commonest peaks. The script scores only differences up to 95 steps, which drops the 17th, 22nd and 23rd commonest (103, 111 and 122 steps), and these are among the worst predicted. On the true 24 commonest the worst error is 8.3%, and the error grows steadily with the difference (−12% at 160 steps). The opening claim that "every tooth and every peak is predicted, to about 2%" contradicts the note's own table (teeth: 7.9%, and that only for teeth above 1% of a window).
2. **Pair chain, bias at small sizes.** The integers sit 0.0111 ± 0.0010 above the chain at 64 bits, not "about 0.008", and 0.0135 ± 0.0008 above at 48 bits. "Within 0.009 at every size from 64 bits" and "the well-sampled ones within 0.01" both fail narrowly. The two causes the note quantifies (0.002 and 0.004) are each right as arithmetic but add up to about half the bias: the integers match the chain read about 29 steps early, not ten.
3. **Pair chain, 60-step figures.** "35.1%, 35.1%, 34.6% and 35.1% (40,000 samples each)" is not produced by the script and is not in the JSON, which holds 34.7%, 34.2%, 36.9% and 37.8% from 24,000, 6,000, 2,000 and 1,200 samples. The underlying claim is right: my value is 34.90 ± 0.03% at every size.

The full ranked list is in section 9.

## 2. How the checks were done

- **Tables.** I computed sigma and O for every n < 2^28 from the definition and checked 6,005 random n against a plain Python iteration to 1: no mismatch. I then compared the authors' cache `stop_28.npz` with my table in full, not on a sample: both arrays are identical for every n < 2^28. All table-based checks use my own table.
- **Chain.** Own simulator with exact integer states. A fast block-update version was validated walk by walk against a plain implementation of the four rules on the same coins (3,000 walks to 2,500 and 20,000 steps, 400 walks to 60,000 steps: identical merge step and final state every time). Its exact enumeration to depth 18 equals the integer brute force of check A, and the long run agrees with the exact values at 8, 16 and 30 steps within 1.7 standard errors.
- **Integers.** Python big integers, m uniform on [2^(B−1), 2^B), which is the authors' convention. Both orbits run until they coincide or one reaches 1. On 428,150 samples I also computed sigma(m) and sigma(3^a·m) separately from the definition; the two tests never disagreed.
- **Budget.** About 10 minutes of compute in nine runs, the longest 245 s; 27 tool calls. Nothing under /home/user/collatz was created, changed or deleted.
- **Report file.** `REPORT.md` in the working folder holds my interim notes, appended after each run up to the second-to-last. The harness refused my final rewrite of that file (subagents are to return findings as text), so it lacks the last run and the final text. This message is the authoritative report. One interim remark in the file, that the note's inequality was not sharp, was mistaken and is withdrawn in a later interim entry.

"Exhaustive" means every case was enumerated. Sampled results carry a binomial standard error after ±.

## 3. Check A: pair chain, rules and exact counts (note 1, section 1)

The rules were tested on real orbit pairs. The counts come from two brute-force methods on integers that do not use the chain: (i) for each surviving residue class mod 2^i, iterate T on two representatives of the class (T^i is affine on a class, so two points decide), to i = 24; (ii) a depth-first search carrying T^i on the class as an affine map, to i = 30 (1.2 to 2.0 billion nodes per pair type). Both are exhaustive and agree with each other.

| Claim | Note | Mine | Verdict |
|---|---|---|---|
| Four rules, including the role swap | as stated | 11,990 real pairs (ratios 3, 9, 27, 81 and neighbours; m of 3 to 2,048 bits), 9,091,040 steps: y = 3^d·x + c held at every step; every rule used, 17,449 swaps | REPRODUCED (sampled, plus the algebra by hand) |
| T² identities for m = 4t+3 and m = 4t+1 | as printed | true for all t < 20,000 and 2,000 random 300-bit t | REPRODUCED |
| First merge at step 5, only m ≡ 23 mod 32; orbits of 23 and 69 | as printed | exactly one class at step 5, 23 mod 32; both orbits as printed | REPRODUCED (exhaustive) |
| First-merge counts, m and 3m | 0, 0, 0, 0, 1, 2, 4, 7, 11, 18, 30, 51, 88, 154, 273, 487 | identical; all 30 JSON entries identical | REPRODUCED (exhaustive) |
| First-merge counts, m and 9m | eight zeros, then 1, 3, 9, 22, 47, 94, 185, 367 | identical; all 30 JSON entries identical | REPRODUCED (exhaustive) |
| First-merge counts, m and 27m | eight zeros, then 1, 2, 4, 9, 19, 39, 82, 176 | identical; all 30 JSON entries identical | REPRODUCED (exhaustive) |
| Neighbour counts | 0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19 | identical; all 30 JSON entries identical | REPRODUCED (exhaustive) |
| Merged within 8 / 16 / 30 steps, 3m | 12.1 / 22.3 / 28.5% | 12.109 / 22.316 / 28.521% | REPRODUCED (exact) |
| Same, 9m | 0 / 3.7 / 10.2% | 0 / 3.737 / 10.214% | REPRODUCED (exact) |
| Same, 27m | 0 / 1.8 / 5.9% | 0 / 1.794 / 5.907% | REPRODUCED (exact) |

The authors' own brute-force cross-check stops at step 16 for 3m and step 14 for 9m, and there is none for 27m. Mine covers all four pair types to step 30, so the chain enumeration is now confirmed against integers over its whole printed range.

## 4. Check B: the prediction tested on integers (note 1, section 2)

All sampled. Chain values come from 677,394 walks from (1, 0) for up to 620 steps and 277,394 walks run to 315,800 steps.

**Share of B-bit m whose total stopping time differs from that of 3m.**

| bits | note, integers (samples) | mine, integers (samples) | note, chain | mine, chain | mine, integers − chain |
|---|---|---|---|---|---|
| 64 | 0.487 (24,000) | 0.4910 ± 0.0008 (400,000) | 0.479 | 0.4799 ± 0.0006 | +0.0111 ± 0.0010 |
| 128 | 0.405 (20,000) | 0.4030 ± 0.0007 (500,000) | 0.399 | 0.3998 ± 0.0006 | +0.0032 ± 0.0009 |
| 256 | 0.326 (12,000) | 0.3220 ± 0.0009 (260,000) | 0.322 | 0.3202 ± 0.0009 | +0.0018 ± 0.0013 |
| 512 | 0.243 (8,000) | 0.2488 ± 0.0010 (180,000) | 0.250 | 0.2478 ± 0.0008 | +0.0010 ± 0.0013 |
| 1,024 | 0.195 (6,000) | 0.1857 ± 0.0013 (95,000) | 0.186 | 0.1857 ± 0.0007 | −0.0001 ± 0.0015 |
| 2,048 | 0.138 (4,000) | 0.1352 ± 0.0031 (12,000) | 0.136 | 0.1361 ± 0.0007 | −0.0009 ± 0.0032 |
| 4,096 | 0.099 (3,000) | 0.0954 ± 0.0033 (8,000) | 0.099 | 0.0983 ± 0.0006 | −0.0029 ± 0.0033 |
| 8,192 | 0.062 (2,000) | 0.0685 ± 0.0040 (4,000) | 0.069 | 0.0707 ± 0.0005 | −0.0022 ± 0.0040 |
| 16,384 | 0.049 (1,200) | 0.0504 ± 0.0044 (2,500) | 0.050 | 0.0500 ± 0.0004 | +0.0004 ± 0.0044 |

Both rows of the note: REPRODUCED. Every note value is within 1.8 combined standard errors of mine.

| Claim | Note | Mine | Verdict |
|---|---|---|---|
| Standard errors of the shares; of the chain values | 0.003 to 0.006; about 0.003 | binomial values for the note's sample sizes: 0.0032 to 0.0062; 0.0014 to 0.0032 | REPRODUCED |
| Largest gap | 0.009 (at 1,024 bits) | at 1,024 bits the gap is −0.0001 ± 0.0015; the largest is +0.0111, at 64 bits | DIFFERENT: the note's largest gap is sampling noise |
| Bias at 64 bits | "about 0.008", real | +0.0111 ± 0.0010 | DIFFERENT in size; it is real (11 standard errors) |
| Spread of stopping times, 64 bits | worth 0.002 | 0.0024 (chain curve averaged over the measured distribution of sigma(m), minus the curve at its mean) | REPRODUCED |
| Reading the chain ten steps early | worth about 0.004 | S(298) − S(308) = 0.0037 | REPRODUCED as arithmetic; the integers correspond to 29 steps early, see below |
| Chain overestimates agreement by 0.02 to 0.03 at 24 to 32 bits | as stated | 0.029 at 24 bits and 0.027 at 26 (exhaustive over the size class); 0.0209 ± 0.0008 at 32 (10^6 samples) | REPRODUCED |
| Same, by up to 0.08 below 12 bits | as stated | 0.087 to 0.120 for 6 to 11 bits (exhaustive) | NOT CHECKED against the note's source, a table in an out-of-scope note that may define size classes differently; my values are somewhat larger |
| From 48 bits up, well-sampled values within 0.01 of the chain | as stated | 48 bits: 0.0135 ± 0.0008; 56: 0.0098 ± 0.0008; 64: 0.0111 ± 0.0010 (10^6, 10^6 and 400,000 samples) | DIFFERENT, narrowly: 0.01 is exceeded at 48 and 64 bits; all are within 0.02 |
| 51% / 76% / 95% agree with their triple at 64 / 512 / 16,384 bits | as stated | 50.9 ± 0.1% / 75.1 ± 0.1% / 95.0 ± 0.4% | 51 and 95 REPRODUCED; 76 is DIFFERENT by one point (the note's 0.243 was a low draw) |
| Merged within 60 steps at 64 / 1,024 / 8,192 / 16,384 bits | 35.1 / 35.1 / 34.6 / 35.1% (40,000 each); chain 35.05% | 34.80 ± 0.08 / 34.83 ± 0.15 / 34.98 ± 0.75 / 34.1 ± 0.95%; chain 34.88 ± 0.06%; all sizes and chain pooled 34.90 ± 0.03% (2.1 million) | Value and size-independence REPRODUCED. Provenance DIFFERENT: section 9, item 3 |

**The chain of fifths at 64 bits (share with equal total stopping time).** Chain: about 100,000 to 680,000 walks per start.

| ratio | note, measured | mine, measured | note, chain | mine, chain | mine, chain − measured |
|---|---|---|---|---|---|
| 3 | 0.513 | 0.5090 ± 0.0008 | 0.521 | 0.5201 | 0.0111 ± 0.0010 |
| 9 | 0.390 | 0.3887 ± 0.0011 | 0.399 | 0.3985 | 0.0098 ± 0.0016 |
| 27 | 0.338 | 0.3392 ± 0.0011 | 0.352 | 0.3468 | 0.0076 ± 0.0016 |
| 81 | 0.289 | 0.2921 ± 0.0010 | 0.300 | 0.2974 | 0.0053 ± 0.0015 |
| 243 | 0.261 | 0.2601 ± 0.0018 | 0.270 | 0.2659 | 0.0058 ± 0.002 |
| 729 | 0.229 | 0.2307 ± 0.0017 | 0.232 | 0.2334 | 0.0027 ± 0.002 |
| 2187 | 0.206 | 0.2022 ± 0.0016 | 0.204 | 0.2054 | 0.0032 ± 0.002 |

Both rows: REPRODUCED (the note's chain value at 27 is 1.5 of its own standard errors above mine). Two sentences about this table do not survive better statistics. "The largest gap is 0.014, at 27": my gap at 27 is 0.0076 ± 0.0016, and the largest is at ratio 3. "All the gaps but the last have the sign just described": in my data all seven have that sign.

"At 256 and 512 bits the ratios 9 and 27 agree with the chain within 0.016": integers 0.4036 and 0.4419 at 256 bits, 0.3137 and 0.3391 at 512 bits (each ± 0.0035), against my chain from (2, 0) and (3, 0): 0.4029, 0.4396, 0.3112, 0.3403 (± 0.0022). All four gaps are below 0.003. REPRODUCED, and the agreement is better than stated.

**Is 4.82 × bits the right number of steps, and does the note's account of the bias hold?** Not in detail, and only in part.

- The mean total stopping time of 64-bit m is 304.9 (standard deviation 65.9), which is 4.82 × 64 − 3.5.
- The pair's race ends when the first of the two orbits reaches 1. In 43% of the pairs that never merge that is the orbit of 3m. The mean of min(sigma(m), sigma(3m)) is 287.7, which is 20.7 steps short of 4.82 × 64.
- Measured directly, the integers equal the chain read 28, 26, 27, 23 and 29 steps before 4.82 × B at 32, 40, 48, 56 and 64 bits (each ± 2 to 3), 16 ± 5 steps before at 128 bits and 19 ± 14 at 256. A fixed shift of about 25 steps describes the whole range. It is worth 0.011 at 64 bits, 0.003 at 128 and less than 0.002 beyond, so the plug-in is sound from 128 bits up and biased, with a known sign, below.
- To separate causes I built a model in which the same coins drive the chain and the sizes of both orbits, and the race ends when the lower orbit ends. It contains the true mean, the spread and the role swaps, and it reproduces the mean end step (287.8 against 287.7). It gives 0.4820 ± 0.0009 at 64 bits, only 0.002 above the plug-in. The remaining 0.009 is a shortage of late merges in real integers. Merges per 1,000 pairs with 0–3, 4–9, 10–19, 20–39 and 40–79 steps left: integers 0.00, 2.46, 2.90, 7.38, 16.93; model 1.26, 2.77, 4.11, 9.09, 19.93.
- So the note's second cause (the end of the orbit) is the main one, as it suspected, but it is worth about 0.009, the equivalent of about 24 steps, not 0.004. The split into 0.002 and 0.009 depends on my model, which has one calibrated threshold; the 0.0111 and the 29 steps do not.

## 5. Check C: the tail (note 1, section 3)

Sampled: 277,394 walks from (1, 0) run to 315,800 steps, which is 65,536 bits and four times the note's range.

| steps | bits | note, unmerged share × √steps | mine |
|---|---|---|---|
| 116 | 24 | 6.3 | 6.307 ± 0.010 |
| 308 | 64 | 8.4 | 8.431 ± 0.017 |
| 617 | 128 | 9.9 | 9.923 ± 0.023 |
| 1,234 | 256 | 11.3 | 11.249 ± 0.031 |
| 2,467 | 512 | 12.4 | 12.308 ± 0.041 |
| 4,934 | 1,024 | 13.1 | 13.047 ± 0.052 |
| 9,869 | 2,048 | 13.5 | 13.517 ± 0.065 |
| 19,737 | 4,096 | 13.9 | 13.813 ± 0.079 |
| 39,475 | 8,192 | 13.7 | 14.051 ± 0.097 |
| 78,950 | 16,384 | 14.1 | 14.040 ± 0.116 |
| 157,900 | 32,768 | not run | 14.142 ± 0.140 |
| 315,800 | 65,536 | not run | 14.140 ± 0.167 |

| Claim | Note | Mine | Verdict |
|---|---|---|---|
| The table | as above | as above | REPRODUCED (the 13.7 is 1.1 of the note's own standard errors low) |
| Local exponent, 24 to 512 bits | −0.28 | −0.281 ± 0.001 | REPRODUCED |
| Same, 512 to 4,096 bits | −0.45 | −0.446 ± 0.002 | REPRODUCED |
| Same, 4,096 to 16,384 bits | −0.49 | −0.489 ± 0.004 | REPRODUCED |
| Exponents consistent with the table | implied | the table's own endpoints give −0.279, −0.445, −0.490 | REPRODUCED |
| Levels off | yes | exponent −0.495 ± 0.006 from 16,384 to 65,536 bits and −0.500 ± 0.009 over the last octave; the product changes by +0.10 ± 0.12 from 78,950 to 315,800 steps | REPRODUCED, and now over a wider range |
| Plateau value | 13.9 ± 0.3, i.e. 6.3/√bits | 14.03 ± 0.10 over the note's averaging range, 14.13 ± 0.14 beyond 118,000 steps, i.e. 6.4/√bits | REPRODUCED within the note's error bar; the best value is 14.1 |
| Square-root law takes over at about 4,000 bits | as stated | at 4,096 bits the product is 13.81 ± 0.08, 2% below the plateau, and it still rises by +0.23 ± 0.09 to 16,384 bits | REPRODUCED approximately; nearer 8,000 bits |
| Neighbour constant 11.3, about 19% smaller | as stated | 10.88 ± 0.19, 10.90 ± 0.22 and 11.05 ± 0.27 at 19,737, 39,475 and 78,950 steps (40,749 walks from (0, 1)); 22 ± 2% smaller | REPRODUCED at low precision |

One caution on what the note's own data can show. Its three points beyond 4,096 bits (13.9, 13.7, 14.1) carry standard errors of 0.27, 0.33 and 0.40 from 24,000 walks. That cannot separate a plateau from a continued slow rise. The conclusion is right, but it is my longer run that establishes it.

## 6. Check D: "How tall each peak is" (note 2)

No sampling: every integer of the stated ranges was used. Windows are a = round(2^27 · 2^(w/64)), b = int(a(1 + 2^−10)), w = 0 to 63, as defined in `m04_comma_comb.py`. I evaluated the joint law two ways. "Binned" is the authors' algorithm re-implemented on my own histogram (bins of 0.00025 in δ, weights 1/n). "Exact" uses no bins: because 2^(2−log₂3) = 4/3, the law says that a window is predicted by the histograms of sigma + 2t over the same window scaled by (3/4)^t, for the t that land in the reference range. Two separately written versions of the exact evaluation agree to every printed digit.

| Claim | Note | Mine | Verdict |
|---|---|---|---|
| Identity log₂n = o(2 − log₂3) − D − δ; one admissible detuning per D at size L | as stated | follows from sigma = 2o − D and the definition of δ; unique because 0 ≤ δ ≤ 0.3256 < 0.4150 | REPRODUCED (derived; the bound is verified for n < 2^28) |
| 6.2% never pass through 5 | 6.2% | 6.20% of [2^27, 2^28) have δ < 0.0146; 6.23% of the reference range | REPRODUCED |
| They end through 85 or 341 | as stated | last odd number before the powers of two: 5 for 93.77%, 341 for 3.79%, 85 for 2.38%, 21845 for 0.048%, 5461 for 0.008%, larger 0.003% | REPRODUCED; 85 and 341 are 99.0% of the group, not all of it |
| Their δ is below 0.023 | as stated | largest is 0.02272, at 21·2^j | REPRODUCED |
| Their D is 7.3 below the average | 7.3 | 7.25 | REPRODUCED |
| About 30 steps quicker than others of the same size | 30 | 30.6 | REPRODUCED |
| Correlation of D and δ | 0.16 | 0.1620 | REPRODUCED |
| Mean D across bands of δ: 9 below to 5 above; spread 11 | as stated | −8.8 to +4.6; 10.8 in the reference, 11.05 in the windows' octave | REPRODUCED |
| Reference holds 92 million integers | 92 million | 91,750,400 | REPRODUCED |
| Measured P(0), P(19), P(8), P(84) | 0.0961, 0.0412, 0.0245, 0.0175 | 0.09612, 0.04123, 0.02455, 0.01745 | REPRODUCED |
| Product law, same four | 0.0767, 0.0429, 0.0285, 0.0194 | identical | REPRODUCED |
| Product law: tooth error; correlation; peaks | 57%; 0.88; 17%, worst 69% | 57.5%; 0.880; 17.5%, worst 68.9% | REPRODUCED |
| Joint law, same four | 0.1000, 0.0424, 0.0249, 0.0168 | binned 0.1000, 0.0424, 0.0249, 0.0168; exact 0.1009, 0.0419, 0.0248, 0.0168 | REPRODUCED by the binned route; the exact values differ in the third digit |
| Joint law: tooth error; correlation | 7.9%; 0.998 | 7.86%; 0.9982 (binned) | REPRODUCED, but only over teeth above 1% of a window: section 9, item 1 |
| Joint law: 24 commonest peaks | 2.2%; worst 5.0% | scored set: 2.21%, worst 5.02% (binned). True 24 commonest: 2.5%, worst 8.3% | Number REPRODUCED for the set the script scores; DIFFERENT for the set the note names |
| Same octave as the windows | 0.6%, worst 1.5% | binned 0.64%, worst 1.49%; exact 0.16%, worst 0.45% | REPRODUCED; most of the 0.6% is binning error |
| Reference 2^23.7 to 2^25.3 | 5% | 5.2%, worst 12.6% (binned); 5.1%, worst 13.3% (exact) | REPRODUCED |
| Spread of D in the three ranges | 10.4, 10.8, 11.1 | 10.40, 10.78, 11.05 | REPRODUCED |
| Without whole periods every peak is about 4% too high | as stated | the effect on the scored peaks depends on the range: [2^26, 2^27) −1.9% on average (−6.9% to +3.8%); [2^25, 2^26) +7.2% (+3.4% to +12.9%); [2^25.5, 2^27) −3.8% (−6.9% to −1.1%); [2^25, 2^27) −0.8% (−2.7% to +2.0%) | Mechanism REPRODUCED; the number is DIFFERENT, it is not general |

## 7. Check E: "The acoustic peaks" (note 2)

No sampling. The frequencies j·log₃2 mod 1, folded to at most one half, are as printed.

| j | measured: note, mine | joint law: note, mine binned, mine exact | detuning alone: note, mine |
|---|---|---|---|
| 1 | 0.920, 0.9196 | 0.920, 0.9196, 0.9199 | 0.914, 0.9138 |
| 2 | 0.725, 0.7246 | 0.725, 0.7247, 0.7255 | 0.706, 0.7065 |
| 3 | 0.514, 0.5142 | 0.515, 0.5148, 0.5156 | 0.487, 0.4873 |
| 4 | 0.362, 0.3617 | 0.363, 0.3630, 0.3633 | 0.334, 0.3343 |
| 5 | 0.272, 0.2717 | 0.274, 0.2738, 0.2733 | 0.248, 0.2477 |
| 6 | 0.207, 0.2067 | 0.209, 0.2092, 0.2083 | 0.182, 0.1818 |
| 7 | 0.141, 0.1415 | 0.144, 0.1438, 0.1434 | 0.109, 0.1088 |

All 21 entries: REPRODUCED. "All seven within 0.003": REPRODUCED (largest difference 0.0025). The note's explanation of the last column also checks. With A_w the mean over a window of exp(−2πi·j·δ/log₂3), the average of |A_w|² equals the measured column exactly, |average of A_w|² is 0.9149, 0.7098, 0.4916, 0.3372, 0.2480, 0.1803, 0.1074, close to the last column, and the difference is the variance of A_w across windows (0.005 to 0.034). REPRODUCED.

## 8. Check F: "Every pair, not a sample" (note 2)

Exhaustive: every pair a < b < 2^28 within the stated ratio, with my own scan and my own table.

| Claim | Note | Mine | Verdict |
|---|---|---|---|
| Bound on δ | 0 ≤ δ ≤ 0.325550, maximum at 993 | maximum 0.32555006939 at n = 993, minimum 0 at n = 1 | REPRODUCED |
| Inequality with the size term | −0.3256 − log₂(b/a) ≤ Δk − Δo·log₂3 ≤ 0.3256 − log₂(b/a) | derived independently: the same | REPRODUCED |
| Pairs with b ≤ 1.001·a | 3.6 × 10^13 | 35,992,669,997,124 | REPRODUCED |
| Same: breaking the inequality; non-comma differences | none; 155 (17,412 pairs) | none; 155 (17,412 pairs) | REPRODUCED |
| Pairs with b ≤ 1.01·a | 3.6 × 10^14 | 356,720,628,346,280 | REPRODUCED |
| Same: breaking the inequality; non-comma differences | none; 6 (221 pairs), 78, 155, 162, 239, 246, 330 | none; +6 (221), −78, +155, −162, +239, −246, −330, the sign being sigma(smaller) − sigma(larger); every pair count equals the JSON | REPRODUCED |
| 155 against 98 fifths misses by 0.3263, needs 0.054% | as stated | 0.326325; ratio above 1.000537 | REPRODUCED |
| 6 against 4 fifths misses by 0.3399, needs 0.996% | as stated | 0.339850; ratio above 1.009961 | REPRODUCED |
| Within 1%, no pair differs by 1, 2, 4, 7, 9, 10, 12, 15, 17 or 18 | as stated | the same ten values are absent | REPRODUCED |
| Difference 6: exactly 221 pairs, larger member always 993·2^j, smaller one with almost no detuning | as stated | 221 pairs, found by listing every pair with that difference; larger member 993·2^j for j = 15, 16, 17, 18 (1, 14, 51, 155 pairs); δ of the smaller member at most 3.9 × 10^−5 | REPRODUCED |
| Smallest case | 32,217,481 (82 steps) and 32,538,624 = 993·2^15 (76 steps), 0.997% apart | the same; ratio 1.009968 | REPRODUCED |
| Adjacent paragraph: only 21·2^j and 75·2^j have 0.0146 < δ < 0.0931 | δ = 0.0227 and 0.0163 | 24 integers 21·2^j (0.02272) and 22 integers 75·2^j (0.01629); smallest δ above the gap is 0.093109 = log₂(16/15) | REPRODUCED |

The note already says that "none breaking the inequality" follows from the bound on δ and that the scan tests it only in the weaker form that some number of fifths fits. I agree, and have nothing to add.

## 9. Errors and overclaims, most important first

1. **Comma Comb: the "24 commonest peaks" are not the 24 commonest, and the summary overstates the accuracy.** The script scores comma differences with at most 60 fifths (up to 95 steps) and height above 0.004. That set has 24 members, but the 24 commonest differences are 0, 19, 38, 27, 46, 57, 8, 65, 11, 84, 30, 16, 73, 76, 54, 35, 103, 92, 3, 49, 62, 111, 122, 24. The script leaves out 103 (height 0.0111, the 17th commonest), 111 and 122, and scores 32, 95 and 89 (ranks 25 to 27) instead. The three left out are predicted at −4.1%, −8.3% and −7.4% (binned; −4.4%, −7.5%, −8.1% exact). On the true top 24 the joint law gives 2.5%, worst 8.3%, and the product law 14%, worst 44%. On all 47 peaks above 0.001 the joint law gives 4.3%, worst 15.8%. The error is systematic: +4.1% at 0, −4.0% at 84, −7.4% at 122, −10.1% at 141, −12.4% at 160, which is the predicted distribution being too narrow. Separately, the 7.9% tooth error covers only the 1,022 teeth that hold more than 1% of a window, which the note does not say; it is 10.5% for teeth above 0.3% and 12.8% above 0.1%. The opening sentence "the height of every tooth and every peak is predicted, to about 2%" is therefore not supported by the note's own table.

2. **Pair chain: the small-size bias is understated and only half explained.** At 64 bits the integers are 0.0111 ± 0.0010 above the chain (note: about 0.008); at 48 bits 0.0135 ± 0.0008. So "to within 0.009 at every size from 64 bits" and "the well-sampled ones within 0.01" from 48 bits are both narrowly false. The note's two quantified causes sum to 0.006. Each is correct arithmetic, but "ten steps" is not derived from anything: the integers match the chain read 23 to 29 steps early from 32 to 64 bits. My model attributes about 0.002 to mean, spread and role swaps and about 0.009 to merges that fail to happen near the end of real orbits, mostly in the last 80 steps. The main result is unaffected: from 128 bits up the chain is within about 0.003, and within my errors of 0.0013 to 0.0044 from 512 bits up.

3. **Pair chain: the 60-step percentages have no source.** The note quotes 35.1, 35.1, 34.6 and 35.1% from "40,000 samples each". The script has no such run. It records early merges from the main samples, and the JSON holds 34.7% (24,000 samples), 34.2% (6,000), 36.9% (2,000) and 37.8% (1,200). "35.05% from the chain" rests on 24,000 walks, a standard error of 0.3 points, so the second decimal is not meaningful. The claim itself is true and is exact rather than empirical: from 61 bits up, the first 60 parities of both orbits depend only on the low 60 bits of m, which are uniform. My value is 34.90 ± 0.03%.

4. **Comma Comb: "out of sample" is accurate only in the narrow sense stated.** The test windows and the reference share no integer. But the quoted 2.2% is set by where the reference was placed, not by the law. Predicting from a single scaled copy, the error of the scored peaks is 0.67% at size ratio 0.75, 1.35% at 0.56, 2.0% at 0.42, 2.7% at 0.32, 4.2% at 0.18, 5.8% at 0.10 and 9.3% at 0.03. For whole-period references ending at 2^27 it is 1.1%, 1.4%, 2.1% and 2.9% for 1, 2, 4 and 6 periods. The nearest copy is also tied to the window by an identity: every n ≡ 1 mod 4 has (3n+1)/4 in it, with sigma − 2 and the same D, which I verified on a whole window. The note does report the 5% for a lower range and says the density drifts, so this is a matter of emphasis. "Predicted from statistics of smaller integers, to about 2%" holds for integers up to about three times smaller.

5. **Pair chain: sentences that rest on noise in small samples.** "The largest gap is 0.009" (at 1,024 bits) and "the largest gap is 0.014, at 27" are both chance: with 10 to 20 times the samples those gaps are −0.0001 ± 0.0015 and 0.0076 ± 0.0016. "76% of 512-bit integers" should read 75% (75.1 ± 0.1%). The summary's "to within 0.009 … and the shares for 9m, …, 2187m as well" is not supported by the note's own table, which shows 0.014; with better statistics the largest gap is 0.011.

6. **Pair chain: the tail constant.** The plateau is 14.1 ± 0.15, or 6.4/√bits, rather than 13.9, or 6.3/√bits. That is inside the note's ± 0.3, so it is a refinement, not an error. "Takes over at about 4,000 bits" is a little early. The note's own three points could not have shown that the curve levels off; my run does.

7. **Comma Comb: binning.** The joint-law column is a binned approximation. Evaluated exactly, the same law gives P(0) = 0.1009 rather than 0.1000 and P(19) = 0.0419 rather than 0.0424, shifts of about 1% of a height in a table that claims 2.2%. The binned predictions do not sum to 1 (mean mass 1.0018). The same-octave figure of 0.6% is mostly this binning error (exact: 0.16%), and it is an in-sample figure: for the 53 or so windows inside that range the window is one of the two copies that make up its own prediction.

8. **Comma Comb: "about 4% too high".** The mechanism is real, but the size and even the sign depend on which range is used: −3.8% to +7.2% on average in the five ranges I tried, and not uniform across peaks. For the octave just below the windows the peaks come out about 2% too low.

9. **Minor.** "Their orbits end through 85 or 341" covers 99.0% of the group. The brute-force cross-check of the first-merge counts in the note reaches only step 16 and 14; the counts are nevertheless right to step 30.

I found no evidence that any threshold was tuned. But four analysis choices move the headline numbers of the peak-height section: the cut at 60 fifths, the 1% cut on teeth, the bin width, and the placement and length of the reference range.

## 10. What I did not get to

- The note's comparison with the size tables of "The Consonance Profile" (out of scope). I computed my own small-size values instead.
- Ratios 243 to 2187 beyond 64 bits; starts (a, 0) with a ≥ 4 beyond 620 steps.
- An exact value for the 60-step merge probability. Enumeration to 60 steps is out of reach; my value comes from 2.1 million samples.
- The neighbour constant beyond a rough check (40,749 walks).
- The conjecture itself (absorption with probability 1, C/√steps) beyond 315,800 steps.
- The −1 test, the prior-art statements and the musical interpretation.
- The rest of "The Comma Comb" outside the three sections, apart from the δ bound, the mean of δ (0.2207 against 0.221) and the gap in δ.
- Window-to-window scatter of the measured peak heights. The 64 windows are a fixed set, so the measured column has no sampling error, but it is specific to those windows.
- Whether the choices listed at the end of section 9 were made before or after seeing results. The files cannot show that.

## 11. Files

- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/REPORT.md` (interim working notes only, see section 2; this message is the final report)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/a_rules_counts.py` (check A)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/t_tables_pairs.py` (own tables, check F)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/c_chain.py` (chain simulator and its validation)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/b_integers.py` (integer samples)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/d_joint.py` (checks D and E)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/e_tail_bias.py` (check C, bias decomposition)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/f_extra.py` (small sizes, more integers, binned route for the other references)
- `/tmp/claude-0/-home-user-collatz/4244626d-c74a-5618-ae1c-50f7e33d6f6b/scratchpad/review3/g_final.py` (gap in δ, partial-period references, second implementation of the joint law, 512 and 1,024-bit integers)

Each script has a `.log` and a `.json` of the same name beside it with the raw output.
