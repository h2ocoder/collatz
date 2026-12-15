---
tags: [spec-z, inverse-fibers, sieve, mirror, collisions, lean, audit]
status: proved-on-paper-machine-checked-in-part-and-exact-finite-computation
created: 2026-12-15
---

# The Sign in the Sieve (S25)

**Question.** [[Intersecting Inverse Fibers]] (S22) sieves residue classes for a least counterexample and found, at depth 14, the same number of classes left for 3x + 1 and for 3x − 1: 6540 each. It said of this: "not a theorem that the survivor sets are conjugate, nor a proof that all larger-depth counts coincide." Is it a theorem? And where, if anywhere, does the sieve tell the two maps apart?

**Answer.**

1. Up to depth 33 the classes the sieve leaves for 3x − 1 are exactly the mirror images (n to −n) of the classes it leaves for 3x + 1, so the counts agree. The reduction is proved on paper below. That depth 33 is the last such depth rests on a computer search, done by two methods.
2. At depth 34 the two answers differ for the first time. With remainders modulo 27, as in S22, that is 60 classes out of 4.1 billion, 30 each way, so the counts still agree. At depths 35 and 36, the only further depths computed, the counts differ: 87 against 93, then 129 against 171. The equal count at depth 34 is not forced: with remainders modulo 729 it is 760 against 758.
3. One thing in the sieve sees the sign, and only one: a **tie**. Two paths that have not yet dropped, with the same number of steps and the same number of odd steps, land on the same number. Then 3x + 1 strikes out one of the two words and 3x − 1 strikes out the other. The first ties are the pairs of [[Two Numbers With One Drop]] (S8).
4. Everything else the sieve does is blind to the sign. The half of that statement which is about sizes is machine-checked, for negative numbers exactly as for positive ones. The half about whole numbers, and the reduction itself, are the paper proofs below.
5. No depth of the sieve finishes: at every depth it leaves classes of the numbers whose first steps are all odd. Proved below for remainders modulo 9 or 27; with more digits, computed to depth 40.
6. This near-blindness is not a defect of the sieve, which says nothing about whether the sieve can succeed. What the sieve aims at, "every large enough number has a smaller partner", is expected to be true for 3x − 1 as well; it is open for both maps. If it is true for both, the two maps differ only in what the small numbers do: for 3x + 1 they all reach 1, for 3x − 1 they reach 1, the loop of 5 or the loop of 17.
7. At finite height, for every n up to 300,000, call a number slow if it needs 20 steps or more to drop below itself. Half of the slow numbers meet the path of a smaller number within a quarter of those steps, most of them because they lie on a smaller number's path. About one in six gains no step at all, 27, 703 and 35655 among them. The record holders go both ways: 1126015 needs 224 steps to drop and meets a smaller number's path after 67, while 1027431 needs 183 and gains nothing.

Nothing here proves the conjecture, or `NoCycle`, or `Bounded`.

Script: `scripts/s25_the_sign_in_the_sieve.py`. Numbers: `results/s25_the_sign_in_the_sieve.json`. Lean: `lean/CollatzHopf/Collatz/SieveMirror.lean`. Tests: `tests/test_lean_sieve_mirror.py`.

## Where this starts

S19 to S24 were written on 13 December 2026 by ChatGPT (the model the author calls Astra), on the branch `research/prime-orbit-generic-boundary`. Those notes say of themselves that none of them proves the conjecture. This note checks them (section 6) and then takes up the question S22 left open. The sieve itself is not new: S22 credits it to Barina (2025), and so does this note.

## 1. The sieve in plain words

Take a large number n. A **certificate** for n is a smaller positive number m whose path meets the path of n: after l steps of m and k steps of n the two stand on the same number y. If n has a certificate it cannot be the least counterexample. The sieve works with classes: a class is the set of n with a given remainder modulo 2^K·3^J, and a class is **struck out** at depth K when one certificate, with k and l at most K, serves every n in the class above a height bound. A class that is not struck out is **left**. S22 takes J = 3 (remainders modulo 27) and the bound 2·6^K.

Along its first k steps, a of them odd, the path of n multiplies n by about 3^a/2^k. Call that the climb of the path. Exactly:

    2^k·y = 3^a·n ± b,        2^l·y = 3^s·m ± c,

with the sign of the map (+ for 3x + 1, − for 3x − 1). The numbers b and c are the **carries**: what all the +1s (or −1s) along the path have added up to. They depend only on the pattern of odd and even steps. Solving for m:

    m = ( 2^l·3^a·n ± (2^l·b − 2^k·c) ) / ( 2^k·3^s ).

For m to be a whole number for every n of the class, the remainder of n modulo 3^(s − a) has to be fixed by the class. So a certificate that serves a whole class has at most J more odd steps than the path of n: s ≤ a + J.

There are two kinds of certificate.

- **Steep.** The path of m climbs more than the path of n: 3^s/2^l > 3^a/2^k. Then m is smaller than n by a fixed factor, and the carries only shift it by a bounded amount. Above the height bound the carries cannot change the outcome.
- **Tie.** The two climbs are equal. Since a power of 2 is never a power of 3, that forces l = k and s = a. Now the factor is exactly 1 and m = n ∓ (c − b)/3^s. The carries are all that is left.

A picture from the guitar. Two players end on the same note. If one of them climbed a larger interval to get there, that one started lower, whatever small detuning each picked up on the way, provided the notes are high enough. Read "detuning" here as a fixed number of hertz, the kind that is heard as beats, not as a fraction of a semitone: a fixed number of hertz matters less and less as the notes get higher. That is a steep certificate, and it does not care which way the detuning went. If both climbed exactly the same interval, they started on the same note except for the detuning, and who started lower depends only on whose detuning was larger, and on its direction. That is a tie.

## 2. Three lemmas, a theorem and a proposition

A **survivor word** is a pattern of odd and even steps whose climb is above 1 at every point: 3^(odd steps so far) > 2^(steps so far) for every non-empty beginning. At large height it is the pattern of a path that has not yet gone below its start.

**Lemma 1 (steep certificates do not see the sign). Proved here; the size half is machine-checked.** A class C has a steep certificate for 3x + 1 exactly when the class −C has the steep certificate with the same two patterns for 3x − 1.

*Proof.* The map 3x − 1 is 3x + 1 conjugated by n → −n, so n′ follows a pattern under 3x − 1 exactly when −n′ follows it under 3x + 1, and the whole-number conditions on n′ are those on n with the sign changed. The size condition is the displayed formula: with 2^l·3^a < 2^k·3^s the leading factor is below 1 by at least 1/(2^k·3^s), and the constant term is below 6^K/(2^k·3^s) in size (a carry of a word of length k with a odd steps is below 2^k·(3/2)^a, so each of 2^l·b and 2^k·c is below 4^K·(3/2)^K = 6^K). So m < n as soon as n exceeds 6^K, and m is positive there, for either sign. S22's bound 2·6^K is twice what is needed. ∎

In Lean the size half is `steep_abs_lt`: for any integers n and m, positive or negative, whose paths meet along a steeper path of m, |m| < |n| as soon as |n| exceeds the constant term; `steep_pos` and `steep_neg` add that m then has the sign of n. The whole-number half is not in Lean.

**Lemma 2 (a tie with a word that has dropped is repeated by a steep certificate). Proved here.** Let w be a survivor word and v another word of the same length k and the same number s of odd steps, whose carry differs from the carry of w by a multiple of 3^s (that is what makes the two starts land on the same number). If v is not a survivor word, then every class of w has a steep certificate, for both signs.

*Proof.* Let n follow w and let m be the start that follows v to the same number y. Some beginning of v, of length i, has s_i odd steps and 3^(s_i) < 2^i. Put m′ = T^i(m). It reaches y in k − i steps with s − s_i odd steps, which is no more than n has taken, so the certificate serves the whole class. Its climb against n is steep: 2^(k−i)·3^s < 2^k·3^(s−s_i) is the same as 3^(s_i) < 2^i. By lemma 1 this holds for both signs, whichever of the two carries is larger. ∎

**Lemma 3 (carry order). Proved here and machine-checked.** In a tie, the start with the larger carry is the smaller integer for 3x + 1 and the larger integer for 3x − 1. No height bound is needed.

*Proof.* m = n ∓ (c − b)/3^s. ∎ In Lean: `tie_lt_iff`, with `tie_abs_pos` and `tie_abs_neg` for the two sides of zero.

**Theorem. Parts (a) and (b) proved here; part (c) verified by exhaustive search, two methods.**

(a) Let K\* be the least length at which two survivor words tie. For every depth K < K\* and every J, the classes left for 3x − 1 are the negatives of the classes left for 3x + 1.

(b) At every depth, let X be the set of classes left by the steep certificates. X is the same for both maps up to the mirror. Survivor words that tie with one another fall into groups (in the range computed every group is a pair). The sieve for 3x + 1 leaves X without the classes of every word of a group except the one with the largest carry. The sieve for 3x − 1 leaves the mirror of X without the mirror classes of every word of a group except the one with the smallest carry.

(c) K\* = 34.

*Proof of (a) and (b).* A class is struck out by a steep certificate or by a tie; a certificate against the climb cannot give m < n above the height bound. A path that has dropped is itself a steep certificate (take m = T^i(n) and l = 0), so only classes of survivor words are left. Steep certificates are mirror-symmetric (lemma 1). A tie with a word that has dropped adds nothing (lemma 2). A tie between two survivor words strikes out one of them, and which one is lemma 3. ∎

The theorem is about the sieve as defined in section 1. With J = 3, S22's code gives the counts of that sieve at every depth where the two were compared: depths 3 to 14 by the script (part A below), and depths 15 to 22 by the second referee's separate sieve, whose code is not in the repo (section 5). With J = 4 it is not quite that sieve: it has no certificate that starts at n itself beyond its modulo-9 test, and its rows change with the depth it is run to. Run to depth 6 it leaves 315 classes at depth 6, for either map; run to depth 7, its row for depth 6 says 308; the definition gives 308 (computed for 3x + 1; part E).

**Proposition (no depth finishes). Proved here for J = 2 and J = 3; checked to depth 40 for J = 3.** Let K ≥ 1 and J = 2 or 3. The classes of the numbers n ≡ −1 modulo 2^K (whose first K steps are all odd) with n modulo 9 in {0, 1, 3, 6, 7} are left at depth K, for 3x + 1. The mirror classes are left for 3x − 1.

*Proof.* Measure from −1: put δ = x + 1. An odd step multiplies δ by 3/2. An even step turns δ into (δ + 1)/2. So after k ≤ K steps of n, y + 1 = (3/2)^k·(n + 1).

A tie would need a second word of k odd steps and no even step; there is none. So suppose a steep certificate: m reaches y in l steps, s of them odd, with 3^s·2^k > 3^k·2^l. If s ≤ k this gives l < k and then 3^(k−s) ≥ 3^(k−l) > 2^(k−l), which contradicts it. So s > k.

Look at the last stretch of the path of m: from just before its k-th odd step counted from the end, up to y. Call the number where the stretch begins z, and let j be the number of even steps in the stretch. (If k = 0 there is no stretch: z = n and j = 0.) Following δ along the stretch,

    y + 1 = (3^k / 2^(k+j))·(z + 1) + R,      R = the sum, over the even steps of the stretch, of 3^b / 2^p,

where b is the number of odd steps after that even step and p the number of steps from it to the end. Setting this equal to (3/2)^k·(n + 1) gives z + 1 = 2^j·(n + 1) − R·2^(k+j)/3^k. The number R·2^(k+j) is whole, because p is at most the length k + j of the stretch. As z is a whole number, 3^k must divide it. The stretch begins with an odd step, so every even step in it has b ≤ k − 1. With j = 1 the sum R is a single term 3^b/2^p, and 3^k does not divide 3^b·2^(k+1−p). So j = 0 or j ≥ 2.

The part of the path before z has s − k odd steps, at most J of them (section 1), and l − k − j steps in all, which is at least s − k. Steepness says 3^(s−k) > 2^(l−k) = 2^(l−k−j)·2^j ≥ 2^(s−k)·2^j, so (3/2)^(s−k) > 2^j. With s − k ≤ 3 the left side is at most 27/8, so j ≤ 1. Hence j = 0: the stretch is k odd steps and no other, and since an odd step can be undone in only one way, z = n.

So m is an ancestor of n itself, reaching n by a pattern with one to three odd steps whose climb is above 1. There are ten such patterns (1; 11, 011, 101, 110; 111, 0111, 1011, 1101, 1110), and each fixes n modulo 3, 9 or 27 inside the classes 2, 4, 5 and 8 modulo 9. That is the modulo-9 test of S22. A class with n modulo 9 in {0, 1, 3, 6, 7} has no certificate. The statement for 3x − 1 follows by the mirror. ∎

With J ≥ 4 the statement about n modulo 9 is false, and it is the last step that changes: the pattern 111010, with four odd steps, reaches every n ≡ 10 modulo 81, which is 1 modulo 9. Classes of the all-odd word are still left there, by computation and not by proof: 44 of 81 for J = 4 and 132 of 243 for J = 5 at depths 6, 10 and 20; 396 of 729 for J = 6 at depth 6 and 392 at depths 10 and 20. Among the four more that J = 6 loses by depth 10 is a multiple of 3, n ≡ 273 modulo 729: there the case j = 2 does occur (a partner that reaches T(n) in 10 steps, 7 of them odd). And whatever J is: for every depth K from 1 to 40 the script finds a number n ≡ −1 modulo 2^K, above the height bound, that has no smaller partner at all within K steps on each side. So no depth up to 40 finishes for any J. **Verified**, not proved.

## 3. The computation

Every number in this section is asserted by the script, which stops if one of them changes. The one exception is the run to depth 25 mentioned in part E, which is not part of the script.

**A. The sieve, written a second way. Verified.** S22 computes its sieve from tables of remainders. The script computes it by taking one large number from each class and searching its tree of ancestors directly. The counts agree at every depth from 3 to 14, for both signs. (At depths 1 and 2 S22 applies its modulo-9 test, which here is a certificate of length 3; this sieve leaves 18 classes there, S22 lists 15.)

| depth | survivor words | classes (27 per word) | left, 3x + 1 | left, 3x − 1 | mirror images? | classes with a tie, 3x + 1 | struck by a tie alone |
|---:|---:|---:|---:|---:|---|---:|---:|
| 6 | 8 | 216 | 105 | 105 | yes | 27 | 0 |
| 8 | 19 | 513 | 240 | 240 | yes | 81 | 0 |
| 10 | 64 | 1728 | 690 | 690 | yes | 324 | 0 |
| 12 | 226 | 6102 | 2160 | 2160 | yes | 1188 | 0 |
| 14 | 734 | 19818 | 6540 | 6540 | yes | 3807 | 0 |

"Mirror images" is checked class by class, not by counting. Ties do occur for 3x + 1 from depth 6 on, with a word that has dropped (the first is 64t + 15 with 64t + 14, S22's own example), and every one of them is repeated by a steep certificate, as lemma 2 says. For 3x − 1 no class has a tie certificate at any depth to 14.

The all-odd word, by the same search: at every depth from 3 to 40 the sieve for 3x + 1 leaves exactly its 15 classes with n modulo 9 in {0, 1, 3, 6, 7}, and the sieve for 3x − 1 the mirror classes (n modulo 9 in {0, 2, 3, 6, 8}), as the proposition says.

**B. Ties between words. Verified to depth 18.** Among all 2^k patterns of length k, no survivor word ties with another survivor word for k ≤ 18. The number of survivor words that tie with a dropped word of larger carry is 1, 2, 3, 7, 12, 25, 44, 70, 141 at depths 6 to 14 (and 246, 394, 789, 1391 at depths 15 to 18). The number that tie with a dropped word of smaller carry is 0 at every depth to 18.

This accounts for S22's "equal-depth merging" rows exactly, for both maps to depth 17 and for 3x + 1 at depth 18: at depth 14, (734 − 141)·15 = 8895 for 3x + 1 and 734·15 = 11010 for 3x − 1. At depth 18 it no longer does for 3x − 1: S22's equal-depth rule also allows an equal-length path with more odd steps, which is a steep certificate, and there that rule strikes 36 classes the ties do not (by S22's script, part E).

**C. The first tie between two survivor words. Verified by two methods, exhaustive within the stated range.**

*First method (that of S8, written again).* A tie makes the two carries differ by a multiple of 3^s. Both words start with two odd steps and have their third odd step at position 2 or later, which makes the difference a multiple of 4 as well, hence of 4·3^s. The search lists every word whose carry is at least that far above the smallest possible and reads the lower carry back as a word. It is checked against plain hashing of all words on eight easier cases (693 pairs, all found by both), and plain hashing finds no pair at all among survivor words with up to 16 odd steps. It covers every pair whose paths meet within 36 steps.

*Second method (suggested in review; no code in common with the first).* List every survivor word of every length up to 34, as its carry, and look for two of the same length and the same number s of odd steps whose carries agree modulo 3^s. There are 151,917,636 survivor words of length 34. No tie at any length from 1 to 33; five pairs at length 34, the same five.

| meeting depth | new pairs |
|---:|---:|
| 34 | 5 |
| 35 | 15 |
| 36 | 10 |

The five at depth 34 have 22 odd steps and are the five pairs of S8 in class 57: n and n + 4 with n ≡ 5348744187, 7435082747, 11843133435, 15231450875, 15257926651 modulo 2^34 (the last is S8's 32437795835). In each pair the word of n has the larger carry; it is the one that begins by shadowing the loop of −5 (odd, odd, even, repeated), and the word of n + 4 begins with a run of eight to thirteen odd steps, like −1 (S8, section 5).

**D. The classes the two maps treat differently. Verified, both signs searched directly.** With remainders modulo 27 there are 151,917,636 × 27, about 4.1 billion, classes of survivor words at depth 34.

| depth | survivor words in a tie | classes struck out for 3x + 1 only | for 3x − 1 only |
|---:|---:|---:|---:|
| 34 | 10 | 30 | 30 |
| 35 | 40 | 87 | 93 |
| 36 | 100 | 129 | 171 |

At depth 34 three of the five pairs are struck out completely by steep certificates, for both maps, so the tie changes nothing for them. For the other two (n ≡ 7435082747 and 15257926651 modulo 2^34) the steep certificates leave 15 of the 27 classes of each word, the same 15 that pass the modulo-9 test. Those 30 classes of the smaller-carry words are struck out for 3x + 1 and left for 3x − 1, and the 30 classes of the larger-carry words the other way round.

The equal count at depth 34 depends on J. The same count with remainders modulo 3^J, at depth 34 (searched for 3x + 1; the other column is its mirror by lemmas 1 and 3):

| J | struck out for 3x + 1 only | for 3x − 1 only |
|---:|---:|---:|
| 1 | 4 | 4 |
| 2 | 10 | 10 |
| 3 | 30 | 30 |
| 4 | 86 | 86 |
| 5 | 258 | 258 |
| 6 | 760 | 758 |

At J = 6, for each of the two pairs, the remainder 180 modulo 729 has a steep certificate on the larger-carry word and none on the smaller-carry word.

One tie in whole numbers: n = 573023599916141566128913407 (which is 15257926655 modulo 2^34 and 0 modulo 27) and n − 4 stand on the same number after 34 steps of 3x + 1, and no steep certificate of depth 34 exists for n. Under 3x − 1 the mirror class of the other word is the one that falls: 573023599916141741771490309 and the number 4 below it.

In Lean, for the pair 7435082747, 7435082751: both words are survivor words (`wHigh_wLow_survivors`), every integer of the two classes follows its word (`tie34_words`), and the two starts stand on the same number after 34 steps (`tie34_meet`). On the positive side the start ≡ 7435082751 has the smaller partner n − 4 (`tie34_pos`); on the negative side the start ≡ 7435082747 has the partner n + 4, smaller in size (`tie34_neg`). That these are among the first ties, and that no steep certificate reaches these classes for 15 of the 27 remainders, are the computations above, not Lean theorems.

**E. A test the theorem could have failed. Verified with S22's own script.** S22 ran its script to depth 14. Its tables of remainders share no code with parts A to D. Run to depth 22 here, it gives the same count for the two maps at every depth. The theorem requires that of the sieve of the definition below depth 34; that S22's code computes that sieve is checked by the script to depth 14 and, for depths 15 to 22, by the second referee's separate sieve (section 5). (A separate run to depth 25, eight minutes, also gave equal counts at every depth: 4,830,315 each at depth 25. That run is not part of the script.)

The same run shows how much the sieve gains. Two baselines: plain dropping (27 classes for each survivor word), and plain dropping with the modulo-9 test, which is S22's own starting point and leaves 15 of the 27.

| depth | survivor words | classes left | share of all 27 per word | removed beyond the modulo-9 test |
|---:|---:|---:|---:|---:|
| 12 | 226 | 2160 | 0.354 | 36.3% |
| 13 | 367 | 3630 | 0.366 | 34.1% |
| 14 | 734 | 6540 | 0.330 | 40.6% |
| 15 | 1295 | 12030 | 0.344 | 38.1% |
| 16 | 2114 | 20445 | 0.358 | 35.5% |
| 17 | 4228 | 37485 | 0.328 | 40.9% |
| 18 | 7495 | 69000 | 0.341 | 38.6% |
| 19 | 14990 | 126945 | 0.314 | 43.5% |
| 20 | 27328 | 238050 | 0.323 | 41.9% |
| 21 | 46611 | 422205 | 0.335 | 39.6% |
| 22 | 93222 | 782640 | 0.311 | 44.0% |

Beyond the modulo-9 test, path merging removes between 34% and 44% of the classes, a gain by a factor of 1.5 to 1.8. The share moves up and down from one depth to the next and drifts slowly in the sieve's favour over these eleven depths. The data do not say whether it keeps drifting. (A row of S22's table lets the partner's path be as long as the run's depth. For J = 3 the rows of runs to depths 6, 10 and 14 are the same numbers as in the run to 22; the script checks those three. For J = 4 they are not: the same script with four digits, run to depth 6, leaves 315 classes at depth 6 for either map, and run to depth 7 it gives 308 in its row for depth 6, which is the count of the definition for 3x + 1.)

**F. At finite height. Verified for 2 ≤ n ≤ 300,000, and for the record holders to 1,200,000; 3x + 1 only.** The sieve's rules are about large numbers. For an actual number n there are two counts of steps. Its **stopping time** is the number of steps until n itself goes below n. Its **merge depth** is the least K such that some smaller positive number meets the path of n with at most K steps on each side. The merge depth is never more than the stopping time. A control computes the merge depth straight from this definition for n up to 400.

Call a number slow if its stopping time is 20 or more. There are 8576 slow numbers in the range. On average their merge depth is 0.411 of their stopping time, and the median is 0.25: 4312 of them merge within a quarter of their stopping time (3894 of those lie on a smaller number's path, the first group below) and 5448 within half. The average mixes two groups.

- 3975 of them lie on the path of a smaller number: the smaller number reaches n itself within the merge depth. For these the merge depth is on average 0.064 of the stopping time. This is the predecessor test at finite height: n has a smaller ancestor (a number that is 2 modulo 3, for example, comes one step after a smaller number).
- The other 4601 average 0.711, and 1428 of them gain nothing.

Up to stopping time 129, the slower numbers are not helped less than the others. In each of the first six rows between 14.6% and 18.9% gain nothing (1428 of 8576 over all, one in six):

| stopping time | numbers | mean of merge depth / stopping time | median | gain nothing |
|---:|---:|---:|---:|---:|
| 20 to 29 | 5004 | 0.433 | 0.333 | 877 |
| 30 to 39 | 1669 | 0.387 | 0.219 | 243 |
| 40 to 59 | 1353 | 0.380 | 0.175 | 220 |
| 60 to 79 | 369 | 0.354 | 0.115 | 58 |
| 80 to 99 | 125 | 0.362 | 0.111 | 19 |
| 100 to 129 | 53 | 0.354 | 0.081 | 10 |
| 130 and more | 3 | 0.695 | 0.982 | 1 |

Of the 24 numbers with stopping time 110 or more, 13 merge within 16 steps (288615: 153 steps to drop, 16 to merge; 56255: 124 and 1) and 5 gain nothing.

The last row has three numbers and shows nothing by itself. To see what happens to the slowest numbers the script goes further for them alone: the successive record holders of the stopping time, from 27 up to 1,200,000, each with its merge depth computed straight from the definition (every smaller start is run).

| n | stopping time | merge depth |
|---:|---:|---:|
| 27 | 59 | 59 |
| 703 | 81 | 81 |
| 10087 | 105 | 72 |
| 35655 | 135 | 135 |
| 270271 | 164 | 161 |
| 362343 | 165 | 165 |
| 381727 | 173 | 9 |
| 626331 | 176 | 166 |
| 1027431 | 183 | 183 |
| 1126015 | 224 | 67 |

Five of the ten gain nothing, two gain 3 and 10 steps, 10087 gains 33 of its 105, and two gain most of their wait (381727 and 1126015). So the record holders go both ways. Inside the range to 300,000 the longest wait goes from 164 steps to 161, but that is an accident of where the range stops: up to 1,200,000 the longest stopping time is 224, at a number that merges after 67 steps. What the table by stopping time shows steadily, up to 300,000, is the share that gains nothing: about one slow number in six.

## 4. What this means

**The equal counts of S22 are explained.** With remainders modulo 27 they are forced up to depth 33, still equal at depth 34 without being forced (they differ there modulo 729), and unequal at depths 35 and 36.

**The sieve is almost blind to the sign, and that is consistent with what it is for.** A proof along this road would have two parts: every number above some bound N has a smaller partner; and every number up to N has been checked. The first part is a statement about large numbers. For 3x − 1 the same statement is expected to be true: every orbit of 3x − 1 computed in this vault (1 to 20000, S18) ends in one of three loops (1; 5, 7, 10; and the loop of 17), and that all orbits do is a standard open conjecture (from memory; not looked up for this note). If the first part holds for both maps, the difference between them sits entirely in the second part, the check of the small numbers.

In Lean, `reaches_of_coverage_on` is this shape for any set of starts and any set of loops: coverage above a bound plus a finite check gives "every orbit ends in the set". It is applied to the negative side alone, which is 3x − 1 (`reaches_of_sizeCoverage_neg`), and to both sides at once (`reaches_of_sizeCoverage`). The positive side, with the loop of 1, is `conjecture_of_coverage_above`, proved by the same induction in the terms of S22's Lean file. The coverage hypothesis is not proved for either side. A small picture of it, from the tests: among the numbers of size up to 300, positive and negative, the only ones with no partner smaller in size are 1, −1, −5 and −17, the least member of each loop.

So the mirror test does not condemn the sieve; nor does it speak for it. If coverage holds on both sides, the sieve cannot be where a proof learns that the answer is "1" and not "1, 5 or 17"; that would be learned from the small numbers.

**What it does not do.** It gives no reason why every large number should have a certificate at some depth. S22 already notes that full coverage is the conjecture restated. No depth finishes (the proposition for J = 2 and 3; computed to depth 40 for any J), the number of classes left grows with the depth (6540 at depth 14, 782640 at depth 22) while their share of all classes falls slowly (1.5% of all classes modulo 2^14·27, 0.69% at depth 22), and at finite height about one slow number in six is not helped at all, some record holders among them (part F, n up to 300,000; record holders to 1,200,000). The tie rule is exact, and rare: 10 words in 152 million at depth 34.

**Where a proof would have to work.** Not at a fixed depth: none finishes, by the proposition for the remainders S22 uses and by computation to depth 40 otherwise. A proof by this road needs, for each n, a certificate at a depth that grows with n. Averages do not help it, since every single n has to be covered, and part F shows numbers that nothing smaller joins before they drop by themselves: one slow number in six up to 300,000, and the record holders 27, 703, 35655, 362343 and 1027431. For those the earliest certificate is the drop itself, and that every number drops is the original problem. Nothing in this note or in S19 to S24 deals with them.

**The three tests, applied to this note.**

- *Mirror.* The note is the mirror test of S22 carried out exactly.
- *Cousin.* The proofs of the three lemmas never use the number 3; they hold for qx ± 1 with any odd q ≥ 3, with the height bound (2q)^K. So the near-blindness to the sign is not special to 3. The script does not compute any other q. During review, separate code that is not in the repo found mirror images and no class struck by a tie alone for q = 5 (depths 1 to 9, two digits) and q = 7 (depths 1 to 8, one digit).
- *No finite stage.* The proposition: every depth leaves some classes. The note makes no claim that a finite depth settles anything.

## 5. How this was checked

Two independent referees (fresh model sessions, each given the files and asked to break them, the second without sight of the first one's code) read the proofs line by line and recomputed the main numbers with code of their own.

The first recomputed the first tie at depth 34 by plain enumeration of all survivor words to length 36, the five pairs by direct arithmetic on integers up to 51 digits, tables A, B and D with a separate sieve, and compared the Lean statements with the sentences that cite them. It found no error in the mathematics and seven places where the first draft said more than had been shown. All were corrected. Two of its numbers (the table by J in part D and the 315 against 308 in part E) were recomputed with the script before being written here, and its enumeration method is now the second method of part C.

The proposition of section 2 and parts E and F were added after that. The second referee checked the proof of the proposition and tested it by searching whole inverse trees to depth 40; recomputed parts D and F, and the sieve of the definition at depths 15 to 22, where its counts equal those of S22's code (the script itself ties the two only to depth 14); and reran S22's script to depth 25. It found no error in the mathematics and three wrong readings in the draft. The draft said that at finite height the slowest numbers are helped least; its table by stopping time, now in part F, shows that is false. The draft gave the wrong reason why the proposition stops at J = 3; the remark after the proposition now gives the right one. And the draft measured the sieve's gain against plain dropping only, where S22's own baseline is the modulo-9 test; part E now shows both. Every number taken from that review was recomputed with the script first.

A third, narrower check read only the corrected passages against the data and recomputed part F with its own code. Every number matched. It found that one corrected sentence still said too much: "the worst case hardly moves" was true only because the range stopped at 300,000. It ran further and found record holders that merge early. The script now computes the record holders to 1,200,000 itself, and part F and the Answer were rewritten from that table. It also asked for the limits that are now stated on three sentences (the comparison with S22's code, the rows up to stopping time 129, and the all-odd classes in the vault index).

## 6. Check of S19 to S24

What was run or read on 15 December 2026.

- **Scripts.** `s20_prime_landings.py`, `s22_inverse_fibers.py`, `s23_pleccative_polarity.py` and `s24_color_faces.py` were rerun. Every number quoted in the four notes came out the same, and the fresh output of s20 is identical to the stored result file. These are reruns of the same code. Recomputed by other means: S22's sieve table by direct search (part A) and its equal-depth rows by word ties (part B). The collision pairs at 22 odd steps were found again by S8's method written again and by plain enumeration (part C).
- **Lean.** `Collatz/PrimeOrbit.lean` had never been compiled; its author had no Lean toolchain. It compiles with every proof unchanged. Only spacing and four `<;>` were tidied for the linter. It is now part of the `Collatz` library, and eight of its theorems are in the axiom audit: standard axioms only.
- **Proofs on paper.** Read line by line and found correct: the landing law and the gcd identity of S19 section 3; the height bound and the certificate formula of S22 section 2; the neutral-line computation of S23 section 2. Read, with the scripts' own assertions agreeing, and not rederived: the rest of S23 and S24. Read, plausible, and not checked beyond that: the closure statements of S19 sections 1 and 2 and its dimension argument (the value 0.94996 is the known one).
- **Nothing wrong was found in what the notes state.** Two things to know when using them: S22's remark that its equal counts are "not a theorem" is completed here; and S22's script is the sieve it describes only with its default of three digits (with `--digits 4` it is not; see the end of part E).

## Prior art

The sieve by path merging and by predecessors modulo 3^k: Barina (2025), as cited in S22. That 3x − 1 is 3x + 1 on the negative integers is classical. That numbers ≡ −1 modulo 2^K climb the most over their first K steps is immediate from the definition. The modulo-9 test is the one S22 takes from Barina; the exclusion of 2 modulo 3 and 4 modulo 9 is older in the verification literature (from memory). The pairs n, n + 4 are from S8 of this vault, which could not find them in print. Stopping-time records such as 27, 703, 10087, 35655 and 270271 are tabulated (Roosendaal's pages; from memory). I did not search the literature for the theorem or the proposition above; the facts they use are elementary, and no claim of novelty is made.

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s25_the_sign_in_the_sieve.py     # about five minutes, 3 GB of memory
.venv/bin/python -m pytest tests/test_lean_sieve_mirror.py
cd lean/CollatzHopf && lake env lean Collatz/SieveMirror.lean
```

## Related

[[Intersecting Inverse Fibers]] · [[Two Numbers With One Drop]] · [[Prime Orbit Generic Boundary]] · [[Three-Sign Polarity]] · [[Colored Carry Faces]] · [[00 Index]]

Sources: David Barina, *Improved verification limit for the convergence of the Collatz conjecture*, J. Supercomputing 81, 810 (2025), https://link.springer.com/article/10.1007/s11227-025-07337-0 (as cited in S22; not reread here).
