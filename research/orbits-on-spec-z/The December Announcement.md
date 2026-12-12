---
tags: [alpoge, abc, riemann-hypothesis, absolute-shtukas, status]
status: sourced-summary
created: 2026-12-10
---

# The December Announcement (S5)

**Question.** "With the latest work from Alpöge this gets really interesting." What was announced, how solid is it, and what would each part give for Collatz?

**Answer.** Two things are in circulation. A machine-checked proof of the Riemann hypothesis, released as Lean code on 20 November 2026, with audits and one dispute. And a post of 7 December 2026 claiming a list of results, among them the abc conjecture and "a plausible candidate notion of absolute shtuki", said to follow from one new definition. For the second, statements only: neither proofs nor the definition had been published by 10 December. There is no Collatz work in either. Taken at face value, the Riemann hypothesis gives the error terms of [[Primes as Loops Around 2]]; abc gives a clean statement about a single odd step and nothing new about cycles; effective Roth does not apply to log₂3; and the shtuka definition cannot be assessed until it exists in public.

Script: `scripts/s05_abc_on_one_step.py`. Numbers: `results/s05_abc_on_one_step.json`.

## 1. What this account rests on

I could not open alpo.ge or the post from this session (the network refused both). What follows comes from press coverage found by search, the abstracts of two arXiv audits, and the first pages of one of them. Quotations of Alpöge are as reported in that coverage, not read at the source.

**The Riemann hypothesis (20 November 2026).** A Lean 4 archive of 175,187 files and 17.4 million lines whose final statement is Mathlib's Riemann hypothesis, with a short note and no paper.

- Schiller's audit (arXiv:2611.37492) rebuilt it from source without error and reports that the result depends only on Lean's three standard axioms. It does not certify the mathematics. It discusses a critique by Nielsen that some of the proof's geometric witnesses are trivial or degenerate, and argues this does not by itself invalidate a kernel-checked theorem.
- Askianakis (arXiv:2612.00887) traced 58 steps of the proof to earlier techniques, and says the proof covers the Riemann hypothesis and the generalised one for Dirichlet L-functions. He also writes that a reconstruction from prior work "remains conditional on a shared weighted prime-power estimate". His first page mentions that the proof works in an Iwasawa tower.

So: accepted by the proof checker according to independent builds, not yet understood by people, with at least one open dispute. I cannot add to that.

**The post (7 December 2026).** As reported: Alpöge, an unnamed colleague and Claude; a single new definition ("the right definition"); and the claims

1. abc over number fields, in a uniform form "optimal to first order", with Szpiro's conjecture;
2. effective Roth, including the subspace theorem;
3. effective Mordell, including the Shafarevich conjecture;
4. Vojta's conjecture, including Bombieri–Lang;
5. effective Zilber–Pink for mixed Shimura varieties;
6. "a plausible candidate notion of absolute shtuki", with the remark that on this and perhaps other items Scholze and collaborators were there first.

And the sentence the prompt refers to: "Personally it feels like finally being able to meet the integers for the first time."

Coverage agrees that no proofs accompany the post. One critical post says the release contains no files for item 6; its author has a stake, so weigh it accordingly. Until a definition is published there is nothing to test against Collatz.

## 2. Item by item, for Collatz

**The Riemann hypothesis for Dirichlet characters.** Gives square-root error terms for the primes in each dropping class. Worked out and checked to 10⁹ in [[Primes as Loops Around 2]]. No bearing on orbits.

**abc, on one odd step — Verified.** An odd step is the equation 3n + 1 = 2^v·m. abc compares 3n + 1 with the radical of 3n(3n+1), the product of the distinct primes involved. Define the quality of the step as log(3n+1)/log rad(3n(3n+1)). abc says that for every ε only finitely many steps have quality above 1 + ε. In words: *an odd number and its successor cannot both be built from few, repeated primes.* Among odd n below 10⁸ there are 124 steps of quality above 1. The best:

| n | 3n + 1 | lands on | quality |
|---|---|---|---|
| 6,903,125 = 5⁵·47² | 2¹⁸·79 | 79 | 1.450 |
| 63,333,333 = 3⁸·7²·197 | 2⁷·5⁷·19 | 1,484,375 | 1.404 |
| 5,013,333 = 3⁶·13·23² | 2⁹·5⁴·47 | 29,375 | 1.276 |
| 2,722,815 = 3⁸·5·83 | 2·11·13⁵ | 4,084,223 | 1.245 |
| 52,083 = 3⁴·643 | 2·5⁷ | 78,125 | 1.212 |
| 87,381 = 3²·7·19·73 | 2¹⁸ | 1 | 1.137 |
| 21 = 3·7 | 2⁶ | 1 | 1.113 |

The first row is one odd step followed by eighteen halvings, from seven digits to 79. abc is a quantitative form of fact B of [[Primes and the Circuit]] (n and 3n+1 share no prime): a step that divides by a large power of 2 and lands on a small m forces n itself to be nearly squarefree. That is a true and pleasant statement about steps. It says nothing about whether orbits come down.

**abc, on cycles — weaker than what is known.** A cycle needs 2^e − 3^s to divide c_w, so everything turns on how small |2^e − 3^s| can be. abc gives |2^e − 3^s| > 2^((1−ε)e): a loss of ε·e bits. Baker's method already gives a loss of only C·log e bits, effectively (C about 13; Rhin 1987, from memory). At the convergents of log₂3 the actual loss is under 10 bits up to e = 485:

| e, s | 8, 5 | 19, 12 | 65, 41 | 84, 53 | 485, 306 |
|---|---|---|---|---|---|
| bits lost in 2^e − 3^s | 4.3 | 6.2 | 6.5 | 8.9 | 9.9 |

So abc adds nothing to the cycle problem, where the rigorous frontier is Hercher (2023) by Baker-type bounds and computation.

A correction to an older note. [[The +1 Perturbation]] says the Collatz case "has rad = 6 on the scaffold, making it the hardest case of abc". It is the other way round. Equations in the primes 2 and 3 alone are the case where effective results have existed since Baker. What abc adds is control when *other* primes enter, that is, in the factorisations of n and m.

**Effective Roth.** Roth's theorem is about algebraic numbers. log₂3 is transcendental (Gelfond–Schneider), so no form of Roth applies to it. Its approximation by fractions is controlled by Baker's theory, effectively. The assessment of 2026-09-10 already flagged the use of Roth in [[Bit Destruction Bound]]; an effective Roth would not repair it and none is needed.

**Effective Mordell, Vojta, Zilber–Pink.** Statements about rational points on curves and higher-dimensional varieties. I know of no link to Collatz and do not see one.

**The absolute shtuka.** Unknown. [[Deleting the Carries]] shows what it would have to do to matter here: where shtukas exist the problem is easy for an unrelated reason, and the integer problem is hard because of the archimedean point. One inference, labelled as mine: the other items on the list (abc, Vojta) are all statements about heights, which is the technical name for size measured at every point including infinity. A definition that yields them must treat the archimedean point together with the primes. That is the one property an object would need to say anything about orbits.

## 3. What to look for when the definition appears

1. Is the point at infinity part of the object, on the same footing as the primes?
2. Can it have two legs at two *different* primes? Collatz needs them at 2 and 3 ([[Three Points]] §5).
3. What replaces the Frobenius, and on what does it act?
4. Does it say anything about addition? The +1 is the whole of the problem, and abc is the one item on the list that is about addition.
5. Does it distinguish +1 from −1? Anything that does not cannot bear on the conjecture.

## Sources

- Schiller, *Does a Trivially True Predicate Invalidate a Kernel-Checked Proof?*: https://arxiv.org/abs/2611.37492
- Askianakis, *Recombining earlier mathematics in an AI-assisted proof*: https://arxiv.org/abs/2612.00887
- Scientific American: https://www.scientificamerican.com/article/anthropic-employee-claims-to-have-toppled-several-of-maths-most-famous-problems/
- OfficeChai, the eight results: https://officechai.com/ai/these-are-the-8-new-mathematical-results-anthropics-levent-alpoge-says-he-has-proved-with-claude-explained/
- OfficeChai, the announcement: https://officechai.com/ai/after-riemann-hypothesis-proof-anthropics-levent-alpoge-says-he-has-used-claude-to-prove-the-abc-conjecture-vojta-and-effective-mordell/
- The Decoder: https://the-decoder.com/anthropic-bans-cryptanalysis-with-claude-as-its-own-mathematician-claims-breakthroughs-in-number-theory/
- Vibe Math Lab: https://vibemathlab.com/news/levent-alpoge-abc-conjecture-vojta-zilber-pink-claude-claim-2026-12
- i10x: https://i10x.ai/news/abc-conjecture-proof-claim-claude-levent-alpoge-what-is-out
- A paraphrase of the post on X: https://x.com/MehmetMars7/status/2130083816026841213
- The critical post about item 6: https://mariasmith732266.substack.com/p/anthropic-alpoge-and-openai-stole
- Alpöge's site (not reachable from this session): https://alpo.ge/

## Reproduce

```bash
.venv/bin/python research/orbits-on-spec-z/scripts/s05_abc_on_one_step.py
```

## Related

[[Primes as Loops Around 2]] · [[Deleting the Carries]] · [[Three Points]] · [[00 Index]]
