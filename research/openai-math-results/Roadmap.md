---
tags: [openai-math, roadmap, abc, chowla, riemann-hypothesis, lean]
status: plan
created: 2026-12-12
---

# OpenAI's math release against this repository: the plan

**The request.** Check out https://github.com/openai/math as a submodule, scan all of its results, and see whether any of them helps with the problems this repository is stuck on, ideally as a formal Lean proof. Two later additions: look at the abc paper in particular, and reframe the work "in terms of the multiplicative numbers" with the roots-of-unity work in mind. (The dictation read "pleccative / plicative numbers"; I am reading that as *multiplicative*. If that is wrong, say so and task M below changes.)

**Where things stand after the first scan.** The submodule is at `external/openai-math`, pinned to OpenAI's commit of 12 December 2026 (`0a7d702`): 748 manuscripts in 379 families, about 42% of the headline results with Lean statements and proofs.

- No manuscript mentions Collatz, 3x + 1 or Syracuse. Any help is indirect.
- Nothing in the collection reaches the three open statements of `Lean Attack on Collatz` (`NoCycle`, `Bounded`, `CST`). I do not expect a proof of the conjecture, or of any of the three, to come out of this. The plan below says what can honestly be had instead.
- Every OpenAI result is a claim by its authors. The manuscripts are unrefereed. Where a Lean statement exists we have **not** rebuilt their proof; we use the statement as a named hypothesis, the way `Collatz/Abc.lean` and `Collatz/Rhin.lean` already do.

## What bears on our work (first verdicts)

| OpenAI family | Their claim | What it could give here | First verdict |
|---|---|---|---|
| 383 abc (the paper you linked) | For coprime a + b = c: c ≤ K·rad(abc)^(1+δ), with K explicit and computable | Replaces Alpöge's statement-only release as the hypothesis of `Collatz/Abc.lean`; a size gap between 2^k and 3^s | Usable, weak. Their K is a tower of four exponentials, so for powers of 2 and 3 the classical bound of Rhin (already our `RhinBound`) stays far stronger. What is new is one sentence in their Lean file: beyond the cutoff, c < rad(abc)^(1+δ) with no constant at all. |
| 007 two-point Chowla, corrected Elliott | The sign λ(n) = (−1)^(number of prime factors) is uncorrelated between two different straight-line functions of n, with a saving of a power of log | A theorem where we only had measurements: the prime factorisation of n says nothing about the factorisation of its Collatz successors and of its dropping destination | The best fit. Directly on the "does factorisation carry anything" question of the tree thread and the Spec Z thread. |
| 384 Riemann hypothesis for Dirichlet characters | All zeros on the line | `Primes as Loops Around 2` (Spec Z, S4) was conditional on exactly this for the characters of 2-power modulus; also an explicit "first prime on every road" bound | Turns S4's conditional statements into consequences of one named claim. |
| 012 largest prime factors of n and n + 1 are independent; 011 prime factors of p − 1 | Statistics of the factorisation of a neighbour | The coordinate n + 1 is where an odd step is a pure multiplication by 3/2 (the district of S10) | Adjacent. Worth one short note, no more. |
| 382 Schanuel, Leopoldt (2-adic logarithms algebraically independent) | Transcendence | The 2-adic angles of S10 and S13 | Adds nothing we can use: the angle already determines the number. |
| 029 Artin's primitive roots, 148 self-similar measures, 153 Bernoulli convolutions, 017 irrationality exponent of π | — | Looked for a use (orders of 2 and 3 mod p, the carry as a self-similar measure, an exponent for log₂3) | Not applicable as stated; reasons go in the catalogue. |
| 378 ETH, 379/107 matrix multiplication | — | — | Already checked in earlier notes; no relation. |

## The work, in order

**C. The catalogue.** `Catalogue.md`: every one of the 379 families with a verdict (bears on our work / adjacent / no relation) and a one-line reason, generated from their `CONTENTS.md` plus a hand-written verdict file, so that "the entire repo was scanned" is checkable.

**A. The abc paper.** Read the paper and its Lean statement in full. Write `The abc Paper.md`: what is claimed, how big the constants are, and what it does for (1) the gap between 2^k and 3^s, (2) cycles, (3) a single odd step (S5 of the Spec Z thread, as a theorem). Lean: `Collatz/OpenAIAbc.lean` transcribes their statement and proves that it implies the hypothesis `Abc.NaturalInequalityAt` that `Collatz/Abc.lean` already works from, so every conditional theorem there becomes a consequence of their statement.

**L. The sign of the factorisation across a step.** Lean: `Collatz/Liouville.lean` transcribes their Chowla statement and proves, from it, that λ(n)·λ(T^k(n)) averages to zero on every residue class whose first k steps contain an odd step, with their rate. Then the same for the dropping destination, using the density theorem already in `Collatz/Density.lean`. Script: measure the same sums to 10^8 and compare with the predicted limit (−1)^k/2^k coming from the all-even class.

**M. The multiplicative picture.** A number carries two kinds of multiplicative information. The first kind is its characters: roots of unity read off n modulo something (the 2-adic address of S10, the operator K_p of the generations note). These are "pretentious" in the language of Elliott's conjecture, and their passage through a Collatz step can be computed exactly, as sums of roots of unity. The second kind is everything else (λ, μ, the large prime factors), and OpenAI's family 007 says it is destroyed by one odd step. The note `The Multiplicative Picture.md` works this out with computed tables: which characters survive a step, with what coefficient, and where the earlier eigenvalue theorem (−½·χ(2) for χ(3) = −1) sits in it.

**P. Primes on roads.** `Primes on Roads under the Riemann Hypothesis.md`: restate S4 with its hypothesis named as OpenAI's Lean statement, add the explicit bound for the first prime on each road, check it on the existing 10^9 data.

**S. A known theorem about cycles, in Lean.** Independent of OpenAI, and on our own list of next steps: Steiner's theorem (1977) that there is no cycle with a single rising stretch, proved in Lean from `RhinBound` and the existing `no_small_cycle`. The same argument run with OpenAI's abc in place of Rhin excludes such cycles only beyond a length that is a tower of exponentials; putting the two side by side shows exactly how much weaker abc is here.

**X. What does not help, and why.** One note, so the next session does not repeat the search.

## Checks

- Lean: no `sorry`, no new axioms; new headline theorems added to `Collatz/Audit.lean`; `scripts/check_sources.py` passes.
- Python tests `tests/test_openai_math_*.py` and `tests/test_lean_*.py`: each Lean statement is checked on small cases by independent code; each number in a note comes from a results file.
- The three barrier tests (mirror 3x − 1, cousin 5x + 1, no finite stage) are applied to every new statement and the result is written next to it.
- A reviewer who has not seen the work reads the prose against the Lean statements before the pull request.

## Labels

**Claimed (OpenAI)**: stated in their release, not checked by us. **Proved here**: follows by a proof in this repository, possibly from a named hypothesis. **Verified**: computed, with the bound. **Known**: in the literature, cited. **Not applicable**: looked at, with the reason.
