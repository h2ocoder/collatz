---
tags: [research, openai-math, index, lean, abc, chowla]
status: verified
created: 2026-12-12
---

# OpenAI's maths results against this repo — Index

**The prompt.** "Check this out into a Git submodule … scan … maybe the entire repo results … and see if there's anything in there that could help us try to solve some of the problems we're trying to solve, close some of the gaps … take some of the results and really try to think about what we built and work this into a formalized Lean proof." Two additions followed: look at the abc paper, and reframe the work "in terms of the pleccative numbers", with the roots-of-unity work in mind. The first pass misread that word as "multiplicative" (note O5). The question as asked, a third sign of number, is answered outside this vault in [[Pleccative Numbers]].

**The one-line answer.** Of the 379 result families in `github.com/openai/math`, five apply to objects in this repo and sixteen are near misses. None reaches the three open statements (`NoCycle`, `Bounded`, `CST`), and each of the five holds equally for 3x − 1, so none can. What the pass did produce: three new conditional theorems in Lean that use OpenAI's statements as hypotheses, one known theorem from our own list machine-checked, an exact yardstick for how far the abc paper is from mattering for cycles, and a sharper way to say where the difficulty of the problem sits.

**Status of OpenAI's claims.** Every statement taken from the release is labelled **Claimed (OpenAI)**. The manuscripts are unrefereed and, by the release's own README, were written by a model. No OpenAI proof was rebuilt here. In our Lean library their statements are hypotheses of theorems, never axioms.

## What was found

| # | Note | Result in one sentence | Label |
|---|---|---|---|
| O1 | [[Catalogue]] | All 379 families with a verdict each: 5 bear on our work (003, 007, 382, 383, 384), 16 are adjacent, 358 have no bearing; no manuscript mentions Collatz. | Our reading of the release |
| O2 | [[The abc Paper]] | OpenAI's effective abc implies the free-constant abc hypothesis our library already worked from, with a constant that is a tower of exponentials (it does not give Alpöge's smaller constants); on the gap 2^k − 3^s it never says more than the better of Rhin's 1987 bound and the trivial bound; it gives one sentence about a single odd step. | Proved here, conditional on Claimed (OpenAI) |
| O3 | [[Steiner's Theorem in Lean]] | The only cycle that rises once and falls once is 1 → 2 → 1, machine-checked from Rhin's bound; with abc in its place the same proof needs a constant below about 10^368. | Known (Steiner 1977); formalized here, conditional on `RhinBound` |
| O4 | [[Liouville Across a Step]] | The average of λ(n)·λ(T^k n) tends to (−1)^k / 2^k: only the halvings are remembered; measured to 6.7 × 10⁷ with deviations the size of random noise. With a logarithmic average the class-by-class statement follows from Tao's published 2016 theorem and needs nothing from OpenAI. | Proved here, conditional on Claimed (OpenAI), or on Known (Tao 2016) for the logarithmic form; Verified numerically |
| O5 | [[The Multiplicative Picture]] | Described by characters modulo p, halving and tripling are fixed turns, and the + 1 spreads each character over all the others with equal weight (every off-diagonal entry has size exactly 1/(2√p)). Conditional on OpenAI's Elliott statement, a multiplicative function that keeps a correlation across a step has to imitate a character. Measured on 438 primes: the eigenvalues of a step do not follow the law for two random shuffles, and the largest stays near 0.695 at a typical prime, below both the random control (0.712 to 0.723 for primes from 300 on) and the edge 0.7071 of the random law. | Known ingredients; assembled and verified numerically here; the Elliott part is conditional on Claimed (OpenAI) |
| O6 | [[What Does Not Help]] | The sixteen near misses, why each does not apply, and a watch list for the next release. | Our reading |
| O7 | [[Tensor Geometry]] | Family 382 was first judged from its headline theorems and called qualitative; that was wrong. Its Lean page claims irrationality exponent 2 for numbers that include log 2 / log 3, which would put the smallest element of a long cycle below about the square of its length; used through the smallest element, no bound on the gap between 2^k and 3^s can say more. Orbits written as tensors in the two simplest ways (a table of itineraries; a chain of 2 × 2 blocks) are the same tensor for 3x + 1 and 3x − 1 up to a relabelling or one change of sign, so ranks and OpenAI's costs cannot rule out cycles there; in the chain, what separates the two is the sign of the entries. With one slot per binary digit the ranks do differ, from two steps on, but by no more than a carry: a factor of at most k across any cut after k steps, and 2 or less on the natural ones; what that means for cycles is open. OpenAI's own pricing rule (slots pinned to points of a plane, half the perimeter for a shared label) gives the same answer: in any placement the two problems differ by at most one bit passed along the digits, and in two small cases, with each parity pinned on its own digit, the rule forces a value: three steps of 3x + 1 cost half the perimeter of a triangle and three steps of 3x − 1 cost two of its sides. | Proved here (Lean), conditional on Claimed (OpenAI); the mirror argument and the two bounds are Proved here and Verified; the digit-level ranks are Verified for k ≤ 5; the price bound is Proved here on paper from four of the rules OpenAI state (unconditional for the average of log-ranks over cuts, which obeys those four; for OpenAI's own price it needs their theorem) |
| O8 | [[The Connected Spectrum]] | Not an OpenAI paper: Vrana and Zuiddam state (preprint, proofs not checked here) that the measuring rules of the theory behind [[Tensor Geometry]] form one piece, each joined by a path to a few base rules. The repo owner asked whether that is a shadow of the Collatz directed tree. The paper has a section on directed graphs, and a finite piece of the Collatz graph is one. Applied to it, every rule of that section gives the number of points off the loops plus the value of each bare loop, so the tree is erased. On 1..1000, with the map written the short way, every rule gives 3x + 1 exactly 999; no rule gives 3x − 1 less than 998 or more than 1000, or 5x + 1 less than 997 or more than 1000 (written the plain way the ranges are 999 to 1000, 997 to 999, 997 to 1000). The rules report the loops inside the piece and cannot exclude others. This is about the paper's rules for directed graphs; other set-ups were not examined. On the digit tensor the paper's base rules give 2 on every slot for all three maps. | Claimed (Vrana–Zuiddam) for the paper; the statement about pieces is Proved here on paper and Verified on small cases, except that the bottom of each range and the values in between are reached, which rests on the paper's Corollary 7.9 (Claimed) |

The plan this vault was built from is [[Roadmap]].

## The Riemann hypothesis for characters

Family 384 states, in Lean, the Riemann hypothesis, its generalisation to primitive Dirichlet characters, and the extended form for Dedekind zeta functions (`external/openai-math/lean/ComparatorChallenges/ExtendedRiemannHypothesis.lean`). Family 003 is a separate, weaker statement: no zeros of any Dirichlet L-function with real part above 7/8. Both are **Claimed (OpenAI)**.

Several statements in the Spec Z vault were already written as conditional on exactly this hypothesis:

| Where | What is conditional |
|---|---|
| `research/orbits-on-spec-z/Primes as Loops Around 2.md` (S4) | The count of primes in a dropping class D obeys \|π_D(x) − density(D)·π(x)\| ≤ C·√x·log x. |
| same note | The race between classes: class 3 trails by ½·√x / log x on average, and trails for 99.59% of all x. This needs a second hypothesis as well, the linear independence of the zeros. |
| `The Powers of a Prime.md` (S7), §2 | Riemann's weighted count of prime powers has mean zero in every residue class. |
| `The Gaussian Lens.md` (S16) | The same kind of statement for Gaussian primes, with Hecke characters; the size was not derived. |

What changes: little. S4 (its section 5) already recorded this for the Lean proof of the Riemann hypothesis released on 20 November 2026, which [[The December Announcement]] describes (`research/orbits-on-spec-z/The December Announcement.md`). OpenAI's release states the same hypotheses in its own Lean library, with a manuscript, and adds the separate and weaker family 003. We did not determine whether the November archive and family 384 are the same proof. If either stands, the square-root error bound in each dropping class is a theorem. With family 003 alone the error would be x^(7/8 + ε), which is weaker but is still a power saving.

What does not change: the race statements also need linear independence of the zeros, which no result in the release addresses. And none of this was added to our Lean library: getting from the hypothesis to a prime count needs the explicit formula (the identity that writes a count of primes as a sum over the zeros), which is not in Mathlib.

The mirror test applies here too. Dropping classes of primes are defined by residues modulo powers of 2, and the classes of 3x − 1 are the same kind of object. A statement about how evenly primes fill such classes says nothing about which map has cycles.

## Lean

New files in `lean/CollatzHopf/Collatz/`:

| File | Contents | Hypotheses it names |
|---|---|---|
| `Circuits.lean` | `IsCircuit`, Steiner's equation, `steiner_of_rhin`, `circuit_unique_of_rhin`, `circuit_bound_of_abc`, `steiner_of_abc`, `mirror_circuit` | `RhinBound`; `Abc.NaturalInequalityAt 1 K` |
| `OpenAIAbc.lean` | Transcription of OpenAI's effective abc; the bridge to `Collatz/Abc.lean`; `odd_step_abc`; circuits beyond the cutoff | `OpenAI.ExplicitAbcBound`, `OpenAI.LogRadicalBound`, `OpenAI.StrictCutoff` |
| `OpenAIExponent.lean` | `cycle_min_le_of_exponent`, `cycle_min_le_of_exponentTwo`, `nontrivial_cycle_of_exponent_of_verified`: the smallest element of a cycle against an irrationality exponent for log 2 / log 3 | `OpenAI.LogRatioExponent w N`, `OpenAI.LogRatioExponentTwo` (the second is OpenAI's claim, stated directly for log 2 / log 3; their definition of the field of periods is not transcribed) |
| `Liouville.lean` | Transcription of OpenAI's two-point statements; `liouville_iterate_average_of_logSaving`; `elliott_class_of_affineCorrectedElliott`; `log_average_class_of_tao`; the mirror and cousin versions | `OpenAI.LiouvilleLogSaving`, `OpenAI.AffineCorrectedElliott` (claims of OpenAI); `OpenAI.TaoLogChowla` (a published theorem of Tao, 2016, kept in the same namespace only because it lives in the same file) |

No `sorry`, no added axiom, no `native_decide`. The audit file `Collatz/Audit.lean` listed 153 headline theorems when this thread closed (180 since 15 December 2026, after S25 of the Spec Z vault); each depends only on the three standard axioms.

## How to rerun

```bash
# the catalogue (reads the submodule as data, in isolated mode)
.venv/Scripts/python.exe -I research/openai-math-results/scripts/build_catalogue.py

# the measurements
.venv/Scripts/python.exe research/openai-math-results/scripts/liouville_step.py
.venv/Scripts/python.exe research/openai-math-results/scripts/multiplicative_basis.py
.venv/Scripts/python.exe research/openai-math-results/scripts/tensor_orbits.py
.venv/Scripts/python.exe research/openai-math-results/scripts/spectrum_connected.py

# the cross-checks of the Lean statements and of the measurements
.venv/Scripts/python.exe -m pytest tests/test_lean_circuits.py tests/test_lean_liouville.py \
    tests/test_openai_math_liouville.py tests/test_openai_math_multiplicative.py \
    tests/test_openai_math_tensor.py tests/test_openai_math_spectrum.py

# Lean: source scan and axiom audit (from lean/CollatzHopf)
python scripts/check_sources.py
lake env lean Collatz/Audit.lean
```

The submodule is at `external/openai-math`, pinned to commit `0a7d702` (12 December 2026). It is shallow. Nothing inside it is built or run.

## What this vault does not do

- It proves nothing about the Collatz conjecture.
- It does not check any of OpenAI's proofs, in Lean or on paper. A text search of their abc folder for `sorry` is not a build.
- It does not make the conditional theorems unconditional. If a claim of OpenAI's fails, the theorems that name it as a hypothesis stay true and become empty.
- Note O5 answers a question that was not asked: it read "multiplicative" for "pleccative". The pleccative question is answered in [[Pleccative Numbers]] (`docs/Explorations/`, script `scripts/pleccative/`).

## Open after this pass

1. **Chowla with the number of steps growing.** The Liouville law is for a fixed number of steps. Along an orbit one needs about log n steps. The manuscript asserts no uniformity in the coefficients.
2. **Two rising stretches in Lean.** Steiner's theorem is the one-rise case. The next case (Simons 2005) needs, as we understand the method, the convergents of log₂ 3 inside Lean. Also not in Lean: the rotation step that says every one-rise cycle has a start satisfying `IsCircuit`.
3. **A constant one can write down.** `steiner_of_abc` shows that an abc inequality at exponent 2 with constant below about 10^368 would give Steiner's theorem without Rhin's bound. Nobody has announced one. The threshold comes from this library's 2966-step verification and would rise with a longer one.
4. **Family 012 for a pair of linear forms.** It would say the largest prime factors of n and of its Collatz successor are independent.
5. **Rebuilding OpenAI's Lean proofs** for families 007, 382 and 383 under their own toolchain, so that "Claimed" can become "Checked here". This is a build job, not a research job, and was left out on purpose: it means running a large third-party build.
