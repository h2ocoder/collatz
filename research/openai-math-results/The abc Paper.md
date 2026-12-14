---
tags: [research, openai-math, abc, lean, cycles]
status: verified
created: 2026-12-12
---

# The abc paper

Part of [[00 Index|OpenAI's maths results against this repo]].

**The question.** OpenAI's release contains a manuscript called "The abc conjecture" (family 383, dated 11 December 2026) and a Lean formalization of an explicit version. Can we use it?

**The short answer.** We can state it and plug it into our Lean library, and that is now done. It then says nothing about the gap between powers of 2 and 3 beyond what the library already had: a refereed theorem from 1987, carried as a hypothesis, and in one corner the trivial bound. It gives one clean sentence about a single odd step. It cannot tell 3x + 1 from 3x − 1, so it cannot settle the conjecture.

**How the manuscript argues (added 13 December).** Its outline says the proof uses OpenAI's pricing rule for tables pinned to points of a plane to compare its linear maps with its local estimates (the section "Arithmetic tensor geometry" of the manuscript, with four points). That rule is described in [[Tensor Geometry#OpenAI's price on the digit tensor]]. We did not follow the argument, and nothing in the verdict above depends on it.

## What abc says

Take three whole numbers with a + b = c and no common factor. The **radical** of a number is the product of its distinct primes: rad(72) = rad(2³·3²) = 6. The abc conjecture says that c cannot be much bigger than rad(a·b·c).

In the words of this repo: a number "built from few primes, used many times" has a small radical. abc says you cannot add two such numbers and land on a third. The primes of a, b and c have to be numerous or large somewhere.

The best example of the shape 1 + 3n = c with n below 20,000 is

> 1 + 2·3⁷ = 5⁴·7, that is, n = 1458 and 3n + 1 = 4375.

Here c = 4375 and rad = 2·3·5·7 = 210, so c is about rad^1.568. This is a known high-quality abc triple. It is not a Collatz step: 1458 is even, so the map halves it. Among odd n below 20,000, where 3n + 1 is the step the map takes, the best is

> n = 19,845 = 3⁴·5·7², which lands on 3n + 1 = 59,536 = 2⁴·61².

There rad = 2·3·5·7·61 = 12,810 and c is about rad^1.162. (Both verified here: `tests/test_lean_circuits.py`.)

## What the paper claims

Everything in this section is **Claimed (OpenAI)**. The manuscript is unrefereed. The release's own README says the manuscripts were written by a model and that unformalized results "could have issues".

| Item | Statement |
|---|---|
| Theorem A (paper) | For coprime a + b = c and ε > 0, with N = 1 + ⌈1/ε⌉: c ≤ max( tow₆(10¹⁵·N), rad(abc)^(1+ε) ). Here tow₆ is six exponentials stacked. |
| `explicit_abc_bound` (Lean) | For every δ > 0: c ≤ cutoff(δ) · rad(abc)^(1+δ), with cutoff(δ) = 3^H, H = 2^(D³), D = 2^(L⁵⁰), L = 2^⌈64000/η⌉, η = δ/(1+2δ). |
| `log_radical_bound` (Lean) | For 0 < η < 1/2: if log c ≥ H(η) then log rad(abc) > (1 − η)·log c. |
| `strict_cutoff` (Lean) | Every triple with c ≥ cutoff(δ) has a smaller ratio c / rad^(1+δ) than the triple 1 + 1 = 2. |

Three things to know before leaning on it:

1. **The paper's tower and the Lean tower are different.** The paper has six stacked exponentials; the Lean cutoff has four, over a smaller base. The Lean file says its constants come from a manuscript titled "Effective abc and exceptional hypersurfaces for higher sums". We did not find a manuscript of that title in the release.
2. **The explicit bound is not proved inside this paper.** It is deferred to an appendix of a companion manuscript, and that companion cites lemmas of this one. We have not checked that the two close up.
3. **We have not rebuilt OpenAI's Lean proof.** Their statement file ends in `sorry` by design (it is a challenge statement; the proof is in their `OAI` library, whose abc folder has 332 files). Their toolchain is Lean 4.34.1, ours is 4.35.0-rc3. A text search of their abc folder found no `sorry` and no added axiom. That is a search, not a build.

The manuscript says it makes "no claims of priority" against Alpöge's announcement of 7 December ([[The December Announcement]], at `research/orbits-on-spec-z/The December Announcement.md`, covers that announcement).

## What we did with it

The statements are transcribed into `lean/CollatzHopf/Collatz/OpenAIAbc.lean` as **propositions**, with the same binders in the same order as OpenAI's file. They are used only as hypotheses. Nothing is an axiom, and nothing below depends on the claim being true.

| Lean theorem | In words | Label |
|---|---|---|
| `naturalInequalityAt_of_explicitAbcBound` | OpenAI's statement implies the abc hypothesis our library already worked from (`Abc.NaturalInequalityAt`, which has a free constant K), with K = cutoff(δ). Every theorem of `Collatz/Abc.lean` that is stated for a free constant then follows with that constant. The three theorems stated with Alpöge's own constants (`comma_gap_sharp_of_abcInequality`, `comma_gap_flat_of_abcInequality`, `cycle_min_of_abcInequality`) do not follow: his constant 2^2^2^(12n+90) is smaller than OpenAI's at every exponent both cover. | Proved here |
| `comma_gap_sharp_of_openai` | For 3^s < 2^k: 2^k ≤ cutoff(δ) · (6·(2^k − 3^s))^(1+δ). | Proved here, conditional |
| `comma_log_gap_of_logRadicalBound` | Beyond the height threshold: 2^k − 3^s > 2^((1−η)k) / 6, with no constant in front. | Proved here, conditional |
| `odd_step_abc`, `odd_step_of_openai` | Write 3n + 1 = 2^v · m. Then 3n + 1 ≤ K · (6 · rad(n) · rad(m))^(1+ε). | Proved here, conditional |
| `circuit_bound_of_openai` | A cycle that rises once and falls once, with a odd steps, has 4^a < 144 · cutoff(1) · 3^a. | Proved here, conditional |
| `circuit_beyond_cutoff_of_openai` | There is no such cycle, other than 1 → 2 → 1, whose length k has 2^k ≥ cutoff(1). | Proved here, conditional |

All of these pass the axiom audit (`Collatz/Audit.lean`): they depend on the three standard axioms only.

### The one sentence about a single step

`odd_step_abc` reads: **an odd number and the number its odd step lands on cannot both be built from few repeated primes.** If n is a product of high prime powers, the odd part of 3n + 1 has a large radical, and the other way round. The Spec Z vault said this in prose in S5; it is now a machine-checked consequence of the abc hypothesis.

This is a statement about one step. It does not chain: the radical of the landing point says nothing about the next step, because an odd step forgets the odd prime factors of n entirely (S1 of the Spec Z vault).

## How large the constant is

At exponent 2 (δ = 1): η = 1/3, so L = 2^192000 and

> cutoff(1) = 3 ^ 2 ^ ( 2 ^ (3 · 2^9,600,000) ).

The number of atoms in the observable universe is about 2^266. The cutoff is not a number anyone can compute with. So "c ≤ cutoff · rad²" is silent about every triple that can be written down. The same holds at every other exponent: the smallest the height threshold ever gets (as δ grows) is 2^(2^(3·2^6,400,050)), because η stays below 1/2 and so ⌈64000/η⌉ is at least 128,001.

## Against the bound we already had

For the equation 3^s + d = 2^k (the comma d of a cycle with k steps, s of them odd):

| | Holds for | Lower bound on d | Bits lost |
|---|---|---|---|
| Rhin 1987 (refereed; hypothesis `RhinBound` in our Lean) | every k ≥ 2 | 3^s · k^(−13.3) | at most 1 + 13.3 · log₂ k, when 3^s is within a factor 2 of 2^k |
| OpenAI abc, exponent 1 + δ | k beyond the tower | (2^k / cutoff(δ))^(1/(1+δ)) / 6 | (k·δ + 1.585·H(δ)) / (1+δ) + log₂ 6, with H(δ) the height threshold at η = δ/(1+2δ) |

"Bits lost" is how many binary digits shorter than 2^k the guaranteed size of d is.

**OpenAI's bound never says more than the better of two things we already had: Rhin's bound and the trivial bound d ≥ 2^(k−1). This holds at every exponent and every length** (Proved here by the paper argument below; not in Lean). There are two cases.

- **3^s at most half of 2^k.** Then d ≥ 2^(k−1) with no theorem at all, which loses one bit. The abc bound always loses at least log₂ 6 ≈ 2.6 bits, so the trivial bound beats it. (Rhin's bound is measured from 3^s and can be the weakest of the three here.)
- **2^(k−1) < 3^s < 2^k.** Rhin loses at most 1 + 13.3·log₂ k bits. The abc bound says more than "d ≥ 1" only when k > 1.585·H(δ), so k is beyond the tower and in particular above 205.
  - If δ ≥ 1, the abc loss is at least k/2 + log₂ 6, and k/2 > 13.3·log₂ k for every k from 205 on.
  - If δ < 1, the abc loss is at least 0.79·H(δ) + k·δ/2 + log₂ 6. Either 0.79·H(δ) is already above 13.3·log₂ k, or H(δ) < 17·log₂ k. In the second case δ > 64000 / log₂(17·log₂ k), because H(δ) > 2^(64000/δ), and then k·δ/2 is above 13.3·log₂ k.

**Which case is a cycle in?** For a cycle, 2^k / 3^s is the product of (1 + 1/(3x)) over its odd elements x. That product is below 2 for every circuit (`IsCircuit.comma_le`) and for every cycle with fewer odd steps than twice its smallest element. Those are in the second case, where Rhin wins. We have no lemma that puts every conceivable cycle there. A cycle outside it is in the first case, where the trivial bound wins.

The form with no constant in front (`log_radical_bound`) loses the same comparison. It is stated for 0 < η < 1/2 and needs k·ln 2 to be at least the height threshold at η itself (not the H(δ) above, which is the threshold at η = δ/(1+2δ)). That forces η > 64000 / log₂ k, and then its loss η·k + log₂ 6 is far above 1 + 13.3·log₂ k.

**What abc adds that Rhin cannot say** is about the radical: beyond the threshold, rad(2^k − 3^s) > 2^((1−η)k)/6. The comma is not only large, it is not built from repeated primes. This is read off OpenAI's `log_radical_bound` (**Claimed (OpenAI)**) on paper. It is not in our Lean: `comma_log_gap_of_logRadicalBound` records only the weaker consequence for the size of the comma. Nothing in this repo uses that yet. The nearest place is the "hidden colours" of the pinball vault (the primes of 2^L − 3^S).

With the abc route, `circuit_bound_of_openai` excludes one-rise cycles with more than about 3.8 · 2^(2^(3·2^9,600,000)) odd steps. Rhin's bound excludes all of them ([[Steiner's Theorem in Lean]]).

## What would change this

`steiner_of_abc` in `Collatz/Circuits.lean` gives the exact price: if c ≤ K · rad(abc)² holds for all coprime triples with a constant K up to about 10^368, then there is no cycle that rises once and falls once other than 1 → 2 → 1, without Rhin's bound or any other result on how close sums of logarithms come to zero ("Baker's theory"). The folklore form c < rad(abc)² is K = 1. OpenAI's constant is above 10^368 by a tower of exponentials. The number 10^368 is not a feature of the problem: it comes from this library's own verification that a nontrivial cycle has at least 2966 odd steps, and a longer verification would allow a larger constant. An abc with a small explicit constant would be a different matter, and nobody has announced one.

## The three barrier tests

- **Mirror (3x − 1).** abc is symmetric in 2^k and 3^s: `comma_gap_flat` in `Collatz/Abc.lean` is the same theorem with the two sides exchanged, and 3x − 1 has cycles there. abc cannot tell the sides apart. Fails.
- **Cousin (5x + 1).** The same argument applies with 5 in place of 3, and 5x + 1 has cycles. Fails.
- **No finite stage.** abc is a statement about all triples, so this one passes, for what it is worth.

So nothing here bears on `NoCycle`, `Bounded` or `CST`, the three open statements of [[Lean Attack on Collatz]].

## Sources

- OpenAI, *The abc conjecture*, 11 December 2026, `external/openai-math/preprints/The-abc-conjecture-December-11-2026/`; Lean statements in `external/openai-math/lean/ComparatorChallenges/EffectiveABC.lean`; notes in `lean/docs/383.md` of the same repository. Commit `0a7d702`.
- G. Rhin, *Approximants de Padé et mesures effectives d'irrationalité*, 1987 (the bound behind `RhinBound`).
- R. P. Steiner, *A theorem on the Syracuse problem*, 1977.
