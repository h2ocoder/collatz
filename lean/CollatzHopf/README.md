# CollatzHopf — Lean 4 / Mathlib formalisation

Formal statements accompanying `docs/Explorations/Hopf Fibration.md` and the paper draft in
`my-writings/2026-hopf-dropping-classes/`.

| File | Contents |
|------|----------|
| `CollatzHopf/Dropping.lean` | Collatz `step`, fuelled `droppingDest`; `droppingDest 3 = 2`, `droppingDest 27 = 23` by `decide`. |
| `CollatzHopf/Hopf.lean` | Hopf map `h(z₁,z₂) = (2 z₁ conj z₂, ‖z₁‖² − ‖z₂‖²)`; orbital triple is Pythagorean; the real-slice lift `(n,d)/√(n²+d²)` lies on `S³`; **Hopf identity** `h = ((2nd)/c, (n²−d²)/c)`; `h` is constant along `θ ↦ e^{iθ}(z₁,z₂)`. |
| `CollatzHopf/Pencil.lean` | Stopping point `S(n)`, pencil point `F = C·G(m)`; `F ⊥ (m−1, m)`; `F ∈ L`; **pencil theorem** `F·(F − S(n)) = 0` and its centre/radius form; `|F|² = C²/(2m²−2m+1)`; pencil points of a class are collinear; `F = (3/10, 1/10)` for Class 3. |
| `CollatzHopf/Pythagorean.lean` | The norm forms `Q λ n d = n² + λnd + d²`: `λ² − 4 < 0 ↔ λ ∈ {−1, 0, 1}` (the three positive-definite cases, i.e. the norm forms of ℤ[i] and ℤ[ω]), and `Q (±2) = (n ± d)²`. The reduction: `q² Q λ n d = A n² + B n + c²` (multiplicative form, hypothesis `q*d = p*n + c`), the completed square, and the discriminant identity `B² − 4Ac² = c²q²(λ²−4)`. **`vacuous_congruence`**: `q²(W₀² − c²(λ²−4)) = 4A·q²Q λ ρ d̃(ρ)` given `q W₀ = 2Aρ + B` — the congruence never obstructs. Plus `5n² ≠ m²` (even `n` never lift), `4^i − 1 = 3^b ⇒ i = 1`, Set₃ has no lift (`25n² + 6n + 1 ≠ y²` for `n ≥ 1`), and `241145955² + 135644600² = 276678205²` with `droppingDest 241145955 = 135644600` by kernel computation. |

## Build

```
cd lean/CollatzHopf
lake exe cache get   # once, fetches Mathlib oleans
lake build
```

Toolchain and Mathlib version are pinned in `lean-toolchain` / `lakefile.toml`.
Not formalised: the classical facts about the Hopf fibration (fibres are great circles, pairwise
linking number 1), the countable-base triviality lemma, the Pythagorean-triple step of the
"D is a square only for Set₃" lemma, and the Pell orbit-periodicity theorem.

## MirrorMap — the Fibonacci age law

Second library in this package (`lake build MirrorMap`), accompanying
`research/investigate-pinball-analogy/paper/fibonacci-age-law.tex` (branch
`feature/SCRUM-30_InvestigatePinballAnalogy`).

| File | Contents |
|------|----------|
| `MirrorMap/Basic.lean` | Mirror map `G q d e` (`c = d - e = ±1`, `q` odd `≥ 3`): `lt_G`, `G_injective`, `range_G` (Proposition 1), `valuation_transfer` (Proposition 2). |
| `MirrorMap/AgeLaw.lean` | `Aged t m` = `m` is in the image of `G^t` (`aged_iff_iterate`); `no_BB`; `aged_mod` (depends only on `m mod 2q^t`); **`age_law`**: exactly `fib (t+3)` residues mod `2q^t` have age `≥ t`; `mirror_age_law` for `q = 3`, `c = -1`. |
| `MirrorMap/Dual.lean` | Terras map `T`; `four_mod_six_iff_double_halving` (Reyes Jiménez v3, Remark 4.9); `not_pointwise`. |

Not formalised: every BB-free word occurs, natural density, mean age `11/10`, the
Terras–Everett bijection (proved in the `PoSW` library below, as a corollary of the certificate
theorem), and the `2^60` / `2·3^36` searches.

## PoSW — the Certificate Theorem

Third library (`lake build PoSW`), accompanying `research/proof-of-sequential-work/`.

| File | Contents |
|------|----------|
| `PoSW/Certificate.lean` | Terras map `T` on `ℤ`, itinerary `itin`, constant `cc`; **`certificate`**: `3^(ones v)·n + cc v = 2^(len v)·y ↔ itin (len v) n = v ∧ T^[len v] n = y` (holds on all of `ℤ`; no use of the Collatz conjecture); `accepts_true` / `accepts_sound` (completeness and soundness of the verifier predicate); `cc_append` and `compose` (the monoid rule: certificates of consecutive segments compose); `itin_eq_iff_modEq` (Terras: `itin k n = itin k m ↔ n ≡ m [ZMOD 2^k]`); `exists_itin` (every bit list occurs, so `ℤ/2^k → {0,1}^k` is a bijection); `itin_iff_dvd` (planted puzzles); `until_one`. Axioms: `propext`, `Classical.choice`, `Quot.sound`. |
