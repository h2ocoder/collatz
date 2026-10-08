# Mirror screen — which orbit quantities can separate 3x+1 from 3x−1?

Any candidate invariant that takes identical values on both maps is dead for the
conjecture, since 3x−1 has non-trivial positive cycles and 3x+1 is conjectured not to.
Screen before building.

| Script | Result (2026-09-30) |
|---|---|
| `mirror_screen.py N` | **Part A (negative control).** Orbit sum, orbit max, total variation and destination are *exactly affine* in n within every parity-word class. The dropping orbit carries no information beyond (word, n): "sum", "average height", "peak position" are re-encodings, not new data. |
| `mirror_words.py B` | **Word-indexed comparison at n mod 2^B.** Of the 790 dropping words realised by both maps: same (k,s) 790/790, same \|intercept\| 790/790, sign(c) flipped 790/790, and ρ(+1) + ρ(−1) ≡ 0 (mod q) 790/790 — the residues are exact negatives. Class densities agree on every class fully resolved at depth B (disagreement confined to k ≥ 29, 6.4% of residues, a truncation artifact). |

**Conclusion.** Words, slopes, class densities and |intercepts| are all mirror-blind, so
any invariant built from them — including a mass/measure on the Hopf fibres, or any
geometric invariant of the fibre family — cannot separate the two maps. The only
sign-aware handles in the whole framework are:

1. the **threshold** n\* = c/(q − p): positive for 3x+1 (790/790), negative for 3x−1 (0/790);
2. the **residue** ρ, which is negated.

Membership in a class requires n > n\*, a real constraint for 3x+1 and vacuous for 3x−1.
That is a sieve/covering object, not a geometric one.

## The Three-Step Theorem (2026-09-30)

**Theorem.** For every odd `n`, exactly one of `3n+1`, `3n−1` is divisible by 4, and *that*
map has dropping time exactly 3 (the Set₃ word, slope 3/4).

*Proof.* `3n+1` and `3n−1` are consecutive even numbers, so exactly one is ≡ 0 mod 4. If
`v₂(3n±1) ≥ 2` then `(3n±1)/4 < n` (since `3n±1 < 4n`), while `(3n±1)/2 > n`, so the first
value below `n` occurs at step 3. ∎

Verified: 0 counterexamples in 99,997 odd `n < 200000`; joint counts (k₊=3, k₋=3) are
(F,T): 50000 and (T,F): 49997 — never both, never neither.

### Consequences, all measured

| quantity | value |
|---|---|
| mutual information `I(class₊ ; class₋)` | **0.99999999935 bits** (≈ exactly 1) |
| `I(class₊ ; class₋ \| first step)` | **0.0 exactly** — first step explains 100% |
| Pearson `r(k₊, k₋)` | −0.2226 (an artifact of one side being pinned at 3) |
| all dropping slopes | lie in **(1/2, 1)** → ray angles in (26.565°, 45°) |
| max mirror-pair fibre separation | **derived** max(45−36.870, 36.870−26.565) = **10.305°**; observed 10.260° |

**Reading.** The two maps share exactly one bit, and that bit is `n mod 4`. Conditioned on it
they are *exactly* independent. The mirror direction carries no arithmetic leverage.

### Negative result on the threshold lead

`n* = c/(q−p)` is **not binding**: median ratio (smallest class member)/`n*` ≈ **11,819**, and
only **2 of 7,244** classes have ratio < 2. The sieve/covering idea built on it is weak.

## Mirror triples: Set₃ norm-form lifts on both sides (2026-09-30)

By the Three-Step Theorem, Set₃ is the class one of the two maps always lands in. Its lift
equations (multiply `Q_λ(n, d)` by 16, with `d = (3n ± 1)/4`):

| λ | equation | Pell form | 3x+1 | 3x−1 |
|---|---|---|---|---|
| 0 (ℤ[i]) | `25n² ± 6n + 1 = 16y²` | `X² − 400y² = −16` | **empty** | **empty** |
| −1 (ℤ[ω]) | `13n² ± 2n + 1 = 16y²` | `X² − 13Y² = −12`, `X = 13n ± 1` | **infinite** | **infinite** |
| +1 (ℤ[ω]) | `37n² ± 10n + 1 = 16y²` | `X² − 37Y² = −12`, `X = 37n ± 5` | none < 4·10⁶ | none < 4·10⁶ |

The Gaussian case is empty on *both* sides — symmetric, as mirror-blindness predicts. The
Eisenstein case is non-empty on both sides, **from the same Pell equation but opposite residues**
(`X ≡ +1` vs `X ≡ −1` mod 13): catalogue shared, solutions disjoint.

### Exact recurrence — the sign of the map is the sign of the constant

With `ε = 649 + 180√13`, `ε² = 842401 + 233640√13`, `tr(ε²) = 1684802`:

```
3x+1 :  n_{k+2} = 1684802·n_{k+1} − n_k + 129600
3x−1 :  n_{k+2} = 1684802·n_{k+1} − n_k − 129600
```

holding on every orbit, all terms. The constant is exactly `±(tr(ε²) − 2)/13 = ±1684800/13`,
the sign being that of the map's additive constant.

| map | orbit A | orbit B |
|---|---|---|
| 3x+1 | 21, 35511861, 59830454566101, … | 1841761, 3103002745921, … |
| 3x−1 | 1419, 2390604459, 4027695173601099, … | 27359, 46094368319, … |

**Fibonacci:** `21 = F₈` is the only Fibonacci or Lucas value among the eight smallest lifts,
which span 18 orders of magnitude. Coincidence. The repo's genuine Fibonacci result is the
*age law* for the mirror table `n → n − |n/2|` (SCRUM-30), already written up, already shown
universal in `q` ("Fibonacci comes from the 2, not the 3"), with prior art in
Reyes Jiménez arXiv:2606.02621.
