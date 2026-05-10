# ABC-Triple / Dropping-Set Atlas — Design

**Date:** 2026-05-10
**Branch:** `feature/orbit-structure`
**Status:** Draft, awaiting user review

## 1. Motivation

The user's existing Collatz framework already touches the radical structure
of the +1 perturbation (Adelic IFS Bridge, Eisenstein Factorization, Spectral
Mixing Theorem all use `rad(6) = 6` as a fundamental constant). A natural
follow-up: every odd Collatz step is *literally* an abc-triple, since
`3·s + 1 = m` with `gcd(3·s, 1) = 1`. This means each Syracuse step has a
well-defined **abc-quality** `q = log(m) / log(rad(3·s · m))`, the standard
ABC conjecture statistic.

The dropping process has two faces of the same number `m = 3s + 1`:

- The **2-adic valuation** `v_2(m)` (alias the alpha at this step) drives
  the dropping arithmetic.
- The **radical** `rad(m)` drives the abc-quality.

These are independent functions of the same integer. The question this study
asks empirically: do they carry independent information about `Set_k`, or
does one shadow the other? If they are correlated in a non-trivial way, we
have the first concrete bridge between dropping-set membership and
ABC-conjecture-style radical structure — a candidate scaffold for connecting
the existing proof-attempt machinery to classical analytic number theory.

## 2. Falsifiable claim and decision rule

**Claim under test:** the per-orbit aggregate abc-statistics
`(mean_q, max_q, log_sum_rad, near_hit_count)` carry information about
`dropping_set(n)` beyond what the alpha-sequence alone encodes.

**Decision rule** (applied after the atlas is built):

- **Escalate** if `MI(mean_q ; Set_k) ≥ 0.05 bits` *and* `MI(mean_q ; Set_k | mean_v) ≥ 0.02 bits` (residual MI conditional on v-information). Escalation = open a follow-up spec for shape **B** (library module + tests) and shape **C** (Eisenstein/IFS bridge).
- **Null result** if `MI(mean_q ; Set_k) < 0.01 bits`. Write up the null in the Exploration doc and stop.
- **Inconclusive** if MI is between 0.01 and 0.05 bits. Re-run at scale 1M before deciding.

The conditional MI test is the key safeguard against the "q is just a shadow
of v" failure mode.

## 3. Definitions

| Symbol | Definition |
|---|---|
| `rad(n)` | Product of distinct primes dividing `n`. `rad(1) = 1`. |
| `q(a,b,c)` | abc-quality `log(c) / log(rad(a·b·c))` for coprime `a + b = c`. |
| **Dropping orbit of `n`** (odd) | The Collatz orbit starting at `n`, terminated at the first value `< n`. Uses existing `collatz.dropping.dropping_orbit`. |
| **Syracuse step** | A single `s → (3s+1) / 2^{v_2(3s+1)}` operation. The `i`-th Syracuse step in `n`'s dropping orbit takes input `s_i` (with `s_0 = n`). |
| `m_i` | `3·s_i + 1`. The "raw" output of the i-th Syracuse step before halving. |
| `v_i` | `v_2(m_i)`. Number of trailing 2s, i.e. the alpha at step i. |
| `r_i` | `rad(m_i)`. |
| `q_i` | `log(m_i) / log(rad(3·s_i · m_i))`. Per-step abc-quality. |
| `s_total` | Number of Syracuse steps in the dropping orbit (the "shift"). |
| `mean_q` | `(1/s_total) Σ q_i`. |
| `max_q` | `max_i q_i`. |
| `log_sum_rad` | `Σ log(r_i)`. |
| `near_hit_count` | `#{i : q_i ≥ 0.95}`. |
| `mean_v` | `(1/s_total) Σ v_i`. Used only for the conditional MI safeguard. |

## 4. Pipeline

Runs in a single notebook `notebooks/20-abc-dropping-bridge.ipynb` built from
`notebooks/_build_notebook_20.py` (matches the project convention used for
notebooks 14–19).

**Sample:** the 200,000 odd integers `n = 3, 5, 7, …, 400_001` (i.e.
`range(3, 400_002, 2)`).

```
for n in odd numbers in [3, 400_001] step 2:    # 200_000 values
    profile = []
    s = n
    while True:
        m = 3*s + 1
        v = v_2(m)
        r = rad(m)
        q = log(m) / log(rad(3*s) * r)        # gcd(3s, m) = 1, so rad(3s·m) = rad(3s)·rad(m)
        profile.append((s, m, v, r, q))
        s_next = m >> v
        if s_next < n: break
        s = s_next
    record(n, dropping_set(n), s_total=len(profile), aggregates=...)
```

**Implementation notes:**
- `rad(n)` via trial division up to `sqrt(n)`. For `n ≤ 6e5` (max `m` in our range) this is fast enough; cache by `n` for repeated values across orbits.
- `dropping_set(n)` and `dropping_orbit(n)` come from `collatz.dropping`.
- All aggregates assembled into a single `pandas.DataFrame`. Schema:
  `n, set_k, s_total, mean_q, max_q, log_sum_rad, near_hit_count, mean_v, alpha_seq_str`.
- Atlas is computed once at notebook top, cached to `notebooks/cache/abc_atlas_200k.pkl` (pickled DataFrame; pyarrow/parquet is not currently a project dependency, and pickle keeps us dep-free) so re-running the analysis cells is cheap. Build script must `os.makedirs("notebooks/cache", exist_ok=True)` before writing.

## 5. Visualizations

In display order in the notebook:

1. **q-distribution heatmap**: rows = `Set_k` (k from 3 to ~25), columns = `q`-bins (50 bins from 0 to 1.2), colored by row-normalized density. Reveals whether each Set_k has a characteristic q-fingerprint.
2. **`mean_q` vs `Set_k` strip plot**: one dot per orbit, with median+IQR overlay. Looks for monotone trend or bimodality.
3. **MI table**: `MI(feature ; Set_k)` and `MI(feature ; Set_k | mean_v)` for `feature ∈ {mean_q, max_q, log_sum_rad, near_hit_count}`. Normalized by `H(Set_k)`.
4. **Per-step `(v_i, q_i)` scatter** over all Syracuse steps in all orbits (sub-sampled to ~50K points). Tests the microscopic alpha–quality coupling directly.
5. **Tail plot**: `max_q` distribution per Set_k. abc near-hits (`q > 0.99`) flagged and listed by `(n, step_i, m_i)`. Connects to known abc-triple databases.

## 6. Non-goals (YAGNI)

- No new module in `collatz/` package — `radical`, `abc_quality`, and the
  per-orbit aggregator live as functions in the notebook builder script.
  Promotion to library happens only on a positive decision-rule outcome.
- No formal test file. Smoke-test asserts inline in the notebook:
  `radical(12) == 6`, `radical(30) == 30`, `abc_quality(1, 8, 9) == log(9)/log(6)`.
- No Eisenstein-sector overlay, no Adelic-IFS coupling — these are explicitly
  the targets of follow-up shape **C** if and only if the decision rule
  triggers escalation.
- No Goldbach-style additive structure in this pass. The Goldbach lens
  remains open as a separate future spec; the user explicitly chose ABC as
  the first anchor.
- No attempt to find an exact algebraic characterization (`n ∈ Set_k iff
  rad(3n+1) satisfies P_k`). This is shape-A's deliberate scope reduction.

## 7. Deliverables

- `notebooks/_build_notebook_20.py` — the build script (matches the
  `_build_notebook_*.py` convention used in the repo).
- `notebooks/20-abc-dropping-bridge.ipynb` — the executed notebook.
- `notebooks/cache/abc_atlas_200k.pkl` — the cached DataFrame
  (estimated ~10 MB; gitignored — add `notebooks/cache/` to `.gitignore`
  in the same commit if not already covered).
- `docs/Explorations/ABC Triple Bridge.md` — short narrative document:
  definitions, pipeline summary, the three top plots embedded as PNG,
  MI table, the decision-rule outcome and next-step recommendation.
- A single commit on `feature/orbit-structure` containing all of the above.

## 8. Risk and failure modes

**Most likely null result:** `q_i` ends up being well-approximated by
`1 - v_i · log(2) / log(rad(...))`, in which case `mean_q` is essentially a
deterministic function of `mean_v`. The conditional MI test
`MI(mean_q ; Set_k | mean_v) < 0.02` would catch this and we'd report a
null result honestly.

**Less likely but possible:** finite-sample noise dominates because high
Set_k bins are sparsely populated even at 200K. Mitigation: the inconclusive
band in the decision rule sends us to 1M before we commit to a verdict.

**Computation risk:** trial-division `rad(n)` for ~200K orbits with average
~6 Syracuse steps each = ~1.2M radical computations. At `m ≤ 6e5`, this is
seconds with caching — no real risk.

**Theoretical risk:** even with strong empirical signal, the bridge to
classical ABC-conjecture statements remains philosophical until shape **C**
formalizes it. This is acknowledged scope and the reason A is shipped first.

## 9. Out-of-scope follow-ups (recorded for later)

- **Shape B**: promote `radical`, `abc_quality`, `orbit_abc_profile` into
  `collatz/abc.py` with `tests/test_abc.py`.
- **Shape C**: relate per-step `q_i` to the Eisenstein-sector index of step
  `i` (theta at step i = arg(1 + slope·omega), see `Eisenstein
  Factorization.md`); test whether the Adelic Lyapunov exponent
  `chi = -0.144` is the orbital limit of `(1/s_total) Σ (log(rad(...)) -
  log(m))`.
- **Goldbach lens**: separate spec, not blocked by this one. Each Syracuse
  output `m_i = 3·s_i + 1` is even, so Goldbach pairs `(p, q)` with
  `m_i = p + q` are guaranteed. Does the dropping behavior of the resulting
  primes (and their Set_k) carry structural information back to `n`?
