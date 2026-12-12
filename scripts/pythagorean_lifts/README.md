# Pythagorean lifts: when is n² + d(n)² a perfect square?

Companion scripts to `docs/Explorations/Hopf Fibration.md` § Pythagorean lifts and the paper
draft in `my-writings/2026-hopf-dropping-classes/`. Run from the repo root with the venv Python.

| Script | What it does |
|---|---|
| `rational_lift_brute.py N` | Exhaustive search over `1 < n < N` (uses the necessary congruences `4 | d`, `3 | n` as a filter). `N = 3e8` finds exactly one hit, `n = 241145955`, in ~3 min. |
| `rational_lift_decide.py N0 KMIN KMAX` | Exact per-class decision. For each affine subgroup `(k, s, C)` seen among odd `n < N0` with `KMIN ≤ k ≤ KMAX`: fundamental unit of `x² − Dy² = 1` (continued fraction), fundamental solutions of `X² − DY² = −(cq)²` (SymPy `diop_DN`), residue sets of the class condition along each unit-orbit modulo `D` and modulo `q` (coprime), CRT compatibility test. Reports the smallest lift (reconstructed and verified exactly when the unit power is ≤ 400) or a proof that the class is empty. `KMAX = 13` runs in a few minutes; `k = 16` classes stall in SymPy's fundamental-solution search. |
| `rational_lift_trivial_orbit.py N0 KMAX T` | Walks only the trivial orbit through `(cp, c)`; kept because it shows that orbit produces no small lifts — every known lift comes from a non-trivial fundamental solution. |

Results (2026-09-29): Set₃ empty (square discriminant, provably); Set₆ smallest lift 241145955;
the two Set₈ classes have lifts with 45 and 64 digits; the three Set₁₁ classes have 57-digit lifts;
Set₁₃ (seven classes, same D = 124585): c = 227 has a 59-digit lift, the other six are proved empty.
Total for k ≤ 13: 7 classes infinite, 7 empty, 0 undecided (133 s).

| Script | What it does |
|---|---|
| `norm_form_lifts.py N0 KMAX` | The same question for all three integral norm forms `n² + λnd + d²`, λ ∈ {−1, 0, +1}. These three are the complete family: the Pell right-hand side is `c²q²(λ²−4)`, negative only for `λ² < 4`. λ = 0 is ℤ[i], λ = ±1 are ℤ[ω]. The three disagree — Set₁₁ has Gaussian lifts but no Eisenstein ones; Set₃ is degenerate for ℤ[i] but has ℤ[ω] lifts. |
| `set13_split.py` | Why exactly one of the seven Set₁₃ intercepts lifts: a two-stage filter (primitive representations exist only for c ∈ {211, 227, 251}; then the residue mod 256 leaves only 227). |
