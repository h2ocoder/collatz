import Collatz.Rhin

/-!
# An irrationality exponent for `log 2 / log 3`, as a hypothesis, and cycles

Everything in this file is **conditional** on a named hypothesis about how well the number
`log 2 / log 3` can be approximated by fractions.  Nothing here is an axiom, and nothing depends
on the hypothesis being true.

## Where the hypothesis comes from

Family 382 of OpenAI's repository `github.com/openai/math` (commit `0a7d702`, 12 December 2026,
"Arithmetic tensor geometry, periods and transcendence") states, on its Lean page
`lean/docs/382.md`, in `lean/ComparatorChallenges/CurvePeriodApproximation.lean` (the
statement, with `sorry` in place of the proof) and in
`lean/OAI/NumberTheory/Transcendence/CurvePeriods/ApproximationAndSubspace.lean` (the proof
they claim):

    theorem irrationality_exponent (ξ : ℝ) (hξ : (ξ : ℂ) ∈ curvePeriodField) (hi : Irrational ξ) :
        (⨆ w : ℝ, ⨆ (_ : ∃ᶠ n : ℕ in atTop, ∃ m : ℤ,
          ξ ≠ m / n ∧ |ξ - m / n| < n ^ (-w)), (w : EReal)) = 2

where `curvePeriodField` is the field generated over the algebraic numbers by iterated integrals
along paths with algebraic endpoints on smooth affine curves.  In words: every irrational real
number in that field has irrationality exponent exactly `2`.

**What is and is not checked here.**

* That statement is **claimed by OpenAI**.  Its proof is in their `OAI` library, which this
  repository has not rebuilt.  A word search of the eight manuscripts of family 382 did not
  find it in their prose; it is on the Lean page.
* `log 2` is the integral of `du / u` along the path `u = 2 ^ s`, `0 ≤ s ≤ 1`, on the curve
  `u ≠ 0`, and `log 3` likewise along `u = 3 ^ s`; a field contains the ratio; and the ratio is
  irrational because `2 ^ k = 3 ^ s` has no solution with `k > 0`.  **This membership was
  checked on paper against their definition.  It is not formalized here**, and
  `curvePeriodField` is not transcribed.
* Granting both, their statement at `ξ = log 2 / log 3` says: for every `w > 2` only finitely
  many denominators `k` have a fraction `s / k` with `|ξ - s / k| < k ^ (-w)`.  That implies
  `LogRatioExponentTwo` below (theirs allows any integer numerator and has no condition
  `0 < k`, so ours is the weaker statement).  The threshold `N` is **not given** by their
  statement: it is not an explicit bound.

For comparison, Rhin's published bound (`RhinBound` in `Collatz/Rhin.lean`) gives
`|k log 2 - s log 3| ≥ k ^ (-13.3)` from `k = 2` on, which corresponds to `w = 14.3` up to the
factor `log 3`.  No exponent `w < 2` can hold for any irrational number (Dirichlet's theorem:
infinitely many fractions with `|ξ - s / k| < k ^ (-2)`), so the exponent cannot be improved.

## What is proved here

* `LogRatioExponent.mono` — a larger exponent is a weaker hypothesis.
* `log_gap_ge_of_exponent` — under `LogRatioExponent w N`, for `k ≥ N`:
  `log 3 * k ^ (1 - w) ≤ |k log 2 - s log 3|`.
* `cycle_min_le_of_exponent` — **the main theorem.**  Under `LogRatioExponent w N`, a positive
  cycle of the Terras map with `k ≥ N` steps, `s` odd steps and all elements `≥ m > 0` has
  `3 m ≤ s * k ^ (w - 1)`.  With `w = 14.3` this is the shape of `cycle_min_le_of_rhin`.
* `cycle_min_le_of_exponent_length` — the same with `s ≤ k`: `3 m ≤ k ^ w`.
* `cycle_min_le_of_exponentTwo` — under `LogRatioExponentTwo`, for every `ε > 0` there is a
  threshold beyond which `3 m ≤ s * k ^ (1 + ε)`: the smallest element of a long cycle is below
  about the square of its length.
* `nontrivial_cycle_of_exponent_of_verified` — against a verification bound `M`:
  `3 M ≤ s * k ^ (w - 1)`.

None of this is new mathematics: it is the argument of `Collatz/Rhin.lean` (Steiner 1977,
Simons–de Weger 2005) with the exponent left as a parameter.

## What this does and does not say

* **It excludes no cycle.**  It bounds the smallest element of a cycle from above in terms of
  the length.  Excluding cycles this way would need the opposite inequality, a smallest element
  *above* a power of the length greater than `2`, and nobody has that.
* **Through the smallest element it cannot do better.**  Since no exponent below `2` is
  possible, "smallest element at most about length squared" is the strongest bound on the
  minimum in terms of the length that `cycle_log_gap_le` can turn a gap bound into.  (Gap
  bounds give more for cycles with few rises, where the linear form is exponentially small:
  `steiner_of_rhin` in `Collatz/Circuits.lean`.)
* **It gives no number today.**  The threshold is not explicit, and for every verification
  bound reached so far the continued fraction of `log 3 / log 2` already gives answers of the
  size the exponent `2` would give (`research/openai-math-results/Tensor Geometry.md`,
  computed in `scripts/tensor_orbits.py`).
* **It cannot tell `3x + 1` from `3x - 1`.**  The hypothesis is about `log 2` and `log 3` only.
  For the negative cycles of the Terras map the matching inequality is
  `|k log 2 - s log 3| ≤ s / (3 m - 1)`, with `m` the smallest absolute value.  That version is
  **not formalized here**; it was checked numerically on the cycles through `-5` and `-17`.
* **The Collatz conjecture is not proved here**, with or without the hypothesis.
-/

namespace Collatz

open PoSW

namespace OpenAI

/-! ### The hypothesis -/

/-- **An irrationality exponent for `log 2 / log 3`, with an explicit threshold.**  For every
denominator `k ≥ N` (and `k > 0`) and every numerator `s`,
`k ^ (-w) ≤ |log 2 / log 3 - s / k|`, with natural logarithms and a real power.

**A hypothesis, not a theorem and not an axiom.**  For `w = 2 + ε` and some unnamed `N` it
follows from OpenAI's `irrationality_exponent` applied to `ξ = log 2 / log 3`, granted that
this number lies in their `curvePeriodField` (checked on paper against their definition, not
formalized).  For `w < 2` it is false for every `N`, by Dirichlet's approximation theorem. -/
def LogRatioExponent (w : ℝ) (N : ℕ) : Prop :=
  ∀ k s : ℕ, N ≤ k → 0 < k →
    (k : ℝ) ^ (-w) ≤ |Real.log 2 / Real.log 3 - (s : ℝ) / (k : ℝ)|

/-- **Irrationality exponent `2` for `log 2 / log 3`**: every exponent above `2` holds from some
threshold on.  The threshold depends on `ε` and is not given.  (A hypothesis.  Claimed by OpenAI,
family 382, through `irrationality_exponent`; see the header of this file for what was and was
not checked.) -/
def LogRatioExponentTwo : Prop :=
  ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, LogRatioExponent (2 + ε) N

/-- A larger exponent is a weaker hypothesis: `k ^ (-w') ≤ k ^ (-w)` for `w ≤ w'` and `k ≥ 1`.
(Unconditional.) -/
theorem LogRatioExponent.mono {w w' : ℝ} {N : ℕ} (h : LogRatioExponent w N) (hw : w ≤ w') :
    LogRatioExponent w' N := by
  intro k s hN hk
  have h1 : (1 : ℝ) ≤ k := by exact_mod_cast hk
  exact (Real.rpow_le_rpow_of_exponent_le h1 (neg_le_neg hw)).trans (h k s hN hk)

/-! ### The linear form -/

/-- **From the ratio to the linear form** (conditional on `LogRatioExponent w N`).  For `k ≥ N`,
`log 3 * k ^ (1 - w) ≤ |k log 2 - s log 3|`: the linear form is `k log 3` times the distance from
`log 2 / log 3` to `s / k`. -/
theorem log_gap_ge_of_exponent {w : ℝ} {N : ℕ} (hE : LogRatioExponent w N) {k s : ℕ}
    (hN : N ≤ k) (hk : 0 < k) :
    Real.log 3 * (k : ℝ) ^ (1 - w) ≤ |(k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3| := by
  have hkR : (0 : ℝ) < k := by exact_mod_cast hk
  have h3 : (0 : ℝ) < Real.log 3 := Real.log_pos (by norm_num)
  have h1 := hE k s hN hk
  have e : (k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3
      = (k * Real.log 3) * (Real.log 2 / Real.log 3 - (s : ℝ) / (k : ℝ)) := by
    field_simp
  have e2 : (k : ℝ) ^ (1 - w) = k * (k : ℝ) ^ (-w) := by
    rw [sub_eq_add_neg, Real.rpow_add hkR, Real.rpow_one]
  rw [e, abs_mul, abs_of_pos (mul_pos hkR h3), e2]
  calc Real.log 3 * ((k : ℝ) * (k : ℝ) ^ (-w))
      = (k * Real.log 3) * (k : ℝ) ^ (-w) := by ring
    _ ≤ (k * Real.log 3) * |Real.log 2 / Real.log 3 - (s : ℝ) / (k : ℝ)| :=
        mul_le_mul_of_nonneg_left h1 (mul_pos hkR h3).le

/-! ### Cycles -/

/-- **The minimum of a cycle under an irrationality exponent** (conditional on
`LogRatioExponent w N`; the argument of `cycle_min_le_of_rhin` with the exponent as a
parameter, not a new result).  A positive cycle of the Terras map with `k ≥ N` steps,
`s = odds k n` odd steps and all elements at least `m > 0` satisfies

  `3 m ≤ s * k ^ (w - 1)`.

The hypothesis holds the linear form `k log 2 - s log 3` above `log 3 * k ^ (1 - w) ≥ k ^ (1 - w)`
and the cycle holds it below `s / (3 m)` (`cycle_log_gap_le`).

This is an upper bound for the smallest element of a cycle.  It excludes no cycle, and it does
not prove the Collatz conjecture. -/
theorem cycle_min_le_of_exponent {w : ℝ} {N : ℕ} (hE : LogRatioExponent w N) {n m : ℤ} {k : ℕ}
    (hm : 0 < m) (hk : 0 < k) (hN : N ≤ k) (hmin : ∀ i, i < k → m ≤ T^[i] n)
    (h : T^[k] n = n) :
    3 * (m : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (w - 1) := by
  have hn : 0 < n := lt_of_lt_of_le hm (by simpa using hmin 0 hk)
  have hge := log_gap_ge_of_exponent hE (s := odds k n) hN hk
  rw [abs_of_pos (cycle_log_gap_pos hn hk h)] at hge
  have hle := cycle_log_gap_le hm hk hmin h
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hkR : (0 : ℝ) < k := by exact_mod_cast hk
  have hlog3 : (1 : ℝ) ≤ Real.log 3 :=
    (Real.le_log_iff_exp_le (by norm_num)).mpr (by linarith [Real.exp_one_lt_d9])
  have hp : (0 : ℝ) < (k : ℝ) ^ (1 - w) := Real.rpow_pos_of_pos hkR _
  have h1 : (k : ℝ) ^ (1 - w) ≤ (odds k n : ℝ) / (3 * (m : ℝ)) :=
    (le_mul_of_one_le_left hp.le hlog3).trans (hge.trans hle)
  rw [le_div_iff₀ (by positivity)] at h1
  have hq : (0 : ℝ) < (k : ℝ) ^ (w - 1) := Real.rpow_pos_of_pos hkR _
  have e : (k : ℝ) ^ (w - 1) * (k : ℝ) ^ (1 - w) = 1 := by
    rw [← Real.rpow_add hkR, show w - 1 + (1 - w) = 0 by ring, Real.rpow_zero]
  calc 3 * (m : ℝ) = (k : ℝ) ^ (w - 1) * ((k : ℝ) ^ (1 - w) * (3 * (m : ℝ))) := by
        rw [← mul_assoc, e, one_mul]
    _ ≤ (k : ℝ) ^ (w - 1) * (odds k n : ℝ) := mul_le_mul_of_nonneg_left h1 hq.le
    _ = (odds k n : ℝ) * (k : ℝ) ^ (w - 1) := mul_comm _ _

/-- **The same in terms of the length alone** (conditional on `LogRatioExponent w N`).  Since
`s ≤ k`, a positive cycle with `k ≥ N` steps and all elements at least `m > 0` satisfies
`3 m ≤ k ^ w`.  An upper bound for the smallest element; it excludes no cycle. -/
theorem cycle_min_le_of_exponent_length {w : ℝ} {N : ℕ} (hE : LogRatioExponent w N) {n m : ℤ}
    {k : ℕ} (hm : 0 < m) (hk : 0 < k) (hN : N ≤ k) (hmin : ∀ i, i < k → m ≤ T^[i] n)
    (h : T^[k] n = n) :
    3 * (m : ℝ) ≤ (k : ℝ) ^ w := by
  have h1 := cycle_min_le_of_exponent hE hm hk hN hmin h
  have hkR : (0 : ℝ) < k := by exact_mod_cast hk
  have hs : (odds k n : ℝ) ≤ k := by exact_mod_cast odds_le k n
  have hq : (0 : ℝ) < (k : ℝ) ^ (w - 1) := Real.rpow_pos_of_pos hkR _
  have e : (k : ℝ) * (k : ℝ) ^ (w - 1) = (k : ℝ) ^ w := by
    have h2 := Real.rpow_add hkR 1 (w - 1)
    rw [Real.rpow_one, show (1 : ℝ) + (w - 1) = w by ring] at h2
    exact h2.symm
  rw [← e]
  exact h1.trans (mul_le_mul_of_nonneg_right hs hq.le)

/-- **Long cycles under the exponent `2`** (conditional on `LogRatioExponentTwo`).  For every
`ε > 0` there is a threshold `N` such that every positive cycle of the Terras map with `k ≥ N`
steps, `s = odds k n` odd steps and all elements at least `m > 0` satisfies

  `3 m ≤ s * k ^ (1 + ε)`.

In words: beyond the threshold, the smallest element of a cycle is below about the square of
its length.  The threshold is not explicit, so no number follows.  It excludes no cycle. -/
theorem cycle_min_le_of_exponentTwo (h2 : LogRatioExponentTwo) {ε : ℝ} (hε : 0 < ε) :
    ∃ N : ℕ, ∀ (n m : ℤ) (k : ℕ), 0 < m → 0 < k → N ≤ k →
      (∀ i, i < k → m ≤ T^[i] n) → T^[k] n = n →
      3 * (m : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (1 + ε) := by
  obtain ⟨N, hN⟩ := h2 ε hε
  refine ⟨N, fun n m k hm hk hNk hmin h => ?_⟩
  have h1 := cycle_min_le_of_exponent hN hm hk hNk hmin h
  rwa [show (2 + ε) - 1 = 1 + ε by ring] at h1

/-- **The exponent against a verification bound** (conditional on `LogRatioExponent w N`).  If
every positive integer below `M` reaches `1`, a nontrivial positive cycle with `k ≥ N` steps and
`s = odds k n` odd steps satisfies `3 M ≤ s * k ^ (w - 1)`: all its elements are at least `M`
(`cycle_elements_ge`).  A lower bound for the length of a hypothetical cycle in closed form; it
does not say that there is no nontrivial cycle. -/
theorem nontrivial_cycle_of_exponent_of_verified {w : ℝ} {N : ℕ} (hE : LogRatioExponent w N)
    {M : ℤ} (hM0 : 0 < M) (hM : ∀ x : ℤ, 0 < x → x < M → ReachesOne x) {n : ℤ} {k : ℕ}
    (hn : 0 < n) (hk : 0 < k) (hN : N ≤ k) (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    3 * (M : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (w - 1) :=
  cycle_min_le_of_exponent hE hM0 hk hN (fun i _ => cycle_elements_ge hM hn hk h hnt i) h

end OpenAI

end Collatz
