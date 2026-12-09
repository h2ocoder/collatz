import Collatz.SmallCycles

/-!
# Rhin's bound for linear forms in `log 2` and `log 3`, as a hypothesis, and cycles

Everything in this file that mentions Rhin's bound is **conditional**.  The bound appears only as
the proposition `Collatz.RhinBound`, used as an explicit hypothesis of theorems.  It is not an
axiom here and it is not proved here.

## The hypothesis

G. Rhin, *Approximants de Padé et mesures effectives d'irrationalité*, Séminaire de Théorie des
Nombres, Paris 1985–86, Progress in Mathematics 71, Birkhäuser 1987, pp. 155–164, Proposition on
p. 160:

  if `u₀, u₁, u₂` are rational integers with `H = max (|u₁|, |u₂|) ≥ 2`, then
  `|u₀ + u₁ log 2 + u₂ log 3| ≥ H ^ (-13.3)`       (natural logarithms).

**How this form was checked.**  Rhin's paper itself was not available when this file was written.
The statement above is transcribed from the quotation in O. Rozier and C. Terracol, *Paradoxical
behavior in Collatz sequences*, arXiv:2502.00948v5, Proposition 6.3 ("If `u₀, u₁, u₂` are rational
integers such that `H = max (|u₁|, |u₂|) ≥ 2`, then the form `Λ = u₀ + u₁ log 2 + u₂ log 3`
verifies `|Λ| ≥ H ^ (-13.3)`").  It agrees with the way the result is used by J. Simons and
B. de Weger, *Theoretical and computational bounds for m-cycles of the 3n+1 problem*, Acta Arith.
117 (2005), 51–70 (read in the authors' updated version 1.44 of 2010), proof of Lemma 12: "We
apply the Proposition on p. 160 of [Rh] with `u₀ = 0`, `H = u₁ = K + L`, and `u₂ = -K`", from
which they get `(K + L) log 2 - K log 3 > exp (-13.3 (0.46057 + log K))` (quoted in the same
form by J. Lagarias, *Ternary expansions of powers of 2*, arXiv:math/0512006v4, Lemma 2.2).  A
reader who needs the exact wording of the original (for instance whether the inequality is
strict) should consult Rhin's paper.

**Rhin's theorem is not formalized here.**  It is a result of transcendence theory, proved with
Padé approximants; no bound of Baker type for linear forms in logarithms is in Mathlib.
`RhinBound` is a published theorem that this file takes on trust, as a hypothesis.

## What is proved here

Write `Λ = k log 2 - s log 3` for a cell `(k, s)`.

* `Rhin.height_one_fails` (unconditional) — at height `H = 1` the inequality is false
  (`|log 2| < 1`), so the condition `H ≥ 2` cannot be dropped from the hypothesis.
* `cycle_log_gap_pos`, `cycle_log_gap_le` (unconditional) — a positive cycle of the Terras map
  with `k` steps, `s` odd steps and all elements `≥ m > 0` has `0 < Λ ≤ s / (3 m)`.  This is the
  cycle inequality of `Collatz/Temperament.lean` in logarithms, with `log (1 + x) ≤ x`.
* `Rhin.log_gap_ge` (conditional) — for `2 ≤ k` and `s ≤ k`, `k ^ (-13.3) ≤ |Λ|`.
* `comma_gap_of_rhin` (conditional) — for `2 ≤ k` and `3 ^ s < 2 ^ k`,
  `3 ^ s * k ^ (-13.3) ≤ 2 ^ k - 3 ^ s`: the comma loses only a power of `k`.
* `cycle_min_le_of_rhin` (conditional) — **the main theorem.**  A positive cycle with `k` steps,
  `s` odd steps and all elements `≥ m > 0` has `3 m ≤ s * k ^ 13.3`.  It holds for every `k` at
  once.  (A positive cycle always has `k ≥ 2`: `Rhin.two_le_period`.)
* `cycle_min_le_of_rhin_length` — the same with `s ≤ k`: `3 m ≤ k ^ 14.3`.
* `exists_cycle_element_le_of_rhin` — the same said of an element: every positive cycle with `k`
  steps contains an element `x` with `3 x ≤ s * k ^ 13.3`.
* `nontrivial_cycle_of_rhin_of_verified`, `nontrivial_cycle_of_rhin` — with a verification bound:
  if every `0 < x < M` reaches `1`, a nontrivial positive cycle has `3 M ≤ s * k ^ 13.3`; with
  the kernel verification of `Collatz/SmallCycles.lean`, `3 * 65536 ≤ s * k ^ 13.3`.
* `nontrivial_cycle_bound_unconditional` (unconditional) — that last inequality, at `M = 65536`,
  already follows without Rhin's bound from `nontrivial_cycle_odds_ge_306` and
  `nontrivial_cycle_period_ge_485`.

None of this is new mathematics.  Playing an upper bound for `Λ` on a cycle against a lower bound
from transcendence theory is the argument of Steiner (1977) and of Simons and de Weger (2005);
`cycle_min_le_of_rhin` has the shape of their Corollary 13.

## What this does and does not say

* **It bounds the smallest element of a cycle from above, in terms of the length.**  Compare the
  unconditional `3 m ≤ s * 2 ^ k` (`cycle_min_le_unconditional` in `Collatz/Abc.lean`): Rhin's
  bound replaces `2 ^ k` by `k ^ 13.3`.
* **It does not exclude any cycle.**  A cycle of length `k` whose smallest element is below
  `s * k ^ 13.3 / 3` is consistent with every statement in this file.
* **Numerically it is far weaker than the cycle-inequality computation.**  Read as a lower bound
  for the length, `3 M ≤ k ^ 14.3` gives `k ≥ 3` for `M = 2 ^ 16` and `k ≥ 30` for `M = 2 ^ 68`,
  against `k ≥ 485` proved unconditionally for `M = 2 ^ 16` in `Collatz/SmallCycles.lean` (and
  `k ≥ 4701` for `M = 2 ^ 20` in `Collatz/Verify.lean`, where this bound still gives `k ≥ 3`).
  (With the sharper `s * k ^ 13.3` and `3 ^ s < 2 ^ k` in place of `k ^ 14.3` the bound moves by
  at most one step: `k ≥ 4` for `M = 2 ^ 20`, `k ≥ 31` for `M = 2 ^ 68`, and `k ≥ 35` for
  `M = 2 ^ 71`.)
  What it adds is a closed form valid for every `M` and every `k`, with no computation per `M`.
  Simons and de Weger get their strong results from Rhin's bound only for cycles with a bounded
  number of local minima, where `Λ` is exponentially small in the length; that argument is not
  formalized here.
* **The Collatz conjecture is not proved here**, with or without the hypothesis.
* **The sign.**  `cycle_log_gap_pos` and `cycle_log_gap_le` use positivity: on the negative cycles
  `Λ < 0`.  At the fixed point `-1` the cell is `(1, 1)`, of height `1`, where Rhin's bound does
  not apply; there `|Λ| = log (3/2)` exceeds `s / (3 |m|) = 1/3`.
-/

namespace Collatz

open PoSW

/-! ### The hypothesis -/

/-- **Rhin's bound** (G. Rhin 1987, Proposition on p. 160, as quoted by Rozier–Terracol,
arXiv:2502.00948v5, Proposition 6.3, and used by Simons–de Weger 2005, Lemma 12): for integers
`u₀, u₁, u₂` with `H = max (|u₁|, |u₂|) ≥ 2`,
`|u₀ + u₁ log 2 + u₂ log 3| ≥ H ^ (-13.3)`, with natural logarithms and a real power.

**A hypothesis in this file, not a theorem and not an axiom.**  It is a published result whose
proof is not formalized here.  The transcription was checked against the two quotations named
above, not against Rhin's paper itself. -/
def RhinBound : Prop :=
  ∀ u₀ u₁ u₂ : ℤ, 2 ≤ max |u₁| |u₂| →
    ((max |u₁| |u₂| : ℤ) : ℝ) ^ (-13.3 : ℝ) ≤
      |(u₀ : ℝ) + (u₁ : ℝ) * Real.log 2 + (u₂ : ℝ) * Real.log 3|

namespace Rhin

/-- The condition `H ≥ 2` in `RhinBound` cannot be dropped: at `(u₀, u₁, u₂) = (0, 1, 0)`, of
height `1`, the inequality would read `1 ≤ log 2`, which is false.  (Unconditional; a check on
the transcription of the hypothesis.) -/
theorem height_one_fails :
    |((0 : ℤ) : ℝ) + ((1 : ℤ) : ℝ) * Real.log 2 + ((0 : ℤ) : ℝ) * Real.log 3| <
      ((max |(1 : ℤ)| |(0 : ℤ)| : ℤ) : ℝ) ^ (-13.3 : ℝ) := by
  have h1 : (0 : ℝ) < Real.log 2 := Real.log_pos (by norm_num)
  have h2 := Real.log_two_lt_d9
  have e : ((0 : ℤ) : ℝ) + ((1 : ℤ) : ℝ) * Real.log 2 + ((0 : ℤ) : ℝ) * Real.log 3
      = Real.log 2 := by push_cast; ring
  rw [e, abs_of_pos h1]
  norm_num
  linarith

/-- A sharp cell in logarithms: if `3 ^ s < 2 ^ k` then `0 < k log 2 - s log 3`.
(Unconditional, elementary.) -/
theorem log_gap_pos_of_lt {k s : ℕ} (h : 3 ^ s < 2 ^ k) :
    0 < (k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3 := by
  have hR : (3 : ℝ) ^ s < 2 ^ k := by exact_mod_cast h
  have h1 := Real.log_lt_log (by positivity) hR
  rw [Real.log_pow, Real.log_pow] at h1
  linarith

/-- Rhin's bound applied to a cell (conditional on `RhinBound`): for `2 ≤ k` and `s ≤ k`,
`k ^ (-13.3) ≤ |k log 2 - s log 3|`.  This is the hypothesis at `(u₀, u₁, u₂) = (0, k, -s)`,
whose height is `max (k, s) = k`. -/
theorem log_gap_ge (hR : RhinBound) {k s : ℕ} (hk : 2 ≤ k) (hs : s ≤ k) :
    (k : ℝ) ^ (-13.3 : ℝ) ≤ |(k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3| := by
  have hmax : max |(k : ℤ)| |(-(s : ℤ))| = (k : ℤ) := by
    rw [abs_neg, Nat.abs_cast, Nat.abs_cast]
    exact max_eq_left (by exact_mod_cast hs)
  have h1 := hR 0 k (-s) (by rw [hmax]; exact_mod_cast hk)
  rw [hmax] at h1
  have e : ((0 : ℤ) : ℝ) + ((k : ℤ) : ℝ) * Real.log 2 + ((-(s : ℤ) : ℤ) : ℝ) * Real.log 3
      = (k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3 := by push_cast; ring
  rw [e] at h1
  exact_mod_cast h1

/-- A positive cycle of the Terras map has at least two steps: it has an odd step
(`pos_cycle_odds_pos`) and lives in a sharp cell (`pos_cycle_sharp`), and `3 < 2 ^ k` needs
`k ≥ 2`.  So the cell of a positive cycle always has height at least `2`.  (Unconditional.) -/
theorem two_le_period {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) : 2 ≤ k := by
  have hs := pos_cycle_odds_pos hn hk h
  have hsharp := pos_cycle_sharp hn hk h
  by_contra hlt
  obtain rfl : k = 1 := by omega
  have h3 : (3 : ℤ) ^ 1 ≤ 3 ^ odds 1 n := pow_le_pow_right₀ (by norm_num) hs
  norm_num at hsharp h3
  linarith

end Rhin

/-! ### The comma under Rhin's bound -/

/-- **The comma gap under Rhin's bound** (conditional on `RhinBound`; the standard passage from
a linear form in logarithms to a difference of powers, not a new result).  For `2 ≤ k` and a
sharp cell `3 ^ s < 2 ^ k`,

  `3 ^ s * k ^ (-13.3) ≤ 2 ^ k - 3 ^ s`.

In words: a power of two exceeds a smaller power of three by at least the fraction `k ^ (-13.3)`
of it.  Compare `comma_gap_sharp` in `Collatz/Abc.lean`, where the abc hypothesis loses a factor
exponential in `k`. -/
theorem comma_gap_of_rhin (hR : RhinBound) {k s : ℕ} (hk : 2 ≤ k) (h : 3 ^ s < 2 ^ k) :
    (3 : ℝ) ^ s * (k : ℝ) ^ (-13.3 : ℝ) ≤ 2 ^ k - 3 ^ s := by
  have hs : s ≤ k := by
    by_contra hlt
    have h1 : 2 ^ k ≤ 3 ^ s :=
      (Nat.pow_le_pow_left (by norm_num) k).trans (Nat.pow_le_pow_right (by norm_num) (by omega))
    omega
  have hpos := Rhin.log_gap_pos_of_lt h
  have hge := Rhin.log_gap_ge hR hk hs
  rw [abs_of_pos hpos] at hge
  have e2 : (2 : ℝ) ^ k = Real.exp ((k : ℝ) * Real.log 2) := by
    rw [mul_comm, Real.exp_mul, Real.exp_log (by norm_num), Real.rpow_natCast]
  have e3 : (3 : ℝ) ^ s = Real.exp ((s : ℝ) * Real.log 3) := by
    rw [mul_comm, Real.exp_mul, Real.exp_log (by norm_num), Real.rpow_natCast]
  have e : (2 : ℝ) ^ k
      = 3 ^ s * Real.exp ((k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3) := by
    rw [e2, e3, ← Real.exp_add]
    congr 1
    ring
  have h1 := Real.add_one_le_exp ((k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3)
  have h3 : (0 : ℝ) < 3 ^ s := by positivity
  have h4 : (k : ℝ) ^ (-13.3 : ℝ)
      ≤ Real.exp ((k : ℝ) * Real.log 2 - (s : ℝ) * Real.log 3) - 1 := by linarith
  have h5 := mul_le_mul_of_nonneg_left h4 h3.le
  rw [e]
  linarith

/-! ### Cycles: the linear form from above (unconditional) -/

/-- **The linear form of a positive cycle is positive** (unconditional; the sign theorem
`pos_cycle_sharp` in logarithms).  A positive cycle of the Terras map with `k` steps and
`s = odds k n` odd steps has `0 < k log 2 - s log 3`. -/
theorem cycle_log_gap_pos {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) :
    0 < (k : ℝ) * Real.log 2 - (odds k n : ℝ) * Real.log 3 :=
  Rhin.log_gap_pos_of_lt (by exact_mod_cast pos_cycle_sharp hn hk h)

/-- **The linear form of a positive cycle is small** (unconditional; the cycle inequality of
Crandall 1978 and Eliahou 1993 in logarithms, with `log (1 + x) ≤ x`).  A positive cycle of the
Terras map with `k` steps, `s = odds k n` odd steps and all elements at least `m > 0` has

  `k log 2 - s log 3 ≤ s / (3 m)`.

Each of the `s` odd steps at an element `x ≥ m` contributes `log (1 + 1 / (3 x)) ≤ 1 / (3 m)`. -/
theorem cycle_log_gap_le {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k)
    (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (k : ℝ) * Real.log 2 - (odds k n : ℝ) * Real.log 3 ≤ (odds k n : ℝ) / (3 * (m : ℝ)) := by
  obtain ⟨-, hc⟩ := cycle_inequality hm hk hmin h
  generalize odds k n = s at hc ⊢
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hcR : (2 : ℝ) ^ k * (m : ℝ) ^ s ≤ (3 * m + 1) ^ s := by exact_mod_cast hc
  have h1 := Real.log_le_log (by positivity) hcR
  rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow,
    Real.log_pow] at h1
  have h2 : Real.log (3 * (m : ℝ) + 1) ≤ Real.log 3 + Real.log m + 1 / (3 * (m : ℝ)) := by
    have e : 3 * (m : ℝ) + 1 = 3 * m * (1 + 1 / (3 * (m : ℝ))) := by field_simp
    have h0 : (0 : ℝ) < 1 + 1 / (3 * (m : ℝ)) := by positivity
    have h3 := Real.log_le_sub_one_of_pos h0
    rw [e, Real.log_mul (by positivity) h0.ne', Real.log_mul (by norm_num) hmR.ne']
    linarith
  have h3 := mul_le_mul_of_nonneg_left h2 (Nat.cast_nonneg s)
  have e : (s : ℝ) / (3 * (m : ℝ)) = s * (1 / (3 * (m : ℝ))) := by ring
  rw [e]
  rw [mul_add, mul_add] at h3
  linarith

/-! ### Cycles under Rhin's bound -/

/-- **The linear form of a positive cycle under Rhin's bound** (conditional on `RhinBound`).
A positive cycle of the Terras map with `k` steps and `s = odds k n` odd steps has
`k ^ (-13.3) ≤ k log 2 - s log 3`.  No lower bound on `k` is assumed: a positive cycle has
`k ≥ 2` (`Rhin.two_le_period`). -/
theorem cycle_log_gap_ge_of_rhin (hR : RhinBound) {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) :
    (k : ℝ) ^ (-13.3 : ℝ) ≤ (k : ℝ) * Real.log 2 - (odds k n : ℝ) * Real.log 3 := by
  have h1 := Rhin.log_gap_ge hR (Rhin.two_le_period hn hk h) (odds_le k n)
  rwa [abs_of_pos (cycle_log_gap_pos hn hk h)] at h1

/-- **The minimum of a cycle under Rhin's bound** (conditional on `RhinBound`; not claimed as
new: it is the argument of Steiner 1977 and Simons–de Weger 2005, Corollary 13, for a general
cycle).  Assume Rhin's bound.  A positive cycle of the Terras map with `k` steps,
`s = odds k n` odd steps and all elements at least `m > 0` satisfies

  `3 m ≤ s * k ^ 13.3`.

In words: for every length `k` at once, a cycle with `k` steps and `s` odd steps cannot lie
entirely above `s * k ^ 13.3 / 3`.  Rhin's bound holds the linear form `k log 2 - s log 3` above
`k ^ (-13.3)`, and the cycle holds it below `s / (3 m)` (`cycle_log_gap_le`).

This is an upper bound for the smallest element of a cycle.  It does not exclude any cycle, and
it does not prove the Collatz conjecture. -/
theorem cycle_min_le_of_rhin (hR : RhinBound) {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k)
    (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    3 * (m : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) := by
  have hn : 0 < n := lt_of_lt_of_le hm (by simpa using hmin 0 hk)
  have hgap := cycle_log_gap_ge_of_rhin hR hn hk h
  have hle := cycle_log_gap_le hm hk hmin h
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hkR : (0 : ℝ) < k := by exact_mod_cast hk
  have h1 : (k : ℝ) ^ (-13.3 : ℝ) ≤ (odds k n : ℝ) / (3 * (m : ℝ)) := hgap.trans hle
  rw [le_div_iff₀ (by positivity)] at h1
  have hpos : (0 : ℝ) < (k : ℝ) ^ (13.3 : ℝ) := Real.rpow_pos_of_pos hkR _
  have e : (k : ℝ) ^ (13.3 : ℝ) * (k : ℝ) ^ (-13.3 : ℝ) = 1 := by
    rw [← Real.rpow_add hkR]
    norm_num
  calc 3 * (m : ℝ) = (k : ℝ) ^ (13.3 : ℝ) * ((k : ℝ) ^ (-13.3 : ℝ) * (3 * (m : ℝ))) := by
        rw [← mul_assoc, e, one_mul]
    _ ≤ (k : ℝ) ^ (13.3 : ℝ) * (odds k n : ℝ) := mul_le_mul_of_nonneg_left h1 hpos.le
    _ = (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) := mul_comm _ _

/-- **The minimum of a cycle under Rhin's bound, in terms of the length alone** (conditional on
`RhinBound`).  Since `s ≤ k`, a positive cycle with `k` steps and all elements at least `m > 0`
satisfies `3 m ≤ k ^ 14.3`.  An upper bound for the smallest element; it excludes no cycle. -/
theorem cycle_min_le_of_rhin_length (hR : RhinBound) {n m : ℤ} {k : ℕ} (hm : 0 < m)
    (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    3 * (m : ℝ) ≤ (k : ℝ) ^ (14.3 : ℝ) := by
  have h1 := cycle_min_le_of_rhin hR hm hk hmin h
  have hkR : (0 : ℝ) < k := by exact_mod_cast hk
  have hs : (odds k n : ℝ) ≤ k := by exact_mod_cast odds_le k n
  have hpos : (0 : ℝ) < (k : ℝ) ^ (13.3 : ℝ) := Real.rpow_pos_of_pos hkR _
  have e : (k : ℝ) ^ (14.3 : ℝ) = k * (k : ℝ) ^ (13.3 : ℝ) := by
    rw [show (14.3 : ℝ) = 1 + 13.3 by norm_num, Real.rpow_add hkR, Real.rpow_one]
  rw [e]
  exact h1.trans (mul_le_mul_of_nonneg_right hs hpos.le)

/-- **A cycle contains a small element, under Rhin's bound** (conditional on `RhinBound`).
Every positive cycle of the Terras map with `k` steps and `s = odds k n` odd steps contains an
element `x = T^[i] n` with `3 x ≤ s * k ^ 13.3`.  This is `cycle_min_le_of_rhin` at the smallest
element.  It says where a cycle of a given length would have to pass; it does not say that there
is no cycle. -/
theorem exists_cycle_element_le_of_rhin (hR : RhinBound) {n : ℤ} {k : ℕ} (hn : 0 < n)
    (hk : 0 < k) (h : T^[k] n = n) :
    ∃ i, i < k ∧ 3 * (T^[i] n : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) := by
  obtain ⟨i, hi, hmin⟩ := Finset.exists_min_image (Finset.range k) (fun i => T^[i] n)
    ⟨0, Finset.mem_range.mpr hk⟩
  exact ⟨i, Finset.mem_range.mp hi, cycle_min_le_of_rhin hR (iterate_pos hn i) hk
    (fun j hj => hmin j (Finset.mem_range.mpr hj)) h⟩

/-! ### With a verification bound -/

/-- **Rhin's bound against a verification bound** (conditional on `RhinBound`).  If every
positive integer below `M` reaches `1`, then a nontrivial positive cycle with `k` steps and
`s = odds k n` odd steps satisfies `3 M ≤ s * k ^ 13.3`: all its elements are at least `M`
(`cycle_elements_ge`), and `cycle_min_le_of_rhin` applies.

This is a lower bound for the size of a hypothetical cycle in closed form, for every `M` at
once.  For any given `M` it is much weaker than the computation of `odds_ge_of_verified`.  It
does not say that there is no nontrivial cycle. -/
theorem nontrivial_cycle_of_rhin_of_verified (hR : RhinBound) {M : ℤ} (hM0 : 0 < M)
    (hM : ∀ x : ℤ, 0 < x → x < M → ReachesOne x) {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    3 * (M : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) :=
  cycle_min_le_of_rhin hR hM0 hk (fun i _ => cycle_elements_ge hM hn hk h hnt i) h

/-- Rhin's bound with the kernel verification below `2 ^ 16` (conditional on `RhinBound`): a
nontrivial positive cycle with `k` steps and `s = odds k n` odd steps satisfies
`3 * 65536 ≤ s * k ^ 13.3`.

**This instance carries no information.**  The same inequality holds without Rhin's bound
(`nontrivial_cycle_bound_unconditional`), because `s ≥ 306` and `k ≥ 485` are proved
unconditionally in `Collatz/SmallCycles.lean`.  It is stated to show the shape of the result;
the content is in `nontrivial_cycle_of_rhin_of_verified`, where `65536` is replaced by any
verified bound. -/
theorem nontrivial_cycle_of_rhin (hR : RhinBound) {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    3 * (65536 : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) := by
  have h1 := nontrivial_cycle_of_rhin_of_verified hR (M := 65536) (by norm_num)
    reachesOne_below_65536 hn hk h hnt
  exact_mod_cast h1

/-- The conclusion of `nontrivial_cycle_of_rhin` holds **without** Rhin's bound (unconditional):
a nontrivial positive cycle has `s ≥ 306` and `k ≥ 485`, so `s * k ^ 13.3 ≥ 306 * 485 ^ 2`,
which is far more than `3 * 65536`.  Recorded so that nobody mistakes the conditional instance
for new information. -/
theorem nontrivial_cycle_bound_unconditional {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    3 * (65536 : ℝ) ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) := by
  have hs : (306 : ℝ) ≤ odds k n := by
    exact_mod_cast nontrivial_cycle_odds_ge_306 hn hk h hnt
  have hk' : (485 : ℝ) ≤ k := by
    exact_mod_cast nontrivial_cycle_period_ge_485 hn hk h hnt
  have h1 : (k : ℝ) ^ (2 : ℝ) ≤ (k : ℝ) ^ (13.3 : ℝ) :=
    Real.rpow_le_rpow_of_exponent_le (by linarith) (by norm_num)
  rw [Real.rpow_two] at h1
  have h2 : (485 : ℝ) ^ 2 ≤ (k : ℝ) ^ 2 := pow_le_pow_left₀ (by norm_num) hk' 2
  have h3 : (306 : ℝ) * (k : ℝ) ^ 2 ≤ (odds k n : ℝ) * (k : ℝ) ^ (13.3 : ℝ) :=
    mul_le_mul hs h1 (by positivity) (by positivity)
  norm_num at h2
  linarith

end Collatz
