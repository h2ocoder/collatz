import Collatz.Cycle
import Mathlib.NumberTheory.ArithmeticFunction.Liouville
import Mathlib.NumberTheory.DirichletCharacter.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# The Liouville function across Collatz steps, conditional on OpenAI's two-point Chowla statement

The Liouville function `λ(n)` is `+1` when `n` has an even number of prime factors (counted
with repetition) and `-1` when it has an odd number.  It is the simplest record of the prime
factorisation of `n` that is completely multiplicative.

**Question.**  If you know `λ(n)`, do you know anything about `λ` of the number the Collatz map
sends `n` to?

**Answer, conditional on one statement from OpenAI's December 2026 release.**  Only what the
halvings tell you.  After `k` steps of the Terras map the average of `λ(n) · λ(T^k n)` tends to
`(-1)^k / 2^k`.  All of it comes from the numbers divisible by `2 ^ k`, whose `k` steps are all
halvings (each halving removes one prime factor and flips `λ`).  On every other residue class
modulo `2 ^ k` the average tends to zero.

## The hypothesis

`LiouvilleLogSaving` is the statement of the theorem
`OAI.OrdinaryTwoPointCorrelations.liouville_log_saving` of `github.com/openai/math`
(family 007, manuscript "Ordinary two-point correlations of multiplicative functions", file
`lean/ComparatorChallenges/OrdinaryTwoPointCorrelations.lean`, commit `0a7d702`), transcribed
with the same binders: for non-proportional forms `a₁ n + b₁` and `a₂ n + b₂`,

  `‖∑_{n ≤ X} λ(a₁ n + b₁) λ(a₂ n + b₂)‖ ≤ C · X / (log X) ^ c`.

It is a **claim of an unrefereed manuscript**, with a Lean proof in OpenAI's repository that
this repository has not rebuilt.  Here it is a hypothesis, never an axiom.  The constant `C`
depends on the four coefficients in a way the manuscript does not make explicit, so nothing
below is uniform in the number of steps `k`.

## Why the Collatz map fits the statement exactly

On the residue class of `r` modulo `2 ^ k` the `k`-th iterate is an affine form
(`iterate_add_two_pow_mul`, Terras 1976):

  `T^k (2^k t + r) = 3^s t + d`,   `s = odds k r`,  `d = T^k r`.

So `λ(n) λ(T^k n)` along the class is a two-point correlation of the forms `2^k t + r` and
`3^s t + d`.  They are proportional exactly when `2^k d = 3^s r`, and the orbit formula
`3^s r + carry = 2^k d` says the difference is the carry, which is positive as soon as there is
one odd step (`class_forms_not_proportional`).  The `+1` of `3x + 1` is what makes the two forms
independent.

## What is proved here

* `class_forms_not_proportional` (unconditional).
* `liouville_class_of_logSaving` (conditional): the bound on every class with an odd step.
* `stepCorr_two_pow_mul` (unconditional): on multiples of `2 ^ k` the product is exactly
  `(-1) ^ k`.
* `liouville_iterate_average_of_logSaving` (conditional):
  `‖∑_{n < 2^k M} λ(n) λ(T^k n) - (-1)^k (M - 1)‖ ≤ C · M / (log M)^c + 2^(k+1)`.
  Dividing by `2^k M`: the average tends to `(-1)^k / 2^k`.
* `elliott_class_of_affineCorrectedElliott` (conditional on a second statement of the same
  family, `AffineCorrectedElliott`): for any two bounded multiplicative functions, one of them
  far from every Dirichlet character, the average of `f(n) g(T^k n)` on such a class tends to
  zero.  No rate.
* `log_average_class_of_tao` (conditional on `TaoLogChowla`, which is a published theorem of
  Tao, 2016, and not a claim of OpenAI's): the same on every such class with a logarithmic
  average.
* `liouville_odd_step_of_logSaving`, with the same statement for the mirror map `3x − 1`
  (`liouville_mirror_odd_step_of_logSaving`) and the cousin `5x + 1`
  (`liouville_cousin_odd_step_of_logSaving`).

## What this is not

It says nothing about whether orbits fall.  The same statements hold for `3x − 1` and
`5x + 1`, which have other cycles (and, for `5x + 1`, conjecturally divergent orbits); the two
theorems at the end of the file record this.  The result is a statement about *independence*:
the multiplicative structure of `n` (as far as `λ` sees it) is forgotten after a single odd
step.
-/

namespace Collatz

open PoSW

namespace OpenAI

/-! ### Transcription of `OAI.TwoPointCorrelations` -/

/-- The Liouville function as a complex-valued function on `ℕ`.  (Transcribed.) -/
noncomputable def liouville (n : ℕ) : ℂ := ArithmeticFunction.liouville n

/-- The two-point sum of `f` and `g` along the forms `a₁ n + b₁` and `a₂ n + b₂`.
(Transcribed.) -/
noncomputable def affineSum (f g : ℕ → ℂ) (a₁ a₂ b₁ b₂ N : ℕ) : ℂ :=
  ∑ n ∈ Finset.Icc 1 N, f (a₁ * n + b₁) * g (a₂ * n + b₂)

/-- The statement of `OAI.OrdinaryTwoPointCorrelations.liouville_log_saving`, as a proposition.
**A claim of OpenAI's release; a hypothesis here.** -/
def LiouvilleLogSaving : Prop :=
  ∃ c : ℝ, 0 < c ∧ ∀ a₁ a₂ b₁ b₂ : ℕ,
    0 < a₁ → 0 < a₂ → a₁ * b₂ ≠ a₂ * b₁ →
    ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
      ‖affineSum liouville liouville a₁ a₂ b₁ b₂ ⌊X⌋₊‖ ≤
        C * X / Real.rpow (Real.log X) c

/-! ### Elementary facts about `λ` -/

theorem liouville_zero : liouville 0 = 0 := by simp [liouville]

/-- Doubling flips `λ`. -/
theorem liouville_two_mul (m : ℕ) : liouville (2 * m) = -liouville m := by
  have h2 : ArithmeticFunction.liouville 2 = -1 := by
    rw [ArithmeticFunction.liouville_apply (by norm_num),
      ArithmeticFunction.cardFactors_apply_prime Nat.prime_two]
    norm_num
  simp only [liouville]
  rw [ArithmeticFunction.liouville_apply_mul, h2]
  push_cast
  ring

theorem liouville_two_pow_mul (k m : ℕ) : liouville (2 ^ k * m) = (-1) ^ k * liouville m := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : 2 ^ (k + 1) * m = 2 * (2 ^ k * m) := by ring
    rw [e, liouville_two_mul, ih]
    ring

theorem liouville_mul_self {m : ℕ} (hm : m ≠ 0) : liouville m * liouville m = 1 := by
  simp only [liouville]
  rw [ArithmeticFunction.liouville_apply hm]
  push_cast
  rw [← mul_pow]
  norm_num

theorem norm_liouville_le (n : ℕ) : ‖liouville n‖ ≤ 1 := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [liouville]
  · simp only [liouville]
    rw [ArithmeticFunction.liouville_apply hn.ne']
    push_cast
    simp

/-! ### The `k`-th iterate on a residue class modulo `2 ^ k` -/

theorem iterate_nonneg {n : ℤ} (h : 0 ≤ n) (k : ℕ) : 0 ≤ T^[k] n := by
  have h1 := three_pow_mul_le (n := n) k
  have h2 : (0 : ℤ) ≤ 3 ^ odds k n * n := mul_nonneg (by positivity) h
  have h3 : (0 : ℤ) < 2 ^ k := by positivity
  by_contra hneg
  have h4 : T^[k] n < 0 := not_le.mp hneg
  nlinarith

/-- On the class of `r` modulo `2 ^ k`, the `k`-th iterate is the affine form
`3 ^ s * t + d` with `s = odds k r` and `d = T^[k] r`.  (Terras 1976.) -/
theorem iterate_class (k r t : ℕ) :
    T^[k] ((2 ^ k * t + r : ℕ) : ℤ)
      = ((3 ^ odds k (r : ℤ) * t + (T^[k] (r : ℤ)).toNat : ℕ) : ℤ) := by
  have h := (iterate_add_two_pow_mul k (r : ℤ) (t : ℤ)).2
  have hnn : 0 ≤ T^[k] (r : ℤ) := iterate_nonneg (Int.natCast_nonneg r) k
  have hd : ((T^[k] (r : ℤ)).toNat : ℤ) = T^[k] (r : ℤ) := Int.toNat_of_nonneg hnn
  have e : ((2 ^ k * t + r : ℕ) : ℤ) = (r : ℤ) + 2 ^ k * (t : ℤ) := by
    push_cast
    ring
  have e2 : ((3 ^ odds k (r : ℤ) * t + (T^[k] (r : ℤ)).toNat : ℕ) : ℤ)
      = T^[k] (r : ℤ) + 3 ^ odds k (r : ℤ) * (t : ℤ) := by
    rw [Nat.cast_add, hd]
    push_cast
    ring
  rw [e, h, e2]

theorem toNat_iterate_class (k r t : ℕ) :
    (T^[k] ((2 ^ k * t + r : ℕ) : ℤ)).toNat
      = 3 ^ odds k (r : ℤ) * t + (T^[k] (r : ℤ)).toNat := by
  rw [iterate_class]
  exact Int.toNat_natCast _

/-- **The two forms are independent as soon as there is an odd step.**  With `s = odds k r` and
`d = T^[k] r`, the forms `2 ^ k * t + r` and `3 ^ s * t + d` are not proportional when `s > 0`:
`2 ^ k * d - 3 ^ s * r` is the carry of the `+1`s, which is positive. -/
theorem class_forms_not_proportional {k r : ℕ} (hs : 0 < odds k (r : ℤ)) :
    2 ^ k * (T^[k] (r : ℤ)).toNat ≠ 3 ^ odds k (r : ℤ) * r := by
  intro h
  have hf := orbit_formula k (r : ℤ)
  have hc : 0 < carry k (r : ℤ) := cc_pos_of_ones_pos hs
  have hnn : 0 ≤ T^[k] (r : ℤ) := iterate_nonneg (Int.natCast_nonneg r) k
  have hd : ((T^[k] (r : ℤ)).toNat : ℤ) = T^[k] (r : ℤ) := Int.toNat_of_nonneg hnn
  have h' : (2 : ℤ) ^ k * ((T^[k] (r : ℤ)).toNat : ℤ) = 3 ^ odds k (r : ℤ) * (r : ℤ) := by
    exact_mod_cast h
  rw [hd] at h'
  linarith

/-- A number not divisible by `2 ^ k` has an odd step among its first `k` steps. -/
theorem odds_pos_of_not_dvd : ∀ (k : ℕ) (n : ℤ), ¬ (2 : ℤ) ^ k ∣ n → 0 < odds k n := by
  intro k
  induction k with
  | zero =>
    intro n h
    exact absurd (by simp) h
  | succ k ih =>
    intro n h
    rcases Int.emod_two_eq_zero_or_one n with h0 | h1
    · rw [odds_succ_even h0]
      apply ih
      intro hd
      apply h
      rw [T_even h0] at hd
      obtain ⟨c, hc⟩ := hd
      refine ⟨c, ?_⟩
      calc n = 2 * (n / 2) := by omega
        _ = 2 * (2 ^ k * c) := by rw [hc]
        _ = 2 ^ (k + 1) * c := by ring
    · rw [odds_succ_odd h1]
      omega

/-- `k` halvings undo a multiplication by `2 ^ k`. -/
theorem iterate_two_pow_mul (k : ℕ) (m : ℤ) : T^[k] (2 ^ k * m) = m := by
  induction k with
  | zero => simp
  | succ k ih =>
    have e : (2 : ℤ) ^ (k + 1) * m = 2 * (2 ^ k * m) := by ring
    have h0 : ((2 : ℤ) ^ (k + 1) * m) % 2 = 0 := by
      rw [e]
      exact Int.mul_emod_right 2 _
    rw [Function.iterate_succ_apply, T_even h0, e, Int.mul_ediv_cancel_left _ (by norm_num), ih]

/-! ### The correlation `λ(n) · λ(T^k n)` -/

/-- The product `λ(n) · λ(T^k n)`. -/
noncomputable def stepCorr (k n : ℕ) : ℂ := liouville n * liouville (T^[k] (n : ℤ)).toNat

theorem norm_stepCorr_le (k n : ℕ) : ‖stepCorr k n‖ ≤ 1 := by
  unfold stepCorr
  rw [norm_mul]
  have h1 := norm_liouville_le n
  have h2 := norm_liouville_le (T^[k] (n : ℤ)).toNat
  have h3 := norm_nonneg (liouville n)
  have h4 := norm_nonneg (liouville (T^[k] (n : ℤ)).toNat)
  nlinarith

/-- **On multiples of `2 ^ k` the correlation is exactly `(-1) ^ k`**: `k` halvings remove `k`
prime factors. -/
theorem stepCorr_two_pow_mul (k : ℕ) {m : ℕ} (hm : m ≠ 0) :
    stepCorr k (2 ^ k * m) = (-1) ^ k := by
  unfold stepCorr
  have e : (T^[k] ((2 ^ k * m : ℕ) : ℤ)).toNat = m := by
    have e1 : ((2 ^ k * m : ℕ) : ℤ) = 2 ^ k * (m : ℤ) := by push_cast; ring
    rw [e1, iterate_two_pow_mul]
    exact Int.toNat_natCast m
  rw [e, liouville_two_pow_mul, mul_assoc, liouville_mul_self hm, mul_one]

/-- **λ across `k` steps on one residue class** (conditional on `LiouvilleLogSaving`).  On a
class `r` modulo `2 ^ k` whose first `k` steps include an odd one, the sum of
`λ(n) · λ(T^k n)` over the first `X` members of the class is at most `C · X / (log X) ^ c`.
The exponent `c` is the same for all classes; the constant `C` depends on `k` and `r`. -/
theorem liouville_class_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∀ k r : ℕ, 0 < odds k (r : ℤ) →
      ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
        ‖∑ t ∈ Finset.Icc 1 ⌊X⌋₊, stepCorr k (2 ^ k * t + r)‖
          ≤ C * X / Real.rpow (Real.log X) c := by
  obtain ⟨c, hc, h⟩ := h
  refine ⟨c, hc, fun k r hs => ?_⟩
  obtain ⟨C, hC, hX⟩ := h (2 ^ k) (3 ^ odds k (r : ℤ)) r (T^[k] (r : ℤ)).toNat
    (by positivity) (by positivity) (class_forms_not_proportional hs)
  refine ⟨C, hC, fun X h3 => ?_⟩
  have e : ∀ t : ℕ, stepCorr k (2 ^ k * t + r)
      = liouville (2 ^ k * t + r)
        * liouville (3 ^ odds k (r : ℤ) * t + (T^[k] (r : ℤ)).toNat) := by
    intro t
    unfold stepCorr
    rw [toNat_iterate_class]
  simp only [e]
  exact hX X h3

/-! ### From sums over `1 ≤ t ≤ M` to sums over `t < M` -/

theorem sum_range_add_eq (g : ℕ → ℂ) (M : ℕ) :
    ∑ t ∈ Finset.range M, g t + g M = g 0 + ∑ t ∈ Finset.Icc 1 M, g t := by
  induction M with
  | zero => simp
  | succ M ih =>
    rw [Finset.sum_range_succ, ih, Finset.sum_Icc_succ_top (by omega)]
    ring

theorem norm_sum_range_le (g : ℕ → ℂ) (hg : ∀ t, ‖g t‖ ≤ 1) (M : ℕ) :
    ‖∑ t ∈ Finset.range M, g t‖ ≤ ‖∑ t ∈ Finset.Icc 1 M, g t‖ + 2 := by
  have h2 := sum_range_add_eq g M
  have h3 : ∑ t ∈ Finset.range M, g t = g 0 + ∑ t ∈ Finset.Icc 1 M, g t - g M := by
    rw [← h2]
    ring
  rw [h3]
  have t1 := norm_sub_le (g 0 + ∑ t ∈ Finset.Icc 1 M, g t) (g M)
  have t2 := norm_add_le (g 0) (∑ t ∈ Finset.Icc 1 M, g t)
  have t3 := hg 0
  have t4 := hg M
  linarith

/-- Splitting `n < K * M` into residue classes modulo `K`. -/
theorem sum_range_mul (f : ℕ → ℂ) (K M : ℕ) :
    ∑ n ∈ Finset.range (K * M), f n
      = ∑ r ∈ Finset.range K, ∑ t ∈ Finset.range M, f (K * t + r) := by
  induction M with
  | zero => simp
  | succ M ih =>
    rw [Nat.mul_succ, Finset.sum_range_add, ih, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun r _ => ?_
    rw [Finset.sum_range_succ]

/-- The class of `0`: the sum over `t ≤ M` is exactly `(-1) ^ k * M`. -/
theorem sum_even_class (k M : ℕ) :
    ∑ t ∈ Finset.range (M + 1), stepCorr k (2 ^ k * t + 0) = (-1) ^ k * (M : ℂ) := by
  induction M with
  | zero => simp [stepCorr, liouville_zero]
  | succ M ih =>
    rw [Finset.sum_range_succ, ih, add_zero, stepCorr_two_pow_mul k (Nat.succ_ne_zero M)]
    push_cast
    ring

/-! ### The average over all `n` -/

/-- Any finite set of residue classes with an odd step, together (conditional on
`LiouvilleLogSaving`). -/
theorem liouville_classes_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∀ (k : ℕ) (S : Finset ℕ), (∀ r ∈ S, 0 < odds k (r : ℤ)) →
      ∃ C : ℝ, 0 ≤ C ∧ ∀ M : ℕ, 3 ≤ M →
        ‖∑ r ∈ S, ∑ t ∈ Finset.range M, stepCorr k (2 ^ k * t + r)‖
          ≤ C * M / Real.rpow (Real.log M) c + 2 * S.card := by
  obtain ⟨c, hc, h⟩ := liouville_class_of_logSaving h
  refine ⟨c, hc, fun k S => ?_⟩
  induction S using Finset.induction_on with
  | empty =>
    intro _
    exact ⟨0, le_refl 0, fun M _ => by simp⟩
  | insert r S hr ih =>
    intro hS
    obtain ⟨C₁, hC₁, h₁⟩ := h k r (hS r (Finset.mem_insert_self r S))
    obtain ⟨C₂, hC₂, h₂⟩ := ih (fun x hx => hS x (Finset.mem_insert_of_mem hx))
    refine ⟨C₁ + C₂, by linarith, fun M hM => ?_⟩
    rw [Finset.sum_insert hr, Finset.card_insert_of_notMem hr]
    have a := h₁ (M : ℝ) (by exact_mod_cast hM)
    rw [Nat.floor_natCast] at a
    have a' := norm_sum_range_le (fun t => stepCorr k (2 ^ k * t + r))
      (fun t => norm_stepCorr_le k _) M
    have b := h₂ M hM
    have t := norm_add_le (∑ t ∈ Finset.range M, stepCorr k (2 ^ k * t + r))
      (∑ r ∈ S, ∑ t ∈ Finset.range M, stepCorr k (2 ^ k * t + r))
    have e : (C₁ + C₂) * (M : ℝ) / Real.rpow (Real.log M) c
        = C₁ * M / Real.rpow (Real.log M) c + C₂ * M / Real.rpow (Real.log M) c := by
      ring
    rw [e]
    push_cast
    linarith

/-- **The Liouville function across `k` Collatz steps** (conditional on `LiouvilleLogSaving`).
For every `k` there is a constant `C` with

  `‖∑_{n < 2^k M} λ(n) λ(T^k n) - (-1)^k (M - 1)‖ ≤ C · M / (log M)^c + 2^(k+1)`

for all `M ≥ 3`.  Dividing by the number of terms `2^k M`: the average of `λ(n) λ(T^k n)`
tends to `(-1)^k / 2^k`.  The whole limit comes from the multiples of `2 ^ k`. -/
theorem liouville_iterate_average_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∀ k : ℕ, ∃ C : ℝ, 0 ≤ C ∧ ∀ M : ℕ, 3 ≤ M →
      ‖∑ n ∈ Finset.range (2 ^ k * M), stepCorr k n - (-1) ^ k * ((M : ℂ) - 1)‖
        ≤ C * M / Real.rpow (Real.log M) c + 2 ^ (k + 1) := by
  obtain ⟨c, hc, h⟩ := liouville_classes_of_logSaving h
  refine ⟨c, hc, fun k => ?_⟩
  have hS : ∀ r ∈ (Finset.range (2 ^ k)).erase 0, 0 < odds k (r : ℤ) := by
    intro r hr
    obtain ⟨hr0, hrlt⟩ := Finset.mem_erase.mp hr
    have hrlt' := Finset.mem_range.mp hrlt
    apply odds_pos_of_not_dvd
    intro hd
    have h1 : (2 : ℤ) ^ k ≤ r :=
      Int.le_of_dvd (by exact_mod_cast Nat.pos_of_ne_zero hr0) hd
    have h2 : (r : ℤ) < 2 ^ k := by exact_mod_cast hrlt'
    linarith
  obtain ⟨C, hC, hM⟩ := h k _ hS
  refine ⟨C, hC, fun M hM3 => ?_⟩
  have h0 : (0 : ℕ) ∈ Finset.range (2 ^ k) := Finset.mem_range.mpr (by positivity)
  have hb := hM M hM3
  rw [sum_range_mul, ← Finset.add_sum_erase _ _ h0]
  obtain ⟨S, hSdef⟩ : ∃ S : ℂ, S = ∑ r ∈ (Finset.range (2 ^ k)).erase 0,
      ∑ t ∈ Finset.range M, stepCorr k (2 ^ k * t + r) := ⟨_, rfl⟩
  rw [← hSdef] at hb ⊢
  obtain ⟨M', rfl⟩ : ∃ M', M = M' + 1 := ⟨M - 1, by omega⟩
  rw [sum_even_class]
  have e : (-1 : ℂ) ^ k * (M' : ℂ) + S - (-1) ^ k * (((M' + 1 : ℕ) : ℂ) - 1) = S := by
    push_cast
    ring
  rw [e]
  have hcard : (((Finset.range (2 ^ k)).erase 0).card : ℝ) ≤ 2 ^ k := by
    have h1 : ((Finset.range (2 ^ k)).erase 0).card ≤ 2 ^ k := by
      calc ((Finset.range (2 ^ k)).erase 0).card ≤ (Finset.range (2 ^ k)).card :=
            Finset.card_erase_le
        _ = 2 ^ k := Finset.card_range _
    exact_mod_cast h1
  have e2 : (2 : ℝ) ^ (k + 1) = 2 * 2 ^ k := by ring
  rw [e2]
  linarith

/-! ### Any multiplicative function that does not imitate a character

OpenAI's family 007 also states a form of Elliott's conjecture for two affine forms
(`affine_corrected_elliott`).  It has no rate, but it covers every pair of bounded multiplicative
functions of which one is *uniformly non-pretentious*: it stays far from every Dirichlet
character twisted by `n ^ (i t)`.  The Liouville and Möbius functions are the standard examples
in the literature; no function is proved uniformly non-pretentious in this file, so the theorem
below is not applied to `λ` or `μ` here.  Dirichlet characters, whose values are roots of unity,
are among what the condition excludes, and so are their twists by `n ^ (i t)`, which are not
roots of unity.

Read on a residue class modulo `2 ^ k`, it says: a bounded multiplicative function that keeps a
correlation across an odd step has to imitate a twisted Dirichlet character. -/

/-- Multiplicativity on coprime positive integers.  (Transcribed.) -/
def Multiplicative (f : ℕ → ℂ) : Prop :=
  ∀ m n : ℕ, 0 < m → 0 < n → m.Coprime n → f (m * n) = f m * f n

/-- Bounded by one on the positive integers.  (Transcribed.) -/
def OneBounded (f : ℕ → ℂ) : Prop := ∀ n : ℕ, 0 < n → ‖f n‖ ≤ 1

/-- The primes up to `N`.  (Transcribed.) -/
def primesUpTo (N : ℕ) : Finset ℕ := (Finset.range (N + 1)).filter Nat.Prime

open scoped ComplexConjugate in
/-- The pretentious distance of `f` and `g` up to `N`, squared.  (Transcribed.) -/
noncomputable def squaredDistance (f g : ℕ → ℂ) (N : ℕ) : ℝ :=
  ∑ p ∈ primesUpTo N, (1 - (f p * conj (g p)).re) / (p : ℝ)

/-- A Dirichlet character twisted by `n ^ (i t)`.  (Transcribed.) -/
noncomputable def characterTwist {q : ℕ} (χ : DirichletCharacter ℂ q)
    (t : ℝ) (n : ℕ) : ℂ :=
  χ (n : ZMod q) * Complex.exp (((t * Real.log (n : ℝ) : ℝ) : ℂ) * Complex.I)

open Filter in
/-- `f` stays far from every twisted character.  (Transcribed.) -/
def UniformlyNonpretentious (f : ℕ → ℂ) : Prop :=
  ∀ (q : ℕ), 0 < q → ∀ (χ : DirichletCharacter ℂ q) (K : ℝ),
    ∀ᶠ N : ℕ in atTop, ∀ t : ℝ, |t| ≤ (N : ℝ) →
      K ≤ squaredDistance f (characterTwist χ t) N

open Filter in
/-- The statement of `OAI.OrdinaryTwoPointCorrelations.affine_corrected_elliott`, as a
proposition.  **A claim of OpenAI's release; a hypothesis here.** -/
def AffineCorrectedElliott : Prop :=
  ∀ f₁ f₂ : ℕ → ℂ, Multiplicative f₁ → Multiplicative f₂ →
    OneBounded f₁ → OneBounded f₂ →
    (UniformlyNonpretentious f₁ ∨ UniformlyNonpretentious f₂) →
    ∀ a₁ a₂ b₁ b₂ : ℕ, 0 < a₁ → 0 < a₂ → a₁ * b₂ ≠ a₂ * b₁ →
      Tendsto (fun N : ℕ => affineSum f₁ f₂ a₁ a₂ b₁ b₂ N / (N : ℂ)) atTop (nhds 0)

open Filter in
/-- **Only character-like information survives an odd step** (conditional on
`AffineCorrectedElliott`).  Let `f` and `g` be bounded multiplicative functions, one of them
uniformly non-pretentious.  On every residue class `r` modulo `2 ^ k` whose first `k` steps
include an odd one, the average of `f(n) · g(T^k n)` tends to zero. -/
theorem elliott_class_of_affineCorrectedElliott (h : AffineCorrectedElliott) {f g : ℕ → ℂ}
    (hf : Multiplicative f) (hg : Multiplicative g) (hf1 : OneBounded f) (hg1 : OneBounded g)
    (hnp : UniformlyNonpretentious f ∨ UniformlyNonpretentious g) {k r : ℕ}
    (hs : 0 < odds k (r : ℤ)) :
    Tendsto (fun N : ℕ =>
      (∑ t ∈ Finset.Icc 1 N,
        f (2 ^ k * t + r) * g (T^[k] ((2 ^ k * t + r : ℕ) : ℤ)).toNat) / (N : ℂ))
      atTop (nhds 0) := by
  have h1 := h f g hf hg hf1 hg1 hnp (2 ^ k) (3 ^ odds k (r : ℤ)) r (T^[k] (r : ℤ)).toNat
    (by positivity) (by positivity) (class_forms_not_proportional hs)
  simp only [toNat_iterate_class]
  exact h1

/-! ### The logarithmic average, from a published theorem

With the weights `1 / n` in place of equal weights, two-point Chowla for affine forms is a
published, refereed theorem: T. Tao, *The logarithmically averaged Chowla and Elliott
conjectures for two-point correlations*, Forum Math. Pi 4 (2016), Theorem 1.2 with the whole
range `1 ≤ n ≤ x`.  It is not in Mathlib, so it enters as a named hypothesis, like `RhinBound`.
The transcription is from the theorem as it is commonly quoted, restricted to shifts `b ≥ 0`
(a special case); the paper itself was not consulted in this session.

So the qualitative statement "λ is forgotten across an odd step", read with a logarithmic
average, does not depend on OpenAI's release. -/

open Filter in
/-- Tao's logarithmically averaged two-point Chowla theorem for affine forms with non-negative
shifts: `∑_{n ≤ N} λ(a₁ n + b₁) λ(a₂ n + b₂) / n = o(log N)` when the forms are not
proportional.  **A published theorem (Tao 2016); a hypothesis here.** -/
def TaoLogChowla : Prop :=
  ∀ a₁ a₂ b₁ b₂ : ℕ, 0 < a₁ → 0 < a₂ → a₁ * b₂ ≠ a₂ * b₁ →
    Tendsto (fun N : ℕ =>
      (∑ n ∈ Finset.Icc 1 N, liouville (a₁ * n + b₁) * liouville (a₂ * n + b₂) / (n : ℂ))
        / (Real.log N : ℂ)) atTop (nhds 0)

open Filter in
/-- **λ across `k` steps with a logarithmic average** (conditional on `TaoLogChowla`, a
published theorem).  On every residue class modulo `2 ^ k` whose first `k` steps include an odd
one, `∑_{t ≤ N} λ(n) λ(T^k n) / t = o(log N)`, with `n = 2 ^ k * t + r`. -/
theorem log_average_class_of_tao (h : TaoLogChowla) {k r : ℕ} (hs : 0 < odds k (r : ℤ)) :
    Tendsto (fun N : ℕ =>
      (∑ t ∈ Finset.Icc 1 N, stepCorr k (2 ^ k * t + r) / (t : ℂ)) / (Real.log N : ℂ))
      atTop (nhds 0) := by
  have h1 := h (2 ^ k) (3 ^ odds k (r : ℤ)) r (T^[k] (r : ℤ)).toNat
    (by positivity) (by positivity) (class_forms_not_proportional hs)
  simp only [stepCorr, toNat_iterate_class]
  exact h1

/-! ### One odd step, and the same for the mirror and the cousin -/

theorem T_two_mul_add_one (t : ℕ) : T ((2 * t + 1 : ℕ) : ℤ) = ((3 * t + 2 : ℕ) : ℤ) := by
  have hodd : ((2 * t + 1 : ℕ) : ℤ) % 2 = 1 := by
    push_cast
    omega
  rw [T_odd hodd]
  push_cast
  omega

/-- **λ forgets across one odd step** (conditional on `LiouvilleLogSaving`).  For odd
`n = 2 t + 1` the Terras step gives `3 t + 2`, and
`‖∑_{t ≤ X} λ(2 t + 1) λ(T (2 t + 1))‖ ≤ C · X / (log X) ^ c`. -/
theorem liouville_odd_step_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
      ‖∑ t ∈ Finset.Icc 1 ⌊X⌋₊,
          liouville (2 * t + 1) * liouville (T ((2 * t + 1 : ℕ) : ℤ)).toNat‖
        ≤ C * X / Real.rpow (Real.log X) c := by
  obtain ⟨c, hc, h⟩ := h
  obtain ⟨C, hC, hX⟩ := h 2 3 1 2 (by norm_num) (by norm_num) (by norm_num)
  refine ⟨c, hc, C, hC, fun X h3 => ?_⟩
  have e : ∀ t : ℕ, (T ((2 * t + 1 : ℕ) : ℤ)).toNat = 3 * t + 2 := by
    intro t
    rw [T_two_mul_add_one]
    exact Int.toNat_natCast _
  simp only [e]
  exact hX X h3

/-- **The mirror test fails, as it must.**  The same bound holds for the odd step of `3x − 1`,
which sends `2 t + 1` to `3 t + 1`.  So this kind of statement cannot separate `3x + 1` from
`3x − 1`. -/
theorem liouville_mirror_odd_step_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
      ‖∑ t ∈ Finset.Icc 1 ⌊X⌋₊, liouville (2 * t + 1) * liouville (3 * t + 1)‖
        ≤ C * X / Real.rpow (Real.log X) c := by
  obtain ⟨c, hc, h⟩ := h
  obtain ⟨C, hC, hX⟩ := h 2 3 1 1 (by norm_num) (by norm_num) (by norm_num)
  exact ⟨c, hc, C, hC, fun X h3 => hX X h3⟩

/-- **The cousin test fails too.**  The same bound holds for the odd step of `5x + 1`, which
sends `2 t + 1` to `5 t + 3`. -/
theorem liouville_cousin_odd_step_of_logSaving (h : LiouvilleLogSaving) :
    ∃ c : ℝ, 0 < c ∧ ∃ C : ℝ, 0 < C ∧ ∀ X : ℝ, 3 ≤ X →
      ‖∑ t ∈ Finset.Icc 1 ⌊X⌋₊, liouville (2 * t + 1) * liouville (5 * t + 3)‖
        ≤ C * X / Real.rpow (Real.log X) c := by
  obtain ⟨c, hc, h⟩ := h
  obtain ⟨C, hC, hX⟩ := h 2 5 1 3 (by norm_num) (by norm_num) (by norm_num)
  exact ⟨c, hc, C, hC, fun X h3 => hX X h3⟩

end OpenAI

end Collatz
