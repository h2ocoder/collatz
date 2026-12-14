import Collatz.Rhin
import Collatz.Verify
import Collatz.Energy
import Collatz.Abc

/-!
# Circuits: Steiner's theorem, conditional on Rhin's bound

A **circuit** (Steiner's word; a "1-cycle" in Simons and de Weger) is a cycle of the Terras map
that rises once and falls once: `a` odd steps in a row followed by `b` even steps in a row, back
to the start.  The trivial cycle `1 → 2 → 1` is the circuit with `a = b = 1`.

R. P. Steiner proved in 1977 that there is no other circuit.  His proof uses Baker's theory of
linear forms in logarithms.  That theory is not in Mathlib, so here it enters as the named
hypothesis `RhinBound` of `Collatz/Rhin.lean` (Rhin's 1987 bound
`|u₀ + u₁ log 2 + u₂ log 3| ≥ H ^ (-13.3)`), which is **assumed, not proved**.

## What is proved here

* `IsCircuit.equation` (unconditional): a circuit satisfies
  `n * (2 ^ (a + b) - 3 ^ a) = 3 ^ a - 2 ^ a`.  This is Steiner's equation.
* `IsCircuit.two_pow_le` (unconditional): `2 ^ a ≤ n + 1`, because `a` odd steps in a row need
  `2 ^ a` to divide `n + 1`.
* `steiner_of_rhin` (conditional on `RhinBound`): the only circuit is `1 → 2 → 1`.
* `circuit_bound_of_abc` (conditional on abc with exponent 2 and constant `K`): a circuit with
  `a` odd steps has `4 ^ a < 144 * K * 3 ^ a`.
* `steiner_of_abc` (conditional on the same, with `K` below `(4/3) ^ 2966 / 144`, about
  `10 ^ 368`): the only circuit is `1 → 2 → 1`.

## How the proof goes

The equation makes the comma `2 ^ (a + b) - 3 ^ a` small: multiplied by `n ≥ 2 ^ a - 1` it is
below `3 ^ a`.  Rhin's bound makes it large: at least `3 ^ a * (a + b) ^ (-13.3)`.  Together
`2 ^ a - 1 < (a + b) ^ 13.3 ≤ (2 a) ^ 14`, which fails from `a = 200` on.  Shorter circuits are
excluded by the kernel verification behind `nontrivial_cycle_odds_ge_2966`: a nontrivial cycle
has at least 2966 odd steps.

## What this is not

It is a known theorem, now machine-checked from one named analytic hypothesis.  It says nothing
about cycles with two or more rising stretches (Simons and de Weger 2005 treat up to 68 of them
with the same bound of Rhin and large computations, and Hercher 2023 extends that to 91), and
nothing about `NoCycle`.

`IsCircuit n a b` describes the cycle read from the bottom of its rise.  That every cycle with
one rise and one fall has such a starting point (rotate it) is immediate on paper and is not
proved in this file.

## The three barrier tests

* **The mirror.**  On the negative integers (the map `3x − 1`) there is a nontrivial circuit,
  `-5 → -7 → -10 → -5`, with two odd steps and one even step (`mirror_circuit`).  It satisfies
  the same equation.  So the equation alone proves nothing; the proof uses the sign, at
  `pos_cycle_sharp` (a positive cycle has `3 ^ a < 2 ^ (a + b)`) and in the verification.
* **The cousin.**  The map `5x + 1` has the nontrivial circuit
  `13 → 33 → 83 → 208 → 104 → 52 → 26 → 13`, three odd steps and four even ones
  (`cousin_cycles` in `Collatz/Barriers.lean`).  The proof uses the multiplier 3 through
  `RhinBound`, a statement about `log 3`, and through the verification.
* **No finite stage.**  The theorem covers circuits of every length; the lengths above 200 odd
  steps are the ones handled by `RhinBound`.
-/

namespace Collatz

open PoSW

/-- A **circuit**: a positive integer `n` whose first `a ≥ 1` steps are odd, whose next `b ≥ 1`
steps are even, and which is back at `n` after these `a + b` steps. -/
def IsCircuit (n : ℤ) (a b : ℕ) : Prop :=
  0 < n ∧ 0 < a ∧ 0 < b ∧ (∀ i, i < a → T^[i] n % 2 = 1) ∧
    (∀ i, a ≤ i → i < a + b → T^[i] n % 2 = 0) ∧ T^[a + b] n = n

/-- The trivial cycle `1 → 2 → 1` is a circuit with one odd step and one even step. -/
theorem isCircuit_one : IsCircuit 1 1 1 := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_, ?_, by decide⟩
  · intro i hi
    have hi0 : i = 0 := by omega
    subst hi0
    decide
  · intro i h1 h2
    have hi1 : i = 1 := by omega
    subst hi1
    decide

/-- **The mirror has a nontrivial circuit.**  On the negative integers, `-5 → -7 → -10 → -5`
is two odd steps, one even step and back; and it satisfies Steiner's equation
`n * (2 ^ (a + b) - 3 ^ a) = 3 ^ a - 2 ^ a` with `n = -5`, `a = 2`, `b = 1`.  Only the
condition `0 < n` of `IsCircuit` keeps it out. -/
theorem mirror_circuit :
    (-5 : ℤ) % 2 = 1 ∧ T^[1] (-5 : ℤ) % 2 = 1 ∧ T^[2] (-5 : ℤ) % 2 = 0 ∧ T^[3] (-5 : ℤ) = -5 ∧
      (-5 : ℤ) * (2 ^ (2 + 1) - 3 ^ 2) = 3 ^ 2 - 2 ^ 2 := by
  decide

/-! ### Runs of odd steps and runs of even steps -/

/-- `a` odd steps in a row multiply `n + 1` by `(3/2) ^ a`:
`2 ^ a * (T^[a] n + 1) = 3 ^ a * (n + 1)`. -/
theorem two_pow_mul_iterate_succ_of_odd_run {n : ℤ} {a : ℕ}
    (h : ∀ i, i < a → T^[i] n % 2 = 1) : 2 ^ a * (T^[a] n + 1) = 3 ^ a * (n + 1) := by
  induction a with
  | zero => simp
  | succ a ih =>
    have ih' := ih (fun i hi => h i (by omega))
    have e := T_add_one_of_odd (h a (by omega))
    rw [Function.iterate_succ_apply']
    calc 2 ^ (a + 1) * (T (T^[a] n) + 1) = 2 ^ a * (2 * (T (T^[a] n) + 1)) := by ring
      _ = 2 ^ a * (3 * (T^[a] n + 1)) := by rw [e]
      _ = 3 * (2 ^ a * (T^[a] n + 1)) := by ring
      _ = 3 * (3 ^ a * (n + 1)) := by rw [ih']
      _ = 3 ^ (a + 1) * (n + 1) := by ring

/-- `a` odd steps in a row need `2 ^ a` to divide `n + 1`. -/
theorem two_pow_dvd_succ_of_odd_run {n : ℤ} {a : ℕ} (h : ∀ i, i < a → T^[i] n % 2 = 1) :
    (2 : ℤ) ^ a ∣ n + 1 := by
  have e := two_pow_mul_iterate_succ_of_odd_run h
  have hd : (2 : ℤ) ^ a ∣ 3 ^ a * (n + 1) := ⟨T^[a] n + 1, e.symm⟩
  have h23 : IsCoprime (2 : ℤ) 3 := ⟨-1, 1, by norm_num⟩
  exact (IsCoprime.pow h23).dvd_of_dvd_mul_left hd

/-- `b` even steps in a row divide by `2 ^ b`: `2 ^ b * T^[b] x = x`. -/
theorem two_pow_mul_iterate_of_even_run {x : ℤ} {b : ℕ} (h : ∀ i, i < b → T^[i] x % 2 = 0) :
    2 ^ b * T^[b] x = x := by
  induction b with
  | zero => simp
  | succ b ih =>
    have ih' := ih (fun i hi => h i (by omega))
    have he := two_mul_T_even (h b (by omega))
    rw [Function.iterate_succ_apply']
    calc 2 ^ (b + 1) * T (T^[b] x) = 2 ^ b * (2 * T (T^[b] x)) := by ring
      _ = 2 ^ b * T^[b] x := by rw [he]
      _ = x := ih'

/-- A run of even steps has no odd step. -/
theorem odds_of_even_run {x : ℤ} {b : ℕ} (h : ∀ i, i < b → T^[i] x % 2 = 0) : odds b x = 0 := by
  induction b generalizing x with
  | zero => rfl
  | succ b ih =>
    have h0 : x % 2 = 0 := by simpa using h 0 (by omega)
    rw [odds_succ_even h0]
    apply ih
    intro i hi
    have h1 := h (i + 1) (by omega)
    rwa [Function.iterate_succ_apply] at h1

/-! ### The circuit equation -/

/-- The even run of a circuit, read from the top of the rise. -/
theorem IsCircuit.even_run {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) :
    ∀ i, i < b → T^[i] (T^[a] n) % 2 = 0 := by
  intro i hi
  rw [← Function.iterate_add_apply]
  exact h.2.2.2.2.1 (i + a) (by omega) (by omega)

/-- The top of the rise is `2 ^ b * n`. -/
theorem IsCircuit.top {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : T^[a] n = 2 ^ b * n := by
  have e2 := two_pow_mul_iterate_of_even_run h.even_run
  have e3 : T^[b] (T^[a] n) = n := by
    rw [← Function.iterate_add_apply, add_comm b a]
    exact h.2.2.2.2.2
  rw [e3] at e2
  exact e2.symm

/-- **Steiner's equation.**  A circuit with `a` odd and `b` even steps starting at `n` has
`n * (2 ^ (a + b) - 3 ^ a) = 3 ^ a - 2 ^ a`. -/
theorem IsCircuit.equation {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) :
    n * (2 ^ (a + b) - 3 ^ a) = 3 ^ a - 2 ^ a := by
  have e1 := two_pow_mul_iterate_succ_of_odd_run h.2.2.2.1
  rw [h.top] at e1
  rw [pow_add]
  linear_combination e1

/-- The odd steps of a circuit are exactly its first `a` steps. -/
theorem IsCircuit.odds_eq {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : odds (a + b) n = a := by
  rw [odds_add, odds_of_two_pow_dvd_succ (two_pow_dvd_succ_of_odd_run h.2.2.2.1),
    odds_of_even_run h.even_run, Nat.add_zero]

/-- The start of a circuit with `a` odd steps is at least `2 ^ a - 1`. -/
theorem IsCircuit.two_pow_le {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : (2 : ℤ) ^ a ≤ n + 1 :=
  Int.le_of_dvd (by have := h.1; omega) (two_pow_dvd_succ_of_odd_run h.2.2.2.1)

/-- A circuit lives in a sharp cell: `3 ^ a < 2 ^ (a + b)`. -/
theorem IsCircuit.sharp {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : (3 : ℤ) ^ a < 2 ^ (a + b) := by
  have hs := pos_cycle_sharp h.1 (by have := h.2.1; omega : 0 < a + b) h.2.2.2.2.2
  rwa [h.odds_eq] at hs

/-- A circuit has at most as many even steps as odd steps. -/
theorem IsCircuit.length_le {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : a + b ≤ 2 * a := by
  have heq := h.equation
  have hn := h.1
  have hsharp := h.sharp
  have h2pos : (0 : ℤ) < 2 ^ a := by positivity
  have h1 : (2 : ℤ) ^ (a + b) - 3 ^ a ≤ n * (2 ^ (a + b) - 3 ^ a) := by nlinarith
  have h34 : (3 : ℤ) ^ a ≤ 4 ^ a := pow_le_pow_left₀ (by norm_num) (by norm_num) a
  have h4 : (4 : ℤ) ^ a = 2 ^ (2 * a) := by rw [pow_mul]; norm_num
  have h5 : (2 : ℤ) ^ (a + b) < 2 ^ (2 * a + 1) := by
    rw [pow_succ, ← h4]
    linarith
  have h6 : a + b < 2 * a + 1 := (pow_lt_pow_iff_right₀ (by norm_num : (1 : ℤ) < 2)).mp h5
  omega

/-! ### A numerical inequality -/

/-- From `a = 200` on, `(2 a) ^ 14 < 2 ^ a`. -/
theorem two_mul_pow_fourteen_lt_two_pow {a : ℕ} (ha : 200 ≤ a) : (2 * a) ^ 14 < 2 ^ a := by
  induction a, ha using Nat.le_induction with
  | base => norm_num
  | succ a ha ih =>
    have h1 : (a + 1) * 200 ≤ 201 * a := by omega
    have h2 : ((a + 1) * 200) ^ 14 ≤ (201 * a) ^ 14 := Nat.pow_le_pow_left h1 14
    have h3 : (201 : ℕ) ^ 14 ≤ 2 * 200 ^ 14 := by norm_num
    have h4 : (a + 1) ^ 14 * 200 ^ 14 ≤ 2 * a ^ 14 * 200 ^ 14 := by
      calc (a + 1) ^ 14 * 200 ^ 14 = ((a + 1) * 200) ^ 14 := by ring
        _ ≤ (201 * a) ^ 14 := h2
        _ = 201 ^ 14 * a ^ 14 := by ring
        _ ≤ 2 * 200 ^ 14 * a ^ 14 := Nat.mul_le_mul_right _ h3
        _ = 2 * a ^ 14 * 200 ^ 14 := by ring
    have h5 : (a + 1) ^ 14 ≤ 2 * a ^ 14 := Nat.le_of_mul_le_mul_right h4 (by positivity)
    calc (2 * (a + 1)) ^ 14 = 2 ^ 14 * (a + 1) ^ 14 := by ring
      _ ≤ 2 ^ 14 * (2 * a ^ 14) := Nat.mul_le_mul_left _ h5
      _ = 2 * (2 * a) ^ 14 := by ring
      _ < 2 * 2 ^ a := Nat.mul_lt_mul_of_pos_left ih (by norm_num)
      _ = 2 ^ (a + 1) := by ring

/-! ### Steiner's theorem from Rhin's bound -/

/-- The comma of a circuit is small: `(2 ^ a - 1) * (2 ^ (a + b) - 3 ^ a) ≤ 3 ^ a - 2 ^ a`. -/
theorem IsCircuit.comma_le {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) :
    ((2 : ℝ) ^ a - 1) * (2 ^ (a + b) - 3 ^ a) ≤ 3 ^ a - 2 ^ a := by
  have heqR : (n : ℝ) * ((2 : ℝ) ^ (a + b) - 3 ^ a) = 3 ^ a - 2 ^ a := by
    exact_mod_cast h.equation
  have h2leR : (2 : ℝ) ^ a ≤ (n : ℝ) + 1 := by exact_mod_cast h.two_pow_le
  have hsharpR : (3 : ℝ) ^ a < 2 ^ (a + b) := by exact_mod_cast h.sharp
  rw [← heqR]
  exact mul_le_mul_of_nonneg_right (by linarith) (by linarith)

/-- **Steiner's theorem (1977), conditional on `RhinBound`.**  The only circuit of the Terras
map on the positive integers is `1 → 2 → 1`: a cycle that rises once and falls once starts
at `1`.

The hypothesis `RhinBound` is Rhin's lower bound for linear forms in `log 2` and `log 3`; it is
assumed here, not proved.  The proof also uses the kernel verification that a nontrivial cycle
has at least 2966 odd steps. -/
theorem steiner_of_rhin (hR : RhinBound) {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) : n = 1 := by
  by_contra hne
  have hn := h.1
  have ha := h.2.1
  have hcyc := h.2.2.2.2.2
  have hn2 : n ≠ 2 := by
    have h0 := h.2.2.2.1 0 ha
    simp only [Function.iterate_zero, id_eq] at h0
    omega
  have hbig : 2966 ≤ a := by
    have h1 := nontrivial_cycle_odds_ge_2966 hn (by omega : 0 < a + b) hcyc ⟨hne, hn2⟩
    rwa [h.odds_eq] at h1
  have hlen := h.length_le
  have hsharp : 3 ^ a < 2 ^ (a + b) := by exact_mod_cast h.sharp
  have hgap := comma_gap_of_rhin hR (by omega : 2 ≤ a + b) hsharp
  obtain ⟨k, hk⟩ : ∃ k : ℝ, k = ((a + b : ℕ) : ℝ) := ⟨_, rfl⟩
  rw [← hk] at hgap
  have hk1 : (1 : ℝ) ≤ k := by
    rw [hk]
    exact_mod_cast (by omega : 1 ≤ a + b)
  have hkpos : 0 < k := by linarith
  have hk14 : k ^ (-(14 : ℝ)) ≤ k ^ (-13.3 : ℝ) :=
    Real.rpow_le_rpow_of_exponent_le hk1 (by norm_num)
  have hk14' : k ^ (-(14 : ℝ)) = (k ^ (14 : ℕ))⁻¹ := by
    rw [Real.rpow_neg hkpos.le]
    congr 1
    exact_mod_cast Real.rpow_natCast k 14
  have h3pos : (0 : ℝ) < 3 ^ a := by positivity
  have h21 : (1 : ℝ) ≤ 2 ^ a := one_le_pow₀ (by norm_num)
  have h2pos : (0 : ℝ) < 2 ^ a := by positivity
  have hA := h.comma_le
  have hB : ((2 : ℝ) ^ a - 1) * (3 ^ a * k ^ (-13.3 : ℝ))
      ≤ ((2 : ℝ) ^ a - 1) * (2 ^ (a + b) - 3 ^ a) :=
    mul_le_mul_of_nonneg_left hgap (by linarith)
  have hC : ((2 : ℝ) ^ a - 1) * (3 ^ a * k ^ (-(14 : ℝ)))
      ≤ ((2 : ℝ) ^ a - 1) * (3 ^ a * k ^ (-13.3 : ℝ)) :=
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hk14 h3pos.le) (by linarith)
  have hE : ((2 : ℝ) ^ a - 1) * (3 ^ a * (k ^ (14 : ℕ))⁻¹) < 3 ^ a := by
    rw [← hk14']
    linarith
  have hk14pos : (0 : ℝ) < k ^ (14 : ℕ) := by positivity
  have hF : (2 : ℝ) ^ a - 1 < k ^ (14 : ℕ) := by
    have e : ((2 : ℝ) ^ a - 1) * (3 ^ a * (k ^ (14 : ℕ))⁻¹)
        = ((2 : ℝ) ^ a - 1) / k ^ (14 : ℕ) * 3 ^ a := by
      field_simp
    rw [e] at hE
    have h' : ((2 : ℝ) ^ a - 1) / k ^ (14 : ℕ) < 1 := by
      by_contra hcon
      have hcon' : 1 ≤ ((2 : ℝ) ^ a - 1) / k ^ (14 : ℕ) := not_lt.mp hcon
      have h'' := mul_le_mul_of_nonneg_right hcon' h3pos.le
      linarith
    rwa [div_lt_one hk14pos] at h'
  have hkle : k ≤ 2 * (a : ℝ) := by
    rw [hk]
    exact_mod_cast hlen
  have hG : k ^ (14 : ℕ) ≤ (2 * (a : ℝ)) ^ (14 : ℕ) := pow_le_pow_left₀ hkpos.le hkle 14
  have hH : (2 : ℝ) ^ a - 1 < (2 * (a : ℝ)) ^ (14 : ℕ) := lt_of_lt_of_le hF hG
  have hI : 2 ^ a < (2 * a) ^ 14 + 1 := by
    have hI' : (((2 : ℕ) ^ a : ℕ) : ℝ) < (((2 * a) ^ 14 + 1 : ℕ) : ℝ) := by
      push_cast
      linarith
    exact_mod_cast hI'
  have hJ := two_mul_pow_fourteen_lt_two_pow (by omega : 200 ≤ a)
  exact absurd hJ (not_lt.mpr (Nat.lt_succ_iff.mp hI))

/-- Under `RhinBound` a circuit is the trivial one in every respect: it starts at `1`, has one
odd step and one even step. -/
theorem circuit_unique_of_rhin (hR : RhinBound) {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) :
    n = 1 ∧ a = 1 ∧ b = 1 := by
  have hn := steiner_of_rhin hR h
  subst hn
  have heq := h.equation
  have ha := h.2.1
  have hb := h.2.2.1
  have hsharp := h.sharp
  -- `2 ^ (a + b) = 2 * 3 ^ a - 2 ^ a`, so `2 ^ a` divides `2 * 3 ^ a`, which forces `a = 1`.
  have e : (2 : ℤ) ^ (a + b) + 2 ^ a = 2 * 3 ^ a := by linarith
  have ha1 : a = 1 := by
    by_contra hne
    obtain ⟨c, rfl⟩ : ∃ c, a = c + 2 := ⟨a - 2, by omega⟩
    have hodd : ((3 : ℤ) ^ (c + 2)) % 2 = 1 :=
      Int.odd_iff.mp (Odd.pow (⟨1, by norm_num⟩ : Odd (3 : ℤ)))
    have e' : (2 : ℤ) * 3 ^ (c + 2) = 4 * (2 ^ (c + b) + 2 ^ c) := by
      rw [← e]
      ring
    have key : ∀ X Y : ℤ, X % 2 = 1 → 2 * X = 4 * Y → False := by
      intro X Y h1 h2
      omega
    exact key _ _ hodd e'
  subst ha1
  refine ⟨rfl, rfl, ?_⟩
  -- `1 * (2 ^ (1 + b) - 3) = 3 - 2`, so `2 ^ (1 + b) = 4`.
  have e4 : (2 : ℤ) ^ (1 + b) = 2 ^ 2 := by
    have : (2 : ℤ) ^ (1 + b) = 4 := by linarith
    rw [this]
    norm_num
  have hb2 : 1 + b = 2 := Int.pow_right_injective (by norm_num) e4
  omega

/-! ### The same argument from abc -/

/-- **A circuit whose comma obeys one abc-type inequality is short** (unconditional; the
inequality is a hypothesis about this one circuit).  If the comma `D = 2 ^ (a + b) - 3 ^ a` of
a circuit satisfies `2 ^ (a + b) ≤ K * (6 D) ^ 2`, then `4 ^ a < 144 * K * 3 ^ a`. -/
theorem circuit_bound_of_gap {K : ℝ} (hK : 0 < K) {n : ℤ} {a b : ℕ} (h : IsCircuit n a b)
    (hgap : (2 : ℝ) ^ (a + b) ≤ K * (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ)) :
    (4 : ℝ) ^ a < 144 * K * 3 ^ a := by
  have ha := h.2.1
  have hsharpR : (3 : ℝ) ^ a < 2 ^ (a + b) := by exact_mod_cast h.sharp
  obtain ⟨D, hD⟩ : ∃ D : ℝ, D = (2 : ℝ) ^ (a + b) - 3 ^ a := ⟨_, rfl⟩
  rw [← hD] at hgap
  have hDpos : 0 < D := by rw [hD]; linarith
  have hA := h.comma_le
  rw [← hD] at hA
  have h3pos : (0 : ℝ) < 3 ^ a := by positivity
  have h2pos : (0 : ℝ) < 2 ^ a := by positivity
  have h22 : (2 : ℝ) ≤ 2 ^ a := by
    calc (2 : ℝ) = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ a := pow_le_pow_right₀ (by norm_num) ha
  have hx : (2 : ℝ) ^ a * D < 2 * 3 ^ a := by nlinarith
  have hx0 : 0 < (2 : ℝ) ^ a * D := by positivity
  have hx2 : ((2 : ℝ) ^ a * D) ^ 2 < (2 * 3 ^ a) ^ 2 :=
    pow_lt_pow_left₀ hx hx0.le (by norm_num)
  have h4 : (4 : ℝ) ^ a = (2 ^ a) ^ 2 := by
    rw [← pow_mul, mul_comm, pow_mul]
    norm_num
  have h4pos : (0 : ℝ) < 4 ^ a := by positivity
  have key : (4 : ℝ) ^ a * 3 ^ a < 144 * K * 3 ^ a * 3 ^ a := by
    calc (4 : ℝ) ^ a * 3 ^ a < 4 ^ a * 2 ^ (a + b) := mul_lt_mul_of_pos_left hsharpR h4pos
      _ ≤ 4 ^ a * (K * (6 * D) ^ 2) := mul_le_mul_of_nonneg_left hgap h4pos.le
      _ = 36 * K * ((2 ^ a * D) ^ 2) := by rw [h4]; ring
      _ < 36 * K * (2 * 3 ^ a) ^ 2 := mul_lt_mul_of_pos_left hx2 (by positivity)
      _ = 144 * K * 3 ^ a * 3 ^ a := by ring
  exact lt_of_mul_lt_mul_right key h3pos.le

/-- A nontrivial circuit has at least 2966 odd steps (kernel verification; unconditional). -/
theorem IsCircuit.odd_steps_ge {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) (hne : n ≠ 1) :
    2966 ≤ a := by
  have hn := h.1
  have ha := h.2.1
  have hn2 : n ≠ 2 := by
    have h0 := h.2.2.2.1 0 ha
    simp only [Function.iterate_zero, id_eq] at h0
    omega
  have h1 := nontrivial_cycle_odds_ge_2966 hn (by omega : 0 < a + b) h.2.2.2.2.2 ⟨hne, hn2⟩
  rwa [h.odds_eq] at h1

/-- **No nontrivial circuit obeys an abc-type inequality with a moderate constant.**  If the
comma of a circuit satisfies `2 ^ (a + b) ≤ K * (6 D) ^ 2` with `144 * K * 3 ^ 2966 ≤ 4 ^ 2966`,
the circuit is `1 → 2 → 1`. -/
theorem circuit_trivial_of_gap {K : ℝ} (hK : 0 < K) (hK' : 144 * K * 3 ^ 2966 ≤ (4 : ℝ) ^ 2966)
    {n : ℤ} {a b : ℕ} (h : IsCircuit n a b)
    (hgap : (2 : ℝ) ^ (a + b) ≤ K * (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ)) : n = 1 := by
  by_contra hne
  have hbig := h.odd_steps_ge hne
  have hbound := circuit_bound_of_gap hK h hgap
  obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le hbig
  rw [hd, pow_add, pow_add] at hbound
  have h3d : (0 : ℝ) < 3 ^ d := by positivity
  have h34 : (3 : ℝ) ^ d ≤ 4 ^ d := pow_le_pow_left₀ (by norm_num) (by norm_num) d
  have h4pos : (0 : ℝ) < 4 ^ 2966 := pow_pos (by norm_num) _
  have h1 : 144 * K * (3 ^ 2966 * 3 ^ d) ≤ (4 : ℝ) ^ 2966 * 3 ^ d := by
    calc 144 * K * (3 ^ 2966 * 3 ^ d) = 144 * K * 3 ^ 2966 * 3 ^ d :=
          (mul_assoc (144 * K) (3 ^ 2966) (3 ^ d)).symm
      _ ≤ (4 : ℝ) ^ 2966 * 3 ^ d := mul_le_mul_of_nonneg_right hK' h3d.le
  have h2 : (4 : ℝ) ^ 2966 * 3 ^ d ≤ 4 ^ 2966 * 4 ^ d := mul_le_mul_of_nonneg_left h34 h4pos.le
  exact absurd (lt_of_lt_of_le hbound (h1.trans h2)) (lt_irrefl _)

/-- **Circuits under abc with exponent 2** (conditional on `Abc.NaturalInequalityAt 1 K`, that
is, on `c ≤ K * rad(abc) ^ 2` for all coprime `a + b = c`).  A circuit with `a` odd steps has
`4 ^ a < 144 * K * 3 ^ a`, so `a < log(144 K) / log(4/3)`.

Compare `steiner_of_rhin`: Rhin's bound excludes every nontrivial circuit; abc excludes those
beyond a length set by its constant. -/
theorem circuit_bound_of_abc {K : ℝ} (habc : Abc.NaturalInequalityAt 1 K) {n : ℤ} {a b : ℕ}
    (h : IsCircuit n a b) : (4 : ℝ) ^ a < 144 * K * 3 ^ a := by
  have hsharp : 3 ^ a < 2 ^ (a + b) := by exact_mod_cast h.sharp
  have hgap := comma_gap_sharp (by norm_num : (0 : ℝ) ≤ 1) habc hsharp
  have e2 : (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ ((1 : ℝ) + 1)
      = (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ) := by
    rw [show (1 : ℝ) + 1 = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [e2] at hgap
  exact circuit_bound_of_gap habc.pos h hgap

/-- **Steiner's theorem from abc with a moderate constant** (conditional).  If
`c ≤ K * rad(abc) ^ 2` holds for all coprime `a + b = c` with a constant `K` such that
`144 * K * 3 ^ 2966 ≤ 4 ^ 2966` (any `K` up to about `10 ^ 368`), then the only circuit is
`1 → 2 → 1`.  The folklore form `c < rad(abc) ^ 2` is the case `K = 1`. -/
theorem steiner_of_abc {K : ℝ} (habc : Abc.NaturalInequalityAt 1 K)
    (hK : 144 * K * 3 ^ 2966 ≤ (4 : ℝ) ^ 2966) {n : ℤ} {a b : ℕ} (h : IsCircuit n a b) :
    n = 1 := by
  have hsharp : 3 ^ a < 2 ^ (a + b) := by exact_mod_cast h.sharp
  have hgap := comma_gap_sharp (by norm_num : (0 : ℝ) ≤ 1) habc hsharp
  have e2 : (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ ((1 : ℝ) + 1)
      = (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ) := by
    rw [show (1 : ℝ) + 1 = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [e2] at hgap
  exact circuit_trivial_of_gap habc.pos hK h hgap

end Collatz
