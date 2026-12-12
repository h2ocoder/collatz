import Collatz.Temperament

/-!
# What an effective abc inequality would say about the comma, and about cycles

Everything in this file that mentions abc is **conditional**.  The abc inequality appears only
as an explicit hypothesis of theorems.  It is not an axiom here, it is not proved here, and
nothing in this file depends on it being true.

## The hypothesis

In December 2026 Levent Alpöge released a set of Lean *statements* (the `statements_only`
release; every file ends in `sorry`, there are no proofs).  One of them,
`AbcInequalityRationals.lean`, states an effective abc inequality over `ℕ`:

  for every `n : ℕ` and all coprime positive `a, b` with `a + b = c`,
  `c ≤ K_n * rad (a b c) ^ (1 + 1 / (n + 1))`,   with `K_n = 2 ^ 2 ^ 2 ^ (12 n + 90)`.

The four definitions of that file are transcribed verbatim into the namespace `Collatz.Abc`
below (`naturalRadical`, `NaturalInequalityAt`, `tower`, `AbcInequality`), so that
`Collatz.Abc.AbcInequality` is definitionally the released proposition.  As far as this
repository is concerned it is an unproved claim.

## What is proved here (all conditional on the hypothesis, except where marked)

Write `rad` for `Abc.naturalRadical`, and assume `Abc.NaturalInequalityAt ε K` with `ε ≥ 0`.

* `Abc.naturalRadical_three_pow_mul_two_pow_le` (unconditional) —
  `rad (3 ^ s * d * 2 ^ k) ≤ 6 * d` for `d > 0`.
* `comma_gap_sharp` — if `3 ^ s < 2 ^ k` then `2 ^ k ≤ K * (6 * (2 ^ k - 3 ^ s)) ^ (1 + ε)`.
  Apply the hypothesis to `3 ^ s + (2 ^ k - 3 ^ s) = 2 ^ k`.
* `comma_gap_flat` — if `2 ^ k < 3 ^ s` then `3 ^ s ≤ K * (6 * (3 ^ s - 2 ^ k)) ^ (1 + ε)`.
* `comma_gap` — both sides at once, for `k > 0`:
  `max (2 ^ k) (3 ^ s) ≤ K * (6 * |2 ^ k - 3 ^ s|) ^ (1 + ε)`.
* `comma_gap_sharp_root`, `comma_gap_flat_root` — the same solved for the gap:
  `(2 ^ k / K) ^ (1 / (1 + ε)) ≤ 6 * (2 ^ k - 3 ^ s)`.
* `comma_gap_sharp_of_abcInequality`, `comma_gap_flat_of_abcInequality` — the two inequalities
  with the constants of the released statement.
* `cycle_comma_gap_le` (unconditional) — a positive cycle of the Terras map with `k` steps,
  `s` odd steps and all elements `≥ m` has `3 m (2 ^ k - 3 ^ s) ≤ s * 2 ^ k`.  This is the
  cycle inequality of `Collatz/Temperament.lean` (Crandall 1978, Eliahou 1993) with
  Bernoulli's inequality applied to it.  Since `2 ^ k - 3 ^ s ≥ 1` it gives at once the weak
  unconditional bound `3 m ≤ s * 2 ^ k` (`cycle_min_le_unconditional`).
* `cycle_abc`, `cycle_abc_gap` — the lower bound for the gap (abc) against the upper bound
  (the cycle): `2 ^ k ≤ K * (2 * s * 2 ^ k / m) ^ (1 + ε)`.
* `cycle_abc_min_rpow`, `cycle_abc_min`, `cycle_abc_min_length` — the same solved for the
  minimum: `m ^ (1 + ε) ≤ K * (2 s) ^ (1 + ε) * (2 ^ k) ^ ε`, that is
  `m ≤ 2 * s * K ^ (1 / (1 + ε)) * 2 ^ (ε / (1 + ε) * k)`, and `s ≤ k`.
* `cycle_min_of_abcInequality` — that bound with the constants of the released statement.
* `irrational_logb_two_three` (unconditional) — `log₂ 3` is irrational.

None of these is new mathematics.  The comma-gap theorems are the textbook application of abc to
a sum of two `{2, 3}`-smooth numbers.  The cycle theorems are the usual argument that plays an
upper bound for the comma of a cycle against a lower bound for `2 ^ k - 3 ^ s` (compare Steiner
1977, Simons–de Weger 2005), with the abc hypothesis put where those authors use Baker-type
estimates.

## Caveats

* **Baker-type bounds are already stronger, and they are theorems.**  For powers of 2 against
  powers of 3, unconditional lower bounds for linear forms in logarithms give much more than abc
  does: Rhin (1987) gives `|2 ^ k - 3 ^ s| > 2 ^ k * k ^ (-13.3)` for large `k` (up to a constant
  factor; quoted here, not formalized; `Collatz/Rhin.lean` takes a bound of this type as the
  hypothesis `RhinBound` and derives `comma_gap_of_rhin` from it).  That loses only a power of
  `k`, where abc with exponent `1 + ε` loses the factor `2 ^ (ε k / (1 + ε))`.  The published
  bounds on Collatz cycles use
  estimates of that kind, not abc.  Baker's theorem is not in Mathlib, and that is the only
  reason the conditional route is the one written down here.
* **Nothing numerical follows.**  The constant of the released statement is a tower of
  exponentials (`2 ^ 2 ^ 2 ^ (12 n + 90)`), so `cycle_min_of_abcInequality` says nothing about
  any cycle length that could ever be computed with.
* **None of this rules out cycles.**  The theorems bound the smallest element of a hypothetical
  cycle from above in terms of its length.  A cycle of length `k` whose smallest element is
  below that bound is consistent with every statement in this file.  To exclude cycles one also
  needs a lower bound for the smallest element (from computation) and a far better gap estimate
  than abc provides.
-/

namespace Collatz

open PoSW

/-! ### The hypothesis, transcribed

Source: Levent Alpöge, `statements_only` release, December 2026, file
`AbcInequalityRationals.lean`, namespace `AbcInequalityRationals.AbcStatement`.  The bodies of
the four definitions below are copied without change.  They are used in this file only as
hypotheses. -/

namespace Abc

/-- The radical of a natural number: the product of its distinct prime factors
(`naturalRadical 0 = 1`).  Transcribed verbatim from Alpöge's `AbcInequalityRationals.lean`. -/
def naturalRadical (m : ℕ) : ℕ := ∏ p ∈ m.primeFactors, p

set_option linter.style.longLine false in -- the line is kept exactly as in the source
/-- The abc inequality over `ℕ` with exponent `1 + ε` and constant `K`: for coprime positive
`a, b` with `a + b = c`, `c ≤ K * rad (a b c) ^ (1 + ε)`.  Transcribed verbatim from Alpöge's
`AbcInequalityRationals.lean`.  **A hypothesis in this file, not a theorem.** -/
def NaturalInequalityAt (ε K : ℝ) : Prop :=
  ∀ a b c : ℕ, 0 < a → 0 < b → a.Coprime b → a + b = c → (c : ℝ) ≤ K * (naturalRadical (a * b * c) : ℝ) ^ (1 + ε)

/-- `tower h x` is `x` under `h` exponentials to base 2.  Transcribed verbatim from Alpöge's
`AbcInequalityRationals.lean`. -/
def tower : ℕ → ℕ → ℕ
  | 0, x => x
  | h + 1, x => 2 ^ tower h x

/-- The effective abc inequality of Alpöge's `statements_only` release (December 2026,
`AbcInequalityRationals.lean`): for every `n`, abc holds with exponent `1 + 1 / (n + 1)` and
constant `2 ^ 2 ^ 2 ^ (12 n + 90)`.  Transcribed verbatim.  The release contains the statement
only, with `sorry` in place of a proof.  **A hypothesis in this file, not a theorem.** -/
def AbcInequality : Prop := ∀ n : ℕ, NaturalInequalityAt (1 / (n + 1)) (tower 3 (12 * n + 90) : ℕ)

/-- The constant of the released statement written out: three exponentials. -/
theorem tower_three (x : ℕ) : tower 3 x = 2 ^ 2 ^ 2 ^ x := rfl

/-! ### The radical of a number built from powers of 2 and 3 -/

/-- The radical of a positive number is at most the number.  (Elementary.) -/
theorem naturalRadical_le {m : ℕ} (hm : 0 < m) : naturalRadical m ≤ m :=
  Nat.le_of_dvd hm (Nat.prod_primeFactors_dvd m)

/-- If every prime factor of `m` is a prime factor of `n > 0` then the radical of `m` is at most
`n`.  (Elementary.) -/
theorem naturalRadical_le_of_primeFactors_subset {m n : ℕ} (hn : 0 < n)
    (h : m.primeFactors ⊆ n.primeFactors) : naturalRadical m ≤ n :=
  (Finset.prod_le_prod_of_subset_of_one_le h
    (fun _ hp _ => (Nat.prime_of_mem_primeFactors hp).one_le)).trans (naturalRadical_le hn)

/-- **Radical bound.**  For `d > 0`, the radical of `3 ^ s * d * 2 ^ k` is at most `6 * d`: its
prime factors are among `2`, `3` and the prime factors of `d`.  Holds for all `k, s`, including
`0`.  (Elementary.) -/
theorem naturalRadical_three_pow_mul_two_pow_le {d : ℕ} (hd : 0 < d) (k s : ℕ) :
    naturalRadical (3 ^ s * d * 2 ^ k) ≤ 6 * d := by
  refine naturalRadical_le_of_primeFactors_subset (by omega) fun p hp => ?_
  obtain ⟨hp, hdvd, -⟩ := Nat.mem_primeFactors.mp hp
  refine Nat.mem_primeFactors.mpr ⟨hp, ?_, by omega⟩
  rcases hp.dvd_mul.mp hdvd with h | h
  · rcases hp.dvd_mul.mp h with h | h
    · exact Dvd.dvd.mul_right ((hp.dvd_of_dvd_pow h).trans (by decide)) d
    · exact Dvd.dvd.mul_left h 6
  · exact Dvd.dvd.mul_right ((hp.dvd_of_dvd_pow h).trans (by decide)) d

/-- The radical bound with the factors in the other order: for `d > 0`, the radical of
`2 ^ k * d * 3 ^ s` is at most `6 * d`.  (Elementary.) -/
theorem naturalRadical_two_pow_mul_three_pow_le {d : ℕ} (hd : 0 < d) (k s : ℕ) :
    naturalRadical (2 ^ k * d * 3 ^ s) ≤ 6 * d := by
  have e : 2 ^ k * d * 3 ^ s = 3 ^ s * d * 2 ^ k := by ring
  rw [e]
  exact naturalRadical_three_pow_mul_two_pow_le hd k s

/-- The constant in an abc inequality is positive: apply it to `1 + 1 = 2`.  (Elementary.) -/
theorem NaturalInequalityAt.pos {ε K : ℝ} (h : NaturalInequalityAt ε K) : 0 < K := by
  have h1 := h 1 1 2 one_pos one_pos (Nat.coprime_one_left 1) rfl
  by_contra hK
  have hr : (0 : ℝ) ≤ (naturalRadical (1 * 1 * 2) : ℝ) ^ (1 + ε) :=
    Real.rpow_nonneg (Nat.cast_nonneg _) _
  have h2 : K * (naturalRadical (1 * 1 * 2) : ℝ) ^ (1 + ε) ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (not_lt.mp hK) hr
  have h3 : (0 : ℝ) < ((2 : ℕ) : ℝ) := by norm_num
  linarith

/-! ### Two small general lemmas -/

/-- Solving `x ≤ K * y ^ (1 + ε)` for `y`: `(x / K) ^ (1 / (1 + ε)) ≤ y`.  (Bookkeeping with
real powers.) -/
theorem div_rpow_inv_le_of_le_mul_rpow {ε K x y : ℝ} (hε : 0 ≤ ε) (hK : 0 < K) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (h : x ≤ K * y ^ (1 + ε)) : (x / K) ^ (1 + ε)⁻¹ ≤ y := by
  have h2 : x / K ≤ y ^ (1 + ε) := by
    rw [div_le_iff₀ hK]; linarith
  have h3 := Real.rpow_le_rpow (div_nonneg hx hK.le) h2 (by positivity : (0 : ℝ) ≤ (1 + ε)⁻¹)
  rwa [Real.rpow_rpow_inv hy (by linarith)] at h3

/-- Bernoulli's inequality in the form used below: for an integer `b ≥ 0`,
`(b + 1) ^ s * b ≤ b ^ (s + 1) + s * (b + 1) ^ s`, i.e. `(1 + 1/b) ^ s * (1 - s/b) ≤ 1`.
(Elementary.) -/
theorem succ_pow_mul_le {b : ℤ} (hb : 0 ≤ b) (s : ℕ) :
    (b + 1) ^ s * b ≤ b ^ (s + 1) + s * (b + 1) ^ s := by
  induction s with
  | zero => simp
  | succ s ih =>
    have h1 : b ^ (s + 1) ≤ (b + 1) ^ (s + 1) := pow_le_pow_left₀ hb (by linarith) _
    have h2 := mul_le_mul_of_nonneg_left ih (by linarith : (0 : ℤ) ≤ b + 1)
    push_cast
    calc (b + 1) ^ (s + 1) * b = (b + 1) * ((b + 1) ^ s * b) := by ring
      _ ≤ (b + 1) * (b ^ (s + 1) + s * (b + 1) ^ s) := h2
      _ = b ^ (s + 1 + 1) + b ^ (s + 1) + s * (b + 1) ^ (s + 1) := by ring
      _ ≤ b ^ (s + 1 + 1) + (s + 1) * (b + 1) ^ (s + 1) := by linarith

end Abc

/-! ### The comma gap under abc -/

/-- **The comma gap under abc, sharp side** (conditional on the abc hypothesis; this is the
textbook application of abc to `3 ^ s + (2 ^ k - 3 ^ s) = 2 ^ k`, not a new result).

If abc holds with exponent `1 + ε` and constant `K`, then every sharp cell `3 ^ s < 2 ^ k` has
`2 ^ k ≤ K * (6 * (2 ^ k - 3 ^ s)) ^ (1 + ε)`.  In words: the gap `2 ^ k - 3 ^ s` is at least
`(2 ^ k / K) ^ (1 / (1 + ε)) / 6` (`comma_gap_sharp_root`).  No assumption on `k` or `s` is
needed, and `K > 0` follows from the hypothesis. -/
theorem comma_gap_sharp {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {k s : ℕ}
    (h : 3 ^ s < 2 ^ k) :
    (2 : ℝ) ^ k ≤ K * (6 * ((2 : ℝ) ^ k - 3 ^ s)) ^ (1 + ε) := by
  have hb : 0 < 2 ^ k - 3 ^ s := Nat.sub_pos_of_lt h
  have hcop : Nat.Coprime (3 ^ s) (2 ^ k - 3 ^ s) :=
    (Nat.coprime_sub_self_right h.le).mpr (Nat.Coprime.pow s k (by norm_num))
  have h1 := habc (3 ^ s) (2 ^ k - 3 ^ s) (2 ^ k) (by positivity) hb hcop
    (Nat.add_sub_cancel' h.le)
  have hrad : (Abc.naturalRadical (3 ^ s * (2 ^ k - 3 ^ s) * 2 ^ k) : ℝ)
      ≤ 6 * ((2 : ℝ) ^ k - 3 ^ s) := by
    calc (Abc.naturalRadical (3 ^ s * (2 ^ k - 3 ^ s) * 2 ^ k) : ℝ)
        ≤ ((6 * (2 ^ k - 3 ^ s) : ℕ) : ℝ) :=
          Nat.cast_le.mpr (Abc.naturalRadical_three_pow_mul_two_pow_le hb k s)
      _ = 6 * ((2 : ℝ) ^ k - 3 ^ s) := by push_cast [Nat.cast_sub h.le]; rfl
  have h2 : ((2 ^ k : ℕ) : ℝ) = 2 ^ k := by push_cast; rfl
  rw [h2] at h1
  exact h1.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (Nat.cast_nonneg _) hrad (by linarith)) habc.pos.le)

/-- **The comma gap under abc, flat side** (conditional on the abc hypothesis; the textbook
application of abc to `2 ^ k + (3 ^ s - 2 ^ k) = 3 ^ s`, not a new result).

If abc holds with exponent `1 + ε` and constant `K`, then every flat cell `2 ^ k < 3 ^ s` has
`3 ^ s ≤ K * (6 * (3 ^ s - 2 ^ k)) ^ (1 + ε)`.  No assumption on `k` or `s` is needed. -/
theorem comma_gap_flat {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {k s : ℕ}
    (h : 2 ^ k < 3 ^ s) :
    (3 : ℝ) ^ s ≤ K * (6 * ((3 : ℝ) ^ s - 2 ^ k)) ^ (1 + ε) := by
  have hb : 0 < 3 ^ s - 2 ^ k := Nat.sub_pos_of_lt h
  have hcop : Nat.Coprime (2 ^ k) (3 ^ s - 2 ^ k) :=
    (Nat.coprime_sub_self_right h.le).mpr (Nat.Coprime.pow k s (by norm_num))
  have h1 := habc (2 ^ k) (3 ^ s - 2 ^ k) (3 ^ s) (by positivity) hb hcop
    (Nat.add_sub_cancel' h.le)
  have hrad : (Abc.naturalRadical (2 ^ k * (3 ^ s - 2 ^ k) * 3 ^ s) : ℝ)
      ≤ 6 * ((3 : ℝ) ^ s - 2 ^ k) := by
    calc (Abc.naturalRadical (2 ^ k * (3 ^ s - 2 ^ k) * 3 ^ s) : ℝ)
        ≤ ((6 * (3 ^ s - 2 ^ k) : ℕ) : ℝ) :=
          Nat.cast_le.mpr (Abc.naturalRadical_two_pow_mul_three_pow_le hb k s)
      _ = 6 * ((3 : ℝ) ^ s - 2 ^ k) := by push_cast [Nat.cast_sub h.le]; rfl
  have h2 : ((3 ^ s : ℕ) : ℝ) = 3 ^ s := by push_cast; rfl
  rw [h2] at h1
  exact h1.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (Nat.cast_nonneg _) hrad (by linarith)) habc.pos.le)

/-- The sharp comma gap under abc, solved for the gap (conditional on the abc hypothesis):
`(2 ^ k / K) ^ (1 / (1 + ε)) ≤ 6 * (2 ^ k - 3 ^ s)`. -/
theorem comma_gap_sharp_root {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K)
    {k s : ℕ} (h : 3 ^ s < 2 ^ k) :
    ((2 : ℝ) ^ k / K) ^ (1 + ε)⁻¹ ≤ 6 * ((2 : ℝ) ^ k - 3 ^ s) := by
  have hR : (3 : ℝ) ^ s < 2 ^ k := by exact_mod_cast h
  exact Abc.div_rpow_inv_le_of_le_mul_rpow hε habc.pos (by positivity) (by linarith)
    (comma_gap_sharp hε habc h)

/-- The flat comma gap under abc, solved for the gap (conditional on the abc hypothesis):
`(3 ^ s / K) ^ (1 / (1 + ε)) ≤ 6 * (3 ^ s - 2 ^ k)`. -/
theorem comma_gap_flat_root {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K)
    {k s : ℕ} (h : 2 ^ k < 3 ^ s) :
    ((3 : ℝ) ^ s / K) ^ (1 + ε)⁻¹ ≤ 6 * ((3 : ℝ) ^ s - 2 ^ k) := by
  have hR : (2 : ℝ) ^ k < 3 ^ s := by exact_mod_cast h
  exact Abc.div_rpow_inv_le_of_le_mul_rpow hε habc.pos (by positivity) (by linarith)
    (comma_gap_flat hε habc h)

/-- **The comma gap under abc, both sides at once** (conditional on the abc hypothesis).  For
`k > 0` the numbers `2 ^ k` and `3 ^ s` differ (`two_pow_ne_three_pow_nat`), and whichever side
the cell is on, `max (2 ^ k) (3 ^ s) ≤ K * (6 * |2 ^ k - 3 ^ s|) ^ (1 + ε)`. -/
theorem comma_gap {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {k : ℕ}
    (hk : 0 < k) (s : ℕ) :
    max ((2 : ℝ) ^ k) (3 ^ s) ≤ K * (6 * |(2 : ℝ) ^ k - 3 ^ s|) ^ (1 + ε) := by
  rcases Nat.lt_or_gt_of_ne (two_pow_ne_three_pow_nat hk s) with h | h
  · have hR : (2 : ℝ) ^ k < 3 ^ s := by exact_mod_cast h
    rw [max_eq_right hR.le, abs_of_neg (by linarith), neg_sub]
    exact comma_gap_flat hε habc h
  · have hR : (3 : ℝ) ^ s < 2 ^ k := by exact_mod_cast h
    rw [max_eq_left hR.le, abs_of_pos (by linarith)]
    exact comma_gap_sharp hε habc h

/-- The sharp comma gap with the constants of the released statement (conditional on
`Abc.AbcInequality`): for every `n` and every sharp cell,
`2 ^ k ≤ 2 ^ 2 ^ 2 ^ (12 n + 90) * (6 * (2 ^ k - 3 ^ s)) ^ (1 + 1 / (n + 1))`. -/
theorem comma_gap_sharp_of_abcInequality (habc : Abc.AbcInequality) (n : ℕ) {k s : ℕ}
    (h : 3 ^ s < 2 ^ k) :
    (2 : ℝ) ^ k ≤ (Abc.tower 3 (12 * n + 90) : ℝ) *
      (6 * ((2 : ℝ) ^ k - 3 ^ s)) ^ (1 + 1 / ((n : ℝ) + 1)) :=
  comma_gap_sharp (by positivity) (habc n) h

/-- The flat comma gap with the constants of the released statement (conditional on
`Abc.AbcInequality`). -/
theorem comma_gap_flat_of_abcInequality (habc : Abc.AbcInequality) (n : ℕ) {k s : ℕ}
    (h : 2 ^ k < 3 ^ s) :
    (3 : ℝ) ^ s ≤ (Abc.tower 3 (12 * n + 90) : ℝ) *
      (6 * ((3 : ℝ) ^ s - 2 ^ k)) ^ (1 + 1 / ((n : ℝ) + 1)) :=
  comma_gap_flat (by positivity) (habc n) h

/-! ### Cycles: the comma gap from above (unconditional) -/

/-- **The comma gap of a cycle is small** (unconditional; the cycle inequality of Crandall 1978
and Eliahou 1993 combined with Bernoulli's inequality).  A positive cycle of the Terras map with
`k` steps, `s = odds k n` odd steps and all elements at least `m > 0` satisfies
`3 m (2 ^ k - 3 ^ s) ≤ s * 2 ^ k`, i.e. `1 - 3 ^ s / 2 ^ k ≤ s / (3 m)`. -/
theorem cycle_comma_gap_le {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k)
    (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    3 * m * (2 ^ k - 3 ^ odds k n) ≤ odds k n * 2 ^ k := by
  obtain ⟨-, hc⟩ := cycle_inequality hm hk hmin h
  generalize odds k n = s at hc ⊢
  have hb := Abc.succ_pow_mul_le (b := 3 * m) (by linarith) s
  have hms : (0 : ℤ) < m ^ s := pow_pos hm s
  have e : (3 * m) ^ (s + 1) = 3 * m * 3 ^ s * m ^ s := by ring
  have key : (3 * m * (2 ^ k - 3 ^ s) - s * 2 ^ k) * m ^ s ≤ 0 := by
    rcases le_or_gt (s : ℤ) (3 * m) with hs | hs
    · have h1 := mul_le_mul_of_nonneg_right hc (by linarith : (0 : ℤ) ≤ 3 * m - s)
      linarith
    · have h1 : (2 : ℤ) ^ k * m ^ s * (3 * m - s) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (by positivity) (by linarith)
      have h2 : (0 : ℤ) ≤ 3 * m * 3 ^ s * m ^ s := by positivity
      linarith
  have := nonpos_of_mul_nonpos_left key hms
  linarith

/-- The weak unconditional bound that follows from `cycle_comma_gap_le` and `2 ^ k - 3 ^ s ≥ 1`:
the smallest element `m` of a positive cycle with `k` steps and `s` odd steps has
`3 m ≤ s * 2 ^ k`.  (Elementary; stated for comparison with the conditional bound
`cycle_abc_min`.) -/
theorem cycle_min_le_unconditional {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k)
    (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    3 * m ≤ odds k n * 2 ^ k := by
  have hs := (cycle_inequality hm hk hmin h).1
  have hg := cycle_comma_gap_le hm hk hmin h
  have h1 : 3 * m * 1 ≤ 3 * m * (2 ^ k - 3 ^ odds k n) :=
    mul_le_mul_of_nonneg_left (by linarith) (by linarith)
  linarith

/-! ### Cycles under abc -/

/-- **A cycle under abc, first form** (conditional on the abc hypothesis).  Assume abc with
exponent `1 + ε` and constant `K`.  A positive cycle of the Terras map with `k` steps,
`s = odds k n` odd steps and all elements at least `m > 0` satisfies
`2 ^ k ≤ K * (6 * ((3 m + 1) ^ s - (3 m) ^ s) / m ^ s) ^ (1 + ε)`.

The cycle inequality bounds the gap `2 ^ k - 3 ^ s` from above by `((3m+1)^s - (3m)^s) / m^s`,
and abc bounds it from below (`comma_gap_sharp`). -/
theorem cycle_abc {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {n m : ℤ} {k : ℕ}
    (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (2 : ℝ) ^ k ≤
      K * (6 * ((3 * m + 1 : ℝ) ^ odds k n - (3 * m) ^ odds k n) / m ^ odds k n) ^ (1 + ε) := by
  obtain ⟨hs, hc⟩ := cycle_inequality hm hk hmin h
  have hsN : 3 ^ odds k n < 2 ^ k := by exact_mod_cast hs
  have h1 := comma_gap_sharp hε habc hsN
  have hsR : (3 : ℝ) ^ odds k n < 2 ^ k := by exact_mod_cast hs
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hcR : (2 : ℝ) ^ k * (m : ℝ) ^ odds k n ≤ (3 * m + 1) ^ odds k n := by exact_mod_cast hc
  have hms : (0 : ℝ) < (m : ℝ) ^ odds k n := pow_pos hmR _
  have hgap : 6 * ((2 : ℝ) ^ k - 3 ^ odds k n) ≤
      6 * ((3 * m + 1 : ℝ) ^ odds k n - (3 * m) ^ odds k n) / m ^ odds k n := by
    rw [le_div_iff₀ hms, mul_pow]
    linarith
  exact h1.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (by linarith) hgap (by linarith)) habc.pos.le)

/-- **A cycle under abc, second form** (conditional on the abc hypothesis).  With the gap bound
`cycle_comma_gap_le` in place of the raw cycle inequality:
`2 ^ k ≤ K * (2 * s * 2 ^ k / m) ^ (1 + ε)`. -/
theorem cycle_abc_gap {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {n m : ℤ}
    {k : ℕ} (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (2 : ℝ) ^ k ≤ K * (2 * odds k n * 2 ^ k / m) ^ (1 + ε) := by
  have hs := (cycle_inequality hm hk hmin h).1
  have hg := cycle_comma_gap_le hm hk hmin h
  have hsN : 3 ^ odds k n < 2 ^ k := by exact_mod_cast hs
  have h1 := comma_gap_sharp hε habc hsN
  have hsR : (3 : ℝ) ^ odds k n < 2 ^ k := by exact_mod_cast hs
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hgR : 3 * (m : ℝ) * (2 ^ k - 3 ^ odds k n) ≤ odds k n * 2 ^ k := by exact_mod_cast hg
  have hgap : 6 * ((2 : ℝ) ^ k - 3 ^ odds k n) ≤ 2 * odds k n * 2 ^ k / m := by
    rw [le_div_iff₀ hmR]
    linarith
  exact h1.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (by linarith) hgap (by linarith)) habc.pos.le)

/-- **The minimum of a cycle under abc, power form** (conditional on the abc hypothesis; not
claimed as new: it is the usual cycle argument, compare Steiner 1977 and Simons–de Weger 2005,
with the abc hypothesis in the place of Baker's theorem).  Assume abc with exponent `1 + ε` and
constant `K`.  A positive cycle of the Terras map with `k` steps, `s = odds k n` odd steps and
all elements at least `m > 0` satisfies `m ^ (1 + ε) ≤ K * (2 s) ^ (1 + ε) * (2 ^ k) ^ ε`. -/
theorem cycle_abc_min_rpow {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K)
    {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n)
    (h : T^[k] n = n) :
    (m : ℝ) ^ (1 + ε) ≤ K * (2 * odds k n) ^ (1 + ε) * ((2 : ℝ) ^ k) ^ ε := by
  have h1 := cycle_abc_gap hε habc hm hk hmin h
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hP : (0 : ℝ) < 2 ^ k := by positivity
  have hM : (0 : ℝ) < (m : ℝ) ^ (1 + ε) := Real.rpow_pos_of_pos hmR _
  have e1 : (2 * (odds k n : ℝ) * 2 ^ k / m) ^ (1 + ε)
      = (2 * (odds k n : ℝ)) ^ (1 + ε) * ((2 : ℝ) ^ k * ((2 : ℝ) ^ k) ^ ε) / (m : ℝ) ^ (1 + ε) := by
    rw [Real.div_rpow (by positivity) hmR.le, Real.mul_rpow (by positivity) hP.le,
      Real.rpow_one_add' hP.le (by linarith)]
  rw [e1] at h1
  have h2 : (2 : ℝ) ^ k * (m : ℝ) ^ (1 + ε)
      ≤ (2 : ℝ) ^ k * (K * (2 * odds k n) ^ (1 + ε) * ((2 : ℝ) ^ k) ^ ε) := by
    have h3 : (2 : ℝ) ^ k
        ≤ K * (2 * (odds k n : ℝ)) ^ (1 + ε) * ((2 : ℝ) ^ k * ((2 : ℝ) ^ k) ^ ε)
          / (m : ℝ) ^ (1 + ε) := by
      rw [mul_assoc, mul_div_assoc]
      exact h1
    rw [le_div_iff₀ hM] at h3
    linarith
  exact le_of_mul_le_mul_left h2 hP

/-- **The minimum of a cycle under abc** (conditional on the abc hypothesis; not claimed as new:
the usual cycle argument with the abc hypothesis in the place of Baker's theorem).  Assume abc
with exponent `1 + ε` and constant `K`.  A positive cycle of the Terras map with `k` steps,
`s = odds k n` odd steps and all elements at least `m > 0` satisfies

  `m ≤ 2 * s * K ^ (1 / (1 + ε)) * 2 ^ (ε / (1 + ε) * k)`.

Compare the unconditional `3 m ≤ s * 2 ^ k` (`cycle_min_le_unconditional`): abc lowers the
exponent of `2` from `k` to `ε k / (1 + ε)`, at the price of the constant.  This is an upper
bound for the smallest element of a cycle; it does not exclude any cycle. -/
theorem cycle_abc_min {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {n m : ℤ}
    {k : ℕ} (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (m : ℝ) ≤ 2 * odds k n * K ^ (1 + ε)⁻¹ * (2 : ℝ) ^ (ε / (1 + ε) * k) := by
  have h1 := cycle_abc_min_rpow hε habc hm hk hmin h
  have hK := habc.pos
  have hmR : (0 : ℝ) < m := by exact_mod_cast hm
  have hne : (1 + ε) ≠ 0 := by linarith
  have hA : (0 : ℝ) ≤ 2 * (odds k n : ℝ) := by positivity
  have hB : (0 : ℝ) ≤ ((2 : ℝ) ^ k) ^ ε := Real.rpow_nonneg (by positivity) _
  have h2 := Real.rpow_le_rpow (Real.rpow_nonneg hmR.le _) h1
    (by positivity : (0 : ℝ) ≤ (1 + ε)⁻¹)
  rw [Real.rpow_rpow_inv hmR.le hne, Real.mul_rpow (by positivity) hB,
    Real.mul_rpow hK.le (Real.rpow_nonneg hA _), Real.rpow_rpow_inv hA hne,
    ← Real.rpow_mul (by positivity), ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)] at h2
  have e : (k : ℝ) * (ε * (1 + ε)⁻¹) = ε / (1 + ε) * k := by ring
  rw [e] at h2
  linarith

/-- **The minimum of a cycle under abc, in terms of the length alone** (conditional on the abc
hypothesis).  Since `s ≤ k`, the bound `cycle_abc_min` gives
`m ≤ 2 * k * K ^ (1 / (1 + ε)) * 2 ^ (ε / (1 + ε) * k)` for the smallest element `m` of a
positive cycle with `k` steps. -/
theorem cycle_abc_min_length {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K)
    {n m : ℤ} {k : ℕ} (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n)
    (h : T^[k] n = n) :
    (m : ℝ) ≤ 2 * k * K ^ (1 + ε)⁻¹ * (2 : ℝ) ^ (ε / (1 + ε) * k) := by
  have h1 := cycle_abc_min hε habc hm hk hmin h
  have hK := habc.pos
  have hs : (odds k n : ℝ) ≤ k := by exact_mod_cast odds_le k n
  have hA : (0 : ℝ) ≤ K ^ (1 + ε)⁻¹ := Real.rpow_nonneg hK.le _
  have hB : (0 : ℝ) ≤ (2 : ℝ) ^ (ε / (1 + ε) * k) := Real.rpow_nonneg (by norm_num) _
  have h2 : 2 * (odds k n : ℝ) * K ^ (1 + ε)⁻¹ * (2 : ℝ) ^ (ε / (1 + ε) * k)
      ≤ 2 * k * K ^ (1 + ε)⁻¹ * (2 : ℝ) ^ (ε / (1 + ε) * k) :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right (by linarith) hA) hB
  linarith

/-- The minimum of a cycle with the constants of the released statement (conditional on
`Abc.AbcInequality`): for every `N`, a positive cycle with `k` steps, `s = odds k n` odd steps
and all elements at least `m > 0` satisfies
`m ^ (1 + 1/(N+1)) ≤ 2 ^ 2 ^ 2 ^ (12 N + 90) * (2 s) ^ (1 + 1/(N+1)) * (2 ^ k) ^ (1/(N+1))`.
The constant is far beyond anything computable, so this has no numerical content. -/
theorem cycle_min_of_abcInequality (habc : Abc.AbcInequality) (N : ℕ) {n m : ℤ} {k : ℕ}
    (hm : 0 < m) (hk : 0 < k) (hmin : ∀ i, i < k → m ≤ T^[i] n) (h : T^[k] n = n) :
    (m : ℝ) ^ (1 + 1 / ((N : ℝ) + 1)) ≤ (Abc.tower 3 (12 * N + 90) : ℝ) *
      (2 * odds k n) ^ (1 + 1 / ((N : ℝ) + 1)) * ((2 : ℝ) ^ k) ^ (1 / ((N : ℝ) + 1)) :=
  cycle_abc_min_rpow (by positivity) (habc N) hm hk hmin h

/-! ### The irrationality of `log₂ 3` -/

/-- **`log₂ 3` is irrational** (classical): if `log₂ 3 = p / q` then `2 ^ p = 3 ^ q`, which
parity forbids (`two_pow_ne_three_pow_nat`).  This is the qualitative statement of which the
gap bounds above are quantitative forms. -/
theorem irrational_logb_two_three : Irrational (Real.logb 2 3) := by
  rintro ⟨q, hq⟩
  have hpos : 0 < Real.logb 2 3 := Real.logb_pos (by norm_num) (by norm_num)
  have hq0 : 0 < q := by
    rw [← hq] at hpos
    exact_mod_cast hpos
  have h3 : (2 : ℝ) ^ (q : ℝ) = 3 := by
    rw [hq]
    exact Real.rpow_logb (by norm_num) (by norm_num) (by norm_num)
  have hnum : 0 < q.num := Rat.num_pos.mpr hq0
  obtain ⟨a, ha⟩ := Int.eq_ofNat_of_zero_le hnum.le
  have ha0 : 0 < a := by omega
  have hden : (q : ℝ) * (q.den : ℝ) = (a : ℝ) := by
    have h4 : q * (q.den : ℚ) = (q.num : ℚ) := Rat.mul_den_eq_num q
    rw [ha] at h4
    exact_mod_cast h4
  have h5 : (2 : ℝ) ^ a = 3 ^ q.den := by
    calc (2 : ℝ) ^ a = (2 : ℝ) ^ (a : ℝ) := (Real.rpow_natCast _ _).symm
      _ = (2 : ℝ) ^ ((q : ℝ) * (q.den : ℝ)) := by rw [hden]
      _ = ((2 : ℝ) ^ (q : ℝ)) ^ (q.den : ℝ) := Real.rpow_mul (by norm_num) _ _
      _ = (3 : ℝ) ^ (q.den : ℝ) := by rw [h3]
      _ = 3 ^ q.den := Real.rpow_natCast _ _
  have h6 : 2 ^ a = 3 ^ q.den := by exact_mod_cast h5
  exact two_pow_ne_three_pow_nat ha0 _ h6

end Collatz
