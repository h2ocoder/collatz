import Collatz.Abc
import Collatz.Circuits

/-!
# OpenAI's effective abc statement, as a hypothesis

On 12 December 2026 OpenAI added to its repository `github.com/openai/math` a manuscript
"The abc conjecture" (family 383) and a Lean formalization.  The formal statement is in
`lean/ComparatorChallenges/EffectiveABC.lean` of that repository; the proofs are in its `OAI`
library.  This repository has **not rebuilt those proofs**.  The manuscript is unrefereed.

So, exactly as `Collatz/Abc.lean` does with Alpöge's statement-only release, the statements are
transcribed here as *propositions* and used only as explicit hypotheses.  Nothing in this file
is an axiom, and nothing depends on the statements being true.

## The transcription

`radical` is copied from `OAI.NumberTheory.ABC`, and `eta`, `wittLength`, `digitCount`,
`heightThreshold`, `cutoff`, `Admissible` and `ratio` from `OAI.NumberTheory.ABC.Effective`
(commit `0a7d702` of openai/math).
`ExplicitAbcBound`, `LogRadicalBound` and `StrictCutoff` are the statements of the theorems
`explicit_abc_bound`, `log_radical_bound` and `strict_cutoff` there, with the same binders in
the same order.

The constant is `cutoff δ = 3 ^ H`, with `H = 2 ^ (2 ^ (L ^ 50)) ^ 3`, `L = 2 ^ ⌈64000 / η⌉` and
`η = δ / (1 + 2 δ)`: four stacked exponentials.  No numerical consequence follows from it for
any number that can be written down.

## What is proved here (all conditional on the named hypothesis)

* `naturalInequalityAt_of_explicitAbcBound`: OpenAI's statement implies the hypothesis
  `Abc.NaturalInequalityAt δ (cutoff δ)` that `Collatz/Abc.lean` works from, for every `δ > 0`.
  So every theorem of that file that is stated for a free constant `K` (`comma_gap_sharp`,
  `cycle_abc_min`, …) follows from OpenAI's statement with `K = cutoff δ`.  The three stated
  with Alpöge's own constants (`comma_gap_sharp_of_abcInequality`,
  `comma_gap_flat_of_abcInequality`, `cycle_min_of_abcInequality`) do not: his constant
  `2 ^ 2 ^ 2 ^ (12 n + 90)` is smaller than `cutoff (1 / (n + 1))`.
* `comma_log_gap_of_logRadicalBound`: beyond the height threshold the comma has no constant in
  front: `(1 - η) * k * log 2 < log (6 * (2 ^ k - 3 ^ s))`.
* `odd_step_abc`, `odd_step_of_openai`: for one odd step `3 n + 1 = 2 ^ v * m`,
  `3 n + 1 ≤ K * (6 * rad n * rad m) ^ (1 + ε)`.  An odd number and its Collatz successor cannot
  both be built from few repeated primes.
* `circuit_bound_of_openai`, `circuit_beyond_cutoff_of_openai`: a circuit (see
  `Collatz/Circuits.lean`) with `a` odd steps has `4 ^ a < 144 * cutoff 1 * 3 ^ a`, and there
  is no nontrivial circuit at all whose length `k` has `2 ^ k ≥ cutoff 1`.

## How this compares with Rhin's bound

For the equation `3 ^ s + d = 2 ^ k` the classical bound of Rhin (`RhinBound`, also only a
hypothesis here, but a refereed theorem of 1987) gives `d ≥ 3 ^ s * k ^ (-13.3)` for every
`k ≥ 2`, and with it `steiner_of_rhin` excludes every nontrivial circuit.  OpenAI's statement
gives `d > 2 ^ ((1 - η) k) / 6` only for `k` beyond a tower of exponentials, which is weaker in
the exponent and silent below the tower.  For `2 ^ (k - 1) < 3 ^ s < 2 ^ k` (true of every
circuit, and of every cycle with fewer odd steps than twice its smallest element) there is no
`k` for which it gives more than Rhin's bound; for `3 ^ s ≤ 2 ^ (k - 1)` the trivial bound
`d ≥ 2 ^ (k - 1)` beats both.  So it never gives more than the better of Rhin's bound and the
trivial one.  (A paper argument, written out in
`research/openai-math-results/The abc Paper.md`; it is not formalized.)

The mirror test: every statement in this file holds with the roles of `2 ^ k` and `3 ^ s`
exchanged (the flat side, `comma_gap_flat`), where the map `3x − 1` has cycles.  abc cannot tell
the two sides apart, so nothing here bears on `NoCycle`.
-/

namespace Collatz

open PoSW

namespace OpenAI

/-! ### Transcription of `OAI.NumberTheory.ABC.Effective` -/

/-- The product of the distinct prime divisors.  (Transcribed.) -/
def radical (n : ℕ) : ℕ := n.primeFactors.prod id

/-- The radical saving parameter for exponent increment δ.  (Transcribed.) -/
noncomputable def eta (δ : ℝ) : ℝ := δ / (1 + 2 * δ)

/-- The Witt length parameter for the explicit bound.  (Transcribed.) -/
noncomputable def wittLength (η : ℝ) : ℕ := 2 ^ ⌈64000 / η⌉₊

/-- The digit count for the explicit bound.  (Transcribed.) -/
noncomputable def digitCount (η : ℝ) : ℕ := 2 ^ ((wittLength η) ^ 50)

/-- The height threshold.  (Transcribed.) -/
noncomputable def heightThreshold (η : ℝ) : ℕ := 2 ^ ((digitCount η) ^ 3)

/-- The cutoff and a valid multiplier for exponent increment `δ`.  (Transcribed.) -/
noncomputable def cutoff (δ : ℝ) : ℕ := 3 ^ heightThreshold (eta δ)

/-- Ordered triples (a, b, c).  (Transcribed.) -/
abbrev RawTriple := ℕ × ℕ × ℕ

/-- Primitive positive triples.  (Transcribed.) -/
abbrev Admissible (t : RawTriple) : Prop :=
  0 < t.1 ∧ 0 < t.2.1 ∧ t.1 + t.2.1 = t.2.2 ∧ Nat.Coprime t.1 t.2.1

/-- Ratio used to compare triples.  (Transcribed.) -/
noncomputable def ratio (δ : ℝ) (t : RawTriple) : ℝ :=
  (t.2.2 : ℝ) / (radical (t.1 * t.2.1 * t.2.2) : ℝ) ^ (1 + δ)

/-- The statement of `OAI.NumberTheory.ABC.Effective.explicit_abc_bound`, as a proposition:
for every real `δ > 0` and all coprime positive `a + b = c`,
`c ≤ cutoff δ * rad(abc) ^ (1 + δ)`.  **A claim of OpenAI's release; a hypothesis here.** -/
def ExplicitAbcBound : Prop :=
  ∀ (δ : ℝ), 0 < δ → ∀ a b c : ℕ, 0 < a → 0 < b → a + b = c → Nat.Coprime a b →
    (c : ℝ) ≤ (cutoff δ : ℝ) * (radical (a * b * c) : ℝ) ^ (1 + δ)

/-- The statement of `OAI.NumberTheory.ABC.Effective.log_radical_bound`, as a proposition:
above the height threshold, `log rad(abc) > (1 - η) log c`.  **A claim of OpenAI's release; a
hypothesis here.** -/
def LogRadicalBound : Prop :=
  ∀ η : ℝ, 0 < η → η < 1 / 2 → ∀ a b c : ℕ,
    0 < a → 0 < b → a + b = c → Nat.Coprime a b →
    (heightThreshold η : ℝ) ≤ Real.log c →
    (1 - η) * Real.log c < Real.log (radical (a * b * c))

/-- The statement of `OAI.NumberTheory.ABC.Effective.strict_cutoff`, as a proposition: every
admissible triple at or beyond the cutoff has smaller ratio than `(1, 1, 2)`.  **A claim of
OpenAI's release; a hypothesis here.** -/
def StrictCutoff : Prop :=
  ∀ (δ : ℝ), 0 < δ → ∀ t : RawTriple, Admissible t → cutoff δ ≤ t.2.2 →
    ratio δ t < ratio δ (1, 1, 2)

/-! ### The bridge to `Collatz/Abc.lean` -/

/-- OpenAI's radical is the radical of `Collatz/Abc.lean`. -/
theorem radical_eq_naturalRadical (n : ℕ) : radical n = Abc.naturalRadical n := rfl

/-- The radical is positive.  (Elementary.) -/
theorem naturalRadical_pos (n : ℕ) : 0 < Abc.naturalRadical n :=
  Finset.prod_pos fun _ hp => (Nat.prime_of_mem_primeFactors hp).pos

/-- A prime factor of a positive number divides its radical.  (Elementary.) -/
theorem dvd_naturalRadical {p n : ℕ} (hp : p.Prime) (hn : 0 < n) (h : p ∣ n) :
    p ∣ Abc.naturalRadical n := by
  unfold Abc.naturalRadical
  exact Finset.dvd_prod_of_mem (fun q => q) (Nat.mem_primeFactors.mpr ⟨hp, h, by omega⟩)

/-- **OpenAI's statement implies the abc hypothesis of this library**, with exponent `1 + δ` and
constant `cutoff δ`, for every `δ > 0`. -/
theorem naturalInequalityAt_of_explicitAbcBound (h : ExplicitAbcBound) {δ : ℝ} (hδ : 0 < δ) :
    Abc.NaturalInequalityAt δ (cutoff δ) := by
  intro a b c ha hb hcop hadd
  exact h δ hδ a b c ha hb hadd hcop

/-- The comma gap, sharp side, from OpenAI's statement: for `3 ^ s < 2 ^ k` and every `δ > 0`,
`2 ^ k ≤ cutoff δ * (6 * (2 ^ k - 3 ^ s)) ^ (1 + δ)`. -/
theorem comma_gap_sharp_of_openai (h : ExplicitAbcBound) {δ : ℝ} (hδ : 0 < δ) {k s : ℕ}
    (hs : 3 ^ s < 2 ^ k) :
    (2 : ℝ) ^ k ≤ (cutoff δ : ℝ) * (6 * ((2 : ℝ) ^ k - 3 ^ s)) ^ (1 + δ) :=
  comma_gap_sharp hδ.le (naturalInequalityAt_of_explicitAbcBound h hδ) hs

/-- **Beyond the threshold the comma has no constant in front** (conditional on
`LogRadicalBound`).  For `0 < η < 1/2`, a sharp cell `3 ^ s < 2 ^ k` with
`heightThreshold η ≤ k * log 2` has `(1 - η) * (k * log 2) < log (6 * (2 ^ k - 3 ^ s))`, that
is, `2 ^ k - 3 ^ s > 2 ^ ((1 - η) k) / 6`. -/
theorem comma_log_gap_of_logRadicalBound (h : LogRadicalBound) {η : ℝ} (hη : 0 < η)
    (hη' : η < 1 / 2) {k s : ℕ} (hs : 3 ^ s < 2 ^ k)
    (hk : (heightThreshold η : ℝ) ≤ k * Real.log 2) :
    (1 - η) * (k * Real.log 2) < Real.log (6 * ((2 : ℝ) ^ k - 3 ^ s)) := by
  have hb : 0 < 2 ^ k - 3 ^ s := Nat.sub_pos_of_lt hs
  have hcop : Nat.Coprime (3 ^ s) (2 ^ k - 3 ^ s) :=
    (Nat.coprime_sub_self_right hs.le).mpr (Nat.Coprime.pow s k (by norm_num))
  have hlog : Real.log ((2 ^ k : ℕ) : ℝ) = k * Real.log 2 := by
    push_cast
    exact Real.log_pow 2 k
  have h1 := h η hη hη' (3 ^ s) (2 ^ k - 3 ^ s) (2 ^ k) (by positivity) hb
    (Nat.add_sub_cancel' hs.le) hcop (by rw [hlog]; exact hk)
  rw [hlog] at h1
  have hradpos : 0 < radical (3 ^ s * (2 ^ k - 3 ^ s) * 2 ^ k) := naturalRadical_pos _
  have hrad : (radical (3 ^ s * (2 ^ k - 3 ^ s) * 2 ^ k) : ℝ) ≤ 6 * ((2 : ℝ) ^ k - 3 ^ s) := by
    calc (radical (3 ^ s * (2 ^ k - 3 ^ s) * 2 ^ k) : ℝ)
        ≤ ((6 * (2 ^ k - 3 ^ s) : ℕ) : ℝ) :=
          Nat.cast_le.mpr (Abc.naturalRadical_three_pow_mul_two_pow_le hb k s)
      _ = 6 * ((2 : ℝ) ^ k - 3 ^ s) := by push_cast [Nat.cast_sub hs.le]; rfl
  exact h1.trans_le (Real.log_le_log (by exact_mod_cast hradpos) hrad)

/-! ### One odd step -/

/-- **abc on one odd step** (conditional on the abc hypothesis; the textbook application of abc
to `1 + 3 n = 3 n + 1`).  Write `3 n + 1 = 2 ^ v * m`.  Then

  `3 n + 1 ≤ K * (6 * rad n * rad m) ^ (1 + ε)`.

In words: a number and the number its odd step lands on cannot both be built from few repeated
primes; if `n` is a product of high powers, the odd part `m` of `3 n + 1` has a large radical,
and the other way round.  Nothing is assumed about the parity of `n` (for even `n` take
`v = 0`). -/
theorem odd_step_abc {ε K : ℝ} (hε : 0 ≤ ε) (habc : Abc.NaturalInequalityAt ε K) {n m v : ℕ}
    (hn : 0 < n) (hm : 0 < m) (h : 3 * n + 1 = 2 ^ v * m) :
    ((3 * n + 1 : ℕ) : ℝ)
      ≤ K * ((6 * Abc.naturalRadical n * Abc.naturalRadical m : ℕ) : ℝ) ^ (1 + ε) := by
  have h1 := habc 1 (3 * n) (3 * n + 1) one_pos (by omega) (Nat.coprime_one_left _) (by omega)
  have hrn := naturalRadical_pos n
  have hrm := naturalRadical_pos m
  have hpos : 0 < 6 * Abc.naturalRadical n * Abc.naturalRadical m := by positivity
  have hsub : (1 * (3 * n) * (3 * n + 1)).primeFactors
      ⊆ (6 * Abc.naturalRadical n * Abc.naturalRadical m).primeFactors := by
    intro p hp
    obtain ⟨hpp, hdvd, -⟩ := Nat.mem_primeFactors.mp hp
    refine Nat.mem_primeFactors.mpr ⟨hpp, ?_, by omega⟩
    rw [h] at hdvd
    rcases hpp.dvd_mul.mp hdvd with h3n | h2m
    · rcases hpp.dvd_mul.mp h3n with h1' | h3n'
      · exact absurd (Nat.dvd_one.mp h1') hpp.ne_one
      · rcases hpp.dvd_mul.mp h3n' with h3 | hn'
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_right (h3.trans (by decide)) _) _
        · exact Dvd.dvd.mul_right (Dvd.dvd.mul_left (dvd_naturalRadical hpp hn hn') 6) _
    · rcases hpp.dvd_mul.mp h2m with h2 | hm'
      · exact Dvd.dvd.mul_right
          (Dvd.dvd.mul_right ((hpp.dvd_of_dvd_pow h2).trans (by decide)) _) _
      · exact Dvd.dvd.mul_left (dvd_naturalRadical hpp hm hm') _
  have hrad := Abc.naturalRadical_le_of_primeFactors_subset hpos hsub
  exact h1.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (Nat.cast_nonneg _) (Nat.cast_le.mpr hrad) (by linarith)) habc.pos.le)

/-- One odd step, from OpenAI's statement: for `3 n + 1 = 2 ^ v * m` and every `δ > 0`,
`3 n + 1 ≤ cutoff δ * (6 * rad n * rad m) ^ (1 + δ)`. -/
theorem odd_step_of_openai (h : ExplicitAbcBound) {δ : ℝ} (hδ : 0 < δ) {n m v : ℕ}
    (hn : 0 < n) (hm : 0 < m) (he : 3 * n + 1 = 2 ^ v * m) :
    ((3 * n + 1 : ℕ) : ℝ)
      ≤ (cutoff δ : ℝ) * ((6 * Abc.naturalRadical n * Abc.naturalRadical m : ℕ) : ℝ) ^ (1 + δ) :=
  odd_step_abc hδ.le (naturalInequalityAt_of_explicitAbcBound h hδ) hn hm he

/-! ### Circuits -/

/-- A circuit with `a` odd steps has `4 ^ a < 144 * cutoff 1 * 3 ^ a` (conditional on
`ExplicitAbcBound`).  The bound on `a` this gives is a tower of exponentials. -/
theorem circuit_bound_of_openai (h : ExplicitAbcBound) {n : ℤ} {a b : ℕ}
    (hc : IsCircuit n a b) : (4 : ℝ) ^ a < 144 * (cutoff 1 : ℝ) * 3 ^ a :=
  circuit_bound_of_abc (naturalInequalityAt_of_explicitAbcBound h one_pos) hc

/-- The triple `(1, 1, 2)` has ratio `1/2` at `δ = 1`. -/
theorem ratio_one_one_two : ratio 1 (1, 1, 2) = 1 / 2 := by
  have hr : radical (1 * 1 * 2) = 2 := by
    simp [radical, Nat.Prime.primeFactors Nat.prime_two]
  simp only [ratio, hr]
  norm_num

/-- **No nontrivial circuit beyond OpenAI's cutoff** (conditional on `StrictCutoff`).  A
circuit of length `a + b` with `cutoff 1 ≤ 2 ^ (a + b)` is `1 → 2 → 1`.  Below the cutoff the
hypothesis says nothing; `steiner_of_rhin` covers every length. -/
theorem circuit_beyond_cutoff_of_openai (h : StrictCutoff) {n : ℤ} {a b : ℕ}
    (hc : IsCircuit n a b) (hlong : cutoff 1 ≤ 2 ^ (a + b)) : n = 1 := by
  have hs : 3 ^ a < 2 ^ (a + b) := by exact_mod_cast hc.sharp
  have hb : 0 < 2 ^ (a + b) - 3 ^ a := Nat.sub_pos_of_lt hs
  have hcop : Nat.Coprime (3 ^ a) (2 ^ (a + b) - 3 ^ a) :=
    (Nat.coprime_sub_self_right hs.le).mpr (Nat.Coprime.pow a (a + b) (by norm_num))
  have hadm : Admissible (3 ^ a, 2 ^ (a + b) - 3 ^ a, 2 ^ (a + b)) :=
    ⟨by positivity, hb, Nat.add_sub_cancel' hs.le, hcop⟩
  have h1 := h 1 one_pos _ hadm hlong
  rw [ratio_one_one_two] at h1
  have hradpos : 0 < radical (3 ^ a * (2 ^ (a + b) - 3 ^ a) * 2 ^ (a + b)) :=
    naturalRadical_pos _
  have hrad : (radical (3 ^ a * (2 ^ (a + b) - 3 ^ a) * 2 ^ (a + b)) : ℝ)
      ≤ 6 * ((2 : ℝ) ^ (a + b) - 3 ^ a) := by
    calc (radical (3 ^ a * (2 ^ (a + b) - 3 ^ a) * 2 ^ (a + b)) : ℝ)
        ≤ ((6 * (2 ^ (a + b) - 3 ^ a) : ℕ) : ℝ) :=
          Nat.cast_le.mpr (Abc.naturalRadical_three_pow_mul_two_pow_le hb (a + b) a)
      _ = 6 * ((2 : ℝ) ^ (a + b) - 3 ^ a) := by push_cast [Nat.cast_sub hs.le]; rfl
  obtain ⟨R, hR⟩ : ∃ R : ℝ, R = (radical (3 ^ a * (2 ^ (a + b) - 3 ^ a) * 2 ^ (a + b)) : ℝ) :=
    ⟨_, rfl⟩
  have hRpos : 0 < R := by rw [hR]; exact_mod_cast hradpos
  have h2 : ((2 ^ (a + b) : ℕ) : ℝ) / R ^ ((1 : ℝ) + 1) < 1 / 2 := by
    rw [hR]
    exact h1
  have e2 : R ^ ((1 : ℝ) + 1) = R ^ (2 : ℕ) := by
    rw [show (1 : ℝ) + 1 = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  rw [e2, div_lt_iff₀ (by positivity)] at h2
  have h3 : R ^ (2 : ℕ) ≤ (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ) :=
    pow_le_pow_left₀ hRpos.le (hR ▸ hrad) 2
  have hgap : (2 : ℝ) ^ (a + b) ≤ 1 / 2 * (6 * ((2 : ℝ) ^ (a + b) - 3 ^ a)) ^ (2 : ℕ) := by
    have h4 : ((2 ^ (a + b) : ℕ) : ℝ) = (2 : ℝ) ^ (a + b) := by push_cast; rfl
    rw [h4] at h2
    nlinarith
  refine circuit_trivial_of_gap (by norm_num) ?_ hc hgap
  have h34 : (3 : ℝ) ^ 2966 ≤ 4 ^ 2966 := pow_le_pow_left₀ (by norm_num) (by norm_num) 2966
  have e72 : (72 : ℝ) * 3 ^ 2966 ≤ 4 ^ 2966 := by
    have h18 : (72 : ℝ) * 3 ^ 18 ≤ 4 ^ 18 := by norm_num
    have h2948 : (3 : ℝ) ^ 2948 ≤ 4 ^ 2948 :=
      pow_le_pow_left₀ (by norm_num) (by norm_num) 2948
    have h3p : (0 : ℝ) ≤ 3 ^ 2948 := pow_nonneg (by norm_num) _
    have h4p : (0 : ℝ) ≤ 4 ^ 18 := pow_nonneg (by norm_num) _
    calc (72 : ℝ) * 3 ^ 2966 = 72 * 3 ^ 18 * 3 ^ 2948 := by rw [mul_assoc, ← pow_add]
      _ ≤ 4 ^ 18 * 3 ^ 2948 := mul_le_mul_of_nonneg_right h18 h3p
      _ ≤ 4 ^ 18 * 4 ^ 2948 := mul_le_mul_of_nonneg_left h2948 h4p
      _ = 4 ^ 2966 := by rw [← pow_add]
  have h72 : (144 : ℝ) * (1 / 2) = 72 := by norm_num
  rw [h72]
  exact e72

end OpenAI

end Collatz
