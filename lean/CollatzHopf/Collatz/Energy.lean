import Collatz.Temperament
import Collatz.Spectrum
import Collatz.Divergence
import Collatz.Sieve

/-!
# The `+1` as energy

Each odd step multiplies by `3 + 1/x`: a pure twelfth `3`, stretched by the factor
`1 + 1/(3x)`.  This file keeps a ledger of that stretch and proves that it is small.

## The ledger (exact, every integer)

* `stretch x` is `1 + 1/(3x)` at an odd `x` and `1` at an even `x`.
* `prod_stretch_mul`: `3 ^ s * (total stretch) * n = 2 ^ k * T^[k] n`.  In logarithms, for a
  positive `n` (`logb_iterate`): the height change `log₂ (T^[k] n / n)` is the word-level drift
  `s · log₂ 3 - k` plus the energy `log₂ (total stretch)`.  Nothing else enters.
* `energy_cycle`: on a positive cycle the energy is exactly the comma `k - s · log₂ 3`.

## The cap (positive integers; Rozier 2017)

* `totalStretch_cube_le`: if the first `k` iterates of a positive `n` are pairwise distinct, then
  `(total stretch) ^ 3 ≤ 2 s + 1`.  The odd elements visited are distinct odd positive integers,
  so the product is largest when they are `1, 3, 5, …`, and that product telescopes.
* `energy_le`: so the energy is at most `log₂ (2 s + 1) / 3` bits after `s` odd steps.
* `iterate_cube_le`, in integers: `(2 ^ k * T^[k] n) ^ 3 ≤ (2 s + 1) * (3 ^ s * n) ^ 3`.
* `drop_of_energy`: if moreover the word's multiplier is below `1` by the margin
  `(2 s + 1) * 27 ^ s < 8 ^ k`, then `T^[k] n < n`, with no assumption that `n` is large.  The
  hypothesis that the first `k` iterates are distinct cannot be dropped: at `n = 1`, `k = 4` the
  margin holds and `T^[4] 1 = 1`.  (Compare `cst_above`, which needs `3 ^ k ≤ n`, and the open
  statement `CST`, which has no margin and asks only for a drop at some step `j ≤ k`.)

## What it buys

* `EnergyDrops`: every parity word of an integer above `1` eventually has
  `(2 s + 1) * 27 ^ s < 8 ^ k`.  This mentions only the *number* of odd steps.
* `conjecture_iff_noCycle_and_energyDrops`: the Collatz conjecture holds if and only if there is
  no nontrivial positive cycle and `EnergyDrops` holds.
* `bounded_iff_energyBounded`: every positive orbit is bounded if and only if every positive
  orbit's words satisfy `(2 s + 1) * 27 ^ s ≤ C * 8 ^ k` for some constant `C`.

So the `+1` has two jobs.  As *energy* (how much it adds to the size) it is capped by a
logarithm: proved here.  As *steering* (which steps are odd) it is untouched: `EnergyDrops` is
open, and it is a statement about parity words of integers, which the `+1` determines.

## The shifted coordinate

* `T_add_one_of_odd`: at an odd `n`, `T n + 1 = (3/2) (n + 1)` exactly.  In the coordinate
  `n + 1` an odd step is a pure fifth; the `+1` is paid at the halving steps
  (`T_add_one_of_even`).
* `odds_of_two_pow_dvd_succ`, `run_of_fifths`: the power of `2` in `n + 1` is the number of odd
  steps queued up, and each of them turns one factor `2` of `n + 1` into a factor `3`.
* `prod_stretchEven_mul`: the second ledger.  Booked at the even steps, the same energy is
  `∏ (1 + 1/(x + 1))` over the even iterates, and the bottom line is `T^[k] n + 1`.

## Status

Everything here is elementary, and no novelty is claimed beyond the formalization.

* The ledger is the classical product formula (Eliahou 1993 for cycles; Rozier 2017, Lemma 2.5,
  in general).  The shifted coordinate is classical.
* The cap is in print with the same proof and a better exponent: O. Rozier, "The 3x+1 problem: a
  lower bound hypothesis", Funct. Approx. Comment. Math. 56 (2017), Theorem 2.6, bounds the
  product over distinct odd iterates by the harmonic sum and gets the factor `j^(1/6)` in the
  number of steps `j`, under a hypothesis on the proportion of odd steps.  The version here has
  no such hypothesis and the weaker exponent `1/3`.
* The standard literature bounds the product by the smallest or the harmonic mean of the iterates
  (Eliahou 1993; Monks and Yazinski 2004; Rozier and Terracol 2026) and concludes that a divergent
  orbit has a proportion of odd steps with lower limit at least `log 2 / log 3` (Lagarias 1985,
  (2.31)).  Eliahou and Verger-Gaugry (C. R. Math. 363, 2025, Prop. 2.6) prove that the conjecture
  is equivalent to that proportion tending to `1/2`.
* `drop_of_energy` and the two equivalences are one-line corollaries of Rozier's inequality.  A
  brief search (December 2026) did not find them stated in this finite form with a polynomial
  margin.  The margin `(2 s + 1)^(-1/3)` is far from `1`; the cases that make `CST` hard have
  `3 ^ s / 2 ^ k` close to `1`, and this file does not reach them.

Barriers.  The cap does not tell `n` from `-n`.  For a negative `n` every stretch factor lies in
`[2/3, 1]`, so the total stretch is at most `1` (`totalStretch_le_one_of_neg`) and the cap holds
trivially; only the signed integer form `iterate_cube_le` reverses
(`iterate_cube_le_fails_neg_one`), because a cube keeps the sign.  What does differ is the sign
of the energy: on the positive side the `+1` adds size (`one_le_totalStretch`), on the negative
side it removes size, and at `-1` it removes exactly the fifth it was given
(`totalStretch_neg_one`).  The statement whose negative analogue is false is `EnergyDrops`:
starting from `-5` or `-17`, the elements of smallest absolute value in their cycles, the word
never drops.  The cap does not tell `3x+1` from `5x+1` either: the same argument caps the carry
of `5x+1`, and what differs there is the word-level statement.  The Collatz conjecture is
**not** proved here, and neither is `NoCycle` nor `Bounded`.
-/

namespace Collatz

open PoSW

/-! ### The ledger -/

/-- The stretch of one step at `x`: `1 + 1/(3x)` at an odd `x`, `1` at an even `x`. -/
noncomputable def stretch (x : ℤ) : ℚ := if x % 2 = 1 then 1 + 1 / (3 * (x : ℚ)) else 1

/-- A tempered step is a pure `3` (odd) or `1` (even) times the stretch. -/
theorem temper_eq_stretch (x : ℤ) :
    temper x = 3 ^ (if x % 2 = 1 then 1 else 0) * stretch x := by
  by_cases h : x % 2 = 1
  · have hx : (x : ℚ) ≠ 0 := by
      have : x ≠ 0 := by rintro rfl; simp at h
      exact_mod_cast this
    simp only [temper, stretch, h, ↓reduceIte, pow_one]
    field_simp
  · simp only [temper, stretch, h, ↓reduceIte, pow_zero, one_mul]

/-- The total stretch of the first `k` steps from `n`. -/
noncomputable def totalStretch (k : ℕ) (n : ℤ) : ℚ := ∏ i ∈ Finset.range k, stretch (T^[i] n)

theorem prod_temper_eq (k : ℕ) (n : ℤ) :
    ∏ i ∈ Finset.range k, temper (T^[i] n) = 3 ^ odds k n * totalStretch k n := by
  unfold totalStretch
  induction k with
  | zero => rw [Finset.prod_range_zero, Finset.prod_range_zero, odds_zero, pow_zero, one_mul]
  | succ k ih =>
    have hs : odds (k + 1) n = odds k n + (if T^[k] n % 2 = 1 then 1 else 0) :=
      odds_succ_last k n
    rw [Finset.prod_range_succ, Finset.prod_range_succ, ih, temper_eq_stretch, hs, pow_add]
    ring

/-- **The ledger.**  `3 ^ s * (total stretch) * n = 2 ^ k * T^[k] n`, for every integer `n`.
The whole effect of the `+1`s on the size of the orbit is the total stretch.  (Classical: the
product formula.) -/
theorem prod_stretch_mul (k : ℕ) (n : ℤ) :
    (3 : ℚ) ^ odds k n * totalStretch k n * (n : ℚ) = 2 ^ k * (T^[k] n : ℚ) := by
  rw [← prod_temper_eq]
  exact prod_temper_mul k n

theorem one_le_stretch {x : ℤ} (hx : 0 < x) : 1 ≤ stretch x := by
  unfold stretch
  split
  · have : (0 : ℚ) < x := by exact_mod_cast hx
    have : (0 : ℚ) ≤ 1 / (3 * (x : ℚ)) := by positivity
    linarith
  · exact le_refl 1

/-- On the positive integers the `+1` only ever adds: the total stretch is at least `1`. -/
theorem one_le_totalStretch {n : ℤ} (hn : 0 < n) (k : ℕ) : 1 ≤ totalStretch k n := by
  unfold totalStretch
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Finset.prod_range_succ]
    exact one_le_mul_of_one_le_of_one_le ih (one_le_stretch (iterate_pos hn k))

theorem totalStretch_pos {n : ℤ} (hn : 0 < n) (k : ℕ) : 0 < totalStretch k n :=
  lt_of_lt_of_le zero_lt_one (one_le_totalStretch hn k)

/-! ### The cap: distinct odd integers cannot stretch much -/

/-- One odd step at `a ≥ 2c + 1`: the cube of its stretch is at most `(2c + 3)/(2c + 1)`. -/
theorem stretch_cube_le {a : ℤ} {c : ℕ} (ha : 2 * (c : ℤ) + 1 ≤ a) :
    (1 + 1 / (3 * (a : ℚ))) ^ 3 ≤ (2 * (c : ℚ) + 3) / (2 * c + 1) := by
  have hc : (0 : ℚ) < 2 * c + 1 := by positivity
  have ha' : 2 * (c : ℚ) + 1 ≤ a := by exact_mod_cast ha
  have ha0 : (0 : ℚ) < a := lt_of_lt_of_le hc ha'
  have hy0 : (0 : ℚ) ≤ 1 / (3 * (a : ℚ)) := by positivity
  have hy1 : 1 / (3 * (a : ℚ)) ≤ 1 / (3 * (2 * c + 1)) :=
    one_div_le_one_div_of_le (by positivity) (by linarith)
  have hy2 : 1 / (3 * (2 * (c : ℚ) + 1)) ≤ 1 / 3 := by
    apply one_div_le_one_div_of_le (by norm_num)
    have : (0 : ℚ) ≤ c := Nat.cast_nonneg c
    linarith
  generalize 1 / (3 * (a : ℚ)) = y at hy0 hy1
  have hy3 : y ≤ 1 / 3 := hy1.trans hy2
  have h1 : (1 + y) ^ 3 ≤ 1 + 6 * y := by
    nlinarith [mul_nonneg hy0 (sub_nonneg.2 hy3),
      mul_nonneg (mul_nonneg hy0 hy0) (sub_nonneg.2 hy3)]
  have h2 : 1 + 6 * y ≤ (2 * (c : ℚ) + 3) / (2 * c + 1) := by
    rw [le_div_iff₀ hc]
    have h3 : y * (3 * (2 * (c : ℚ) + 1)) ≤ 1 := by
      rw [← le_div_iff₀ (by positivity)]
      exact hy1
    nlinarith
  exact h1.trans h2

/-- A set of odd positive integers below an odd `a` has at most `(a - 1)/2` elements. -/
theorem two_mul_card_add_one_le {s : Finset ℤ} {a : ℤ} (ha0 : 0 < a) (ha : a % 2 = 1)
    (hs : ∀ x ∈ s, 0 < x ∧ x % 2 = 1 ∧ x < a) : 2 * (s.card : ℤ) + 1 ≤ a := by
  have hcard : s.card ≤ (Finset.Ico (0 : ℤ) (a / 2)).card := by
    apply Finset.card_le_card_of_injOn (fun x => x / 2)
    · intro x hx
      obtain ⟨h0, h1, h2⟩ := hs x (Finset.mem_coe.mp hx)
      rw [Finset.mem_coe, Finset.mem_Ico]
      beta_reduce
      constructor <;> omega
    · intro x hx y hy hxy
      obtain ⟨_, h1, _⟩ := hs x (Finset.mem_coe.mp hx)
      obtain ⟨_, h1', _⟩ := hs y (Finset.mem_coe.mp hy)
      simp only at hxy
      omega
  rw [Int.card_Ico, sub_zero] at hcard
  omega

/-- **Distinct odd positive integers cannot stretch much.**  For a finite set `S` of odd positive
integers, `∏ (1 + 1/(3x))³ ≤ 2 |S| + 1`.  The extreme case is `S = {1, 3, …, 2c - 1}`, where the
bound `(1 + 1/(3(2j - 1)))³ ≤ (2j + 1)/(2j - 1)` telescopes. -/
theorem prod_cube_le (S : Finset ℤ) (hS : ∀ x ∈ S, 0 < x ∧ x % 2 = 1) :
    ∏ x ∈ S, (1 + 1 / (3 * (x : ℚ))) ^ 3 ≤ 2 * (S.card : ℚ) + 1 := by
  induction S using Finset.induction_on_max with
  | empty => simp
  | insert a s hlt ih =>
    have ha := hS a (Finset.mem_insert_self a s)
    have hs : ∀ x ∈ s, 0 < x ∧ x % 2 = 1 := fun x hx => hS x (Finset.mem_insert_of_mem hx)
    have hnot : a ∉ s := fun h => lt_irrefl a (hlt a h)
    rw [Finset.prod_insert hnot, Finset.card_insert_of_notMem hnot]
    have hc : 2 * (s.card : ℤ) + 1 ≤ a :=
      two_mul_card_add_one_le ha.1 ha.2 (fun x hx => ⟨(hs x hx).1, (hs x hx).2, hlt x hx⟩)
    have h1 := stretch_cube_le hc
    have h2 := ih hs
    have hc0 : (0 : ℚ) < 2 * (s.card : ℚ) + 1 := by positivity
    have hprod : (0 : ℚ) ≤ ∏ x ∈ s, (1 + 1 / (3 * (x : ℚ))) ^ 3 := by
      apply Finset.prod_nonneg
      intro x hx
      have hx0 : (0 : ℚ) < x := by exact_mod_cast (hs x hx).1
      positivity
    calc (1 + 1 / (3 * (a : ℚ))) ^ 3 * ∏ x ∈ s, (1 + 1 / (3 * (x : ℚ))) ^ 3
        ≤ (2 * (s.card : ℚ) + 3) / (2 * s.card + 1) * (2 * (s.card : ℚ) + 1) :=
          mul_le_mul h1 h2 hprod (by positivity)
      _ = 2 * ((s.card + 1 : ℕ) : ℚ) + 1 := by
          rw [div_mul_cancel₀ _ hc0.ne']
          push_cast
          ring

/-- The number of odd steps, as a count of indices. -/
theorem odds_eq_card (k : ℕ) (n : ℤ) :
    odds k n = ((Finset.range k).filter (fun i => T^[i] n % 2 = 1)).card := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have hs : odds (k + 1) n = odds k n + (if T^[k] n % 2 = 1 then 1 else 0) :=
      odds_succ_last k n
    rw [hs, Finset.range_add_one, Finset.filter_insert, ih]
    by_cases h : T^[k] n % 2 = 1
    · simp only [h, ↓reduceIte]
      rw [Finset.card_insert_of_notMem (by simp)]
    · simp only [h, ↓reduceIte, add_zero]

/-- **The energy cap.**  If the first `k` iterates of a positive integer are pairwise distinct,
the cube of the total stretch is at most `2 s + 1`, where `s` is the number of odd steps.  So
after `s` odd steps the `+1`s have multiplied the orbit by at most the cube root of `2 s + 1`,
whatever the starting point. -/
theorem totalStretch_cube_le {n : ℤ} (hn : 0 < n) {k : ℕ}
    (h : ∀ i j : ℕ, i < j → j < k → T^[i] n ≠ T^[j] n) :
    totalStretch k n ^ 3 ≤ 2 * (odds k n : ℚ) + 1 := by
  have hinj : Set.InjOn (fun i : ℕ => T^[i] n) (Finset.range k : Set ℕ) := by
    intro i hi j hj hij
    have hi' : i < k := Finset.mem_range.mp (Finset.mem_coe.mp hi)
    have hj' : j < k := Finset.mem_range.mp (Finset.mem_coe.mp hj)
    rcases Nat.lt_trichotomy i j with hlt | heq | hgt
    · exact absurd hij (h i j hlt hj')
    · exact heq
    · exact absurd hij.symm (h j i hgt hi')
  have hsub : ((Finset.range k).filter (fun i => T^[i] n % 2 = 1) : Set ℕ) ⊆
      (Finset.range k : Set ℕ) := Finset.coe_subset.mpr (Finset.filter_subset _ _)
  have hinjF := hinj.mono hsub
  have h1 : totalStretch k n =
      ∏ x ∈ ((Finset.range k).filter (fun i => T^[i] n % 2 = 1)).image (fun i => T^[i] n),
        (1 + 1 / (3 * (x : ℚ))) := by
    rw [Finset.prod_image (fun x hx y hy hxy => hinjF hx hy hxy), Finset.prod_filter]
    rfl
  have h2 : (((Finset.range k).filter (fun i => T^[i] n % 2 = 1)).image
      (fun i => T^[i] n)).card = odds k n := by
    rw [Finset.card_image_of_injOn hinjF, odds_eq_card]
  rw [h1, ← Finset.prod_pow, ← h2]
  apply prod_cube_le
  intro x hx
  obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hx
  exact ⟨iterate_pos hn i, (Finset.mem_filter.mp hi).2⟩

/-- **The energy cap, in integers.**  If the first `k` iterates of a positive `n` are pairwise
distinct, then `(2 ^ k * T^[k] n)³ ≤ (2 s + 1) * (3 ^ s * n)³`.  Together with
`three_pow_mul_le` (`3 ^ s * n ≤ 2 ^ k * T^[k] n`) this pins `T^[k] n` to its word-level value
`3 ^ s n / 2 ^ k` within the factor `(2 s + 1)^(1/3)`. -/
theorem iterate_cube_le {n : ℤ} (hn : 0 < n) {k : ℕ}
    (h : ∀ i j : ℕ, i < j → j < k → T^[i] n ≠ T^[j] n) :
    (2 ^ k * T^[k] n) ^ 3 ≤ (2 * (odds k n : ℤ) + 1) * (3 ^ odds k n * n) ^ 3 := by
  have e := prod_stretch_mul k n
  have hc := totalStretch_cube_le hn h
  have hpos : (0 : ℚ) ≤ ((3 : ℚ) ^ odds k n * (n : ℚ)) ^ 3 := by
    have : (0 : ℚ) < n := by exact_mod_cast hn
    positivity
  have key : ((2 : ℚ) ^ k * (T^[k] n : ℚ)) ^ 3
      ≤ (2 * (odds k n : ℚ) + 1) * ((3 : ℚ) ^ odds k n * (n : ℚ)) ^ 3 := by
    rw [← e]
    calc ((3 : ℚ) ^ odds k n * totalStretch k n * (n : ℚ)) ^ 3
        = totalStretch k n ^ 3 * ((3 : ℚ) ^ odds k n * (n : ℚ)) ^ 3 := by ring
      _ ≤ (2 * (odds k n : ℚ) + 1) * ((3 : ℚ) ^ odds k n * (n : ℚ)) ^ 3 :=
          mul_le_mul_of_nonneg_right hc hpos
  exact_mod_cast key

/-- The signed integer form reverses at `n = -1` (one step, one odd step: `-8 ≤ -81` fails).
This is only the sign: a cube of a negative number is negative.  In absolute value the bound
holds on the negative side, where no step stretches (`totalStretch_le_one_of_neg`).  So the cap
is not what separates `n` from `-n`. -/
theorem iterate_cube_le_fails_neg_one :
    ¬ (2 ^ 1 * T^[1] (-1)) ^ 3 ≤ (2 * (odds 1 (-1) : ℤ) + 1) * (3 ^ odds 1 (-1) * (-1)) ^ 3 := by
  decide

/-- On the negative side a step never stretches: the factor lies in `[0, 1]` (in fact in
`[2/3, 1]`). -/
theorem stretch_mem_of_neg {x : ℤ} (hx : x < 0) : 0 ≤ stretch x ∧ stretch x ≤ 1 := by
  by_cases h : x % 2 = 1
  · have hx' : (x : ℚ) ≤ -1 := by exact_mod_cast (by omega : x ≤ -1)
    have hy : 3 * (x : ℚ) < 0 := by linarith
    have e : stretch x = (3 * (x : ℚ) + 1) / (3 * (x : ℚ)) := by
      have hne : 3 * (x : ℚ) ≠ 0 := hy.ne
      simp only [stretch, h, ↓reduceIte]
      rw [eq_div_iff hne, add_mul, one_mul, one_div, inv_mul_cancel₀ hne]
    rw [e]
    exact ⟨div_nonneg_of_nonpos (by linarith) hy.le, (div_le_one_of_neg hy).mpr (by linarith)⟩
  · simp only [stretch, h, ↓reduceIte]
    exact ⟨zero_le_one, le_refl 1⟩

/-- **On the negative side the `+1`s remove size**: the total stretch is at most `1`.  (On the
positive side it is at least `1`: `one_le_totalStretch`.)  So the energy has the sign of `n`. -/
theorem totalStretch_le_one_of_neg {n : ℤ} (hn : n < 0) (k : ℕ) :
    0 ≤ totalStretch k n ∧ totalStretch k n ≤ 1 := by
  induction k with
  | zero => simp [totalStretch]
  | succ k ih =>
    have hs := stretch_mem_of_neg (iterate_neg hn k)
    have e : totalStretch (k + 1) n = totalStretch k n * stretch (T^[k] n) := by
      unfold totalStretch
      rw [Finset.prod_range_succ]
    rw [e]
    exact ⟨mul_nonneg ih.1 hs.1, by nlinarith [mul_nonneg (sub_nonneg.mpr ih.2) hs.1, hs.2]⟩

/-- **At `-1` each step removes exactly the fifth it was given**: the total stretch after `k`
steps is `(2/3) ^ k`.  With `3 ^ k * (2/3) ^ k = 2 ^ k` in the ledger, that is how `-1` stays
fixed.  The cap `totalStretch ^ 3 ≤ 2 s + 1` is no obstacle to this: it bounds from above. -/
theorem totalStretch_neg_one (k : ℕ) : totalStretch k (-1) = (2 / 3) ^ k := by
  have hfix : ∀ i : ℕ, T^[i] (-1) = -1 := fun i => Function.iterate_fixed (by decide) i
  have hs : stretch (-1) = 2 / 3 := by
    have h : (-1 : ℤ) % 2 = 1 := by decide
    simp only [stretch, h, ↓reduceIte]
    norm_num
  unfold totalStretch
  simp only [hfix, hs, Finset.prod_const, Finset.card_range]

/-- **A word drop with margin is a real drop.**  If the first `k` iterates of a positive `n` are
pairwise distinct and the parity word satisfies `(2 s + 1) * 27 ^ s < 8 ^ k`, that is
`3 ^ s / 2 ^ k < (2 s + 1)^(-1/3)`, then `T^[k] n < n`.  No lower bound on `n` is needed. -/
theorem drop_of_energy {n : ℤ} (hn : 0 < n) {k : ℕ}
    (h : ∀ i j : ℕ, i < j → j < k → T^[i] n ≠ T^[j] n)
    (hw : (2 * (odds k n : ℤ) + 1) * 27 ^ odds k n < 8 ^ k) : T^[k] n < n := by
  have hc := iterate_cube_le hn h
  have e27 : ((3 : ℤ) ^ odds k n) ^ 3 = 27 ^ odds k n := by
    rw [← pow_mul, mul_comm, pow_mul]; norm_num
  have e8 : ((2 : ℤ) ^ k) ^ 3 = 8 ^ k := by
    rw [← pow_mul, mul_comm, pow_mul]; norm_num
  have hn3 : 0 < n ^ 3 := by positivity
  have h1 : (2 ^ k * T^[k] n) ^ 3 < (2 ^ k * n) ^ 3 := by
    calc (2 ^ k * T^[k] n) ^ 3
        ≤ (2 * (odds k n : ℤ) + 1) * (3 ^ odds k n * n) ^ 3 := hc
      _ = (2 * (odds k n : ℤ) + 1) * 27 ^ odds k n * n ^ 3 := by rw [mul_pow, e27]; ring
      _ < 8 ^ k * n ^ 3 := mul_lt_mul_of_pos_right hw hn3
      _ = (2 ^ k * n) ^ 3 := by rw [mul_pow, e8]
  have h2 : 2 ^ k * T^[k] n < 2 ^ k * n :=
    lt_of_pow_lt_pow_left₀ 3 (by positivity) h1
  exact lt_of_mul_lt_mul_left h2 (by positivity)

/-! ### The conjecture, with the carry confined to the cycles -/

/-- Every parity word of an integer above `1` eventually drops with margin:
`(2 s + 1) * 27 ^ s < 8 ^ k` for some `k`.  Open.  It mentions only the number of odd steps. -/
def EnergyDrops : Prop :=
  ∀ n : ℤ, 1 < n → ∃ k : ℕ, (2 * (odds k n : ℤ) + 1) * 27 ^ odds k n < 8 ^ k

/-- The parity word of a concatenated run is the concatenation of the words. -/
theorem itin_add (j i : ℕ) (n : ℤ) : itin (j + i) n = itin j n ++ itin i (T^[j] n) := by
  induction j generalizing n with
  | zero => simp [itin]
  | succ j ih =>
    rw [Nat.succ_add, itin_succ, itin_succ, ih (T n), Function.iterate_succ_apply]
    rfl

/-- Odd steps add up along an orbit. -/
theorem odds_add (j i : ℕ) (n : ℤ) : odds (j + i) n = odds j n + odds i (T^[j] n) := by
  change ones (itin (j + i) n) = ones (itin j n) + ones (itin i (T^[j] n))
  rw [itin_add, ones_append]

/-- Around the trivial cycle, every second step is odd. -/
theorem odds_two_mul_one (t : ℕ) : odds (2 * t) 1 = t := by
  induction t with
  | zero => rfl
  | succ t ih =>
    have e : 2 * (t + 1) = 2 + 2 * t := by ring
    have h2 : T^[2] (1 : ℤ) = 1 := by decide
    have h1 : odds 2 (1 : ℤ) = 1 := by decide
    rw [e, odds_add, h2, ih, h1, add_comm]

/-- A linear function is eventually below a power of two.  (Elementary.) -/
theorem exists_linear_lt_two_pow (A c : ℕ) : ∃ t : ℕ, (2 * t + c) * A < 2 ^ t := by
  refine ⟨2 * (A * (c + 4) + 1), ?_⟩
  generalize hm : A * (c + 4) + 1 = m
  have hm1 : 1 ≤ m := by omega
  have h1 : m < 2 ^ m := Nat.lt_two_pow_self
  have h2 : (2 * (2 * m) + c) * A ≤ m * (A * (c + 4)) := by
    nlinarith [Nat.mul_le_mul_right (c * A) hm1]
  have h3 : m * (A * (c + 4)) < m * m := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  have h4 : m * m < 2 ^ m * 2 ^ m := Nat.mul_lt_mul'' h1 h1
  calc (2 * (2 * m) + c) * A ≤ m * (A * (c + 4)) := h2
    _ < m * m := h3
    _ < 2 ^ m * 2 ^ m := h4
    _ = 2 ^ (2 * m) := by rw [two_mul, pow_add]

/-- Going round the trivial cycle `t` more times eventually gives any margin. -/
theorem exists_energy_slack (a b : ℕ) :
    ∃ t : ℕ, (2 * (a + t) + 1) * 27 ^ (a + t) < 8 ^ (b + 2 * t) := by
  obtain ⟨t, ht⟩ := exists_linear_lt_two_pow (27 ^ a) (2 * a + 1)
  refine ⟨t, ?_⟩
  have h64 : 2 ^ t * 27 ^ t ≤ 64 ^ t := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left (by norm_num) t
  have h8 : 64 ^ t ≤ 8 ^ (b + 2 * t) := by
    have e : 8 ^ (b + 2 * t) = 8 ^ b * 64 ^ t := by
      rw [pow_add, pow_mul]; norm_num
    rw [e]
    exact Nat.le_mul_of_pos_left _ (by positivity)
  calc (2 * (a + t) + 1) * 27 ^ (a + t)
      = (2 * t + (2 * a + 1)) * 27 ^ a * 27 ^ t := by rw [pow_add]; ring
    _ < 2 ^ t * 27 ^ t := Nat.mul_lt_mul_of_pos_right ht (by positivity)
    _ ≤ 64 ^ t := h64
    _ ≤ 8 ^ (b + 2 * t) := h8

/-- The conjecture implies `EnergyDrops`: once an orbit is on `1 → 2 → 1`, each lap multiplies
the word's multiplier by `3/4`, which beats any polynomial margin.  (Elementary.) -/
theorem energyDrops_of_conjecture (h : Conjecture) : EnergyDrops := by
  intro n hn
  obtain ⟨j, hj⟩ := h n (by omega)
  obtain ⟨t, ht⟩ := exists_energy_slack (odds j n) j
  refine ⟨j + 2 * t, ?_⟩
  have e : odds (j + 2 * t) n = odds j n + t := by
    rw [odds_add, hj, odds_two_mul_one]
  rw [e]
  exact_mod_cast ht

/-- **No cycles, and every word drops with margin: then every integer above `1` drops.**  Either
the orbit repeats a value before step `k`, and then it is on a cycle, which must be the trivial
one; or it does not, and the energy cap turns the word drop into a real drop. -/
theorem drops_of_noCycle_of_energyDrops (hc : NoCycle) (he : EnergyDrops) : Drops := by
  intro n hn
  have hn0 : 0 < n := by omega
  obtain ⟨k, hk⟩ := he n hn
  by_cases hrep : ∃ i j : ℕ, i < j ∧ j < k ∧ T^[i] n = T^[j] n
  · obtain ⟨i, j, hij, _, heq⟩ := hrep
    obtain ⟨m, hm⟩ := reaches_one_of_repeat hc hn0 hij heq
    exact ⟨m, by omega⟩
  · refine ⟨k, drop_of_energy hn0 (fun i j hij hjk heq => hrep ⟨i, j, hij, hjk, heq⟩) hk⟩

/-- **The conjecture with the carry confined to the cycles.**  The Collatz conjecture holds if
and only if there is no nontrivial positive cycle and every parity word of an integer above `1`
eventually satisfies `(2 s + 1) * 27 ^ s < 8 ^ k`.  Compare `conjecture_iff_noCycle_and_bounded`:
`Bounded` speaks about the sizes of the iterates, the second half here only about how many of
the steps are odd.  Both halves are open; this proves neither. -/
theorem conjecture_iff_noCycle_and_energyDrops : Conjecture ↔ NoCycle ∧ EnergyDrops :=
  ⟨fun h => ⟨noCycle_of_conjecture h, energyDrops_of_conjecture h⟩,
   fun h => conjecture_of_drops (drops_of_noCycle_of_energyDrops h.1 h.2)⟩

/-! ### Boundedness from the words -/

/-- If an orbit takes the same value at steps `i < j`, every later value already occurs among the
first `j` steps. -/
theorem exists_lt_of_repeat {n : ℤ} {i j : ℕ} (hij : i < j) (heq : T^[i] n = T^[j] n) (k : ℕ) :
    ∃ l : ℕ, l < j ∧ T^[k] n = T^[l] n := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    rcases Nat.lt_or_ge k j with hk | hk
    · exact ⟨k, hk, rfl⟩
    · have e : T^[k] n = T^[k - j + i] n := by
        have h1 : T^[k] n = T^[k - j] (T^[j] n) := by
          rw [← Function.iterate_add_apply, Nat.sub_add_cancel hk]
        rw [h1, ← heq, ← Function.iterate_add_apply]
      obtain ⟨l, hl, hl'⟩ := ih (k - j + i) (by omega)
      exact ⟨l, hl, e.trans hl'⟩

/-- The words of every positive orbit stay within a constant of the margin:
`(2 s + 1) * 27 ^ s ≤ C * 8 ^ k` for all `k`.  Open.  It mentions only the number of odd steps. -/
def EnergyBounded : Prop :=
  ∀ n : ℤ, 0 < n → ∃ C : ℤ, ∀ k : ℕ, (2 * (odds k n : ℤ) + 1) * 27 ^ odds k n ≤ C * 8 ^ k

/-- **A bounded word gives a bounded orbit.**  If `(2 s + 1) * 27 ^ s ≤ C * 8 ^ k` along the
orbit of a positive `n`, the orbit is bounded: either it repeats a value, and is then eventually
periodic, or it never does, and the energy cap bounds every iterate by `C n³`. -/
theorem bounded_of_energyBounded (h : EnergyBounded) : Bounded := by
  intro n hn
  obtain ⟨C, hC⟩ := h n hn
  by_cases hrep : ∃ i j : ℕ, i < j ∧ T^[i] n = T^[j] n
  · obtain ⟨i, j, hij, heq⟩ := hrep
    obtain ⟨B, hB⟩ := exists_bound_initial (fun l => T^[l] n) j
    refine ⟨B, fun k => ?_⟩
    obtain ⟨l, hl, hl'⟩ := exists_lt_of_repeat hij heq k
    rw [hl']
    exact hB l hl.le
  · refine ⟨C * n ^ 3, fun k => ?_⟩
    have hdist : ∀ i j : ℕ, i < j → j < k → T^[i] n ≠ T^[j] n :=
      fun i j hij _ heq => hrep ⟨i, j, hij, heq⟩
    have hc := iterate_cube_le hn hdist
    have e27 : ((3 : ℤ) ^ odds k n) ^ 3 = 27 ^ odds k n := by
      rw [← pow_mul, mul_comm, pow_mul]; norm_num
    have e8 : ((2 : ℤ) ^ k) ^ 3 = 8 ^ k := by
      rw [← pow_mul, mul_comm, pow_mul]; norm_num
    have hx : 0 < T^[k] n := iterate_pos hn k
    have hn3 : 0 < n ^ 3 := by positivity
    have h8 : (0 : ℤ) < 8 ^ k := by positivity
    have h1 : 8 ^ k * (T^[k] n) ^ 3 ≤ 8 ^ k * (C * n ^ 3) := by
      calc 8 ^ k * (T^[k] n) ^ 3 = (2 ^ k * T^[k] n) ^ 3 := by rw [mul_pow, e8]
        _ ≤ (2 * (odds k n : ℤ) + 1) * (3 ^ odds k n * n) ^ 3 := hc
        _ = (2 * (odds k n : ℤ) + 1) * 27 ^ odds k n * n ^ 3 := by rw [mul_pow, e27]; ring
        _ ≤ C * 8 ^ k * n ^ 3 := mul_le_mul_of_nonneg_right (hC k) hn3.le
        _ = 8 ^ k * (C * n ^ 3) := by ring
    have h2 : (T^[k] n) ^ 3 ≤ C * n ^ 3 := le_of_mul_le_mul_left h1 h8
    have h3 : T^[k] n ≤ (T^[k] n) ^ 3 := by nlinarith [mul_pos hx hx]
    exact h3.trans h2

/-! ### The converse: a bounded orbit has bounded words -/

/-- A bounded positive orbit takes the same value twice.  (The pigeonhole principle.) -/
theorem exists_repeat_of_bounded {n : ℤ} (hn : 0 < n) {B : ℤ} (hB : ∀ k : ℕ, T^[k] n ≤ B) :
    ∃ i j : ℕ, i < j ∧ T^[i] n = T^[j] n := by
  have hmaps : Set.MapsTo (fun i : ℕ => T^[i] n)
      (Finset.range (B.toNat + 1)) (Finset.Icc (1 : ℤ) B) := by
    intro i _
    have hpos := iterate_pos hn i
    have h1 : (1 : ℤ) ≤ T^[i] n := by omega
    exact Finset.mem_coe.mpr (Finset.mem_Icc.mpr ⟨h1, hB i⟩)
  have hcard : (Finset.Icc (1 : ℤ) B).card < (Finset.range (B.toNat + 1)).card := by
    rw [Int.card_Icc, Finset.card_range]
    omega
  obtain ⟨i, _, j, _, hne, heq⟩ := Finset.exists_ne_map_eq_of_card_lt_of_maps_to hcard hmaps
  rcases Nat.lt_or_gt_of_ne hne with hlt | hlt
  · exact ⟨i, j, hlt, heq⟩
  · exact ⟨j, i, hlt, heq.symm⟩

/-- Odd steps over whole laps of a cycle. -/
theorem odds_mul_of_fixed {c : ℤ} {p : ℕ} (h : T^[p] c = c) (t : ℕ) :
    odds (p * t) c = t * odds p c := by
  induction t with
  | zero => rw [Nat.mul_zero, Nat.zero_mul]; rfl
  | succ t ih => rw [Nat.mul_succ, odds_add, iterate_mul_of_fixed h t, ih, Nat.succ_mul]

/-- Bernoulli's inequality in the form needed below: if `X < Y` then
`X ^ t * (X + t) ≤ X * Y ^ t`. -/
theorem pow_mul_add_le {X Y : ℕ} (h : X < Y) (t : ℕ) : X ^ t * (X + t) ≤ X * Y ^ t := by
  induction t with
  | zero => simp
  | succ t ih =>
    have hY : X + 1 ≤ Y := h
    have h1 : X ^ t ≤ Y ^ t := Nat.pow_le_pow_left h.le t
    calc X ^ (t + 1) * (X + (t + 1)) = X * (X ^ t * (X + t)) + X * X ^ t := by ring
      _ ≤ X * (X * Y ^ t) + X * Y ^ t :=
          Nat.add_le_add (Nat.mul_le_mul_left X ih) (Nat.mul_le_mul_left X h1)
      _ = X * (Y ^ t * (X + 1)) := by ring
      _ ≤ X * (Y ^ t * Y) := Nat.mul_le_mul_left X (Nat.mul_le_mul_left _ hY)
      _ = X * Y ^ (t + 1) := by rw [pow_succ]

/-- The arithmetic of going round a cycle `t` times: a margin that grows linearly in `t` is
beaten by the geometric decay `(X / Y) ^ t`. -/
theorem lap_bound {X Y : ℕ} (hX : 1 ≤ X) (hXY : X < Y) (a b D t s e w : ℕ)
    (h1 : 2 * s + 1 ≤ a + b * t) (h2 : 27 ^ s ≤ D * X ^ t) (h4 : Y ^ t ≤ w) :
    (2 * s + 1) * 27 ^ s ≤ ((a + b) * D * X + e) * w := by
  have h5 : a + b * t ≤ (a + b) * (X + t) := by
    nlinarith [Nat.mul_le_mul_left a hX, Nat.zero_le (a * t), Nat.zero_le (b * X)]
  have h3 := pow_mul_add_le hXY t
  calc (2 * s + 1) * 27 ^ s ≤ ((a + b) * (X + t)) * (D * X ^ t) :=
        Nat.mul_le_mul (h1.trans h5) h2
    _ = (a + b) * D * (X ^ t * (X + t)) := by ring
    _ ≤ (a + b) * D * (X * Y ^ t) := Nat.mul_le_mul_left _ h3
    _ ≤ (a + b) * D * (X * w) := Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ h4)
    _ = (a + b) * D * X * w := by ring
    _ ≤ ((a + b) * D * X + e) * w := Nat.mul_le_mul_right _ (Nat.le_add_right _ _)

/-- **A bounded orbit has bounded words.**  A bounded positive orbit runs into a cycle; on a
positive cycle `3 ^ σ < 2 ^ p` (`pos_cycle_sharp`), so each lap multiplies `27 ^ s / 8 ^ k` by a
fixed factor below `1`, which beats the linear growth of `2 s + 1`. -/
theorem energyBounded_of_bounded (hb : Bounded) : EnergyBounded := by
  intro n hn
  obtain ⟨B, hB⟩ := hb n hn
  obtain ⟨i, j, hij, heq⟩ := exists_repeat_of_bounded hn hB
  have hc0 : 0 < T^[i] n := iterate_pos hn i
  have hp : 0 < j - i := by omega
  have hfix : T^[j - i] (T^[i] n) = T^[i] n := by
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel hij.le]
    exact heq.symm
  have hsharp := pos_cycle_sharp hc0 hp hfix
  generalize j - i = p at hp hfix hsharp
  generalize hcdef : T^[i] n = c at hc0 hfix hsharp
  generalize hσ : odds p c = σ at hsharp
  have hXY : 27 ^ σ < 8 ^ p := by
    have h1 : (3 : ℕ) ^ σ < 2 ^ p := by exact_mod_cast hsharp
    have h2 := Nat.pow_lt_pow_left h1 (by norm_num : 3 ≠ 0)
    have e27 : ((3 : ℕ) ^ σ) ^ 3 = 27 ^ σ := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
    have e8 : ((2 : ℕ) ^ p) ^ 3 = 8 ^ p := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
    rwa [e27, e8] at h2
  have key : ∀ k : ℕ, (2 * odds k n + 1) * 27 ^ odds k n ≤
      ((2 * (odds i n + p) + 1 + 2 * σ) * 27 ^ (odds i n + p) * 27 ^ σ
        + (2 * i + 1) * 27 ^ i) * 8 ^ k := by
    intro k
    rcases Nat.lt_or_ge k i with hk | hk
    · have hs : odds k n ≤ i := (odds_le k n).trans hk.le
      have h1 : (2 * odds k n + 1) * 27 ^ odds k n ≤ (2 * i + 1) * 27 ^ i :=
        Nat.mul_le_mul (by omega) (Nat.pow_le_pow_right (by norm_num) hs)
      have h8 : 1 ≤ 8 ^ k := Nat.one_le_pow _ _ (by norm_num)
      calc (2 * odds k n + 1) * 27 ^ odds k n ≤ (2 * i + 1) * 27 ^ i := h1
        _ ≤ ((2 * (odds i n + p) + 1 + 2 * σ) * 27 ^ (odds i n + p) * 27 ^ σ
              + (2 * i + 1) * 27 ^ i) * 1 := by rw [Nat.mul_one]; exact Nat.le_add_left _ _
        _ ≤ _ := Nat.mul_le_mul_left _ h8
    · obtain ⟨m, rfl⟩ : ∃ m, k = i + m := ⟨k - i, by omega⟩
      have hr : m % p < p := Nat.mod_lt m hp
      have hρ : odds (m % p) c ≤ p := (odds_le _ _).trans hr.le
      have hs : odds (i + m) n = odds i n + (m / p * σ + odds (m % p) c) := by
        have e : odds m c = odds (p * (m / p) + m % p) c := by rw [Nat.div_add_mod]
        rw [odds_add, hcdef, e, odds_add, iterate_mul_of_fixed hfix, odds_mul_of_fixed hfix, hσ]
      apply lap_bound (Nat.one_le_pow _ _ (by norm_num)) hXY _ _ _ (m / p)
      · rw [hs]
        nlinarith [hρ]
      · rw [hs]
        have e : odds i n + (m / p * σ + odds (m % p) c)
            = (odds i n + odds (m % p) c) + σ * (m / p) := by ring
        rw [e, pow_add, pow_mul]
        exact Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by norm_num) (by omega))
      · rw [← pow_mul]
        have := Nat.mul_div_le m p
        exact Nat.pow_le_pow_right (by norm_num) (by omega)
  refine ⟨(((2 * (odds i n + p) + 1 + 2 * σ) * 27 ^ (odds i n + p) * 27 ^ σ
    + (2 * i + 1) * 27 ^ i : ℕ) : ℤ), fun k => ?_⟩
  exact_mod_cast key k

/-- **Boundedness is a statement about counts of odd steps.**  Every positive orbit is bounded
if and only if, along every positive orbit, `(2 s + 1) * 27 ^ s ≤ C * 8 ^ k` for some constant
`C`.  The left side speaks about the sizes of the iterates, the right side only about how many
of the first `k` steps are odd.  Both are open; this proves neither. -/
theorem bounded_iff_energyBounded : Bounded ↔ EnergyBounded :=
  ⟨energyBounded_of_bounded, bounded_of_energyBounded⟩

/-- The classical decomposition with the second half stated for words. -/
theorem conjecture_iff_noCycle_and_energyBounded : Conjecture ↔ NoCycle ∧ EnergyBounded := by
  rw [conjecture_iff_noCycle_and_bounded, bounded_iff_energyBounded]

/-! ### The energy in bits -/

/-- The energy of the first `k` steps, in bits: the base-2 logarithm of the total stretch. -/
noncomputable def energy (k : ℕ) (n : ℤ) : ℝ := Real.logb 2 (totalStretch k n : ℝ)

theorem energy_nonneg {n : ℤ} (hn : 0 < n) (k : ℕ) : 0 ≤ energy k n := by
  have h : (1 : ℝ) ≤ (totalStretch k n : ℝ) := by exact_mod_cast one_le_totalStretch hn k
  exact Real.logb_nonneg (by norm_num) h

/-- **The ledger, in bits.**  For a positive `n`,
`log₂ (T^[k] n) = log₂ n + (s · log₂ 3 - k) + energy`: the height changes by the word-level drift
plus the energy of the `+1`s, and by nothing else. -/
theorem logb_iterate {n : ℤ} (hn : 0 < n) (k : ℕ) :
    Real.logb 2 (T^[k] n : ℝ)
      = Real.logb 2 (n : ℝ) + ((odds k n : ℝ) * Real.logb 2 3 - k) + energy k n := by
  have e := prod_stretch_mul k n
  have e' : (3 : ℝ) ^ odds k n * (totalStretch k n : ℝ) * (n : ℝ) = 2 ^ k * (T^[k] n : ℝ) := by
    exact_mod_cast e
  have hP : (0 : ℝ) < (totalStretch k n : ℝ) := by exact_mod_cast totalStretch_pos hn k
  have hn' : (0 : ℝ) < (n : ℝ) := by exact_mod_cast hn
  have hT : (0 : ℝ) < (T^[k] n : ℝ) := by exact_mod_cast iterate_pos hn k
  have h3 : (0 : ℝ) < (3 : ℝ) ^ odds k n := by positivity
  have h2 : (0 : ℝ) < (2 : ℝ) ^ k := by positivity
  have hlog := congrArg (Real.logb 2) e'
  rw [Real.logb_mul (mul_pos h3 hP).ne' hn'.ne', Real.logb_mul h3.ne' hP.ne',
    Real.logb_mul h2.ne' hT.ne', Real.logb_pow, Real.logb_pow,
    Real.logb_self_eq_one (by norm_num)] at hlog
  unfold energy
  linarith

/-- **On a cycle the energy is the comma.**  A positive cycle with `k` steps and `s` odd steps
has energy exactly `k - s · log₂ 3`: the `+1`s must supply, to the last digit, the gap between
`s` twelfths and `k` octaves. -/
theorem energy_cycle {n : ℤ} (hn : 0 < n) {k : ℕ} (h : T^[k] n = n) :
    energy k n = k - (odds k n : ℝ) * Real.logb 2 3 := by
  have e := logb_iterate hn k
  rw [h] at e
  linarith

/-- **The energy cap, in bits.**  If the first `k` iterates of a positive `n` are pairwise
distinct, the energy is at most `log₂ (2 s + 1) / 3` bits. -/
theorem energy_le {n : ℤ} (hn : 0 < n) {k : ℕ}
    (h : ∀ i j : ℕ, i < j → j < k → T^[i] n ≠ T^[j] n) :
    energy k n ≤ Real.logb 2 (2 * (odds k n : ℝ) + 1) / 3 := by
  have hc := totalStretch_cube_le hn h
  have hc' : (totalStretch k n : ℝ) ^ 3 ≤ 2 * (odds k n : ℝ) + 1 := by exact_mod_cast hc
  have hP : (0 : ℝ) < (totalStretch k n : ℝ) := by exact_mod_cast totalStretch_pos hn k
  have hmono := Real.logb_le_logb_of_le (by norm_num : (1 : ℝ) < 2) (by positivity) hc'
  rw [Real.logb_pow] at hmono
  unfold energy
  push_cast at hmono
  linarith

/-! ### The shifted coordinate `n + 1` -/

/-- In the coordinate `n + 1` an odd step is a pure fifth: `T n + 1 = (3/2) (n + 1)`. -/
theorem T_add_one_of_odd {n : ℤ} (h : n % 2 = 1) : 2 * (T n + 1) = 3 * (n + 1) := by
  have := two_mul_T_odd h
  linarith

/-- In the coordinate `n + 1` the `+1` is paid at the halving step: `T n + 1 = ((n + 1) + 1)/2`. -/
theorem T_add_one_of_even {n : ℤ} (h : n % 2 = 0) : 2 * (T n + 1) = (n + 1) + 1 := by
  have := two_mul_T_even h
  linarith

/-- The stretch booked at the halving steps: `1 + 1/(x + 1)` at an even `x`, `1` at an odd `x`. -/
noncomputable def stretchEven (x : ℤ) : ℚ := if x % 2 = 1 then 1 else 1 + 1 / ((x : ℚ) + 1)

/-- **The second ledger.**  In the coordinate `n + 1` the odd steps are pure and the `+1`s are
booked at the even steps: `3 ^ s * (stretch at the even steps) * (n + 1) = 2 ^ k * (T^[k] n + 1)`,
for every integer `n`.  (Classical; the conjugate form `u ↦ 3u/2` or `(u + 1)/2`.) -/
theorem prod_stretchEven_mul (k : ℕ) (n : ℤ) :
    (3 : ℚ) ^ odds k n * (∏ i ∈ Finset.range k, stretchEven (T^[i] n)) * ((n : ℚ) + 1)
      = 2 ^ k * ((T^[k] n : ℚ) + 1) := by
  induction k with
  | zero => rw [Finset.prod_range_zero, odds_zero]; simp
  | succ k ih =>
    have hs : odds (k + 1) n = odds k n + (if T^[k] n % 2 = 1 then 1 else 0) :=
      odds_succ_last k n
    rw [Finset.prod_range_succ, Function.iterate_succ_apply', hs, pow_add, pow_succ]
    rcases Int.emod_two_eq_zero_or_one (T^[k] n) with h | h
    · have hne : ¬ T^[k] n % 2 = 1 := by omega
      have e : (2 : ℚ) * ((T (T^[k] n) : ℚ) + 1) = ((T^[k] n : ℚ) + 1) + 1 := by
        exact_mod_cast T_add_one_of_even h
      have hx : ((T^[k] n : ℚ) + 1) ≠ 0 := by
        have : T^[k] n + 1 ≠ 0 := by omega
        exact_mod_cast this
      have hmul : (1 + 1 / ((T^[k] n : ℚ) + 1)) * ((T^[k] n : ℚ) + 1)
          = (T^[k] n : ℚ) + 1 + 1 := by
        field_simp
      have hS : stretchEven (T^[k] n) = 1 + 1 / ((T^[k] n : ℚ) + 1) := by
        simp only [stretchEven, hne, ↓reduceIte]
      rw [hS]
      simp only [hne, ↓reduceIte, pow_zero, mul_one]
      linear_combination (1 + 1 / ((T^[k] n : ℚ) + 1)) * ih + 2 ^ k * hmul - 2 ^ k * e
    · have e : (2 : ℚ) * ((T (T^[k] n) : ℚ) + 1) = 3 * ((T^[k] n : ℚ) + 1) := by
        exact_mod_cast T_add_one_of_odd h
      have hS : stretchEven (T^[k] n) = 1 := by
        simp only [stretchEven, h, ↓reduceIte]
      rw [hS]
      simp only [h, ↓reduceIte, pow_one, mul_one]
      linear_combination 3 * ih - 2 ^ k * e

/-- **A run of fifths.**  If `n + 1 = 2 ^ a * m` then `T^[a] n + 1 = 3 ^ a * m`: `a` odd steps
turn the factor `2 ^ a` of `n + 1` into `3 ^ a` and leave the rest of `n + 1` alone. -/
theorem run_of_fifths {n m : ℤ} {a : ℕ} (h : n + 1 = 2 ^ a * m) : T^[a] n + 1 = 3 ^ a * m := by
  have e : n = 2 ^ a * m - 1 := by linarith
  rw [e, iterate_two_pow_mul_sub_one]
  ring

/-- The power of `2` in `n + 1` counts the odd steps queued up: if `2 ^ a` divides `n + 1`, the
first `a` steps from `n` are all odd. -/
theorem odds_of_two_pow_dvd_succ {a : ℕ} {n : ℤ} (h : (2 : ℤ) ^ a ∣ n + 1) : odds a n = a := by
  induction a generalizing n with
  | zero => rfl
  | succ a ih =>
    obtain ⟨q, hq⟩ := h
    have hodd : n % 2 = 1 := by
      have : n = 2 * (2 ^ a * q) - 1 := by rw [pow_succ] at hq; linarith
      omega
    have hT : (2 : ℤ) ^ a ∣ T n + 1 := by
      refine ⟨3 * q, ?_⟩
      have h1 := T_add_one_of_odd hodd
      rw [hq, pow_succ] at h1
      linarith
    have hs : odds (a + 1) n = odds a (T n) + 1 := odds_succ_odd hodd a
    rw [hs, ih hT]

end Collatz
