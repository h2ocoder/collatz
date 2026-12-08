import Mathlib
import MirrorMap.Basic

/-!
# The Fibonacci age law

`Aged q d e t m` says that `t` backward steps of the mirror map can be taken from `m`
(equivalently, `m` is in the image of the `t`-th iterate: `aged_iff_iterate`). The two backward
steps are

* **A**: `m = q j`, predecessor `2 j`;
* **B**: `m = q y + c` with `y` odd, predecessor `y` (so `m` is even).

Main results (Theorem 1 of the note):

* `no_BB`: step B is never followed by step B;
* `aged_mod`: whether `age(m) ≥ t` depends only on `m mod 2 q^t`;
* `age_law`: exactly `F_{t+3}` residues modulo `2 q^t` have `age ≥ t`.
-/

namespace MirrorMap

open Finset

variable {q d e : ℕ}

/-- One backward step applied to a predicate: `m` has a predecessor satisfying `p`. -/
def next (q d e : ℕ) (p : ℕ → Prop) (m : ℕ) : Prop :=
  (∃ j, m = q * j ∧ p (2 * j)) ∨ (∃ y, y % 2 = 1 ∧ m + e = q * y + d ∧ p y)

/-- `Aged q d e t m`: at least `t` backward steps can be taken from `m`. -/
def Aged (q d e : ℕ) : ℕ → ℕ → Prop
  | 0 => fun _ => True
  | t + 1 => next q d e (Aged q d e t)

theorem aged_succ (t : ℕ) : Aged q d e (t + 1) = next q d e (Aged q d e t) := rfl

/-- `Aged t` is the image of the `t`-th iterate of the mirror map. -/
theorem aged_iff_iterate (h : Params q d e) (t m : ℕ) :
    Aged q d e t m ↔ ∃ x, (G q d e)^[t] x = m := by
  induction t generalizing m with
  | zero => exact ⟨fun _ => ⟨m, rfl⟩, fun _ => trivial⟩
  | succ t ih =>
    rw [aged_succ]
    constructor
    · rintro (⟨j, rfl, hj⟩ | ⟨y, hy, hmy, hpy⟩)
      · obtain ⟨x, hx⟩ := (ih _).mp hj
        exact ⟨x, by rw [Function.iterate_succ_apply', hx, G_two_mul]⟩
      · obtain ⟨x, hx⟩ := (ih _).mp hpy
        refine ⟨x, ?_⟩
        rw [Function.iterate_succ_apply', hx]
        exact (G_eq_iff h).mpr (Or.inr ⟨hy, hmy⟩)
    · rintro ⟨x, hx⟩
      rw [Function.iterate_succ_apply'] at hx
      have hy : Aged q d e t ((G q d e)^[t] x) := (ih _).mpr ⟨x, rfl⟩
      rcases (G_eq_iff h).mp hx with ⟨h0, hm⟩ | ⟨h1, hm⟩
      · left
        refine ⟨(G q d e)^[t] x / 2, hm, ?_⟩
        have : 2 * ((G q d e)^[t] x / 2) = (G q d e)^[t] x := by omega
        rw [this]; exact hy
      · exact Or.inr ⟨_, h1, hm, hy⟩

/-- **Theorem 1(i), the forbidden factor.** A step B produces an odd predecessor, and step B can
only be applied to an even number: B never follows B. -/
theorem no_BB (h : Params q d e) {m y : ℕ} (hy : y % 2 = 1) (_hm : m + e = q * y + d) :
    ¬∃ y', y' % 2 = 1 ∧ y + e = q * y' + d := by
  rintro ⟨y', hy', hyy⟩
  have := odd_mul_odd h.odd hy'
  have := h.sign
  omega

/-- Step B applies only to even numbers. -/
theorem even_of_stepB (h : Params q d e) {m y : ℕ} (hy : y % 2 = 1) (hm : m + e = q * y + d) :
    m % 2 = 0 := by
  have := odd_mul_odd h.odd hy
  have := h.sign
  omega

/-! ### Periodicity -/

theorem next_period (h : Params q d e) {K : ℕ} (hK : K % 2 = 0) (p : ℕ → Prop)
    (hp : ∀ x, p (x + K) ↔ p x) (m : ℕ) :
    next q d e p (m + q * K) ↔ next q d e p m := by
  have hs := h.sign
  have hq3 := h.three_le
  unfold next
  constructor
  · rintro (⟨j, hj, hpj⟩ | ⟨y, hy, hmy, hpy⟩)
    · left
      have hjK : K ≤ j := by
        by_contra hc
        have h1 : j + 1 ≤ K := by omega
        have h2 : q * (j + 1) ≤ q * K := Nat.mul_le_mul (le_refl q) h1
        rw [mul_add, mul_one] at h2
        omega
      obtain ⟨j', rfl⟩ : ∃ j', j = j' + K := ⟨j - K, by omega⟩
      refine ⟨j', ?_, ?_⟩
      · rw [mul_add] at hj; omega
      · have h2 : 2 * (j' + K) = 2 * j' + K + K := by ring
        rw [h2] at hpj
        exact (hp _).mp ((hp _).mp hpj)
    · right
      have hyK : K ≤ y := by
        by_contra hc
        have h1 : y + 1 ≤ K := by omega
        have h2 : q * (y + 1) ≤ q * K := Nat.mul_le_mul (le_refl q) h1
        rw [mul_add, mul_one] at h2
        omega
      obtain ⟨y', rfl⟩ : ∃ y', y = y' + K := ⟨y - K, by omega⟩
      refine ⟨y', by omega, ?_, (hp _).mp hpy⟩
      rw [mul_add] at hmy; omega
  · rintro (⟨j, rfl, hpj⟩ | ⟨y, hy, hmy, hpy⟩)
    · left
      refine ⟨j + K, by ring, ?_⟩
      have h2 : 2 * (j + K) = 2 * j + K + K := by ring
      rw [h2]
      exact (hp _).mpr ((hp _).mpr hpj)
    · right
      refine ⟨y + K, by omega, ?_, (hp _).mpr hpy⟩
      rw [mul_add]; omega

/-- **Theorem 1(ii).** `age(m) ≥ t` is invariant under `m ↦ m + 2 q^t`. -/
theorem aged_add_period (h : Params q d e) (t : ℕ) :
    ∀ m, Aged q d e t (m + 2 * q ^ t) ↔ Aged q d e t m := by
  induction t with
  | zero => intro m; exact Iff.rfl
  | succ t ih =>
    intro m
    have h1 : 2 * q ^ (t + 1) = q * (2 * q ^ t) := by ring
    rw [h1, aged_succ]
    exact next_period h (by omega) _ ih m

/-- **Theorem 1(ii).** `age(m) ≥ t` depends only on `m mod 2 q^t`. -/
theorem aged_mod (h : Params q d e) (t m : ℕ) :
    Aged q d e t m ↔ Aged q d e t (m % (2 * q ^ t)) := by
  have hper : Function.Periodic (Aged q d e t) (2 * q ^ t) :=
    fun x => propext (aged_add_period h t x)
  rw [hper.map_mod_nat]

/-! ### Counting lemmas -/

section Counting

open Classical

theorem card_odd_of_periodic {N : ℕ} (hN : N % 2 = 1) (p : ℕ → Prop)
    (hp : ∀ x, p (x + N) ↔ p x) :
    ((range (2 * N)).filter (fun j => j % 2 = 1 ∧ p j)).card = ((range N).filter p).card := by
  rw [card_filter, card_filter, two_mul, sum_range_add, ← sum_add_distrib]
  refine sum_congr rfl fun r _ => ?_
  have hpr : p (N + r) ↔ p r := by rw [add_comm]; exact hp r
  by_cases hr : p r
  · have hr' : p (N + r) := hpr.mpr hr
    simp only [hr, hr', and_true]
    split_ifs <;> omega
  · have hr' : ¬p (N + r) := fun x => hr (hpr.mp x)
    simp [hr, hr']

theorem card_even_of_periodic {N : ℕ} (hN : N % 2 = 1) (p : ℕ → Prop)
    (hp : ∀ x, p (x + N) ↔ p x) :
    ((range (2 * N)).filter (fun j => j % 2 = 0 ∧ p j)).card = ((range N).filter p).card := by
  rw [card_filter, card_filter, two_mul, sum_range_add, ← sum_add_distrib]
  refine sum_congr rfl fun r _ => ?_
  have hpr : p (N + r) ↔ p r := by rw [add_comm]; exact hp r
  by_cases hr : p r
  · have hr' : p (N + r) := hpr.mpr hr
    simp only [hr, hr', and_true]
    split_ifs <;> omega
  · have hr' : ¬p (N + r) := fun x => hr (hpr.mp x)
    simp [hr, hr']

theorem card_double (N : ℕ) (p : ℕ → Prop) :
    ((range N).filter (fun i => p (2 * i))).card =
      ((range (2 * N)).filter (fun j => j % 2 = 0 ∧ p j)).card := by
  refine card_bij (fun i _ => 2 * i) ?_ ?_ ?_
  · intro i hi
    simp only [mem_filter, mem_range] at hi ⊢
    exact ⟨by omega, by omega, hi.2⟩
  · intro a _ b _ hab
    have : 2 * a = 2 * b := hab
    omega
  · intro j hj
    simp only [mem_filter, mem_range] at hj
    have h2 : 2 * (j / 2) = j := by omega
    refine ⟨j / 2, ?_, h2⟩
    simp only [mem_filter, mem_range]
    exact ⟨by omega, by rw [h2]; exact hj.2.2⟩

theorem card_split (M : ℕ) (p : ℕ → Prop) :
    ((range M).filter p).card =
      ((range M).filter (fun j => j % 2 = 0 ∧ p j)).card +
        ((range M).filter (fun j => j % 2 = 1 ∧ p j)).card := by
  rw [card_filter, card_filter, card_filter, ← sum_add_distrib]
  refine sum_congr rfl fun r _ => ?_
  by_cases hr : p r
  · simp only [hr, and_true]
    split_ifs <;> omega
  · simp [hr]

theorem card_filter_or_disjoint (s : Finset ℕ) (A B : ℕ → Prop)
    (hAB : ∀ x, A x → B x → False) :
    (s.filter (fun x => A x ∨ B x)).card = (s.filter A).card + (s.filter B).card := by
  rw [card_filter, card_filter, card_filter, ← sum_add_distrib]
  refine sum_congr rfl fun r _ => ?_
  by_cases hA : A r <;> by_cases hB : B r
  · exact (hAB r hA hB).elim
  · simp [hA, hB]
  · simp [hA, hB]
  · simp [hA, hB]

/-- Odd members of the next level come from step A only, and correspond to the even members of
the current level. -/
theorem card_next_odd (h : Params q d e) {Q : ℕ} (hQ : Q % 2 = 1) (p : ℕ → Prop)
    (hp : ∀ x, p (x + 2 * Q) ↔ p x) :
    ((range (2 * (q * Q))).filter (fun m => m % 2 = 1 ∧ next q d e p m)).card =
      ((range Q).filter (fun r => p (2 * r))).card := by
  have hs := h.sign
  have hqpos := h.pos
  have hp' : ∀ x, (fun r => p (2 * r)) (x + Q) ↔ (fun r => p (2 * r)) x := by
    intro x
    have h2 : 2 * (x + Q) = 2 * x + 2 * Q := by ring
    change p (2 * (x + Q)) ↔ p (2 * x)
    rw [h2]; exact hp _
  refine Eq.trans ?_ (card_odd_of_periodic hQ (fun r => p (2 * r)) hp')
  symm
  refine card_bij (fun j _ => q * j) ?_ ?_ ?_
  · intro j hj
    simp only [mem_filter, mem_range] at hj ⊢
    obtain ⟨hj1, hj2, hj3⟩ := hj
    refine ⟨?_, odd_mul_odd h.odd hj2, Or.inl ⟨j, rfl, hj3⟩⟩
    have h1 : q * (j + 1) ≤ q * (2 * Q) := Nat.mul_le_mul (le_refl q) (by omega)
    have h2 : q * (2 * Q) = 2 * (q * Q) := by ring
    rw [mul_add, mul_one] at h1
    omega
  · intro a _ b _ hab
    exact Nat.eq_of_mul_eq_mul_left hqpos hab
  · intro m hm
    simp only [mem_filter, mem_range] at hm
    obtain ⟨hm1, hm2, hm3⟩ := hm
    rcases hm3 with ⟨j, rfl, hj⟩ | ⟨y, hy, hmy, _⟩
    · refine ⟨j, ?_, rfl⟩
      simp only [mem_filter, mem_range]
      refine ⟨?_, ?_, hj⟩
      · by_contra hc
        have h1 : q * (2 * Q) ≤ q * j := Nat.mul_le_mul (le_refl q) (by omega)
        have h2 : q * (2 * Q) = 2 * (q * Q) := by ring
        omega
      · rcases Nat.mod_two_eq_zero_or_one j with hj0 | hj1
        · have := mul_even (a := q) hj0; omega
        · exact hj1
    · exfalso
      have := odd_mul_odd h.odd hy
      omega

/-- Even members `2ρ` of the next level: step A contributes one per even member of the current
level, step B one per odd member. -/
theorem card_next_even (h : Params q d e) {Q : ℕ} (hQ : Q % 2 = 1) (p : ℕ → Prop)
    (hp : ∀ x, p (x + 2 * Q) ↔ p x) :
    ((range (q * Q)).filter (fun ρ => next q d e p (2 * ρ))).card =
      ((range Q).filter (fun r => p (2 * r))).card +
        ((range (2 * Q)).filter (fun y => y % 2 = 1 ∧ p y)).card := by
  have hs := h.sign
  have hqpos := h.pos
  have hq3 := h.three_le
  have hq2 : 2 ≤ q := by omega
  have hdisj : ∀ ρ, (∃ j, 2 * ρ = q * j ∧ p (2 * j)) →
      (∃ y, y % 2 = 1 ∧ 2 * ρ + e = q * y + d ∧ p y) → False := by
    rintro ρ ⟨j, hj, _⟩ ⟨y, _, hy, _⟩
    rcases hs with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact mul_ne_mul_add_one hq2 j y (by omega)
    · exact mul_ne_mul_add_one hq2 y j (by omega)
  have e1 : (range (q * Q)).filter (fun ρ => next q d e p (2 * ρ)) =
      (range (q * Q)).filter (fun ρ => (∃ j, 2 * ρ = q * j ∧ p (2 * j)) ∨
        (∃ y, y % 2 = 1 ∧ 2 * ρ + e = q * y + d ∧ p y)) := by
    ext ρ; rw [mem_filter, mem_filter]; exact Iff.rfl
  rw [e1, card_filter_or_disjoint _ _ _ hdisj]
  congr 1
  · -- step A
    have hp' : ∀ x, (fun r => p (2 * r)) (x + Q) ↔ (fun r => p (2 * r)) x := by
      intro x
      have h2 : 2 * (x + Q) = 2 * x + 2 * Q := by ring
      change p (2 * (x + Q)) ↔ p (2 * x)
      rw [h2]; exact hp _
    rw [← card_even_of_periodic hQ (fun r => p (2 * r)) hp',
      ← card_double Q (fun r => p (2 * r))]
    symm
    refine card_bij (fun i _ => q * i) ?_ ?_ ?_
    · intro i hi
      simp only [mem_filter, mem_range] at hi ⊢
      refine ⟨?_, 2 * i, by ring, hi.2⟩
      have h1 : q * (i + 1) ≤ q * Q := Nat.mul_le_mul (le_refl q) (by omega)
      rw [mul_add, mul_one] at h1
      omega
    · intro a _ b _ hab
      exact Nat.eq_of_mul_eq_mul_left hqpos hab
    · intro ρ hρ
      simp only [mem_filter, mem_range] at hρ
      obtain ⟨hρ1, j, hj, hpj⟩ := hρ
      have hj0 : j % 2 = 0 := by
        rcases Nat.mod_two_eq_zero_or_one j with hj0 | hj1
        · exact hj0
        · have := odd_mul_odd h.odd hj1; omega
      obtain ⟨i, rfl⟩ : ∃ i, j = 2 * i := ⟨j / 2, by omega⟩
      have h2 : q * (2 * i) = 2 * (q * i) := by ring
      have hρi : ρ = q * i := by omega
      refine ⟨i, ?_, hρi.symm⟩
      simp only [mem_filter, mem_range]
      refine ⟨?_, hpj⟩
      by_contra hc
      have h1 : q * Q ≤ q * i := Nat.mul_le_mul (le_refl q) (by omega)
      omega
  · -- step B
    symm
    refine card_bij (fun y _ => (q * y + d - e) / 2) ?_ ?_ ?_
    · intro y hy
      simp only [mem_filter, mem_range] at hy ⊢
      obtain ⟨hy1, hy2, hy3⟩ := hy
      have ho := odd_mul_odd h.odd hy2
      have h3 : 3 * y ≤ q * y := Nat.mul_le_mul hq3 (le_refl y)
      have h1 : q * (y + 1) ≤ q * (2 * Q) := Nat.mul_le_mul (le_refl q) (by omega)
      have h2 : q * (2 * Q) = 2 * (q * Q) := by ring
      rw [mul_add, mul_one] at h1
      refine ⟨by omega, y, hy2, by omega, hy3⟩
    · intro a ha b hb hab
      simp only [mem_filter, mem_range] at ha hb
      have hoa := odd_mul_odd h.odd ha.2.1
      have hob := odd_mul_odd h.odd hb.2.1
      have h3a : 3 * a ≤ q * a := Nat.mul_le_mul hq3 (le_refl a)
      have h3b : 3 * b ≤ q * b := Nat.mul_le_mul hq3 (le_refl b)
      have hab' : (q * a + d - e) / 2 = (q * b + d - e) / 2 := hab
      have : q * a = q * b := by omega
      exact Nat.eq_of_mul_eq_mul_left hqpos this
    · intro ρ hρ
      simp only [mem_filter, mem_range] at hρ
      obtain ⟨hρ1, y, hy, hρy, hpy⟩ := hρ
      refine ⟨y, ?_, by omega⟩
      simp only [mem_filter, mem_range]
      refine ⟨?_, hy, hpy⟩
      by_contra hc
      have h1 : q * (2 * Q) ≤ q * y := Nat.mul_le_mul (le_refl q) (by omega)
      have h2 : q * (2 * Q) = 2 * (q * Q) := by ring
      omega

/-! ### The count -/

/-- Number of even residues `2r` modulo `2 q^t` with `age ≥ t`. -/
noncomputable def cntE (q d e t : ℕ) : ℕ :=
  ((range (q ^ t)).filter (fun r => Aged q d e t (2 * r))).card

/-- Number of odd residues modulo `2 q^t` with `age ≥ t`. -/
noncomputable def cntO (q d e t : ℕ) : ℕ :=
  ((range (2 * q ^ t)).filter (fun y => y % 2 = 1 ∧ Aged q d e t y)).card

theorem cntE_succ (h : Params q d e) (t : ℕ) :
    cntE q d e (t + 1) = cntE q d e t + cntO q d e t := by
  unfold cntE cntO
  rw [pow_succ', aged_succ]
  exact card_next_even h (h.pow_odd t) _ (aged_add_period h t)

theorem cntO_succ (h : Params q d e) (t : ℕ) : cntO q d e (t + 1) = cntE q d e t := by
  unfold cntE cntO
  rw [pow_succ', aged_succ]
  exact card_next_odd h (h.pow_odd t) _ (aged_add_period h t)

theorem cntE_zero : cntE q d e 0 = 1 := by
  unfold cntE; simp [Aged]

theorem cntO_zero : cntO q d e 0 = 1 := by
  unfold cntO
  rw [pow_zero, mul_one]
  have h1 := card_odd_of_periodic (N := 1) (by norm_num) (Aged q d e 0) (fun _ => Iff.rfl)
  rw [mul_one] at h1
  exact h1.trans (by rw [card_filter]; simp [Aged])

theorem cnt_fib (h : Params q d e) (t : ℕ) :
    cntE q d e t = Nat.fib (t + 2) ∧ cntO q d e t = Nat.fib (t + 1) := by
  induction t with
  | zero => exact ⟨cntE_zero, cntO_zero⟩
  | succ t ih =>
    refine ⟨?_, ?_⟩
    · rw [cntE_succ h, ih.1, ih.2, Nat.fib_add_two (n := t + 1), add_comm]
    · rw [cntO_succ h, ih.1]

/-- **Theorem 1(iii), the Fibonacci age law.** Exactly `F_{t+3}` residues modulo `2 q^t` have
`age ≥ t`. Together with `aged_mod`, the set `{m : age(m) ≥ t}` is a union of `F_{t+3}` residue
classes modulo `2 q^t`. -/
theorem age_law (h : Params q d e) (t : ℕ) :
    ((range (2 * q ^ t)).filter (Aged q d e t)).card = Nat.fib (t + 3) := by
  rw [card_split, ← card_double]
  have hE : ((range (q ^ t)).filter (fun i => Aged q d e t (2 * i))).card = cntE q d e t := rfl
  have hO : ((range (2 * q ^ t)).filter (fun j => j % 2 = 1 ∧ Aged q d e t j)).card =
      cntO q d e t := rfl
  rw [hE, hO, (cnt_fib h t).1, (cnt_fib h t).2, Nat.fib_add_two (n := t + 1), add_comm]

/-- The age law stated for the image of the `t`-th iterate of the mirror map. -/
theorem age_law_iterate (h : Params q d e) (t : ℕ) :
    ((range (2 * q ^ t)).filter (fun m => ∃ x, (G q d e)^[t] x = m)).card = Nat.fib (t + 3) := by
  rw [← age_law h t]
  congr 1
  exact filter_congr fun m _ => (aged_iff_iterate h t m).symm

/-- Membership in the image of the `t`-th iterate depends only on the residue modulo `2 q^t`. -/
theorem iterate_range_mod (h : Params q d e) (t m : ℕ) :
    (∃ x, (G q d e)^[t] x = m) ↔ ∃ x, (G q d e)^[t] x = m % (2 * q ^ t) := by
  rw [← aged_iff_iterate h, ← aged_iff_iterate h]
  exact aged_mod h t m

end Counting

/-! ### The case `q = 3`, `c = -1` -/

/-- The mirror map proper: `m ↦ 3m - 1` (`m` odd), `m ↦ 3m/2` (`m` even). -/
def mirror (m : ℕ) : ℕ := G 3 0 1 m

theorem mirrorParams : Params 3 0 1 := ⟨by norm_num, le_refl 3, Or.inr ⟨rfl, rfl⟩⟩

theorem mirror_orbit_one :
    (List.range 8).map (fun k => mirror^[k] 1) = [1, 2, 3, 8, 12, 18, 27, 80] := by
  decide

open Classical in
/-- For the mirror map, `F_{t+3}` of the `2·3^t` residues modulo `2·3^t` have `age ≥ t`. -/
theorem mirror_age_law (t : ℕ) :
    ((range (2 * 3 ^ t)).filter (fun m => ∃ x, mirror^[t] x = m)).card = Nat.fib (t + 3) :=
  age_law_iterate mirrorParams t

end MirrorMap
