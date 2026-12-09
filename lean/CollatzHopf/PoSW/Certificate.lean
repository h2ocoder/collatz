import Mathlib

/-!
# The Certificate Theorem for the Terras map

`T n = n / 2` for even `n` and `(3 n + 1) / 2` for odd `n`, on all of `ℤ`.  The *itinerary*
`itin k n` is the list of the parities of `n, T n, …, T^{k-1} n` (`true` = odd).  For a bit list
`v` let `ones v` be its number of `true`s and define `cc v` by

  `cc [] = 0`,  `cc (b :: v) = (if b then 3 ^ ones v else 0) + 2 * cc v`,

i.e. `cc v = ∑_{j : v_j = 1} 3 ^ (number of ones after j) * 2 ^ j`.

**`certificate`.**
`3 ^ ones v * n + cc v = 2 ^ v.length * y ↔ itin v.length n = v ∧ T^[v.length] n = y`.

So a verifier that accepts the integer identity on the left has been shown the true `k`-step
itinerary of `n` and the true iterate `T^[k] n`, for *every* integer `n` (nothing here uses the
Collatz conjecture, positivity or termination).  Consequences proved below:

* `cc_append`, `compose` — the monoid rule `cc (v ++ w) = cc v * 3 ^ ones w + 2 ^ v.length * cc w`
  and the fact that certificates of consecutive segments compose (any split of an itinerary may
  be evaluated by a balanced product tree);
* `itin_eq_iff_modEq` — `itin k n = itin k m ↔ n ≡ m [ZMOD 2 ^ k]` (the Terras theorem);
* `exists_itin` — every bit list is the itinerary of some integer (so `ℤ/2^k → {0,1}^k` is a
  bijection);
* `itin_iff_dvd` — the residue class with itinerary `v` is the solution class of
  `3 ^ ones v * n + cc v ≡ 0 [ZMOD 2 ^ v.length]` (planted puzzles);
* `until_one` — if `T^[k] n = 1` then `3 ^ ones v * n + cc v = 2 ^ k`.
-/

namespace PoSW

/-- The Terras map on `ℤ`. -/
def T (n : ℤ) : ℤ := if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

/-- Parities of `n, T n, …, T^{k-1} n`. -/
def itin : ℕ → ℤ → List Bool
  | 0, _ => []
  | k + 1, n => decide (n % 2 = 1) :: itin k (T n)

/-- Number of `true`s. -/
def ones : List Bool → ℕ
  | [] => 0
  | b :: v => ones v + (if b then 1 else 0)

/-- The additive constant of the closed form `T^[k] n = (3 ^ ones v * n + cc v) / 2 ^ k`. -/
def cc : List Bool → ℤ
  | [] => 0
  | b :: v => (if b then (3 : ℤ) ^ ones v else 0) + 2 * cc v

/-- The verifier's predicate: the integer identity of the certificate theorem. -/
def Accepts (n : ℤ) (v : List Bool) (y : ℤ) : Prop :=
  3 ^ ones v * n + cc v = 2 ^ v.length * y

theorem T_even {n : ℤ} (h : n % 2 = 0) : T n = n / 2 := by simp [T, h]

theorem T_odd {n : ℤ} (h : n % 2 = 1) : T n = (3 * n + 1) / 2 := by simp [T, h]

theorem ones_eq_count (v : List Bool) : ones v = v.count true := by
  induction v with
  | nil => simp [ones]
  | cons b w ih => cases b <;> simp [ones, ih]

theorem ones_append (v w : List Bool) : ones (v ++ w) = ones v + ones w := by
  induction v with
  | nil => simp [ones]
  | cons b v ih =>
    simp only [List.cons_append, ones, ih]
    exact Nat.add_right_comm _ _ _

theorem length_itin (k : ℕ) (n : ℤ) : (itin k n).length = k := by
  induction k generalizing n with
  | zero => simp [itin]
  | succ k ih => simp [itin, ih]

theorem odd_three_pow (m : ℕ) : ((3 : ℤ) ^ m) % 2 = 1 := by
  have : Odd ((3 : ℤ) ^ m) := Odd.pow (by decide)
  exact Int.odd_iff.mp this

/-- One step, even case. -/
theorem key_false (P C Q n y : ℤ) (hP : P % 2 = 1) :
    P * n + 2 * C = Q * 2 * y ↔ n % 2 = 0 ∧ P * T n + C = Q * y := by
  constructor
  · intro h
    have hn : n % 2 = 0 := by
      by_contra hne
      obtain ⟨m, hm⟩ : ∃ m, n = 2 * m + 1 := ⟨n / 2, by omega⟩
      subst hm
      have e : P * (2 * m + 1) = 2 * (P * m) + P := by ring
      have e' : Q * 2 * y = 2 * (Q * y) := by ring
      omega
    refine ⟨hn, ?_⟩
    obtain ⟨m, hm⟩ : ∃ m, n = 2 * m := ⟨n / 2, by omega⟩
    subst hm
    rw [T_even hn]
    have e : P * (2 * m) = 2 * (P * m) := by ring
    have e' : Q * 2 * y = 2 * (Q * y) := by ring
    have e2 : 2 * m / 2 = m := by omega
    rw [e2]
    omega
  · rintro ⟨hn, h⟩
    obtain ⟨m, hm⟩ : ∃ m, n = 2 * m := ⟨n / 2, by omega⟩
    subst hm
    rw [T_even hn] at h
    have e : P * (2 * m) = 2 * (P * m) := by ring
    have e' : Q * 2 * y = 2 * (Q * y) := by ring
    have e2 : 2 * m / 2 = m := by omega
    rw [e2] at h
    omega

/-- One step, odd case. -/
theorem key_true (P C Q n y : ℤ) (hP : P % 2 = 1) :
    P * 3 * n + (P + 2 * C) = Q * 2 * y ↔ n % 2 = 1 ∧ P * T n + C = Q * y := by
  constructor
  · intro h
    have hn : n % 2 = 1 := by
      by_contra hne
      obtain ⟨m, hm⟩ : ∃ m, n = 2 * m := ⟨n / 2, by omega⟩
      subst hm
      have e : P * 3 * (2 * m) = 2 * (3 * (P * m)) := by ring
      have e' : Q * 2 * y = 2 * (Q * y) := by ring
      omega
    refine ⟨hn, ?_⟩
    obtain ⟨m, hm⟩ : ∃ m, n = 2 * m + 1 := ⟨n / 2, by omega⟩
    subst hm
    rw [T_odd hn]
    have e : P * 3 * (2 * m + 1) = 2 * (3 * (P * m)) + 3 * P := by ring
    have e' : Q * 2 * y = 2 * (Q * y) := by ring
    have e2 : (3 * (2 * m + 1) + 1) / 2 = 3 * m + 2 := by omega
    have e3 : P * (3 * m + 2) = 3 * (P * m) + 2 * P := by ring
    rw [e2, e3]
    omega
  · rintro ⟨hn, h⟩
    obtain ⟨m, hm⟩ : ∃ m, n = 2 * m + 1 := ⟨n / 2, by omega⟩
    subst hm
    rw [T_odd hn] at h
    have e : P * 3 * (2 * m + 1) = 2 * (3 * (P * m)) + 3 * P := by ring
    have e' : Q * 2 * y = 2 * (Q * y) := by ring
    have e2 : (3 * (2 * m + 1) + 1) / 2 = 3 * m + 2 := by omega
    have e3 : P * (3 * m + 2) = 3 * (P * m) + 2 * P := by ring
    rw [e2, e3] at h
    omega

/-- **Certificate theorem.**  The integer identity holds iff `v` is the `k`-step itinerary of `n`
and `y` is the `k`-th iterate. -/
theorem certificate (v : List Bool) :
    ∀ n y : ℤ, 3 ^ ones v * n + cc v = 2 ^ v.length * y ↔
      itin v.length n = v ∧ T^[v.length] n = y := by
  induction v with
  | nil =>
    intro n y
    simp [ones, cc, itin]
  | cons b w ih =>
    intro n y
    have hP := odd_three_pow (ones w)
    have hih := ih (T n) y
    rw [List.length_cons, Function.iterate_succ_apply, itin, List.cons.injEq, and_assoc, ← hih]
    cases b with
    | false =>
      have key := key_false ((3 : ℤ) ^ ones w) (cc w) (2 ^ w.length) n y hP
      have h2 : (¬ n % 2 = 1) ↔ n % 2 = 0 := by omega
      simpa [ones, cc, pow_succ, h2] using key
    | true =>
      have key := key_true ((3 : ℤ) ^ ones w) (cc w) (2 ^ w.length) n y hP
      simpa [ones, cc, pow_succ] using key

theorem accepts_iff (n : ℤ) (v : List Bool) (y : ℤ) :
    Accepts n v y ↔ itin v.length n = v ∧ T^[v.length] n = y :=
  certificate v n y

/-- Completeness: the true itinerary and iterate are accepted. -/
theorem accepts_true (k : ℕ) (n : ℤ) : Accepts n (itin k n) (T^[k] n) := by
  rw [accepts_iff, length_itin]
  exact ⟨rfl, rfl⟩

/-- Soundness (as a single statement): an accepted claim is the true one. -/
theorem accepts_sound {n : ℤ} {v : List Bool} {y : ℤ} (h : Accepts n v y) :
    y = T^[v.length] n ∧ itin v.length n = v := by
  have := (accepts_iff n v y).mp h
  exact ⟨this.2.symm, this.1⟩

/-! ### The monoid rule: segments compose -/

theorem cc_append (v w : List Bool) :
    cc (v ++ w) = cc v * 3 ^ ones w + 2 ^ v.length * cc w := by
  induction v with
  | nil => simp [cc]
  | cons b v ih =>
    cases b <;> simp [cc, ones_append, ih, pow_succ, pow_add] <;> ring

/-- Certificates of consecutive segments compose by concatenation of the itineraries. -/
theorem compose {n y z : ℤ} {v w : List Bool} (h₁ : Accepts n v y) (h₂ : Accepts y w z) :
    Accepts n (v ++ w) z := by
  unfold Accepts at *
  rw [ones_append, List.length_append, cc_append, pow_add, pow_add]
  have : (3 : ℤ) ^ ones w * (3 ^ ones v * n + cc v) + 2 ^ v.length * cc w =
      2 ^ v.length * (3 ^ ones w * y + cc w) := by
    rw [h₁]; ring
  rw [h₂] at this
  linear_combination this

/-! ### The Terras theorem and planted puzzles -/

theorem itin_eq_iff_modEq (k : ℕ) (n m : ℤ) :
    itin k n = itin k m ↔ n ≡ m [ZMOD 2 ^ k] := by
  have hcop : IsCoprime ((3 : ℤ) ^ ones (itin k n)) (2 ^ k) :=
    IsCoprime.pow (by norm_num : IsCoprime (3 : ℤ) 2)
  constructor
  · intro h
    have h1 := (accepts_true k n)
    have h2 := (accepts_true k m)
    rw [← h] at h2
    unfold Accepts at h1 h2
    rw [length_itin] at h1 h2
    have hd : (2 : ℤ) ^ k ∣ 3 ^ ones (itin k n) * (m - n) := by
      refine ⟨T^[k] m - T^[k] n, ?_⟩
      linear_combination h2 - h1
    have := hcop.symm.dvd_of_dvd_mul_left hd
    exact Int.modEq_iff_dvd.mpr this
  · intro h
    obtain ⟨t, ht⟩ := (Int.modEq_iff_dvd.mp h)
    have h1 := (accepts_true k n)
    unfold Accepts at h1
    rw [length_itin] at h1
    have h3 : Accepts m (itin k n) (T^[k] n + 3 ^ ones (itin k n) * t) := by
      unfold Accepts
      rw [length_itin]
      linear_combination h1 + (3 : ℤ) ^ ones (itin k n) * ht
    have := ((accepts_iff _ _ _).mp h3).1
    rw [length_itin] at this
    exact this.symm

/-- Every bit list is the itinerary of some integer. -/
theorem exists_itin (v : List Bool) : ∃ n : ℤ, itin v.length n = v := by
  have hcop : IsCoprime ((3 : ℤ) ^ ones v) (2 ^ v.length) :=
    IsCoprime.pow (by norm_num : IsCoprime (3 : ℤ) 2)
  obtain ⟨a, b, hab⟩ := hcop
  refine ⟨-a * cc v, ?_⟩
  have h : Accepts (-a * cc v) v (b * cc v) := by
    unfold Accepts
    linear_combination (-(cc v)) * hab
  exact ((accepts_iff _ _ _).mp h).1

/-- Planted puzzles: `n` has itinerary `v` iff `n` solves the congruence
`3 ^ ones v * n + cc v ≡ 0 (mod 2 ^ k)`. -/
theorem itin_iff_dvd (v : List Bool) (n : ℤ) :
    itin v.length n = v ↔ (2 : ℤ) ^ v.length ∣ 3 ^ ones v * n + cc v := by
  constructor
  · intro h
    have := accepts_true v.length n
    rw [h] at this
    unfold Accepts at this
    exact ⟨T^[v.length] n, this⟩
  · rintro ⟨y, hy⟩
    exact ((accepts_iff n v y).mp hy).1

/-- The "until 1" certificate: if the orbit reaches `1` after `k` steps then
`3 ^ ones v * n + cc v = 2 ^ k`, i.e. `n` is recovered from its itinerary. -/
theorem until_one {n : ℤ} {k : ℕ} (h : T^[k] n = 1) :
    3 ^ ones (itin k n) * n + cc (itin k n) = 2 ^ k := by
  have := accepts_true k n
  unfold Accepts at this
  rw [length_itin, h] at this
  simpa using this

/-- `-1` is the fixed point with all-odd itinerary (the identity holds on all of `ℤ`). -/
example : Accepts (-1) [true, true, true] (-1) := by
  unfold Accepts
  decide

end PoSW
