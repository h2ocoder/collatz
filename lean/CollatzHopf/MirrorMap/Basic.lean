import Mathlib

/-!
# The mirror map

For odd `q ≥ 3` and `c = ±1` the *mirror map* is

  `G(m) = q m + c` (`m` odd),  `G(m) = q m / 2` (`m` even).

For `q = 3`, `c = -1` it is what the `3x+1` map becomes on negative integers when the halving
step `n ↦ n/2` is replaced by `n ↦ n - |n/2|`.

To stay inside `ℕ` the sign `c` is encoded by a pair `(d, e)`: `(1, 0)` for `c = +1` and
`(0, 1)` for `c = -1`, so that the odd step is `m ↦ q m + d - e` and "`m' = q y + c`" reads
`m' + e = q y + d`.

This file: definition, elementary properties (Proposition 1 of the note) and the valuation
transfer (Proposition 2).
-/

namespace MirrorMap

/-- `q` is odd and at least `3`; `(d, e)` encodes the sign `c = d - e = ±1`. -/
structure Params (q d e : ℕ) : Prop where
  odd : q % 2 = 1
  three_le : 3 ≤ q
  sign : (d = 1 ∧ e = 0) ∨ (d = 0 ∧ e = 1)

/-- The mirror map `G_{q,c}` on natural numbers, with `c = d - e`. -/
def G (q d e m : ℕ) : ℕ := if m % 2 = 0 then q * (m / 2) else q * m + d - e

variable {q d e : ℕ}

theorem odd_mul_odd {a b : ℕ} (ha : a % 2 = 1) (hb : b % 2 = 1) : (a * b) % 2 = 1 := by
  rw [Nat.mul_mod, ha, hb]

theorem mul_even {a b : ℕ} (hb : b % 2 = 0) : (a * b) % 2 = 0 := by
  rw [Nat.mul_mod, hb]; simp

theorem mul_ne_mul_add_one (hq : 2 ≤ q) (x y : ℕ) : q * x ≠ q * y + 1 := by
  intro h
  have h1 : (q * x) % q = 0 := Nat.mul_mod_right q x
  have h2 : (q * y + 1) % q = 1 := by
    rw [Nat.mul_add_mod]; exact Nat.mod_eq_of_lt hq
  rw [h] at h1; omega

theorem Params.pos (h : Params q d e) : 0 < q := by have := h.three_le; omega

theorem Params.pow_odd (h : Params q d e) (t : ℕ) : q ^ t % 2 = 1 := by
  rw [Nat.pow_mod, h.odd]; simp

theorem G_even {m : ℕ} (hm : m % 2 = 0) : G q d e m = q * (m / 2) := by
  unfold G; rw [if_pos hm]

theorem G_odd {m : ℕ} (hm : m % 2 = 1) : G q d e m = q * m + d - e := by
  unfold G; rw [if_neg (by omega)]

theorem G_two_mul (k : ℕ) : G q d e (2 * k) = q * k := by
  rw [G_even (by omega)]; congr 1; omega

theorem G_zero : G q d e 0 = 0 := by simpa using G_two_mul (q := q) (d := d) (e := e) 0

/-- One forward step, without subtraction or division on the odd branch. -/
theorem G_eq_iff (h : Params q d e) {y m : ℕ} :
    G q d e y = m ↔ (y % 2 = 0 ∧ m = q * (y / 2)) ∨ (y % 2 = 1 ∧ m + e = q * y + d) := by
  have hs := h.sign
  rcases Nat.mod_two_eq_zero_or_one y with hy | hy
  · rw [G_even hy]
    constructor
    · intro h'; exact Or.inl ⟨hy, h'.symm⟩
    · rintro (⟨_, h'⟩ | ⟨h1, _⟩)
      · exact h'.symm
      · omega
  · rw [G_odd hy]
    have h3 : 3 * y ≤ q * y := Nat.mul_le_mul h.three_le (le_refl y)
    constructor
    · intro h'; right; refine ⟨hy, ?_⟩; omega
    · rintro (⟨h1, _⟩ | ⟨_, h'⟩)
      · omega
      · omega

/-- **Proposition 1(a).** The mirror map strictly increases every positive integer. -/
theorem lt_G (h : Params q d e) {m : ℕ} (hm : 0 < m) : m < G q d e m := by
  have hs := h.sign
  rcases Nat.mod_two_eq_zero_or_one m with h0 | h1
  · rw [G_even h0]
    have h3 : 3 * (m / 2) ≤ q * (m / 2) := Nat.mul_le_mul h.three_le (le_refl _)
    omega
  · rw [G_odd h1]
    have h3 : 3 * m ≤ q * m := Nat.mul_le_mul h.three_le (le_refl _)
    omega

/-- **Proposition 1(b).** The mirror map is injective. -/
theorem G_injective (h : Params q d e) : Function.Injective (G q d e) := by
  have hs := h.sign
  have hq2 : 2 ≤ q := by have := h.three_le; omega
  intro a b hab
  have h3a : 3 * a ≤ q * a := Nat.mul_le_mul h.three_le (le_refl _)
  have h3b : 3 * b ≤ q * b := Nat.mul_le_mul h.three_le (le_refl _)
  rcases Nat.mod_two_eq_zero_or_one a with ha | ha <;>
    rcases Nat.mod_two_eq_zero_or_one b with hb | hb
  · rw [G_even ha, G_even hb] at hab
    have := Nat.eq_of_mul_eq_mul_left h.pos hab
    omega
  · rw [G_even ha, G_odd hb] at hab
    exfalso
    rcases hs with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact mul_ne_mul_add_one hq2 (a / 2) b (by omega)
    · exact mul_ne_mul_add_one hq2 b (a / 2) (by omega)
  · rw [G_odd ha, G_even hb] at hab
    exfalso
    rcases hs with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact mul_ne_mul_add_one hq2 (b / 2) a (by omega)
    · exact mul_ne_mul_add_one hq2 a (b / 2) (by omega)
  · rw [G_odd ha, G_odd hb] at hab
    have : q * a = q * b := by omega
    exact Nat.eq_of_mul_eq_mul_left h.pos this

/-- **Proposition 1(c).** The image of the mirror map is the set of multiples of `q` together
with the even numbers congruent to `c` modulo `q`. (`(m + e) % q = d` says `m ≡ c (mod q)`.) -/
theorem range_G (h : Params q d e) (m : ℕ) :
    (∃ x, G q d e x = m) ↔ q ∣ m ∨ (m % 2 = 0 ∧ (m + e) % q = d) := by
  have hs := h.sign
  have hq3 := h.three_le
  constructor
  · rintro ⟨x, hx⟩
    rcases (G_eq_iff h).mp hx with ⟨_, hm⟩ | ⟨hx1, hm⟩
    · exact Or.inl ⟨x / 2, hm⟩
    · right
      have ho := odd_mul_odd h.odd hx1
      refine ⟨by omega, ?_⟩
      rw [hm, Nat.mul_add_mod]
      exact Nat.mod_eq_of_lt (by omega)
  · rintro (⟨k, rfl⟩ | ⟨hm0, hmq⟩)
    · exact ⟨2 * k, G_two_mul k⟩
    · have hdiv : q * ((m + e) / q) + (m + e) % q = m + e := Nat.div_add_mod (m + e) q
      rw [hmq] at hdiv
      have hy : (m + e) / q % 2 = 1 := by
        rcases Nat.mod_two_eq_zero_or_one ((m + e) / q) with h0 | h1
        · have := mul_even (a := q) h0; omega
        · exact h1
      exact ⟨(m + e) / q, (G_eq_iff h).mpr (Or.inr ⟨hy, hdiv.symm⟩)⟩

/-- Iterating on an even number: each even step exchanges one factor `2` for one factor `q`. -/
theorem iterate_two_pow_mul (a u : ℕ) : (G q d e)^[a] (2 ^ a * u) = q ^ a * u := by
  induction a generalizing u with
  | zero => simp
  | succ a ih =>
    rw [Function.iterate_succ_apply]
    have h1 : 2 ^ (a + 1) * u = 2 * (2 ^ a * u) := by ring
    rw [h1, G_two_mul]
    have h2 : q * (2 ^ a * u) = 2 ^ a * (q * u) := by ring
    rw [h2, ih]; ring

/-- **Proposition 2 (valuation transfer).** If `b` is odd and `q b + c = 2^a u`, then the
orbit of `b` reaches `q^a u` after `a + 1` steps, and `u` is prime to `q`. So the power of `2`
that the Syracuse map discards is retained by the mirror map as a power of `q`. -/
theorem valuation_transfer (h : Params q d e) {b a u : ℕ} (hb : b % 2 = 1)
    (hu : q * b + d = 2 ^ a * u + e) :
    (G q d e)^[a + 1] b = q ^ a * u ∧ Nat.Coprime u q := by
  have hs := h.sign
  have h3 : 3 * b ≤ q * b := Nat.mul_le_mul h.three_le (le_refl _)
  constructor
  · rw [Function.iterate_succ_apply, G_odd hb]
    have : q * b + d - e = 2 ^ a * u := by omega
    rw [this, iterate_two_pow_mul]
  · have hg1 : Nat.gcd u q ∣ q * b := Dvd.dvd.mul_right (Nat.gcd_dvd_right u q) b
    have hg2 : Nat.gcd u q ∣ 2 ^ a * u := Dvd.dvd.mul_left (Nat.gcd_dvd_left u q) _
    have hone : Nat.gcd u q ∣ 1 := by
      rcases hs with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
      · have h' : q * b + 1 = 2 ^ a * u := by omega
        exact (Nat.dvd_add_right hg1).mp (h' ▸ hg2)
      · have h' : 2 ^ a * u + 1 = q * b := by omega
        exact (Nat.dvd_add_right hg2).mp (h' ▸ hg1)
    exact Nat.dvd_one.mp hone

end MirrorMap
