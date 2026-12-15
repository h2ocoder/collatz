import Collatz.Statement
import Collatz.Stopping

/-!
# Prime-orbit inverse fibers and lower-path certificates

Written on the research branch of 13 December 2026 by ChatGPT (Astra) without a Lean
toolchain. Compiled for the first time on 15 December 2026 (S25): every proof went
through unchanged; only spacing and four `<;>` were tidied for the linter. No `sorry`,
no added axioms. Part of the `Collatz` library and of `Collatz/Audit.lean` since then.

The underlying lower-path sieve is classical (Barina, 2025, §3.2–3.3).
This module expresses it using the existing PoSW certificate theorem.
The global coverage hypothesis is equivalent to Collatz, not a proof.
-/

namespace Collatz.PrimeOrbit

open PoSW

def ReachesOne (n : ℤ) : Prop := ∃ k : ℕ, T^[k] n = 1

def LowerMerge (n : ℤ) : Prop :=
  ∃ m : ℤ, 0 < m ∧ m < n ∧ ∃ k l : ℕ, T^[k] n = T^[l] m

theorem reachesOne_step_iff (n : ℤ) : ReachesOne (T n) ↔ ReachesOne n := by
  constructor
  · rintro ⟨k, hk⟩
    exact ⟨k + 1, by rw [Function.iterate_succ_apply]; exact hk⟩
  · rintro ⟨k, hk⟩
    cases k with
    | zero =>
      have hn : n = 1 := by simpa using hk
      subst n
      exact ⟨1, by decide⟩
    | succ k =>
      exact ⟨k, by rw [Function.iterate_succ_apply] at hk; exact hk⟩

theorem reachesOne_iterate_iff (n : ℤ) (k : ℕ) :
    ReachesOne (T^[k] n) ↔ ReachesOne n := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    exact (reachesOne_step_iff (T^[k] n)).trans ih

theorem reachesOne_of_meeting {n m : ℤ} {k l : ℕ}
    (h : T^[k] n = T^[l] m) (hm : ReachesOne m) : ReachesOne n := by
  apply (reachesOne_iterate_iff n k).mp
  rw [h]
  exact (reachesOne_iterate_iff m l).mpr hm

/-- Two certificates with the same endpoint certify a lower-path merger. -/
theorem lowerMerge_of_certificates {n m y : ℤ} (w v : List Bool)
    (hm : 0 < m) (hmn : m < n)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y) :
    LowerMerge n := by
  obtain ⟨_, h1⟩ := (certificate w n y).mp hw
  obtain ⟨_, h2⟩ := (certificate v m y).mp hv
  exact ⟨m, hm, hmn, w.length, v.length, h1.trans h2.symm⟩

theorem lowerMerge_excludes_least_bad {n : ℤ}
    (h : LowerMerge n)
    (hsmall : ∀ m : ℤ, 0 < m → m < n → ReachesOne m) :
    ReachesOne n := by
  obtain ⟨m, hm, hmn, k, l, he⟩ := h
  exact reachesOne_of_meeting he (hsmall m hm hmn)

/-- Open: every n > 1 has a positive smaller start whose path meets its own. -/
def MergeCoverage : Prop := ∀ n : ℤ, 1 < n → LowerMerge n

theorem conjecture_iff_mergeCoverage : Conjecture ↔ MergeCoverage := by
  constructor
  · intro h n hn
    obtain ⟨k, hk⟩ := h n (by omega)
    exact ⟨1, by norm_num, hn, k, 0, by simpa using hk⟩
  · intro h
    have key : ∀ (b : ℕ) (n : ℤ), 0 < n → n ≤ b → ReachesOne n := by
      intro b
      induction b with
      | zero => intro n hn hb; omega
      | succ b ih =>
        intro n hn hb
        rcases eq_or_lt_of_le (show (1 : ℤ) ≤ n by omega) with h1 | h1
        · exact ⟨0, by simpa using h1.symm⟩
        · apply lowerMerge_excludes_least_bad (h n h1)
          intro m hm hmn
          exact ih m hm (by omega)
    intro n hn
    exact key n.toNat n hn (by omega)

/-- The self-observation congruence, without using division modulo q. -/
theorem self_observation {q n : ℤ} (k : ℕ) (hn : q ∣ n) :
    q ∣ ((2 : ℤ)^k * T^[k] n - carry k n) := by
  obtain ⟨r, hr⟩ := hn
  refine ⟨3 ^ odds k n * r, ?_⟩
  calc
    (2 : ℤ)^k * T^[k] n - carry k n = 3 ^ odds k n * n := by
      linarith [orbit_formula k n]
    _ = q * (3 ^ odds k n * r) := by rw [hr]; ring

/-- Generic finite-local landing law with explicit Bézout witnesses.
It applies to any q coprime to A and B that divides the carry c. -/
theorem dvd_landing_iff_dvd_start {A B c n d q : ℤ}
    (h : A * n + c = B * d) (hc : q ∣ c)
    (hA : ∃ u v : ℤ, u * A + v * q = 1)
    (hB : ∃ u v : ℤ, u * B + v * q = 1) :
    q ∣ d ↔ q ∣ n := by
  obtain ⟨z, hz⟩ := hc
  constructor
  · rintro ⟨t, ht⟩
    obtain ⟨u, v, huv⟩ := hA
    have he : A*n=q*(B*t-z) := by
      rw [hz, ht] at h
      linear_combination h
    refine ⟨u*(B*t-z)+v*n, ?_⟩
    calc
      n = (u*A+v*q)*n := by rw [huv, one_mul]
      _ = u*(A*n)+v*q*n := by ring
      _ = q*(u*(B*t-z)+v*n) := by rw [he]; ring
  · rintro ⟨t, ht⟩
    obtain ⟨u, v, huv⟩ := hB
    have he : B*d=q*(A*t+z) := by
      rw [hz, ht] at h
      linear_combination -h
    refine ⟨u*(A*t+z)+v*d, ?_⟩
    calc
      d = (u*B+v*q)*d := by rw [huv, one_mul]
      _ = u*(B*d)+v*q*d := by ring
      _ = q*(u*(A*t+z)+v*d) := by rw [he]; ring

/-- The three offsets cover all residues modulo 3, so at least one start is divisible by 3. -/
theorem packet_0_14_28_blocked (n : ℤ) :
    n % 3 = 0 ∨ (n+14) % 3 = 0 ∨ (n+28) % 3 = 0 := by omega

/-- Equal-depth example: 64t+15 and 64t+14 meet after six steps. -/
theorem lowerMerge_64t15 (t : ℤ) (ht : 0 ≤ t) :
    LowerMerge (64*t+15) := by
  apply lowerMerge_of_certificates (m := 64*t+14) (y := 81*t+20)
    [true,true,true,true,false,false] [false,true,true,true,false,true]
  · omega
  · omega
  · norm_num [ones, cc]
    ring
  · norm_num [ones, cc]
    ring

/-- Mixed-depth example: 16384t+4123 meets the one-step orbit of
13122t+3303 at 19683t+4955. The former has no coefficient drop in
its first fourteen steps, so this is stronger than forward-drop sieving. -/
theorem lowerMerge_16384t4123 (t : ℤ) (ht : 0 ≤ t) :
    LowerMerge (16384*t+4123) := by
  apply lowerMerge_of_certificates (m := 13122*t+3303) (y := 19683*t+4955)
    [true,true,false,true,true,true,true,true,false,true,false,true,false,false]
    [true]
  · omega
  · omega
  · norm_num [ones, cc]
    ring
  · norm_num [ones, cc]
    ring

/-! The exact inverse-fiber formulation: integrality plus two strict inequalities.
No primality assumptions, no conjectures about the distribution of residues. -/

def LowerInverseFiber (n : ℤ) (k : ℕ) (v : List Bool) : Prop :=
  let z := (2 : ℤ)^v.length * T^[k] n - cc v
  (3 : ℤ)^ones v ∣ z ∧ 0 < z ∧ z < (3 : ℤ)^ones v * n

theorem lowerMerge_iff_inverseFiber (n : ℤ) :
    LowerMerge n ↔ ∃ (k : ℕ) (v : List Bool), LowerInverseFiber n k v := by
  constructor
  · rintro ⟨m, hm, hmn, k, l, he⟩
    refine ⟨k, itin l m, ?_⟩
    unfold LowerInverseFiber
    dsimp only
    rw [length_itin, he]
    have hz : (2 : ℤ)^l * T^[l] m - cc (itin l m) =
        (3 : ℤ)^ones (itin l m) * m := by
      linarith [orbit_formula l m]
    rw [hz]
    have hp : (0 : ℤ) < 3^ones (itin l m) := by positivity
    exact ⟨⟨m, rfl⟩, mul_pos hp hm, mul_lt_mul_of_pos_left hmn hp⟩
  · rintro ⟨k, v, h⟩
    unfold LowerInverseFiber at h
    dsimp only at h
    obtain ⟨hdiv, hpos, hlt⟩ := h
    obtain ⟨m, hm⟩ := hdiv
    have hp : (0 : ℤ) < 3^ones v := by positivity
    rw [hm] at hpos hlt
    have hmpos : 0 < m := by
      by_contra hh
      have hnon := mul_nonpos_of_nonneg_of_nonpos hp.le (not_lt.mp hh)
      linarith
    have hmn : m < n := by
      by_contra hh
      have hnon := mul_le_mul_of_nonneg_left (not_lt.mp hh) hp.le
      linarith
    have hv : (3 : ℤ)^ones v * m + cc v = (2 : ℤ)^v.length * T^[k] n := by
      linarith
    exact ⟨m, hmpos, hmn, k, v.length,
      ((certificate v m (T^[k] n)).mp hv).2.symm⟩

/-- Precisely the remaining open global inverse-fiber coverage statement. -/
theorem conjecture_iff_inverseFiberCoverage :
    Conjecture ↔ ∀ n : ℤ, 1 < n → ∃ (k : ℕ) (v : List Bool), LowerInverseFiber n k v := by
  rw [conjecture_iff_mergeCoverage]
  constructor
  · intro h n hn
    exact (lowerMerge_iff_inverseFiber n).mp (h n hn)
  · intro h n hn
    exact (lowerMerge_iff_inverseFiber n).mpr (h n hn)

end Collatz.PrimeOrbit
