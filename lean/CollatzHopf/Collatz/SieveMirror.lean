import Collatz.PrimeOrbit
import Collatz.Barriers

/-!
# Where the sign shows in the lower-path sieve

Companion to `research/orbits-on-spec-z/The Sign in the Sieve.md` (S25), which continues
`Collatz/PrimeOrbit.lean` (S22).

Two starts `n` and `m` whose paths reach the same `y`, along words `w` and `v`, satisfy one
exact relation (`certificates_relation`).  From it:

* **steep certificates do not see the sign** (`steep_abs_lt`): if the path of `m` is steeper
  than the path of `n`, then `m` is smaller in size than `n` once `n` is larger in size than
  the constant term, for negative `n` exactly as for positive `n`; and above that height `m`
  has the sign of `n` (`steep_pos`, `steep_neg`).  This is the size half of lemma 1 of the
  note; the whole-number half, lemma 2 and the theorem are proved on paper there;
* **a tie is decided by the carries** (`tie_lt_iff`): with equal lengths and equal numbers of
  odd steps, the start with the larger carry is the smaller integer.  For positive starts
  that is the smaller one in size, for negative starts the larger one in size
  (`tie_abs_pos`, `tie_abs_neg`).

`3x - 1` on the positive integers is `T` on the negative integers (`Collatz.Tm_iterate`).
There some starts have no smaller partner at all: no start smaller in size than `-5` has a
path that meets the path of `-5` (`not_sizeMerge_neg_five`).  The two facts are put side by
side in `steep_two_sided_and_neg_five_alone`.

What the sieve aims at is coverage above a bound.  `reaches_of_coverage_on` turns coverage
above `N` on a set of starts, plus a check of the starts up to `N`, into "every orbit enters
`P`", for any set `P` that the map carries into itself.  It is used twice: for all non-zero
starts at once (`reaches_of_sizeCoverage`) and for the negative starts alone
(`reaches_of_sizeCoverage_neg`, the side of `3x - 1`).  The positive side with `P` the loop
of `1` is `conjecture_of_coverage_above`, which has the same shape and its own induction, in
the terms of `PrimeOrbit`.  Coverage above a bound is not proved here for either side.

Two words that have not dropped and that tie at depth 34: `wHigh` and `wLow`
(`wHigh_wLow_survivors`, `tie34_words`, `tie34_meet`).  The same pair gives a smaller partner
to one word on the positive side (`tie34_pos`) and to the other word on the negative side
(`tie34_neg`).  That no two such words tie at a smaller depth is a computation of S8 and S25
and is not formalized here.

Nothing here proves the conjecture, `NoCycle` or `Bounded`.
-/

namespace Collatz.LowerPath

open PoSW Collatz.PrimeOrbit

/-- Two starts with a common endpoint: the exact relation between them. -/
theorem certificates_relation {n m y : ℤ} (w v : List Bool)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y) :
    2 ^ w.length * 3 ^ ones v * m =
      2 ^ v.length * 3 ^ ones w * n + (2 ^ v.length * cc w - 2 ^ w.length * cc v) := by
  linear_combination (2 : ℤ) ^ w.length * hv - (2 : ℤ) ^ v.length * hw

/-- **Steep certificates do not see the sign.**  If the path of `m` is steeper than the path
of `n` and `n` is larger in size than the constant term, then `m` is smaller in size than
`n`.  The statement is about absolute values and holds on both sides of zero. -/
theorem steep_abs_lt {n m y : ℤ} (w v : List Bool)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hs : (2 : ℤ) ^ v.length * 3 ^ ones w < 2 ^ w.length * 3 ^ ones v)
    (hbig : |2 ^ v.length * cc w - 2 ^ w.length * cc v| < |n|) :
    |m| < |n| := by
  have hrel := certificates_relation w v hw hv
  have hQ : (0 : ℤ) < 2 ^ v.length * 3 ^ ones w := by positivity
  have hP : (0 : ℤ) < 2 ^ w.length * 3 ^ ones v := by positivity
  have h1 : 2 ^ w.length * 3 ^ ones v * |m| =
      |2 ^ v.length * 3 ^ ones w * n + (2 ^ v.length * cc w - 2 ^ w.length * cc v)| := by
    rw [← hrel, abs_mul, abs_of_pos hP]
  have h2 : |2 ^ v.length * 3 ^ ones w * n + (2 ^ v.length * cc w - 2 ^ w.length * cc v)| ≤
      2 ^ v.length * 3 ^ ones w * |n| + |2 ^ v.length * cc w - 2 ^ w.length * cc v| := by
    calc |2 ^ v.length * 3 ^ ones w * n + (2 ^ v.length * cc w - 2 ^ w.length * cc v)|
        ≤ |2 ^ v.length * 3 ^ ones w * n| + |2 ^ v.length * cc w - 2 ^ w.length * cc v| :=
          abs_add_le _ _
      _ = 2 ^ v.length * 3 ^ ones w * |n| + |2 ^ v.length * cc w - 2 ^ w.length * cc v| := by
          rw [abs_mul, abs_of_pos hQ]
  have h3 : (2 ^ v.length * 3 ^ ones w + 1) * |n| ≤ 2 ^ w.length * 3 ^ ones v * |n| :=
    mul_le_mul_of_nonneg_right (Int.add_one_le_iff.mpr hs) (abs_nonneg n)
  have h4 : 2 ^ w.length * 3 ^ ones v * |m| < 2 ^ w.length * 3 ^ ones v * |n| := by
    nlinarith
  exact lt_of_mul_lt_mul_left h4 hP.le

/-- Above the constant term a partner of a positive start is positive.  The bound is more than
is needed, since the map keeps the sign (`partner_neg`); this proof uses only the relation
between the two starts and no steps of the map. -/
theorem steep_pos {n m y : ℤ} (w v : List Bool)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hbig : |2 ^ v.length * cc w - 2 ^ w.length * cc v| < n) : 0 < m := by
  have hrel := certificates_relation w v hw hv
  have hQ : (0 : ℤ) < 2 ^ v.length * 3 ^ ones w := by positivity
  have hP : (0 : ℤ) < 2 ^ w.length * 3 ^ ones v := by positivity
  have hQ1 : (1 : ℤ) ≤ 2 ^ v.length * 3 ^ ones w := by
    have := Int.add_one_le_iff.mpr hQ
    linarith
  have hn : 0 < n := lt_of_le_of_lt (abs_nonneg _) hbig
  have hD := (abs_lt.mp hbig).1
  have h1 : n ≤ 2 ^ v.length * 3 ^ ones w * n := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hQ1) hn.le]
  have h2 : 0 < 2 ^ w.length * 3 ^ ones v * m := by
    rw [hrel]
    linarith
  by_contra hm
  have h3 : 2 ^ w.length * 3 ^ ones v * m ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos hP.le (not_lt.mp hm)
  linarith

/-- Above the constant term a partner of a negative start is negative. -/
theorem steep_neg {n m y : ℤ} (w v : List Bool)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hbig : |2 ^ v.length * cc w - 2 ^ w.length * cc v| < -n) : m < 0 := by
  have hrel := certificates_relation w v hw hv
  have hQ : (0 : ℤ) < 2 ^ v.length * 3 ^ ones w := by positivity
  have hP : (0 : ℤ) < 2 ^ w.length * 3 ^ ones v := by positivity
  have hQ1 : (1 : ℤ) ≤ 2 ^ v.length * 3 ^ ones w := by
    have := Int.add_one_le_iff.mpr hQ
    linarith
  have hn : 0 < -n := lt_of_le_of_lt (abs_nonneg _) hbig
  have hD := (abs_lt.mp hbig).2
  have h1 : 2 ^ v.length * 3 ^ ones w * n ≤ n := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hQ1) hn.le]
  have h2 : 2 ^ w.length * 3 ^ ones v * m < 0 := by
    rw [hrel]
    linarith
  by_contra hm
  have h3 : 0 ≤ 2 ^ w.length * 3 ^ ones v * m := mul_nonneg hP.le (not_lt.mp hm)
  linarith

/-- **Carry order.**  Same length, same number of odd steps, same endpoint: the start with
the larger carry is the smaller integer.  No bound on the height is needed. -/
theorem tie_lt_iff {n m y : ℤ} (w v : List Bool)
    (hl : w.length = v.length) (ho : ones w = ones v)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y) :
    m < n ↔ cc w < cc v := by
  rw [hl, ho] at hw
  have h : (3 : ℤ) ^ ones v * (n - m) = cc v - cc w := by linear_combination hw - hv
  have hp : (0 : ℤ) < 3 ^ ones v := by positivity
  constructor
  · intro hmn
    have hpos : 0 < (3 : ℤ) ^ ones v * (n - m) := mul_pos hp (by linarith)
    linarith
  · intro hc
    by_contra hh
    have hnon : (3 : ℤ) ^ ones v * (n - m) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos hp.le (by linarith)
    linarith

/-- On the positive side the start with the larger carry is the smaller one in size. -/
theorem tie_abs_pos {n m y : ℤ} (w v : List Bool)
    (hl : w.length = v.length) (ho : ones w = ones v)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hm : 0 < m) (hc : cc w < cc v) : |m| < |n| := by
  have hmn : m < n := (tie_lt_iff w v hl ho hw hv).mpr hc
  rw [abs_of_pos hm, abs_of_pos (by linarith)]
  exact hmn

/-- On the negative side the start with the larger carry is the larger one in size. -/
theorem tie_abs_neg {n m y : ℤ} (w v : List Bool)
    (hl : w.length = v.length) (ho : ones w = ones v)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hn : n < 0) (hc : cc w < cc v) : |n| < |m| := by
  have hmn : m < n := (tie_lt_iff w v hl ho hw hv).mpr hc
  rw [abs_of_neg hn, abs_of_neg (by linarith)]
  linarith

/-- A positive tie gives a lower merge in the sense of `PrimeOrbit`. -/
theorem lowerMerge_of_tie {n m y : ℤ} (w v : List Bool)
    (hl : w.length = v.length) (ho : ones w = ones v)
    (hw : 3 ^ ones w * n + cc w = 2 ^ w.length * y)
    (hv : 3 ^ ones v * m + cc v = 2 ^ v.length * y)
    (hm : 0 < m) (hc : cc w < cc v) : LowerMerge n :=
  lowerMerge_of_certificates w v hm ((tie_lt_iff w v hl ho hw hv).mpr hc) hw hv

/-! ### The same question on both sides of zero -/

/-- A start smaller in size, and not `0`, whose path meets the path of `n`. -/
def SizeMerge (n : ℤ) : Prop :=
  ∃ m : ℤ, m ≠ 0 ∧ |m| < |n| ∧ ∃ k l : ℕ, T^[k] n = T^[l] m

/-- On the positive side this is the lower merge of `PrimeOrbit`. -/
theorem sizeMerge_iff_lowerMerge {n : ℤ} (hn : 0 < n) : SizeMerge n ↔ LowerMerge n := by
  constructor
  · rintro ⟨m, hm0, hlt, k, l, he⟩
    rw [abs_of_pos hn] at hlt
    rcases lt_or_gt_of_ne hm0 with hneg | hpos
    · have h1 := iterate_neg hneg l
      have h2 := iterate_pos hn k
      rw [he] at h2
      linarith
    · rw [abs_of_pos hpos] at hlt
      exact ⟨m, hpos, hlt, k, l, he⟩
  · rintro ⟨m, hm, hmn, k, l, he⟩
    refine ⟨m, hm.ne', ?_, k, l, he⟩
    rw [abs_of_pos hm, abs_of_pos hn]
    exact hmn

theorem orbit_neg_five (k : ℕ) :
    T^[k] (-5) = -5 ∨ T^[k] (-5) = -7 ∨ T^[k] (-5) = -10 := by
  induction k with
  | zero => left; rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    rcases ih with e | e | e <;> rw [e]
    · right; left; decide
    · right; right; decide
    · left; decide

theorem orbit_small_neg {m : ℤ} (h1 : -4 ≤ m) (h2 : m ≤ -1) (l : ℕ) :
    -4 ≤ T^[l] m ∧ T^[l] m ≤ -1 := by
  induction l with
  | zero => exact ⟨h1, h2⟩
  | succ l ih =>
    rw [Function.iterate_succ_apply']
    obtain ⟨a, b⟩ := ih
    have hcase : T^[l] m = -4 ∨ T^[l] m = -3 ∨ T^[l] m = -2 ∨ T^[l] m = -1 := by omega
    rcases hcase with e | e | e | e <;> rw [e] <;> decide

/-- No start smaller in size than `-5` has a path that meets the path of `-5`.  In the
mirror picture: for `3x - 1`, the number `5` has no smaller start that merges with it. -/
theorem not_sizeMerge_neg_five : ¬ SizeMerge (-5) := by
  rintro ⟨m, hm0, hlt, k, l, he⟩
  have habs : |m| < 5 := by simpa using hlt
  rw [abs_lt] at habs
  rcases lt_or_gt_of_ne hm0 with hneg | hpos
  · have hr := orbit_small_neg (m := m) (by omega) (by omega) l
    rcases orbit_neg_five k with e | e | e <;> rw [e] at he <;> omega
  · have h1 := iterate_pos hpos l
    have h2 := iterate_neg (show (-5 : ℤ) < 0 by norm_num) k
    rw [he] at h2
    linarith

/-- Two separate facts, stated together for reference; neither follows from the other.  The
size test of the sieve holds on both sides of zero, and on the negative side the start `-5`
has no smaller partner.  Nothing here says that large starts are left uncovered on either
side. -/
theorem steep_two_sided_and_neg_five_alone :
    (∀ (n m y : ℤ) (w v : List Bool),
        3 ^ ones w * n + cc w = 2 ^ w.length * y →
        3 ^ ones v * m + cc v = 2 ^ v.length * y →
        (2 : ℤ) ^ v.length * 3 ^ ones w < 2 ^ w.length * 3 ^ ones v →
        |2 ^ v.length * cc w - 2 ^ w.length * cc v| < |n| → |m| < |n|) ∧
      ¬ SizeMerge (-5) :=
  ⟨fun _ _ _ w v hw hv hs hb => steep_abs_lt w v hw hv hs hb, not_sizeMerge_neg_five⟩

/-! ### Coverage above a bound plus a finite check -/

/-- Every start larger in size than `N` has a partner smaller in size. -/
def SizeCoverageAbove (N : ℤ) : Prop := ∀ n : ℤ, N < |n| → SizeMerge n

/-- **Coverage above a bound plus a finite check, on a set of starts.**  Let `P` be a set that
the map carries into itself (a union of loops, say) and `S` a set of starts.  If every start
in `S` larger in size than `N` has a partner in `S` smaller in size, and every start in `S`
of size at most `N` has an orbit that enters `P`, then every start in `S` has an orbit that
enters `P`. -/
theorem reaches_of_coverage_on {S P : ℤ → Prop} (hP : ∀ x, P x → P (T x)) {N : ℤ}
    (hcov : ∀ n : ℤ, S n → N < |n| →
      ∃ m : ℤ, S m ∧ |m| < |n| ∧ ∃ k l : ℕ, T^[k] n = T^[l] m)
    (hsmall : ∀ n : ℤ, S n → |n| ≤ N → ∃ k : ℕ, P (T^[k] n)) :
    ∀ n : ℤ, S n → ∃ k : ℕ, P (T^[k] n) := by
  have hiter : ∀ (j : ℕ) (x : ℤ), P x → P (T^[j] x) := by
    intro j x hx
    induction j with
    | zero => simpa using hx
    | succ j ih =>
      rw [Function.iterate_succ_apply']
      exact hP _ ih
  have key : ∀ (b : ℕ) (n : ℤ), S n → n.natAbs ≤ b → ∃ k : ℕ, P (T^[k] n) := by
    intro b
    induction b with
    | zero =>
      intro n hn hb
      by_cases hN : |n| ≤ N
      · exact hsmall n hn hN
      · obtain ⟨m, -, hlt, -⟩ := hcov n hn (not_le.mp hN)
        have h0 : |n| = 0 := by
          rw [Int.abs_eq_natAbs]
          omega
        rw [h0] at hlt
        exact absurd hlt (not_lt.mpr (abs_nonneg m))
    | succ b ih =>
      intro n hn hb
      by_cases hN : |n| ≤ N
      · exact hsmall n hn hN
      · obtain ⟨m, hmS, hlt, k, l, he⟩ := hcov n hn (not_le.mp hN)
        have hmb : m.natAbs ≤ b := by
          rw [Int.abs_eq_natAbs, Int.abs_eq_natAbs] at hlt
          omega
        obtain ⟨j, hj⟩ := ih m hmS hmb
        refine ⟨j + k, ?_⟩
        have h1 : P (T^[j] (T^[l] m)) := by
          have h0 : P (T^[l] (T^[j] m)) := hiter l _ hj
          rwa [← Function.iterate_add_apply, Nat.add_comm l j,
            Function.iterate_add_apply] at h0
        rwa [← he, ← Function.iterate_add_apply] at h1
  intro n hn
  exact key n.natAbs n hn le_rfl

/-- All non-zero starts at once.  This needs coverage, and the check of the small starts, on
both sides of zero together. -/
theorem reaches_of_sizeCoverage {P : ℤ → Prop} (hP : ∀ x, P x → P (T x)) {N : ℤ}
    (hcov : SizeCoverageAbove N)
    (hsmall : ∀ n : ℤ, n ≠ 0 → |n| ≤ N → ∃ k : ℕ, P (T^[k] n)) :
    ∀ n : ℤ, n ≠ 0 → ∃ k : ℕ, P (T^[k] n) :=
  reaches_of_coverage_on (S := fun n => n ≠ 0) hP (fun n _ hN => hcov n hN) hsmall

/-- The map keeps the sign, so a partner of a negative start is negative. -/
theorem partner_neg {n m : ℤ} (hn : n < 0) (hm : m ≠ 0) {k l : ℕ}
    (he : T^[k] n = T^[l] m) : m < 0 := by
  rcases lt_or_gt_of_ne hm with h | h
  · exact h
  · have h1 := iterate_pos h l
    have h2 := iterate_neg hn k
    rw [he] at h2
    linarith

/-- The negative side alone, which is `3x - 1` on the positive integers
(`Collatz.Tm_iterate`): coverage of the negative starts above a bound, and a check of the
negative starts up to the bound, give "every negative orbit enters `P`".  With `P` the three
known negative loops this is the usual conjecture for `3x - 1`; neither hypothesis is proved
here. -/
theorem reaches_of_sizeCoverage_neg {P : ℤ → Prop} (hP : ∀ x, P x → P (T x)) {N : ℤ}
    (hcov : ∀ n : ℤ, n < 0 → N < |n| → SizeMerge n)
    (hsmall : ∀ n : ℤ, n < 0 → |n| ≤ N → ∃ k : ℕ, P (T^[k] n)) :
    ∀ n : ℤ, n < 0 → ∃ k : ℕ, P (T^[k] n) :=
  reaches_of_coverage_on (S := fun n => n < 0) hP
    (fun n hn hN => by
      obtain ⟨m, hm0, hlt, k, l, he⟩ := hcov n hn hN
      exact ⟨m, partner_neg hn hm0 he, hlt, k, l, he⟩)
    hsmall

/-- The route of the sieve on the positive side: lower merges above a bound and a check of
the starts up to the bound give the conjecture.  The first hypothesis is open for every `N`;
the second is a finite computation for each `N`.  The theorem only records the shape. -/
theorem conjecture_of_coverage_above {N : ℤ}
    (hcov : ∀ n : ℤ, N < n → LowerMerge n)
    (hsmall : ∀ n : ℤ, 0 < n → n ≤ N → ReachesOne n) : Conjecture := by
  have key : ∀ (b : ℕ) (n : ℤ), 0 < n → n ≤ b → ReachesOne n := by
    intro b
    induction b with
    | zero => intro n hn hb; omega
    | succ b ih =>
      intro n hn hb
      by_cases hN : n ≤ N
      · exact hsmall n hn hN
      · exact lowerMerge_excludes_least_bad (hcov n (not_le.mp hN))
          (fun m hm hmn => ih m hm (by omega))
  intro n hn
  exact key n.toNat n hn (by omega)

/-! ### Two words that have not dropped and that tie at depth 34

The numbers `7435082747` and `7435082751`, one of the five pairs of S8 that tie at depth 34.
S25 finds no such pair at a smaller depth; that search is a computation and is not
formalized.  Their first 34 steps have 22 odd steps each and end at the same place.  `wHigh`
has the larger carry.  S25 computes that for 15 of the 27 residues modulo 27 no steep
certificate of depth 34 strikes these classes, so there the tie alone decides; that too is a
computation. -/

/-- The first 34 parities of `7435082747`: it starts by shadowing the cycle of `-5`. -/
def wHigh : List Bool :=
  [true, true, false, true, true, false, true, true, false, true, false, true, true, false,
   true, true, false, true, true, false, true, false, true, true, false, true, true, false,
   true, false, true, true, false, true]

/-- The first 34 parities of `7435082751`: it starts with ten odd steps, like `-1`. -/
def wLow : List Bool :=
  [true, true, true, true, true, true, true, true, true, true, false, true, true, true,
   false, false, false, true, true, true, true, true, false, false, true, true, false, false,
   false, false, true, true, false, false]

theorem wHigh_wLow_shape :
    wHigh.length = 34 ∧ wLow.length = 34 ∧ ones wHigh = 22 ∧ ones wLow = 22 ∧
      cc wHigh = 165490842749 ∧ cc wLow = 39966604313 := by
  decide +kernel

/-- A word that has not dropped: at every non-empty beginning the power of 3 for its odd
steps is above the power of 2 for its length. -/
def IsSurvivor (w : List Bool) : Prop :=
  ∀ i ∈ List.range w.length, 2 ^ (i + 1) < 3 ^ ones (w.take (i + 1))

/-- Neither word has dropped at any of its 34 beginnings. -/
theorem wHigh_wLow_survivors : IsSurvivor wHigh ∧ IsSurvivor wLow := by
  unfold IsSurvivor
  decide +kernel

theorem cert_high (t : ℤ) :
    3 ^ ones wHigh * (17179869184 * t + 7435082747) + cc wHigh =
      2 ^ wHigh.length * (31381059609 * t + 13581056558) := by
  obtain ⟨h1, -, h3, -, h5, -⟩ := wHigh_wLow_shape
  rw [h1, h3, h5]
  ring

theorem cert_low (t : ℤ) :
    3 ^ ones wLow * (17179869184 * t + 7435082751) + cc wLow =
      2 ^ wLow.length * (31381059609 * t + 13581056558) := by
  obtain ⟨-, h2, -, h4, -, h6⟩ := wHigh_wLow_shape
  rw [h2, h4, h6]
  ring

/-- Every integer of the two classes follows its word for 34 steps. -/
theorem tie34_words (t : ℤ) :
    itin 34 (17179869184 * t + 7435082747) = wHigh ∧
      itin 34 (17179869184 * t + 7435082751) = wLow := by
  obtain ⟨h1, h2, -, -, -, -⟩ := wHigh_wLow_shape
  obtain ⟨i1, -⟩ := (certificate wHigh _ _).mp (cert_high t)
  obtain ⟨i2, -⟩ := (certificate wLow _ _).mp (cert_low t)
  rw [h1] at i1
  rw [h2] at i2
  exact ⟨i1, i2⟩

/-- **The tie.**  For every integer `t`, the starts `2^34 t + 7435082751` and
`2^34 t + 7435082747`, four apart, stand on the same number after 34 steps. -/
theorem tie34_meet (t : ℤ) :
    T^[34] (17179869184 * t + 7435082751) = T^[34] (17179869184 * t + 7435082747) := by
  obtain ⟨h1, h2, -, -, -, -⟩ := wHigh_wLow_shape
  obtain ⟨-, e1⟩ := (certificate wHigh _ _).mp (cert_high t)
  obtain ⟨-, e2⟩ := (certificate wLow _ _).mp (cert_low t)
  rw [h1] at e1
  rw [h2] at e2
  exact e2.trans e1.symm

/-- Positive side (`3x + 1`): for `t ≥ 0` the start `n = 2^34 t + 7435082751`, which follows
the word with the smaller carry, has the smaller positive partner `n - 4`, 34 steps on each
side. -/
theorem tie34_pos (t : ℤ) (ht : 0 ≤ t) :
    0 < 17179869184 * t + 7435082747 ∧
      17179869184 * t + 7435082747 < 17179869184 * t + 7435082751 ∧
      T^[34] (17179869184 * t + 7435082751) = T^[34] (17179869184 * t + 7435082747) :=
  ⟨by omega, by omega, tie34_meet t⟩

/-- Negative side (the mirror of `3x - 1`): for `t < 0` it is the start
`n = 2^34 t + 7435082747`, which follows the word with the larger carry, that has the partner
`n + 4`, smaller in size, 34 steps on each side. -/
theorem tie34_neg (t : ℤ) (ht : t < 0) :
    17179869184 * t + 7435082751 ≠ 0 ∧
      |17179869184 * t + 7435082751| < |17179869184 * t + 7435082747| ∧
      T^[34] (17179869184 * t + 7435082747) = T^[34] (17179869184 * t + 7435082751) := by
  refine ⟨by omega, ?_, (tie34_meet t).symm⟩
  rw [abs_of_neg (by omega), abs_of_neg (by omega)]
  omega

/-- In the terms of `PrimeOrbit`: a lower merge on the positive side. -/
theorem lowerMerge_tie34 (t : ℤ) (ht : 0 ≤ t) :
    LowerMerge (17179869184 * t + 7435082751) := by
  obtain ⟨h1, h2, h3⟩ := tie34_pos t ht
  exact ⟨_, h1, h2, 34, 34, h3⟩

/-- A partner smaller in size on the negative side. -/
theorem sizeMerge_tie34 (t : ℤ) (ht : t < 0) :
    SizeMerge (17179869184 * t + 7435082747) := by
  obtain ⟨h1, h2, h3⟩ := tie34_neg t ht
  exact ⟨_, h1, h2, 34, 34, h3⟩

end Collatz.LowerPath
