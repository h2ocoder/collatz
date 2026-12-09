import Collatz.Temperament
import Collatz.Statement
import Collatz.Divergence

/-!
# No small nontrivial cycles: Eliahou's method in toy size

A *nontrivial* positive cycle of the Terras map is a cycle of positive integers other than
`1 → 2 → 1`.  Nobody knows whether one exists.  This file proves, unconditionally and checked by
the Lean kernel (no `native_decide`, no axioms beyond the three standard ones), a lower bound on
the number of odd steps such a cycle would have to contain.

The method is Crandall's (1978), sharpened by Eliahou (1993), and it has two halves.

1. **Finite verification.**  If every `0 < x < M` reaches `1`, then no element of a nontrivial
   cycle is below `M` (`cycle_elements_ge`).
2. **The cycle inequality** (`Collatz.cycle_inequality`).  A positive cycle with `k` steps, `s`
   odd steps and all elements `≥ M` has `3 ^ s < 2 ^ k` and `2 ^ k * M ^ s ≤ (3 M + 1) ^ s`.
   Since `kOf s = ⌈s log₂ 3⌉` is the least `k` with `3 ^ s < 2 ^ k`, every `s` with
   `(3 M + 1) ^ s < 2 ^ kOf s * M ^ s` is impossible (`odds_ge_of_verified`).

Both halves are finite computations for a given `M`, and both are done here by kernel
evaluation (`decide +kernel`) of small Boolean programs whose soundness is proved.  The programs
live in the namespace `Collatz.SmallCycles`; the results are

* `reachesOne_below_1024`, `nontrivial_cycle_odds_ge_41` — verification to `2 ^ 10` gives at
  least `41` odd steps;
* `reachesOne_below_65536`, `nontrivial_cycle_odds_ge_306`, `nontrivial_cycle_period_ge_485` —
  verification to `2 ^ 16` gives at least `306` odd steps, hence period at least `485`.

**This is a known result in toy size.**  Eliahou (1993) used verification to `2 ^ 40` and the
continued fraction of `log₂ 3` to show that a nontrivial cycle has at least `17 087 915`
elements; with later verification bounds the same method gives more than `10 ^ 11`.  Nothing
here is new, and nothing here shows that nontrivial cycles do not exist: see the last section,
"What this does not show".
-/

namespace Collatz

open PoSW

/-! ### Reaching `1`, and the trivial cycle

The orbit of `1` stays in `{1, 2}`: that is `Collatz.iterate_one` in `Collatz/Divergence.lean`. -/

/-- `n` reaches `1` under iteration of the Terras map. -/
def ReachesOne (n : ℤ) : Prop := ∃ k : ℕ, T^[k] n = 1

/-- If some iterate of `n` reaches `1`, so does `n`.  (Trivial.) -/
theorem reachesOne_of_iterate {n : ℤ} {i : ℕ} (h : ReachesOne (T^[i] n)) : ReachesOne n := by
  obtain ⟨j, hj⟩ := h
  exact ⟨j + i, by rw [Function.iterate_add_apply]; exact hj⟩

/-- **A cycle point that reaches `1` is `1` or `2`.**  Go round the cycle until past the moment
the orbit hits `1`; from then on the orbit is inside `{1, 2}`, and it comes back to `n`.
(Elementary and classical.) -/
theorem cycle_point_reaching_one {n : ℤ} {k : ℕ} (hk : 0 < k) (h : T^[k] n = n)
    (hr : ReachesOne n) : n = 1 ∨ n = 2 := by
  obtain ⟨j, hj⟩ := hr
  have hle : j ≤ k * j := Nat.le_mul_of_pos_left j hk
  have e : T^[k * j] n = T^[k * j - j] (T^[j] n) := by
    rw [← Function.iterate_add_apply, Nat.sub_add_cancel hle]
  rw [iterate_mul_of_fixed h, hj] at e
  rw [e]
  exact iterate_one _

/-- Every element of a cycle is a cycle point with the same period.  (Iterates commute.) -/
theorem cycle_iterate {n : ℤ} {k : ℕ} (h : T^[k] n = n) (i : ℕ) :
    T^[k] (T^[i] n) = T^[i] n := by
  rw [← Function.iterate_add_apply, Nat.add_comm, Function.iterate_add_apply, h]

/-- If some element of a cycle is `1` or `2`, the cycle is the trivial one: its starting point
is `1` or `2`.  (Elementary.) -/
theorem cycle_point_of_iterate_trivial {n : ℤ} {k : ℕ} (hk : 0 < k) (h : T^[k] n = n) {i : ℕ}
    (hi : T^[i] n = 1 ∨ T^[i] n = 2) : n = 1 ∨ n = 2 := by
  apply cycle_point_reaching_one hk h
  apply reachesOne_of_iterate (i := i)
  rcases hi with hi | hi
  · exact ⟨0, hi⟩
  · exact ⟨1, by rw [Function.iterate_one, hi]; exact T_two⟩

/-! ### Verification pushes cycles up -/

/-- **Verification pushes cycles up.**  If every positive integer below `M` reaches `1`, then
every element of a nontrivial positive cycle is at least `M`.  (The first half of the
Crandall–Eliahou method; elementary.) -/
theorem cycle_elements_ge {M : ℤ} (hM : ∀ x : ℤ, 0 < x → x < M → ReachesOne x)
    {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    ∀ i : ℕ, M ≤ T^[i] n := by
  intro i
  by_contra hlt
  have hr : ReachesOne n :=
    reachesOne_of_iterate (hM _ (iterate_pos hn i) (not_le.mp hlt))
  rcases cycle_point_reaching_one hk h hr with h1 | h2
  · exact hnt.1 h1
  · exact hnt.2 h2

/-- **No small cycles, parametric form** (Crandall 1978, Eliahou 1993).  Suppose every positive
integer below `M` reaches `1`, and suppose that for every `0 < s < S` the comma of the cell
`(kOf s, s)` is too large to be absorbed by `s` odd steps at elements `≥ M`, i.e.
`(3 M + 1) ^ s < 2 ^ kOf s * M ^ s`.  Then a nontrivial positive cycle has at least `S` odd
steps.

This is a lower bound on the size of a hypothetical cycle.  It does not say that there is none. -/
theorem odds_ge_of_verified {M : ℤ} {S : ℕ} (hM0 : 0 < M)
    (hM : ∀ x : ℤ, 0 < x → x < M → ReachesOne x)
    (hS : ∀ s : ℕ, 0 < s → s < S → (3 * M + 1) ^ s < 2 ^ kOf s * M ^ s)
    {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    S ≤ odds k n := by
  by_contra hlt
  have hs : 0 < odds k n := pos_cycle_odds_pos hn hk h
  have hge := cycle_elements_ge hM hn hk h hnt
  obtain ⟨h1, h2⟩ := cycle_inequality hM0 hk (fun i _ => hge i) h
  have h1' : 3 ^ odds k n < 2 ^ k := by exact_mod_cast h1
  have hkk : kOf (odds k n) ≤ k := kOf_le_of_lt h1'
  have h3 := hS _ hs (not_le.mp hlt)
  have h4 : (2 : ℤ) ^ kOf (odds k n) ≤ 2 ^ k := pow_le_pow_right₀ (by norm_num) hkk
  have h5 : (0 : ℤ) ≤ M ^ odds k n := pow_nonneg hM0.le _
  have h6 := mul_le_mul_of_nonneg_right h4 h5
  linarith

/-- A positive cycle with at least `S` odd steps has at least `kOf S` steps in all, because it
lives in a sharp cell (`pos_cycle_sharp`).  (Elementary.) -/
theorem kOf_le_period {S : ℕ} {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n)
    (hS : S ≤ odds k n) : kOf S ≤ k := by
  have h1 : (3 : ℤ) ^ odds k n < 2 ^ k := pos_cycle_sharp hn hk h
  have h1' : 3 ^ odds k n < 2 ^ k := by exact_mod_cast h1
  exact kOf_le_of_lt (lt_of_le_of_lt (Nat.pow_le_pow_right (by norm_num) hS) h1')

/-! ### Two bridges from computation to the hypotheses above -/

/-- If every `2 ≤ x < M` eventually falls below itself, every `0 < x < M` reaches `1`.
(Strong induction; the bounded form of `conjecture_iff_drops`.) -/
theorem reachesOne_of_drops_below {M : ℕ}
    (hd : ∀ x : ℕ, x < M → x ≤ 1 ∨ ∃ j : ℕ, T^[j] (x : ℤ) < (x : ℤ)) :
    ∀ x : ℤ, 0 < x → x < M → ReachesOne x := by
  have key : ∀ (b : ℕ) (x : ℤ), 0 < x → x ≤ b → x < M → ReachesOne x := by
    intro b
    induction b with
    | zero => intro x h0 hb; omega
    | succ b ih =>
      intro x h0 hb hxM
      obtain ⟨y, rfl⟩ : ∃ y : ℕ, x = (y : ℤ) := ⟨x.toNat, by omega⟩
      rcases hd y (by exact_mod_cast hxM) with h1 | ⟨j, hj⟩
      · exact ⟨0, by rw [Function.iterate_zero_apply]; omega⟩
      · have hpos := iterate_pos h0 j
        exact reachesOne_of_iterate (ih _ hpos (by omega) (by omega))
  intro x h0 hxM
  exact key x.toNat x h0 (by omega) hxM

/-- For `s ≥ 1`, `kOf s = ⌊log₂ 3 ^ s⌋ + 1` (because `3 ^ s` is not a power of two).  This
expresses `kOf` through `Nat.log2`, which the kernel can evaluate.  (Elementary.) -/
theorem kOf_eq_log2 {s : ℕ} (hs : 0 < s) : kOf s = Nat.log2 (3 ^ s) + 1 := by
  have h3 : 3 ^ s ≠ 0 := by positivity
  apply le_antisymm
  · exact kOf_le_of_lt Nat.lt_log2_self
  · have h1 : 2 ^ Nat.log2 (3 ^ s) ≤ 3 ^ s := Nat.log2_self_le h3
    have h2 : 3 ^ s < 2 ^ kOf s := three_pow_lt_two_pow_kOf hs
    have h4 : Nat.log2 (3 ^ s) < kOf s :=
      (Nat.pow_lt_pow_iff_right (by norm_num : 1 < 2)).mp (lt_of_le_of_lt h1 h2)
    omega

/-! ### Kernel-checkable programs

Two small Boolean programs on `ℕ`, written so that the Lean kernel can run them on binary
numerals, together with proofs that a `true` answer means what it should.  They are kept in
their own namespace `Collatz.SmallCycles`. -/

namespace SmallCycles

/-- `allBelow p N` is `true` exactly when `p x` is `true` for every `x < N`. -/
def allBelow (p : ℕ → Bool) : ℕ → Bool
  | 0 => true
  | c + 1 => p c && allBelow p c

/-- Soundness of `allBelow`. -/
theorem allBelow_sound {p : ℕ → Bool} :
    ∀ {N : ℕ}, allBelow p N = true → ∀ x : ℕ, x < N → p x = true
  | 0, _, x, hx => absurd hx (Nat.not_lt_zero x)
  | N + 1, h, x, hx => by
    simp only [allBelow, Bool.and_eq_true] at h
    rcases Nat.lt_succ_iff_lt_or_eq.mp hx with hlt | rfl
    · exact allBelow_sound h.2 x hlt
    · exact h.1

/-- The Terras map on `ℕ`. -/
def stepN (x : ℕ) : ℕ := if x % 2 = 0 then x / 2 else (3 * x + 1) / 2

/-- `stepN` is the Terras map `T` restricted to the natural numbers. -/
theorem stepN_cast (x : ℕ) : T (x : ℤ) = (stepN x : ℤ) := by
  unfold stepN T
  split_ifs <;> omega

/-- `fallsBelow f n x`: one of `T x, T² x, …, T^f x` is below `n` (a search with fuel `f`). -/
def fallsBelow : ℕ → ℕ → ℕ → Bool
  | 0, _, _ => false
  | f + 1, n, x => Nat.blt (stepN x) n || fallsBelow f n (stepN x)

/-- Soundness of `fallsBelow`: a `true` answer exhibits an iterate of `x` below `n`. -/
theorem fallsBelow_sound :
    ∀ (f n x : ℕ), fallsBelow f n x = true → ∃ j : ℕ, T^[j] (x : ℤ) < (n : ℤ)
  | 0, _, _, h => by simp [fallsBelow] at h
  | f + 1, n, x, h => by
    simp only [fallsBelow, Bool.or_eq_true, Nat.blt_eq] at h
    rcases h with h | h
    · exact ⟨1, by rw [Function.iterate_one, stepN_cast]; exact_mod_cast h⟩
    · obtain ⟨j, hj⟩ := fallsBelow_sound f n (stepN x) h
      exact ⟨j + 1, by rw [Function.iterate_succ_apply, stepN_cast]; exact hj⟩

/-- `dropCheck F M`: every `2 ≤ x < M` falls below itself within `F` Terras steps. -/
def dropCheck (F M : ℕ) : Bool := allBelow (fun x => Nat.ble x 1 || fallsBelow F x x) M

/-- Soundness of `dropCheck`: if the program answers `true`, every `0 < x < M` reaches `1`. -/
theorem reachesOne_of_dropCheck {F M : ℕ} (h : dropCheck F M = true) :
    ∀ x : ℤ, 0 < x → x < M → ReachesOne x := by
  apply reachesOne_of_drops_below
  intro x hx
  have hx' := allBelow_sound h x hx
  simp only [Bool.or_eq_true, Nat.ble_eq] at hx'
  rcases hx' with h1 | h2
  · exact Or.inl h1
  · exact Or.inr (fallsBelow_sound F x x h2)

/-- `arithOK M s`: Boolean form of `(3 M + 1) ^ s < 2 ^ kOf s * M ^ s`. -/
def arithOK (M s : ℕ) : Bool :=
  Nat.blt ((3 * M + 1) ^ s) (2 ^ (Nat.log2 (3 ^ s) + 1) * M ^ s)

/-- `arithCheck M S`: `arithOK M s` holds for every `0 < s < S`. -/
def arithCheck (M S : ℕ) : Bool := allBelow (fun s => Nat.beq s 0 || arithOK M s) S

/-- Soundness of `arithCheck`. -/
theorem arith_of_arithCheck {M S : ℕ} (h : arithCheck M S = true) :
    ∀ s : ℕ, 0 < s → s < S → (3 * M + 1) ^ s < 2 ^ kOf s * M ^ s := by
  intro s hs hsS
  have hs' := allBelow_sound h s hsS
  simp only [Bool.or_eq_true, arithOK, Nat.blt_eq] at hs'
  rcases hs' with h0 | h1
  · have := Nat.eq_of_beq_eq_true h0
    omega
  · rwa [kOf_eq_log2 hs]

/-- **No small cycles, computational form.**  If the two Boolean programs answer `true` for a
verification bound `M` and a target `S`, a nontrivial positive cycle has at least `S` odd steps.
(Crandall 1978, Eliahou 1993; `odds_ge_of_verified` with both hypotheses discharged by
computation.) -/
theorem odds_ge_of_checks {F M S : ℕ} (hM0 : 0 < M) (hv : dropCheck F M = true)
    (ha : arithCheck M S = true)
    {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k) (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) :
    S ≤ odds k n :=
  odds_ge_of_verified (M := (M : ℤ)) (by exact_mod_cast hM0) (reachesOne_of_dropCheck hv)
    (fun s hs hsS => by exact_mod_cast arith_of_arithCheck ha s hs hsS) hn hk h hnt

/-- Kernel computation: every `2 ≤ x < 1024` falls below itself within `81` Terras steps
(`703` needs all `81`). -/
theorem dropCheck_1024 : dropCheck 81 1024 = true := by decide +kernel

/-- Kernel computation: the arithmetic check for `M = 1024` passes for all `0 < s < 41`. -/
theorem arithCheck_1024 : arithCheck 1024 41 = true := by decide +kernel

/-- Kernel computation: every `2 ≤ x < 65536` falls below itself within `135` Terras steps
(`35655` needs all `135`).  About `228 000` Terras steps in all; roughly twenty seconds. -/
theorem dropCheck_65536 : dropCheck 135 65536 = true := by decide +kernel

/-- Kernel computation: the arithmetic check for `M = 65536` passes for all `0 < s < 306`
(`305` comparisons of numbers of up to `5 400` bits; about one second). -/
theorem arithCheck_65536 : arithCheck 65536 306 = true := by decide +kernel

end SmallCycles

/-! ### Verification to `2 ^ 10`: at least `41` odd steps -/

/-- **Every positive integer below `1024` reaches `1`.**  Checked by the Lean kernel, without
`native_decide`.  (A toy instance of the numerical verifications of the Collatz problem, which
have passed `2 ^ 68`: Barina 2021.) -/
theorem reachesOne_below_1024 : ∀ x : ℤ, 0 < x → x < 1024 → ReachesOne x := by
  intro x h0 h1
  exact SmallCycles.reachesOne_of_dropCheck SmallCycles.dropCheck_1024 x h0
    (by exact_mod_cast h1)

/-- For every `0 < s < 41`, `3073 ^ s < 2 ^ kOf s * 1024 ^ s`: with all elements `≥ 1024`,
fewer than `41` odd steps cannot absorb the comma.  (Kernel computation.) -/
theorem arith_1024 :
    ∀ s : ℕ, 0 < s → s < 41 → (3 * 1024 + 1) ^ s < 2 ^ kOf s * 1024 ^ s :=
  SmallCycles.arith_of_arithCheck SmallCycles.arithCheck_1024

/-- `41` is the first `s` at which the arithmetic check fails for `M = 1024`
(`kOf 41 = 65`, and `2 ^ 65 / 3 ^ 41 ≈ 1.0115 < (1 + 1/3072) ^ 41 ≈ 1.0134`).  So `41` is all
that verification to `1024` gives by this method. -/
theorem arith_1024_fails_at_41 : ¬ (3 * 1024 + 1) ^ 41 < 2 ^ kOf 41 * 1024 ^ 41 := by
  rw [kOf_eq_log2 (by norm_num)]
  decide +kernel

/-- **A nontrivial positive cycle of the Terras map has at least `41` odd steps.**
Unconditional and kernel-checked: verification to `2 ^ 10` plus the cycle inequality.
A known result in toy size (Crandall 1978, Eliahou 1993, who prove far larger bounds).
It is a lower bound on a hypothetical cycle, not a statement that none exists. -/
theorem nontrivial_cycle_odds_ge_41 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : 41 ≤ odds k n :=
  SmallCycles.odds_ge_of_checks (by norm_num) SmallCycles.dropCheck_1024
    SmallCycles.arithCheck_1024 hn hk h hnt

/-! ### Verification to `2 ^ 16`: at least `306` odd steps

The same two computations with `M = 65536`. -/

/-- **Every positive integer below `65536` reaches `1`.**  Checked by the Lean kernel, without
`native_decide`.  (A toy instance of the numerical verifications of the Collatz problem.) -/
theorem reachesOne_below_65536 : ∀ x : ℤ, 0 < x → x < 65536 → ReachesOne x := by
  intro x h0 h1
  exact SmallCycles.reachesOne_of_dropCheck SmallCycles.dropCheck_65536 x h0
    (by exact_mod_cast h1)

/-- For every `0 < s < 306`, `196609 ^ s < 2 ^ kOf s * 65536 ^ s`: with all elements
`≥ 65536`, fewer than `306` odd steps cannot absorb the comma.  (Kernel computation.) -/
theorem arith_65536 :
    ∀ s : ℕ, 0 < s → s < 306 → (3 * 65536 + 1) ^ s < 2 ^ kOf s * 65536 ^ s :=
  SmallCycles.arith_of_arithCheck SmallCycles.arithCheck_65536

/-- `kOf 306 = 485`: the cell `(485, 306)` is the convergent `485/306` of `log₂ 3`. -/
theorem kOf_306 : kOf 306 = 485 := by
  rw [kOf_eq_log2 (by norm_num)]
  decide +kernel

/-- `306` is the first `s` at which the arithmetic check fails for `M = 65536`: the comma of
the cell `(485, 306)` is small enough to be absorbed.  So `306` is all that verification to
`65536` gives by this method. -/
theorem arith_65536_fails_at_306 :
    ¬ (3 * 65536 + 1) ^ 306 < 2 ^ kOf 306 * 65536 ^ 306 := by
  rw [kOf_306]
  decide +kernel

/-- **A nontrivial positive cycle of the Terras map has at least `306` odd steps.**
Unconditional and kernel-checked: verification to `2 ^ 16` plus the cycle inequality.
A known result in toy size (Crandall 1978, Eliahou 1993, who prove far larger bounds).
It is a lower bound on a hypothetical cycle, not a statement that none exists. -/
theorem nontrivial_cycle_odds_ge_306 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : 306 ≤ odds k n :=
  SmallCycles.odds_ge_of_checks (by norm_num) SmallCycles.dropCheck_65536
    SmallCycles.arithCheck_65536 hn hk h hnt

/-- **A nontrivial positive cycle of the Terras map has period at least `485`** (that is, at
least `485` Terras steps, or `485 + 306 = 791` steps of the original `3x + 1` map).  The
counterpart, in toy size, of Eliahou's bound `17 087 915`.  Again a lower bound on a
hypothetical cycle, not a statement that none exists. -/
theorem nontrivial_cycle_period_ge_485 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : 485 ≤ k := by
  have h1 := kOf_le_period hn hk h (nontrivial_cycle_odds_ge_306 hn hk h hnt)
  rwa [kOf_306] at h1

/-!
### What this does not show

* **It does not show that there are no nontrivial cycles.**  The bound grows with the
  verification bound `M`, but for every `M` it is a finite number.  The arithmetic check
  `(3 M + 1) ^ s < 2 ^ kOf s * M ^ s` compares the comma `2 ^ kOf s / 3 ^ s`, which lies between
  `1` and `2`, with `(1 + 1/(3M)) ^ s`, which is unbounded in `s`; so the check fails for some
  `s` (`arith_1024_fails_at_41`, `arith_65536_fails_at_306`), and it fails first near the
  denominators of the convergents of `log₂ 3` (`65/41`, `485/306`), where the comma is
  smallest.  Raising `M` only moves the first failure further out.
* Turning "no small cycles" into "no cycles" would need two things this file does not have:
  a lower bound on `2 ^ k - 3 ^ s` valid for all `k, s` (Baker's theorem; Rhin 1987), **and** an
  argument that covers cycle elements of every size, which no finite verification can supply.
  The second is the open problem.  (`Collatz/Verify.lean` raises `M` to `2 ^ 20` and the bound
  to `2966` odd steps.  `Collatz/Rhin.lean` takes Rhin's bound as a hypothesis and reads off a
  bound on the smallest element of a cycle for every length at once.)
* **The method passes the `−1` test.**  On the negative integers the first half fails at once:
  a verification run does not find that everything reaches `−1`, it finds the cycles through
  `−5` and `−17` (`cycle_neg_five`, `cycle_neg_seventeen` in `Collatz/Cycle.lean`).  And the
  second half is sign-sensitive: negative cycles live in flat cells (`neg_cycle_flat`), where
  the inequality runs the other way.  So the same method applied to negative integers
  correctly finds nothing to exclude, because the cycles at `−1`, `−5`, `−17` exist.
-/

end Collatz
