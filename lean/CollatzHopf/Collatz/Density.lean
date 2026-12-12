import Collatz.Stopping
import Collatz.Divisibility

/-!
# Almost every integer falls below itself: the Terras–Everett density theorem, finite form

Terras (1976) and Everett (1977) proved that the integers with a finite stopping time have
natural density `1`.  This file machine-checks an elementary route to that theorem.  It uses
integer arithmetic and counting only: no real analysis, no probability.

**Everything here is classical** (Terras, *A stopping time problem on the positive integers*,
Acta Arith. 30, 1976; Everett, *Iteration of the number-theoretic function `f(2n) = n`,
`f(2n+1) = 3n+2`*, Adv. Math. 25, 1977).  **It is a statement about almost all integers.  It says
nothing about any single orbit, and it does not prove the Collatz conjecture.**

## The argument

Take `K` Terras steps.  A parity word `v` of length `K` with `s = ones v` odd steps *has dropped*
if `3 ^ s < 2 ^ K`: the coefficient of `n` in `T^[K] n = (3 ^ s * n + carry) / 2 ^ K` is below one.

* (a) `sum_two_pow_ones_words` — the generating function: the sum of `2 ^ ones v` over the `2 ^ K`
  words of length `K` is `3 ^ K`.  (`Density.mem_words_iff`, `Density.nodup_words` and
  `Density.length_words` say that `words K` lists every Bool list of length `K` exactly once.)
* (b) `countP_ones_ge_mul_le` — a Markov-type count: the number of words with at least `a` odd
  steps, times `2 ^ a`, is at most `3 ^ K`.
* (c) `five_mul_le_of_not_word_drop` — a word that has not dropped has `5 * K ≤ 8 * s`, because
  `3 ^ 5 = 243 < 256 = 2 ^ 8`.
* (d) `countP_not_word_drop_eight_mul` — so for `K = 8 * j` the number of words that have not
  dropped, times `32 ^ j`, is at most `6561 ^ j`: a share of at most `(6561 / 8192) ^ j`.
* (e) `Density.notDropped K` is the set of residues `r < 2 ^ K` whose word has not dropped at
  step `K`.  `card_notDropped_eight_mul` — the same bound for these residues, because
  `r ↦ itin K r` is injective on residues (the Terras bijection).
* (f) `drop_of_not_mem_notDropped` — every integer `n ≥ 3 ^ K` whose residue mod `2 ^ K` is not in
  that set has `T^[K] n < n`.  (`drop_iff_not_mem_notDropped` is the two-way form.)
* (g) `terras_everett_count` — among `N * 2 ^ (8 * j)` consecutive integers starting at or above
  `3 ^ (8 * j)`, the number with `T^[8 * j] n ≥ n`, times `32 ^ j`, is at most `N * 6561 ^ j`.

Then the share is driven to zero, still in integers:

* `card_notDropped_mul_le_two_pow`, `almost_all_drop` — for `j ≥ 5 * m` the share is at most
  `1 / m` (from the Bernoulli inequality `(8192 / 6561) ^ j ≥ 1 + j * 1631 / 6561`).
* `density_not_dropped` — for every `m` there are `K` and `X₀` such that, for all `X ≥ X₀`, at
  most `X / m` of the integers `1, …, X` have `T^[K] n ≥ n`.
* `terras_everett_density` — **the density theorem**: for every `m`, from some `X₀` on, any set of
  positive integers up to `X` that never fall below themselves has at most `X / m` elements.
  That is: the integers with no finite stopping time have upper density `0`.

## How crude the constant is

The share proved here is `(6561 / 8192) ^ j = 2 ^ (-0.040 K)` for `K = 8 * j`.  It comes from one
inequality, `3 ^ 5 < 2 ^ 8`, and one weight, `2 ^ ones v`.  The count in (d) is a binomial tail
of size about `2 ^ (0.950 K)` (the exponent is the binary entropy of `1 / log₂ 3`).  Lagarias's
1985 survey (*The `3x + 1` problem and its generalizations*, Amer. Math. Monthly 92) gives the
sharper rate that results: a share of at most `2 ^ (-0.050 K)`, stated there for the integers
with stopping time above `K`.  The exact count for `K = 8` is `37` of `256` residues
(`notDropped_eight_card`); the bound proved here gives `205`.  The threshold `X₀` in the density
theorem is astronomically large and is not optimised.

## What is not proved

* Nothing about any single integer.  The set of integers that never fall below themselves has
  density `0`; a set of density `0` can be infinite, and the theorem does not show that this one
  is `{1}`.
* No stage settles every class: `2 ^ K - 1 ∈ Density.notDropped K` for every `K`
  (`two_pow_sub_one_mem_notDropped`).  The share of unsettled classes tends to `0`; their number
  does not.
* **The `−1` test.**  The same count holds on the negative integers with no size condition
  (`terras_everett_count_neg`): almost every negative integer moves towards `0`.  But the
  negative integers have the cycles through `−1`, `−5` and `−17`.  So a density statement of this
  kind cannot rule out a cycle.  The Collatz conjecture is not proved here.
-/

namespace Collatz

open PoSW

namespace Density

/-! ### `words K` lists every Bool list of length `K` exactly once -/

/-- A member of `words K` has length `K`. -/
theorem length_of_mem_words (K : ℕ) : ∀ {v : List Bool}, v ∈ words K → v.length = K := by
  induction K with
  | zero =>
    intro v h
    simp only [words, List.mem_singleton] at h
    rw [h]
    rfl
  | succ K ih =>
    intro v h
    simp only [words, List.mem_flatMap, List.mem_cons, List.not_mem_nil, or_false] at h
    obtain ⟨w, hw, rfl | rfl⟩ := h
    · rw [List.length_cons, ih hw]
    · rw [List.length_cons, ih hw]

/-- `words K` contains exactly the Bool lists of length `K`. -/
theorem mem_words_iff {K : ℕ} {v : List Bool} : v ∈ words K ↔ v.length = K :=
  ⟨length_of_mem_words K, fun h => h ▸ mem_words v⟩

theorem length_flatMap_two (l : List (List Bool)) :
    (l.flatMap fun v => [false :: v, true :: v]).length = 2 * l.length := by
  induction l with
  | nil => rfl
  | cons w l ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_cons, List.length_nil, ih]
    omega

/-- There are `2 ^ K` words of length `K`. -/
theorem length_words (K : ℕ) : (words K).length = 2 ^ K := by
  induction K with
  | zero => rfl
  | succ K ih => rw [words, length_flatMap_two, ih, pow_succ, mul_comm]

/-- No word is listed twice. -/
theorem nodup_words (K : ℕ) : (words K).Nodup := by
  induction K with
  | zero => simp [words]
  | succ K ih =>
    rw [words, List.nodup_flatMap]
    refine ⟨fun v _ => by simp, ?_⟩
    refine List.Pairwise.imp ?_ ih
    intro a b hab
    simpa [Function.onFun] using hab.symm

/-! ### (a) The generating function -/

theorem sum_flatMap_two (l : List (List Bool)) :
    ((l.flatMap fun v => [false :: v, true :: v]).map fun v => 2 ^ ones v).sum =
      3 * (l.map fun v => 2 ^ ones v).sum := by
  induction l with
  | nil => rfl
  | cons w l ih =>
    simp only [List.flatMap_cons, List.map_append, List.sum_append, List.map_cons, List.map_nil,
      List.sum_cons, List.sum_nil, ih, ones_cons_false, ones_cons_true, pow_succ]
    ring

end Density

open Density

/-- **(a) Generating function.**  The sum of `2 ^ (number of odd steps)` over all parity words of
length `K` is `3 ^ K`.  (This is `(1 + 2) ^ K` expanded; proved by induction on `K`.) -/
theorem sum_two_pow_ones_words (K : ℕ) : ((words K).map fun v => 2 ^ ones v).sum = 3 ^ K := by
  induction K with
  | zero => rfl
  | succ K ih => rw [words, sum_flatMap_two, ih, pow_succ, mul_comm]

/-- (a) again, as a sum over the finite set of all Bool lists of length `K`. -/
theorem sum_two_pow_ones_toFinset (K : ℕ) : ∑ v ∈ (words K).toFinset, 2 ^ ones v = 3 ^ K := by
  rw [List.sum_toFinset _ (nodup_words K), sum_two_pow_ones_words]

/-! ### (b) A Markov-type count -/

theorem Density.countP_mul_le_sum (a : ℕ) (l : List (List Bool)) :
    l.countP (fun v => decide (a ≤ ones v)) * 2 ^ a ≤ (l.map fun v => 2 ^ ones v).sum := by
  induction l with
  | nil => simp
  | cons w l ih =>
    rw [List.countP_cons, List.map_cons, List.sum_cons, Nat.add_mul]
    by_cases h : a ≤ ones w
    · have h2 : 2 ^ a ≤ 2 ^ ones w := Nat.pow_le_pow_right (by norm_num) h
      simp only [h, decide_true, ite_true, one_mul]
      rw [Nat.add_comm]
      exact Nat.add_le_add h2 ih
    · simp only [h, decide_false, Bool.false_eq_true, ite_false, zero_mul, Nat.add_zero]
      exact le_trans ih (Nat.le_add_left _ _)

/-- **(b) Markov-type count.**  Among the parity words of length `K`, the number with at least
`a` odd steps, times `2 ^ a`, is at most `3 ^ K`. -/
theorem countP_ones_ge_mul_le (K a : ℕ) :
    (words K).countP (fun v => decide (a ≤ ones v)) * 2 ^ a ≤ 3 ^ K :=
  (countP_mul_le_sum a (words K)).trans_eq (sum_two_pow_ones_words K)

/-! ### (c) A word that has not dropped has many odd steps -/

theorem Density.five_mul_le_of_not_lt {s K : ℕ} (h : ¬ 3 ^ s < 2 ^ K) : 5 * K ≤ 8 * s := by
  by_contra hlt
  apply h
  have h1 : (3 ^ s) ^ 5 ≤ 2 ^ (8 * s) := by
    calc (3 ^ s) ^ 5 = 243 ^ s := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
      _ ≤ 256 ^ s := Nat.pow_le_pow_left (by norm_num) s
      _ = 2 ^ (8 * s) := by rw [pow_mul]; norm_num
  have h2 : 2 ^ (8 * s) < 2 ^ (5 * K) := Nat.pow_lt_pow_right (by norm_num) (by omega)
  have h3 : (3 ^ s) ^ 5 < (2 ^ K) ^ 5 := by
    rw [← pow_mul 2 K 5, mul_comm K 5]
    omega
  exact lt_of_pow_lt_pow_left₀ 5 (by positivity) h3

/-- **(c)** If `K` steps with `s` odd ones have not dropped (`3 ^ s ≥ 2 ^ K`), then
`5 * K ≤ 8 * s`: at least five eighths of the steps are odd.  The reason is
`3 ^ 5 = 243 < 256 = 2 ^ 8`. -/
theorem five_mul_le_of_not_word_drop {s K : ℕ} (h : ¬ (3 : ℤ) ^ s < 2 ^ K) : 5 * K ≤ 8 * s :=
  five_mul_le_of_not_lt fun h' => h (by exact_mod_cast h')

/-! ### (d) Few words have not dropped -/

/-- (d), general form: the number of words of length `K` that have not dropped, times `2 ^ a`,
is at most `3 ^ K`, for every `a` with `8 * a ≤ 5 * K`. -/
theorem countP_not_word_drop_mul_le (K a : ℕ) (ha : 8 * a ≤ 5 * K) :
    (words K).countP (fun v => decide (¬ (3 : ℤ) ^ ones v < 2 ^ K)) * 2 ^ a ≤ 3 ^ K := by
  refine le_trans (Nat.mul_le_mul_right _ (List.countP_mono_left ?_)) (countP_ones_ge_mul_le K a)
  intro v _ hv
  rw [decide_eq_true_eq] at hv ⊢
  have := five_mul_le_of_not_word_drop hv
  omega

/-- **(d)** Among the `256 ^ j` parity words of length `8 * j`, the number that have not dropped,
times `32 ^ j`, is at most `6561 ^ j`.  So their share is at most `(6561 / 8192) ^ j`. -/
theorem countP_not_word_drop_eight_mul (j : ℕ) :
    (words (8 * j)).countP (fun v => decide (¬ (3 : ℤ) ^ ones v < 2 ^ (8 * j))) * 32 ^ j
      ≤ 6561 ^ j := by
  have h := countP_not_word_drop_mul_le (8 * j) (5 * j) (by omega)
  have e1 : 2 ^ (5 * j) = 32 ^ j := by rw [pow_mul]; norm_num
  have e2 : 3 ^ (8 * j) = 6561 ^ j := by rw [pow_mul]; norm_num
  rwa [e1, e2] at h

/-! ### (e) Transfer to residue classes -/

/-- The residues `r < 2 ^ K` whose parity word has **not dropped at step `K`**: the first `K`
steps from `r` have `s` odd ones with `3 ^ s ≥ 2 ^ K`. -/
def Density.notDropped (K : ℕ) : Finset ℕ :=
  (Finset.range (2 ^ K)).filter fun r => ¬ (3 : ℤ) ^ odds K (r : ℤ) < 2 ^ K

theorem Density.mem_notDropped {K r : ℕ} :
    r ∈ notDropped K ↔ r < 2 ^ K ∧ ¬ (3 : ℤ) ^ odds K (r : ℤ) < 2 ^ K := by
  rw [notDropped, Finset.mem_filter, Finset.mem_range]

theorem Density.toNat_emod_lt (K : ℕ) (n : ℤ) : (n % 2 ^ K).toNat < 2 ^ K := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  have h0 : 0 ≤ n % 2 ^ K := Int.emod_nonneg _ hp.ne'
  have h1 : n % 2 ^ K < 2 ^ K := Int.emod_lt_of_pos _ hp
  zify
  rw [Int.toNat_of_nonneg h0]
  exact h1

/-- The number of odd steps among the first `K` depends only on the residue mod `2 ^ K`. -/
theorem Density.odds_toNat_emod (K : ℕ) (n : ℤ) :
    odds K (((n % 2 ^ K).toNat : ℕ) : ℤ) = odds K n := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  have hc : ((n % 2 ^ K).toNat : ℤ) = n % 2 ^ K :=
    Int.toNat_of_nonneg (Int.emod_nonneg _ hp.ne')
  have e : n % 2 ^ K + 2 ^ K * (n / 2 ^ K) = n := Int.emod_add_mul_ediv n (2 ^ K)
  have h2 := odds_add_two_pow_mul K (n % 2 ^ K) (n / 2 ^ K)
  rw [e] at h2
  rw [hc]
  exact h2.symm

/-- The residue of `n` is in `notDropped K` exactly when the word of `n` has not dropped. -/
theorem Density.mem_notDropped_emod {K : ℕ} {n : ℤ} :
    (n % 2 ^ K).toNat ∈ notDropped K ↔ ¬ (3 : ℤ) ^ odds K n < 2 ^ K := by
  rw [mem_notDropped, odds_toNat_emod]
  exact and_iff_right (toNat_emod_lt K n)

/-- Two residues below `2 ^ K` with the same `K`-step parity word are equal (Terras). -/
theorem Density.eq_of_itin_eq (K : ℕ) {r r' : ℕ} (hr : r < 2 ^ K) (hr' : r' < 2 ^ K)
    (h : itin K (r : ℤ) = itin K (r' : ℤ)) : r = r' := by
  have h1 : (r : ℤ) ≡ (r' : ℤ) [ZMOD ((2 ^ K : ℕ) : ℤ)] := by
    have := (itin_eq_iff_modEq K r r').mp h
    rwa [Nat.cast_pow, Nat.cast_ofNat]
  exact Nat.ModEq.eq_of_lt_of_lt (Int.natCast_modEq_iff.mp h1) hr hr'

theorem Density.card_notDropped_le_countP (K : ℕ) :
    (notDropped K).card ≤ (words K).countP fun v => decide (¬ (3 : ℤ) ^ ones v < 2 ^ K) := by
  have h1 : (notDropped K).card ≤
      ((words K).filter fun v => decide (¬ (3 : ℤ) ^ ones v < 2 ^ K)).toFinset.card := by
    apply Finset.card_le_card_of_injOn (fun r : ℕ => itin K (r : ℤ))
    · intro r hr
      rw [Finset.mem_coe, mem_notDropped] at hr
      rw [Finset.mem_coe, List.mem_toFinset, List.mem_filter, decide_eq_true_eq]
      exact ⟨mem_words_iff.mpr (length_itin K r), hr.2⟩
    · intro r hr r' hr' h
      rw [Finset.mem_coe, mem_notDropped] at hr hr'
      exact eq_of_itin_eq K hr.1 hr'.1 h
  exact h1.trans ((List.toFinset_card_le _).trans_eq List.countP_eq_length_filter.symm)

/-- (e), general form: the number of residues mod `2 ^ K` whose word has not dropped, times
`2 ^ a`, is at most `3 ^ K`, for every `a` with `8 * a ≤ 5 * K`. -/
theorem card_notDropped_mul_le (K a : ℕ) (ha : 8 * a ≤ 5 * K) :
    (notDropped K).card * 2 ^ a ≤ 3 ^ K :=
  (Nat.mul_le_mul_right _ (card_notDropped_le_countP K)).trans
    (countP_not_word_drop_mul_le K a ha)

/-- **(e)** Among the `256 ^ j` residues mod `2 ^ (8 * j)`, the number whose word has not dropped
at step `8 * j`, times `32 ^ j`, is at most `6561 ^ j`: a share of at most `(6561 / 8192) ^ j`. -/
theorem card_notDropped_eight_mul (j : ℕ) : (notDropped (8 * j)).card * 32 ^ j ≤ 6561 ^ j :=
  (Nat.mul_le_mul_right _ (card_notDropped_le_countP (8 * j))).trans
    (countP_not_word_drop_eight_mul j)

/-- **No stage settles every class.**  The all-ones residue `2 ^ K - 1` (the class of `-1`) has
not dropped at step `K`, for every `K`.  So `notDropped K` is never empty. -/
theorem two_pow_sub_one_mem_notDropped (K : ℕ) : 2 ^ K - 1 ∈ notDropped K := by
  have hp : 0 < 2 ^ K := by positivity
  have hc : ((2 ^ K - 1 : ℕ) : ℤ) = -1 + 2 ^ K * 1 := by
    rw [Nat.cast_pred hp]
    push_cast
    ring
  have ho : odds K (((2 ^ K - 1 : ℕ) : ℕ) : ℤ) = K := by
    rw [hc]
    exact (odds_add_two_pow_mul K (-1) 1).trans (odds_neg_one K)
  refine mem_notDropped.mpr ⟨by omega, ?_⟩
  rw [ho]
  have h : (2 : ℤ) ^ K ≤ 3 ^ K := pow_le_pow_left₀ (by norm_num) (by norm_num) K
  omega

/-- The exact count at `K = 8`, by kernel computation: `37` of the `256` residues have not
dropped (the words with at least six odd steps: `28 + 8 + 1`).  The bound
`card_notDropped_eight_mul 1` gives `205`. -/
theorem notDropped_eight_card : (notDropped 8).card = 37 := by
  decide +kernel

/-! ### (f) Every other integer above `3 ^ K` drops -/

/-- **(f)** If `n ≥ 3 ^ K` and the residue of `n` mod `2 ^ K` is not in `notDropped K`, then `n`
is below itself after `K` steps: `T^[K] n < n`. -/
theorem drop_of_not_mem_notDropped {K : ℕ} {n : ℤ} (hn : 3 ^ K ≤ n)
    (h : (n % 2 ^ K).toNat ∉ notDropped K) : T^[K] n < n :=
  drop_of_coef_of_large (not_not.mp (mt mem_notDropped_emod.mpr h)) hn

/-- The converse of (f), for every positive `n`: if the residue of `n` is in `notDropped K`,
then `n` is not below itself after `K` steps. -/
theorem not_drop_of_mem_notDropped {K : ℕ} {n : ℤ} (hn : 0 < n)
    (h : (n % 2 ^ K).toNat ∈ notDropped K) : ¬ T^[K] n < n :=
  fun hd => mem_notDropped_emod.mp h (coef_lt_of_drop hn hd)

/-- Above `3 ^ K`, the residue decides: `T^[K] n < n` exactly when the residue of `n` mod `2 ^ K`
is not in `notDropped K`. -/
theorem drop_iff_not_mem_notDropped {K : ℕ} {n : ℤ} (hn : 3 ^ K ≤ n) :
    T^[K] n < n ↔ (n % 2 ^ K).toNat ∉ notDropped K := by
  have h3 : (0 : ℤ) < 3 ^ K := by positivity
  exact ⟨fun hd hmem => not_drop_of_mem_notDropped (by omega) hmem hd,
    drop_of_not_mem_notDropped hn⟩

/-! ### (g) Counting in windows of consecutive integers -/

/-- A block of `2 ^ K` consecutive integers meets each residue class once.  So if a property `P`
holds for every member of the block whose residue is outside `notDropped K`, at most
`(notDropped K).card` members of the block fail `P`. -/
theorem Density.card_block_le (K : ℕ) (b : ℤ) (P : ℤ → Prop) [DecidablePred P]
    (hP : ∀ n, b ≤ n → n < b + 2 ^ K → (n % 2 ^ K).toNat ∉ notDropped K → P n) :
    ((Finset.Ico b (b + 2 ^ K)).filter fun n => ¬ P n).card ≤ (notDropped K).card := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  apply Finset.card_le_card_of_injOn (fun n : ℤ => (n % 2 ^ K).toNat)
  · intro n hn
    rw [Finset.mem_coe, Finset.mem_filter, Finset.mem_Ico] at hn
    by_contra hmem
    exact hn.2 (hP n hn.1.1 hn.1.2 hmem)
  · intro n hn n' hn' h
    rw [Finset.mem_coe, Finset.mem_filter, Finset.mem_Ico] at hn hn'
    have h' : (n % 2 ^ K).toNat = (n' % 2 ^ K).toNat := h
    have e : n % 2 ^ K = n' % 2 ^ K := by
      rw [← Int.toNat_of_nonneg (Int.emod_nonneg n hp.ne'),
        ← Int.toNat_of_nonneg (Int.emod_nonneg n' hp.ne'), h']
    have hd : (2 : ℤ) ^ K ∣ n - n' := Int.ModEq.dvd (Eq.symm e)
    have h0 := Int.eq_zero_of_abs_lt_dvd hd (by rw [abs_lt]; constructor <;> omega)
    omega

/-- `N` blocks in a row: at most `N * (notDropped K).card` members of the window fail `P`. -/
theorem Density.card_window_le (K N : ℕ) (a : ℤ) (P : ℤ → Prop) [DecidablePred P]
    (hP : ∀ n, a ≤ n → n < a + N * 2 ^ K → (n % 2 ^ K).toNat ∉ notDropped K → P n) :
    ((Finset.Ico a (a + N * 2 ^ K)).filter fun n => ¬ P n).card ≤ N * (notDropped K).card := by
  induction N with
  | zero => simp
  | succ N ih =>
    have hp : (0 : ℤ) < 2 ^ K := by positivity
    have hN : (0 : ℤ) ≤ N * 2 ^ K := by positivity
    have hc : (((N + 1 : ℕ) : ℤ)) * 2 ^ K = N * 2 ^ K + 2 ^ K := by
      push_cast
      ring
    have e : Finset.Ico a (a + ((N + 1 : ℕ) : ℤ) * 2 ^ K) =
        Finset.Ico a (a + N * 2 ^ K) ∪ Finset.Ico (a + N * 2 ^ K) (a + N * 2 ^ K + 2 ^ K) := by
      rw [Finset.Ico_union_Ico_eq_Ico (by linarith) (by linarith), hc, add_assoc]
    have h1 := ih fun n h1 h2 => hP n h1 (by rw [hc]; linarith)
    have h2 := card_block_le K (a + N * 2 ^ K) P
      fun n h1 h2 => hP n (by linarith) (by rw [hc]; linarith)
    have hu := Finset.card_union_le
      ((Finset.Ico a (a + N * 2 ^ K)).filter fun n => ¬ P n)
      ((Finset.Ico (a + N * 2 ^ K) (a + N * 2 ^ K + 2 ^ K)).filter fun n => ¬ P n)
    rw [e, Finset.filter_union, Nat.succ_mul]
    omega

/-- The window count for drops, for any number of steps `K`. -/
theorem Density.card_not_drop_window_le (K N : ℕ) {a : ℤ} (ha : 3 ^ K ≤ a) :
    ((Finset.Ico a (a + N * 2 ^ K)).filter fun n => ¬ T^[K] n < n).card
      ≤ N * (notDropped K).card :=
  card_window_le K N a (fun n => T^[K] n < n)
    fun _ h1 _ h3 => drop_of_not_mem_notDropped (ha.trans h1) h3

/-- **(g) The Terras–Everett count** (Terras 1976, Everett 1977; known).  Take any `N * 2 ^ (8 j)`
consecutive integers starting at some `a ≥ 3 ^ (8 j)`.  The number of them that are **not** below
themselves after `8 j` steps, times `32 ^ j`, is at most `N * 6561 ^ j`.  In words: above
`3 ^ K`, at most a `(6561 / 8192) ^ j` fraction of the integers fail to drop at step `K = 8 j`.
It does not say what the integers that fail at step `K` do later. -/
theorem terras_everett_count (j N : ℕ) {a : ℤ} (ha : 3 ^ (8 * j) ≤ a) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => ¬ T^[8 * j] n < n).card * 32 ^ j
      ≤ N * 6561 ^ j := by
  have h1 := card_not_drop_window_le (8 * j) N ha
  have h2 := card_notDropped_eight_mul j
  calc _ ≤ N * (notDropped (8 * j)).card * 32 ^ j := Nat.mul_le_mul_right _ h1
    _ = N * ((notDropped (8 * j)).card * 32 ^ j) := Nat.mul_assoc _ _ _
    _ ≤ N * 6561 ^ j := Nat.mul_le_mul_left _ h2

/-! ### The share tends to zero -/

theorem Density.bernoulli (j : ℕ) : 6561 ^ j * (6561 + 1631 * j) ≤ 8192 ^ j * 6561 := by
  induction j with
  | zero => norm_num
  | succ j ih =>
    have key : 6561 * (6561 + 1631 * (j + 1)) ≤ 8192 * (6561 + 1631 * j) := by omega
    calc 6561 ^ (j + 1) * (6561 + 1631 * (j + 1))
        = 6561 ^ j * (6561 * (6561 + 1631 * (j + 1))) := by rw [pow_succ, Nat.mul_assoc]
      _ ≤ 6561 ^ j * (8192 * (6561 + 1631 * j)) := Nat.mul_le_mul_left _ key
      _ = 8192 * (6561 ^ j * (6561 + 1631 * j)) := by ring
      _ ≤ 8192 * (8192 ^ j * 6561) := Nat.mul_le_mul_left _ ih
      _ = 8192 ^ (j + 1) * 6561 := by ring

/-- `(8192 / 6561) ^ j ≥ m` as soon as `j ≥ 5 * m`. -/
theorem Density.mul_pow_le_pow {m j : ℕ} (hj : 5 * m ≤ j) : m * 6561 ^ j ≤ 8192 ^ j := by
  have h1 := bernoulli j
  have h2 : 6561 * m ≤ 6561 + 1631 * j := by omega
  have h3 : 6561 ^ j * (6561 * m) ≤ 8192 ^ j * 6561 := (Nat.mul_le_mul_left _ h2).trans h1
  have h4 : m * 6561 ^ j * 6561 ≤ 8192 ^ j * 6561 := by
    calc m * 6561 ^ j * 6561 = 6561 ^ j * (6561 * m) := by ring
      _ ≤ 8192 ^ j * 6561 := h3
  exact Nat.le_of_mul_le_mul_right h4 (by norm_num)

/-- **The share of unsettled residues tends to zero.**  For `j ≥ 5 * m`, at most one in `m` of
the residues mod `2 ^ (8 * j)` has a word that has not dropped at step `8 * j`. -/
theorem card_notDropped_mul_le_two_pow {m j : ℕ} (hj : 5 * m ≤ j) :
    (notDropped (8 * j)).card * m ≤ 2 ^ (8 * j) := by
  have h1 := card_notDropped_eight_mul j
  have h2 := mul_pow_le_pow hj
  have e : 2 ^ (8 * j) * 32 ^ j = 8192 ^ j := by
    rw [pow_mul, ← mul_pow]
    norm_num
  have h3 : (notDropped (8 * j)).card * m * 32 ^ j ≤ 2 ^ (8 * j) * 32 ^ j := by
    calc (notDropped (8 * j)).card * m * 32 ^ j
        = m * ((notDropped (8 * j)).card * 32 ^ j) := by ring
      _ ≤ m * 6561 ^ j := Nat.mul_le_mul_left _ h1
      _ ≤ 8192 ^ j := h2
      _ = 2 ^ (8 * j) * 32 ^ j := e.symm
  exact Nat.le_of_mul_le_mul_right h3 (by positivity)

/-- **Almost every integer above `3 ^ K` drops at step `K`.**  For `j ≥ 5 * m` and `K = 8 * j`:
in any `N * 2 ^ K` consecutive integers starting at some `a ≥ 3 ^ K`, at most one in `m` is not
below itself after `K` steps. -/
theorem almost_all_drop {m j : ℕ} (hj : 5 * m ≤ j) (N : ℕ) {a : ℤ} (ha : 3 ^ (8 * j) ≤ a) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => ¬ T^[8 * j] n < n).card * m
      ≤ N * 2 ^ (8 * j) := by
  have h1 := card_not_drop_window_le (8 * j) N ha
  have h2 := card_notDropped_mul_le_two_pow hj
  calc _ ≤ N * (notDropped (8 * j)).card * m := Nat.mul_le_mul_right _ h1
    _ = N * ((notDropped (8 * j)).card * m) := Nat.mul_assoc _ _ _
    _ ≤ N * 2 ^ (8 * j) := Nat.mul_le_mul_left _ h2

/-! ### Natural density -/

/-- Among `1, …, X`, the integers not below themselves after `K` steps number at most
`3 ^ K + (X / 2 ^ K + 1) * (notDropped K).card`: everything below `3 ^ K`, plus the count in
enough blocks above `3 ^ K` to cover `X`. -/
theorem Density.card_initial_le (K X : ℕ) :
    ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[K] n < n).card
      ≤ 3 ^ K + (X / 2 ^ K + 1) * (notDropped K).card := by
  have hsub : ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[K] n < n) ⊆
      Finset.Ico (0 : ℤ) ((3 ^ K : ℕ) : ℤ) ∪
        (Finset.Ico ((3 : ℤ) ^ K) (3 ^ K + ((X / 2 ^ K + 1 : ℕ) : ℤ) * 2 ^ K)).filter
          fun n => ¬ T^[K] n < n := by
    intro n hn
    rw [Finset.mem_filter, Finset.mem_Icc] at hn
    rw [Finset.mem_union, Finset.mem_Ico, Finset.mem_filter, Finset.mem_Ico]
    have hX : X < 2 ^ K * (X / 2 ^ K + 1) := Nat.lt_mul_div_succ X (by positivity)
    have hX' : (X : ℤ) < ((X / 2 ^ K + 1 : ℕ) : ℤ) * 2 ^ K := by
      have h : ((X : ℕ) : ℤ) < ((2 ^ K * (X / 2 ^ K + 1) : ℕ) : ℤ) := by exact_mod_cast hX
      rw [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, mul_comm] at h
      exact h
    have h3 : (0 : ℤ) < 3 ^ K := by positivity
    rcases lt_or_ge n ((3 : ℤ) ^ K) with h | h
    · left
      exact ⟨by omega, by push_cast; exact h⟩
    · right
      exact ⟨⟨h, by linarith [hn.1.2]⟩, hn.2⟩
  have hc0 : (Finset.Ico (0 : ℤ) ((3 ^ K : ℕ) : ℤ)).card = 3 ^ K := by
    rw [Int.card_Ico, sub_zero, Int.toNat_natCast]
  calc ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[K] n < n).card
      ≤ _ := Finset.card_le_card hsub
    _ ≤ _ + _ := Finset.card_union_le _ _
    _ ≤ 3 ^ K + (X / 2 ^ K + 1) * (notDropped K).card := by
      rw [hc0]
      exact Nat.add_le_add_left (card_not_drop_window_le K _ le_rfl) _

theorem Density.card_initial_mul_le {m j X : ℕ} (hj : 5 * (2 * m) ≤ j)
    (hX : 2 * m * 3 ^ (8 * j) + 2 ^ (8 * j) ≤ X) :
    ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * m ≤ X := by
  have h1 := card_initial_le (8 * j) X
  have h2 : (notDropped (8 * j)).card * (2 * m) ≤ 2 ^ (8 * j) :=
    card_notDropped_mul_le_two_pow hj
  have h3 : X / 2 ^ (8 * j) * 2 ^ (8 * j) ≤ X := Nat.div_mul_le_self X _
  have h4 : ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * (2 * m)
      ≤ 2 * X := by
    calc ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * (2 * m)
        ≤ (3 ^ (8 * j) + (X / 2 ^ (8 * j) + 1) * (notDropped (8 * j)).card) * (2 * m) :=
          Nat.mul_le_mul_right _ h1
      _ = 2 * m * 3 ^ (8 * j)
          + (X / 2 ^ (8 * j) + 1) * ((notDropped (8 * j)).card * (2 * m)) := by ring
      _ ≤ 2 * m * 3 ^ (8 * j) + (X / 2 ^ (8 * j) + 1) * 2 ^ (8 * j) :=
          Nat.add_le_add_left (Nat.mul_le_mul_left _ h2) _
      _ = 2 * m * 3 ^ (8 * j) + 2 ^ (8 * j) + X / 2 ^ (8 * j) * 2 ^ (8 * j) := by ring
      _ ≤ X + X := Nat.add_le_add hX h3
      _ = 2 * X := by ring
  have h5 : 2 * (((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * m)
      ≤ 2 * X := by
    calc 2 * (((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * m)
        = ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[8 * j] n < n).card * (2 * m) := by ring
      _ ≤ 2 * X := h4
  exact Nat.le_of_mul_le_mul_left h5 (by norm_num)

/-- **Density of the integers that have not dropped at a fixed step.**  For every `m` there are a
number of steps `K` and a threshold `X₀` such that, for every `X ≥ X₀`, at most `X / m` of the
integers `1, …, X` are not below themselves after `K` steps.  (Here `K = 80 m` and
`X₀ = 2 m * 3 ^ K + 2 ^ K`; neither is optimised.) -/
theorem density_not_dropped (m : ℕ) : ∃ K X₀ : ℕ, ∀ X : ℕ, X₀ ≤ X →
    ((Finset.Icc (1 : ℤ) X).filter fun n => ¬ T^[K] n < n).card * m ≤ X :=
  ⟨8 * (5 * (2 * m)), 2 * m * 3 ^ (8 * (5 * (2 * m))) + 2 ^ (8 * (5 * (2 * m))),
    fun _ hX => card_initial_mul_le le_rfl hX⟩

/-- **The Terras–Everett density theorem** (Terras 1976, Everett 1977; known).  The positive
integers that never fall below themselves have upper density zero: for every `m` there is `X₀`
such that, for every `X ≥ X₀`, any set `S` of positive integers up to `X`, none of which is ever
below itself (`T^[k] n ≥ n` for all `k`), has at most `X / m` elements.

This is a statement about almost all integers.  It does not say the set is finite, it names no
integer that drops, and it does not prove the Collatz conjecture. -/
theorem terras_everett_density (m : ℕ) : ∃ X₀ : ℕ, ∀ X : ℕ, X₀ ≤ X → ∀ S : Finset ℤ,
    (∀ n ∈ S, 0 < n ∧ n ≤ X ∧ ∀ k, ¬ T^[k] n < n) → S.card * m ≤ X := by
  obtain ⟨K, X₀, h⟩ := density_not_dropped m
  refine ⟨X₀, fun X hX S hS => ?_⟩
  refine le_trans (Nat.mul_le_mul_right _ (Finset.card_le_card ?_)) (h X hX)
  intro n hn
  obtain ⟨h0, h1, h2⟩ := hS n hn
  rw [Finset.mem_filter, Finset.mem_Icc]
  exact ⟨⟨by omega, h1⟩, h2 K⟩

/-! ### The `−1` test: the same count on the negative integers -/

/-- On the negative integers a word drop always moves the integer towards zero, with no size
condition: if `n < 0` and `3 ^ s < 2 ^ K` then `n < T^[K] n`. -/
theorem neg_rise_of_word_drop {n : ℤ} {K : ℕ} (hn : n < 0)
    (h : (3 : ℤ) ^ odds K n < 2 ^ K) : n < T^[K] n := by
  have e := orbit_formula K n
  have hc := carry_nonneg K n
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  have h1 : (2 : ℤ) ^ K * n < 3 ^ odds K n * n := mul_lt_mul_of_neg_right h hn
  have h2 : (2 : ℤ) ^ K * n < 2 ^ K * T^[K] n := by linarith
  exact lt_of_mul_lt_mul_left h2 hp.le

/-- **The `−1` test.**  The count of `terras_everett_count` holds for every window of negative
integers, with "moves towards zero" (`n < T^[8 j] n`) in place of "falls below itself", and with
no size condition.  The negative integers have the cycles through `−1`, `−5` and `−17`
(`cycle_neg_one`, `cycle_neg_five`, `cycle_neg_seventeen`).  So a density statement of this kind
is true where the analogue of the Collatz conjecture is false: it cannot rule out a cycle. -/
theorem terras_everett_count_neg (j N : ℕ) {a : ℤ} (ha : a + N * 2 ^ (8 * j) ≤ 0) :
    ((Finset.Ico a (a + N * 2 ^ (8 * j))).filter fun n => ¬ n < T^[8 * j] n).card * 32 ^ j
      ≤ N * 6561 ^ j := by
  have h1 := card_window_le (8 * j) N a (fun n => n < T^[8 * j] n)
    fun n _ h2 h3 => neg_rise_of_word_drop (by linarith)
      (not_not.mp (mt mem_notDropped_emod.mpr h3))
  have h2 := card_notDropped_eight_mul j
  calc _ ≤ N * (notDropped (8 * j)).card * 32 ^ j := Nat.mul_le_mul_right _ h1
    _ = N * ((notDropped (8 * j)).card * 32 ^ j) := Nat.mul_assoc _ _ _
    _ ≤ N * 6561 ^ j := Nat.mul_le_mul_left _ h2

end Collatz
