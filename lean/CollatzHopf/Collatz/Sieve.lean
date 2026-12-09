import Collatz.Statement

/-!
# The Terras–Everett sieve at finite stages

The first `K` steps of the Terras map read only the residue of `n` mod `2 ^ K` (Terras 1976,
Everett 1977).  So if one positive member of a residue class mod `2 ^ K` has fallen below itself
within `K` steps, every larger member of the class has too (`drop_of_class`), and the residue
classes can be sieved: at stage `K` the classes that have dropped are settled, and the rest, the
**survivors**, are not.  Terras and Everett showed that the density of the survivors tends to
`0`.  This file machine-checks the finite stages of that sieve.  Everything in it is known, and
nothing in it is a proof of the Collatz conjecture.

* `dropsWithin K n` — a computable check that some `j` with `1 ≤ j ≤ K` has `T^[j] n < n`
  (`dropsWithin_iff`).
* `rep K r` — the member of the class `r mod 2 ^ K` that is tested: `r` itself, except that the
  residues `0` and `1` are represented by `2 ^ K` and `2 ^ K + 1` (the integers `0` and `1` do
  not drop).  Every `n > 1` is `rep K r + 2 ^ K * t` with `t ≥ 0` (`exists_eq_rep_add`).
* `survivors K` — the residues `r < 2 ^ K` whose representative does not drop within `K` steps.
* `drops_of_not_survivor` — **the sieve**: an integer `n > 1` whose residue mod `2 ^ K` is not a
  survivor falls below itself within `K` steps.
* `survivors_length_table` — the survivor counts for `K = 0, …, 16`, computed by the kernel.
* `sieve_16`, `survivors_16_length` — the largest stage checked here: all but `2114` of the
  `65536` classes mod `2 ^ 16` drop within `16` steps.

**Why no finite stage finishes.**  The survivor set is never empty: the residue `2 ^ K - 1`
survives every stage (`two_pow_sub_one_mem_survivors`, `survivors_ne_nil`).  The survivor counts
grow with `K`: `19` at `K = 8`, `2114` at `K = 16`.  For the *coefficient* form of the count
(classes whose parity word has not dropped) Lagarias's 1985 survey gives the bound
`2 ^ (0.95 K)`, that is, density at most `2 ^ (-0.05 K)`; the count here agrees with that form
for `K ≤ 16` by computation (see below).  The density tends to `0`; the number of unsettled
classes does not.  So each stage settles a larger fraction of the integers and none settles all
of them.

**The gap.**  `SurvivorFree` says that no integer above `1` lies in every survivor set.  It is
equivalent to the Collatz conjecture (`conjecture_iff_survivorFree`), by an elementary argument
in both directions.  So it is a restatement, not progress, and it is open.
-/

namespace Collatz

open PoSW

/-! ### A computable drop check -/

/-- The loop behind `dropsWithin`: with `fuel` steps left and current value `cur`, take one Terras
step and report whether the new value is below `n`; otherwise continue. -/
def dropsAux (n : ℤ) : ℕ → ℤ → Bool
  | 0, _ => false
  | fuel + 1, cur => decide (T cur < n) || dropsAux n fuel (T cur)

/-- `dropsWithin K n` is `true` exactly when `T^[j] n < n` for some `1 ≤ j ≤ K`
(see `dropsWithin_iff`). -/
def dropsWithin (K : ℕ) (n : ℤ) : Bool := dropsAux n K n

/-- Soundness of the loop, started at the `i`-th iterate: a `true` answer comes from a drop at
some step `j` with `i < j ≤ i + fuel`. -/
theorem dropsAux_sound (n : ℤ) (fuel : ℕ) :
    ∀ i : ℕ, dropsAux n fuel (T^[i] n) = true → ∃ j, i < j ∧ j ≤ i + fuel ∧ T^[j] n < n := by
  induction fuel with
  | zero => intro i h; simp [dropsAux] at h
  | succ fuel ih =>
    intro i h
    rw [dropsAux, Bool.or_eq_true, decide_eq_true_eq, ← Function.iterate_succ_apply' T i n] at h
    rcases h with h | h
    · exact ⟨i + 1, by omega, by omega, h⟩
    · obtain ⟨j, h1, h2, h3⟩ := ih (i + 1) h
      exact ⟨j, by omega, by omega, h3⟩

/-- Completeness of the loop, started at the `i`-th iterate: a drop at a step `j` with
`i < j ≤ i + fuel` is found. -/
theorem dropsAux_complete (n : ℤ) (fuel : ℕ) :
    ∀ i j : ℕ, i < j → j ≤ i + fuel → T^[j] n < n → dropsAux n fuel (T^[i] n) = true := by
  induction fuel with
  | zero => intro i j h1 h2 _; omega
  | succ fuel ih =>
    intro i j h1 h2 h3
    rw [dropsAux, Bool.or_eq_true, decide_eq_true_eq, ← Function.iterate_succ_apply' T i n]
    rcases eq_or_lt_of_le (show i + 1 ≤ j by omega) with h | h
    · subst h
      exact Or.inl h3
    · right; exact ih (i + 1) j h (by omega) h3

/-- Soundness of the check: if `dropsWithin K n` evaluates to `true` then `n` falls below itself
at some step `j` with `1 ≤ j ≤ K`. -/
theorem dropsWithin_sound {K : ℕ} {n : ℤ} (h : dropsWithin K n = true) :
    ∃ j, 0 < j ∧ j ≤ K ∧ T^[j] n < n := by
  obtain ⟨j, h1, h2, h3⟩ := dropsAux_sound n K 0 h
  exact ⟨j, h1, by omega, h3⟩

/-- Completeness of the check: a drop at some step `j` with `1 ≤ j ≤ K` is found. -/
theorem dropsWithin_complete {K : ℕ} {n : ℤ} {j : ℕ} (hj : 0 < j) (hjK : j ≤ K)
    (h : T^[j] n < n) : dropsWithin K n = true :=
  dropsAux_complete n K 0 j hj (by omega) h

/-- The check computes exactly "falls below itself within `K` steps". -/
theorem dropsWithin_iff {K : ℕ} {n : ℤ} :
    dropsWithin K n = true ↔ ∃ j, 0 < j ∧ j ≤ K ∧ T^[j] n < n :=
  ⟨dropsWithin_sound, fun ⟨_, h1, h2, h3⟩ => dropsWithin_complete h1 h2 h3⟩

/-! ### Representatives and survivors -/

/-- The representative of the residue class `r mod 2 ^ K` (for `r < 2 ^ K`) used by the sieve:
`r` itself, except that `0` and `1` are replaced by `2 ^ K` and `2 ^ K + 1`, because the
integers `0` and `1` do not fall below themselves. -/
def rep (K : ℕ) (r : ℕ) : ℤ := if r < 2 then (r : ℤ) + 2 ^ K else r

/-- The representative is a positive integer. -/
theorem rep_pos (K r : ℕ) : 0 < rep K r := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  unfold rep
  split_ifs with h <;> omega

/-- Every integer `n > 1` is the representative of its residue class mod `2 ^ K` plus a
non-negative multiple of `2 ^ K`. -/
theorem exists_eq_rep_add (K : ℕ) {n : ℤ} (hn : 1 < n) :
    ∃ t : ℤ, 0 ≤ t ∧ n = rep K (n % 2 ^ K).toNat + 2 ^ K * t := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  have h0 : 0 ≤ n % 2 ^ K := Int.emod_nonneg _ hp.ne'
  have hd : 2 ^ K * (n / 2 ^ K) + n % 2 ^ K = n := Int.mul_ediv_add_emod n (2 ^ K)
  have hc : ((n % 2 ^ K).toNat : ℤ) = n % 2 ^ K := Int.toNat_of_nonneg h0
  unfold rep
  split_ifs with h
  · have h2 : n % 2 ^ K < 2 := by rw [← hc]; exact_mod_cast h
    have hq : 0 < n / 2 ^ K := by
      by_contra hq
      have := mul_nonpos_of_nonneg_of_nonpos hp.le (not_lt.mp hq)
      omega
    exact ⟨n / 2 ^ K - 1, by omega, by rw [hc]; linarith⟩
  · exact ⟨n / 2 ^ K, Int.ediv_nonneg (by omega) hp.le, by rw [hc]; linarith⟩

/-- The **survivors** of stage `K`: the residues `r < 2 ^ K` whose representative `rep K r` has
not fallen below itself within `K` steps. -/
def survivors (K : ℕ) : List ℕ :=
  (List.range (2 ^ K)).filter (fun r => !dropsWithin K (rep K r))

/-- Membership in the survivor list, spelled out. -/
theorem mem_survivors {K r : ℕ} :
    r ∈ survivors K ↔ r < 2 ^ K ∧ ∀ j, 0 < j → j ≤ K → rep K r ≤ T^[j] (rep K r) := by
  simp only [survivors, List.mem_filter, List.mem_range, Bool.not_eq_true', ← Bool.not_eq_true,
    dropsWithin_iff, not_exists, not_and, not_lt]

/-! ### The sieve -/

/-- **The finite Terras–Everett sieve** (Terras 1976, Everett 1977; known).  If the residue of
`n > 1` mod `2 ^ K` is not a survivor of stage `K`, then `n` falls below itself within `K` steps.
This says nothing about the integers whose residue *is* a survivor. -/
theorem drops_of_not_survivor (K : ℕ) {n : ℤ} (hn : 1 < n)
    (h : (n % 2 ^ K).toNat ∉ survivors K) : ∃ j, 0 < j ∧ j ≤ K ∧ T^[j] n < n := by
  have hp : (0 : ℤ) < 2 ^ K := by positivity
  obtain ⟨t, ht, hnt⟩ := exists_eq_rep_add K hn
  have hlt : (n % 2 ^ K).toNat < 2 ^ K := by
    have h0 : 0 ≤ n % 2 ^ K := Int.emod_nonneg _ hp.ne'
    have h1 : n % 2 ^ K < 2 ^ K := Int.emod_lt_of_pos _ hp
    zify
    rw [Int.toNat_of_nonneg h0]
    exact h1
  have hd : dropsWithin K (rep K (n % 2 ^ K).toNat) = true := by
    by_contra hc
    apply h
    simp only [survivors, List.mem_filter, List.mem_range]
    exact ⟨hlt, by simpa using hc⟩
  obtain ⟨j, hj0, hjK, hj⟩ := dropsWithin_sound hd
  refine ⟨j, hj0, hjK, ?_⟩
  have h2 : (2 : ℤ) ^ K = 2 ^ j * 2 ^ (K - j) := by
    rw [← pow_add]
    congr 1
    omega
  have key := drop_of_class (rep_pos K _) hj (t := 2 ^ (K - j) * t)
    (mul_nonneg (by positivity) ht)
  have e : rep K (n % 2 ^ K).toNat + 2 ^ j * (2 ^ (K - j) * t) = n := by
    rw [← mul_assoc, ← h2]
    exact hnt.symm
  rwa [e] at key

/-! ### No stage is empty -/

/-- One Terras step from an odd integer `2 m - 1` gives `3 m - 1`. -/
theorem T_two_mul_sub_one (m : ℤ) : T (2 * m - 1) = 3 * m - 1 := by
  rw [T_odd (by omega)]
  omega

/-- An integer that is `-1` mod `2 ^ j` takes `j` odd steps in a row:
`T^[j] (2 ^ j * m - 1) = 3 ^ j * m - 1`.  (Classical.) -/
theorem iterate_two_pow_mul_sub_one (j : ℕ) (m : ℤ) :
    T^[j] (2 ^ j * m - 1) = 3 ^ j * m - 1 := by
  induction j generalizing m with
  | zero => simp
  | succ j ih =>
    rw [Function.iterate_succ_apply,
      show (2 : ℤ) ^ (j + 1) * m - 1 = 2 * (2 ^ j * m) - 1 by ring, T_two_mul_sub_one,
      show (3 : ℤ) * (2 ^ j * m) - 1 = 2 ^ j * (3 * m) - 1 by ring, ih]
    ring

/-- The positive members of the class `-1 mod 2 ^ K` do not fall below themselves in the first
`K` steps. -/
theorem le_iterate_two_pow_mul_sub_one {K j : ℕ} (hj : j ≤ K) {t : ℤ} (ht : 0 ≤ t) :
    2 ^ K * t - 1 ≤ T^[j] (2 ^ K * t - 1) := by
  have e : (2 : ℤ) ^ K * t - 1 = 2 ^ j * (2 ^ (K - j) * t) - 1 := by
    rw [← mul_assoc, ← pow_add]
    congr 3
    omega
  rw [e, iterate_two_pow_mul_sub_one]
  have h23 : (2 : ℤ) ^ j ≤ 3 ^ j := pow_le_pow_left₀ (by norm_num) (by norm_num) j
  have h0 : (0 : ℤ) ≤ 2 ^ (K - j) * t := mul_nonneg (by positivity) ht
  have := mul_le_mul_of_nonneg_right h23 h0
  linarith

/-- **Every stage has a survivor**: the all-ones residue `2 ^ K - 1` is never sieved out.
(Classical: these integers climb for `K` steps.)  So no finite stage of the sieve settles every
residue class. -/
theorem two_pow_sub_one_mem_survivors (K : ℕ) : 2 ^ K - 1 ∈ survivors K := by
  have hp : 0 < 2 ^ K := by positivity
  have hc : ((2 ^ K - 1 : ℕ) : ℤ) = 2 ^ K - 1 := by
    rw [Nat.cast_pred hp]
    push_cast
    rfl
  rw [mem_survivors]
  refine ⟨by omega, fun j _ hjK => ?_⟩
  obtain ⟨t, ht, hrep⟩ : ∃ t : ℤ, 0 ≤ t ∧ rep K (2 ^ K - 1) = 2 ^ K * t - 1 := by
    unfold rep
    split_ifs with h
    · exact ⟨2, by norm_num, by rw [hc]; ring⟩
    · exact ⟨1, by norm_num, by rw [hc]; ring⟩
  rw [hrep]
  exact le_iterate_two_pow_mul_sub_one hjK ht

/-- The survivor list of every stage is non-empty: the sieve never finishes at a finite stage. -/
theorem survivors_ne_nil (K : ℕ) : survivors K ≠ [] :=
  List.ne_nil_of_mem (two_pow_sub_one_mem_survivors K)

/-! ### The same computation on `ℕ`, for the kernel

The survivor lists are evaluated by the Lean kernel.  The kernel computes with natural-number
literals natively but unfolds integer arithmetic step by step, so the lists are evaluated through
a copy of the loop on `ℕ` (`survivorsNat`), proved equal to `survivors`
(`survivors_eq_survivorsNat`).  This changes the speed of the check, not what is checked. -/

/-- The Terras step on `ℕ`. -/
def Tnat (m : ℕ) : ℕ := bif Nat.beq (m % 2) 0 then m / 2 else (3 * m + 1) / 2

/-- On a natural number the Terras map is `Tnat`. -/
theorem T_natCast (m : ℕ) : T (m : ℤ) = (Tnat m : ℤ) := by
  unfold Tnat
  rcases Nat.mod_two_eq_zero_or_one m with h | h
  · rw [T_even (n := (m : ℤ)) (by omega), h]
    change (m : ℤ) / 2 = ((m / 2 : ℕ) : ℤ)
    omega
  · rw [T_odd (n := (m : ℤ)) (by omega), h]
    change (3 * (m : ℤ) + 1) / 2 = (((3 * m + 1) / 2 : ℕ) : ℤ)
    omega

/-- `dropsAux` on `ℕ`. -/
def dropsAuxNat (n : ℕ) : ℕ → ℕ → Bool
  | 0, _ => false
  | fuel + 1, cur => bif Nat.ble n (Tnat cur) then dropsAuxNat n fuel (Tnat cur) else true

/-- On natural numbers the loop `dropsAux` is `dropsAuxNat`. -/
theorem dropsAux_natCast (n fuel : ℕ) :
    ∀ cur : ℕ, dropsAux (n : ℤ) fuel (cur : ℤ) = dropsAuxNat n fuel cur := by
  induction fuel with
  | zero => intro cur; rfl
  | succ fuel ih =>
    intro cur
    rw [dropsAux, dropsAuxNat, T_natCast, ih]
    rcases Nat.lt_or_ge (Tnat cur) n with h | h
    · have h1 : Nat.ble n (Tnat cur) = false := by
        rw [← Bool.not_eq_true, Nat.ble_eq]
        omega
      have h2 : (Tnat cur : ℤ) < (n : ℤ) := by exact_mod_cast h
      rw [h1, decide_eq_true h2]
      rfl
    · have h1 : Nat.ble n (Tnat cur) = true := by
        rw [Nat.ble_eq]
        exact h
      have h2 : ¬ (Tnat cur : ℤ) < (n : ℤ) := by
        have : (n : ℤ) ≤ (Tnat cur : ℤ) := by exact_mod_cast h
        omega
      rw [h1, decide_eq_false h2]
      rfl

/-- `dropsWithin` on `ℕ`. -/
def dropsWithinNat (K n : ℕ) : Bool := dropsAuxNat n K n

/-- On a natural number the check `dropsWithin` is `dropsWithinNat`. -/
theorem dropsWithin_natCast (K n : ℕ) : dropsWithin K (n : ℤ) = dropsWithinNat K n :=
  dropsAux_natCast n K n

/-- `rep` on `ℕ`. -/
def repNat (K r : ℕ) : ℕ := bif Nat.blt r 2 then r + 2 ^ K else r

/-- The representative `rep K r` is the natural number `repNat K r`. -/
theorem rep_eq_natCast (K r : ℕ) : rep K r = (repNat K r : ℤ) := by
  unfold rep repNat
  rcases Nat.lt_or_ge r 2 with h | h
  · have h1 : Nat.blt r 2 = true := by
      rw [Nat.blt_eq]
      exact h
    rw [ite_eq_left h, h1, Bool.cond_true]
    push_cast
    rfl
  · have h1 : Nat.blt r 2 = false := by
      rw [← Bool.not_eq_true, Nat.blt_eq]
      omega
    rw [ite_eq_right (by omega), h1, Bool.cond_false]

/-- `survivors` on `ℕ`. -/
def survivorsNat (K : ℕ) : List ℕ :=
  (List.range (2 ^ K)).filter (fun r => !dropsWithinNat K (repNat K r))

/-- The two computations give the same survivor list. -/
theorem survivors_eq_survivorsNat (K : ℕ) : survivors K = survivorsNat K := by
  unfold survivors survivorsNat
  congr 1
  funext r
  rw [rep_eq_natCast, dropsWithin_natCast]

/-! ### Survivor counts, computed by the kernel

The counts for `K = 0 … 16` are the terms `a(0), …, a(16)` of OEIS A076227 (offset `0`:
`1, 1, 1, 2, 3, 4, 8, 13, 19, 38, 64, 128, 226, 367, 734, 1295, 2114`), the number of residues
mod `2 ^ K` whose *coefficient* stopping time
exceeds `K` (no `j ≤ K` with `3 ^ s < 2 ^ j`, where `s` counts the odd steps among the first `j`).
The definition here is different: it tests an actual drop of the representative `rep K r`.  A drop
at step `j` forces `3 ^ s < 2 ^ j`, so every residue counted by A076227 is a survivor here; the
other inclusion would follow from Terras's coefficient stopping time conjecture, which is open.
So the agreement below is a computed fact for `K ≤ 16`, not something assumed and not something
proved for all `K`. -/

/-- **Survivor counts for `K = 0, 1, …, 16`**, evaluated by the kernel (no `native_decide`).
They equal the terms `a(0), …, a(16)` of OEIS A076227 (which has offset `0`). -/
theorem survivors_length_table :
    (List.range 17).map (fun K => (survivors K).length) =
      [1, 1, 1, 2, 3, 4, 8, 13, 19, 38, 64, 128, 226, 367, 734, 1295, 2114] := by
  simp only [survivors_eq_survivorsNat]
  decide +kernel

/-- The three survivors mod `16`: the classes `7`, `11` and `15`. -/
theorem survivors_4 : survivors 4 = [7, 11, 15] := by
  rw [survivors_eq_survivorsNat]
  decide +kernel

/-- Reading one entry off a table of the form `(List.range n).map f = l`. -/
theorem eq_getD_of_map_range_eq {f : ℕ → ℕ} {n : ℕ} {l : List ℕ}
    (h : (List.range n).map f = l) {K : ℕ} (hK : K < n) : f K = l.getD K 0 := by
  subst h
  simp [hK]

/-- Stage 4: `3` of the `16` classes survive. -/
theorem survivors_4_length : (survivors 4).length = 3 := by
  have h := eq_getD_of_map_range_eq survivors_length_table (K := 4) (by norm_num)
  exact h

/-- Stage 8: `19` of the `256` classes survive. -/
theorem survivors_8_length : (survivors 8).length = 19 := by
  have h := eq_getD_of_map_range_eq survivors_length_table (K := 8) (by norm_num)
  exact h

/-- Stage 10: `64` of the `1024` classes survive. -/
theorem survivors_10_length : (survivors 10).length = 64 := by
  have h := eq_getD_of_map_range_eq survivors_length_table (K := 10) (by norm_num)
  exact h

/-- Stage 12: `226` of the `4096` classes survive. -/
theorem survivors_12_length : (survivors 12).length = 226 := by
  have h := eq_getD_of_map_range_eq survivors_length_table (K := 12) (by norm_num)
  exact h

/-- Stage 16: `2114` of the `65536` classes survive. -/
theorem survivors_16_length : (survivors 16).length = 2114 := by
  have h := eq_getD_of_map_range_eq survivors_length_table (K := 16) (by norm_num)
  exact h

/-! ### The largest stage checked here -/

/-- **The sieve at stage 16** (Terras 1976, Everett 1977; known).  Every integer `n > 1` whose
residue mod `65536` is not one of the `2114` survivors falls below itself within `16` steps.
By `survivors_16_length` that is `63422` of the `65536` classes: about `96.77 %` of all integers
drop within `16` steps, and this theorem says nothing about the remaining `3.23 %`. -/
theorem sieve_16 : ∀ n : ℤ, 1 < n → (n % 2 ^ 16).toNat ∉ survivors 16 →
    ∃ j, 0 < j ∧ j ≤ 16 ∧ T^[j] n < n :=
  fun _ hn h => drops_of_not_survivor 16 hn h

/-! ### The gap -/

/-- **The open statement.**  No integer above `1` has its residue in every survivor set: for each
`n > 1` some stage `K` of the sieve removes the class of `n`.  This is equivalent to the Collatz
conjecture (`conjecture_iff_survivorFree`) and is not proved here or anywhere. -/
def SurvivorFree : Prop := ∀ n : ℤ, 1 < n → ∃ K : ℕ, (n % 2 ^ K).toNat ∉ survivors K

/-- If every integer above `1` is eventually sieved out, the Collatz conjecture follows.
(The reduction to "every `n > 1` drops" is classical.) -/
theorem conjecture_of_survivorFree (h : SurvivorFree) : Conjecture := by
  apply conjecture_of_drops
  intro n hn
  obtain ⟨K, hK⟩ := h n hn
  obtain ⟨j, -, -, hj⟩ := drops_of_not_survivor K hn hK
  exact ⟨j, hj⟩

/-- The converse: if every `n > 1` drops, then every `n > 1` is eventually sieved out.  The reason
is elementary: once `2 ^ K > n` the representative of the class of `n` is `n` itself, so any
stage `K` with `2 ^ K > n` that is at least the dropping time of `n` removes it. -/
theorem survivorFree_of_drops (h : Drops) : SurvivorFree := by
  intro n hn
  obtain ⟨j, hj⟩ := h n hn
  have hj0 : 0 < j := by
    rcases Nat.eq_zero_or_pos j with h0 | h0
    · subst h0
      simp at hj
    · exact h0
  refine ⟨j + n.toNat, fun hmem => ?_⟩
  have hc : (n.toNat : ℤ) = n := Int.toNat_of_nonneg (by omega)
  have hlt : n < 2 ^ (j + n.toNat) := by
    have h1 : n.toNat < 2 ^ n.toNat := Nat.lt_two_pow_self
    have h2 : 2 ^ n.toNat ≤ 2 ^ (j + n.toNat) := Nat.pow_le_pow_right (by norm_num) (by omega)
    have h3 : n.toNat < 2 ^ (j + n.toNat) := lt_of_lt_of_le h1 h2
    rw [← hc]
    exact_mod_cast h3
  rw [Int.emod_eq_of_lt (by omega) hlt] at hmem
  have hrep : rep (j + n.toNat) n.toNat = n := by
    unfold rep
    rw [ite_eq_right (by omega), hc]
  have hsurv := (mem_survivors.mp hmem).2 j hj0 (by omega)
  rw [hrep] at hsurv
  omega

/-- **`SurvivorFree` is the Collatz conjecture, restated.**  Both directions are elementary, so
this is a reformulation and not progress. -/
theorem conjecture_iff_survivorFree : Conjecture ↔ SurvivorFree :=
  ⟨fun h => survivorFree_of_drops (drops_of_conjecture h), conjecture_of_survivorFree⟩

end Collatz
