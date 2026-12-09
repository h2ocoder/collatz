import Collatz.Energy

/-!
# Copy levels: how the sieve picture grows

Draw the residues mod `2 ^ K` as boxes and mark a box when its parity word has dropped (the
multiplier `3 ^ s / 2 ^ j` has gone below `1` at some step `j ≤ K`).  Going from level `K` to
level `K + 1` every box splits into two, `r` and `r + 2 ^ K`.  This file proves what happens to
the unmarked ("surviving") boxes.

* `wordSurvives_add`: the level-`K` picture has period `2 ^ K`.
* `parity_flip`: the two halves of a box take different steps at step `K`: one odd, one even.
* `wordSurvives_succ_of_odd`: the half that takes the odd step always survives.
* `wordSurvives_succ_of_even`: the half that takes the even step survives exactly when
  `3 ^ s` is still at least `2 ^ (K + 1)`.
* `copy_level`: **if the octave from `2 ^ K` to `2 ^ (K + 1)` contains no power of three, level
  `K + 1` is level `K` drawn twice.**  Nothing new is marked.
* `stamp_level`: if the octave contains `3 ^ s₀`, the newly marked boxes are exactly the even
  halves of the survivors with exactly `s₀` odd steps.
* `exists_stamped`, `copy_level_iff`: and at least one box is newly marked then.  So level
  `K + 1` is level `K` drawn twice **exactly when** the octave contains no power of three.
* `card_survivorSet_succ_of_emptyOctave`: at a copy level the number of survivors exactly doubles.
* `emptyOctave_2`, `_5`, `_8`, `_10`, `_13`, `_16`: the first copy levels are `3, 6, 9, 11, 14, 17`.
* `survivorSet_five`, `survivorSet_six`: the survivors mod 32 are `7, 15, 27, 31`; mod 64 they
  are those four and the same four plus 32.

The copy levels are the integers `⌊j · log 3 / log (3/2)⌋ + 1`; they are the values that a
coefficient stopping time never takes (for the stopping time itself that is `CST` again).  That
description is not formalized here.

"Level" and "marked" here always mean the *word-level* sieve: a box is marked when its parity
word has dropped.  The sieve of `Collatz/Sieve.lean` marks a box when its representative has
fallen below itself.  Lean links the two one way only (`mem_survivors_of_wordSurvives`); that
they agree at every level is `CST` for the representatives.  Their counts agree for `K ≤ 16`.

## Status

All of this is classical: it is the recursion behind Terras's stopping-time classes (1976) and
the counts OEIS A076227 and A100982 (see `Collatz/DroppingWords.lean`).  The doubling rule is
stated in OEIS A076227 (formula of V. M. Zarubin, 2019).  No novelty is claimed.

Everything here is a statement about parity words, that is about residues mod `2 ^ K`.  It holds
word for word for negative integers, so it cannot decide the Collatz conjecture, which is **not**
proved here.
-/

namespace Collatz

open PoSW

/-- The parity word of `n` has not dropped in its first `K` steps: the multiplier
`3 ^ s / 2 ^ j` is at least `1` for every `j ≤ K`. -/
def WordSurvives (K : ℕ) (n : ℤ) : Prop := ∀ j : ℕ, j ≤ K → ¬ (3 : ℤ) ^ odds j n < 2 ^ j

instance (K : ℕ) (n : ℤ) : Decidable (WordSurvives K n) := by
  unfold WordSurvives
  infer_instance

theorem wordSurvives_succ (K : ℕ) (n : ℤ) :
    WordSurvives (K + 1) n ↔ WordSurvives K n ∧ ¬ (3 : ℤ) ^ odds (K + 1) n < 2 ^ (K + 1) := by
  constructor
  · intro h
    exact ⟨fun j hj => h j (Nat.le_succ_of_le hj), h (K + 1) le_rfl⟩
  · rintro ⟨h1, h2⟩ j hj
    rcases Nat.lt_or_ge j (K + 1) with hlt | hge
    · exact h1 j (Nat.lt_succ_iff.mp hlt)
    · have e : j = K + 1 := le_antisymm hj hge
      rw [e]
      exact h2

/-- A survivor's multiplier is at least `1`. -/
theorem two_pow_le_of_wordSurvives {K : ℕ} {n : ℤ} (h : WordSurvives K n) :
    (2 : ℤ) ^ K ≤ 3 ^ odds K n :=
  not_lt.mp (h K le_rfl)

theorem odds_add_two_pow_mul_of_le {j K : ℕ} (hj : j ≤ K) (n t : ℤ) :
    odds j (n + 2 ^ K * t) = odds j n := by
  have e : (2 : ℤ) ^ K * t = 2 ^ j * (2 ^ (K - j) * t) := by
    rw [← mul_assoc, ← pow_add, Nat.add_sub_cancel' hj]
  rw [e]
  exact odds_add_two_pow_mul j n _

/-- **The level-`K` picture has period `2 ^ K`.** -/
theorem wordSurvives_add (K : ℕ) (n t : ℤ) :
    WordSurvives K (n + 2 ^ K * t) ↔ WordSurvives K n := by
  constructor
  · intro h j hj
    have e := odds_add_two_pow_mul_of_le hj n t
    have := h j hj
    rwa [e] at this
  · intro h j hj
    have e := odds_add_two_pow_mul_of_le hj n t
    rw [e]
    exact h j hj

/-- **The two halves of a box take different steps at step `K`.**  `T^[K] (n + 2 ^ K)` and
`T^[K] n` differ by the odd number `3 ^ s`. -/
theorem parity_flip (K : ℕ) (n : ℤ) : T^[K] (n + 2 ^ K) % 2 = 1 ↔ T^[K] n % 2 = 0 := by
  have h := (iterate_add_two_pow_mul K n 1).2
  rw [mul_one, mul_one] at h
  have h3 := odd_three_pow (odds K n)
  rw [h]
  omega

/-- The half that takes the odd step survives. -/
theorem wordSurvives_succ_of_odd {K : ℕ} {n : ℤ} (h : WordSurvives K n)
    (hodd : T^[K] n % 2 = 1) : WordSurvives (K + 1) n := by
  rw [wordSurvives_succ]
  refine ⟨h, ?_⟩
  have hs : odds (K + 1) n = odds K n + 1 := by
    have := odds_succ_last K n
    rwa [ite_eq_left hodd] at this
  have h2 := two_pow_le_of_wordSurvives h
  have hp : (0 : ℤ) < 3 ^ odds K n := by positivity
  rw [hs, pow_succ, pow_succ]
  omega

/-- The half that takes the even step survives exactly when `3 ^ s` clears the next octave. -/
theorem wordSurvives_succ_of_even {K : ℕ} {n : ℤ} (h : WordSurvives K n)
    (heven : T^[K] n % 2 = 0) :
    WordSurvives (K + 1) n ↔ ¬ (3 : ℤ) ^ odds K n < 2 ^ (K + 1) := by
  have hne : ¬ T^[K] n % 2 = 1 := by omega
  have hs : odds (K + 1) n = odds K n := by
    have := odds_succ_last K n
    rwa [ite_eq_right hne, add_zero] at this
  rw [wordSurvives_succ, hs]
  exact ⟨fun h' => h'.2, fun h' => ⟨h, h'⟩⟩

/-- The octave from `2 ^ K` to `2 ^ (K + 1)` contains no power of three. -/
def EmptyOctave (K : ℕ) : Prop := ∀ s : ℕ, ¬ ((2 : ℤ) ^ K ≤ 3 ^ s ∧ (3 : ℤ) ^ s < 2 ^ (K + 1))

/-- **Copy levels.**  If the octave from `2 ^ K` to `2 ^ (K + 1)` contains no power of three,
a box survives level `K + 1` exactly when it survived level `K`: nothing new is marked. -/
theorem wordSurvives_succ_of_emptyOctave {K : ℕ} (hK : EmptyOctave K) (n : ℤ) :
    WordSurvives (K + 1) n ↔ WordSurvives K n := by
  constructor
  · intro h
    exact ((wordSurvives_succ K n).mp h).1
  · intro h
    have hclear : ¬ (3 : ℤ) ^ odds K n < 2 ^ (K + 1) :=
      fun hlt => hK (odds K n) ⟨two_pow_le_of_wordSurvives h, hlt⟩
    rcases Int.emod_two_eq_zero_or_one (T^[K] n) with he | ho
    · exact (wordSurvives_succ_of_even h he).mpr hclear
    · exact wordSurvives_succ_of_odd h ho

/-- **Level `K + 1` is level `K` drawn twice**, when the octave from `2 ^ K` to `2 ^ (K + 1)`
contains no power of three: the box `n + 2 ^ K` looks exactly like the box `n`, at both
levels. -/
theorem copy_level {K : ℕ} (hK : EmptyOctave K) (n : ℤ) :
    (WordSurvives (K + 1) n ↔ WordSurvives K n) ∧
      (WordSurvives (K + 1) (n + 2 ^ K) ↔ WordSurvives K n) := by
  refine ⟨wordSurvives_succ_of_emptyOctave hK n, ?_⟩
  rw [wordSurvives_succ_of_emptyOctave hK (n + 2 ^ K)]
  have := wordSurvives_add K n 1
  rwa [mul_one] at this

/-- An octave contains at most one power of three. -/
theorem octave_unique {K a b : ℕ} (ha : (2 : ℤ) ^ K ≤ 3 ^ a ∧ (3 : ℤ) ^ a < 2 ^ (K + 1))
    (hb : (2 : ℤ) ^ K ≤ 3 ^ b ∧ (3 : ℤ) ^ b < 2 ^ (K + 1)) : a = b := by
  have key : ∀ {x y : ℕ}, (2 : ℤ) ^ K ≤ 3 ^ x → (3 : ℤ) ^ y < 2 ^ (K + 1) → ¬ x < y := by
    intro x y hx hy hxy
    have h1 : (3 : ℤ) ^ (x + 1) ≤ 3 ^ y := pow_le_pow_right₀ (by norm_num) hxy
    rw [pow_succ] at h1 hy
    omega
  have h1 := key ha.1 hb.2
  have h2 := key hb.1 ha.2
  omega

/-- **Stamp levels.**  If the octave from `2 ^ K` to `2 ^ (K + 1)` contains `3 ^ s₀`, a survivor
of level `K` is marked at level `K + 1` exactly when it takes an even step at step `K` and has
exactly `s₀` odd steps so far. -/
theorem stamp_level {K s₀ : ℕ} (hs : (2 : ℤ) ^ K ≤ 3 ^ s₀ ∧ (3 : ℤ) ^ s₀ < 2 ^ (K + 1))
    {n : ℤ} (h : WordSurvives K n) :
    WordSurvives (K + 1) n ↔ ¬ (T^[K] n % 2 = 0 ∧ odds K n = s₀) := by
  rcases Int.emod_two_eq_zero_or_one (T^[K] n) with he | ho
  · rw [wordSurvives_succ_of_even h he]
    constructor
    · rintro hclear ⟨_, heq⟩
      rw [heq] at hclear
      exact hclear hs.2
    · intro hne hlt
      exact hne ⟨he, octave_unique ⟨two_pow_le_of_wordSurvives h, hlt⟩ hs⟩
  · constructor
    · rintro _ ⟨he, _⟩
      omega
    · intro _
      exact wordSurvives_succ_of_odd h ho

/-- The parity word "`a` odd steps, then even steps" has `min j a` odd steps among its first
`j`. -/
theorem odds_of_itin_replicate {a b : ℕ} {n : ℤ}
    (h : itin (a + b) n = List.replicate a true ++ List.replicate b false) {j : ℕ}
    (hj : j ≤ a + b) : odds j n = min j a := by
  have hsplit := itin_add a b n
  rw [h] at hsplit
  have hlen : (List.replicate a true).length = (itin a n).length := by
    rw [List.length_replicate, length_itin]
  obtain ⟨h1, h2⟩ := List.append_inj hsplit hlen
  have ha : odds a n = a := by
    change ones (itin a n) = a
    rw [← h1, ones_eq_count, List.count_replicate_self]
  rcases Nat.le_total j a with hja | haj
  · obtain ⟨c, hc⟩ := Nat.exists_eq_add_of_le hja
    have hs2 := itin_add j c n
    rw [← hc, ← h1, hc, List.replicate_add] at hs2
    have hl2 : (List.replicate j true).length = (itin j n).length := by
      rw [List.length_replicate, length_itin]
    have h3 := (List.append_inj hs2 hl2).1
    have hjj : odds j n = j := by
      change ones (itin j n) = j
      rw [← h3, ones_eq_count, List.count_replicate_self]
    rw [hjj, Nat.min_eq_left hja]
  · obtain ⟨c, hc⟩ := Nat.exists_eq_add_of_le haj
    have hcb : c ≤ b := by omega
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le hcb
    have hs2 := itin_add c d (T^[a] n)
    rw [← hd, ← h2, hd, List.replicate_add] at hs2
    have hl2 : (List.replicate c false).length = (itin c (T^[a] n)).length := by
      rw [List.length_replicate, length_itin]
    have h3 := (List.append_inj hs2 hl2).1
    have h0 : odds c (T^[a] n) = 0 := by
      change ones (itin c (T^[a] n)) = 0
      rw [← h3, ones_eq_count, List.count_eq_zero]
      intro hmem
      exact absurd (List.eq_of_mem_replicate hmem) (by decide)
    rw [hc, odds_add, ha, h0, Nat.add_zero, Nat.min_eq_right (Nat.le_add_right a c)]

/-- **At a stamp level something is stamped.**  If the octave from `2 ^ K` to `2 ^ (K + 1)`
contains `3 ^ s₀`, the word "`s₀` odd steps, then even steps" survives level `K` and is marked
at level `K + 1`. -/
theorem exists_stamped {K s₀ : ℕ} (hs : (2 : ℤ) ^ K ≤ 3 ^ s₀ ∧ (3 : ℤ) ^ s₀ < 2 ^ (K + 1)) :
    ∃ n : ℤ, WordSurvives K n ∧ ¬ WordSurvives (K + 1) n := by
  have hsK : s₀ ≤ K := by
    by_contra hlt
    have h1 : (2 : ℤ) ^ (K + 1) ≤ 2 ^ s₀ := pow_le_pow_right₀ (by norm_num) (by omega)
    have h2 : (2 : ℤ) ^ s₀ ≤ 3 ^ s₀ := pow_le_pow_left₀ (by norm_num) (by norm_num) s₀
    linarith [hs.2]
  obtain ⟨b, hb⟩ : ∃ b, K + 1 = s₀ + b := ⟨K + 1 - s₀, by omega⟩
  obtain ⟨n, hn⟩ := exists_itin (List.replicate s₀ true ++ List.replicate b false)
  have hlen : (List.replicate s₀ true ++ List.replicate b false).length = s₀ + b := by simp
  rw [hlen] at hn
  refine ⟨n, ?_, ?_⟩
  · intro j hj hlt
    rw [odds_of_itin_replicate hn (by omega)] at hlt
    rcases Nat.le_total j s₀ with h | h
    · rw [Nat.min_eq_left h] at hlt
      have : (2 : ℤ) ^ j ≤ 3 ^ j := pow_le_pow_left₀ (by norm_num) (by norm_num) j
      linarith
    · rw [Nat.min_eq_right h] at hlt
      have : (2 : ℤ) ^ j ≤ 2 ^ K := pow_le_pow_right₀ (by norm_num) hj
      linarith [hs.1]
  · intro hsurv
    have h := hsurv (K + 1) le_rfl
    rw [odds_of_itin_replicate hn (by omega), Nat.min_eq_right (by omega)] at h
    exact h hs.2

/-- **Copy levels, both directions.**  Level `K + 1` of the word-level sieve is level `K` drawn
twice exactly when the octave from `2 ^ K` to `2 ^ (K + 1)` contains no power of three. -/
theorem copy_level_iff (K : ℕ) :
    EmptyOctave K ↔ ∀ n : ℤ, (WordSurvives (K + 1) n ↔ WordSurvives K n) := by
  constructor
  · intro hK n
    exact (copy_level hK n).1
  · intro h s hs
    obtain ⟨n, h1, h2⟩ := exists_stamped hs
    exact h2 ((h n).mpr h1)

/-- A way to recognise an empty octave: `3 ^ s` is below it and `3 ^ (s + 1)` is above it. -/
theorem emptyOctave_of_bracket {K s : ℕ} (h1 : (3 : ℤ) ^ s < 2 ^ K)
    (h2 : (2 : ℤ) ^ (K + 1) ≤ 3 ^ (s + 1)) : EmptyOctave K := by
  rintro s' ⟨ha, hb⟩
  rcases Nat.lt_or_ge s s' with hlt | hge
  · have : (3 : ℤ) ^ (s + 1) ≤ 3 ^ s' := pow_le_pow_right₀ (by norm_num) hlt
    omega
  · have : (3 : ℤ) ^ s' ≤ 3 ^ s := pow_le_pow_right₀ (by norm_num) hge
    omega

/-- The octave `[4, 8)` contains no power of three: level 3 is a copy of level 2. -/
theorem emptyOctave_2 : EmptyOctave 2 := emptyOctave_of_bracket (s := 1) (by norm_num) (by norm_num)

/-- The octave `[32, 64)` contains no power of three: level 6 is a copy of level 5. -/
theorem emptyOctave_5 : EmptyOctave 5 := emptyOctave_of_bracket (s := 3) (by norm_num) (by norm_num)

/-- The octave `[256, 512)` contains no power of three: level 9 is a copy of level 8. -/
theorem emptyOctave_8 : EmptyOctave 8 := emptyOctave_of_bracket (s := 5) (by norm_num) (by norm_num)

/-- The octave `[1024, 2048)` contains no power of three: level 11 is a copy of level 10. -/
theorem emptyOctave_10 : EmptyOctave 10 :=
  emptyOctave_of_bracket (s := 6) (by norm_num) (by norm_num)

/-- The octave `[8192, 16384)` contains no power of three: level 14 is a copy of level 13. -/
theorem emptyOctave_13 : EmptyOctave 13 :=
  emptyOctave_of_bracket (s := 8) (by norm_num) (by norm_num)

/-- The octave `[65536, 131072)` contains no power of three: level 17 is a copy of level 16. -/
theorem emptyOctave_16 : EmptyOctave 16 :=
  emptyOctave_of_bracket (s := 10) (by norm_num) (by norm_num)

/-- The octave `[16, 32)` contains `27`: level 5 is a stamp level. -/
theorem not_emptyOctave_4 : ¬ EmptyOctave 4 := fun h => h 3 (by norm_num)

/-! ### Counting -/

/-- The surviving boxes of level `K`: the residues `r < 2 ^ K` whose word has not dropped. -/
def survivorSet (K : ℕ) : Finset ℕ :=
  (Finset.range (2 ^ K)).filter (fun r => WordSurvives K (r : ℤ))

/-- **At a copy level the number of survivors exactly doubles.** -/
theorem card_survivorSet_succ_of_emptyOctave {K : ℕ} (hK : EmptyOctave K) :
    (survivorSet (K + 1)).card = 2 * (survivorSet K).card := by
  have e2 : 2 ^ (K + 1) = 2 ^ K + 2 ^ K := by rw [pow_succ, mul_two]
  unfold survivorSet
  rw [e2, Finset.range_add, Finset.filter_union,
    Finset.card_union_of_disjoint
      (Finset.disjoint_filter_filter (Finset.disjoint_range_addLeftEmbedding _ _)),
    Finset.filter_map, Finset.card_map, two_mul]
  congr 1
  · congr 1
    apply Finset.filter_congr
    intro r _
    exact (copy_level hK (r : ℤ)).1
  · congr 1
    apply Finset.filter_congr
    intro r _
    have h := (copy_level hK (r : ℤ)).2
    have e : ((addLeftEmbedding (2 ^ K) r : ℕ) : ℤ) = (r : ℤ) + 2 ^ K := by
      simp [addLeftEmbedding, add_comm]
    simp only [Function.comp_apply]
    rw [e]
    exact h

/-- The survivors mod 32, checked by the kernel. -/
theorem survivorSet_five : survivorSet 5 = {7, 15, 27, 31} := by decide +kernel

/-- The survivors mod 64, checked by the kernel: the four survivors mod 32 and the same four
plus 32. -/
theorem survivorSet_six : survivorSet 6 = {7, 15, 27, 31, 39, 47, 59, 63} := by decide +kernel

/-- Level 6 has exactly twice as many survivors as level 5 (the octave `[32, 64)` is empty). -/
theorem card_survivorSet_six : (survivorSet 6).card = 2 * (survivorSet 5).card :=
  card_survivorSet_succ_of_emptyOctave emptyOctave_5

/-! ### The link to the sieve of `Sieve.lean` -/

/-- A word-level survivor is a survivor of the sieve in `Sieve.lean` (whose boxes are marked when
a representative integer actually falls below itself): an integer drop is a word drop.  The
converse, for every level, is the coefficient stopping time conjecture `CST` for the
representatives; it is open. -/
theorem mem_survivors_of_wordSurvives {K r : ℕ} (hr : r < 2 ^ K) (h : WordSurvives K (r : ℤ)) :
    r ∈ survivors K := by
  rw [mem_survivors]
  refine ⟨hr, fun j _ hjK => ?_⟩
  by_contra hlt
  have hdrop : T^[j] (rep K r) < rep K r := not_le.mp hlt
  have hword := coef_lt_of_drop (rep_pos K r) hdrop
  have hsurv : WordSurvives K (rep K r) := by
    unfold rep
    split_ifs
    · have := (wordSurvives_add K (r : ℤ) 1).mpr h
      rwa [mul_one] at this
    · exact h
  exact hsurv j hjK hword

end Collatz
