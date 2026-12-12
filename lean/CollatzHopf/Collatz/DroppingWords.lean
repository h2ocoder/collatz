import Collatz.Spectrum
import Collatz.Divisibility

/-!
# Dropping words: prefix-free, unique chains, and their counts

A parity word `v : List Bool` (`true` = odd step) with `k` steps, `s` of them odd, multiplies by
`3 ^ s / 2 ^ k`, up to the `+1`s.  Say that `v` has *dropped* if `3 ^ s < 2 ^ k`
(`WordDropped`).  A **dropping word** (`IsDroppingWord`) has dropped at its end and at no proper
nonempty prefix.  These are the words of the coefficient stopping time (Terras 1976).  The word
`[false]` (one halving) is the dropping word with no odd step.

This file carries out the ladder argument of `Collatz/Ladder.lean` for parity words, and
formalises the part of `research/orbits-as-scales/Cycles as Temperaments.md` (M2; that vault is
on `main`) that is about words.  The argument is redone on lists, in integer arithmetic: no real
numbers, and the irrationality of `log₂ 3` is never needed (a prefix has either dropped or not).
The abstract lemmas of `Ladder.lean` about a real walk are not used.

## What is proved

**Words.**
* `IsDroppingWord.eq_of_prefix` — dropping words are prefix-free.
* `existsUnique_factorization` — every word is, in exactly one way, a chain of dropping words
  followed by a remainder none of whose nonempty prefixes has dropped.
* `IsDroppingWord.length_eq`, `IsDroppingWord.length_eq_kOf` — a dropping word with `s` odd steps
  has `dropLen s` steps, the least `k` with `3 ^ s < 2 ^ k`; for `s ≥ 1` that is `kOf s`.
* `isDroppingWord_itin_iff`, `stopping_time_of_droppingWord` — the link to integers: the first
  `k` parities of `n` spell a dropping word iff the coefficient stopping time of `n` is `k`, and
  for `n ≥ 3 ^ k` that is the stopping time.

**Cyclic words** (a rotation is `List.rotate`; `l ~r l'` is `List.IsRotated`).
* `dropping_rotation_unique` — at most one dropping rotation per lap: if `v.rotate i` and
  `v.rotate j` are dropping words with `i, j < v.length`, then `i = j`.
* `exists_chain_rotation`, `chain_rotation_unique`, `sharp_cyclic_word_chain` — a word that has
  dropped has a rotation that is a chain of dropping words, and two such chains are rotations
  of each other piece by piece.  "On the sharp side every tuning is, in exactly one way, a chain
  of dropping words."
* `exists_dropping_rotation_iff` — it has a dropping rotation exactly when the chain has one
  link.

**Counts.**  `droppingCount s` is the number of dropping words with exactly `s` odd steps
(`droppingCount_eq_ncard`).
* `droppingCount_table` — for `s = 0, …, 13`:
  `1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045` (kernel-checked).
* `choose_eq_sum_droppingCount` — on every sharp cell (`3 ^ m < 2 ^ n`),
  `C(n, m) = ∑_{i ≤ m} droppingCount i * C(n - dropLen i, m - i)`: cut a word at its first drop.
* `droppingCount_recursion` — the case `(n, m) = (dropLen s, s)`, which determines
  `droppingCount s` from the earlier values.
* `droppingCount_first_crossing` — the elementary recursion of the note,
  `d(s) = C(k - 2, s - 1) - ∑_{0 < i < s} d(i) * C(k - 1 - k(i), s - i)`.

## What is classical

All of it.  Dropping words and their forced length: Terras (1976), Everett (1977).  The counts
are OEIS A100982 ("number of admissible sequences of order n", offset 1), so
`droppingCount s = A100982(s)` for `s ≥ 1`; the value `droppingCount 0 = 1` is the single
halving and is not a term of that sequence.  The OEIS entry carries formulas that relate the
terms to the survivor counts A076227 (Zarubin) and recursions of Pascal type (Winkler); the
first-crossing recursion here is elementary and is not claimed to be new.
Cutting a walk at its first passage or at its record lows is the ladder decomposition of
random-walk theory (Sparre Andersen, Spitzer, Feller); the rotation statement is the cycle lemma
(Dvoretzky–Motzkin 1947).  The note cites Winkler, arXiv:2609.22303, for the counts against
necklaces.  Nothing here is claimed as new.

## What is not proved

* The note's *circular* recursion, `k · d(s) = C(k, s) - ∑ k(j) · d(j) · V(s - j)`, and the
  necklace counts built on it (30 of 66 seven-note tunings, and so on).  They need a count of
  marked rotations on top of `sharp_cyclic_word_chain`.  The recursion agrees with the counts
  numerically for `s ≤ 54`, which is evidence and not a proof.
* That the cuts of the chain are the record lows of the periodically continued real-valued walk
  (`IsRecord` in `Collatz/Ladder.lean`); there is no formal bridge from these lists to that
  walk.  The cuts are characterised here inside the word: every stretch that ends at a cut has
  dropped (`DroppingWords.dropped_suffix_chain`).
* Anything about integers below `3 ^ k`.  Whether the first drop of an integer comes at the
  first drop of its parity word is the open statement `CST` (`Collatz/Stopping.lean`).

**Nothing here bears on whether every integer's parity word drops.**  The statements are about
words.  They never mention the `+1`, they hold verbatim for `3x - 1`, and they say nothing
about which words belong to integer cycles.  The Collatz conjecture is not proved.
-/

namespace Collatz

open PoSW

/-! ### Definitions -/

/-- `WordDropped v`: the multiplier `3 ^ s / 2 ^ k` of the parity word `v` (with `k` steps, `s` of
them odd) is below `1`.  In the vocabulary of the notes: the cell `(k, s)` is on the sharp side. -/
def WordDropped (v : List Bool) : Prop := 3 ^ ones v < 2 ^ v.length

instance : DecidablePred WordDropped := fun v => Nat.decLt (3 ^ ones v) (2 ^ v.length)

/-- A **dropping word**: its multiplier is below `1` at the end and at no proper nonempty prefix.
These are the words of the coefficient stopping time (Terras 1976). -/
def IsDroppingWord (v : List Bool) : Prop :=
  WordDropped v ∧ ∀ u : List Bool, u <+: v → u ≠ [] → u ≠ v → ¬ WordDropped u

/-- No nonempty prefix of `r` has dropped (the multiplier has stayed at or above `1`). -/
def NoPrefixDropped (r : List Bool) : Prop :=
  ∀ u : List Bool, u <+: r → u ≠ [] → ¬ WordDropped u

/-- A chain of dropping words: every piece of the list is a dropping word. -/
def DroppingChain (ws : List (List Bool)) : Prop := ∀ w ∈ ws, IsDroppingWord w

namespace DroppingWords

/-! ### The multiplier of a concatenation -/

theorem not_wordDropped_nil : ¬ WordDropped [] := by simp [WordDropped, ones]

theorem ne_nil_of_wordDropped {v : List Bool} (h : WordDropped v) : v ≠ [] := by
  rintro rfl
  exact not_wordDropped_nil h

theorem wordDropped_append {u w : List Bool} (hu : WordDropped u) (hw : WordDropped w) :
    WordDropped (u ++ w) := by
  unfold WordDropped at *
  rw [ones_append, List.length_append, pow_add, pow_add]
  exact Nat.mul_lt_mul'' hu hw

theorem not_wordDropped_append {u w : List Bool} (hu : ¬ WordDropped u) (hw : ¬ WordDropped w) :
    ¬ WordDropped (u ++ w) := by
  unfold WordDropped at *
  rw [ones_append, List.length_append, pow_add, pow_add, not_lt]
  exact Nat.mul_le_mul (not_lt.mp hu) (not_lt.mp hw)

theorem wordDropped_append_comm (u w : List Bool) :
    WordDropped (u ++ w) ↔ WordDropped (w ++ u) := by
  unfold WordDropped
  rw [ones_append, ones_append, List.length_append, List.length_append, Nat.add_comm (ones u),
    Nat.add_comm u.length]

theorem wordDropped_of_append_left {u w : List Bool} (h : WordDropped (u ++ w))
    (hu : ¬ WordDropped u) : WordDropped w := by
  by_contra hw
  exact not_wordDropped_append hu hw h

theorem noPrefixDropped_nil : NoPrefixDropped [] := by
  intro u hu hne
  exact absurd (List.prefix_nil.mp hu) hne

theorem droppingChain_nil : DroppingChain [] := by
  intro w hw
  simp at hw

theorem droppingChain_tail {w : List Bool} {ws : List (List Bool)}
    (h : DroppingChain (w :: ws)) : DroppingChain ws :=
  fun x hx => h x (List.mem_cons_of_mem _ hx)

/-! ### Dropping words -/

theorem ne_nil_of_isDroppingWord {v : List Bool} (h : IsDroppingWord v) : v ≠ [] :=
  ne_nil_of_wordDropped h.1

/-- A proper prefix of a dropping word has not dropped. -/
theorem not_dropped_prefix {a b : List Bool} (h : IsDroppingWord (a ++ b)) (hb : b ≠ []) :
    ¬ WordDropped a := by
  by_cases ha : a = []
  · subst ha
    exact not_wordDropped_nil
  · refine h.2 a (List.prefix_append a b) ha ?_
    intro heq
    exact hb (by simpa using heq)

/-- A nonempty suffix of a dropping word has dropped. -/
theorem dropped_suffix {a b : List Bool} (h : IsDroppingWord (a ++ b)) (hb : b ≠ []) :
    WordDropped b :=
  wordDropped_of_append_left h.1 (not_dropped_prefix h hb)

end DroppingWords

open DroppingWords

/-- **Dropping words are prefix-free**: a dropping word that is a prefix of a dropping word is
that word.  (This is what makes the first drop of a word well defined.) -/
theorem IsDroppingWord.eq_of_prefix {u v : List Bool} (hu : IsDroppingWord u)
    (hv : IsDroppingWord v) (h : u <+: v) : u = v := by
  by_contra hne
  exact hv.2 u h (ne_nil_of_isDroppingWord hu) hne hu.1

namespace DroppingWords

/-- Two dropping words that begin the same word are equal, and so are the rests. -/
theorem dropping_append_inj {w w' x y : List Bool} (hw : IsDroppingWord w)
    (hw' : IsDroppingWord w') (h : w ++ x = w' ++ y) : w = w' ∧ x = y := by
  have hww : w = w' := by
    rcases List.append_eq_append_iff.mp h with ⟨a, ha, -⟩ | ⟨a, ha, -⟩
    · exact hw.eq_of_prefix hw' ⟨a, ha.symm⟩
    · exact (hw'.eq_of_prefix hw ⟨a, ha.symm⟩).symm
  subst hww
  exact ⟨rfl, List.append_cancel_left h⟩

/-- A word with a dropped nonempty prefix begins with a dropping word: its shortest dropped
prefix. -/
theorem exists_dropping_prefix {v : List Bool} (h : ¬ NoPrefixDropped v) :
    ∃ w, w <+: v ∧ IsDroppingWord w := by
  classical
  have hex : ∃ j, 0 < j ∧ WordDropped (v.take j) := by
    unfold NoPrefixDropped at h
    push Not at h
    obtain ⟨u, hu, hne, hd⟩ := h
    refine ⟨u.length, List.length_pos_iff.mpr hne, ?_⟩
    rw [← List.prefix_iff_eq_take.mp hu]
    exact hd
  refine ⟨v.take (Nat.find hex), List.take_prefix _ _, (Nat.find_spec hex).2, ?_⟩
  intro u hu hne hneq hd
  have h1 : u.length ≤ (v.take (Nat.find hex)).length := hu.length_le
  have h2 : u.length ≠ (v.take (Nat.find hex)).length := fun e => hneq (hu.eq_of_length e)
  have h3 : (v.take (Nat.find hex)).length ≤ Nat.find hex := by
    rw [List.length_take]
    exact Nat.min_le_left _ _
  have huv : u <+: v := hu.trans (List.take_prefix _ _)
  refine Nat.find_min hex (m := u.length) (by omega) ⟨List.length_pos_iff.mpr hne, ?_⟩
  rw [← List.prefix_iff_eq_take.mp huv]
  exact hd

/-- Existence of the factorisation, by splitting off the first drop again and again. -/
theorem exists_factorization : ∀ (n : ℕ) (v : List Bool), v.length ≤ n →
    ∃ ws r, DroppingChain ws ∧ NoPrefixDropped r ∧ ws.flatten ++ r = v := by
  intro n
  induction n with
  | zero =>
    intro v hv
    obtain rfl : v = [] := List.eq_nil_of_length_eq_zero (Nat.le_zero.mp hv)
    exact ⟨[], [], droppingChain_nil, noPrefixDropped_nil, rfl⟩
  | succ n ih =>
    intro v hv
    by_cases h : NoPrefixDropped v
    · exact ⟨[], v, droppingChain_nil, h, rfl⟩
    · obtain ⟨w, ⟨t, rfl⟩, hw⟩ := exists_dropping_prefix h
      have hlt : t.length ≤ n := by
        have := List.length_pos_iff.mpr (ne_nil_of_isDroppingWord hw)
        rw [List.length_append] at hv
        omega
      obtain ⟨ws, r, hws, hr, rfl⟩ := ih t hlt
      refine ⟨w :: ws, r, ?_, hr, by simp⟩
      intro x hx
      rcases List.mem_cons.mp hx with rfl | hx
      · exact hw
      · exact hws x hx

/-- Uniqueness of the factorisation, from prefix-freeness. -/
theorem factorization_unique {ws ws' : List (List Bool)} {r r' : List Bool}
    (hws : DroppingChain ws) (hws' : DroppingChain ws') (hr : NoPrefixDropped r)
    (hr' : NoPrefixDropped r') (h : ws.flatten ++ r = ws'.flatten ++ r') :
    ws = ws' ∧ r = r' := by
  induction ws generalizing ws' with
  | nil =>
    cases ws' with
    | nil => exact ⟨rfl, by simpa using h⟩
    | cons w' t' =>
      exfalso
      have hw' := hws' w' List.mem_cons_self
      simp only [List.flatten_nil, List.nil_append, List.flatten_cons, List.append_assoc] at h
      exact hr w' ⟨_, h.symm⟩ (ne_nil_of_isDroppingWord hw') hw'.1
  | cons w t ih =>
    cases ws' with
    | nil =>
      exfalso
      have hw := hws w List.mem_cons_self
      simp only [List.flatten_nil, List.nil_append, List.flatten_cons, List.append_assoc] at h
      exact hr' w ⟨_, h⟩ (ne_nil_of_isDroppingWord hw) hw.1
    | cons w' t' =>
      have hw := hws w List.mem_cons_self
      have hw' := hws' w' List.mem_cons_self
      simp only [List.flatten_cons, List.append_assoc] at h
      obtain ⟨rfl, h2⟩ := dropping_append_inj hw hw' h
      obtain ⟨rfl, rfl⟩ := ih (droppingChain_tail hws) (droppingChain_tail hws') h2
      exact ⟨rfl, rfl⟩

end DroppingWords

/-- **Every word is, in exactly one way, a chain of dropping words followed by a remainder that
has not dropped.**  Existence: split off the first drop, again and again.  Uniqueness: dropping
words are prefix-free. -/
theorem existsUnique_factorization (v : List Bool) :
    ∃! p : List (List Bool) × List Bool,
      DroppingChain p.1 ∧ NoPrefixDropped p.2 ∧ p.1.flatten ++ p.2 = v := by
  obtain ⟨ws, r, hws, hr, h⟩ := exists_factorization v.length v le_rfl
  refine ⟨(ws, r), ⟨hws, hr, h⟩, ?_⟩
  rintro ⟨ws', r'⟩ ⟨hws', hr', h'⟩
  obtain ⟨rfl, rfl⟩ := factorization_unique hws' hws hr' hr (h'.trans h.symm)
  rfl

/-! ### Cyclic words: rotations -/

namespace DroppingWords

/-- A dropping word cannot be cut into two nonempty parts whose swap is again a dropping word:
each part would be a proper prefix of a dropping word, so neither has dropped, so the whole has
not. -/
theorem append_comm_eq_nil {a b : List Bool} (h1 : IsDroppingWord (a ++ b))
    (h2 : IsDroppingWord (b ++ a)) : a = [] ∨ b = [] := by
  by_contra hne
  push Not at hne
  exact not_wordDropped_append (not_dropped_prefix h1 hne.2) (not_dropped_prefix h2 hne.1) h1.1

/-- Every nonempty suffix of a chain of dropping words has dropped: the end of a chain is lower
than every earlier point of it. -/
theorem dropped_suffix_chain {ws : List (List Bool)} (h : DroppingChain ws) :
    ∀ {x p : List Bool}, ws.flatten = x ++ p → p ≠ [] → WordDropped p := by
  induction ws with
  | nil =>
    intro x p hxp hp
    simp only [List.flatten_nil, List.nil_eq, List.append_eq_nil_iff] at hxp
    exact absurd hxp.2 hp
  | cons w t ih =>
    intro x p hxp hp
    have hw := h w List.mem_cons_self
    rw [List.flatten_cons] at hxp
    rcases List.append_eq_append_iff.mp hxp with ⟨a, rfl, ha⟩ | ⟨c, hc, rfl⟩
    · exact ih (droppingChain_tail h) ha hp
    · subst hc
      by_cases ht : t.flatten = []
      · rw [ht, List.append_nil] at hp ⊢
        exact dropped_suffix hw hp
      · have h2 : WordDropped t.flatten := ih (droppingChain_tail h) (x := []) rfl ht
        by_cases hcn : c = []
        · subst hcn
          simpa using h2
        · exact wordDropped_append (dropped_suffix hw hcn) h2

/-- A nonempty chain of dropping words has dropped. -/
theorem wordDropped_flatten {ws : List (List Bool)} (h : DroppingChain ws) (hne : ws ≠ []) :
    WordDropped ws.flatten := by
  refine dropped_suffix_chain h (x := []) rfl ?_
  obtain ⟨w, t, rfl⟩ := List.exists_cons_of_ne_nil hne
  intro h0
  rw [List.flatten_cons, List.append_eq_nil_iff] at h0
  exact ne_nil_of_isDroppingWord (h w List.mem_cons_self) h0.1

/-- A cut of a concatenation falls either between two pieces or strictly inside one. -/
theorem split_flatten (ws : List (List Bool)) : ∀ p q : List Bool, ws.flatten = p ++ q →
    (∃ m, p = (ws.take m).flatten ∧ q = (ws.drop m).flatten) ∨
      ∃ w ∈ ws, ∃ a b, w = a ++ b ∧ a ≠ [] ∧ b ≠ [] ∧ a <:+ p := by
  induction ws with
  | nil =>
    intro p q h
    simp only [List.flatten_nil, List.nil_eq, List.append_eq_nil_iff] at h
    exact Or.inl ⟨0, by simp [h.1], by simp [h.2]⟩
  | cons w t ih =>
    intro p q h
    rw [List.flatten_cons] at h
    rcases List.append_eq_append_iff.mp h with ⟨a, rfl, ha⟩ | ⟨c, hc, rfl⟩
    · rcases ih a q ha with ⟨m, hm1, hm2⟩ | ⟨w0, hw0, a0, b0, e, hane, hbne, hsuf⟩
      · exact Or.inl ⟨m + 1, by simp [hm1], by simpa using hm2⟩
      · exact Or.inr ⟨w0, List.mem_cons_of_mem _ hw0, a0, b0, e, hane, hbne,
          hsuf.trans (List.suffix_append w a)⟩
    · by_cases hp : p = []
      · subst hp
        rw [List.nil_append] at hc
        exact Or.inl ⟨0, by simp, by simp [hc]⟩
      · by_cases hcn : c = []
        · subst hcn
          rw [List.append_nil] at hc
          exact Or.inl ⟨1, by simp [hc], by simp⟩
        · exact Or.inr ⟨w, List.mem_cons_self, p, c, hc, hp, hcn, List.suffix_refl p⟩

/-- If a chain of dropping words, cut at some point and swapped, is again a chain of dropping
words, then the cut falls between two pieces. -/
theorem chain_cut {ws ws' : List (List Bool)} (hws : DroppingChain ws)
    (hws' : DroppingChain ws') {p q : List Bool} (h : ws.flatten = p ++ q)
    (h' : ws'.flatten = q ++ p) :
    ∃ m, p = (ws.take m).flatten ∧ q = (ws.drop m).flatten := by
  rcases split_flatten ws p q h with hm | ⟨w, hw, a, b, rfl, ha, hb, ⟨t, rfl⟩⟩
  · exact hm
  · exfalso
    have h1 : ¬ WordDropped a := not_dropped_prefix (hws _ hw) hb
    have h2 : WordDropped a :=
      dropped_suffix_chain hws' (x := q ++ t) (by rw [h', List.append_assoc]) ha
    exact h1 h2

/-- Every word can be cut at a lowest point: before it every stretch ending there has dropped,
after it no stretch starting there has. -/
theorem exists_min_split (v : List Bool) :
    ∃ p q, v = p ++ q ∧ (∀ c, c <:+ p → c ≠ [] → WordDropped c) ∧ NoPrefixDropped q := by
  induction v with
  | nil =>
    exact ⟨[], [], rfl, fun c hc hne => absurd (List.suffix_nil.mp hc) hne, noPrefixDropped_nil⟩
  | cons b v ih =>
    obtain ⟨p, q, rfl, hp, hq⟩ := ih
    by_cases hd : WordDropped (b :: p)
    · refine ⟨b :: p, q, rfl, ?_, hq⟩
      intro c hc hne
      rcases List.suffix_cons_iff.mp hc with rfl | hc
      · exact hd
      · exact hp c hc hne
    · refine ⟨[], b :: (p ++ q), rfl, fun c hc hne => absurd (List.suffix_nil.mp hc) hne, ?_⟩
      intro u hu hne
      have hbp : (b :: p) <+: b :: (p ++ q) := ⟨q, rfl⟩
      rcases List.prefix_or_prefix_of_prefix hu hbp with ⟨c, hc⟩ | ⟨c, hc⟩
      · by_cases hcn : c = []
        · subst hcn
          rw [List.append_nil] at hc
          rw [hc]
          exact hd
        · intro hdu
          apply hd
          rw [← hc]
          refine wordDropped_append hdu (hp c ?_ hcn)
          cases u with
          | nil => exact absurd rfl hne
          | cons b' u' =>
            rw [List.cons_append, List.cons.injEq] at hc
            exact ⟨u', hc.2⟩
      · rw [← hc]
        by_cases hcn : c = []
        · subst hcn
          simpa using hd
        · refine not_wordDropped_append hd (hq c ?_ hcn)
          rw [← hc] at hu
          have hu' : (b :: p) ++ c <+: (b :: p) ++ q := hu
          exact (List.prefix_append_right_inj _).mp hu'

/-- A dropped word has a rotation every nonempty suffix of which has dropped (a rotation that
starts at a record low of the periodically continued walk). -/
theorem exists_rotation_suffixes_dropped {v : List Bool} (hv : WordDropped v) :
    ∃ x, x ~r v ∧ ∀ c, c <:+ x → c ≠ [] → WordDropped c := by
  obtain ⟨p, q, rfl, hp, hq⟩ := exists_min_split v
  refine ⟨q ++ p, List.isRotated_append, ?_⟩
  rintro c ⟨t, ht⟩ hne
  rcases List.append_eq_append_iff.mp ht with ⟨a, ha, hc⟩ | ⟨a, -, hc⟩
  · subst ha hc
    have ht' : ¬ WordDropped t := by
      by_cases htn : t = []
      · subst htn
        exact not_wordDropped_nil
      · exact hq t (List.prefix_append t a) htn
    have h1 : WordDropped (t ++ (a ++ p)) := by
      rw [← List.append_assoc]
      exact (wordDropped_append_comm p (t ++ a)).mp hv
    exact wordDropped_of_append_left h1 ht'
  · exact hp c ⟨a, hc.symm⟩ hne

end DroppingWords

/-- **At most one dropping rotation per lap.**  If the rotations of `v` starting at positions
`i` and `j` (both within one lap) are dropping words, then `i = j`.  (A word with a dropping
rotation is on the sharp side, so no separate hypothesis is needed.) -/
theorem dropping_rotation_unique {v : List Bool} {i j : ℕ} (hi : i < v.length)
    (hj : j < v.length) (h1 : IsDroppingWord (v.rotate i)) (h2 : IsDroppingWord (v.rotate j)) :
    i = j := by
  wlog hij : i ≤ j generalizing i j
  · exact (this hj hi h2 h1 (by omega)).symm
  have hlen : (v.rotate i).length = v.length := List.length_rotate v i
  have hrot : v.rotate j = (v.rotate i).drop (j - i) ++ (v.rotate i).take (j - i) := by
    rw [← List.rotate_eq_drop_append_take (by omega), List.rotate_rotate]
    congr 1
    omega
  rw [hrot] at h2
  have h1' : IsDroppingWord ((v.rotate i).take (j - i) ++ (v.rotate i).drop (j - i)) := by
    rwa [List.take_append_drop]
  rcases append_comm_eq_nil h1' h2 with h | h
  · have h0 := congrArg List.length h
    rw [List.length_take, List.length_nil] at h0
    omega
  · have h0 := congrArg List.length h
    rw [List.length_drop, List.length_nil] at h0
    omega

/-- **A sharp cyclic word is a chain of dropping words** (existence): some rotation of a dropped
word is a concatenation of dropping words. -/
theorem exists_chain_rotation {v : List Bool} (hv : WordDropped v) :
    ∃ ws, DroppingChain ws ∧ ws.flatten ~r v := by
  obtain ⟨x, hxv, hx⟩ := exists_rotation_suffixes_dropped hv
  obtain ⟨ws, r, hws, hr, h⟩ := exists_factorization x.length x le_rfl
  have hrn : r = [] := by
    by_contra hne
    exact hr r List.prefix_rfl hne (hx r ⟨ws.flatten, h⟩ hne)
  subst hrn
  rw [List.append_nil] at h
  exact ⟨ws, hws, h ▸ hxv⟩

/-- **The chain is unique up to rotation** (uniqueness): if two chains of dropping words spell
rotations of the same cyclic word, the chains are rotations of each other, piece by piece.  The
cuts of the circle are the same. -/
theorem chain_rotation_unique {ws ws' : List (List Bool)} (hws : DroppingChain ws)
    (hws' : DroppingChain ws') (h : ws.flatten ~r ws'.flatten) : ws ~r ws' := by
  obtain ⟨n, hn⟩ := h
  rw [List.rotate_eq_drop_append_take_mod] at hn
  obtain ⟨m, hm1, hm2⟩ := chain_cut hws hws'
    (List.take_append_drop (n % ws.flatten.length) ws.flatten).symm hn.symm
  have hch : DroppingChain (ws.drop m ++ ws.take m) := by
    intro x hx
    rcases List.mem_append.mp hx with hx | hx
    · exact hws x (List.mem_of_mem_drop hx)
    · exact hws x (List.mem_of_mem_take hx)
  have heq : (ws.drop m ++ ws.take m).flatten ++ [] = ws'.flatten ++ [] := by
    rw [List.flatten_append, ← hm1, ← hm2, hn]
  have h3 := (factorization_unique hch hws' noPrefixDropped_nil noPrefixDropped_nil heq).1
  have h4 : (ws.take m ++ ws.drop m) ~r (ws.drop m ++ ws.take m) := List.isRotated_append
  rwa [List.take_append_drop, h3] at h4

/-- **A sharp cyclic word is, in exactly one way, a chain of dropping words.**  A word `v` with
`3 ^ s < 2 ^ k` has a rotation that is a concatenation of dropping words, and any two such
chains are rotations of each other. -/
theorem sharp_cyclic_word_chain {v : List Bool} (hv : WordDropped v) :
    ∃ ws, DroppingChain ws ∧ ws.flatten ~r v ∧
      ∀ ws', DroppingChain ws' → ws'.flatten ~r v → ws' ~r ws := by
  obtain ⟨ws, hws, h⟩ := exists_chain_rotation hv
  exact ⟨ws, hws, h, fun ws' hws' h' => chain_rotation_unique hws' hws (h'.trans h.symm)⟩

/-- **A cyclic word has a dropping rotation exactly when its chain has one link.**  Otherwise
it is a chain of two or more shorter dropping words, and no rotation of it is a dropping word. -/
theorem exists_dropping_rotation_iff {ws : List (List Bool)} (hws : DroppingChain ws) :
    (∃ i, IsDroppingWord (ws.flatten.rotate i)) ↔ ws.length = 1 := by
  constructor
  · rintro ⟨i, hi⟩
    have hx : DroppingChain [ws.flatten.rotate i] := by
      intro w hw
      rw [List.mem_singleton] at hw
      rw [hw]
      exact hi
    have h : ws.flatten ~r [ws.flatten.rotate i].flatten := by
      rw [List.flatten_cons, List.flatten_nil, List.append_nil]
      exact ⟨i, rfl⟩
    simpa using (chain_rotation_unique hws hx h).perm.length_eq
  · intro h
    obtain ⟨w, rfl⟩ := List.length_eq_one_iff.mp h
    refine ⟨0, ?_⟩
    rw [List.rotate_zero, List.flatten_cons, List.flatten_nil, List.append_nil]
    exact hws w List.mem_cons_self

/-! ### The length of a dropping word -/

/-- `dropLen s`: the least `k` with `3 ^ s < 2 ^ k`.  For `s ≥ 1` it is `kOf s = ⌈s · log₂ 3⌉`;
`dropLen 0 = 1` (the single halving), whereas `kOf 0 = 0`. -/
def dropLen (s : ℕ) : ℕ := Nat.log2 (3 ^ s) + 1

theorem dropLen_le_iff {s k : ℕ} : dropLen s ≤ k ↔ 3 ^ s < 2 ^ k := by
  rw [dropLen, Nat.succ_le_iff, Nat.log2_lt (by positivity)]

theorem three_pow_lt_two_pow_dropLen (s : ℕ) : 3 ^ s < 2 ^ dropLen s :=
  dropLen_le_iff.mp le_rfl

theorem dropLen_pos (s : ℕ) : 0 < dropLen s := Nat.succ_pos _

theorem two_pow_dropLen_le (s : ℕ) : 2 ^ dropLen s ≤ 2 * 3 ^ s := by
  have h : 2 ^ Nat.log2 (3 ^ s) ≤ 3 ^ s := Nat.log2_self_le (by positivity)
  rw [dropLen, pow_succ]
  omega

theorem dropLen_eq_kOf {s : ℕ} (hs : 0 < s) : dropLen s = kOf s :=
  le_antisymm (dropLen_le_iff.mpr (three_pow_lt_two_pow_kOf hs))
    (kOf_le_of_lt (three_pow_lt_two_pow_dropLen s))

/-- `dropLen` is strictly increasing: one more odd step needs at least one more step. -/
theorem dropLen_lt_dropLen {i s : ℕ} (h : i < s) : dropLen i < dropLen s := by
  by_contra hle
  have h1 : 3 ^ s < 2 ^ dropLen i := dropLen_le_iff.mp (not_lt.mp hle)
  have h2 := two_pow_dropLen_le i
  have h3 : 3 ^ (i + 1) ≤ 3 ^ s := Nat.pow_le_pow_right (by norm_num) h
  rw [pow_succ] at h3
  omega

/-- **The length of a dropping word is forced by its number of odd steps**: it is the least `k`
with `3 ^ s < 2 ^ k`.  (Terras 1976.) -/
theorem IsDroppingWord.length_eq {v : List Bool} (h : IsDroppingWord v) :
    v.length = dropLen (ones v) := by
  apply le_antisymm
  · by_contra hlt
    rw [not_le] at hlt
    have hsplit := List.take_append_drop (dropLen (ones v)) v
    have hlen : (v.take (dropLen (ones v))).length = dropLen (ones v) := by
      rw [List.length_take]
      omega
    have hones : ones (v.take (dropLen (ones v))) ≤ ones v := by
      have e := congrArg ones hsplit
      rw [ones_append] at e
      omega
    refine h.2 (v.take (dropLen (ones v))) (List.take_prefix _ _) ?_ ?_ ?_
    · intro e
      rw [e, List.length_nil] at hlen
      have := dropLen_pos (ones v)
      omega
    · intro e
      rw [e] at hlen
      omega
    · unfold WordDropped
      rw [hlen]
      exact lt_of_le_of_lt (Nat.pow_le_pow_right (by norm_num) hones)
        (three_pow_lt_two_pow_dropLen _)
  · exact dropLen_le_iff.mpr h.1

/-- With at least one odd step, a dropping word has `kOf s = ⌈s · log₂ 3⌉` steps. -/
theorem IsDroppingWord.length_eq_kOf {v : List Bool} (h : IsDroppingWord v) (hs : 0 < ones v) :
    v.length = kOf (ones v) := by
  rw [h.length_eq, dropLen_eq_kOf hs]

/-! ### Dropping words of integers -/

namespace DroppingWords

theorem take_itin : ∀ (j k : ℕ) (n : ℤ), j ≤ k → (itin k n).take j = itin j n
  | 0, k, n, _ => by simp [itin]
  | j + 1, 0, n, h => by omega
  | j + 1, k + 1, n, h => by
    simp only [itin, List.take_succ_cons]
    rw [take_itin j k (T n) (by omega)]

theorem wordDropped_itin (j : ℕ) (n : ℤ) :
    WordDropped (itin j n) ↔ (3 : ℤ) ^ odds j n < 2 ^ j := by
  rw [WordDropped, length_itin]
  norm_cast

end DroppingWords

/-- The first `k` parities of `n` spell a dropping word exactly when the multiplier
`3 ^ s / 2 ^ j` of the orbit of `n` first falls below `1` at step `k` (the coefficient stopping
time of `n` is `k`).  This is the hypothesis of `stopping_time_of_large`. -/
theorem isDroppingWord_itin_iff (k : ℕ) (n : ℤ) :
    IsDroppingWord (itin k n) ↔
      (3 : ℤ) ^ odds k n < 2 ^ k ∧ ∀ j, 0 < j → j < k → ¬ (3 : ℤ) ^ odds j n < 2 ^ j := by
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨(wordDropped_itin k n).mp h1, fun j hj hjk hd => ?_⟩
    have hlen : ((itin k n).take j).length = j := by
      rw [List.length_take, length_itin]
      omega
    refine h2 ((itin k n).take j) (List.take_prefix _ _) ?_ ?_ ?_
    · intro e
      rw [e, List.length_nil] at hlen
      omega
    · intro e
      rw [e, length_itin] at hlen
      omega
    · rw [take_itin j k n hjk.le]
      exact (wordDropped_itin j n).mpr hd
  · rintro ⟨h1, h2⟩
    refine ⟨(wordDropped_itin k n).mpr h1, fun u hu hne hneq hd => ?_⟩
    have hle : u.length ≤ k := by
      have := hu.length_le
      rwa [length_itin] at this
    have hlt : u.length < k := by
      refine lt_of_le_of_ne hle fun e => hneq (hu.eq_of_length ?_)
      rw [length_itin, e]
    have hu' : u = itin u.length n := by
      rw [← take_itin u.length k n hle]
      exact List.prefix_iff_eq_take.mp hu
    rw [hu'] at hd
    exact h2 u.length (List.length_pos_iff.mpr hne) hlt ((wordDropped_itin _ n).mp hd)

/-- For an integer `n ≥ 3 ^ k` whose first `k` parities spell a dropping word, `k` is the
stopping time: the orbit first falls below `n` at step `k`.  (Below `3 ^ k` this is the open
statement `CST`.) -/
theorem stopping_time_of_droppingWord {n : ℤ} {k : ℕ} (hn : 3 ^ k ≤ n)
    (h : IsDroppingWord (itin k n)) : T^[k] n < n ∧ ∀ j, 0 < j → j < k → n ≤ T^[j] n :=
  stopping_time_of_large hn ((isDroppingWord_itin_iff k n).mp h).1
    ((isDroppingWord_itin_iff k n).mp h).2

/-! ### Counting dropping words -/

namespace DroppingWords

/-- `scan p q v`: started at multiplier `p / q`, the multiplier first falls below `1` exactly at
the end of `v`.  With `p = q = 1` this is a Boolean test for dropping words. -/
def scan (p q : ℕ) : List Bool → Bool
  | [] => false
  | b :: v =>
    if (if b then 3 * p else p) < 2 * q then v.isEmpty
    else scan (if b then 3 * p else p) (2 * q) v

theorem mult_cons (b : Bool) (u : List Bool) (p q : ℕ) :
    p * 3 ^ ones (b :: u) < q * 2 ^ (b :: u).length ↔
      (if b then 3 * p else p) * 3 ^ ones u < 2 * q * 2 ^ u.length := by
  have e2 : q * 2 ^ (b :: u).length = 2 * q * 2 ^ u.length := by
    rw [List.length_cons, pow_succ]
    ring
  rw [e2]
  cases b
  · simp [ones]
  · have e1 : p * 3 ^ ones (true :: u) = 3 * p * 3 ^ ones u := by
      simp only [ones, ite_true, pow_succ]
      ring
    rw [e1]
    simp

theorem scan_iff : ∀ (v : List Bool) (p q : ℕ), q ≤ p →
    (scan p q v = true ↔ p * 3 ^ ones v < q * 2 ^ v.length ∧
      ∀ u : List Bool, u <+: v → u ≠ [] → u ≠ v → ¬ p * 3 ^ ones u < q * 2 ^ u.length) := by
  intro v
  induction v with
  | nil =>
    intro p q h
    simp only [scan, ones, pow_zero, mul_one, List.length_nil]
    constructor
    · intro h'
      cases h'
    · rintro ⟨h1, -⟩
      omega
  | cons b v ih =>
    intro p q h
    have hsingle : p * 3 ^ ones [b] < q * 2 ^ [b].length ↔
        (if b then 3 * p else p) < 2 * q := by
      rw [mult_cons]
      simp [ones]
    by_cases hlt : (if b then 3 * p else p) < 2 * q
    · have hs : scan p q (b :: v) = v.isEmpty := by simp [scan, hlt]
      rw [hs, List.isEmpty_iff]
      constructor
      · rintro rfl
        refine ⟨hsingle.mpr hlt, ?_⟩
        intro u hu hne hneq
        rcases List.prefix_cons_iff.mp hu with rfl | ⟨t, rfl, ht⟩
        · exact absurd rfl hne
        · rw [List.prefix_nil.mp ht] at hneq
          exact absurd rfl hneq
      · rintro ⟨-, h2⟩
        by_contra hv
        exact h2 [b] (by simp) (by simp) (by simpa using hv) (hsingle.mpr hlt)
    · have hs : scan p q (b :: v) = scan (if b then 3 * p else p) (2 * q) v := by
        simp [scan, hlt]
      rw [hs, ih _ _ (not_lt.mp hlt), mult_cons]
      refine and_congr_right fun _ => ?_
      constructor
      · intro h2 u hu hne hneq
        rcases List.prefix_cons_iff.mp hu with rfl | ⟨t, rfl, ht⟩
        · exact absurd rfl hne
        · rw [mult_cons]
          by_cases htn : t = []
          · subst htn
            simpa [ones] using hlt
          · exact h2 t ht htn (fun e => hneq (by rw [e]))
      · intro h2 u hu hne hneq
        have h3 := h2 (b :: u) (by simpa using hu) (by simp) (by simpa using hneq)
        rwa [mult_cons] at h3

/-- `scan 1 1` decides dropping words. -/
theorem scan_one_iff (v : List Bool) : scan 1 1 v = true ↔ IsDroppingWord v := by
  rw [scan_iff v 1 1 le_rfl]
  simp only [one_mul, IsDroppingWord, WordDropped]

instance : DecidablePred IsDroppingWord := fun v =>
  decidable_of_iff (scan 1 1 v = true) (scan_one_iff v)

/-! #### Lists of all words of a given length -/

theorem length_of_mem_words : ∀ {n : ℕ} {v : List Bool}, v ∈ words n → v.length = n
  | 0, v, h => by
    simp only [words, List.mem_singleton] at h
    rw [h, List.length_nil]
  | n + 1, v, h => by
    simp only [words, List.mem_flatMap, List.mem_cons, List.not_mem_nil, or_false] at h
    obtain ⟨u, hu, hv⟩ := h
    have hl := length_of_mem_words hu
    rcases hv with rfl | rfl <;> rw [List.length_cons, hl]

theorem mem_words_iff {n : ℕ} {v : List Bool} : v ∈ words n ↔ v.length = n :=
  ⟨length_of_mem_words, fun h => h ▸ mem_words v⟩

theorem nodup_words : ∀ n : ℕ, (words n).Nodup
  | 0 => by simp [words]
  | n + 1 => by
    simp only [words]
    rw [List.nodup_flatMap]
    refine ⟨fun v _ => by simp, (nodup_words n).imp ?_⟩
    intro a b hab
    simpa [Function.onFun] using hab.symm

/-- Counting over all words of length `n + 1`: split by the first letter. -/
theorem countP_words_succ (f : List Bool → Bool) (n : ℕ) :
    (words (n + 1)).countP f =
      (words n).countP (fun v => f (false :: v)) + (words n).countP (fun v => f (true :: v)) := by
  simp only [words]
  generalize words n = l
  induction l with
  | nil => simp
  | cons a l ih =>
    simp only [List.flatMap_cons, List.countP_append, ih, List.countP_cons, List.countP_nil]
    omega

/-- A cell `(n, m)` has `C(n, m)` words. -/
theorem countP_ones (n : ℕ) :
    ∀ m : ℕ, (words n).countP (fun v => decide (ones v = m)) = n.choose m := by
  induction n with
  | zero =>
    intro m
    cases m <;> simp [words, ones]
  | succ n ih =>
    intro m
    rw [countP_words_succ]
    have eA : (fun v : List Bool => decide (ones (false :: v) = m)) =
        fun v => decide (ones v = m) := by
      funext v
      simp [ones]
    rw [eA, ih]
    cases m with
    | zero =>
      have eB : (fun v : List Bool => decide (ones (true :: v) = 0)) = fun _ => false := by
        funext v
        simp [ones]
      rw [eB]
      simp
    | succ m' =>
      have eB : (fun v : List Bool => decide (ones (true :: v) = m' + 1)) =
          fun v => decide (ones v = m') := by
        funext v
        simp [ones]
      rw [eB, ih, Nat.choose_succ_succ']
      omega

end DroppingWords

/-- The dropping words with exactly `s` odd steps, listed: filter the `2 ^ dropLen s` words of
the forced length. -/
def droppingWords (s : ℕ) : List (List Bool) :=
  (words (dropLen s)).filter fun v => scan 1 1 v && decide (ones v = s)

/-- `droppingCount s`: the number of dropping words with exactly `s` odd steps.  OEIS A100982
for `s ≥ 1`; the value at `s = 0` counts the single halving. -/
def droppingCount (s : ℕ) : ℕ := (droppingWords s).length

/-- The list `droppingWords s` holds exactly the dropping words with `s` odd steps. -/
theorem mem_droppingWords {s : ℕ} {v : List Bool} :
    v ∈ droppingWords s ↔ IsDroppingWord v ∧ ones v = s := by
  simp only [droppingWords, List.mem_filter, Bool.and_eq_true, decide_eq_true_eq, scan_one_iff,
    mem_words_iff]
  constructor
  · rintro ⟨-, h1, h2⟩
    exact ⟨h1, h2⟩
  · rintro ⟨h1, h2⟩
    exact ⟨by rw [h1.length_eq, h2], h1, h2⟩

theorem nodup_droppingWords (s : ℕ) : (droppingWords s).Nodup :=
  (nodup_words _).filter _

/-- `droppingCount s` is the number of dropping words with `s` odd steps, as a cardinality. -/
theorem droppingCount_eq_ncard (s : ℕ) :
    droppingCount s = {v : List Bool | IsDroppingWord v ∧ ones v = s}.ncard := by
  have e : {v : List Bool | IsDroppingWord v ∧ ones v = s} = ↑(droppingWords s).toFinset := by
    ext v
    simp [mem_droppingWords]
  rw [e, Set.ncard_coe_finset, List.toFinset_card_of_nodup (nodup_droppingWords s)]
  rfl

/-! #### A table of the counts, by a transfer recursion checked by the kernel -/

namespace DroppingWords

/-- `countFrom n m p q`: the number of words with `n` steps, `m` of them odd, at whose end the
multiplier, started at `p / q`, first falls below `1`.  It walks the tree of undropped prefixes
instead of listing all `2 ^ n` words. -/
def countFrom : ℕ → ℕ → ℕ → ℕ → ℕ
  | 0, _, _, _ => 0
  | n + 1, m, p, q =>
    (if p < 2 * q then (if n = 0 ∧ m = 0 then 1 else 0) else countFrom n m p (2 * q)) +
      (match m with
        | 0 => 0
        | m' + 1 =>
          if 3 * p < 2 * q then (if n = 0 ∧ m' = 0 then 1 else 0)
          else countFrom n m' (3 * p) (2 * q))

theorem countP_isEmpty (n m : ℕ) :
    (words n).countP (fun v => v.isEmpty && decide (ones v = m)) =
      if n = 0 ∧ m = 0 then 1 else 0 := by
  cases n with
  | zero => cases m <;> simp [words, ones]
  | succ n =>
    have hne : ¬ (n + 1 = 0 ∧ m = 0) := by omega
    rw [ite_eq_right hne, List.countP_eq_zero]
    intro v hv
    have hl := length_of_mem_words hv
    cases v with
    | nil => simp at hl
    | cons b v => simp

theorem countP_scan (n : ℕ) : ∀ m p q : ℕ,
    (words n).countP (fun v => scan p q v && decide (ones v = m)) = countFrom n m p q := by
  induction n with
  | zero =>
    intro m p q
    simp [words, scan, countFrom]
  | succ n ih =>
    intro m p q
    rw [countP_words_succ]
    have hA : (words n).countP (fun v => scan p q (false :: v) && decide (ones (false :: v) = m)) =
        if p < 2 * q then (if n = 0 ∧ m = 0 then 1 else 0) else countFrom n m p (2 * q) := by
      by_cases h : p < 2 * q
      · have e : (fun v : List Bool => scan p q (false :: v) && decide (ones (false :: v) = m)) =
            fun v => v.isEmpty && decide (ones v = m) := by
          funext v
          simp [scan, ones, h]
        rw [e, countP_isEmpty, ite_eq_left h]
      · have e : (fun v : List Bool => scan p q (false :: v) && decide (ones (false :: v) = m)) =
            fun v => scan p (2 * q) v && decide (ones v = m) := by
          funext v
          simp [scan, ones, h]
        rw [e, ih, ite_eq_right h]
    rw [hA]
    cases m with
    | zero =>
      have e : (fun v : List Bool => scan p q (true :: v) && decide (ones (true :: v) = 0)) =
          fun _ => false := by
        funext v
        simp [ones]
      rw [e]
      simp [countFrom]
    | succ m' =>
      by_cases h : 3 * p < 2 * q
      · have e : (fun v : List Bool =>
            scan p q (true :: v) && decide (ones (true :: v) = m' + 1)) =
            fun v => v.isEmpty && decide (ones v = m') := by
          funext v
          simp [scan, ones, h]
        rw [e, countP_isEmpty]
        simp [countFrom, h]
      · have e : (fun v : List Bool =>
            scan p q (true :: v) && decide (ones (true :: v) = m' + 1)) =
            fun v => scan (3 * p) (2 * q) v && decide (ones v = m') := by
          funext v
          simp [scan, ones, h]
        rw [e, ih]
        simp [countFrom, h]

end DroppingWords

/-- The count agrees with the transfer recursion `countFrom` started at multiplier `1`. -/
theorem droppingCount_eq_countFrom (s : ℕ) :
    droppingCount s = countFrom (dropLen s) s 1 1 := by
  rw [droppingCount, droppingWords, ← List.countP_eq_length_filter, countP_scan]

/-- **The first counts**, for `s = 0, 1, …, 13` odd steps:
`1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045`.  From `s = 1` on this is OEIS A100982.
Checked by the kernel through `countFrom`. -/
theorem droppingCount_table :
    (List.range 14).map droppingCount =
      [1, 1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045] := by
  rw [show droppingCount = fun s => countFrom (dropLen s) s 1 1 from
    funext droppingCount_eq_countFrom]
  decide +kernel

/-- The forced lengths for `s = 0, 1, …, 13`: `1, 2, 4, 5, 7, 8, 10, 12, 13, 15, 16, 18, 20, 21`. -/
theorem dropLen_table :
    (List.range 14).map dropLen = [1, 2, 4, 5, 7, 8, 10, 12, 13, 15, 16, 18, 20, 21] := by
  decide +kernel

/-! ### The first-crossing recursion -/

namespace DroppingWords

/-- The cell `(n, m)`: all words with `n` steps, `m` of them odd. -/
def cell (n m : ℕ) : Finset (List Bool) :=
  ((words n).filter fun v => decide (ones v = m)).toFinset

theorem mem_cell {n m : ℕ} {v : List Bool} : v ∈ cell n m ↔ v.length = n ∧ ones v = m := by
  simp [cell, mem_words_iff]

theorem card_cell (n m : ℕ) : (cell n m).card = n.choose m := by
  rw [cell, List.toFinset_card_of_nodup ((nodup_words n).filter _),
    ← List.countP_eq_length_filter, countP_ones]

end DroppingWords

/-- **First-crossing identity on a sharp cell.**  If `3 ^ m < 2 ^ n`, every word with `n` steps
and `m` odd steps begins with exactly one dropping word, of some class `i ≤ m`, followed by an
arbitrary word of the cell `(n - dropLen i, m - i)`.  Counting both sides:

  `C(n, m) = ∑_{i ≤ m} droppingCount i * C(n - dropLen i, m - i)`. -/
theorem choose_eq_sum_droppingCount {n m : ℕ} (h : 3 ^ m < 2 ^ n) :
    n.choose m =
      ∑ i ∈ Finset.range (m + 1), droppingCount i * (n - dropLen i).choose (m - i) := by
  classical
  have key : cell n m = (Finset.range (m + 1)).biUnion fun i =>
      (droppingWords i).toFinset.biUnion fun w =>
        (cell (n - dropLen i) (m - i)).image (w ++ ·) := by
    ext v
    simp only [Finset.mem_biUnion, Finset.mem_range, List.mem_toFinset, mem_droppingWords,
      Finset.mem_image, mem_cell]
    constructor
    · rintro ⟨hl, ho⟩
      have hd : WordDropped v := by
        unfold WordDropped
        rw [hl, ho]
        exact h
      have hnp : ¬ NoPrefixDropped v := fun hnp =>
        hnp v List.prefix_rfl (ne_nil_of_wordDropped hd) hd
      obtain ⟨w, ⟨t, rfl⟩, hw⟩ := exists_dropping_prefix hnp
      rw [ones_append] at ho
      rw [List.length_append, hw.length_eq] at hl
      exact ⟨ones w, by omega, w, ⟨hw, rfl⟩, t, ⟨by omega, by omega⟩, rfl⟩
    · rintro ⟨i, hi, w, ⟨hw, rfl⟩, t, ⟨hl, ho⟩, rfl⟩
      have hle : dropLen (ones w) ≤ n :=
        dropLen_le_iff.mpr (lt_of_le_of_lt (Nat.pow_le_pow_right (by norm_num) (by omega)) h)
      rw [List.length_append, ones_append, hw.length_eq, hl, ho]
      constructor <;> omega
  rw [← card_cell, key, Finset.card_biUnion]
  · refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.card_biUnion]
    · have hc : ∀ w ∈ (droppingWords i).toFinset,
          ((cell (n - dropLen i) (m - i)).image (w ++ ·)).card =
            (n - dropLen i).choose (m - i) := fun w _ => by
        rw [Finset.card_image_of_injective _ (List.append_right_injective w), card_cell]
      rw [Finset.sum_congr rfl hc, Finset.sum_const, smul_eq_mul,
        List.toFinset_card_of_nodup (nodup_droppingWords i)]
      rfl
    · intro w hw w' hw' hne
      rw [Function.onFun, Finset.disjoint_left]
      intro v hv hv'
      rw [Finset.mem_coe, List.mem_toFinset, mem_droppingWords] at hw hw'
      obtain ⟨t, -, rfl⟩ := Finset.mem_image.mp hv
      obtain ⟨t', -, e⟩ := Finset.mem_image.mp hv'
      exact hne (dropping_append_inj hw.1 hw'.1 e.symm).1
  · intro i _ i' _ hne
    rw [Function.onFun, Finset.disjoint_left]
    intro v hv hv'
    simp only [Finset.mem_biUnion, Finset.mem_image, List.mem_toFinset,
      mem_droppingWords] at hv hv'
    obtain ⟨w, ⟨hw, rfl⟩, t, -, rfl⟩ := hv
    obtain ⟨w', ⟨hw', rfl⟩, t', -, e⟩ := hv'
    exact hne (congrArg ones (dropping_append_inj hw hw' e.symm).1)

/-- **The first-crossing recursion for the counts** (uniform form): with `k = dropLen s`,

  `C(k, s) = droppingCount s + ∑_{i < s} droppingCount i * C(k - dropLen i, s - i)`.

Every word of the cell `(k, s)` has dropped by its end; cut it at its first drop.  The sum
includes the class `i = 0` (the words that begin with a halving). -/
theorem droppingCount_recursion (s : ℕ) :
    (dropLen s).choose s = droppingCount s +
      ∑ i ∈ Finset.range s, droppingCount i * (dropLen s - dropLen i).choose (s - i) := by
  rw [choose_eq_sum_droppingCount (three_pow_lt_two_pow_dropLen s), Finset.sum_range_succ,
    Nat.sub_self, Nat.sub_self, Nat.choose_self, mul_one, add_comm]

theorem droppingCount_zero : droppingCount 0 = 1 := by
  rw [droppingCount_eq_countFrom]
  decide +kernel

theorem dropLen_zero : dropLen 0 = 1 := by decide +kernel

/-- **The elementary recursion of the notes** (`Cycles as Temperaments.md`, M2, item 7): for
`s ≥ 1` and `k = dropLen s = ⌈s · log₂ 3⌉`,

  `d(s) = C(k - 2, s - 1) - ∑_{0 < i < s} d(i) * C(k - 1 - k(i), s - i)`,

stated here without subtraction.  A dropping word with an odd step begins with an odd step and
ends with a halving, which leaves `C(k - 2, s - 1)` candidates; the sum removes those that
dropped earlier.  It follows from the first-crossing identity on the two sharp cells `(k, s)`
and `(k - 1, s - 1)` and Pascal's rule. -/
theorem droppingCount_first_crossing {s : ℕ} (hs : 0 < s) :
    droppingCount s + ∑ i ∈ Finset.Ico 1 s,
        droppingCount i * (dropLen s - 1 - dropLen i).choose (s - i) =
      (dropLen s - 2).choose (s - 1) := by
  obtain ⟨t, rfl⟩ : ∃ t, s = t + 1 := ⟨s - 1, by omega⟩
  have hk2 : 2 ≤ dropLen (t + 1) := by
    have h1 := dropLen_lt_dropLen (show 0 < t + 1 by omega)
    have h2 := dropLen_pos 0
    omega
  obtain ⟨k, hk⟩ : ∃ k, dropLen (t + 1) = k + 2 := ⟨dropLen (t + 1) - 2, by omega⟩
  have hsharp : 3 ^ t < 2 ^ (k + 1) := by
    have h1 := three_pow_lt_two_pow_dropLen (t + 1)
    rw [hk, pow_succ, pow_succ] at h1
    omega
  have hP : ∀ i ∈ Finset.Ico 1 (t + 1),
      droppingCount i * (k + 2 - dropLen i).choose (t + 1 - i) =
        droppingCount i * (k + 1 - dropLen i).choose (t - i) +
          droppingCount i * (k + 1 - dropLen i).choose (t + 1 - i) := by
    intro i hi
    rw [Finset.mem_Ico] at hi
    have hlt := dropLen_lt_dropLen (show i < t + 1 by omega)
    rw [hk] at hlt
    have e1 : k + 2 - dropLen i = (k + 1 - dropLen i) + 1 := by omega
    have e2 : t + 1 - i = (t - i) + 1 := by omega
    rw [e1, e2, Nat.choose_succ_succ', mul_add]
  have U1 := droppingCount_recursion (t + 1)
  rw [hk, Finset.range_eq_Ico, Finset.sum_eq_sum_Ico_succ_bot (show 0 < t + 1 by omega),
    droppingCount_zero, dropLen_zero, one_mul, Nat.zero_add, Finset.sum_congr rfl hP,
    Finset.sum_add_distrib, Nat.choose_succ_succ'] at U1
  have U2 := choose_eq_sum_droppingCount hsharp
  rw [Finset.range_eq_Ico, Finset.sum_eq_sum_Ico_succ_bot (show 0 < t + 1 by omega),
    droppingCount_zero, dropLen_zero, one_mul, Nat.zero_add] at U2
  rw [hk]
  have e21 : k + 2 - 1 = k + 1 := rfl
  have e22 : k + 2 - 2 = k := rfl
  have e11 : k + 1 - 1 = k := rfl
  have e10 : t + 1 - 1 = t := rfl
  simp only [e21, e22, e11, e10, Nat.sub_zero] at U1 U2 ⊢
  omega

end Collatz
