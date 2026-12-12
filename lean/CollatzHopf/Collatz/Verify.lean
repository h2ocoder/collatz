import Collatz.SmallCycles

/-!
# Verification to `2 ^ 20`, checked by the kernel

`Collatz/SmallCycles.lean` proves that a nontrivial positive cycle of the Terras map has at
least `306` odd steps, from a kernel check that every positive integer below `2 ^ 16` reaches
`1`.  This file pushes the verified range to `2 ^ 20 = 1048576` and reads off the stronger
bounds.  Everything is checked by the Lean kernel (`decide +kernel`): no `native_decide`, no
axioms beyond the three standard ones.

## What is proved

* `reachesOne_below_1048576` — every positive integer below `2 ^ 20` reaches `1`;
* `nontrivial_cycle_elements_ge_1048576` — a nontrivial positive cycle has no element below
  `2 ^ 20`;
* `nontrivial_cycle_odds_ge_2966` — it has at least `2966` odd steps;
* `nontrivial_cycle_period_ge_4701` — it has at least `4701 = kOf 2966` Terras steps
  (`kOf_2966`);
* `arith_1048576_fails_at_2966` — the arithmetic check fails at `s = 2966`, so `2966` is all
  that verification to `2 ^ 20` gives by this method.

## What is not proved

**Neither the Collatz conjecture nor the absence of nontrivial cycles is proved here.**  These
are lower bounds on the size of a hypothetical cycle.  The method is Eliahou's (1993, after
Crandall 1978) in toy size.  The literature is far ahead: the conjecture has been verified by
computer for all starting values below `2 ^ 68` (Barina 2021) and later below `2 ^ 71`, and
with such ranges the same method gives cycle lengths above `10 ^ 11`.  Those are long
distributed computations and cannot be replayed inside a proof checker; `2 ^ 20` is what the
Lean kernel does in a few seconds.

A larger verified range only moves the bound outward, and it can never finish the job: for a
verification bound `M` the arithmetic check `(3 M + 1) ^ s < 2 ^ kOf s * M ^ s` compares the
comma `2 ^ kOf s / 3 ^ s` with `(1 + 1 / (3 M)) ^ s`, and because `log₂ 3` has arbitrarily good
rational approximations the comma comes arbitrarily close to `1`, so for every `M` the check
fails at some `s`.  (It would fail anyway: the comma stays below `2` and the other side is
unbounded.  The good approximations are why it fails early.)  For `M = 2 ^ 20` it fails first
at `s = 2966 = 306 + 4 * 665`, where `4701 / 2966` is an intermediate fraction between the
convergents `485 / 306` and `24727 / 15601` of `log₂ 3`.  See "What this does not show" at
the end of `Collatz/SmallCycles.lean`, which applies word for word.

## How the range is checked: lanes

The check of `SmallCycles` (`dropCheck`) walks through the integers one at a time, and the
kernel pays for every unfolding: about a hundred microseconds and ten kilobytes of cache per
Terras step.  Measured, `dropCheck 135 131072` (the range `2 ^ 17`, `455 893` steps) takes
`55` seconds and `4.4` GB; the `3 653 717` steps needed below `2 ^ 20` would take some seven
minutes and `35` GB.  The kernel is fast at exactly one thing, arithmetic on big natural
numbers (it calls GMP).  So this file does the verification *inside* big numbers.

A natural number is read in base `B = 2 ^ 40` as a row of *lanes* (`pack`), each lane holding
one integer.  One Terras step in all lanes at once is seven arithmetic operations on the
whole number (`laneStep`): take the parity of every lane with one `&&&`, turn it into a mask,
add `2 x + 1` to the odd lanes, halve.  Lanes do not interfere as long as every lane stays
below `2 ^ 38`, and that is checked at every step (`lanesBelow`), not assumed.  A block of
`65536` consecutive integers is handled by `16384` lanes holding its members that are
`3 (mod 4)`; the other residues fall below themselves within two steps
(`drops_of_mod_four_ne_three`).  After `328` steps every lane holds a number below `4`
(`chunkCheck`), so every lane has fallen below its starting value (the lane that starts at
`3` is treated by hand), and strong induction (`reachesOne_of_drops_below`) finishes.

The soundness of the lane arithmetic is proved once, for lists (`laneStep_pack`,
`laneRun_sound`, `chunkCheck_sound`); the sixteen blocks are then sixteen kernel evaluations
(`block_0`, …, `block_15`).  The programs and their soundness proofs live in the namespace
`Collatz.Verify`.

## Cost

Measured with Lean `4.35.0-rc3` on the development machine; the heavy steps are the lemmas
proved by `decide +kernel`.

* `Verify.block_0`, …, `Verify.block_15`: about `0.2` s of kernel time each, `3.3` s in all;
* `Verify.arithCheckFast_1048576`: `0.8` s;
* `kOf_2966`, `arith_1048576_fails_at_2966`: well under a second;
* the whole file: about `20` s once the imports are loaded, and about `0.3` GB above what
  the imports take.
-/

namespace Collatz

open PoSW

namespace Verify

open SmallCycles

/-! ### Lanes: several integers in one natural number -/

/-- `pack w xs` is the natural number whose base-`2 ^ w` digits, lowest first, are `xs`.
The `i`-th entry of the list is *lane* `i` of the number. -/
def pack (w : ℕ) : List ℕ → ℕ
  | [] => 0
  | x :: xs => x + 2 ^ w * pack w xs

/-- Packing a concatenation.  (Elementary.) -/
theorem pack_append (w : ℕ) (xs ys : List ℕ) :
    pack w (xs ++ ys) = pack w xs + 2 ^ (w * xs.length) * pack w ys := by
  induction xs with
  | nil => simp [pack]
  | cons x xs ih =>
    simp only [List.cons_append, pack, ih, List.length_cons]
    ring

/-- `pack` is linear: lane `i` holding `a + c * xs[i]`.  (Elementary.) -/
theorem pack_map_affine (w a c : ℕ) (xs : List ℕ) :
    pack w (xs.map (fun i => a + c * i)) =
      a * pack w (List.replicate xs.length 1) + c * pack w xs := by
  induction xs with
  | nil => simp [pack]
  | cons x xs ih =>
    simp only [List.map_cons, List.length_cons, List.replicate_succ, pack, ih]
    ring

/-- Multiplying the all-ones number by `m` puts `m` in every lane.  (Elementary.) -/
theorem pack_replicate_mul (w n m : ℕ) :
    pack w (List.replicate n 1) * m = pack w (List.replicate n m) := by
  induction n with
  | zero => simp [pack]
  | succ n ih =>
    simp only [List.replicate_succ, pack, ← ih]
    ring

/-- **Bitwise `and` acts lane by lane**, provided the lowest lanes fit in `w` bits.  This is
the one fact about bits that the lane method needs.  (Elementary: compare bit by bit.) -/
theorem land_split {w a b c d : ℕ} (ha : a < 2 ^ w) (hc : c < 2 ^ w) :
    (a + 2 ^ w * b) &&& (c + 2 ^ w * d) = (a &&& c) + 2 ^ w * (b &&& d) := by
  have hac : a &&& c < 2 ^ w := lt_of_le_of_lt Nat.and_le_left ha
  apply Nat.eq_of_testBit_eq
  intro i
  rw [Nat.testBit_and, Nat.add_comm a, Nat.add_comm c, Nat.add_comm (a &&& c),
    Nat.testBit_two_pow_mul_add _ ha, Nat.testBit_two_pow_mul_add _ hc,
    Nat.testBit_two_pow_mul_add _ hac]
  split_ifs <;> simp [Nat.testBit_and]

/-- If masking every lane with `2 ^ k - 1` changes nothing, every lane is below `2 ^ k`.
(Induction on the list, with `land_split`.) -/
theorem lanes_lt_of_land {w k : ℕ} (hk : k ≤ w) :
    ∀ xs : List ℕ, (∀ x ∈ xs, x < 2 ^ w) →
      pack w xs &&& pack w (List.replicate xs.length (2 ^ k - 1)) = pack w xs →
      ∀ x ∈ xs, x < 2 ^ k
  | [], _, _ => by simp
  | x :: xs, h, e => by
    have hx : x < 2 ^ w := h x List.mem_cons_self
    have hm : 2 ^ k - 1 < 2 ^ w :=
      lt_of_lt_of_le (Nat.sub_lt (Nat.two_pow_pos k) Nat.one_pos)
        (Nat.pow_le_pow_right (by norm_num) hk)
    simp only [List.length_cons, List.replicate_succ, pack] at e
    rw [land_split hx hm] at e
    have hxm : x &&& (2 ^ k - 1) < 2 ^ w := lt_of_le_of_lt Nat.and_le_left hx
    have e1 : x &&& (2 ^ k - 1) = x := by
      have e' := congrArg (fun t => t % 2 ^ w) e
      simp only [Nat.add_mul_mod_self_left] at e'
      rwa [Nat.mod_eq_of_lt hxm, Nat.mod_eq_of_lt hx] at e'
    have e2 : pack w xs &&& pack w (List.replicate xs.length (2 ^ k - 1)) = pack w xs := by
      rw [e1] at e
      exact Nat.eq_of_mul_eq_mul_left (Nat.two_pow_pos w) (Nat.add_left_cancel e)
    intro y hy
    rcases List.mem_cons.mp hy with rfl | hy
    · rw [Nat.and_two_pow_sub_one_eq_mod] at e1
      exact lt_of_eq_of_lt e1.symm (Nat.mod_lt _ (Nat.two_pow_pos k))
    · exact lanes_lt_of_land hk xs (fun z hz => h z (List.mem_cons_of_mem _ hz)) e2 y hy

/-! ### One Terras step in every lane -/

/-- **One Terras step in every lane at once.**  `U` is the number with a `1` in every lane.
`X &&& U` is the parity of every lane; times `2 ^ w - 1` it is a mask that selects the odd
lanes; so the numerator holds `x` in the even lanes and `x + 1 + 2 x = 3 x + 1` in the odd
ones, and every lane of it is even. -/
def laneStep (w U X : ℕ) : ℕ :=
  (X + (X &&& U) + 2 * (X &&& ((X &&& U) * (2 ^ w - 1)))) / 2

/-- The numerator of `laneStep` is twice the packed list of Terras images. -/
theorem laneStep_aux {w : ℕ} (hw : 0 < w) :
    ∀ xs : List ℕ, (∀ x ∈ xs, x < 2 ^ w) →
      pack w xs + (pack w xs &&& pack w (List.replicate xs.length 1)) +
        2 * (pack w xs &&&
          ((pack w xs &&& pack w (List.replicate xs.length 1)) * (2 ^ w - 1))) =
      2 * pack w (xs.map stepN)
  | [], _ => by simp [pack]
  | x :: xs, h => by
    have hx : x < 2 ^ w := h x List.mem_cons_self
    have ih := laneStep_aux hw xs (fun y hy => h y (List.mem_cons_of_mem _ hy))
    have h1 : 1 < 2 ^ w := Nat.one_lt_two_pow (by omega)
    have hpos := Nat.two_pow_pos w
    simp only [List.length_cons, List.replicate_succ, List.map_cons, pack]
    generalize pack w xs = X at ih ⊢
    generalize pack w (List.replicate xs.length 1) = U at ih ⊢
    generalize pack w (xs.map stepN) = R at ih ⊢
    rw [land_split hx h1, Nat.and_one_is_mod]
    have hp : x % 2 * (2 ^ w - 1) < 2 ^ w := by
      rcases Nat.mod_two_eq_zero_or_one x with h0 | h0 <;> rw [h0] <;> omega
    have e : (x % 2 + 2 ^ w * (X &&& U)) * (2 ^ w - 1) =
        x % 2 * (2 ^ w - 1) + 2 ^ w * ((X &&& U) * (2 ^ w - 1)) := by ring
    rw [e, land_split hx hp]
    have hsel : x &&& (x % 2 * (2 ^ w - 1)) = x % 2 * x := by
      rcases Nat.mod_two_eq_zero_or_one x with h0 | h0 <;> rw [h0]
      · simp
      · rw [one_mul, one_mul, Nat.and_two_pow_sub_one_eq_mod, Nat.mod_eq_of_lt hx]
    rw [hsel]
    have hstep : x + x % 2 + 2 * (x % 2 * x) = 2 * stepN x := by
      unfold stepN
      split_ifs with h0
      · rw [h0]; omega
      · have h0' : x % 2 = 1 := by omega
        rw [h0']; omega
    linear_combination (2 ^ w) * ih + hstep

/-- **`laneStep` is the Terras map in every lane**, as long as every lane fits in `w` bits.
(Induction on the list, with `land_split`.) -/
theorem laneStep_pack {w : ℕ} (hw : 0 < w) (xs : List ℕ) (h : ∀ x ∈ xs, x < 2 ^ w) :
    laneStep w (pack w (List.replicate xs.length 1)) (pack w xs) = pack w (xs.map stepN) := by
  unfold laneStep
  rw [laneStep_aux hw xs h, Nat.mul_div_cancel_left _ (by norm_num)]

/-- `lanesBelow U k X`: every lane of `X` is below `2 ^ k`.  (`U` has a `1` in every lane.) -/
def lanesBelow (U k X : ℕ) : Bool := Nat.beq (X &&& (U * (2 ^ k - 1))) X

/-- Soundness of `lanesBelow`. -/
theorem lanesBelow_sound {w k : ℕ} (hk : k ≤ w) (xs : List ℕ) (h : ∀ x ∈ xs, x < 2 ^ w)
    (hb : lanesBelow (pack w (List.replicate xs.length 1)) k (pack w xs) = true) :
    ∀ x ∈ xs, x < 2 ^ k := by
  unfold lanesBelow at hb
  rw [pack_replicate_mul] at hb
  exact lanes_lt_of_land hk xs h (Nat.eq_of_beq_eq_true hb)

/-- A Terras step at most doubles.  (Trivial.) -/
theorem stepN_le (x : ℕ) : stepN x ≤ 2 * x := by
  unfold stepN
  split_ifs <;> omega

/-- `laneRun w U F X`: starting from `X`, every lane stays below `2 ^ (w - 2)` for `F` Terras
steps, and after them every lane is below `4`.  The first condition is what keeps the lanes
from spilling into each other; it is checked, not assumed. -/
def laneRun (w U : ℕ) : ℕ → ℕ → Bool
  | 0, X => lanesBelow U 2 X
  | f + 1, X => lanesBelow U (w - 2) X && laneRun w U f (laneStep w U X)

/-- **Soundness of `laneRun`**: if the program answers `true`, the `F`-th Terras iterate of
every lane is below `4`. -/
theorem laneRun_sound {w : ℕ} (hw : 2 ≤ w) :
    ∀ (F : ℕ) (xs : List ℕ), (∀ x ∈ xs, x < 2 ^ w) →
      laneRun w (pack w (List.replicate xs.length 1)) F (pack w xs) = true →
      ∀ x ∈ xs, stepN^[F] x < 4
  | 0, xs, h, hr => by
    simp only [laneRun] at hr
    have h4 := lanesBelow_sound hw xs h hr
    intro x hx
    simpa using h4 x hx
  | F + 1, xs, h, hr => by
    simp only [laneRun, Bool.and_eq_true] at hr
    have hsmall := lanesBelow_sound (Nat.sub_le w 2) xs h hr.1
    have h3 : 2 ^ w = 4 * 2 ^ (w - 2) := by
      obtain ⟨v, rfl⟩ : ∃ v, w = v + 2 := ⟨w - 2, by omega⟩
      rw [Nat.add_sub_cancel]
      ring
    have hnext : ∀ y ∈ xs.map stepN, y < 2 ^ w := by
      intro y hy
      obtain ⟨x, hx, rfl⟩ := List.mem_map.mp hy
      have h1 := hsmall x hx
      have h2 := stepN_le x
      omega
    have hr2 := hr.2
    rw [laneStep_pack (by omega) xs h] at hr2
    have ih := laneRun_sound hw F (xs.map stepN) hnext (by rwa [List.length_map])
    intro x hx
    rw [Function.iterate_succ_apply]
    exact ih (stepN x) (List.mem_map_of_mem hx)

/-! ### Filling the lanes with an arithmetic progression

The starting number of a block is written in closed form, so that the kernel builds it with
a handful of operations instead of one per lane. -/

/-- `repunit w n = 1 + B + … + B ^ (n - 1)` with `B = 2 ^ w`: a `1` in each of `n` lanes. -/
def repunit (w n : ℕ) : ℕ := (2 ^ (w * n) - 1) / (2 ^ w - 1)

/-- `ramp w n = 0 + 1 · B + 2 · B ^ 2 + … + (n - 1) · B ^ (n - 1)`: lane `i` holds `i`. -/
def ramp (w n : ℕ) : ℕ := (n * 2 ^ (w * n) - 2 ^ w * repunit w n) / (2 ^ w - 1)

/-- The geometric sum, without division. -/
theorem pack_repunit_aux (w n : ℕ) :
    pack w (List.replicate n 1) * (2 ^ w - 1) + 1 = 2 ^ (w * n) := by
  induction n with
  | zero => simp [pack]
  | succ n ih =>
    have hB : 2 ^ w = (2 ^ w - 1) + 1 := by have := Nat.two_pow_pos w; omega
    simp only [List.replicate_succ, pack]
    rw [mul_add_one, pow_add, ← ih]
    generalize 2 ^ w - 1 = c at hB ⊢
    rw [hB]
    ring

/-- `repunit w n` has a `1` in each of `n` lanes.  (Geometric sum.) -/
theorem pack_repunit {w : ℕ} (hw : 0 < w) (n : ℕ) :
    pack w (List.replicate n 1) = repunit w n := by
  have h1 : 1 < 2 ^ w := Nat.one_lt_two_pow (by omega)
  unfold repunit
  rw [← pack_repunit_aux w n, Nat.add_sub_cancel, Nat.mul_div_cancel _ (by omega)]

/-- The arithmetico-geometric sum, without division. -/
theorem pack_range_aux (w n : ℕ) :
    pack w (List.range n) * (2 ^ w - 1) + 2 ^ w * pack w (List.replicate n 1) =
      n * 2 ^ (w * n) := by
  induction n with
  | zero => simp [pack]
  | succ n ih =>
    have hB : 2 ^ w = (2 ^ w - 1) + 1 := by have := Nat.two_pow_pos w; omega
    rw [List.range_succ, List.replicate_succ', pack_append, pack_append, List.length_range,
      List.length_replicate, mul_add_one, pow_add]
    simp only [pack, mul_zero, add_zero]
    generalize 2 ^ w - 1 = c at hB ih ⊢
    generalize pack w (List.range n) = R at ih ⊢
    generalize pack w (List.replicate n 1) = U at ih ⊢
    generalize 2 ^ (w * n) = Bn at ih ⊢
    rw [hB] at ih ⊢
    linear_combination ih

/-- `ramp w n` holds `i` in lane `i`, for `i < n`.  (Arithmetico-geometric sum.) -/
theorem pack_range {w : ℕ} (hw : 0 < w) (n : ℕ) : pack w (List.range n) = ramp w n := by
  have h1 : 1 < 2 ^ w := Nat.one_lt_two_pow (by omega)
  unfold ramp
  rw [← pack_repunit hw, ← pack_range_aux w n, Nat.add_sub_cancel,
    Nat.mul_div_cancel _ (by omega)]

/-! ### A block of consecutive integers -/

/-- `chunkCheck w n F lo`: `n` lanes of `w` bits are filled with `lo + 3, lo + 7, …,
lo + 4 n - 1`; every lane stays below `2 ^ (w - 2)` for `F` Terras steps and is below `4`
after them. -/
def chunkCheck (w n F lo : ℕ) : Bool :=
  Nat.ble (lo + 4 * n) (2 ^ w) &&
    laneRun w (repunit w n) F ((lo + 3) * repunit w n + 4 * ramp w n)

/-- **Soundness of `chunkCheck`**: the `F`-th Terras iterate of `lo + 3 + 4 i` is below `4`,
for every `i < n`. -/
theorem chunkCheck_sound {w n F lo : ℕ} (hw : 2 ≤ w) (h : chunkCheck w n F lo = true) :
    ∀ i < n, stepN^[F] (lo + 3 + 4 * i) < 4 := by
  simp only [chunkCheck, Bool.and_eq_true, Nat.ble_eq] at h
  obtain ⟨hle, hr⟩ := h
  have hlt : ∀ x ∈ (List.range n).map (fun i => lo + 3 + 4 * i), x < 2 ^ w := by
    intro x hx
    obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hx
    have := List.mem_range.mp hi
    omega
  have hpack : pack w ((List.range n).map (fun i => lo + 3 + 4 * i)) =
      (lo + 3) * repunit w n + 4 * ramp w n := by
    rw [pack_map_affine, List.length_range, pack_repunit (by omega), pack_range (by omega)]
  have hU : pack w (List.replicate ((List.range n).map (fun i => lo + 3 + 4 * i)).length 1) =
      repunit w n := by
    rw [List.length_map, List.length_range, pack_repunit (by omega)]
  rw [← hpack, ← hU] at hr
  intro i hi
  exact laneRun_sound hw F _ hlt hr _ (List.mem_map.mpr ⟨i, List.mem_range.mpr hi, rfl⟩)

/-- Iterating `stepN` is iterating the Terras map `T` on the natural numbers. -/
theorem iterate_stepN_cast (j x : ℕ) : T^[j] (x : ℤ) = ((stepN^[j] x : ℕ) : ℤ) := by
  induction j generalizing x with
  | zero => rfl
  | succ j ih =>
    rw [Function.iterate_succ_apply, Function.iterate_succ_apply, stepN_cast, ih]

/-- An integer above `1` that is not `3 (mod 4)` falls below itself within two Terras steps:
an even `x` goes to `x / 2`, and `x = 4 m + 1` goes to `6 m + 2` and then to `3 m + 1`.
(Elementary; the first two levels of the sieve in `Collatz/Sieve.lean`.) -/
theorem drops_of_mod_four_ne_three {x : ℕ} (h : x % 4 ≠ 3) :
    x ≤ 1 ∨ ∃ j : ℕ, T^[j] (x : ℤ) < (x : ℤ) := by
  by_cases hx : x ≤ 1
  · exact Or.inl hx
  · right
    by_cases he : x % 2 = 0
    · refine ⟨1, ?_⟩
      have h1 : stepN^[1] x < x := by
        rw [Function.iterate_one]
        unfold stepN
        split_ifs
        omega
      rw [iterate_stepN_cast]
      exact_mod_cast h1
    · refine ⟨2, ?_⟩
      have h2 : stepN^[2] x < x := by
        change stepN (stepN x) < x
        unfold stepN
        split_ifs <;> omega
      rw [iterate_stepN_cast]
      exact_mod_cast h2

/-- **A checked block drops.**  If `chunkCheck` answers `true` for the block
`lo ≤ x < lo + 4 n`, every `x > 1` in the block falls below itself. -/
theorem drops_of_chunkCheck {w n F lo : ℕ} (hw : 2 ≤ w) (hlo : lo % 4 = 0)
    (h : chunkCheck w n F lo = true) (x : ℕ) (h1 : lo ≤ x) (h2 : x < lo + 4 * n) :
    x ≤ 1 ∨ ∃ j : ℕ, T^[j] (x : ℤ) < (x : ℤ) := by
  by_cases h3 : x % 4 = 3
  · by_cases hx3 : x = 3
    · -- `3` is in a lane, but "below `4`" says nothing about it: `3 → 5 → 8 → 4 → 2`
      subst hx3
      exact Or.inr (fallsBelow_sound 4 3 3 (by decide))
    · right
      have hi : (x - lo) / 4 < n := by omega
      have hx : x = lo + 3 + 4 * ((x - lo) / 4) := by omega
      have h4 := chunkCheck_sound hw h _ hi
      rw [← hx] at h4
      refine ⟨F, ?_⟩
      rw [iterate_stepN_cast]
      have h5 : stepN^[F] x < x := by omega
      exact_mod_cast h5
  · exact drops_of_mod_four_ne_three h3

/-! ### The sixteen blocks below `2 ^ 20`

Each `block_c` below is one kernel evaluation of about `0.2` s: `328` lane steps on numbers
of `16384 * 40 = 655 360` bits.  They are sixteen separate declarations rather than one
because the kernel keeps every intermediate number until the end of a declaration, about
`0.2` GB per block. -/

/-- `block c`: the lane check for the `c`-th block of `65536` consecutive integers,
`65536 c ≤ x < 65536 (c + 1)`, with `16384` lanes of `40` bits and `328` Terras steps.
(`837799`, in block `12`, needs all `328`: it reaches `2` at step `328` and not before.) -/
def block (c : ℕ) : Bool := chunkCheck 40 16384 328 (c * 65536)

/-- Kernel computation: block `0` (about `0.2` s). -/
theorem block_0 : block 0 = true := by decide +kernel

/-- Kernel computation: block `1` (about `0.2` s). -/
theorem block_1 : block 1 = true := by decide +kernel

/-- Kernel computation: block `2` (about `0.2` s). -/
theorem block_2 : block 2 = true := by decide +kernel

/-- Kernel computation: block `3` (about `0.2` s). -/
theorem block_3 : block 3 = true := by decide +kernel

/-- Kernel computation: block `4` (about `0.2` s). -/
theorem block_4 : block 4 = true := by decide +kernel

/-- Kernel computation: block `5` (about `0.2` s). -/
theorem block_5 : block 5 = true := by decide +kernel

/-- Kernel computation: block `6` (about `0.2` s). -/
theorem block_6 : block 6 = true := by decide +kernel

/-- Kernel computation: block `7` (about `0.2` s). -/
theorem block_7 : block 7 = true := by decide +kernel

/-- Kernel computation: block `8` (about `0.2` s). -/
theorem block_8 : block 8 = true := by decide +kernel

/-- Kernel computation: block `9` (about `0.2` s). -/
theorem block_9 : block 9 = true := by decide +kernel

/-- Kernel computation: block `10` (about `0.2` s). -/
theorem block_10 : block 10 = true := by decide +kernel

/-- Kernel computation: block `11` (about `0.2` s). -/
theorem block_11 : block 11 = true := by decide +kernel

/-- Kernel computation: block `12` (about `0.2` s). -/
theorem block_12 : block 12 = true := by decide +kernel

/-- Kernel computation: block `13` (about `0.2` s). -/
theorem block_13 : block 13 = true := by decide +kernel

/-- Kernel computation: block `14` (about `0.2` s). -/
theorem block_14 : block 14 = true := by decide +kernel

/-- Kernel computation: block `15` (about `0.2` s). -/
theorem block_15 : block 15 = true := by decide +kernel

/-- All sixteen blocks pass. -/
theorem block_all : ∀ c < 16, block c = true := by
  intro c hc
  interval_cases c
  exacts [block_0, block_1, block_2, block_3, block_4, block_5, block_6, block_7, block_8,
    block_9, block_10, block_11, block_12, block_13, block_14, block_15]

/-- Every integer `1 < x < 2 ^ 20` falls below itself under iteration of the Terras map. -/
theorem drops_below_1048576 (x : ℕ) (hx : x < 1048576) :
    x ≤ 1 ∨ ∃ j : ℕ, T^[j] (x : ℤ) < (x : ℤ) := by
  have hb : chunkCheck 40 16384 328 (x / 65536 * 65536) = true :=
    block_all (x / 65536) (by omega)
  exact drops_of_chunkCheck (by norm_num) (by omega) hb x (by omega) (by omega)

/-! ### The arithmetic check, with the exponent `kOf s` carried along

`SmallCycles.arithCheck` finds `kOf s` afresh for every `s` through `Nat.log2`, which the
kernel evaluates by unfolding, one halving at a time, so the cost of the whole check grows
like `S ^ 2`.  Measured: `1.5` s for `arithCheck 65536 306`, and for `M = 2 ^ 20`, `2.8` s
up to `S = 300` and `8.7` s up to `S = 600`; at that rate `S = 2966` takes minutes.
Here the exponent is carried from `s` to `s + 1` instead (it goes up by `1` or by `2`), and
the program checks that the exponent it uses is not too large.  It does not need to know
that it is exactly `kOf s`. -/

/-- If `2 ^ k < 2 * 3 ^ s` then `k ≤ kOf s`.  (Because `3 ^ s ≤ 2 ^ kOf s`.) -/
theorem le_kOf_of_lt {s k : ℕ} (h : 2 ^ k < 2 * 3 ^ s) : k ≤ kOf s := by
  by_contra hlt
  have h1 : kOf s + 1 ≤ k := by omega
  have h2 : 2 ^ (kOf s + 1) ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) h1
  have h3 : 3 ^ s ≤ 2 ^ kOf s := Nat.le_pow_clog (by norm_num) _
  rw [pow_succ] at h2
  omega

/-- The candidate for `kOf (s + 1)`, given the candidate `k` for `kOf s`: `k + 2` if
`2 ^ (k + 1) < 3 ^ (s + 1)`, and `k + 1` otherwise. -/
def nextK (s k : ℕ) : ℕ := cond (Nat.blt (2 ^ (k + 1)) (3 ^ (s + 1))) (k + 2) (k + 1)

/-- `arithFrom M f s k`: for each of `t = s + 1, …, s + f`, with `k'` the exponent carried
along from `k`, both `2 ^ k' < 2 * 3 ^ t` (so that `k' ≤ kOf t`) and
`(3 M + 1) ^ t < 2 ^ k' * M ^ t`. -/
def arithFrom (M : ℕ) : ℕ → ℕ → ℕ → Bool
  | 0, _, _ => true
  | f + 1, s, k =>
    Nat.blt (2 ^ nextK s k) (2 * 3 ^ (s + 1)) &&
      (Nat.blt ((3 * M + 1) ^ (s + 1)) (2 ^ nextK s k * M ^ (s + 1)) &&
        arithFrom M f (s + 1) (nextK s k))

/-- Soundness of `arithFrom`.  The proof does not care how the exponent was found: an
exponent that is at most `kOf t` only makes the inequality harder. -/
theorem arithFrom_sound {M : ℕ} :
    ∀ (f s k : ℕ), arithFrom M f s k = true →
      ∀ t : ℕ, s < t → t ≤ s + f → (3 * M + 1) ^ t < 2 ^ kOf t * M ^ t
  | 0, s, _, _, t, h1, h2 => by omega
  | f + 1, s, k, h, t, h1, h2 => by
    simp only [arithFrom, Bool.and_eq_true, Nat.blt_eq] at h
    obtain ⟨ha, hb, hc⟩ := h
    rcases Nat.eq_or_lt_of_le (Nat.succ_le_of_lt h1) with rfl | h3
    · exact lt_of_lt_of_le hb
        (Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by norm_num) (le_kOf_of_lt ha)))
    · exact arithFrom_sound f (s + 1) _ hc t h3 (by omega)

/-- `arithCheckFast M S`: the arithmetic check for every `0 < s < S`; the same statement as
`SmallCycles.arithCheck M S`, at a cost linear in `S`. -/
def arithCheckFast (M S : ℕ) : Bool := arithFrom M (S - 1) 0 0

/-- Soundness of `arithCheckFast`. -/
theorem arith_of_arithCheckFast {M S : ℕ} (h : arithCheckFast M S = true) :
    ∀ s : ℕ, 0 < s → s < S → (3 * M + 1) ^ s < 2 ^ kOf s * M ^ s :=
  fun s hs hsS => arithFrom_sound (S - 1) 0 0 h s hs (by omega)

/-- Kernel computation: the arithmetic check for `M = 2 ^ 20` passes for all `0 < s < 2966`
(`2965` comparisons of numbers of up to `64 000` bits; about `0.8` s). -/
theorem arithCheckFast_1048576 : arithCheckFast 1048576 2966 = true := by decide +kernel

end Verify

/-! ### Verification to `2 ^ 20`: at least `2966` odd steps -/

/-- **Every positive integer below `2 ^ 20 = 1048576` reaches `1`.**  Checked by the Lean
kernel, without `native_decide`.  (A toy instance of the numerical verifications of the
Collatz problem, which have passed `2 ^ 68`: Barina 2021.) -/
theorem reachesOne_below_1048576 : ∀ x : ℤ, 0 < x → x < 1048576 → ReachesOne x := by
  intro x h0 h1
  exact reachesOne_of_drops_below Verify.drops_below_1048576 x h0 (by exact_mod_cast h1)

/-- **A nontrivial positive cycle of the Terras map has no element below `2 ^ 20`.**
(Verification pushes cycles up: `cycle_elements_ge`.)  A lower bound on a hypothetical cycle,
not a statement that none exists. -/
theorem nontrivial_cycle_elements_ge_1048576 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : ∀ i : ℕ, 1048576 ≤ T^[i] n :=
  cycle_elements_ge reachesOne_below_1048576 hn hk h hnt

/-- For every `0 < s < 2966`, `3145729 ^ s < 2 ^ kOf s * 1048576 ^ s`: with all elements
`≥ 2 ^ 20`, fewer than `2966` odd steps cannot absorb the comma.  (Kernel computation.) -/
theorem arith_1048576 :
    ∀ s : ℕ, 0 < s → s < 2966 → (3 * 1048576 + 1) ^ s < 2 ^ kOf s * 1048576 ^ s :=
  Verify.arith_of_arithCheckFast Verify.arithCheckFast_1048576

/-- `kOf 2966 = 4701`: the cell `(4701, 2966)` is an intermediate fraction of `log₂ 3`,
`4701 / 2966 = (485 + 4 * 1054) / (306 + 4 * 665)`.  (Kernel computation.) -/
theorem kOf_2966 : kOf 2966 = 4701 := by
  rw [kOf_eq_log2 (by norm_num)]
  decide +kernel

/-- `2966` is the first `s` at which the arithmetic check fails for `M = 2 ^ 20`: the comma of
the cell `(4701, 2966)` is small enough to be absorbed.  So `2966` is all that verification to
`2 ^ 20` gives by this method. -/
theorem arith_1048576_fails_at_2966 :
    ¬ (3 * 1048576 + 1) ^ 2966 < 2 ^ kOf 2966 * 1048576 ^ 2966 := by
  rw [kOf_2966]
  decide +kernel

/-- **A nontrivial positive cycle of the Terras map has at least `2966` odd steps.**
Unconditional and kernel-checked: verification to `2 ^ 20` plus the cycle inequality.
A known result in toy size (Crandall 1978, Eliahou 1993, who prove far larger bounds).
It is a lower bound on a hypothetical cycle, not a statement that none exists. -/
theorem nontrivial_cycle_odds_ge_2966 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : 2966 ≤ odds k n :=
  odds_ge_of_verified (M := 1048576) (by norm_num) reachesOne_below_1048576
    (fun s hs hsS => by exact_mod_cast arith_1048576 s hs hsS) hn hk h hnt

/-- **A nontrivial positive cycle of the Terras map has period at least `4701`** (that is, at
least `4701` Terras steps, or `4701 + 2966 = 7667` steps of the original `3x + 1` map).
Again a lower bound on a hypothetical cycle, not a statement that none exists. -/
theorem nontrivial_cycle_period_ge_4701 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (h : T^[k] n = n) (hnt : n ≠ 1 ∧ n ≠ 2) : 4701 ≤ k := by
  have h1 := kOf_le_period hn hk h (nontrivial_cycle_odds_ge_2966 hn hk h hnt)
  rwa [kOf_2966] at h1

end Collatz
