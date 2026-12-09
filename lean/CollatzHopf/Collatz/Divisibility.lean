import Collatz.Cycle
import Collatz.Divergence

/-!
# The divisibility obstruction: cycles as a statement about parity words

A cycle of the Terras map is a parity word whose carry is a multiple of its gap.  This is the
Böhm–Sontacchi criterion (1978), and it is the exact form of what this repository calls the
*Divisibility Obstruction Conjecture* (`docs/plans/path-to-proof.md`).

For a parity word `v` with `k = v.length` steps and `s = ones v` odd steps, write
`gap v = 2 ^ k - 3 ^ s` and `cc v` for the carry.  The certificate theorem says that
`3 ^ s * n + cc v = 2 ^ k * n` holds exactly when `v` is the itinerary of `n` and `n` returns to
itself after `k` steps.  So:

* `word_cycle_iff_dvd` — a word with an odd step carries a positive cycle point iff its gap is
  positive and divides its carry;
* `DivisibilityObstruction` — no word has `cc v = n * gap v` with `n > 2`.  **Open.**
* `noCycle_iff_divisibilityObstruction` — that statement is *equivalent* to `NoCycle`.  So the
  obstruction is a restatement of the no-cycles problem, not a route around it;
* `no_nontrivial_cycle_period_le_12` — the obstruction checked by the kernel for every word of
  length at most 12 (8190 non-empty words), which reproduces the repository's enumeration by the
  repository's own method;
* `no_cycle_in_cell_8_5` — in particular the cell `(k, s) = (8, 5)` with gap `13` holds no cycle
  ("no 13-step cycle" in Collatz steps).

**The `−1` test.**  On the flat side (`2 ^ k < 3 ^ s`) the same divisibility *does* happen with
a quotient of absolute value above `2`: `flat_divisibility_succeeds` exhibits the cycles through
`−5` and `−17`.  So no argument that treats the gap and the carry only up to sign, or only
modulo a fixed number, can prove the obstruction.

Nothing here is new, and the small-period result is weaker than `no_small_cycle` in
`Collatz/Attack.lean` (period at least 4701).  It is here because it is the repository's own
method, now machine-checked, with its exact logical status.
-/

namespace Collatz

open PoSW

/-! ### The criterion -/

/-- **Böhm–Sontacchi criterion.**  A parity word with at least one odd step is the itinerary of
a positive cycle point exactly when its gap `2 ^ k - 3 ^ s` is positive and divides its carry.
(Known: Böhm and Sontacchi 1978.) -/
theorem word_cycle_iff_dvd (v : List Bool) (hv : 0 < ones v) :
    (∃ n : ℤ, 0 < n ∧ itin v.length n = v ∧ T^[v.length] n = n) ↔
      (3 : ℤ) ^ ones v < 2 ^ v.length ∧ ((2 : ℤ) ^ v.length - 3 ^ ones v) ∣ cc v := by
  have hcc : 0 < cc v := cc_pos_of_ones_pos hv
  constructor
  · rintro ⟨n, hn, hit, hT⟩
    have e : 3 ^ ones v * n + cc v = 2 ^ v.length * n := (certificate v n n).mpr ⟨hit, hT⟩
    have e' : cc v = (2 ^ v.length - 3 ^ ones v) * n := by linarith
    refine ⟨?_, Dvd.intro n e'.symm⟩
    by_contra hlt
    have hle : (2 : ℤ) ^ v.length - 3 ^ ones v ≤ 0 := by linarith [not_lt.mp hlt]
    have : (2 ^ v.length - 3 ^ ones v) * n ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hle hn.le
    linarith
  · rintro ⟨hsharp, n, hn⟩
    have hg : (0 : ℤ) < 2 ^ v.length - 3 ^ ones v := by linarith
    have hnpos : 0 < n := by
      by_contra hle
      have : (2 ^ v.length - 3 ^ ones v) * n ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos hg.le (not_lt.mp hle)
      linarith
    have e : 3 ^ ones v * n + cc v = 2 ^ v.length * n := by rw [hn]; ring
    exact ⟨n, hnpos, (certificate v n n).mp e⟩

/-! ### The obstruction, and its equivalence with the no-cycles problem -/

/-- **The divisibility obstruction** (this repository's conjecture, in exact form): no non-empty
parity word has a carry equal to `n` times its gap with `n > 2`.  The quotients `1` and `2`
are the trivial cycle and have to be allowed.  **Open**: by
`noCycle_iff_divisibilityObstruction` it is the no-cycles problem. -/
def DivisibilityObstruction : Prop :=
  ∀ (v : List Bool) (n : ℤ), v ≠ [] → 2 < n → cc v ≠ n * (2 ^ v.length - 3 ^ ones v)

/-- **The divisibility obstruction is equivalent to the absence of nontrivial cycles.**
A restatement, in both directions, by the certificate theorem. -/
theorem noCycle_iff_divisibilityObstruction : NoCycle ↔ DivisibilityObstruction := by
  constructor
  · intro hnc v n hv hn heq
    have e : 3 ^ ones v * n + cc v = 2 ^ v.length * n := by rw [heq]; ring
    obtain ⟨-, hT⟩ := (certificate v n n).mp e
    have hk : 0 < v.length := List.length_pos_iff.mpr hv
    rcases hnc n v.length (by omega) hk hT with h | h <;> omega
  · intro hd n k hn hk h
    by_contra hne
    have h2 : 2 < n := by omega
    have e : n * (2 ^ k - 3 ^ ones (itin k n)) = cc (itin k n) := cycle_equation h
    have hlen : (itin k n).length = k := length_itin k n
    have hv : itin k n ≠ [] := by
      intro h0
      rw [h0] at hlen
      simp at hlen
      omega
    refine hd (itin k n) n hv h2 ?_
    rw [hlen]
    exact e.symm

/-- With the obstruction and no divergent orbit, the Collatz conjecture follows. -/
theorem conjecture_iff_divisibilityObstruction_and_bounded :
    Conjecture ↔ DivisibilityObstruction ∧ Bounded := by
  rw [conjecture_iff_noCycle_and_bounded, noCycle_iff_divisibilityObstruction]

/-! ### The obstruction checked for every word of length at most 12 -/

/-- All parity words of length `k`. -/
def words : ℕ → List (List Bool)
  | 0 => [[]]
  | k + 1 => (words k).flatMap fun v => [false :: v, true :: v]

/-- Every parity word is in the list of words of its length. -/
theorem mem_words : ∀ v : List Bool, v ∈ words v.length
  | [] => by simp [words]
  | b :: v => by
    have ih := mem_words v
    simp only [List.length_cons, words, List.mem_flatMap]
    exact ⟨v, ih, by cases b <;> simp⟩

/-- `wordOK k v`: the word `v` carries no positive cycle point above `2`.  Either its gap is not
positive, or the gap does not divide the carry, or the quotient is at most `2`. -/
def wordOK (k : ℕ) (v : List Bool) : Bool :=
  decide ((2 : ℤ) ^ k - 3 ^ ones v ≤ 0) ||
    decide (cc v % (2 ^ k - 3 ^ ones v) ≠ 0) ||
    decide (cc v ≤ 2 * (2 ^ k - 3 ^ ones v))

/-- The obstruction for all words of length `k`, as a Boolean program. -/
def obstructionCheck (k : ℕ) : Bool := (words k).all (wordOK k)

/-- Soundness of the check: if it passes at length `k`, a positive cycle of period `k` is the
trivial one. -/
theorem cycle_trivial_of_check {k : ℕ} (hc : obstructionCheck k = true) {n : ℤ} (hn : 0 < n)
    (hk : 0 < k) (h : T^[k] n = n) : n = 1 ∨ n = 2 := by
  have hmem : itin k n ∈ words k := by
    have := mem_words (itin k n)
    rwa [length_itin] at this
  have hv : wordOK k (itin k n) = true := List.all_eq_true.mp hc _ hmem
  have hsharp : (3 : ℤ) ^ ones (itin k n) < 2 ^ k := pos_cycle_sharp hn hk h
  have e : n * (2 ^ k - 3 ^ ones (itin k n)) = cc (itin k n) := cycle_equation h
  have hg : (0 : ℤ) < 2 ^ k - 3 ^ ones (itin k n) := by linarith
  simp only [wordOK, Bool.or_eq_true, decide_eq_true_eq] at hv
  rcases hv with (hv | hv) | hv
  · exact absurd hv (not_le.mpr hg)
  · exact absurd (by rw [← e]; exact Int.mul_emod_left n _) hv
  · have hle : n * (2 ^ k - 3 ^ ones (itin k n)) ≤ 2 * (2 ^ k - 3 ^ ones (itin k n)) := by
      rw [e]; exact hv
    have hn2 : n ≤ 2 := le_of_mul_le_mul_right hle hg
    omega

/-- Kernel computation: the obstruction holds for all `8190` non-empty words of length at most
`12` (and, trivially, for the empty word). -/
theorem obstructionCheck_le_12 : ∀ k : ℕ, k ≤ 12 → obstructionCheck k = true := by
  decide +kernel

/-- **No nontrivial positive cycle has period at most 12**, by the divisibility criterion alone:
for every parity word of length at most 12, the gap divides the carry only with quotient `1` or
`2`.  (Machine-checked version of the enumeration in `docs/plans/path-to-proof.md`; far weaker
than `no_small_cycle`, which gives period at least 4701.) -/
theorem no_nontrivial_cycle_period_le_12 {n : ℤ} {k : ℕ} (hn : 0 < n) (hk : 0 < k)
    (hk12 : k ≤ 12) (h : T^[k] n = n) : n = 1 ∨ n = 2 :=
  cycle_trivial_of_check (obstructionCheck_le_12 k hk12) hn hk h

/-- **The cell `(8, 5)` holds no cycle.**  Its gap is `2 ^ 8 - 3 ^ 5 = 13`, the first sharp gap
above `1` at a convergent of `log₂ 3` (in music: `256/243`, the Pythagorean limma), and `13`
divides the carry of none of its `56` words.  (In Collatz steps this is "no 13-step cycle".) -/
theorem no_cycle_in_cell_8_5 {n : ℤ} (hn : 0 < n) (h : T^[8] n = n) : odds 8 n ≠ 5 := by
  intro hs
  rcases no_nontrivial_cycle_period_le_12 hn (by norm_num) (by norm_num) h with h1 | h1
  · subst h1
    revert hs
    decide
  · subst h1
    revert hs
    decide

/-! ### The `−1` test -/

/-- **On the flat side the divisibility succeeds.**  The cycles through `−5` and `−17` are
words whose carry is a multiple of the gap with a quotient of absolute value above `2`
(gaps `8 − 9 = −1` and `2048 − 2187 = −139`).  Whatever proves the obstruction for positive
quotients must fail here, so it must use the sign. -/
theorem flat_divisibility_succeeds :
    cc (itin 3 (-5)) = (-5) * (2 ^ 3 - 3 ^ ones (itin 3 (-5))) ∧
      cc (itin 11 (-17)) = (-17) * (2 ^ 11 - 3 ^ ones (itin 11 (-17))) :=
  ⟨by decide +kernel, by decide +kernel⟩

end Collatz
