import Collatz.Stopping
import Collatz.Divergence

/-!
# The coefficient stopping time conjecture rules out cycles

`noCycle_of_cst` — `CST → NoCycle`.  If, for every `n > 1`, an integer drop has occurred by the
time the parity word has dropped, then there is no positive cycle other than `1 → 2 → 1`.

Proof.  On a positive cycle of period `k` the word has dropped after `k` steps
(`pos_cycle_sharp`: the cell is sharp).  `CST` then gives a smaller element of the same cycle.
Repeating, the cycle contains `1` or `2`, so it is the trivial cycle.

This is classical: the conjecture is due to Terras (1976) and Garner (1981), and Lagarias's 1985
survey notes that it implies there are no nontrivial cycles.  So `CST` is *sufficient* to settle
the cycle problem.  It is not known to be necessary: `NoCycle` is not known to imply `CST`.
`CST` is open.
-/

namespace Collatz

open PoSW

/-- **`CST` implies there is no nontrivial positive cycle.** -/
theorem noCycle_of_cst (hc : CST) : NoCycle := by
  have key : ∀ (b : ℕ) (n : ℤ) (k : ℕ), 0 < n → n ≤ b → 0 < k → T^[k] n = n →
      n = 1 ∨ n = 2 := by
    intro b
    induction b with
    | zero => intro n k h0 hb; omega
    | succ b ih =>
      intro n k h0 hb hk h
      by_contra hnt
      push Not at hnt
      have h2 : 1 < n := by omega
      have hsharp := pos_cycle_sharp h0 hk h
      obtain ⟨j, _, hj⟩ := hc n h2 k hsharp
      have hpos := iterate_pos h0 j
      have hper : T^[k] (T^[j] n) = T^[j] n := by
        rw [← Function.iterate_add_apply, add_comm, Function.iterate_add_apply, h]
      have h1 := ih (T^[j] n) k hpos (by omega) hk hper
      have hback : n = T^[k * j - j] (T^[j] n) := by
        have hm := iterate_mul_of_fixed h j
        have hle : j ≤ k * j := Nat.le_mul_of_pos_left j hk
        rw [← Function.iterate_add_apply, Nat.sub_add_cancel hle, hm]
      rcases h1 with e | e
      · rw [e] at hback
        rcases iterate_one (k * j - j) with e1 | e1 <;> omega
      · rw [e] at hback
        rcases iterate_two (k * j - j) with e1 | e1 <;> omega
  intro n k hn hk h
  exact key n.toNat n k hn (by omega) hk h

/-- The converse direction that *is* available: on a nontrivial positive cycle, `CST` fails at
every element.  (So a counterexample to `NoCycle` is a counterexample to `CST`.) -/
theorem not_cst_of_cycle {n : ℤ} {k : ℕ} (hn : 2 < n) (hk : 0 < k) (h : T^[k] n = n) :
    ¬ CST := by
  intro hc
  have := noCycle_of_cst hc n k (by omega) hk h
  omega

end Collatz
