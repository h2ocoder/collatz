import Mathlib

/-!
# Collatz dropping data

`step` is the Collatz map, `dropAux` iterates it with fuel until the value
falls below the start. `droppingDest n fuel` is the dropping destination when
the fuel suffices. These are computable so that concrete orbits can be checked
by `decide`.
-/

namespace CollatzHopf

/-- One Collatz step. -/
def step (n : ℕ) : ℕ := if n % 2 = 0 then n / 2 else 3 * n + 1

/-- Iterate `step` starting from `x` until a value `< n` appears, with fuel. -/
def dropAux (n : ℕ) : ℕ → ℕ → Option ℕ
  | 0, _ => none
  | fuel + 1, x => if x < n then some x else dropAux n fuel (step x)

/-- Dropping destination of `n`: first orbit value below `n` (given enough fuel). -/
def droppingDest (n fuel : ℕ) : Option ℕ := dropAux n fuel (step n)

/-- `3 ↦ 10 ↦ 5 ↦ 16 ↦ 8 ↦ 4 ↦ 2`: the dropping destination of 3 is 2. -/
theorem droppingDest_three : droppingDest 3 10 = some 2 := by decide

/-- `27` drops to `23` after 96 Collatz steps. -/
theorem droppingDest_27 : droppingDest 27 120 = some 23 := by decide

end CollatzHopf
