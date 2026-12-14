---
tags: [research, openai-math, lean, cycles, steiner]
status: verified
created: 2026-12-12
---

# Steiner's theorem in Lean

Part of [[00 Index|OpenAI's maths results against this repo]].

**What this is.** The table of "what is missing" in [[Lean Attack on Collatz]] listed Steiner's theorem as known but not formalized. It is now machine-checked from one named hypothesis. This did not need anything from OpenAI's release; it was on our own list, and doing it gave the right yardstick for the abc paper.

**Label.** Known (Steiner 1977). The formalization is new to this repo. We have not searched for an earlier formalization elsewhere.

## The statement

A **circuit** is a cycle that rises once and falls once: a odd steps in a row, then b even steps in a row, and back to the start. On a guitar: a riff that walks up the neck in fifths and then drops straight back by octaves to the fret it started on. The trivial cycle 1 → 2 → 1 is the circuit with a = b = 1.

> **Theorem** (`steiner_of_rhin`). Assume Rhin's bound. If n > 0 starts a circuit, then n = 1.

`circuit_unique_of_rhin` adds that then a = 1 and b = 1.

File: `lean/CollatzHopf/Collatz/Circuits.lean`. Definition `IsCircuit n a b`; `isCircuit_one` shows the definition is not empty.

## What is assumed and what is not

| Ingredient | Status |
|---|---|
| `RhinBound`: \|u₀ + u₁·log 2 + u₂·log 3\| ≥ H^(−13.3) for integers with H = max(\|u₁\|, \|u₂\|) ≥ 2 | **Assumed.** A refereed theorem (Rhin 1987). Results of this kind, on how close a sum of logarithms can come to zero ("Baker's theory"), are not in Mathlib, so it enters as a hypothesis, exactly as in `Collatz/Rhin.lean`. The statement was transcribed from the way later papers quote it, not from Rhin's paper. |
| Steiner's equation n·(2^(a+b) − 3^a) = 3^a − 2^a (`IsCircuit.equation`) | Proved here, unconditional |
| 2^a divides n + 1 (`two_pow_dvd_succ_of_odd_run`), so 2^a ≤ n + 1 (`IsCircuit.two_pow_le`) | Proved here, unconditional |
| A nontrivial cycle has at least 2966 odd steps (`IsCircuit.odd_steps_ge`) | Proved earlier in this library by kernel computation, unconditional |

`IsCircuit n a b` describes the cycle read from the bottom of its rise. That every cycle with one rise and one fall has such a starting point (rotate it) is immediate on paper; the Lean file does not prove it.

## The proof in five lines

1. Each odd step multiplies n + 1 by 3/2. So a odd steps in a row need 2^a to divide n + 1, and n ≥ 2^a − 1.
2. Going round the circuit gives Steiner's equation. Put the two together: (2^a − 1) · (2^(a+b) − 3^a) ≤ 3^a − 2^a < 3^a. The comma 2^(a+b) − 3^a has to be tiny: smaller than 3^a / (2^a − 1).
3. Rhin's bound says the comma is not tiny: at least 3^a / k^13.3, where k = a + b is the length.
4. A circuit has b ≤ a, so k ≤ 2a. Together: 2^a − 1 < (2a)^14.
5. That fails for every a from 109 on (the Lean proof uses the round number 200). And a nontrivial cycle has a ≥ 2966.

The gap between 109 and 2966 is the comfort margin. Steiner had no computer verification to lean on and closed the small cases by continued fractions.

## The three barrier tests

- **Mirror (3x − 1).** On the negative integers −5 → −7 → −10 → −5 is a circuit with two odd steps and one even step, and it satisfies the same equation (`mirror_circuit`). So the equation alone proves nothing. The proof uses the sign in two places: a positive cycle has 3^a < 2^(a+b) (`pos_cycle_sharp`), and the 2966 bound is for positive cycles. Passes.
- **Cousin (5x + 1).** 13 → 33 → 83 → 208 → 104 → 52 → 26 → 13 is a circuit of 5x + 1. The proof uses the number 3 through Rhin's bound, which is about log 3, and through the verification. Passes.
- **No finite stage.** The theorem covers every length; lengths above 200 odd steps are the ones Rhin's bound handles. Passes.

Passing the three tests is necessary, not sufficient. This is a theorem about cycles of one very special shape.

## The same argument with abc in place of Rhin

`circuit_bound_of_abc`: if c ≤ K · rad(abc)² for all coprime a + b = c, then a circuit with a odd steps has 4^a < 144 · K · 3^a.

`steiner_of_abc`: so if K is at most about 10^368 (precisely, 144 · K · 3^2966 ≤ 4^2966), there is no nontrivial circuit.

This is the yardstick used in [[The abc Paper]]: OpenAI's constant is larger than 10^368 by a tower of exponentials.

## What it does not reach

Cycles with two or more rising stretches. Simons (2005) did two, Simons and de Weger (2005) up to 68, Hercher (2023) up to 91. As secondary sources describe them, Simons and de Weger combine the same bound of Rhin with large computations, and Hercher extends the computational part. We did not read those papers in this session. In the one-rise case the start is pinned so high (n ≥ 2^a − 1) that Rhin's bound settles every length from 200 odd steps on; below that the proof uses this library's verification that a nontrivial cycle has at least 2966 odd steps.

To formalize two rises one would need, in Lean: the 2-rise analogue of Steiner's equation (easy), a lower bound for the smallest element in terms of both run lengths (easy), and then, as we understand the method, a computation over the convergents of log₂ 3 (its best rational approximations) up to an explicit bound (new work; `Collatz/Staircase.lean` has the staircase but not the convergents).

## Sources

- R. P. Steiner, *A theorem on the Syracuse problem*, Proc. 7th Manitoba Conf. Numerical Math. (1977), 553–559.
- J. Simons, B. de Weger, *Theoretical and computational bounds for m-cycles of the 3n+1 problem*, Acta Arith. 117 (2005).
- C. Hercher, *There are no Collatz m-cycles with m ≤ 91*, J. Integer Seq. 26 (2023).
- G. Rhin, *Approximants de Padé et mesures effectives d'irrationalité*, 1987.
