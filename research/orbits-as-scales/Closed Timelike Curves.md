---
tags: [closed-timelike-curves, fixed-points, rational-cycles, 2-adic]
status: verified
created: 2026-12-05
---

# Closed Timelike Curves (M5)

**Question.** "Perhaps orbits are similar to closed timelike curves" (Aaronson and Watrous, *Closed Timelike Curves Make Quantum and Classical Computing Equivalent*, arXiv:0808.2669).

**Answer.** An orbit that ends at 1 is not closed. But the paper's consistency condition is exactly the Collatz cycle equation, and that gives three precise statements. (1) Every finite pattern of odd and even steps has one self-consistent starting value, a rational number. (2) A dropping class is one lap around such a curve: its members contract toward the class's fixed point by the class interval 3^s/2^k. (3) Close an orbit by hand, sending 1 back to n, and you have the loop the paper uses to prove its main theorem; the Collatz conjecture says that loop is always the only consistent history.

Script: `scripts/m05_closed_curves.py`. Numbers: `results/m05_closed_curves.json`.

![[results/m05_closed_curves.png]]

## What the paper says

In Deutsch's model a closed timelike curve is a register that is fed back into its own past. Nature must put the register in a state that the evolution maps to itself: a fixed point. For a deterministic evolution the fixed points are the uniform distributions over its cycles. Aaronson and Watrous show that a computer with such a register can solve exactly the problems solvable in polynomial space, classically or quantumly, because "find a fixed point of this circuit" is that hard.

## The dictionary — Analogy; the arithmetic is Known

| Closed timelike curve | Collatz |
|---|---|
| the register sent round the loop | a number x |
| the circuit applied on each lap | a parity word w with k steps, s odd: T_w(x) = (3^s·x + C(w))/2^k |
| causal consistency: the state is a fixed point | x = T_w(x), so x(w) = C(w)/(2^k − 3^s) |
| a fixed point always exists (Deutsch) | every word has exactly one, among the rationals (Lagarias 1990) |
| nature must find it; finding it is hard | it is an integer only for 0, 1, −1, −5, −17, as far as anyone knows |
| the loop in the PSPACE proof: step the machine, on halting go back to the start | the orbit of n with 1 sent back to n |
| fragility: a tiny change of the circuit moves the fixed points | change +1 to +d and different curves become integers |

## 1. A dropping class is one lap round a closed curve

For any word w and any n that follows it, one line of algebra gives

    T_w(n) − x(w) = (3^s / 2^k)·(n − x(w)).

So the class interval 3^s/2^k of [[Orbits as Melodies, Classes as Scales]] is the rate at which the class contracts toward its own fixed point. **Proved** (elementary), and checked in exact fractions on all 4,404 dropping words with s ≤ 12, three members each: 13,212 cases, no failure.

Three more things follow. The first two are checked on the same cases; the 3-adic half of the second is immediate from the identity.

- **n drops exactly when it lies above the fixed point.** The fixed point is the threshold of the class. (This is the threshold of `scripts/thirty_six/harmonic_cycles/q16_dropping_thresholds.py`, already in the repo.)
- **The fixed point is a saddle.** In ordinary distance a lap brings n closer by the factor 3^s/2^k. In 2-adic distance it throws n further away by the factor 2^k, and in 3-adic distance it brings it closer by 3^s. An integer cannot be captured: after one lap it no longer has the low bits that put it in the class.
- **No class comes near containing its own fixed point**, except the trivial one. The closest is the class of 39 (s = 5), whose fixed point is 19.3, half its smallest member. For the word "odd, even" the fixed point is 1, and 1 is in the class: that is the cycle 1 → 2 → 1.

**The cycle a class shadows.** Drop the last halving of a dropping word. The remaining word has a fixed point too, and the residue of the class is that fixed point read as a 2-adic integer and cut off (checked for all 2652 words of class 12, in `m02_temperaments.py`). For the class 2031 mod 4096 the fixed point is the integer −17: the class follows the −17 cycle for eleven steps and then leaves it. For the 2652 classes of stopping time 20 the fixed points are fractions with denominator 7153; no integer cycle is there to follow, but the class follows the rational one all the same. Every dropping orbit is a lap round a closed curve that, almost always, exists only as a fraction. See [[Cycles as Temperaments]].

## 2. Which curves are integers depends on the +1 — Known, verified

The rational cycles with denominator d are exactly the integer cycles of the map 3x + d (Lagarias 1990). So every fraction above is an honest cycle of a neighbouring map:

| cell | 2^k − 3^s | map | cycles found | of which in this cell |
|---|---|---|---|---|
| (5, 3) | 5 | 3x + 5 | 6 | 2 = both necklaces |
| (8, 5) | 13 | 3x + 13 | 10 | 7 = all seven necklaces |
| (11, 7) | −139 | 3x − 139 | 39 | 30 = all thirty necklaces |

Aaronson and Watrous point out (their Section 5) that two evolutions can be arbitrarily close and have completely different fixed points. Here the family 3x + d does the same thing in integers: the closed curves are the same fractions for every d, and d decides which of them are whole numbers. The comparison is an **Analogy**: integers d are not "arbitrarily close". It is also the −1 test in another form: nothing about the fixed-point structure distinguishes +1.

## 3. An orbit closed by hand

The paper's key construction (credited to Fortnow) runs a machine step by step and, when it halts, sends it back to its starting configuration. The only consistent history is the loop through every configuration. Do that here: f_n(x) = T(x), except f_n(1) = n.

- If n reaches 1, the orbit of n is a cycle of f_n, and the uniform distribution over it is a consistent state. A time-machine computer given f_n would return a uniformly random element of the orbit of n.
- Any nontrivial cycle of T is a cycle of f_n as well. A divergent orbit of n would leave f_n with no cycle through n at all.

So: **the Collatz conjecture holds if and only if every f_n has exactly one cycle.** That is a restatement, not progress. One thing it does bring out: Deutsch's theorem that a consistent state always exists is a theorem about finite systems. The integers are not finite, and a divergent orbit would be exactly a loop with no consistent history.

Starting from a random integer instead and averaging over time gives the paper's projection onto fixed points (their Theorem 4): each cycle weighted by the share of integers that fall into it. On the positive integers that is the cycle {1, 2} with weight 1, as far as anyone has checked. On the negative integers below 2²⁸ in absolute value the cycles of −1, −5 and −17 take 32.7%, 32.4% and 34.8% (`m04_comma_comb.py`).

## 4. Almost-closed curves inside real orbits — Verified

After k steps with s odd ones a large number has been multiplied by 3^s/2^k. It nearly returns to itself only if that is nearly 1, so only for the commas:

| loop length k | odd steps s | 3x+1 steps | misses closing by |
|---|---|---|---|
| 1 | 1 | 2 | 702 cents |
| 2 | 1 | 3 | 498 |
| 3 | 2 | 5 | 204 |
| 8 | 5 | 13 | 90.2 |
| 19 | 12 | 31 | 23.5 |
| 65 | 41 | 106 | 19.8 |
| **84** | **53** | **137** | **3.6** |
| 485 | 306 | 791 | 1.8 |

Each row is the best so far. **The tightest almost-closed loop shorter than 791 steps has 137 steps of the 3x+1 map**: 53 triplings and 84 halvings bring a number back to within 0.21% of itself. It is Mercator's comma.

How often it happens, in 300 orbits of random 1024-bit numbers, against the prediction from fair coin flips:

| loop length | 19 | 65 | 84 | 103 | 149 | 168 |
|---|---|---|---|---|---|---|
| windows returning within 30 cents, measured | 9.54% | 1.08% | 0.53% | 0.25% | 0.03% | 0.02% |
| predicted | 9.61% | 1.08% | 0.49% | 0.23% | 0.04% | 0.02% |

## The −1 test

Sections 1, 2 and 4 hold for every map 3x + d and every sign. Section 3 restates the conjecture. Nothing here bears on it.

## Prior art

Aaronson and Watrous, arXiv:0808.2669; Deutsch (1991). Rational cycles and the maps 3x + d: Lagarias, Acta Arith. 56 (1990). The 2-adic conjugacy of T with the shift, which is what makes "cut off the fixed point" work: Lagarias (1985), Bernstein (1994), Bernstein and Lagarias (1996). The comparison with closed timelike curves is, as far as I know, new, and it is a comparison only.

## Reproduce

```bash
.venv/bin/python research/orbits-as-scales/scripts/m05_closed_curves.py
```

## Related

[[Cycles as Temperaments]] · [[The Comma Comb]] · [[Looking for 137]] · [[00 Index]]
