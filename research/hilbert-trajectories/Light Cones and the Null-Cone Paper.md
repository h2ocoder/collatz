---
tags: [locality, causal-cone, null-cone, analogy, schwarzschild]
status: analogy-with-exact-parts
created: 2026-11-30
---

# Light Cones and the Null-Cone Paper (H4)

**Question.** Is arXiv:2611.34924 relevant, and what does it say about locality here?

**Answer.** The paper is V. Chandrasekaran, *An algebraic quantization of gravity from the null cone* (hep-th, 25 November 2026, 83 pages). It is a quantum-gravity paper. It contains nothing about Collatz, space-filling curves, p-adic numbers or integer maps, and "Hilbert" in it always means Hilbert space. **Its relevance is by analogy only**, and the analogy is with the Schwarzschild dictionary already built on the SCRUM-65 branch (`research/information-schwarzschild-radius/`). That dictionary has the null ray and the causal cone. The paper's language adds three things the dictionary did not have words for: the *diamond*, the *corner frame*, and the *relative boost*. Each has an exact Collatz counterpart, given below, and each lines up with a result found tonight.

The paper was read in full (HTML and PDF) after arxiv.org was added to the environment's allowed hosts. I did not check any of its derivations.

Script: `scripts/h04_bit_spacetime.py`. Numbers: `results/h04_bit_spacetime.json`.

## 1. One flipped bit in bit-spacetime — Verified; the bottom edge is Known

Write n in binary, one row per Terras step. Flip bit i and watch which bits of the iterates change.

![[results/h04_light_cone.png]]

For j ≤ i the two orbits differ by exactly ±3^(o_j) 2^(i−j), where o_j counts odd steps so far. So the disturbance is a wave packet with two edges:

| edge | where | speed | in the Schwarzschild dictionary |
|---|---|---|---|
| bottom (2-adic valuation) | bit i − j, exactly | 1 bit per step, no exceptions | c, the head speed |
| top (size) | bit i − j + o_j log₂3 | 0.2075 bits per step on average | g, the drift |
| width | o_j log₂3 | grows 0.7925 bits per step | m, the memory written |

Checked on 20,000 random 44-bit integers for i = 12, 24, 36: no violation of the bottom edge; the parities agree for every j < i and differ at j = i in every sample; the width grows by 0.774, 0.796, 0.795 bits per step against the predicted 0.7925.

The bottom edge is the causal cone of `Information Radius.md` §1 (T^t(n) mod 2^m depends only on n mod 2^(m+t), and sharply). **New here** is the picture of the whole packet: the two edges are the two speeds c and g of the dictionary, and the ledger c = g + m is the statement that the packet widens.

After the packet reaches bit 0 the two parity sequences part. The share of differing bits then rises toward ½ but stays below it (0.40, 0.45, 0.49 in the three panels). My draft blamed pairs that merge again. The review measured it: merged pairs are under 0.3% of these samples. The shortfall comes from pairs that have not merged but have tripled equally often (d = 0 in the language of [[Coalescence and the Pair Chain]], about 15% of pairs), which differ only by a small offset and so agree in most bits.

## 2. A dropping round is a causal diamond — Proved here (elementary)

For a residue r mod 2^e with s odd steps,

    T^e(r + 2^e m) = T^e(r) + 3^s m          (checked with 200-bit m, 2000 cases)

In bit-spacetime the low e bits over e steps form a triangle, positions plus time below e. Everything inside it is fixed by r. Everything outside it, the number m, is carried along rigidly: the triangle acts on m through the affine map m → 3^s m + T^e(r) and through nothing else. That affine map is a 2-adic isometry, a rotation by the unit 3^s and a translation. It is also exactly the state of the Collatz transducer in [[How Far From a Hilbert Curve]].

## 3. The paper's structures and their Collatz counterparts

Everything in the left column is the paper's. The middle column holds statements about Collatz, exact unless marked as measured. The pairing of the two is **Analogy**.

| in the paper | exact Collatz statement | where |
|---|---|---|
| A causal diamond: the region between two null cones, meeting at a corner S | The triangle of §2. Its base is the low e bits of n, its tip the parity read at step e − 1 | §2 |
| Edge modes at the corner: an embedding and a local Lorentz frame | The affine frame (3^s, T^e(r)) handed to the unread bits | §2, H3 |
| Diamonds glue along corners with transition functions obeying L_ij L_jk = L_ik | Words compose as matrices, M_(w w′) = M_(w′) M_w | [[Magnitude and Direction]] |
| A boost common to both sides of a corner is pure gauge; the relative boost is physical and conjugate to the area (my paraphrase) | For two orbits only the relative exponent d in y = 3^d x + c matters; they merge iff (d, c) returns to (0, 0) | H5 |
| A boost stretches one null direction and squeezes the other | A word stretches the 2-adic direction by 2^e and squeezes the 3-adic by 3^(−s) and the real by 2^(−β) | H6, H7 |
| The clock u* = (area radius) × ∫ e^Ξ, with Ξ ≥ 0 and non-decreasing: shear only ever delays | Halvings to reach 1: E = log₂n + O·log₂3 + ρ with ρ ≥ 0. Odd steps only ever add | Known |
| A diamond with a bounded clock has a finite-dimensional Hilbert space and a discrete area spectrum | Finitely many words drop within e steps, and the multipliers 3^s/2^e are discrete | trivial |
| Entropy = area term + a logarithmic correction | Measured, not exact: log₂S(j) ≈ 0.94996 j − p·log₂j + O(1) for the number of undecided words, with p = 1.496 from depths 5000–20,000 and 3/2 expected | [[The Escape-Time Fractal]] |
| The JT-gravity warm-up (§2 of the paper) | The 2D dilaton black hole was already the best-fitting toy in `Toy Physics Systems.md` | SCRUM-65 |

Two remarks on the table.

- **The −3/2.** The correction comes from ballot counting: paths that must stay on one side of a line. Counting Dyck paths gives the same exponent, and as far as I recall the −3/2 logarithmic correction to black-hole entropy in loop quantum gravity (Kaul and Majumdar) arises from counting of the same type. I did not verify that tonight. The paper's own coefficient is a different number (it recovers Sen's one-loop value). *Analogy, flagged.*
- **Locality.** In the paper an observable is located relationally: at a fixed affine distance along a ray launched from the corner frame. That matches the two findings of tonight better than any coordinate does. A dropping round is local to its diamond and talks to the rest of the number only through a frame (§2), and two orbits are "at the same place" when their relative frame is the identity (H5).

## 4. Where the analogy breaks

1. The paper is quantum: operators, states, a type I factor. Collatz is classical. `Hilbert Space and the Quantum Analogy.md` (SCRUM-30) already closed the door on phases, entanglement and non-commuting observables. Nothing here reopens it.
2. The Collatz light cone is one-sided. Carries travel upward without limit in a single step. Only the downward edge is a true speed limit.
3. The "area" here is a depth, so entropy is proportional to length, the 2D behaviour the dictionary already noted. There is no area law.
4. The paper's clock is an operator with a spectrum. The Collatz clock is a number.
5. The paper offers no theorem that transfers. It offers vocabulary.

## The −1 test

The cone, the diamond and the frame are 2-adic and hold for every integer. Nothing in this note uses positivity.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h04_bit_spacetime.py
```

## Related

[[Coalescence and the Pair Chain]] · [[Magnitude and Direction]] · [[The Halton Square and the 3-adic Law]] · [[00 Index]]
