---
tags: [hilbert, automata, tree-automorphism, sections, portrait]
status: verified
created: 2026-11-30
---

# How Far From a Hilbert Curve? (H3)

**Question.** Is there a Hilbert-curve-like object under the Collatz trajectories?

**Answer.** Yes, in a precise sense, and it can be measured how far it is from being a Hilbert curve. A Hilbert curve is a prefix-preserving bijection of digit strings computed by a machine with 4 states. Collatz has two such objects. The dropping classes form a prefix code whose tree needs about 0.32 d² states at depth d. The parity-vector map Q, which carries the +1, needs 4^(d−1). So Collatz is in the same family as the Hilbert curve and strictly above it, and it splits into a mild part (the fractal) and a wild part (the conjugacy).

Script: `scripts/h03_tree_automorphism.py`, `scripts/h03b_portrait_balance.py`. Numbers: `results/h03_tree_automorphism.json`, `results/h03b_portrait_balance.json`.

## The common language

A map on infinite digit strings that never changes a digit on the strength of later digits is an automorphism of the digit tree. Below each node v it induces a map on the subtree, its **section** at v. A map is finite-state exactly when it has finitely many distinct sections.

- **Hilbert curve.** Index digits (base 4) → quadrant path. Its sections are the four orientations.
- **Parity-vector map Q.** Low bits of n → parities of n, T(n), T²(n), … It is a bijection of ℤ/2^k for every k (Terras 1976, Everett 1977) and an isometry of ℤ₂ (Lagarias 1985). Its inverse has Bernstein's closed form (1994), checked here against the table mod 2¹⁶.

The inverse of Q is also the address map of an iterated function system on ℤ₂, exactly as a Hilbert curve is the address map of four similarities of the square:

    Φ(p₀p₁p₂…) = lim g_{p₀} ∘ g_{p₁} ∘ … ,   g₀(y) = 2y,  g₁(y) = (2y − 1)/3

Both maps contract the 2-adic metric by ½, and 3 is a 2-adic unit so g₁ is defined everywhere. **Known** (this is the Bernstein–Lagarias conjugacy written as an IFS).

## Sections of Q — Proved here, Verified

For a node v of level k (a residue mod 2^k) with s odd steps among its first k,

    T^k(v + 2^k m) = T^k(v) + 3^s m

so the section of Q at v is Q composed with the affine map m → 3^s m + T^k(v). Truncated to depth d it is determined by, and determines, the pair (3^s mod 2^d, T^k(v) mod 2^d), because Q is a bijection mod 2^d. Brute force at level 8, depth 4: 57 distinct section tables, 57 distinct pairs, and the two classifications coincide.

Distinct sections at depth d:

| depth d | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|
| Hilbert curve | 4 | 4 | 4 | | | | |
| x → 3x (carry 0, 1, 2) | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| Q, all nodes of level 24 | 2 | 8 | 16 | 64 | 256 | 1024 | |
| Q, 4·10⁷ random nodes of level 48 | 2 | 8 | 16 | 64 | 256 | 1024 | 4014 of 4096 |

For d ≥ 3 the count is 2^(2d−2): every affine map m → 3^s m + b mod 2^d occurs. **The state of the Collatz machine is an element of an affine group**, the multiplier 3^s and the carry b = T^k(v). Level 48 is too shallow to show all 16,384 at d = 8, which needs s to range over 64 residues.

This agrees with the Myhill–Nerode growth already in `docs/Explorations/Nested Dropping Sets.md` and gives it a closed form.

## The scale, in one table

| object | distinct pieces at depth d | status |
|---|---|---|
| adding machine x → x+1 | 2 | Known |
| x → 3x | 3 | Verified |
| Hilbert curve | 4 | Verified |
| Terras step T as a transducer | 5 | Verified earlier (SCRUM-28, Experiment E) |
| the dropping (escape-time) tree | ≈ 0.3155 d² | Proved in [[The Escape-Time Fractal]] |
| the conjugacy Q | 2^(2d−2) | Proved here, Verified to d = 6 |
| a generic tree automorphism | 2^(2^d − 1) | Known |

The dropping tree depends only on log₂3 and is sign-blind. The conjugacy is where the +1 lives.

## The portrait of Q — Verified

The portrait of a tree automorphism records which nodes swap their two children. For Q the node v of level k swaps iff T^k(v) is odd.

![[results/h03_portraits.png]]

- **No visible structure.** At level 22 the correlations between the swap bits of a parent and each child, and of the two children, are −0.00045, +0.00043 and +0.00032. One standard error is 0.00049.
- **A bias, and the negative cycles behind it.** Let E_k = #{0 ≤ v < 2^k : T^k(v) even} − #{0 ≤ v < 2^k : T^k(v) odd}. Then **E_k > 0 for every k from 1 to 34** (E₂₄ = 8054, E₂₈ = 28,682, E₃₂ = 77,334, E₃₄ = 99,598), where a fair coin would change sign. Three first guesses failed (orbits absorbed in the 1–2 cycle, a least-residue effect, one dominant value of s). The fourth works. The two lifts v and v − 2^k of a residue have opposite k-th parity, so E_k also equals the *odd* excess of T^k(v) over −2^k ≤ v < 0. Negative integers fall into the cycles through −1, −5 and −17, and those cycles hold more odd values than even ones (1 of 1, 2 of 3, 7 of 11). Splitting the negative-side count (`scripts/h03c_portrait_negative_cycles.py`):

| k | E_k | odd excess of negatives already in a cycle | of which at −1 | negatives not yet in a cycle | one fair-coin σ |
|---|---|---|---|---|---|
| 16 | 362 | 969 | 235 | −607 | 128 |
| 20 | 1042 | 3173 | 733 | −2131 | 512 |
| 24 | 8054 | 10,298 | 2311 | −2244 | 2048 |
| 28 | 28,682 | 32,826 | 7338 | −4144 | 8192 |

  The cycle term alone exceeds E_k at every level, and the integers not yet absorbed pull the other way. About 32·(4/3)^k negative integers above −2^k are in a cycle by step k (the ratio runs 24.4, 28.1, 30.4, 31.1, 31.6 for k = 16 … 28). **Verified** to k = 28. So the non-negative integers carry the imprint of the negative cycles in the statistics of their own parity vectors. *Prediction, untested:* the cycle term grows like (4/3)^k and fair-coin noise like 2^(k/2), so the sign of E_k should stop being reliable somewhere past k ≈ 50.

## The Collatz-scrambled curve — Verified, negative

Visit the cells of the 2-adic layout in parity order. Because Q preserves prefixes the path finishes each square before leaving it, like a Hilbert or Z-order curve, but in a scrambled order.

![[results/h03_scrambled_curve.png]]

| path through 1024 × 1024 cells | mean jump (cells) | steps of length 1 |
|---|---|---|
| Hilbert | 1.0000 | 100% |
| Collatz, parity order → 2-adic cell | 1.6524 | 64.48% |
| Collatz, 2-adic order → parity cell | 1.6514 | 64.54% |
| random tree automorphism (20 draws) | 1.6550 ± 0.0008 | 64.53% ± 0.03% |

**The Collatz curve is as discontinuous as a random prefix-preserving scramble.** It is shorter by 0.2%, a few standard deviations and of no practical size. There is no hidden geometric continuity. *Dead end* as a space-filling curve in the continuous sense.

## The −1 test

Q and its sections are 2-adic objects, defined for every integer of either sign. Nothing here separates positive from negative.

## Reproduce

```bash
.venv/bin/python research/hilbert-trajectories/scripts/h03_tree_automorphism.py
.venv/bin/python research/hilbert-trajectories/scripts/h03b_portrait_balance.py 34   # about 4 minutes
```

## Prior art

Terras 1976; Everett 1977; Lagarias 1985; Bernstein 1994; Bernstein and Lagarias 1996 (the conjugacy map); Monks and Yazinski 2004 (its symmetries); Nekrashevych 2005, *Self-similar groups* (sections, portraits, automata). I have not found the section count 2^(2d−2) stated, but it follows in two lines from the affine form and may well be folklore.

## Related

[[The Hilbert Layouts]] · [[The Escape-Time Fractal]] · [[Magnitude and Direction]] · [[00 Index]]
