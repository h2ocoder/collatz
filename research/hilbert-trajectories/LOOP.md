---
tags: [loop, agenda, hilbert, locality, collatz]
status: complete
created: 2026-11-30
---

# Exploration Loop — Hilbert Curves, Locality and Space-Filling Structure

Overnight self-paced loop (2026-11-30). Same rules as the SCRUM-28 loop: take the next unchecked item, do it end-to-end (script → result → note), tick it here, append a dated line to the **Progress log**, commit. Every claim carries a label:

**Known** (in the literature, cited) · **Proved here** (short argument given in full; possibly folklore) · **Verified** (computed, with the bound stated) · **Conjecture** · **Analogy** · **Dead end**.

Two standing checks on every claim, from the site's *How to read this site*:
1. **The −1 test.** Anything that never uses positivity of n also holds for −1, −5, −17, so it cannot bear on the conjecture. Each note says whether its content is sign-blind.
2. **No overclaim.** A picture is not a theorem; a reframing of known mathematics is labelled as such.

Environment: `.venv/bin/python` (Python 3.13, numpy, numba, scipy, matplotlib), 4 cores, no GPU. Scripts in `scripts/`, results (json/png) in `results/`, interactive pages in `web/`, notes in this folder, linked from [[00 Index]].

## The questions asked

1. Map Collatz trajectories onto a Hilbert curve.
2. Is there some other Hilbert-curve-like object underlying the trajectories? Hunch: the dropping classes are fractal; parity vectors, or vectors mod p, might give a space-filling structure in which trajectories play the role of space.
3. What could *locality* mean here? Something like magnitude and direction: dropping orbits as a shared direction or a rotation matrix, the bit length of n as the magnitude.
4. Is arXiv:2611.34924 relevant?

## Agenda

### Tier 1 — the picture
- [x] **H1. Three layouts on a Hilbert curve.** Natural order, 2-adic order (bit-reversed), parity order (position = parity vector). Colour by dropping time. Measure how local each layout makes the dropping class (variance explained by dyadic blocks, with a shuffled null).
- [x] **H2. The escape-time fractal.** In parity coordinates the dropping time is an escape time and the never-dropping set is a Cantor set. Exact survivor counts by DP; box dimension against H(log₃2); phase dependence of the prefactor; multiplier sweep (3, 5, 7 and 3x−1).
- [x] **H3. How far from a Hilbert curve?** The Hilbert curve is a 4-state transducer. Count the states the Collatz objects need: subtrees of the escape-time fractal, sections of the conjugacy map Q; portrait of Q as a tree automorphism.

### Tier 2 — locality
- [x] **H4. Light cones and causal diamonds in bit-spacetime** (the null-cone paper read as an analogy). Exact propagation speed of a flipped bit; each dropping round as a diamond whose only output is an affine frame change (3^s, b).
- [x] **H5. Coalescence: the pair chain (d, c).** When do n and n+δ merge at a time that does not depend on the size of n? Exact densities over residues mod 2^j; the relative displacement of two orbits as an affine map; three metrics compared (archimedean, 2-adic, tree).
- [x] **H6. Magnitude × direction.** Dropping orbit ≈ n × (profile of the parity word). The affine matrix of a word, words as points of the upper half-plane, the clock identity E = log₂n + O·log₂3 + ρ.

### Tier 3 — space filling in the other prime
- [x] **H7. The Halton square.** Integers as Halton points in Z₂ × Z₃; the Collatz map as a baker-type map; the 3-adic stationary (Syracuse) measure: Rényi dimensions, L² growth, the singular point; 5x+1 and 7x+1 for contrast.
- [x] **H8. De Bruijn–Collatz cycles.** Rational cycles whose orbit visits every residue class mod 2^k exactly once: trajectories that are literally space-filling.

### Tier 4 — sequences and curves
- [x] **H9. Toeplitz structure.** The dropping-time sequence is limit-periodic; paperfolding as the toy model; turtle curves; which integers lie in the never-dropping set.

### Tier 5 — deliverables
- [x] **H10. Interactive pages** in `web/` (and published as private artifacts).
- [x] **H11. Skeptic pass**: independent review of every claim, the −1 audit, prior art.
- [x] **H12. Summary, index, morning report.**

## Progress log
<!-- newest first -->
- **2026-11-30 (H11, review)** — Independent skeptic pass: own code for every major claim. Reproduced exactly: pair chain and densities, section and subtree counts, De Bruijn cycles, escape-time numbers, 3-adic tables. Corrected: −1 is not the only singular point of the 3-adic density (every −2^(−k) is); "no layout makes a step short" is false (tree-order layout: 0.26 of the side, 34% unit steps); σ column of the portrait table was half size; rational-slope subtree counts off by one; "late meeting" statistic counted orbits parked at 1; decoupling shortfall is from d = 0 pairs, not re-merging; three labels downgraded to Conjecture or conditional; surjectivity half of the section count supplied; Elia and Tucker 2015 found as prior art on merging neighbours. New scripts: `h01b`, `h05d`, `h07b`. Scripts `h02`, `h03c`, `h05` fixed and rerun.
- **2026-11-30 (H5c)** — The chain's prediction on real integers: share of n whose total stopping time differs from that of n+1 is 0.393, 0.329, 0.256, 0.192, 0.156, 0.103 at 64, 128, 256, 512, 1024, 2048 bits; the chain at 4.82 × bits steps gives 0.379, 0.315, 0.252, 0.196, 0.148, 0.109. Label: Verified.
- **2026-11-30 (library)** — `collatz/hilbert.py` (Hilbert curve, three layouts, parity-vector map and inverse, coefficient stopping time, pair chain, `classify_range` DataFrame) and `tests/test_hilbert.py` (22 tests; whole suite 337 passing). numba declared as the optional `research` extra.
- **2026-11-30 (H5b, long)** — Pair chain to 100,000 steps (32,000 walks): unmerged share 0.079, 0.057, 0.043, 0.036 at 20,000, 40,000, 70,000, 100,000; exponent 0.485 on 12,000–100,000 and 0.51 on the last stretch; share × √j flat at 11.3. Label: Verified (simulation); the j^(−1/2) law stays a Conjecture.
- **2026-11-30 (H10)** — Three interactive pages in `web/` and published as private artifacts: Collatz Hilbert Explorer, Collatz Pair Walk, Collatz Halton Square. Each was run in a headless browser (no console errors, no horizontal overflow at 400 px) and its numbers match the Python results.
- **2026-11-30 (notes)** — Nine notes, a summary and an index written. Push to GitHub is refused (the Claude GitHub App has no write access to the repository); commits are local.
- **2026-11-30 (H3c)** — The portrait bias E_k > 0 (all k ≤ 34) traced to the negative cycles: E_k equals the odd excess of T^k(v) over −2^k ≤ v < 0, and negatives already in the cycles through −1, −5, −17 contribute more than all of it (969 of 362 at k = 16; 32,826 of 28,682 at k = 28). About 32·(4/3)^k negatives are absorbed by step k. Label: Verified.
- **2026-11-30 (H6)** — Class 39 mod 256: five orbits from 295 to 207,360,039 are parallel in log scale; deviation from the direction vector falls as 1/n. Words as points b + i·a of the half-plane; dropping = crossing Im = 1. Squeeze factors tabulated. Label: Known, assembled.
- **2026-11-30 (H9)** — g(n) = bit τ(n) of n is the Collatz analogue of paperfolding (period 2^(τ+1), 2,042,496 pairs checked). Its turtle curve is random-walk-like: 247,912 distinct points in 2²⁰ steps against 559,117 for the dragon and 226,744 for coin flips. Never-dropping negative integers down to −10⁶: exactly −1, −5, −17. Labels: Verified; Dead end for the curve.
- **2026-11-30 (H4)** — One flipped bit: bottom edge exactly 1 bit/step (0 violations in 60,000 runs), width growing 0.774, 0.796, 0.795 bits/step (predicted 0.7925). Frame change T^e(r + 2^e m) = T^e(r) + 3^s m checked with 200-bit m. The null-cone paper mapped onto these as an analogy. Labels: Verified; Analogy.
- **2026-11-30 (H5b)** — Pair chain run exactly for 12,000 steps (64,000 walks): unmerged share 0.561, 0.336, 0.160, 0.098 at steps 32, 500, 4000, 12,000; local exponent 0.23 → 0.45. Label: Verified; the limit (probability 1, tail j^(−1/2)) is a Conjecture.
- **2026-11-30 (H8)** — All 2068 De Bruijn rational cycles for k ≤ 5 verified in exact arithmetic to visit each class mod 2^k once. Smallest integers whose first 2^k iterates do so: 1, 6, 37, 3281, 2,980,791. A 4000-bit orbit covers residue classes at the coupon-collector rate. Label: Proved here (corollary), Verified.
- **2026-11-30 (H7)** — Stationary law mod 3^m exact to m = 17: squared L² norm grows 0.466–0.472 per level; heaviest point −1 with local dimension 0.6309; capacity deficit reproduces the SCRUM-65 table and continues to 1.680. For q = 5, 7 the law is a dust: D₁ → 2/log₂q, D₂ = log 3/log q. Orbit check mod 81: χ² = 43.5 on 53 d.o.f. Label: Verified.
- **2026-11-30 (H5)** — Pair chain (d, c) derived; equals brute force over residues mod 2²² exactly for δ = 1, 2, 3, 5, 7, 12. Exhaustive mod 2³² for δ = 1: merged share 0.4357 by step 32. Locality profile for δ ≤ 40 and powers of two. Equal total stopping time for 40-bit n and n+δ: 0.560 (δ = 1) down to 0.145 (δ = 2²⁰), against 0.0084 for unrelated pairs. Label: Proved here, Verified.
- **2026-11-30 (H3)** — Sections: Hilbert 4, ×3 3, Q 2, 8, 16, 64, 256, 1024 (levels to 24, exhaustive). Section classes equal pair classes (3^s mod 2^d, T^k(v) mod 2^d). Collatz-scrambled curve jumps 1.652 cells on average, random tree automorphism 1.655 ± 0.001. Label: Proved here, Verified; Dead end for continuity.
- **2026-11-30 (H2)** — Survivor DP exact to depth 20,000: two-point slope 0.949954 at j = 5000 (theory 0.9499555), prefactor j^(−3/2). Prefactor converges to a function of the rotation phase (within-bin spread 7.4% → 0.75%); my closed form for it is wrong. Measures of the never-dropping set: 0.17603 (5x+1), 0.30075 (7x+1). Subtree complexity 1 + #{…} ≈ 0.3155 d², brute force agrees to d = 10. Labels: Verified; Conjecture; Dead end.
- **2026-11-30 (H1)** — 2²⁰ residues on a 1024² Hilbert curve in three orders. Variance explained by 8 leading bits: natural 0.0000, 2-adic 0.9402, parity 0.9402, shuffled 0.0002. Natural order is below the shuffled null. A step moves a cell about half the square in every layout. Label: Verified.
- **2026-11-30 (H0)** — Library `scripts/hlib.py` (Hilbert / Peano / Morton curves, Monna map, Terras map, parity-vector map Q and Bernstein's inverse, sieves) and `scripts/h00_selftest.py`. All checks pass: curves are bijections with adjacent consecutive cells; Q_k is a prefix-preserving bijection of Z/2^k (k ≤ 20); Q∘T = shift∘Q; closed-form inverse matches the table mod 2^16; coefficient stopping time τ equals the true stopping time σ for every 2 ≤ n < 2^24 (0 mismatches), and the repo's Collatz-step dropping time is τ + s. Label: Verified. arXiv:2611.34924 read in full after network access was approved: it is a quantum-gravity paper (Chandrasekaran, *An algebraic quantization of gravity from the null cone*) with no Collatz content; H4 tests the structural analogy.
