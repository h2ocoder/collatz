---
tags: [loop, agenda, hilbert, locality, collatz]
status: in-progress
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
- [ ] **H1. Three layouts on a Hilbert curve.** Natural order, 2-adic order (bit-reversed), parity order (position = parity vector). Colour by dropping time. Measure how local each layout makes the dropping class (variance explained by dyadic blocks, with a shuffled null).
- [ ] **H2. The escape-time fractal.** In parity coordinates the dropping time is an escape time and the never-dropping set is a Cantor set. Exact survivor counts by DP; box dimension against H(log₃2); phase dependence of the prefactor; multiplier sweep (3, 5, 7 and 3x−1).
- [ ] **H3. How far from a Hilbert curve?** The Hilbert curve is a 4-state transducer. Count the states the Collatz objects need: subtrees of the escape-time fractal, sections of the conjugacy map Q; portrait of Q as a tree automorphism.

### Tier 2 — locality
- [ ] **H4. Light cones and causal diamonds in bit-spacetime** (the null-cone paper read as an analogy). Exact propagation speed of a flipped bit; each dropping round as a diamond whose only output is an affine frame change (3^s, b).
- [ ] **H5. Coalescence: the pair chain (d, c).** When do n and n+δ merge at a time that does not depend on the size of n? Exact densities over residues mod 2^j; the relative displacement of two orbits as an affine map; three metrics compared (archimedean, 2-adic, tree).
- [ ] **H6. Magnitude × direction.** Dropping orbit ≈ n × (profile of the parity word). The affine matrix of a word, words as points of the upper half-plane, the clock identity E = log₂n + O·log₂3 + ρ.

### Tier 3 — space filling in the other prime
- [ ] **H7. The Halton square.** Integers as Halton points in Z₂ × Z₃; the Collatz map as a baker-type map; the 3-adic stationary (Syracuse) measure: Rényi dimensions, L² growth, the singular point; 5x+1 and 7x+1 for contrast.
- [ ] **H8. De Bruijn–Collatz cycles.** Rational cycles whose orbit visits every residue class mod 2^k exactly once: trajectories that are literally space-filling.

### Tier 4 — sequences and curves
- [ ] **H9. Toeplitz structure.** The dropping-time sequence is limit-periodic; paperfolding as the toy model; turtle curves; which integers lie in the never-dropping set.

### Tier 5 — deliverables
- [ ] **H10. Interactive pages** in `web/` (and published as private artifacts).
- [ ] **H11. Skeptic pass**: independent review of every claim, the −1 audit, prior art.
- [ ] **H12. Summary, index, morning report.**

## Progress log
<!-- newest first -->
- **2026-11-30 (H0)** — Library `scripts/hlib.py` (Hilbert / Peano / Morton curves, Monna map, Terras map, parity-vector map Q and Bernstein's inverse, sieves) and `scripts/h00_selftest.py`. All checks pass: curves are bijections with adjacent consecutive cells; Q_k is a prefix-preserving bijection of Z/2^k (k ≤ 20); Q∘T = shift∘Q; closed-form inverse matches the table mod 2^16; coefficient stopping time τ equals the true stopping time σ for every 2 ≤ n < 2^24 (0 mismatches), and the repo's Collatz-step dropping time is τ + s. Label: Verified. arXiv:2611.34924 read in full after network access was approved: it is a quantum-gravity paper (Chandrasekaran, *An algebraic quantization of gravity from the null cone*) with no Collatz content; H4 tests the structural analogy.
