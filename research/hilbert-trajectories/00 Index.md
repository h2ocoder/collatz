---
tags: [index, hilbert, locality, fractal, collatz]
status: complete
created: 2026-11-30
---

# Hilbert Curves, Locality and Space-Filling Structure — Index

Overnight run, 2026-11-30. Four questions were asked:

1. Map Collatz trajectories onto a Hilbert curve.
2. Is there some other Hilbert-curve-like object under the trajectories? Hunch: the dropping classes are fractal, and parity vectors or vectors mod p might give a space-filling structure.
3. What could locality be here? Something like magnitude and direction: dropping orbits as a shared direction or a rotation matrix, the bit length of n as the magnitude.
4. Is arXiv:2611.34924 relevant?

Start with [[Summary - What the Night Found]]. The agenda and the dated log are in [[LOOP]].

**No proof is claimed.** Every statement is labelled Known, Proved here, Verified, Conjecture, Analogy or Dead end, and each note says whether its content is sign-blind (true equally for −1, −5, −17), which almost all of it is. An independent review re-derived and recomputed the main claims; what it corrected is listed at the end of the Summary and marked in the notes.

## Notes

### The picture
- [[The Hilbert Layouts]] — H1. The same residues on one Hilbert curve in natural, 2-adic and parity order. Natural order is hyperuniform texture; the other two give nested squares and are equally local, exactly. A fourth, tree-ordered layout makes the step local instead.
- [[The Escape-Time Fractal]] — H2. The dropping time as an escape time. Dimension 0.94996 to five digits at depth 20,000, exact measures for 5x+1 and 7x+1, and a proof that the fractal has quadratic subtree complexity.
- [[How Far From a Hilbert Curve]] — H3. State counts: Hilbert 4, dropping tree ≈ 0.32 d², conjugacy 4^(d−1). The portrait of the parity map, its bias, and an exact split of that bias involving the negative cycles.

### Locality
- [[Coalescence and the Pair Chain]] — H5. The relative position of two orbits is an affine map (d, c) following an explicit Markov chain. Exact merge densities, a slow power-law tail, and a conjecture about consecutive integers.
- [[Magnitude and Direction]] — H6. Orbit = magnitude × direction + offset; words as affine matrices and points of the half-plane; the squeeze across the real, 2-adic and 3-adic places.
- [[Light Cones and the Null-Cone Paper]] — H4. One flipped bit as a wave packet in bit-spacetime; a dropping round as a causal diamond with an affine frame; arXiv:2611.34924 read as an analogy.

### Space filling in the other prime
- [[The Halton Square and the 3-adic Law]] — H7. Integers as Halton points, Collatz as a baker-type map, and the 3-adic stationary law: a density whose squared norm grows at every level computed, with singularities at −1 and at every −2^(−k); fractal dust for 5x+1 and 7x+1.
- [[De Bruijn Cycles]] — H8. Rational cycles that visit every class mod 2^k exactly once.

### Sequences and curves
- [[Toeplitz Structure and the Collatz Dragon]] — H9. The Toeplitz structure of the dropping time; the Collatz paperfolding sequence draws a random walk, not a dragon; the integer points of the never-dropping set.

### Wrap-up
- [[Summary - What the Night Found]]

## Interactive pages

Self-contained HTML in `web/`, also published as private artifacts (only the owner can open them until shared):

| page | file | artifact |
|---|---|---|
| Collatz Hilbert Explorer | `web/hilbert-explorer.html` | https://claude.ai/artifact/Ua63L6DGkUrbc3pkLUkCTV |
| Collatz Pair Walk | `web/pair-walk.html` | https://claude.ai/artifact/PKjomXnjYqd1NsEmobqFf2 |
| Collatz Halton Square | `web/halton-square.html` | https://claude.ai/artifact/RJ4WR2WbBPx9sMSpEngqWB |
| Hilbert Trajectories Report | `web/report.html` (figures from `results/`, served as `fig/…`) | https://claude.ai/artifact/DN8h3qAuZnXJ2RzJ4ivXAD |

The pages are written for the artifact viewer, which wraps them in a document skeleton. To open one from disk, wrap it in `<!doctype html><meta charset="utf-8">` first.

## Scripts

`research/hilbert-trajectories/scripts/`, run with `.venv/bin/python`. Every script writes its figures and a JSON of its numbers to `results/`.

| script | what it does | time |
|---|---|---|
| `hlib.py` | Hilbert, Peano, Morton curves; Monna map; Terras map; parity-vector map Q and Bernstein's inverse; sieves | library |
| `hstyle.py` | one figure style for the whole thread | library |
| `h00_selftest.py` | checks the library; τ = σ for every 2 ≤ n < 2²⁴ | 10 s |
| `h01_layouts.py` | H1: three layouts, locality profile, the map in three coordinates | 15 s |
| `h01b_tree_order_layout.py` | H1: the tree-order layout, in which a step is short (from the review) | 10 s |
| `h02_escape_fractal.py` | H2: survivor DP to depth 20,000, dimension, multiplier sweep, subtree complexity | 2 min |
| `h03_tree_automorphism.py` | H3: sections of Hilbert, ×3 and Q; portrait; scrambled curve | 35 s |
| `h03b_portrait_balance.py` | H3: exact portrait balance to level 34 | 4 min |
| `h03c_portrait_negative_cycles.py` | H3: the bias split by negative cycles | 30 s |
| `h04_bit_spacetime.py` | H4: light cone of a flipped bit; frame-change identity | 20 s |
| `h05_coalescence.py` | H5: exhaustive merge densities mod 2³² and 2²⁶, pair chain, Monte Carlo on integers | 16 min |
| `h05b_pair_chain_tail.py` | H5: 64,000 exact walks of the pair chain for 12,000 steps; redraws the figures. With arguments `100000 8000 long`: 32,000 walks for 100,000 steps | 10 s / 15 s |
| `h05c_integer_check.py` | H5: equal total stopping times of n and n+1 for random integers of 64 to 2048 bits, against the chain | 5 s |
| `h05d_scaled_offset.py` | H5: exact checks of the scaled-offset recursion and the word-mass criterion | 5 s |
| `h06_magnitude_direction.py` | H6: parallel orbits, words in the half-plane, squeeze factors | 5 s |
| `h07_halton_square.py` | H7: stationary law mod 3^m (m ≤ 17), 5^m, 7^m; dimensions; Peano picture | 3 min, 4 GB |
| `h07b_review_checks.py` | H7: singular points −2^(−k), the squared-norm identity, 256-bit orbit check (from the review) | 30 s |
| `h08_debruijn_cycles.py` | H8: all De Bruijn cycles for k ≤ 5 in exact arithmetic; coverage by a real orbit | 10 s |
| `h09_toeplitz.py` | H9: Toeplitz checks, turtle curves, never-dropping negative integers | 5 min |

## In the core library

`collatz/hilbert.py` holds dependency-light versions of the reusable pieces: the Hilbert curve, the three layouts, the parity-vector map and its inverse, the coefficient stopping time, and the pair chain (`pair_step`, `pair_states`, `pair_merge_probability`), with `classify_range` returning a DataFrame. `tests/test_hilbert.py` (22 tests) checks them, including the pair chain against brute force and against real orbits of both signs.

The research scripts additionally need numba: `pip install -e ".[research]"`.

## Related work in this repo

- On `main`: `docs/Explorations/Nested Dropping Sets.md` (the alphabet, the 3-adic keys), `docs/Conjectures/Affine Orbit Structure.md`, `research/investigate-ternary-llms/` (admissible-sequence DP, Winkler tail, the 5-state Terras machine), `site/explore/sturmian-fractals.md`.
- On the unmerged branch `feature/SCRUM-65_InformationTheoreticalSchwarzschildRadius`: `research/information-schwarzschild-radius/` (the causal cone, the ledger c = g + m, word horizons, the Syracuse law's entropy) and `research/investigate-pinball-analogy/Nesting and the Never-Drain Fractal.md` (the dimension 0.95 and the −1 barrier). This thread builds on both and cites them where it does. It was written on a branch cut from `main`, so the wikilinks to those notes will resolve only after a merge.

## Literature used

Terras 1976; Everett 1977; Lagarias 1985 (survey) and 1990 (rational cycles); Bernstein 1994; Bernstein and Lagarias 1996; Monks and Yazinski 2004; Laarhoven and de Weger 2013; Tao 2022; Jacobs and Keane 1969; Halton 1960; Garner 1985; LaTourette 2007; Elia and Tucker 2015 (arXiv:1511.09141); LaDue 2017/2018; Nekrashevych 2005; Chandrasekaran 2026 (arXiv:2611.34924). I read only the last tonight; the reviewer read Tao 2022 and found Elia and Tucker. The rest are cited from memory and from search summaries, and the search for prior art on the new-looking items was brief.
