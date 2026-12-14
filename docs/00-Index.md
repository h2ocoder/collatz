# Collatz Exploration Index

## Definitions
Core concepts from the research papers:
- [[Dropping Time]]
- [[Dropping Destination]]
- [[Dropping Orbit]]
- [[Dropping Set]]
- [[Dropping Modulus]]
- [[Dropping Index]]
- [[Dropping Genus]]
- [[Orbital Oddity]]
- [[Stopping Time]]
- [[Stopping Destination]]
- [[Stopping Orbit]]
- [[Stopping Point]]
- [[Stopping Class]]
- [[Stopping Modulus]]
- [[Stopping Page]]
- [[Stopping Offset]]
- [[Stopping Signature]]
- [[Collatz Address Space]]
- [[Orbital Triple Mapping]]
- [[Complex Multiplier]]
- [[Proportional Power Ratio]]

### Syracuse / Odd-Only Dynamics
- [[Syracuse Map]]
- [[Alpha Value]]
- [[Alpha Sequence]]
- [[2-adic Valuation]]

## Explorations
Findings from notebook investigations:
- **Odd Stopping Time Spectrum**: Only stopping times of form ceil(s * log2(6)) are possible for odd numbers. Gap classes (4, 5, 7, 9, 10, ...) are impossible. Verified for n < 200,000.
- **2-Adic Determinism**: Each stopping class is a union of residue classes mod 2^p. Fraction resolved converges to 1 (89% by mod 4096).
- **Syracuse Multiplication Table**: For semiprimes pq, class(pq) partially determined by factor classes. Non-class-3 x non-class-3 always gives class 3.
- **Affine Orbit Invariants**: Within each residue subgroup of Set_k, orbit sum, max, and destination are exact affine functions of n. The destination slope 3^s/2^(k-s) is universal across all subgroups of a given k.
- **Dual Constraint (2-adic x 3-adic)**: Membership in Set_k is 2-adic (mod 2^(k-s)), but destinations are locked to a single residue mod 3^s. Combined modulus = 2^(k-2s) · 6^s — the base-6 lattice reappears.
- **Transition Graph Connectivity**: The dropping set transition graph is fully connected (every Set_k can reach every Set_j), proved via gcd(3^s, 2^m) = 1. No forbidden pairwise transitions exist.
- **Logarithmic Escape**: **False as stated** (294583 makes five consecutive Set_8 self-transitions, six drops in a row; the bound allows 2.63). See the status line of [[Logarithmic Escape Theorem]].
- **Ascending Convergent Elimination**: All cycle candidates with 3^S > 2^E eliminated (C>0 forces n<0). Half of all convergents killed for free.
- **First Convergent Eliminated**: No 13-step cycle exists. All 91 parity words checked; none have 13 | C. Gap=13 ruled out. (Machine-checked in Lean in Terras form, where the cell has 56 words: `no_cycle_in_cell_8_5`.)
- **Divisibility Obstruction Conjecture**: For gap g = 2^E - 3^S > 1, g never divides 2^E * C. Would prove no non-trivial cycles; it is in fact *equivalent* to no-cycles (Lean: `noCycle_iff_divisibilityObstruction`), so it restates the problem rather than reducing it.
- [[Gaussian Embedding]]: z(n) = n + d·i in Z[i]; z(n)² is the orbital triple; each subgroup is a ray of slope 3^s/2^(k-s).
- [[Hopf Fibration]]: orbital_triple(n) is the Hopf map at z(n); each (k, s) genus converges onto one Hopf fibre. Linking number 1 for every pair carries no information; the bundle is trivial over any countable base. Paper 2's Stopping Circles are coaxal pencils through 0 and F = C·G(m), not fibres. **Pythagorean lifts**: n² + d(n)² = □ is a Pell equation per class — Set₃ provably empty, other classes empty-or-infinite and decidable; smallest lift n = 241145955 (Set₆). Lean formalisation in `lean/CollatzHopf`; paper draft in `my-writings/2026-hopf-dropping-classes/`.
- **[[Gauss Circle Analogy]]**: Counting (n, dest) in a disk gives C(r) = κr + E(r) with κ exact from lattice paths and E ~ r^0.36 — below square-root cancellation and 2-3x more rigid than the independent-phase null. The mass measure inverts this: 88% of orbit mass lives in classes wider than the observation window.
- **[[Collatz as a Quantum Quench]]**: DQPT probe of dropping-set L-functions via exact Hurwitz continuation (L₁ = 2⁻ˢζ(s) recovers Riemann zeros to 5e-7). Zeros scatter in a Davenport–Heilbronn band centred at Re(s) ≈ 0.24 for every k ≥ 3 — no critical line, and log₂(3/2) was a partial-sum artifact. Spacings super-GUE rigid (⟨r⟩ 0.69–0.85); Dset₈ anomalous in both this and the Hecke probe. Part 2: the χ₆-twisted zeta has square-root error beyond the proven linear term (θ ≈ 0.46) and GOE–GUE zero spacings (⟨r⟩ ≈ 0.58) — the dynamical twist injects spectral chaos where the residue-class objects are integrable.
- **[[Thirty-Six]]**: what the facts about 36 = 2²·3² say about Collatz (five skeptic-checked threads, `scripts/thirty_six/`). cos 36° = φ/2 is the mixing rate of the map modulo 5 because the chain there has an exact folded-pentagon quotient, and 5 is the only modulus with an all-real spectrum. 36 = T₈ is the triangular number of the unit cell 9 − 8 = 1, which holds the −5 cycle. Triangular numbers carry the natural dropping-class law exactly; squares meet two classes for 3x+1 and infinitely many for 3x−1. The eight solutions of φ(x) = 36 are the eight splittings of the lattice point (2,2). Everything is sign-blind or residue-only; N(s) results are mostly Winkler 2026 (arXiv:2609.22303).
- **Pinball / Stopping Vectors (SCRUM-30)**: stopping_vector(n) = (n, *stopping_orbit(n)); each subgroup of Set_k is a lattice line in Z^(k+1) with integer direction. Integer-only decision model in `collatz/pinball/` returns exact Fraction probabilities. Collatz routing matches the Bayes posterior on Collatz questions but loses to fixed-depth bit reading on other data. Vault: `research/investigate-pinball-analogy/`.
- **Matrix Multiplication Exponent (SCRUM-82)**: OpenAI's claimed ω = 9/4 = 3²/2² has no relation to the Collatz 3 and 2. There the 3 counts the three matrices of a bilinear map and the 2 counts pairs; here 9/4 is the slope of two odd steps, the same for 3x − 1. Note: [[Matrix Multiplication Exponent]]; script `scripts/matmul_exponent/`.
- **[[Pleccative Numbers]]**: numbers with a third sign beside + and − (an internet idea of December 2026; Michael Penn's video). The version whose addition associates puts the signs at the cube roots of unity, which is the Eisenstein integers. Collatz there is one game on a pair (m, b) of whole numbers with 3x + 1 on the edge b = 0 and 3x − 1 on the diagonal m = b. Between the sign rays 99.3% of 7.1 million starts pass 3 · 10¹⁸, and the loops sit at musical commas: 6 at the whole tone, 12 at the limma, 78 at the Pythagorean comma, complete up to 83 steps. Blind to the mirror; no step toward a proof. Script `scripts/pleccative/`.

- **[[Lean Attack on Collatz]] (SCRUM-103)**: the conjecture stated in Lean, with machine-checked equivalents (`Drops`, `CommaBeatsCarry`, `NoCycle ∧ Bounded`, `SurvivorFree`), the cycle inequality, "no nontrivial cycle with fewer than 2966 odd steps" (kernel verification to 2^20), the `+1` as energy (the cap, and `Bounded` as a statement about counts of odd steps), the Terras–Everett density theorem, copy levels of the word-level sieve, the staircase on the grid of 2 and 3, the chain of dropping words, finite sieve stages, and three barrier theorems. **Not a proof**: each place the attempt stops is a named open statement. Code: `lean/CollatzHopf/Collatz/`.

- **OpenAI's maths results (December 2026)**: `github.com/openai/math` is checked out as a submodule (`external/openai-math`, 379 result families, 748 manuscripts) and read against this repo. Five families apply (effective abc, two-point Chowla, the Riemann hypothesis for characters, a zero-free region, an irrationality exponent for log 2 / log 3) and sixteen are near misses. None reaches `NoCycle`, `Bounded` or `CST`, and all five hold for 3x − 1 as well. New in Lean, with OpenAI's statements as hypotheses: the average of λ(n)·λ(T^k n) tends to (−1)^k / 2^k (`Collatz/Liouville.lean`), abc on one odd step (`Collatz/OpenAIAbc.lean`), and a long cycle's smallest element below about the square of its length (`Collatz/OpenAIExponent.lean`; used through the smallest element, no bound on the gap between 2^k and 3^s can say more). From Rhin's bound: Steiner's theorem, the only cycle that rises once and falls once is 1 → 2 → 1 (`Collatz/Circuits.lean`). Also: the Collatz step described by characters modulo p, where the + 1 spreads each character evenly over the others (a Jacobi sum), and a measurement on 438 primes showing that its eigenvalues do not follow the law for two random shuffles. Orbits written as tensors in the two simplest ways are the same tensor for 3x + 1 and 3x − 1 up to a relabelling or one change of sign, so ranks and OpenAI's costs cannot rule out cycles there; with one slot per binary digit the ranks differ, by no more than a carry (a factor of at most k across any cut after k steps), and what that means for cycles is open (`Tensor Geometry.md`). **Not a proof**; OpenAI's manuscripts are unrefereed and their proofs were not rebuilt. Vault: `research/openai-math-results/` (start at `00 Index.md`).

## Research Plans
- [[path-to-proof]] — structured roadmap toward proving the Collatz conjecture

## Conjectures & Theorems
- [[Orbital Oddity Conjecture]]
- [[Stopping Point Line Conjecture]]
- [[Odd Stopping Time Spectrum]] — k = ceil(s * log2(6)), base-6 emerges naturally
- [[Affine Orbit Structure]] — dest(n) = (3^s / 2^(k-s))·n + C within each subgroup, proved by induction
- [[Logarithmic Escape Theorem]] — self-chains in any Set_k bounded by O(log n) via modular tightening
- [[Bit Destruction Bound]] — bits destroyed per drop = 1 - {s·log₂3}, bounded by Roth's theorem; 3-adic mixing proved
- [[Multiplication Symmetry Theorem]] — P(shift=+s) = P(shift=-s) under x3; mod-4 wall partitions odd numbers
- [[Lattice Path Formula]] — N(s) = lattice paths below y = x·log₂(3); explains subgroup counts 1,2,3,7,12,30,85,...
- [[Collatz Complementarity Principle]] — narrow bandwidth creates mod-p uncertainty relations; C as hidden variable
- [[Eisenstein Factorization]] — 3n+1 = pi*pi_bar*n+1 in Z[omega]; decouples into period-12 angular + radial dynamics
- [[Sector Monotonicity]] — within each Eisenstein sector, orbit values strictly decrease; 135K revisits, 0 violations
- [[Proof Attempt - Adelic IFS Bridge]] — reduces Collatz to absolute continuity of a self-similar measure via Siegel's Hydra framework

## Papers
1. "The Collatz Conjecture, Pythagorean Triples, and the Riemann Hypothesis" — Dropping Sets, Genus, Orbital Triples, Complex Plane
2. "The Geometric Collatz Correspondence" — Stopping Classes, Signatures, Diophantine Lines, Circles
3. "A New Perspective on an Old Problem" — Proportional Power Ratios, Base-6 Lattice, Polar Plots
