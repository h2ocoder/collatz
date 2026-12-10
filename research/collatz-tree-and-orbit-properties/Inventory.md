---
tags: [collatz-tree, inventory, reference]
status: reference
created: 2026-12-09
jira: SCRUM-106
---

# Inventory: what the project has already measured about orbits

**Question.** Before planning new experiments: which properties of orbits, of n, of sets of integers, and which tree or graph structures has this project already built or measured, where does each one live, and how far was it taken?

**How this was compiled.** Three read-only sweeps on 2026-12-09: this branch (`feature/orbit-structure` at `23d458e`), `origin/main` (`ea179d3`), and eleven sibling worktrees including uncommitted files. Paths were spot-checked. Findings are quoted as the notes state them. They were not re-verified here.

**Labels used.** Proved, Verified (numerically), Negative (a null result), Known (prior art, with the source), Open, Retracted.

## 1. The four answers that shape the roadmap

1. **Nobody has built or drawn the Collatz tree.** No code on any branch constructs the one-step inverse graph rooted at 1 (n ← 2n always, and n ← (n − 1)/3 when n ≡ 4 mod 6), or the odd-only version. No graph library is used for any Collatz tree. Section 5 lists the six nearest things.
2. **The tree's address system already exists under another name.** `core.alpha_sequence(n)` is the list of halving counts along the odd-only orbit. Read backwards from 1, that list is the route from the root of the tree to n. The repo has used it since notebook 06 without drawing the tree it addresses.
3. **Orbits as sets are barely touched.** The merge of n and n + δ is studied on `origin/main` as a Markov chain (the pair chain). The merge point of two arbitrary numbers, the distance between them in the tree, and the family structure this gives have not been computed anywhere.
4. **Arithmetic functions of n have been null every time, and several were never tried.** Tested and null beyond small residues: prime factorization, ω, Ω, Liouville λ, totient, primality, prime gaps. Never measured against any orbit property: the divisor sum σ(n), the divisor count τ(n), Möbius μ(n), the radical, the bit count of n, and digit sums. In several notes "σ(n)" means stopping time, not the divisor sum.

## 2. Orbit-level properties (computed from the orbit, not from n alone)

| Property | Definition | Where | How far | Finding |
|---|---|---|---|---|
| Total stopping time | steps from n to 1 | `collatz/core.py:total_stopping_time` | notebooks 00–02 | equals len(α) + sum(α) (nb06). Mean 6.952·ln n for the halved map, confirmed in the unmerged proof-of-sequential-work vault. Known: Lagarias–Weiss 1992. |
| Stopping time = dropping time | steps to the first value below n | `core.stopping_time`, `dropping.dropping_time` | theorem-level | possible values are k = bit length of 6^s. Known: OEIS A122437. |
| Destination | first value below n | `core.stopping_destination` | Proved | dest = (3^s / 2^(k−s))·n + C within each residue subgroup. Known: Terras 1976, Everett 1977. |
| Orbital oddity s | odd values in the dropping orbit | `dropping.orbital_oddity` | conjecture note | constant on a dropping set. A corollary of the affine structure. |
| Parity word | 0/1 record of odd and even steps | `pinball/table.py`, `origin/main:collatz/hilbert.py:parity_vector` | Proved | every word of length L belongs to exactly one residue class mod 2^L. Known: Terras. |
| Alpha sequence | halvings after each odd step | `core.alpha_sequence` | notebook 06 | fully determined by residues mod 2^k. |
| Dropping-orbit sum | sum of the orbit up to the first drop | `origin/main:collatz/affine.py:orbit_sum`, `scripts/collatz_affine_orbit_sums.py` | experiment + note | affine in n within a subgroup. The total mass grows like N^2.12 and a handful of record orbits carry about 8% each. |
| Full-orbit sum (n to 1) | sum of every value on the way to 1 | only `origin/main:research/investigate-ternary-llms/scripts/tag_system.py` | one identity | tag-system running time = orbit sum + odd rounds. No function in `collatz/`. |
| Peak | largest value reached | dropping-orbit peak in `origin/main:collatz/affine.py:orbit_max`; full-orbit peak only inside `zoo.py` and the site | partial | dropping-orbit peak height grows like 1.52·s^0.44. No full-orbit peak function in the core library. |
| Stopping vector | the orbit as a point in Z^(k+1) | `pinball/vectors.py` | note | each subgroup is a lattice line. Verified for n < 4096. |
| Drop chain, drop tree | the orbit cut at each new minimum | `pinball/nesting.py`, `origin/main:research/orbits-as-scales` | Proved | stopping time = 1 + Σ stopping times of the sub-drops. Phrases are independent. |
| Energy of the +1 | product of (1 + 1/(3x)) over odd steps | unmerged `lean/CollatzHopf/Collatz/Energy.lean` (SCRUM-103) | machine-checked | stretch³ ≤ 2s + 1. Known: Rozier 2017. Bounded ⇔ EnergyBounded. |
| Coefficient stopping time | first k with 3^s < 2^k | `origin/main:collatz/hilbert.py`, SCRUM-65, SCRUM-103 | Verified to 2^26 | agrees with the stopping time everywhere tested. Open in general (Terras). |
| Word horizon, compactness | fixed point of n's dropping word, divided by n | unmerged `collatz/schwarzschild/` (SCRUM-65), `collatz/lie.py` (SCRUM-30 branch) | Verified | 47 is the most compact integer (0.7134). |
| Log-6 wobble | drift of log₆ along the orbit | `origin/main:scripts/collatz_log6_wobble*.py` | 17 findings | 99.0% of the variance is decided by which small "gateway" the orbit enters through. |
| Gateways (first odd value below T) | the small number through which the orbit enters its tail | same note, findings 7, 11, 12, 14 | Verified | not definable by any residue. Independent of dropping time (0.0009 bits). The nearest thing in the repo to a statement about the trunk of the tree. |
| Merge of n and n + δ | when two neighbouring orbits join | `origin/main:collatz/hilbert.py:pair_step`, `research/hilbert-trajectories/Coalescence and the Pair Chain.md` | Proved + Verified | share of n merged with n + 1 after j steps: 1/8, 3/16, 1/4, …, 0.4357 at j = 32. Known: Garner 1985. |
| n against 3n ("the fifth") | the same chain one tripling apart | `origin/main:research/orbits-as-scales/The Fifth as a Pair Chain.md` | Proved + Verified | m and 3m first fall into step for m ≡ 23 mod 32; classes merging at each step 1, 2, 4, 7, 11, …; the same for 9m, 27m, fading. 51% of 64-bit m take as many steps as 3m. |
| p·m against q·m ("the consonance profile") | total stopping times of two multiples of m | `origin/main:research/orbits-as-scales/The Consonance Profile.md` | Verified; one part Proved given Roosendaal's bound | correlated only when p/q is built from 2s and 3s. m and 5m, and m and 7m, never take the same number of halved steps. |
| Step counts at one size ("the comma comb") | which total stopping times a number of a given size can have | `origin/main:research/orbits-as-scales/The Comma Comb.md` | Proved given Roosendaal's bound; Verified below 2^28 | halvings − odd steps × log₂3 − log₂n = δ(n) with 0 ≤ δ ≤ 0.3256 (δ is the log of Roosendaal's residue). At one size only 20.5% of Terras step counts are allowed, with gaps 3, 5, 8. Two numbers a fixed ratio apart sit on the same comb, slid by that ratio; measured against a stand-in for the larger one, the answer depends on how close the stand-in is. |
| Last odd value before the powers of two | the entrance to the final run of halvings | same note ("the endgame") and `origin/main:research/orbits-as-scales/review/Second Review.md` | Verified near 2^27 to 2^28 | 5 for 93.77%, 341 for 3.79%, 85 for 2.38%, 21845 for 0.048%, 5461 for 0.008%. The 6.2% that never pass through 5 are about 30 halved steps quicker than others of their size. |
| A prime factor at the first drop | does p dividing n still divide the first value below n | `origin/main:research/investigate-ternary-llms/Primes and the Circuit.md` §5 and Q1 | Verified | p divides the destination exactly when p divides the intercept of n's residue class; the share of classes where it does is a fixed number per p, not 1/p. |
| Primes met along an orbit | does the orbit of pq visit p or q | notebook 06 §8 | Open | "is it just base rate?" Never answered. |
| Liouville along orbits | λ(n)·λ(3n+1) | `scripts/signed_prime_experiments.py:e16` | Negative | +0.0029 against noise 0.0022. |
| Mod-q indicator along orbits | is x_k divisible by q | `origin/main:scripts/collatz_gear_spectrum.py` | Negative | entirely a renewal effect. A clustering guess was refuted. |
| Orbits as sets | odd values of the orbit, Jaccard distance | `collatz/embeddings/trajectory.py` | notebooks 14–15 | "the win was structural, not general". |
| Hardness against random walk | T / log₂ n against the stochastic model | `origin/main:scripts/chain_vs_stochastic_model.py` | Negative | "statistical exploration of orbits has no remaining signal to find", up to 2×10^7. |

## 3. Properties of n used as a comparison

| Property | Compared against | Where | Finding |
|---|---|---|---|
| Prime factorization | dropping set of the composite | `collatz/factorization.py`, notebooks 03 and 05, `origin/main:scripts/prime_factorization_dropping.py` | **Closed, Negative with an exact explanation.** The class of a composite is a function of the residues of its factors, not of their classes. A factor's class carries one bit (its residue mod 4). |
| ω, Ω, squarefree, smallest prime factor | total stopping time, peak, drops per bit | same script, part B | Negative. Every \|z\| ≤ 1.1 except squares (z = 2.4, 511 samples). |
| Primes across dropping sets | Dirichlet's prediction | `origin/main:collatz/residues.py` | Negative. "Primes cluster in certain sets" is empirically false. |
| Prime constellations | joint class of p and p + g | `origin/main:collatz/constellations.py` | forced coupling by residues, otherwise null. |
| Prime gaps | stopping class | untracked `research/inspect-the-prime-gaps/` (SCRUM-74) | near-independent by the Chinese remainder theorem. 39% of twin primes have equal total stopping time, credited to merging. |
| Totient | dropping time, total stopping time | `origin/main:scripts/thirty_six/totient_lattice/` | Negative, with a placebo test. |
| v₂(n + 1) (trailing ones) | first steps of the orbit | SCRUM-103 note, `origin/main:research/investigate-ternary-llms` | **the one arithmetic feature that does organise orbits.** It counts the opening run of odd steps. |
| Multiplying by an odd m | shift of dropping set | notebook 08, `Multiplication Symmetry Theorem.md` | Proved: shifts are symmetric. Multipliers ≡ 3 mod 4 never preserve the set. |
| Signed factorizations | any map on n | `research/investigate-pinball-analogy` | Dead end. |
| **σ(n), τ(n), μ(n), radical, bit count, digit sums** | anything | nowhere | **Never measured.** |

The standing explanation, recorded in several notes: dropping classes are 2-adic (they read the low bits of n), factorization is odd-adic, and the Chinese remainder theorem makes the two independent.

## 4. Set-level objects

| Object | Where | Finding |
|---|---|---|
| Dropping sets and stopping classes | `collatz/dropping.py`, `collatz/stopping.py` | unions of residue classes mod 2^k. Counts N(s) are Known: OEIS A100982. |
| Genus (set, modulus, index), signature (time, page, offset) | same | the project's two address systems. Both are built on the first drop only. |
| Affine subgroups (k, s, residue) | `collatz/embeddings/keys.py`, `pinball/vectors.py` | the equivalence "same affine map to the destination". |
| Word dictionary read in two directions | `origin/main:scripts/collatz_nested_dropping.py` | forward key n mod 2^k, backward key d mod 3^s. "One finite dictionary read in two directions." |
| Destination multiplicity | `origin/main:scripts/thirty_six/…/q45_destination_multiplicity.py`, unmerged `scripts/folding/` | mean number of one-round predecessors = 1.6903606. Proved. |
| Never-dropping set | `pinball/nesting.py`, `origin/main:research/hilbert-trajectories` | a Cantor set of dimension 0.95. Known: Lagarias 1985. |
| Gateway fibres | `origin/main` log-6 note | a partition of the integers by tail, independent of the partition by dropping time. |
| Orbit merging as a relation on all pairs | nowhere | **absent.** |

## 5. Trees and graphs: the six nearest things to a Collatz tree

| Structure | What it is | What it is not |
|---|---|---|
| Predecessor tree of the drop map | `origin/main:scripts/collatz_nested_dropping.py:predecessor_tree`. Root 2, depth 5, drawn in one figure. | Each edge is a whole dropping round, not one step. Not rooted at 1. |
| Backward-tree node counts | `origin/main:scripts/density_exponent_kl.py`. Reproduces Krasikov–Lagarias and claims x^0.903 subject to their Theorem 2.2. | Counts by inequality. The tree is never materialised. |
| Banerji backward walk | `scripts/banerji_backward_search.py`. Backward odd steps restricted to one or two halvings. | A single deterministic branch, not the tree. |
| Three-bit preimage law | `origin/main:scripts/three_bit_backward_law.py`. Proved affine preimage rules, gated mod 3. | Restricted to one family. No tree object. |
| Residue functional graph | `origin/main:research/hilbert-trajectories/scripts/h01b_tree_order_layout.py`. The map on residues mod 2^16. | On residues, not integers. |
| Forward tries | orphan images `notebooks/binary_trie_*.png`, `collatz_sunburst.png` (no code survives), and the survivor tree in `h02_escape_fractal.py`. | These read n's bits forward. They are the dropping-class partition drawn as a tree, not the tree of orbits. |

Also on record: a note on the SCRUM-30 branch reports the level growth of the tree as 1.26375 (levels 40–70) with no code committed, and two notes propose but do not build "the full predecessor tree of 1" and a local limit of the inverse tree.

## 6. Where the work lives, and three things at risk

Research is spread over twelve lines of history. `main` and `feature/orbit-structure` have diverged: main lacks the pinball package, and this branch lacks about 150 commits of main.

| Line | Holds |
|---|---|
| `feature/orbit-structure` (this base) | core library, embeddings, L-functions, pinball and the mirror map |
| `origin/main` | affine orbit sums, residues, constellations, Hilbert trajectories, orbits as scales, log-6 wobble, three-bit machinery, thirty-six, density exponent |
| open PRs #41, #42, #44 | Schwarzschild radius, matrix-multiplication note, the Lean attack |
| SCRUM-30 branch, 121 commits past its merge | gauge theory, generations, dropping classes as graphs, cycle heuristics |
| local only | busy beavers and generalized Collatz functions, folding and superposition, shape of the proof |

**At risk.** None of the following is committed or pushed anywhere, so removing a worktree would destroy it:

- the whole SCRUM-74 prime-gaps investigation (vault, scripts, Rust, tests), untracked in its worktree;
- the proof-of-sequential-work vault, the 3-SAT, exponential-time and Yang–Mills notes and scripts, untracked in the main checkout;
- the `research/busy-beavers-gcf` and `research/folding-superposition` branches, committed locally but on no remote.

**Stale status lines.** Retractions of Logarithmic Escape, Sector Monotonicity, Bit Destruction and Finite Propagation live in `docs/plans/` only. The notes themselves still say "Proved" or "Empirically verified".

## 7. Prior art the project has already recorded for trees

Cite these, do not re-claim them: Applegate–Lagarias 1995 (tree-search density bounds, leaf counts between 1.299^k and 1.361^k), Lagarias–Weiss 1992 (branching models), Krasikov–Lagarias 2003 (at least x^0.84 integers below x reach any a not divisible by 3), Merlini–Sala 1999 (level growth (3 + √21)/6 = 1.26376, which they call Collatz's constant; OEIS A176014 calls the limit conjectured; heuristic argument by D. W. Wilson and a note by M. Sigg in OEIS A005186), Wirsching LNM 1681 (the inverse tree and predecessor averages), Garner 1985 and Elia–Tucker 2015 (merging of consecutive integers), OEIS A005186 (level sizes), OEIS A061641 and Shaw 2006 (pure numbers).
