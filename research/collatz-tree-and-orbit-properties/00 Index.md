---
tags: [collatz-tree, index]
status: wave-1-done
created: 2026-12-09
jira: SCRUM-106
---

# The Collatz Tree and Orbit Properties (SCRUM-106)

The ticket asks for three things: an inventory of what the project has already explored, a roadmap of investigations and the number-theoretic properties to investigate, and then the experiments themselves, marked off as they are done.

**Start with [[Findings]].** It answers the question behind the ticket on one page.

| Part | Where | State |
|---|---|---|
| The answer so far | [[Findings]] | wave 1 |
| What has been explored | [[Inventory]] | done |
| The properties, tried and untried | [[Property Catalogue]] | done |
| The investigations, in waves | [[Roadmap]] | wave 1 done, waves 2 and 3 planned |
| The tree, to play with | `explorer.html` ([[V1 Explorer]]) | done |

## Wave 1 notes

| Note | One line |
|---|---|
| [[T1 The Tree and the Odd Tree]] | The tree and the odd tree, built and drawn; every number has an address |
| [[T3 Two Trees]] | Last bits fix the steps below n; remainders mod 3^k fix the branches above it |
| [[T4 Watersheds]] | 93.8% of numbers reach 1 through 5; remainders mod 3 decide who collects the traffic |
| [[P2 Orbit Ledgers]] | Two identities; an orbit has about three numbers of its own |
| [[P3 What n Captures]] | Bits fix the start, size fixes the possible lengths, factorisation fixes nothing |
| [[N1 Arithmetic Along Orbits]] | Orbit values are ordinary, but a prime factor echoes and primes follow primes 0.88 times as often |
| [[S1 Kinship]] | Where orbits join; 2a, 4a + 1, a + 1 and 3a are kin, 5a, 7a, 11a and 13a are not |
| [[S2 Seeds]] | 19.0% of numbers generate all the orbits |
| [[V1 Explorer]] | How to use the interactive tree |

## What the inventory found

- **The Collatz tree had never been built or drawn in this project.** Six partial structures came near it. None was the tree. It is built now.
- **`alpha_sequence` is already the tree's address system.** It has been in the core library since the start.
- **Six arithmetic functions of n had never been measured against orbits:** σ(n), τ(n), μ(n), the radical, the bit count and digit sums. They are measured now ([[P3 What n Captures]]); the multiplicative ones carry nothing.
- **Orbits as sets were nearly untouched.** Only merging had been studied, both on main: neighbours n and n + δ, and m against 3m and other multiples. [[S1 Kinship]] and [[S2 Seeds]] are a start.
- **Some finished research is not committed anywhere.** See [[Inventory]] section 6. That is unchanged and still needs a decision.

## Files

| Path | What |
|---|---|
| `collatz/tree.py` | The tree: parent, children, levels, odd tree, address, signature, merge point, kinship, tree distance, traffic, shape above, seeds |
| `collatz/properties.py` | The registry: properties of n, properties of the orbit, both as single calls and as tables; the two ledgers |
| `tests/test_tree.py`, `tests/test_properties.py` | 59 tests |
| `scripts/collatz_tree/common.py` | Paths, chart style, tree layout |
| `scripts/collatz_tree/t1_tree.py` … `s2_seeds.py` | One script per investigation; each writes `results/<name>.json` and its figures |
| `scripts/collatz_tree/s1_controls.py` | The kinship test repeated with three controls in three windows (slow: about eleven minutes) |
| `scripts/collatz_tree/build_explorer.py`, `explorer_template.html` | Build the explorer |
| `results/` | The numbers behind every claim in the notes |
| `figures/` | Twelve figures |
| `explorer.html` | The interactive tree |

To rerun everything (about nineteen minutes; `s1_controls` is more than half of it):

```bash
for s in t1_tree t3_two_trees t4_watersheds p2_ledgers p3_capture n1_orbit_arithmetic s1_kinship s1_controls s2_seeds build_explorer; do
  python -X utf8 scripts/collatz_tree/$s.py
done
```
