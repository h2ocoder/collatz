---
tags: [collatz-tree, properties, reference]
status: reference
created: 2026-12-09
jira: SCRUM-106
---

# Property catalogue

**Question.** Which measurements can be taken on a number, on its orbit, and on its place in the tree, and which of them has the project already tried?

Every row names the function that computes it once [[Roadmap]] wave 1 is built. "Tried before" refers to [[Inventory]].

## The question behind the catalogue

The orbit of n is completely determined by n, so nothing about the orbit is literally missing from the number. The useful question is narrower: **how much of an orbit property can be predicted from a simple description of n**, such as its size, its last few bits, or its prime factorization? What is left over after the best simple prediction is the part that only running the orbit reveals.

That turns "what is unique to the orbit" into a table with a number in every cell: one row per orbit property, one column per description of n, each cell the share of the property that the description predicts. [[Roadmap]] investigation P3 fills it in.

## A. Properties of n

Computed from n without running the map. Function: `collatz.properties.n_properties(n)`, batch `n_table(limit)`.

| Property | Plain meaning | Kind | Tried before |
|---|---|---|---|
| `bit_length` | size of n in bits | size | yes, as the scale of everything |
| `n mod 2^j` | the last j bits | 2-adic | yes. Decides the first j steps (Terras). |
| `trailing_ones` = v₂(n + 1) | how many 1s end the binary form | 2-adic | yes. Counts the opening odd steps. |
| `v2` | how many times 2 divides n | 2-adic | yes |
| `popcount` | how many 1 bits in total | binary | **no** |
| `n mod 3^j`, `v3` | residue and divisibility by powers of 3 | 3-adic | partly. Decides the tree above n, see T3. |
| `digit_sum_3`, `digit_sum_10` | digit sums in base 3 and 10 | digits | **no** |
| `is_prime` | primality | multiplicative | yes, null |
| `omega`, `big_omega` | prime factors, without and with repeats | multiplicative | yes, null |
| `tau` | number of divisors | multiplicative | **no** |
| `sigma`, `abundancy` = σ(n)/n | sum of divisors, and its ratio to n | multiplicative | **no** |
| `phi`, φ(n)/n | totient | multiplicative | yes, null |
| `mobius` | +1, −1 or 0 by factor count and squarefreeness | multiplicative | **no** |
| `radical`, rad(n)/n | product of the distinct primes | multiplicative | **no** |
| `largest_prime_factor` | smoothness | multiplicative | **no** (proposed once, never run) |
| `squarefree` | no repeated prime | multiplicative | yes, null |

## B. Properties of the orbit

Computed by running n down to 1. Function: `collatz.properties.orbit_properties(n)`, batch `orbit_table(limit)`.

| Property | Plain meaning | Tried before |
|---|---|---|
| `total_steps` | steps to reach 1. Also the depth of n in the tree. | yes |
| `odd_steps`, `even_steps` | how many triplings and halvings | yes |
| `dropping_time`, `dropping_odd_steps` | steps and triplings to the first value below n | yes, the core of the project |
| `peak`, `peak_step`, `peak_ratio` = log₂(peak / n) | highest point, when it comes, how far above the start | partly (first drop only) |
| `orbit_sum`, `odd_sum`, `even_sum` | the orbit added up, in total and by parity | first drop only. The full orbit: **no**. |
| `stretch` = 2^even / (3^odd · n) | how much the +1s added up to, as a ratio | SCRUM-103 (as energy) |
| `entry_odd` | the last odd number before the final run of halvings (5, 85, 341, …) | **no** (gateways are the nearest) |
| `records` | how many times the orbit sets a new high | **no** |
| `max_alpha`, `mean_alpha` | longest and average run of halvings | partly |
| `primes_in_orbit`, `first_prime` | primes met on the way down | one open question in notebook 06 |
| `mean_big_omega`, `squarefree_share` | arithmetic of the values met on the way down | Liouville only, null |

Three of these are not independent of the others. The ledgers in [[Roadmap]] investigation P2 say exactly which.

## C. Properties of the place in the tree

Function: `collatz.tree`.

| Property | Plain meaning | Tried before |
|---|---|---|
| `depth` | level in the tree = `total_steps` | yes |
| `parent`, `children` | the next value, and the one or two values that lead here | **no** as a structure |
| `tree_address` | the route from 1 up to n, as a list of halving counts | yes, as `alpha_sequence`, never as a route |
| `tree_signature` = (depth, rank) | the level, and the position within the level counted from the smallest | **no** |
| `siblings` | other numbers with the same parent in the odd tree: n, 4n + 1, 16n + 5, … | **no** |
| `traffic` | how many starting numbers below N pass through this node | **no** (bounds exist, Krasikov–Lagarias) |
| `shape_above(k)` | the pattern of branches in the k levels above the node | **no** in the repo. Known: Applegate–Lagarias. |
| `is_leaf_odd` | odd multiple of 3: nothing odd leads here | noted in passing |

## D. Properties of pairs and sets

| Property | Plain meaning | Tried before |
|---|---|---|
| `merge_point(a, b)` | the first number both orbits reach | **no** |
| `kinship(a, b)` | depth of the merge point: how much of the road to 1 the two share | **no** |
| `tree_distance(a, b)` | steps from a to the merge point plus steps from b | **no** |
| merged-by-step-j share for n and n + δ | how often neighbours have joined | yes, on main (pair chain) |
| `seeds(N)` | numbers up to N that no other number up to N passes through | **no**. Related: pure numbers, OEIS A061641. |
| level sets, dropping sets, gateway fibres, peak classes | ways of cutting the integers into families | first three yes, peak classes **no** |
