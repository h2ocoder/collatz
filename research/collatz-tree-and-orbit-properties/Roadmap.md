---
tags: [collatz-tree, roadmap]
status: draft
created: 2026-12-09
jira: SCRUM-106
---

# Roadmap: investigations into the Collatz tree and orbit properties

**Question.** Given what [[Inventory]] shows is already done, which investigations come next, in what order, and what would each one have to show to count as news?

**How to use this board.** Each investigation has a box. `[ ]` planned, `[~]` running, `[x]` done with a note linked. A finished investigation states its result with a label: Proved, Verified, Negative, Known. Numbers marked *probe* come from quick planning runs and are replaced by the real result when the box is ticked.

**Ground rules, carried over from the project's audits.**

- Cite prior art, do not re-claim it. The tree has a large literature.
- A null result is a result. Most arithmetic comparisons so far have been null, and the reason is understood (2-adic against odd-adic, independent by the Chinese remainder theorem).
- Nothing here is a proof step. A tree drawn to depth 40 says nothing about depth 10^6.
- Every structural claim gets a control: a shuffled copy, a size-matched random set, or the 3x − 1 map, where the same local rules hold and the conjecture is false.

## Wave 1: build the tree, build the registry, first results (this ticket)

### Track T: the tree

- [ ] **T1. The Collatz tree, built and drawn.**
  - *Question.* What does the tree of all orbits look like, level by level?
  - *Measure.* Build the inverse graph from 1: every node n has the child 2n, and a second child (n − 1)/3 when n ≡ 4 mod 6. Draw it layered by depth. Count the nodes on each level.
  - *Known.* Level sizes are OEIS A005186 (1, 1, 1, 1, 1, 2, 2, 4, 4, 6, …). Their ratio tends to (3 + √21)/6 = 1.26376 (Merlini–Sala 1999, heuristic).
  - *News would be.* Nothing new in the counts. The news is that the project finally has the object, as a library and as pictures.
  - *Probe.* Levels 0–40 match A005186 exactly. Ratio at level 40: 1.2610.

- [ ] **T2. The odd tree and the address of a number.**
  - *Question.* If only odd numbers are kept, what is the tree, and how do you write down where a number sits in it?
  - *Measure.* Odd m has the odd children (m·2^k − 1)/3 for every k that makes this a whole number. Record: which m have no children, how siblings are related, and the route from 1 to n as a list of exponents k.
  - *Known.* Odd multiples of 3 have no odd children. Siblings satisfy next = 4·previous + 1. The route is the reversed alpha sequence, and n can be rebuilt from it (Böhm–Sontacchi 1978).
  - *News would be.* A second address system for every integer, to set beside Dropping Genus and Stopping Signature: `tree_signature(n)` = (level, rank within the level).

- [ ] **T3. Two trees: the forward trie and the backward tree.**
  - *Question.* The dropping classes come from reading n's low bits forward. Is there a matching rule for the tree above a node?
  - *Measure.* For each node a, record the pattern of branches in the k levels above it. Test whether the pattern depends only on a mod 3^k. Count distinct patterns and the average number of branches.
  - *Known.* Yes, for the halved map: Applegate–Lagarias 1995. The average is (4/3)^k.
  - *News would be.* For this project, the picture: n mod 2^k fixes the k steps below n, and n mod 3^k fixes the k levels above n. This is the one-step version of the "dictionary read in two directions" already on main.
  - *Probe.* Confirmed for k ≤ 6, average exactly (4/3)^k, distinct patterns 2, 4, 7, 12, 20, 34.

- [ ] **T4. Watersheds and the trunk.**
  - *Question.* How much of the integers drains through each node? Which branches near the root carry the traffic?
  - *Measure.* For every node, the share of starting numbers up to N whose orbit passes through it. In particular the last odd number before the final halvings: 5, 85, 341, 5461, …
  - *Known.* Lower bounds on the count: at least x^0.84 (Krasikov–Lagarias 2003). The repo's log-6 note found that the small "gateway" an orbit enters through explains 99% of one statistic.
  - *News would be.* Stable shares, and an explanation of their order from the residue of each node mod 3.
  - *Probe.* Through 5: 93.7%. Through 341: 3.8%. Through 85: 2.4%.

### Track P: properties of n against properties of the orbit

- [ ] **P1. The property registry.**
  - *Deliverable.* `collatz/properties.py`: every row of [[Property Catalogue]] as a function on one integer and as a batch table. Tests for each.

- [ ] **P2. Orbit ledgers: which totals are independent.**
  - *Question.* The orbit has a length, a count of odd steps, a sum, a sum of odd values, a peak. Which of these are fixed by the others?
  - *Measure.* Derive and test the exact identities. Two are already in hand: (sum of even values) = 4·(sum of odd values) + 2·(odd count) − 8 + 2n, and 2^(even steps) = 3^(odd steps) · n · stretch.
  - *Known.* Both are elementary telescoping. The second is the orbit formula (Böhm–Sontacchi) and the stretch is Rozier's energy.
  - *News would be.* A minimal list of independent coordinates for an orbit, so later investigations do not test the same thing twice.
  - *Probe.* The sum identity holds for every n ≤ 20,000.

- [ ] **P3. What n captures.**
  - *Question.* For each orbit property, how much does each description of n predict?
  - *Measure.* Shared information between every pair (description of n, orbit property), in bits, against a shuffled control. Then again after holding n mod 96 fixed, to separate real effects from the small primes 2 and 3.
  - *Known.* The last bits predict the first steps exactly. Factorization predicts nothing beyond residues. Six descriptions have never been tried: σ, τ, μ, radical, bit count, digit sums.
  - *News would be.* Any multiplicative description that keeps information after n mod 96 is held fixed. The expected answer is none.

### Track N: number theory along the orbit

- [ ] **N1. Arithmetic of the numbers an orbit visits.**
  - *Question.* Are the numbers met along an orbit ordinary, arithmetically? Notebook 06 asked this about primes and never answered it.
  - *Measure.* Along orbits: share of primes, number of prime factors, share of squarefree values, how often each small prime divides a visited value. Compare with random numbers of the same size that are odd and not divisible by 3.
  - *Known.* After the first odd step no visited value is divisible by 3. OEIS A078350 counts primes per orbit.
  - *News would be.* Any departure from the "odd, coprime to 3, otherwise random" baseline.
  - *Probe.* Primes among odd visited values run at 3.04 / ln(m). The baseline predicts 3.

### Track S: orbits as sets

- [ ] **S1. Kinship: where two orbits join.**
  - *Question.* Any two orbits meet and then travel together. Where, and what family structure does that give the integers?
  - *Measure.* `merge_point`, `kinship` (depth of the merge point) and `tree_distance` for arbitrary pairs. The kinship table for 1…256. Kinship of n with n + 1, with 2n, 3n and 4n + 1, with its own divisors, each against a size-matched control.
  - *Known.* Neighbours: Garner 1985, and the pair chain on main. Multipliers: the consonance profile on main.
  - *News would be.* For this project, the merge point as an object and the tree distance as a metric. A composite closer to its own factors than to a control would be news. The expected answer is no.
  - *Probe.* 43% of n in [1000, 21000) have the same total stopping time as n + 1. Mean merge depth of pq with p: 21.7, against 22.0 for a control.

- [ ] **S2. Seeds: the smallest set of starting points that covers 1…N.**
  - *Question.* Which numbers up to N are not on the orbit of any other number up to N?
  - *Measure.* The seed set, its density, its residues mod 6, and how the density is built up.
  - *Known.* Pure numbers (not on the orbit of any smaller number): OEIS A061641, density about 1/3 + 0.099 (Noe, numerical), Shaw 2006. Seeds are the stricter two-sided version.
  - *News would be.* A stable density and a derivation of it.
  - *Probe.* Density 0.19001 at N = 10^6, which is 1/6 + 0.02334. Seeds fall only in the classes 0, 1 and 3 mod 6.

### Track V: seeing it

- [ ] **V1. An interactive tree explorer.**
  - *Deliverable.* One self-contained HTML page in this vault: the tree with pan and zoom, a switch between the full tree and the odd tree, colouring by any catalogue property, and the orbit and properties of a clicked number.

## Wave 2: planned, not in this ticket

- [ ] **T5. River statistics.** Strahler order and bifurcation ratios of the tree, the measures used for river networks.
- [ ] **T6. The pattern count.** Identify the sequence of distinct branch patterns from T3 (2, 4, 7, 12, 20, 34, …).
- [ ] **T7. Level arithmetic.** For each level: smallest and largest member, sum of reciprocals, share of primes. One Dirichlet series per level.
- [ ] **T8. The tree as a substitution system.** Proposed in the Nested Dropping Sets note on main and never built.
- [ ] **P4. The leftover.** After removing what size predicts, is the remaining spread of total stopping time and peak the bell curve that the random-walk models predict?
- [ ] **N2. Relatives.** Which simple operations on n move it a bounded distance in the tree? Known cases: 2n (distance 1), 4n + 1 for odd n (same parent in the odd tree).
- [ ] **S3. Peak classes.** Numbers sharing the same highest point, such as the 9232 family of 27.
- [ ] **S4. A merge kernel.** The exact share of pairs (n, n + g) with equal total stopping time, asked as open question 6 in the prime-gaps vault.
- [ ] **S5. Kinship as an embedding.** Use the kinship table as a similarity matrix and compare with the lenses in `collatz/embeddings`.
- [ ] **V2. A tree page on the site.** Needs a branch cut from main.

## Wave 3: controls and neighbours

- [ ] **C1. The 3x − 1 forest.** Three roots instead of one. Every wave 1 statistic that depends only on local rules should come out the same. Any that differs is about the global structure.
- [ ] **C2. The 5x + 1 forest.** Orbits that appear to escape. What does a tree look like when most numbers are not in it?
- [ ] **C3. Local limit.** The tree seen from a typical node, as proposed on the SCRUM-30 branch.
