---
tags: [collatz-tree, roadmap]
status: wave-1-done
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

## Wave 1: build the tree, build the registry, first results (this ticket) — done 2026-12-09

All eleven boxes are ticked. The one-page summary is [[Findings]].

### Track T: the tree

- [x] **T1. The Collatz tree, built and drawn.** → [[T1 The Tree and the Odd Tree]]
  - *Question.* What does the tree of all orbits look like, level by level?
  - *Measure.* Build the inverse graph from 1: every node n has the child 2n, and a second child (n − 1)/3 when n ≡ 4 mod 6. Draw it layered by depth. Count the nodes on each level.
  - *Known.* Level sizes are OEIS A005186 (1, 1, 1, 1, 1, 2, 2, 4, 4, 6, …). Their ratio is conjectured to tend to (3 + √21)/6 = 1.26376 (OEIS A176014; value given by Merlini and Sala 1999; heuristic argument by D. W. Wilson and a note by M. Sigg in A005186).
  - *News would be.* Nothing new in the counts. The news is that the project finally has the object, as a library and as pictures.
  - *Result (Known, reproduced).* Levels 0–40 match A005186 exactly. Built to level 60 (823,238 numbers on it); ten-level ratio there 1.26372 against 1.26376. `collatz/tree.py`, 41 tests.

- [x] **T2. The odd tree and the address of a number.** → [[T1 The Tree and the Odd Tree]]
  - *Question.* If only odd numbers are kept, what is the tree, and how do you write down where a number sits in it?
  - *Measure.* Odd m has the odd children (m·2^k − 1)/3 for every k that makes this a whole number. Record: which m have no children, how siblings are related, and the route from 1 to n as a list of exponents k.
  - *Known.* Odd multiples of 3 have no odd children. Siblings satisfy next = 4·previous + 1. The route is the reversed alpha sequence, and n can be rebuilt from it (Böhm–Sontacchi 1978).
  - *News would be.* A second address system for every integer, to set beside Dropping Genus and Stopping Signature: `tree_signature(n)` = (level, rank within the level).
  - *Result (Known, reproduced).* Built. Address = reversed alpha sequence, round trip exact for n ≤ 20,000. A third of the odd tree's members are multiples of 3 (0.3331 below 100,000).

- [x] **T3. Two trees: the forward trie and the backward tree.** → [[T3 Two Trees]]
  - *Question.* The dropping classes come from reading n's low bits forward. Is there a matching rule for the tree above a node?
  - *Measure.* For each node a, record the pattern of branches in the k levels above it. Test whether the pattern depends only on a mod 3^k. Count distinct patterns and the average number of branches.
  - *Known.* Yes, for the halved map: Applegate–Lagarias 1995. The average is (4/3)^k.
  - *News would be.* For this project, the picture: n mod 2^k fixes the k steps below n, and n mod 3^k fixes the k levels above n. This is the one-step version of the "dictionary read in two directions" already on main.
  - *Result (Known, verified).* Forward: k ≤ 14. Backward: k ≤ 10, average exactly (4/3)^k, distinct patterns 2, 4, 7, 12, 20, 34, 60, 108, 197, 363. Unhalved map: modulus 2 · 3^⌈k/2⌉.

- [x] **T4. Watersheds and the trunk.** → [[T4 Watersheds]]
  - *Question.* How much of the integers drains through each node? Which branches near the root carry the traffic?
  - *Measure.* For every node, the share of starting numbers up to N whose orbit passes through it. In particular the last odd number before the final halvings: 5, 85, 341, 5461, …
  - *Known.* Lower bounds on the count: for a not a multiple of 3, at least x^0.84 numbers below x pass through a, once x is large enough (Krasikov–Lagarias 2003). The repo's log-6 note found that the small "gateway" an orbit enters through explains 99% of one statistic.
  - *News would be.* Stable shares, and an explanation of their order from the residue of each node mod 3.
  - *Result (Verified).* At N = 10^7: through 5, 93.79%; through 341, 3.77%; through 85, 2.38%; steady from 10^5 (the share through 5 to three figures, the other two to two). Main already has these shares, measured near 2^27 to 2^28 (93.77%, 3.79%, 2.38%, in the comma comb note and its review); this reproduces them. The order follows from the entrance's remainder mod 3. For odd a that is not a multiple of 3, a mod 729 explains 78% of the spread of the log of its watershed (held out; the shuffled control and the moduli 512, 625, 343 score at or below 0). On the raw scale the figure averages 19% over 40 splits (13% to 25% in 39 of them).

### Track P: properties of n against properties of the orbit

- [x] **P1. The property registry.**
  - *Deliverable.* `collatz/properties.py`: every row of [[Property Catalogue]] as a function on one integer and as a batch table. Tests for each.
  - *Result.* Shipped: `n_properties` / `n_table` (18 columns), `orbit_properties` / `orbit_table` (15 columns), both ledgers, `orbit_arithmetic`, `factor_echo`. 18 tests. One million orbits in about ten seconds.

- [x] **P2. Orbit ledgers: which totals are independent.** → [[P2 Orbit Ledgers]]
  - *Question.* The orbit has a length, a count of odd steps, a sum, a sum of odd values, a peak. Which of these are fixed by the others?
  - *Measure.* Derive and test the exact identities. Two are already in hand: (sum of even values) = 4·(sum of odd values) + 2·(odd count) − 6 + 2n (the odd sum includes the final 1), and 2^(even steps) = 3^(odd steps) · n · stretch.
  - *Known.* Both are elementary telescoping. The second is the orbit formula (Böhm–Sontacchi) and the stretch is Rozier's energy.
  - *News would be.* A minimal list of independent coordinates for an orbit, so later investigations do not test the same thing twice.
  - *Result (Proved, verified to 10^6).* Both ledgers hold. Independent totals: n, odd steps, odd sum, peak. The stretch peaks at 1.2531 (n = 993): this is Roosendaal's residue, and his conjecture that 993 is the record is open.

- [x] **P3. What n captures.** → [[P3 What n Captures]]
  - *Question.* For each orbit property, how much does each description of n predict?
  - *Measure.* Shared information between every pair (description of n, orbit property), in bits, against a shuffled control. Then again after holding n mod 96 fixed, to separate real effects from the small primes 2 and 3.
  - *Known.* The last bits predict the first steps exactly. Factorization predicts nothing beyond residues. Six descriptions have never been tried: σ, τ, μ, radical, bit count, digit sums.
  - *News would be.* Any multiplicative description that keeps information after n mod 96 is held fixed. The expected answer is none.
  - *Result (Negative, with control).* None does: σ, τ, μ, φ, radical, ω, Ω, largest prime factor, primality all read 0, and a sharper test without bins agrees (52 comparisons, largest z-score 1.85; it would have seen primes taking one step more). Remainders mod 3^k read 0. Size carries far more about the whole length than anything else tested (twelve bits carry 3%): 40% of the information in the exact step count (size cut into 64 slices), through the product ledger. That is the comma comb already on main (`research/orbits-as-scales/The Comma Comb.md`), measured here as information.

### Track N: number theory along the orbit

- [x] **N1. Arithmetic of the numbers an orbit visits.** → [[N1 Arithmetic Along Orbits]]
  - *Question.* Are the numbers met along an orbit ordinary, arithmetically? Notebook 06 asked this about primes and never answered it.
  - *Measure.* Along orbits: share of primes, number of prime factors, share of squarefree values, how often each small prime divides a visited value. Compare with random numbers of the same size that are odd and not divisible by 3.
  - *Known.* After the first odd step no visited value is divisible by 3. OEIS A078350 counts primes per orbit.
  - *News would be.* Any departure from the "odd, coprime to 3, otherwise random" baseline.
  - *Result.* The crowd is ordinary (Negative, matched control; no difference above 1.6 standard errors). But a prime factor of n is erased at the next odd step and then echoes with exact chances (Proved; 5 returns two steps on with chance 8/15), and a prime is followed by a prime 0.8802 times as often as chance (Heuristic, measured 0.884 ± 0.003).

### Track S: orbits as sets

- [x] **S1. Kinship: where two orbits join.** → [[S1 Kinship]]
  - *Question.* Any two orbits meet and then travel together. Where, and what family structure does that give the integers?
  - *Measure.* `merge_point`, `kinship` (depth of the merge point) and `tree_distance` for arbitrary pairs. The kinship table for 1…256. Kinship of n with n + 1, with 2n, 3n and 4n + 1, with its own divisors, each against a size-matched control.
  - *Known.* Neighbours: Garner 1985, and the pair chain on main. Multipliers: the consonance profile on main.
  - *News would be.* For this project, the merge point as an object and the tree distance as a metric. A composite closer to its own factors than to a control would be news. The expected answer is no.
  - *Result.* Close in the tree: 2a (distance 1), 4a + 1 (distance 4), a + 1 (30% merge within ten steps) and 3a (9% merge within ten steps; 6a, 9a and 27a inherit it). The kinship of a and 3a was already on main (the pair chain of m and 3m, first merge at m ≡ 23 mod 32); added here are the tree-distance measurement and the three meeting values in plain steps (a ≡ 23 mod 32, 15 mod 64, 59 mod 128). Not close, to within one step in a hundred: 5a, 7a, 11a, 13a. Below that level there are small differences in shared road (`s1_controls.py`): for 5a and 11a the sign flips between a control matched to 5% in size and one matched to 0.1%; 13a shares slightly more road than either control; 7a shows almost nothing. Unexplained, see S7; main's comma comb note met the same control problem for 5 and 7. Against a stranger at the same distance from a, the remainder mod 729 adds nothing that shows, and the last ten bits add a fraction of one level (sign supported, size not pinned down). 48.9% of n in 1M–2M share their step count with n + 1.

- [x] **S2. Seeds: the smallest set of starting points that covers 1…N.** → [[S2 Seeds]]
  - *Question.* Which numbers up to N are not on the orbit of any other number up to N?
  - *Measure.* The seed set, its density, its residues mod 6, and how the density is built up.
  - *Known.* Pure numbers (not on the orbit of any smaller number): OEIS A061641, density about 1/3 + 0.099 (Noe, numerical), Shaw 2006. Seeds are the stricter two-sided version.
  - *News would be.* A stable density and a derivation of it.
  - *Result.* Density 0.1900 to four figures at every N from 10^6 to 4 × 10^6 (0.18997 to 0.19002); 0.190 from 10^5 (Verified). Bounds 1/6 ≤ density ≤ 5/24 and the full structure of the seed set (Proved). Pure-number density 0.4323 against OEIS's 0.4327. An exact expression for 0.1900 is open.

### Track V: seeing it

- [x] **V1. An interactive tree explorer.** → [[V1 Explorer]]
  - *Deliverable.* One self-contained HTML page in this vault: the tree with pan and zoom, a switch between the full tree and the odd tree, colouring by any catalogue property, and the orbit and properties of a clicked number.
  - *Result.* `explorer.html`, built by `scripts/collatz_tree/build_explorer.py`. Six colourings, search with route, table view, light and dark, phone layout.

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
- [ ] **N3. The echo, further.** N1 found exact chances for a prime factor to return. Does the walk mod p match the mod-p operator from SCRUM-30? (The kinship of a and 3a needs no new explanation: it is the pair chain on main.)
- [ ] **S6. The seed constant.** An exact expression for 0.1900 as a sum over conditions on n mod 3^k (S2).
- [ ] **S7. Size ratio and shared road.** S1 found that a stranger within 5% of a number's size and one within 0.1% give different answers below one step in a hundred, by an amount and a sign that depend on the multiplier (5a and 11a go opposite ways). Map the merge depth of a and b against the ratio b/a at fine resolution. Start from the section "Two numbers an interval apart" of `The Comma Comb.md` on main, which met the same problem with a stand-in control and found one cause (m and p·m share their low binary digits), and from `The Consonance Profile.md`, which ties step counts to the size ratio through the product ledger. Test whether either accounts for the signs. Also unexplained: a + 729 against its wide stranger in the first window, and why sharing the last ten bits adds shared road.
- [ ] **P5. The lattice of step counts.** Largely done on main: `research/orbits-as-scales/The Comma Comb.md` gives the step counts possible at each size (20.5% of halved-step counts, gaps 3, 5 and 8) and checks them below 2^28. What is left: how the stretch is distributed inside its range 1 to 1.2532, and bringing the comb into `collatz/` beside the ledgers (P2, P3).

## Wave 3: controls and neighbours

- [ ] **C1. The 3x − 1 forest.** Three roots instead of one. Every wave 1 statistic that depends only on local rules should come out the same. Any that differs is about the global structure.
- [ ] **C2. The 5x + 1 forest.** Orbits that appear to escape. What does a tree look like when most numbers are not in it?
- [ ] **C3. Local limit.** The tree seen from a typical node, as proposed on the SCRUM-30 branch.
