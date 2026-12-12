# Thread 1: digitised lattice rotations as a rational-approximation machine for the noble polyhedra

This directory holds the 2026-10-03 run of thread 1. There were five build items:

- **A** field census of the noble polyhedra, plus the static approximant ladders (`fields_ladder.py`)
- **B** dynamics of digitised icosian rotations on Z^3 (`dynamics_ladder.py`)
- **C** the exact icosahedral module Z^6 (`module6d.py`)
- **D** resonance rules on Z[zeta5] (`cyclotomic5.py`)
- **E** a literature audit (`prior_art.py`)

An independent skeptic re-ran every top finding (`verify_*.py`). Where a skeptic corrected, strengthened or refuted a build claim, this file records the skeptic's version. Section 9 lists every such change.

**Sources of numbers.** Every number below comes from a `.log` or `.json` in this directory, written in this session. The census input is Hill 2026, arXiv 2607.28711: 146 nonprismatic noble polyhedra on 104 vertex orbits, rebuilt by `scripts/noble/item1_facetings.py`.

**Labels.**
- Status: **established**, **suggestive**, **open** or **refuted**.
- Relation to known work: **instantiates**, **analogous** or **unrelated**.
- "Not found" means not found in the brief searches recorded in `prior_art.json`. It does not mean the result is absent from the literature.

**Scope.** Nothing here bears on the Collatz conjecture or on RH.

## Conventions

- phi = (1+sqrt5)/2. F_1 = F_2 = 1.
- **Rung n** means the substitution phi -> F_{n+1}/F_n: rung 1 is 1/1, rung 2 is 2/1, rung 3 is 3/2, and so on.
- **V_n** = cyclic permutations of (0, ±F_n, ±F_{n+1}). This is Hill's frame and the frame of `dynamics_ladder` and `module6d`. V_1 is the cuboctahedron.
- **V'_n** = cyclic(0, ±F_{n+1}, ±F_n), the mirror image of V_n.
- **D_n** = (±F_n)^3 ∪ cyclic(0, ±F_{n+1}, ±F_{n-1}).
- **Ico** = cyclic(0,±1,±phi). **Dod** = (±1)^3 ∪ cyclic(0,±phi,±phi^-1). The dodecahedron with the other chirality, cyclic(0,±phi^-1,±phi), is the mirror one: only the 12 rotations of T preserve it.
- **f_q(v)** = round(R_q v) on Z^3, where R_q : v -> q v qbar / N(q) for an integer quaternion q. This is the `lattice_3d` map, which is exactly the digitised rotation of Pluta, Romon, Kenmochi and Passat (CTIC 2016).
- **Lattice part** of a polyhedron P = Gamma(P) ∩ O_h. It is T_h (order 24) for *532 polyhedra, T (12) for chiral 532 polyhedra, O_h (48) for *432 polyhedra and O (24) for 432 polyhedra.
- **psi_sg** = the supergolden ratio, the real root of x^3 - x^2 - 1.

## Frame correction (applies throughout)

**Where the lattice_3d cycle lives.** `lattice_3d`'s digital 5-cycle is [(-2,1,0), (0,-2,1), (-1,0,-2), (-1,0,2), (0,-2,-1)]. It occurs for q = (2,4,3,0) (N = 29) and q = (2,5,4,0) (N = 45). It lies in cyclic(±2,±1,0) = V'_2. That set is literally the coordinate list Wikipedia and MathWorld give for Jessen's icosahedron, and it is the x = 1 member of Koca et al.'s ladder.

**The project label names the mirror set.** The project label "cyclic permutations of (0,±1,±2)" names V_2, the mirror image. V_2 and V'_2 are disjoint (they share 0 points). Exactly 24 elements of O_h map one onto the other, with determinants of both signs; examples are the swap x<->y and a 90-degree turn about z.

**Why nothing numerical changes.** `lattice_3d.phi_substitution` only tests sorted |coordinates|, so it cannot tell the two sets apart. Both become the regular icosahedron under 2 -> phi. Sources: `verify_prior-art_0.log`, `verify_prior-art_1.log`, `dynamics_ladder.log` (b).

---

## 1. The question and the answer

**Question.** Do lattice Collatz-type maps, meaning digitised rotations (the "resonance rules"), act as a rational-approximation machine for the noble polyhedra? That is, is there a ladder of rational approximants that converges to them (phi -> F_{n+1}/F_n, sqrt2 -> Pell convergents), with the rungs realised by cycles? And is there an exact version in a higher-rank lattice (Z[phi]^3 = Z^6; Z[zeta5] = Z^4), extending the family Z[i] (4 units), Z[w] (6 units)?

**Answer.** Yes, in a limited form, and the mechanism is the textbook quasicrystal one: the substitution phi -> F_{n+1}/F_n, read off the 6D cut-and-project picture.

1. **Static ladders.** 45 of Hill's 146 noble polyhedra have coordinate-module rank 2, and each admits a one-parameter integer ladder: 41 Fibonacci, 3 Pell, and 1 continued-fraction ladder for tO-1.1, whose parameter is the cubic number psi_sg^2.
   - Every defect decays geometrically, by phi^-2 per Fibonacci rung and (1+sqrt2)^-2 per Pell rung.
   - No rung of any ladder is noble in Hill's sense. Six ladders are skew-noble at every rung: vertex- and face-transitive, with skew faces.
2. **Dynamics.** For each icosahedral rotation u = A + phi B, the rung quaternion Q_n = 2(F_n A + F_{n+1} B) gives a digitised rotation f_{Q_n} that permutes V_n (12 points) and D_n (20 points) exactly as the true rotation permutes Ico and Dod.
   - This holds for every n >= 3. It is **proved**: the maximum error is exactly F_{n+1}/(2F_n^2 + (-1)^n), which is below 1/2 from n = 3 on.
   - The generated permutation group is A5.
   - The cycles of these maps are the approximant faces. Hill's construction G(F) then recovers, combinatorially, the four 12-vertex noble polyhedra, the dodecahedron, the great stellated dodecahedron and the compound of five tetrahedra. None of these is Hill-noble on the lattice.
   - Within norm N <= 600 (N <= 700 for n = 10..12), the smallest digital realisations are always O_h-conjugates of rung quaternions.
3. **The exact version** exists and is the standard cut-and-project picture.
   - The 44 polyhedra with coordinates in Q(phi) (41 icosahedral, plus T-1, O-1 and C-1) are G6(F) for single orbits of Z^6, on which I_h acts by signed permutations.
   - The Fibonacci ladder is the tilt of E_par toward a rational 3-space. The tilt angle shrinks by phi^2 per rung.
   - `lattice_3d`'s skew pentagram is the n = 2 tilted shadow of an exact 5-cycle of D(C5^2).
   - Faces are exact cycles of the module only for the 8 regular noble polyhedra other than the cube.
4. **The next member of the Z[i], Z[w] family** is Z[zeta5] = Z^4.
   - There the resonance rule has exact pentagon/pentagram cycles. This is trivial, by unit equivariance.
   - The unit phi enters as a change of rounding metric.
   - The 2D winding law becomes a small-drift regime statement rather than an exact law.

**What is prior art and what was not found.** Almost all of this instantiates known constructions: Elser-Henley approximants, Baez/Elkies-Dolan 2006, Goucher 2013, Koca et al. 2016, Duneau-Katz, Al-Siyabi-Koca-Koca and Kouptsov-Lowenstein-Vivaldi. Not found in the literature:
- the exact action of the rounded rung quaternions and the N_min staircase (elementary);
- ladders at the level of noble facetings, with rates;
- digitised non-icosahedral rotations of Z^6.

---

## 2. Field census of the 146   (`fields_ladder.py` section A; skeptics `verify_fields-ladder_0`, `_0_exact`, `_1`)

**Definitions.**
- **F** = Q(all ratios of vertex coordinates), computed in Hill's frame. F is well defined in any frame where the reflection group is Q(sqrt5)-rational (icosahedral) or rational (octahedral).
- Icosahedral orbits: F = Q(sqrt5, a, b).
- Octahedral orbits: F = Q(a/sqrt2, b), or Q(a) for tO. For sC and gC, a itself is not in F.

**How it was computed.** Factorisation over Q(sqrt5) is exact (sympy). Degrees come from a PSLQ tower at 500 digits.

**How the skeptic checked it.**
- An independent primitive-element PSLQ at 1500 digits, with minimal polynomials proved irreducible exactly, agrees in 104/104 orbits.
- Exact resultant lower bounds equal the claimed degree in all 101 parameterised orbits.
- Upper bounds are exact for every icosahedral orbit. For the 9 two-parameter octahedral orbits, the upper bound rests on PSLQ at 500 digits or more.

**Established.** This is a derived computation on Hill's Appendix B. It is known-method-new-instance; Hill does not tabulate vertex-set fields.

| field F of the vertex set | polyhedra | which |
|---|---|---|
| Q | 3 | T-1, O-1, C-1 |
| Q(sqrt2) | 3 | tC-1.1, rC-1.1, sC-3.1 (chiral snub-cube orbit) |
| Q(sqrt5) = Q(phi) | 41 | I-1..4, ID-1..6, D-1..7, tI-3.1/3.2, tI-5.1..5.7, tI-6.1, tD-2.1, tD-4.1, rD-2.1, rD-5.1..5.7, sD-19.1, gD-22.1, gD-23.1, gD-27.1 |
| cubic over Q | 6 | tO-1.1, sC-1.1, sC-5.1, sC-6.1, sC-6.2, gC-3.1 |
| quadratic over Q(sqrt5) | 37 | Q(sqrt5,sqrt2) (V4): 12; Q(sqrt5,sqrt17) (V4, gD-8, gD-18): 2; non-Galois D4 quartic (sqrt5 its only quadratic subfield): 23; no C4 |
| cubic over Q(sqrt5) | 15 | sD-5.1/5.2/5.3, sD-6.1, sD-8.1, sD-13.1, sD-15.1, sD-16.1, sD-22.1, sD-24.1, sD-25.1/25.2/25.3, sD-26.1, sD-27.1 |
| higher | 41 | octahedral quartic 2, octahedral quintic 2; degree 4/5/6 over Q(sqrt5): 13/10/14 |

In the Q(phi) row, tI-5.6 is the polyhedron that `item1_facetings` lists as "UNMATCHED". It is {6,6} with symmetry 532, not the {5,5} printed in Hill's table.

**Field degrees.** [F:Q] distribution: {1: 3, 2: 44, 3: 6, 4: 39, 5: 2, 6: 15, 8: 13, 10: 10, 12: 14}.

**Coordinate-module rank.** r = dim_Q span{all vertex coordinates}. It is invariant under GL3(Q) frame changes and real scaling, but not under arbitrary rotations.
- For icosahedral orbits, r = 2·dim_{Q(phi)} span{1, a, b}, which is 2, 4 or 6.
- Counts: r = 1: 3; r = 2: 45; r = 3: 9; r = 4: 37; r = 6: 52.
- By family: icosahedral 41/37/52 (r = 2/4/6); octahedral 2/4/9 (r = 1/2/3); tetrahedral 1 (r = 1).
- The skeptic confirmed this numerically on all vertex coordinates at 160 digits, and with an exact algebraic certificate, in 104/104 orbits.
- r <= [F:Q] always. The two differ for 42 polyhedra, but only for tO-1.1 does that change whether a one-parameter ladder exists. For tO-1.1, p/(p_z - p_y) = (0, a, 1+a) exactly, with a cubic.

**Corrections to the build wording.** These are recorded as established.

1. **Substitution approximants are only a subclass.** "Substitution" approximants are coordinatewise Q-linear maps from the coordinate span to Q. They keep every Q-linear relation among the coordinates and form an (r-1)-parameter family. They are a proper subclass of all rational placements equivariant under the lattice part. In 89/104 orbits the general equivariant placements have more freedom. Examples:

   | orbit | dimension of all lattice-part-equivariant placements | r (dimension of the substitution family) |
   |---|---|---|
   | D | 3 | 2 |
   | ID | 4 | 2 |
   | tI-3, tI-5 | 8 | 2 |
   | gD-22, sD-19 | 15 | 2 |

   Projectively, subtract 1: the dodecahedron has 2 parameters against 1. So "r - 1 parameters" counts the substitution family only.
2. **One exception to "b lies in Q(sqrt5)(a)".** That statement holds in 66 of the 67 two-parameter icosahedral orbits that carry polyhedra. The exception is sD-18, where a = 1 and b is quadratic over Q(sqrt5), so F = Q(sqrt5, sqrt2). The tally is unaffected.
3. **Three conditional rows: sD-3.1, sD-16.1, gD-15.1.** Their fields (degrees 8, 6 and 8) assume Hill's printed polynomials are correct, because the printed approximations are copy errors:
   - sD-3's b is a copy of sD-1's b.
   - sD-16's b lies off its own polynomial.
   - gD-15's a is a copy of gD-14's a, and its a-polynomial equals gD-16's.

   The roots actually used are the forced positive roots, and they reproduce Hill's combinatorial types.
4. **Z[phi]^3 is not itself the icosahedral module in Hill's frame.** A 5-fold rotation sends (1,0,0) to ((phi-1)/2, -phi/2, 1/2). The I-invariant module spanned by the 12 icosahedron vertices has Smith invariants [1,1,1,2,2,2], so it has index 8 in Z[phi]^3. The correct statement: the Q-span is Q(phi)^3 = Q^6, and the integral icosahedral modules are I-invariant rank-6 lattices commensurate with Z[phi]^3.

**Named cubic parameters** (sympy `minimal_polynomial`, `fields_ladder.log` G; Hill does not give these identifications):

| parameter | polynomial | discriminant | value | identified as |
|---|---|---|---|---|
| tO-1 a | a^3 - a^2 - 2a - 1 | -31 | 2.147899035705 | psi_sg^2 |
| gC-3 b | b^3 - b^2 - 1 | -31 | 1.465571231877 | psi_sg (Hill's dual of tO-1) |
| sC-5 b | b^3 + b^2 + b - 1 | -44 | 0.543689012692 | 1/tribonacci |
| sD-22 (a, b) | a^3 - a - 1; b^3 + b^2 - 1 | -23 | 1.324717957245, 0.754877666247 | (plastic rho, 1/rho) |
| sC-1 b, sC-6 b | b^3 - b^2 + 3b - 1; b^3 - 2b - 2 | -76 | 0.3611, 1.7693 | not identified |

**Side check on orbit locations** (`prior_art_fieldcheck.py`; a different quantity from the vertex field). Hill's Table 10 has 21 one-parameter icosahedral orbit locations a:
- 2 are rational;
- 5 lie in Q(sqrt5): tI-3, tI-5, tI-6, tD-4, rD-2;
- 2 lie in Q(sqrt2): rD-3 (a = 1/sqrt2) and rD-8 (a = 1 + sqrt2);
- 2 lie in Q(sqrt2, sqrt5): tI-1 and rD-1;
- 10 lie in quartic fields containing sqrt5.

An exact test shows the rD-3 and rD-8 vertex sets have squared-distance ratios outside Q(sqrt5): 116 of 120 (X, Y) pairs are not proportional, against 0 for the control rD-5. So they are not similar to any point set in Q(sqrt5)^3. This is consistent with the census, where rD-3.1 has field Q(sqrt5, sqrt2) and r = 4.

**Independent cross-check.** `module6d` (b)(ii), running PSLQ at 60 digits, finds 18 of Hill's 105 vertex orbits defined over Q(phi): T, O, C, CO, I, ID, D, tI-3, tI-5, tI-6, tD-2, tD-4, rD-2, rD-5, sD-19, gD-22, gD-23, gD-27. That is fields_ladder's 17 plus CO, which carries no noble polyhedron. These 18 orbits carry 44 polyhedra: the 41 above plus T-1, O-1 and C-1.

---

## 3. The approximant ladders   (`fields_ladder.py` sections B, B', C, D, E)

### 3.1 Construction (established)

**The substitution.** For r = 2, a coordinate x + y·phi is mapped to x·F_n + y·F_{n+1}, and the result is made primitive. The rung is fixed by a unit normalisation: the coordinates generate the unit ideal of Z[phi], and the unit is chosen to minimise the height. The ladder is canonical up to a shift of rung:
- phi·V at rung n equals V at rung n+1, with identical integer coordinates.
- The Lucas ladder of V equals the Fibonacci ladder of sqrt5·V.

Both identities were checked for n = 1..12 on I-1 (`fields_ladder.log` C). The Pell ladders use sqrt2 -> P_{n+1}/P_n in the same way.

**Symmetry.** The lattice part acts at every rung with exactly the permutations of the limit, checked in exact integer arithmetic. No rung has any symmetry beyond the lattice part.

**The single-orbit premise is refuted.** The premise "the rung vertex set is one orbit of the lattice part" holds for only 7 of the 44 ladders (I-1..I-4, tC-1.1, rC-1.1, sC-3.1). The other vertex sets split into several lattice-part orbits, with sizes 6+24, 12+8, 12+4+4, 12+24+24, 12×5 or 24×5 (see the table in 3.4).

### 3.2 Rates (established; instantiates the standard approximant rate)

Fits are over n = 6..14, 14 rungs per ladder. The reference values are phi^-2 = 0.381966 and (1+sqrt2)^-2 = 0.171573.

| defect | ladders | lambda range | median |
|---|---|---|---|
| planarity, Fibonacci | 33 | [0.38197, 0.38208] | 0.38202 |
| isohedrality, Fibonacci | 37 | [0.38196, 0.38206] | 0.38201 |
| isogonality, Fibonacci | 37 | [0.38199, 0.38206] | 0.38201 |
| approximation error, Fibonacci | 41 | 0.38190 | 0.38190 |
| planarity / isohedrality / isogonality, Lucas | 33 / 37 / 37 | [0.38196, 0.38208] | 0.38201-0.38203 |
| planarity and approximation error, Pell | 3 | 0.17157 | 0.17157 |

**Defects are linear in the approximation error.** At n = 14, the planarity defect divided by |q_n - phi| has median 0.255 and range [0.132, 0.503] over 33 skew ladders.

**Fibonacci versus Lucas.** At n = 14, defect·H^2 has median 0.921 for Fibonacci and 4.606 for Lucas, where H is the largest integer coordinate. The factor 5 is the ratio of the Hurwitz constants of Fibonacci and Lucas ratios.

**The classical constants** (`prior_art.log`):
- |phi - F_{n+1}/F_n|·F_n^2 = 0.4472135955000073 at F_n = 1346269, against the limit 1/sqrt5.
- The Pell analogue is 0.3535533905932738 = 1/(2 sqrt2).
- On the 12-point ladder, relative edge spread × (smaller coordinate)^2 tends to 1/4: it is 0.250000 at smaller coordinate 75025 (`verify_prior-art_0.log`).

### 3.3 Which rungs are honest polyhedra (established)

**The planarity lemma.** For a given face, each 3×3 determinant is a polynomial in q of degree at most 3 that vanishes at phi, so it is divisible by q^2 - q - 1. Hence a face is planar either at every rational rung or at at most one rung. All 2140 faces obey this: each is planar at 14/14 rungs or at most 1/14. The argument is an elementary degree count, treated here as routine.

**Planar at every rung:**
- all 580 triangles;
- 144 non-triangular faces: 96 with a rational limit normal, plus 48 quadrilaterals with irrational normals;
- additionally, 24 quadrilaterals are planar at exactly one rung.
- Every one of the 600 pentagon and pentagram faces across the 44 ladders is planar at 0 of 14 rungs.

A rank-2 lift or a rational normal is therefore a sufficient condition for planarity, not a necessary one.

**Ladders with every face planar at every rung:** exactly the 8 triangle-faced ones, I-1, I-4, ID-2, ID-4, ID-6, D-2, D-5 and D-7. They are non-degenerate from rung 1 (I-4), rung 2 (I-1, ID-6, D-7) or rung 3 (ID-2, ID-4, D-2, D-5).

**Hill-noble rungs (non-degenerate, planar, vertex- and face-transitive): none, in any ladder.** This is consistent with Hill's completeness theorem: a T_h-noble planar ladder would give infinitely many nonprismatic noble polyhedra. That argument relies on Hill's theorem, which was not re-proved here.

**Skew-noble at every rung:** GD I-2 (n = 1..14), SSD I-3 (n = 1..14), tC-1.1 (n = 2..14), rC-1.1 (n = 1..14), sC-3.1 (n = 1..14), and the tO-1.1 continued-fraction ladder (k = 1..11). These are exactly the ladders whose lattice part is transitive on both vertices and faces. The great icosahedron and icosahedron rungs are planar and isogonal but never isohedral: their faces fall into 8 + 12 orbits.

### 3.4 The ladder table (41 Fibonacci + 3 Pell + 1 continued-fraction)

In this table, "faces planar at all rungs" counts faces planar at every rung out of F. All 44 Fibonacci/Pell ladders have Hill-noble rungs: none.

| ladder(s) | {p,q} | V / F | lattice part | lattice V-orbits / F-orbits | faces planar at all rungs | skew-noble rungs |
|---|---|---|---|---|---|---|
| I-1 icosahedron, I-4 great icosahedron | {3,5} | 12 / 20 | T_h | [12] / [12, 8] | 20/20 | none (not isohedral) |
| I-2 GD {5,5/2}, I-3 SSD {5/2,5} | {5,5} | 12 / 12 | T_h | [12] / [12] | 0/12 | n = 1..14 |
| D-1 dodecahedron, D-6 great stellated dodecahedron | {5,3} | 20 / 12 | T_h | [12, 8] / [12] | 0/12 | none (2 vertex orbits) |
| D-2, D-7 | {3,9} | 20 / 60 | T_h | [12, 8] / 3 orbits | 60/60 | none |
| D-5 (chiral) | {3,9} | 20 / 60 | T | [12, 4, 4] / 5 × 12 | 60/60 | none |
| D-3, D-4 | {6,6}, {4,12} | 20 / 20, 20 / 60 | T_h | [12, 8] | 8/20, 36/60 | none |
| ID-2, ID-4, ID-6 | {3,12} | 30 / 120 | T_h | [6, 24] / 5 × 24 | 120/120 | none |
| ID-1, ID-3, ID-5 | {4,8} | 30 / 60 | T_h | [6, 24] / [24, 24, 12] | 12/60 | none |
| 60-vertex *532: tI-3.1, tI-3.2, tI-5.1, tI-5.2, tI-5.7, tI-6.1, tD-2.1, tD-4.1, rD-2.1, rD-5.1, rD-5.2, rD-5.3 (12) | {8,4}, {6,6}, {9,3}, {5,5} | 60 / 20-60 | T_h | [12, 24, 24] or [24, 24, 12] | 6/30, 8/20 or 0 | none |
| 60-vertex 532: tI-5.3, tI-5.4, tI-5.5, tI-5.6, rD-5.4, rD-5.5, rD-5.6, rD-5.7, sD-19.1 (9) | {5,5}, {6,6} | 60 / 60 | T | 5 × 12 / 5 × 12 | sD-19.1 12/60, rest 0 | none |
| gD-22.1, gD-23.1, gD-27.1 | {12,3} | 120 / 30 | T_h | 5 × 24 / [24, 6] | 6/30 | none |
| tC-1.1 (Pell) | {5,5} | 24 / 24 | O_h | [24] / [24] | 0/24 | n = 2..14 |
| rC-1.1 (Pell) | {5,5} | 24 / 24 | O_h | [24] / [24] | 0/24 | n = 1..14 |
| sC-3.1 (Pell, chiral) | {5,5} | 24 / 24 | O | [24] / [24] | 0/24 | n = 1..14 |
| tO-1.1 (continued fraction of psi_sg^2) | {4,8} | 24 / 48 | O_h | — | 0/48 | k = 1..11 |

`fields_ladder_kepler.png` shows the SSD and great icosahedron rungs n = 1..5, together with the limit.

**Octahedral cases (established).** O_h is a rational group. So any rational parameter approximant of an octahedral noble polyhedron keeps the full octahedral symmetry: isohedrality and isogonality are exactly 0, and the only defect is planarity. This was shown for tC-1.1, rC-1.1, sC-3.1 and tO-1.1, and the general case follows by linearity. It instantiates the crystallographic restriction: in the icosahedral case, only the phi-dependent 5-fold symmetries are lost.

### 3.5 Rank 2 with a cubic field: tO-1.1 (established)

**Setup.** a = psi_sg^2 = 2.147899035704787. The generating point divided by (p_z - p_y) is (0, a, 1+a). The continued-fraction partial quotients of a, up to q <= 1e6, are 2, 6, 1, 3, 5, 4, 22, 1, 1, 4, 1, 2. They are irregular, so there is no geometric rate lambda.

**Every convergent gives an integer {4,8}** with symmetry order 48, which is skew-noble and non-degenerate but skew (0/48 faces planar).

| k | a -> p/q | H | error | planarity defect | ratio |
|---|---|---|---|---|---|
| 1 | 13/6 | 19 | 1.88e-2 | 1.04e-3 | 0.055 |
| 3 | 58/27 | 85 | 2.49e-4 | 1.39e-5 | 0.056 |
| 5 | 1278/595 | 1873 | 1.24e-7 | 6.91e-9 | 0.056 |
| 9 | 262179/122063 | 384242 | 3.90e-11 | 2.18e-12 | 0.056 |
| 11 | 902777/420307 | 1323084 | 6.65e-14 | 3.84e-15 | 0.058 |

"ratio" is the planarity defect divided by the error. It stays in [0.056, 0.058] for k >= 4.

### 3.6 Beyond rank 2: one example, rD-3.1 (established for this polyhedron only)

**Setup.** rD-3.1 has field Q(sqrt5, sqrt2), a = 1/sqrt2, r = 4, 60 vertices, 60 hexagonal faces and a lattice part of order 24.

**Stage 1: keep phi exact, make a rational.** This keeps the full I_h symmetry exactly; only planarity is lost.

| rational a | 1 | 2/3 | 5/7 | 12/17 | 29/41 |
|---|---|---|---|---|---|
| planarity defect | 6.13e-2 | 1.07e-2 | 1.83e-3 | 3.13e-4 | 5.37e-5 |

The isohedrality and isogonality defects are at most 4.5e-15 at every one of these rationals.

**Two ladders, fitted as defect ~ H^alpha for H >= 100.**
- Product ladder (F_n × continued-fraction convergents of a): 240 realisations, 33 on the Pareto frontier; planarity alpha = -0.992, isohedrality alpha = -2.0.
- LLL simultaneous approximation of (phi, a, phi·a) with sympy's `DomainMatrix.lll`: 77 realisations, 46 on the frontier; planarity alpha = -1.332, isohedrality alpha = -1.329.

The references are -4/3 for Dirichlet simultaneous approximation of three numbers and H^-2 for the rank-2 Fibonacci ladder. Simultaneous approximation itself is classical (Lenstra-Lenstra-Lovász 1982; Lagarias 1985).

### 3.7 Rung 2 and the earlier lattice_3d object (established)

**SSD rung 2 is the lattice_3d object.** Rung 2 of the SSD ladder (phi -> 2/1) equals the T-orbit of the `lattice_3d` 5-cycle up to O_h: 24 elements of O_h do it. Rung 2 of GD is a different skew {5,5} on the same 12 points (0 O_h elements do it).

**The skew {5,5} on Jessen's points** (`verify_prior-art_1.log`):
- V/E/F 12/30/12, chi = -6. It is orientable, so its genus is 4.
- All 12 faces are non-planar.
- Its face-set symmetry is T_h.
- Edges: 24 of length sqrt14 and 6 of length 4.
- It shares Jessen's 6 long edges and no face.
- Because its faces are skew, it is a skew-faced realisation on Jessen's vertex set, not a faceting in Hill's planar sense (Def. 2.3).

**Jessen's icosahedron on the same points** (B. Jessen 1967; original not read):
- 8 equilateral faces (sides sqrt6) and 12 isosceles faces (sides sqrt6, sqrt6, 4);
- 24 edges at 90 degrees and 6 at 270 degrees, with all adjacent face normals exactly orthogonal;
- volume 20;
- isometry group T_h, which was computed here; Wikipedia does not state it.

**The third structure on the same points** is the convex hull: 8 equilateral faces and 12 faces with sides (2, sqrt6, sqrt6).

Under 2 -> phi, the skew {5,5} becomes the small stellated dodecahedron, with planar regular pentagrams.

### 3.8 Prior art for the static ladders (Koca 2016 confirmed; attribution and dates corrected)

The vertex-set ladders are published, so they are **known**.

| source | what it contains |
|---|---|
| Baez, *This Week's Finds* Week 241, 20 Nov 2006 (earliest source found; `prior_art.py` misdates it to 2011) | Fibonacci pyritohedra with face normals (B, A, 0), credited to N. Elkies and J. Dolan; cyclic(±2,±1,0) as icosahedron corners; "replace 2 by the golden ratio" |
| Goucher, cp4space, 22 Sep 2013 | icosahedron and dodecahedron from consecutive Fibonacci numbers; dodecahedron faces not planar. Our D-1 rungs n = 3, 4, 5 are exactly his (y,y,y), (x,z,0) |
| Baez, "Fool's Gold", Azimuth, 12 Sep 2011 | 2/1 and 3/2 pyritohedra in pyrite; Hintze's forms (5.3.0) and (13.8.0), via a reader comment |
| Koca, Koca, Al-Mukhaini, Al-Qanobi, arXiv:1506.04600 (SQU J. Sci. 2016), Sect. 4.4 eq. (54) | lists the pseudo-icosahedra (2,1,0), (3,2,0), (5,3,0), (8,5,0) explicitly; the pyritohedron ladder in one sentence; the pseudo-icosidodecahedron only parametrically |
| Bruehne et al., PRB 2003 (cond-mat/0302416) | tau -> F_{n+1}/F_n approximants have Laue group m-3 = T_h |
| Elser-Henley 1985; Goldman-Kelton 1993 | the approximant construction (bibliographic data only) |

None of these sources gives rates, star or noble facetings, or dynamics. That margin is thin: facetings of a vertex ladder come for free, and Baez 2006 already has the 2 -> phi substitution. The Coxeter family octahedron -> icosahedron -> cuboctahedron is Coxeter 1940 (Math. Z. 46, 380-407, crediting Alicia Boole Stott), not Regular Polytopes §3.7; Jessen's icosahedron is its non-convex member at x = 1/2.

---

## 4. Dynamics: digitised icosian rotations on the approximants   (`dynamics_ladder.py`; skeptics `verify_dynamics-ladder_0`, `_1`)

### 4.1 Rung quaternions act exactly for every n >= 3 (established, proved)

**Setup.** There are 120 unit icosians, built in exact Z[phi] arithmetic with closure checked twice. Their element orders are {1:1, 2:1, 3:20, 4:30, 5:24, 6:20, 10:24}. Write each as u = A + phi B and set Q_n = primitive part of 2(F_n A + F_{n+1} B).

**Theorem.** For all 60 rotations g and every n >= 3, f_{Q_n} maps V_n and D_n onto themselves exactly as g permutes Ico and Dod.

**Proof** (skeptic's symbolic reduction, using Cassini's identity F_{n+1}^2 - F_{n+1}F_n - F_n^2 = (-1)^n):
- The norm is N(Q_n) = 4(F_n^2 + (-1)^n·|B|^2), where |B|^2 is 0 (the T rotations) or 1/2.
- Every coordinate error equals (-1)^n (alpha F_{n+1} + beta F_n) / (4(F_n^2 + (-1)^n·|B|^2)), with (alpha, beta) one of (0,0), ±(2,0), ±(0,2), ±(2,-2).
- So the maximum error on V_n, and also on D_n, is exactly F_{n+1}/(2F_n^2 + (-1)^n). Expanded, this is ((5+sqrt5)/4) phi^-n + (-1)^n ((5-3sqrt5)/8) phi^-3n + O(phi^-5n). It is below 1/2 exactly when n >= 3.

**Checks.**
- The closed form matches exact Fractions in 48240/48240 cases.
- Exactness was confirmed by independent code for n = 3..80 (the build checked n <= 40).
- Ties never occur, because every primitive integer quadruple gives R_Q an odd reduced denominator. This was checked on 121280 quadruples.

The constant (5+sqrt5)/4 was numerical only in the build; it is now proved.

| n | phi -> | V_n | 144-degree Q_n | angle | N(Q_n) | reduced denominator | maximum error | exact maps (of 60) | group on V_n |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1/1 | cyclic(0,±1,±1) (cuboctahedron) | (0,0,1,1) | 180.000 | 2 | 1 | 1 | 12 (T) | S4, order 24 (cube rotations; not as g) |
| 2 | 2/1 | cyclic(0,±1,±2) | (1,0,1,2) | 131.810 | 6 | 3 | 2/3 | 12 (T) | A4 = T action, order 12 |
| 3 | 3/2 | cyclic(0,±2,±3) | (1,0,2,3) | 148.997 | 14 | 7 | 3/7 = 0.4286 | 60 | A5 |
| 4 | 5/3 | cyclic(0,±3,±5) | (2,0,3,5) | 142.136 | 38 | 19 | 5/19 = 0.2632 | 60 | A5 |
| 5 | 8/5 | cyclic(0,±5,±8) | (3,0,5,8) | 144.719 | 98 | 49 | 8/49 = 0.1633 | 60 | A5 |
| 6 | 13/8 | | (5,0,8,13) | 143.726 | 258 | 129 | 0.1008 | 60 | A5 |
| 7 | 21/13 | | (8,0,13,21) | 144.105 | 674 | 337 | 0.0623 | 60 | A5 |
| 8 | 34/21 | | (13,0,21,34) | 143.960 | 1766 | 883 | 0.0385 | 60 | A5 |
| 9 | 55/34 | | (21,0,34,55) | 144.015 | 4622 | 2311 | 0.0238 | 60 | A5 |

The 72-degree rung quaternions are (1,0,0,1), (2,0,1,1), (3,0,1,2), (5,0,2,3), (8,0,3,5), ..., with angles 90, 70.529, 73.398, 71.592, 72.174, 71.936, 72.025, 71.991, 72.004.

At n = 2 the 48 non-T maps send points off V_2. At n = 1 they permute the cuboctahedron, but not as g. D_1 is degenerate (14 points).

**Classification.** Instantiates the tau -> F_{n+1}/F_n substitution (Elser-Henley 1985), applied to the icosians. It is an elementary Diophantine fact.
- V_n and D_n are Koca et al.'s "Fibonacci sequence of pseudoicosahedra" and its dual pyritohedra.
- Integer Fibonacci matrices approximating 5-fold rotations appear in R. Farinato & F. Pappalardo, Phase Transitions 44 (1993), doi:10.1080/01411599308210253 (abstract only). The build cited this as "Pappalardo"; Farinato is a co-author.
- Novelty: not found, and elementary.

### 4.2 The permutation group (established; scope corrected)

**For n >= 3 the group is A5.** The f_{Q_n} restricted to V_n (or D_n) are exactly the 60 maps sigma_g, so the group they generate is the exact icosahedral action, isomorphic to A5. Sympy confirms it: order 60, perfect, element orders {1:1, 2:15, 3:20, 5:24}. This was checked for n = 3..16 on V and n = 3..12 on D, and it follows for all n >= 3 from 4.1. The statement is automatic once the error is below 1/2; its only content is the error bound.

**Scope correction.** The n = 1, 2 shortfalls come from the low-rung quaternions, not from the vertex sets.
- V_2 (Jessen's points, mirror frame) carries the exact A5 under Q_3 and under Q_4.
- The cuboctahedron V_1 carries the exact A5 under Q_3 and Q_5. Along the cross-rung row m = 1, odd rungs give 60 and even rungs give 12.
- For n = 2..6, every f_q with N(q) <= 700 that permutes V_n or D_n produces only the 60 exact sigma_g, so the A5 does not depend on choosing rung quaternions.
- On V_1, the same unrestricted maps generate a transitive group of order 23040 (`verify_dynamics-ladder_1_scope.log`).

**The A5 lives on the finite vertex set only.**
- Only the 12 permutations of T preserve the distances of V_n (checked at n = 2, 3, 5, 8).
- The 72-degree rung map at n = 5 is not injective on the box [-6,6]^3.
- f^5 = id holds at only 1139 of 2197 box points.
- f_{Q(g)}∘f_{Q(h)} differs from f_{Q(gh)} in 4518 of 24000 samples.

### 4.3 Cycles are faces; Hill's G(F) with the digital A5 (established; instantiates Hill Def. 3.1)

These results hold at n = 3, 5, 8 and 12 (`dynamics_ladder.log` (a)). Edge^2 is the squared edge of the exact image.

| f-cycle class | exact image | G(F) on V_n | lattice-planar faces | lattice symmetry of the result |
|---|---|---|---|---|
| 3-fold, edge^2 = 4 | regular {3} | icosahedron {3,5} (I-1) | 20/20 | T_h, 2 face orbits |
| 3-fold, edge^2 = 10.4721 | regular {3} | great icosahedron {3,5/2} (I-4) | 20/20 | T_h, 2 face orbits |
| 144 degrees, link | regular {5/2} | small stellated dodecahedron {5/2,5} (I-3) | 0/12 | T_h, 1 face orbit, 1 vertex orbit |
| 72 degrees, link | regular {5} | great dodecahedron {5,5/2} (I-2) | 0/12 | T_h, 1 face orbit, 1 vertex orbit |

On D_n:
- 72 degrees gives the dodecahedron {5,3}: 0/12 faces planar, 2 vertex orbits.
- 144 degrees gives the great stellated dodecahedron {5/2,3}: 0/12 planar.
- 3-fold with edge^2 = 8 gives the compound of five tetrahedra: 20/20 planar, lattice symmetry T, 3 face orbits.

**Not noble on the lattice.** Hill's definition requires isometric transitivity and planar faces. The triangle-faced approximants have planar faces but 2 face orbits under T_h. The pentagon and pentagram ones are face-transitive, but every face is skew. Two facts make a planar noble polyhedron with icosahedral combinatorics impossible on Z^3: T_h has order 24, so it cannot act transitively on 20 faces, and Z^3 has no 5-fold symmetry.

**Reach of the dynamics.** The dynamics reaches only facetings of the 12-point and 20-point icosahedral orbits. The 60- and 120-vertex Q(phi)-noble polyhedra have static ladders (section 3) but no digital-rotation realisation was attempted.

### 4.4 The known lattice_3d hits are not icosian approximants (established; clarification)

**What the hits are.** q = (2,4,3,0) and q = (2,5,4,0) are digital rotations whose axis points along the centroid of the five-vertex link of (-2,-1,0) on V'_2. For (4,3,0) the axis is exactly on the centroid; for (5,4,0) it is 1.79 degrees off.

**Fit to the true rotation.**
- Their rotation angles are 136.397 and 145.308 degrees.
- The Kabsch least-squares rotation of the cyclic shift has angle 143.936 degrees, with residual 0.337.
- The nearest mirror-icosahedral rotation is 12.31 and 13.29 degrees away, respectively.

**Behaviour on the 12 points.** Each map takes 10 of the 12 points of V'_2 into V'_2. It moves the two link centres off the set: (-2,-1,0) goes to (-2,-2,0), or to (-1,-2,0) for (2,5,4,0).

**A smaller realisation exists.** The minimal-norm realisation of the same pentagram has N = 14, with Q = (1,-3,-2,0), which is O_h-conjugate to the rung-3 approximant. `lattice_3d` missed it because it searched only odd N <= 50.

### 4.5 N_min(n): the minimal digital realisations are rung quaternions (established within N <= 600 / 700)

**Search.** The search was exhaustive over 1,641,528 primitive rotations with N <= 600 (766,144 Lipschitz plus 875,384 Hurwitz), and 2,234,400 rotations with N <= 700 for n = 10..12. All-odd quadruples are Hurwitz, with N = |Q|^2/4. There were no ties.

N_min(n) is the smallest norm whose f_q has a vertex-link pentagram on V_n. The same value holds for a pentagon and for a whole 144- or 72-degree rotation.

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| N_min | 14 | 14 | 14 | 14 | 38 | 98 | 98 | 98 | 258 | 674 | 674 | 674 |
| rung k of the minimiser | 3 | 3 | 3 | 3 | 4 | 5 | 5 | 5 | 6 | 7 | 7 | 7 |
| N(Q_n) | 2 | 6 | 14 | 38 | 98 | 258 | 674 | 1766 | 4622 | 12102 | 31682 | 82946 |
| F_{n+1}^2 | 1 | 4 | 9 | 25 | 64 | 169 | 441 | 1156 | 3025 | 7921 | 20736 | 54289 |

**Fits.** Fitting log N_min = a n + b over n = 2..12 gives a/log(phi) = 0.951. N_min/F_{n+1}^2 falls from 3.5 to 0.012. So N_min grows like phi^n, not like phi^{2n} or F_{n+1}^2.

**Every minimiser is a rung quaternion.** Every minimiser is O_h-conjugate to a rung quaternion. Rotations that are not rung-conjugates occur only for n <= 7, and only at larger N: the smallest is 29 at n = 2 (the known hit), then 186 at n = 5 and 6, and 494 at n = 7. For n >= 8, every realiser in range is rung-conjugate.

**Cross-rung table.** The first working rung k0 for vertex rungs m = 2..16 is 3, 3, 3, 4, 5, 5, 5, 6, 7, 7, 7, 8, 9, 9, 9, so k0(m+4) = k0(m) + 2.

**Status.** Analogous to continued-fraction convergents being best approximations. Minimality beyond N = 700 is **suggestive** only. Novelty: not found.

### 4.6 The ladder is linear, not multiplicative (established; instantiates the icosian ring / cut-and-project structure, Moody-Patera)

- **Linear recurrence.** Q_{n+1} = Q_n + Q_{n-1} holds for the unreduced quaternions: all 60 rotations, n = 1..29.
- **Cut-and-project identity.** Exactly, phi^n u = Q_{n-1}/2 + phi Q_n/2 for all 120 icosians and n = 1..19. So the ladder is the orbit of the icosian under the unit phi, written in the Z-basis (1, phi). The Galois conjugate shrinks: |Q_{n-1}/2 + psi Q_n/2| = phi^-n, where psi = (1-sqrt5)/2.
- **Not multiplicative.** X_n = Q_n^-1 Q_{n+1} is not constant. It tends to (phi, 0, 0, 0), with vector part ±(1,1,1)/N(Q_n).
- **Norms.** N(Q_n) = 4F_n^2 + 2(-1)^n = F_{n-1}^2 + F_n^2 + F_{n+1}^2 = 2(F_{n+1}^2 - F_{n+1}F_n + F_n^2). The last form looks like an Eisenstein norm, but it is a trivial algebraic identity, unrelated to the Z[w] dynamics.
- **Matrix recurrence.** M_n = N(Q_n)·R_{Q_n} satisfies M_{n+3} = 2M_{n+2} + 2M_{n+1} - M_n, with roots -1, phi^2 and psi^2.

### 4.7 Off the vertex set: cycle census in the box |x|, |y|, |z| <= 12 (established; analogous to the 2D tongue model)

| rung n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| 72-degree map: fraction of cycles that are 5-cycles | 0 (all 4-cycles at 90 degrees) | 0.432 | 0.453 | 0.691 | 0.949 | 0.906 | 0.904 | 0.906 | 0.902 |
| 144-degree map: fraction of cycles that are 5-cycles | 0 (2-cycles at 180 degrees) | 0 (131.8 degrees; 16.3% of orbits undecided) | 0.136 | 0.406 | 0.979 | 0.946 | 0.976 | 0.966 | 0.974 |

- For n >= 5, at least 97.7% of cycles have period divisible by 5.
- Every 5-cycle has rotation number exactly 1/5 or 2/5.
- Crude rungs spread over nearby rotation numbers: 9/46 and 7/36 at n = 2, 11/54 at n = 3 (72 degrees); 15/38 and 13/33 at n = 4 (144 degrees).
- The 2D law winding = round(e·theta) holds for every cycle except some 2-cycles. For the 144-degree rungs these have winding -1 instead of the predicted +1 (12-26 per rung), plus one 2-cycle at n = 3 with winding 0. A near-half-turn step has no well-defined orientation.

Prior art on discretised rotations with quadratic-irrational parameters: Lowenstein, Kouptsov & Vivaldi 2002; Akiyama et al.

### 4.8 Not done

The Pell/sqrt2 dynamics control was not run. It would use octahedral approximants and 45-degree rotations approximated by Pell convergents.

---

## 5. The exact pictures

### 5.1 The icosahedral module Z^6   (`module6d.py` (a); skeptic `verify_module-6d_0`) (established, known)

**Embedding.** e_i is sent to the six 5-fold axes cyclic(0, ±1, phi) in E_par, and to their Galois conjugates in E_perp. Checked exactly:
- A A^T = 2(phi+2) I, A' A'^T = 2(3-phi) I, and A A'^T = 0.
- P_par is symmetric and idempotent with trace 3. Its diagonal entries are 1/2 and its off-diagonal entries are ±1/(2 sqrt5).
- P_perp = sigma(P_par), P_par + P_perp = I, and P_par P_perp = 0.

**Metric and rounding.** With unit-normalised frames, coordinatewise rounding is nearest-point rounding in R^6 = E_par ⊕ E_perp. It is not nearest-point rounding in E_par alone, where the module is dense. This statement depends on the normalisation: with the raw frames, the Gram matrix has eigenvalues 2.76 and 7.24.

**Injectivity and density.** det[A; A'] = -40 sqrt5, so the map Z^6 -> E_par is injective. The images Phi^-3k e_i, for all six i, have |x_par| = phi^-3k/sqrt2, falling from 1.67e-1 to 1.22e-4 for k = 1..6, and they span R^3. The build log used e_1 alone, which is not enough by itself; the conclusion still holds.

**Multiplication by phi.** Phi = (I + S)/2, where S is the Seidel matrix with S^2 = 5I. Phi and Phi^2 are not integral. Phi^3 = 2Phi + I is integral with determinant -1.

**I_h as signed permutations.** I_h acts as 120 signed permutation matrices D(g). Their traces are E 6, C2 -2, C3 0, C5 1, C5^2 1, inversion -6, mirror 2, S6 0, S10 -1.

**The normaliser.** Of all 46080 signed permutations, exactly 120 preserve E_par and 120 exchange E_par and E_perp. Together the 240 form the normaliser of I in B6, of order 46080/192 (Zappa-Dykeman-Twarock 2014). The exchanging elements are Galois-semilinear similarities of ratio phi, x -> k·sigma(x), not isometries. Their orders are 4 (80 elements) and 12 (40 elements).

**Prior art.** Kramer-Neri 1984; Duneau-Katz, PRL 54 (1985) 2688; Elser 1986; tau^3-invariance of the P-type module (Baake-Grimm).

### 5.2 Small shells of Z^6 (established; novelty refuted, known)

Shells are unions of I_h-orbits. The E_par images are named by Hill's labels.

| norm | vectors | orbits | E_par images |
|---|---|---|---|
| 1 | 12 | 1 | icosahedron |
| 2 | 60 | 2 × 30 | two icosidodecahedra (radius ratio tau) |
| 3 | 160 | 20, 20, 60, 60 | two dodecahedra; **rD-5** (vertex set of the Archimedean small rhombicosidodecahedron); **tI-5** (vertex set of U67, the nonconvex great rhombicosidodecahedron) |
| 4 | 252 | 12, 30, 30, 60, 60, 60 | icosahedron, two icosidodecahedra, three non-Hill 60-orbits |
| 5 | 312 | 12, 5 × 60 | icosahedron; **tD-2** (Archimedean truncated dodecahedron); **rD-2** (U66, the great stellated truncated dodecahedron); the truncated icosahedron (not a Hill orbit); two further non-Hill orbits |

**Galois swap.** In E_perp the pairs swap: rD-5 <-> tI-5 and tD-2 <-> rD-2. Example radii for the two norm-3 dodecahedra: 0.3979 / 1.6857 and the reverse. The swap is forced by the 120 norm-preserving Galois-swapping signed permutations. It is the classical Galois conjugation between convex Archimedean and star uniform polyhedra.

**Not new.** Al-Siyabi, Koca and Koca, arXiv:2003.13449 (Symmetry 12 (2020) 1983), already state that the omega3 = (1,1,1,0,0,0) orbit (our norm-3 shell) projects to two dodecahedra and two 60-vertex polyhedra. Their Table 1 obtains the small rhombicosidodecahedron and the truncated dodecahedron from D6 vectors. Not found stated explicitly, but routine: the names of the two 60-vertex omega3 polyhedra, the odd-sum norm-5 pair, and the link to Hill's labels.

### 5.3 The 44 Q(phi)-noble polyhedra as G6(F) (established; known-method-new-instance)

**Every one lifts.** Each of the 44 polyhedra on the 18 Q(phi)-orbits lifts to a single orbit of G6 = I_h ∩ S(V) on Z^6 (44/44), and G6(F) reproduces the polyhedron in 44/44 cases. The lift is exact in Q(phi); identification of the generating point is by PSLQ at 60 digits.

**Minimal 6D lift norms:**

| orbits | minimal lift norm |
|---|---|
| I | 1 |
| ID, O | 2 |
| D, rD-5, tI-5, T, C | 3 |
| tD-2, rD-2 | 5 |
| tI-3, tI-6, tD-4, gD-22, gD-27 | 7 |
| sD-19, gD-23 | 11 |

**The face is an exact cycle of some D(g) in only 8 of 44 cases.** These are T-1, O-1 and I-1/I-4 (cycles of C3), I-2 and D-1 (C5), and I-3 and D-6 (C5^2): the tetrahedron, octahedron, icosahedron, dodecahedron and the four Kepler-Poinsot polyhedra.
- The cube fails because its square face needs a 4-fold rotation, which is not in I_h. The 90-degree B has denominator 2.
- No non-regular face is a cycle. This must be so: a planar cycle of length 3 or more of a finite-order isometry is a regular polygon.
- So **the strong form "every Q(phi)-noble polyhedron is G(F) for F an exact cycle" is refuted** (8/44). The exact-cycle picture covers exactly the regular cases, the same triviality as the cube and tetrahedron on Z^3.

**Galois conjugation** sigma (projecting the same lattice points to E_perp) is an involution on the 44, and all 44 images pass Hill's polyhedron test.
- 12 polyhedra are fixed: T-1, O-1, C-1, D-3, D-4, D-5, ID-3, ID-4, sD-19.1 (its image is its mirror), gD-23.1, tI-3.1, tI-3.2.
- 16 pairs are swapped: I-1/I-4, I-2/I-3, D-1/D-6, D-2/D-7, ID-1/ID-5, ID-2/ID-6, gD-22.1/gD-27.1, rD-2.1/tD-2.1, tD-4.1/tI-6.1, rD-5.1/tI-5.7, rD-5.2/tI-5.1, rD-5.3/tI-5.2, rD-5.4/tI-5.5, rD-5.5/tI-5.3, rD-5.6/tI-5.4, rD-5.7/tI-5.6.
- sigma preserves {p,q}, V, E, F and chirality. So the pairing tI-5.6 <-> rD-5.7 independently supports item 1's correction that this tI-5 row is {6,6} with symmetry 532.
- The principle is classical for the regular polyhedra (Conway-Burgiel-Goodman-Strauss 2008). Applying it to Hill's census was not found in the literature.
- The last column of Hill's Table 6 is the polar dual, not the Galois image, so differences between the two pairings are not errors.

### 5.4 Digitised non-icosahedral rotations of the module   (`module6d.py` (c)) (first data, window |v_i| <= 3)

**The map.** F(v) = round(B v), where B = A^-1 (R ⊕ sigma R) A is a rational orthogonal 6×6 matrix (checked exactly for all seven R). F commutes with D(h) for every h in the centraliser of R in I_h. Rounding is half away from zero. All 117,649 starts are followed until they cycle or leave the cap |v_i| <= 60; starts that leave the cap count as undecided.

**Table notation.**
- d = common denominator of B.
- C = order of the centraliser of R in I_h.
- "winding par/perp" = cycles obeying winding = round(e·theta), in E_par and in E_perp, out of the cycles that avoid the axis.
- "rounding error" = mean squared rounding error in E_par / E_perp, over the window.

| R | angle in E_par / E_perp | d | C | regime | cycles | periods | exact regular polygons (par / perp) | winding par / perp | rounding error par / perp |
|---|---|---|---|---|---|---|---|---|---|
| R0: C5, 72 degrees (control, in I) | 72 / 144 | 1 | 10 | exact automorphism | 23569 | 1, 5 | {5/1} / {5/2}: 23520 | 23520/23520 both | 0 / 0 |
| R1: 36 degrees about a 5-fold axis | 36 / 108 | 5 | 10 | rigid: F^2 = B^2 on 161259/161259 | 16170 | 1, 10 | {10/1} / {10/3}: 3073 | 16121/16121 both | 0.200 / 0.200 |
| R2: q = (1, 1, phi, 0), irrational angle about a 5-fold axis | 124.5354 / 99.2276 | 11 | 10 | digital | 3752 | up to 1480 | none | 2548/3703, 2653/3703 | 0.1697 / 0.2436 |
| R3: 90 degrees about a 2-fold axis | 90 / 90 | 2 | 4 | tie-dominated: 352,800 ties on the window | 15073 (half away from zero) / 28048 (half up) | 1, 4 | {4/1}: 15024 | 15024/15024 | 0.3748 / 0.3748 |
| R4: 60 degrees about a 3-fold axis | 60 / 60 | 3 | 6 | rigid: F^2 = B^2 on 168217/168217 | 28077 | 1, 6 | {6/1} / {6/1}: 3020 | 28028/28028 both | 0.2216 / 0.2216 |
| R5: 2 atan(1/2) about a 2-fold axis (R rational) | 53.13 / 53.13 | 5 | 4 | digital | 7933 | up to 36 | none | 7783/7884 both | 0.2399 / 0.2399 |
| R6: generic axis, q = (2, 1, 0, phi) | 87.1260 / 60.8928 | 41 | 2 | digital | 3115 | up to 334 | {6/1}: 104 (102 of them off-centre affine D(S6)v + t) | 2989/3096, 2944/3096 | 0.2381 / 0.2617 |

**Established.**
- e = e_q·ord(h) holds for every cycle of all seven rotations: 23569, 16170, 3752, 15073, 28077, 7933 and 3115 cycles.
- **Rigid regime** (R1, R4). R = (a rotoreflection h in the centraliser) × (a reflection along the axis). F is then an exact rotoreflection followed by a rounded reflection. B^2 lies in I_h, and every orbit has period 10 (R1) or 6 (R4), apart from fixed points. On every cycle F acts as the affine lattice map D(h)v + t.
- **Ties.** R3 has denominator 2. Its cycle structure is an artefact of the tie rule: half-up rounding gives 28048 cycles, only 13992 of them exact, and breaks equivariance. Undecided starts: R2 16380, R6 7394, R3 66720.

**Suggestive.**
- In the digital regime (R2, R6), no projected regular pentagon, pentagram or triangle appears at all.
- The rounding error splits unevenly between E_par and E_perp. It is equal when R is rational (R5) or when R^2 is in I_h.
- The 2D winding law, exact on Z[i] (11065/11065) and Z[w] (828/828), fails for about 30% of cycles (R2) and 3-5% (R6). This is a refutation of carrying the 2D law over to 6D, but only for these samples. The failures cluster where a projection passes near the axis, so a reformulation with the pair of rotation numbers (theta, theta') may repair it (**open**).

**Novelty.** Analogous to the project's 2D resonance rules and to Kouptsov-Lowenstein-Vivaldi's planar quadratic rotations. Not found in the literature. The rigid-regime mechanism is elementary.

### 5.5 The tilted ladder E^(n) and the lattice_3d 5-cycle (established; instantiates the periodic-approximant construction)

**Tilted spaces.** E^(n) is the rational 3-space obtained from E_par by phi -> F_{n+1}/F_n. For every n <= 12:
- E^(n) is a tight frame, and ±e_i project to exactly cyclic(0, ±F_n, ±F_{n+1}) = V_n.
- The principal angle between E^(n) and E_par shrinks by a factor of phi^2 per rung: 13.28, 5.152, 1.973, 0.7537 degrees, ... 3.415e-4 degrees at n = 12. Successive ratios are 2.6172, 2.6179, 2.618, ...
- [Z^3 : A^(n) Z^6] is 2 when F_n and F_{n+1} are both odd, and 1 otherwise.
- Exactly the 24 elements of T_h act linearly and isometrically on E^(n). All 120 elements permute the 12 tilted points by the same signed permutations.
- Squared edge lengths: 4F_n^2 (6 edges) and 4F_n^2 ± 2 (24 edges).

**The lattice_3d cycle.** After an x<->y swap into Hill's frame, `lattice_3d`'s 5-cycle lifts to the 5-cycle (-e_6, e_4, -e_1, e_2, -e_3) of D(C5^2), a 144-degree rotation about a 5-fold axis; C5^2 is the unique element of I_h that maps the lifted cycle cyclically, and it is not in T_h.
- In E_par this exact cycle is a regular pentagram {5/2}: an SSD face, with planarity 5.4e-17.
- In E_perp it is a regular pentagon.
- f_q (q = (2,4,3,0) or (2,5,4,0)) maps the 5 points cyclically, and agrees with the tilted D(C5^2) on 10 of the 12 points of V_2.
- The tilted cycle's planarity defect falls by phi^2 per rung: 8.03e-2 at n = 2, 3.08e-2 at n = 3, down to 5.33e-6 at n = 12.

**Caption correction for `module6d.png`, panel 3.** The V_3 and V_5 curves are tilted projections of the exact cycle, not cycles of any digital map.

### 5.6 Resonance rules on Z[zeta5]: the next member of the Z[i], Z[w] family   (`cyclotomic5.py` (a)-(c); skeptics `verify_cyclotomic-z5_0`, `_1`)

**Map.** T(z) = Minkowski-nearest point of O = Z[zeta5] to rho·z, where rho = pbar/p and N(p) = q, q = 1 mod 5. T is the pure rounding map: it has no division branch, as the task specified. 8-10% of cycle classes contain a point divisible by p, where a Collatz-form rule would divide instead (4464/4849 classes on the polydisc window, 7858/8684 on the box window, have no such point).

**Arithmetic** (established, instantiates):
- (O, |s1|^2 + |s2|^2) is A4* with its quadratic form scaled by 5/2. In Conway-Sloane's length notation that is sqrt(5/2)·A4*. The Gram matrix is (5I - J)/2, with determinant 125/16 and covolume sqrt(125)/4.
- The 10 minimal vectors (trace 4) are exactly mu_10. The next shell, trace 6, has 20 vectors.
- The decoder is the 5-candidate A_n* nearest-point algorithm of McKilliam-Clarkson-Quinn (IEEE TIT 2008), not the Conway-Sloane coset decoder named in the docstring.
- For all 40 split primes q <= 1000, T is correct and tie-free on all of O: every residue class mod p was checked, 18,470 targets.

**Symmetry** (established, corrected):
- T is exactly unit-equivariant, and the four primes over q give Galois-conjugate maps.
- T is not phi-equivariant. The exact failure densities are 10/11, 10/31 and 30/61 for q = 11, 31, 61.
- phi^-k T phi^k is rounding in the weighted metric phi^{4k}|x1|^2 + |x2|^2. So weighted rounding conventions t are identified modulo phi^{4Z}, and tau identifies (p, t) with (tau p, 1/t).
- For each prime the map is piecewise constant in t: only 2, 2, 3 and 4 distinct maps per fundamental domain for q = 11, 31, 41, 61. Whether these are pairwise inequivalent is untested.
- The Collatz form (Minkowski-smallest residue, then divide by p) is rounding with weights |sigma_i p|^2. But its smallest residue is not unique on 10-30 classes for 9 of 15 primes.
  - T equals the k = 0 Collatz form exactly, with unique residues, for q = 11, 31, 41.
  - With ties broken toward T, it also equals it for q = 71, 131, 181, 251, giving 7 of 15 primes.
  - For the other 8 primes, T differs from every Collatz form with k in -2..2 on at least 10 classes, whatever the tie-break.
- The field norm cannot select a unique residue: with phi^m ≡ 1 mod p, c·phi^{jm} are infinitely many equal-norm representatives. It is still a valid Euclidean function, since Z[zeta5] is norm-Euclidean. The trace form is the canonical Galois-invariant metric, not a forced one.

phi is the first rank-1 unit group in the family. The unit ranks 0, 0, 1 for Z[i], Z[w], Z[zeta5] are Dirichlet's unit theorem.

**Cycle structure.** Sweep over 40 primes q <= 1000 on two windows: the box |a_k| <= 6 (28561 starts) and the polydisc |s_i| <= 10 (35461 starts). No orbit was undecided.
- The holonomy always lies in mu_10.
- e = e_q·ord(h) holds in 8684/8684 classes (box) and 4849/4849 (polydisc).
- Cycles per class = 10/ord(h) holds in 4849/4849 on the polydisc. On the box it holds in 8058/8684, because that window is not unit-invariant.
- The holonomy is the unit minimising the mean of |(rho^{e_q} - h) z|_M in about 97% of classes: 4702/4849 and 8447/8684. On Z[i] the corresponding rule is exact (6994/6994).

**Exact regular polygons** (established; a trivial consequence of unit equivariance, the same mechanism as Z[i] squares and Z[w] hexagons). Cycles with e_q = 1 are exact:
- h of order 5 gives a pentagon {5/1} in one embedding and a pentagram {5/2} in the other;
- h of order 10 gives a decagon {10/1} and a decagram {10/3}.

A complete census (not window-limited) for q <= 1000, by order of h: 94 fixed points (order 1), 52 digons (order 2), 154 five-fold classes, 582 ten-fold classes. The largest found up to q <= 20000: pentagram |z|_M = 8.54 (q = 19001), decagon 16.67 (q = 16481).

**Counting identity** (established; elementary index argument, not found, possibly folklore). If pbar - h·p is a unit, then T(z) = h·z has exactly q - 1 nonzero solutions. This was checked in 21/21 such cases with q <= 1000, and at q = 7561, 13711, 13721 and 16481 (756, 1371, 1372 and 1648 classes). When N(pbar - h·p) = n > 1, the solution count divided by q/n has median 2.37 and range [0.13, 15.5] over 379 cases. On Z[i], pbar - h·p always has norm >= 2, so the identity never applies there (hand derivation, not run).

**Winding law** (**suggestive**). The relation w_i = e·a_i' + slip_i is exact, and the law w_i = round(e·a_i') holds if and only if |slip| < 1/2. That is governed by the drift s = sqrt(e)·kappa_i/r_i.

| drift s | < 0.1 | [0.1, 0.2) | [0.2, 0.4) | [0.4, 0.8) | [0.8, 1.6) | [1.6, 3.2) | >= 3.2 |
|---|---|---|---|---|---|---|---|
| law holds | 92.7% (all 23 failures are digons) | 98.3% | 98.4% | 95.2% | 71.2% | 41.2% | 12.3% |

- corr(log s, log|slip|) = 0.69.
- Both planes obey the law in 3231/4849 polydisc classes.
- On Z[i], the stored cycles in `lattice_polygons.json` (8 primes, 2463 cycles) all have s <= 0.82 (median 0.05), and the law holds 100% in every bin.

So the repo's "exact" Z[i]/Z[w] winding law is better recorded as a small-drift statement. Large s is unreachable in 2D, so this cannot be tested there directly.

**Rotation number** (established). The rotation number lives on the torus R^2/L, with L = Z^2 + Z(1/10, 7/10). The task's (10·a1, 10·a2) normalisation collapses 100 targets where only 10 are units. (a1, a2, 1) are rationally independent (proof by four distinct prime ideals).
- Of 1413 distinct quotient periods, 183 (13.0%) are best simultaneous-approximation denominators on L, against a 2.7% baseline, a factor of 4.8.
- With the task's normalisation the figure is 9.9%, against 2.7%.
- Multiples of records: 34.0%, against a 38.9% baseline.

**Two-plane tongue model** (**suggestive**). The model has no free parameters. Over 40 primes, corr(log observed, log model) = 0.830 (R^2 0.689, slope 0.75), and the median observed/model ratio is 1.54 [1.20-1.87].
- Saturated tongues are accurate; for example q = 191, e = 2: 220 observed against 216.5 predicted.
- Under-predictions:

  | q | e_q | observed | model |
  |---|---|---|---|
  | 911 | 5 | 64 | 4.8 |
  | 761 | 5 | 58 | 4.7 |
  | 631 | 5 | 23 | 3.0 |
  | 181 | 22 | 10 | 1.1 |

- All of these have e·(a1, a2) close to a unit in one plane. They are not flat cycles: median min(r1, r2) is 2.2-6.3. So the flat-cycle explanation is **refuted**, and the cause is **open**.

**Comparison with the square and hex lattices** (established; fits on 23-24 primes). Period-5 cycles of round(u·rho·z) are lattice pentagons and pentagrams.
- Their best defect scales as delta5^1.443 (Z[i], 23 primes) and delta5^1.481 (Z[w], 24 primes), where delta5 = |(u·rho)^5 - 1|.
- Smallest defects: 5.90e-5 (Z[i], q = 430957, r = 958) and 2.97e-5 (Z[w], q = 325309, r = 1152).
- The best approximants are lattice objects shared by several primes. Z[i] has 16 distinct best vertex sets for 24 primes, Z[w] 14 for 24. For example q = 6277, 128047, 149749, 173149 and 569077 all share one r = 937 pentagram.
- The ladder is not Fibonacci. tan 36 degrees has continued fraction [0; 1, 2, 1, 1, 1, 10, 1, 2], with convergents (1,1), (2,3), (3,4), (5,7), (8,11), (85,117), (93,128).
- On Z[zeta5] the defect is exactly 0, at radius about 5-8.

### 5.7 The golden-mean discretised rotations, reproduced (prior art; `cyclotomic5.py` (d))

**The LHV / KLV / ABPS map.** F(x, y) = (floor(lam·x) - y, x), with lam = 2cos(2 pi nu) golden. For nu = 1/5, 2/5, 3/10 and 1/10, all 6561/6561 orbits in |x|, |y| <= 40 are periodic, with maximum periods 1070, 2135, 857 and 3640. The floor computation has 0/10001 mismatches.

**The Akiyama-Harriss embedding.** s_n = <omega a_n> maps the orbit exactly onto the Akiyama-Harriss map T(s,t) = (t, {t/omega - s}) on the lozenge: 300/300 steps.

**The omega^2 self-induction.** It holds pointwise at 7959 tested points (return times 1: 3377, 6: 4582). On the period-5 pentagon P0 (2688 points, return time 3) it holds only orbit-wise. This is a reading caveat, not a claimed error in Akiyama-Harriss.

**Renormalisation and densities.**
- Periods grow by a factor of 4 per renormalisation level: 5, 15, 65, 265, 1065, 4265, 17065 and 10, 35, 135, 535, 2135, 8535, 34135. The ratios tend to 4; the area scale is omega^4 = 6.854.
- The period-5 area (exact Monte Carlo) is 0.2653 ± 0.0031, against an integer period-5 density of 0.2629 for |x|, |y| <= 300.
- For integer period-5 orbits, defect·r is about 0.105, with slope -0.996.

**Sources.** Lowenstein-Hatjispyros-Vivaldi, Chaos 7 (1997) 49; Kouptsov-Lowenstein-Vivaldi, Nonlinearity 15 (2002) 1795; Akiyama-Brunotte-Pethő-Steiner, Tsukuba J. Math. 32 (2008); Akiyama-Harriss, DCDS 33 (2013) 4375. The KLV/LHV full texts were not read, and the 4p ± 5 recursions were not compared with their tables.

**Relation to T on Z[zeta5]: analogous, not an instance.** Both use the same field and the same two embeddings, and the Galois-conjugate plane bounds AH while being T's second rotation plane. But the maps differ:
- LHV: Z^2, an exactly rational rotation, period-5 orbits at every radius with O(1/r) defect, and exact golden renormalisation.
- T: Z[zeta5], a generic double rotation, exact pentagrams only at bounded radius. No renormalisation of T was searched for.

### 5.8 The family side by side

| | Z[i] | Z[w] | Z[zeta5] | Z^6 (icosahedral module) |
|---|---|---|---|---|
| rank | 2 | 2 | 4 | 6 |
| exact point symmetry | 4 units | 6 units | mu_10 (and phi, which is not an isometry) | I_h as 120 signed permutations; Phi^3 integral |
| exact regular-polygon cycles | squares | hexagons | {5/1}+{5/2}, {10/1}+{10/3}: 154 + 582 classes (q <= 1000) | {5/1}+{5/2} (D(C5)); {10/1}+{10/3}, {6/1} (rigid regime) |
| e = e_q·ord(h) | exact | exact | 13533/13533 | 7/7 rotations, all cycles |
| winding = round(e·theta) | 11065/11065 | 828/828 | regime law (both planes 3231/4849) | 100% rigid; 69-72% (R2), 95-97% (R6) |
| pentagon approximants | defect ~ delta5^1.443 | ~ delta5^1.481 | exact (defect 0) | exact (D(C5) cycles) |

---

## 6. Correspondence table: noble polyhedra <-> lattice dynamics

Novelty column: **known** / **known-method-new-instance** / **not found** (in this session's searches).

| # | statement | status | relation | novelty |
|---|---|---|---|---|
| 1 | Fibonacci vertex ladders V_n (pseudo-icosahedra) and D_n (pyritohedra) on Z^3 converge to Ico/Dod with T_h symmetry | established | instantiates (approximant substitution) | known (Baez/Elkies-Dolan 2006, Goucher 2013, Koca 2016, Bruehne 2003) |
| 2 | Field census of the 146; module rank r decides ladder parameters (45 have r = 2) | established | instantiates (Z-module rank of approximants) | known-method-new-instance |
| 3 | One-parameter ladders for 41 Q(phi) + 3 Q(sqrt2) noble polyhedra; defects ~ phi^-2 / (1+sqrt2)^-2 per rung, linear in the approximation error | established | instantiates | known-method-new-instance (ladders of facetings not found) |
| 4 | Some rung of a ladder is a Hill-noble polyhedron | refuted (0 of 44 ladders × 14 rungs); consistent with Hill's finiteness | — | — |
| 5 | Skew-noble ladders: GD, SSD, tC-1.1, rC-1.1, sC-3.1 at every rung; tO-1.1 at every continued-fraction convergent | established | instantiates (lattice part transitive) | not found |
| 6 | Rung vertex set is a single orbit of the lattice part | refuted (7/44) | — | — |
| 7 | Planarity all-or-at-most-one-rung lemma; exactly 8 triangle-faced ladders are planar throughout | established | instantiates (degree argument) | routine, not searched as a named result |
| 8 | tO-1.1 = psi_sg^2 continued-fraction ladder; rank 4: LLL H^-1.332 vs Dirichlet -4/3 | established (one polyhedron each) | instantiates (Dirichlet/LLL) | known-method-new-instance |
| 9 | f_{Q_n} (rounded icosian rung quaternions) permute V_n, D_n exactly as I does, every n >= 3; max error F_{n+1}/(2F_n^2 + (-1)^n) | established (proved) | instantiates (substitution on icosians) | not found; elementary (closest: Farinato-Pappalardo 1993) |
| 10 | The generated permutation group is A5 (on the finite set only; not an action on Z^3) | established | instantiates the classical A5 action | known (trivial corollary of 9) |
| 11 | Cycles of f_{Q_n} are the approximant faces; G(F) gives I-1..I-4, D-1, D-6 and the five-tetrahedra compound combinatorially, never Hill-noble on Z^3 | established | instantiates Hill Def. 3.1 with a digital group | not found (observation) |
| 12 | lattice_3d hits (2,4,3,0), (2,5,4,0) are icosian approximants | refuted: they are link-centroid digital rotations on V'_2; the N = 14 rung-3 conjugate does the same job | — | — |
| 13 | N_min staircase 14, 14, 14, 14, 38, 98, 98, 98, 258, 674, 674, 674 = rung norms; growth ~ phi^n | established (N <= 600/700); suggestive beyond | analogous (best approximations) | not found |
| 14 | Box census: 90-98% 5-cycles at exact rotation number 1/5 or 2/5 for rungs n >= 5; winding law except 2-cycles | established (box <= 12) | analogous (2D tongue/mode-locking) | known phenomenology (KLV 2002) |
| 15 | Rung recursion Q_{n+1} = Q_n + Q_{n-1}; phi^n u = Q_{n-1}/2 + phi Q_n/2 | established | instantiates the cut-and-project structure | known |
| 16 | Z^6 setup: I_h = 120 signed permutations; 120 more swap E_par and E_perp; Phi^3 integral | established | instantiates | known (Duneau-Katz, Zappa et al.) |
| 17 | Small shells of Z^6 project to rD-5, tI-5, tD-2, rD-2 | established | instantiates | known (Archimedean/U66/U67; Al-Siyabi-Koca-Koca 2020); novelty claim refuted |
| 18 | The 44 Q(phi)-noble polyhedra = G6(F) of single Z^6 lattice orbits | established | instantiates | known-method-new-instance (close to tautological) |
| 19 | Every Q(phi)-noble polyhedron is G(F) of an exact Z^6 cycle | refuted (8/44: only the regular faces) | — | — |
| 20 | Galois conjugation is an involution on the 44 (16 pairs, 12 fixed); confirms tI-5.6 = {6,6} 532 | established | instantiates classical Galois conjugation | known-method-new-instance |
| 21 | lattice_3d 5-cycle = n = 2 tilted projection of an exact D(C5^2) cycle; tilt angle and defect shrink by phi^2 per rung | established | instantiates | known-method-new-instance |
| 22 | Digitised non-icosahedral rotations of Z^6: rigid vs digital regimes; the 2D winding law fails in 6D | established (rigid); suggestive (digital) | analogous (resonance rules; KLV) | not found |
| 23 | Z[zeta5] resonance rule: exact pentagon/pentagram and decagon cycles | established | instantiates (unit equivariance) | known-method-new-instance |
| 24 | phi acts as a change of rounding metric; Collatz form = T for 7 of 15 primes (tie-aware) | established (corrected) | instantiates (geometry of numbers) | known-method-new-instance |
| 25 | Counting identity: q - 1 solutions of T(z) = hz when pbar - hp is a unit | established | instantiates (index argument) | not found (possibly folklore) |
| 26 | Winding law as a small-drift regime; two-plane tongue model | suggestive | analogous | not found |
| 27 | Square/hex pentagon approximants: defect ~ delta5^1.44-1.48, not a Fibonacci ladder | established (fits) | analogous (Vivaldi islands/tongues) | not found |
| 28 | Golden-mean discretised rotations (LHV/KLV/ABPS/AH) vs T on Z[zeta5] | established (reproduced) | analogous, not an instance | known |
| 29 | Any of the above and the Collatz (3x+1) conjecture or RH | — | unrelated | — |

---

## 7. Files and figures

**Scripts and outputs.** Every script has a header docstring. Existing files under `scripts/noble/` are imported only.

| script | runtime | outputs | what |
|---|---|---|---|
| `fields_ladder.py` | 162 s | `.log`, `.json`, `fields_ladder_kepler.png`, `fields_ladder_defects.png` | field and rank census of the 146 (imports `item1_facetings.py`); 44 Fibonacci/Pell ladders; tO-1.1 continued-fraction ladder; rD-3.1 rank-4 demo |
| `dynamics_ladder.py` | 83 s | `.log` (= `.stdout`), `.json`, `dynamics_ladder_rungs.png`, `_Nmin.png`, `_errors.png` | icosian rung quaternions, exactness, groups, cycles and G(F), known hits, N_min search, recursions, box census (imports `lattice_3d.py`) |
| `module6d.py` | about 86 s | `.log`, `.json`, `module6d.png` | Z^6 setup; shells; 44 Q(phi)-noble lifts and Galois map; digitised module rotations R0-R6; tilted ladder |
| `cyclotomic5.py` | about 4 min (`--figs-only` redraws) | `.log`, `.json`, four `cyclotomic5_*.png` | Z[zeta5] resonance rules; square/hex pentagons; LHV/AH reproduction |
| `prior_art.py`, `prior_art_fieldcheck.py` | 1 s | `prior_art.json` (47 sources: 19 instantiates / 25 analogous / 3 unrelated; novelty table), `.log` | literature audit; Hill Table 10 orbit-location fields |
| `verify_fields-ladder_0.py` (plus `exact` mode), `verify_fields-ladder_1.py` | | `.log`, `.json` | independent field degrees (1500-digit PSLQ, resultants, Galois groups); module rank; equivariant-placement dimensions |
| `verify_dynamics-ladder_0.py`, `verify_dynamics-ladder_1.py` (`--scope`) | | `.log`, `.json`, `_scope.log` | symbolic proof of the rung error law (n <= 80 exact); group and scope checks. The main `_1` run hung on the order-23040 group, so its JSON is missing; parts 1-4 of its log are complete, and part 5 was rerun as `_scope` |
| `verify_module-6d_0.py`, `verify_module-6d_1.py` | | `.log`, `.json` | exact Z^6 setup; normaliser count; shells vs textbook Archimedean/uniform coordinates |
| `verify_cyclotomic-z5_0.py`, `verify_cyclotomic-z5_1.py` | | `.log`, `.json` | A4* and decoder over all residues; exact symmetry and Collatz-form comparison with ties |
| `verify_prior-art_0.py`, `verify_prior-art_1.py` | | `.log`, `.json` | Koca eq. (54) reproduced; edge-spread rate; V_2/V'_2 frame; Jessen geometry and the skew {5,5} |

**Figures.**
- `fields_ladder_kepler.png`: SSD (I-3, skew, 0/12 faces planar) and great icosahedron (I-4, planar) rungs n = 1..5, plus the limit. Rung n has |coordinates| (0, F_n, F_{n+1}).
- `fields_ladder_defects.png`:
  - (a) planarity and (b) isohedrality defect against n for all Q(phi) ladders, with a phi^-2 reference line;
  - (c) the 3 Pell ladders and the tO-1.1 continued-fraction ladder;
  - (d) planarity defect against H: rank-2 Fibonacci (H^-2), rank-4 product (H^-1), rank-4 LLL (H^-4/3).
- `dynamics_ladder_rungs.png`: rung faces as cycles of f_q. Top row: pentagrams (144-degree icosian approximants). Bottom row: pentagons (72-degree).
- `dynamics_ladder_Nmin.png`: N_min(n), the smallest norm realising an approximant face or a whole rotation, against rung norms, F_{n+1}^2 and phi^n.
- `dynamics_ladder_errors.png`: the rung error in exact rationals (exact action if and only if the error is below 1/2), and the cross-rung table (how many of the 60 g are realised on V_m by rung n).
- `module6d.png`:
  - (1, 2) exact 5-cycles of D(C5) and D(C5^2) on the norm-1 orbit, showing the pentagon/pentagram swap between E_par and E_perp;
  - (3) the lattice_3d 5-cycle as tilted projections V_2, V_3, V_5. The V_3 and V_5 curves are projections, not digital cycles (skeptic correction);
  - (4, 5) R1: one exact 10-cycle ({10/1} in E_par, {10/3} in E_perp) and two digital 10-cycles;
  - (6) period histograms for R1, R2 and R6.
  - Some legend and title overlaps are cosmetic.
- `cyclotomic5_gallery.png`: exact e_q = 1 cycles on Z[zeta5] in both embeddings.
- `cyclotomic5_square_hex_pentagons.png`: the best 5-cycles on Z[i] and Z[w], the approximant ladder for primes near a 1/5 or 2/5 turn, and defect against size for the three regimes (Z[i]/Z[w], Z[zeta5] exact, LHV O(1/r)).
- `cyclotomic5_tongue.png`: class counts per prime against the two-plane tongue model (corr 0.83), and the winding law against accumulated kick phase.
- `cyclotomic5_ah_selfsim.png`: the Akiyama-Harriss map on the lozenge (period 5 = P0, period 10 = P1, P2), and the period ladder under omega^2 self-induction.

---

## 8. Open threads, ranked

1. **Read the decisive texts.** Read Farinato-Pappalardo 1993 in full: are the Fibonacci matrices ever rounded or iterated? That decides whether row 9 stays "not found". Also read KLV 2002 and LHV 1997 in full: is their 4D embedding of the 5-fold round-off rotation the Minkowski embedding of Z[zeta5]? If so, row 23 moves toward "known". This is cheap, and it settles novelty for two rows.
2. **Prove the rigid-regime theorem on Z^6.** If R = h × (reflection along the axis of R) with h in the centraliser, is round(B round(B v)) = B^2 v for all v? Test the predicted further angles: 108 and 180 degrees about a 5-fold axis, and 180 degrees about a 3-fold axis.
3. **Run the Pell / O_h dynamics control.** This is the missing half of the sqrt2 ladder: Pell-convergent digitised rotations acting on the skew-noble Pell rungs (tC-1.1, rC-1.1, sC-3.1). Since O_h is rational, a contrast with the icosahedral case is expected.
4. **Model-set version of the digitised Z^6 rotations.** Restrict to a cut-and-project window, test whether the uneven par/perp error split persists, and collect tongue statistics in the pair (theta, theta'). This is the 6D analogue of the 2D tongue model, and may repair the winding law (rows 22, 26).
5. **N_min minimality beyond N = 700.** Search n = 12..16 up to N <= 2000 (rung 8 has N = 1766, rung 9 has 4622), and look for a Diophantine lower bound in SO(3) that explains k0(m+4) = k0(m) + 2.
6. **Two-stage approximants for the 89 polyhedra with r >= 3.** Use rational Hill parameters with exact phi, then the Fibonacci ladder, and measure the H-exponents systematically. Test Jacobi-Perron and Brun on the named cubic Pisot parameters: plastic (sD-22), supergolden (tO-1, gC-3), tribonacci (sC-5). Periodicity of Jacobi-Perron in general is Hermite's problem, which is open.
7. **Z[zeta5] loose ends.** The 3-13x tongue under-predictions (q = 911, 761, 631 at e_q = 5; q = 181 at e_q = 22); an exact holonomy criterion (97%, against 100% on Z[i]); dependence of the census on the convention t; and whether T_p renormalises when rho -> zeta^k in both planes.
8. **The sqrt2 -> -sqrt2 involution** on orbits over Q(sqrt5, sqrt2), such as rD-3 and rD-8. Does it map noble polyhedra to noble polyhedra in the same frame? Check closure against Hill's census.
9. **The 48 always-planar irrational-normal quadrilaterals.** Find an exact criterion for "planar at every rung". Optionally formalise the at-most-one-exceptional-rung lemma in the Lean project.
10. **Odd rungs on the cuboctahedron V_1** (suggestive curiosity). Does this relate to F_{n+1}/F_n alternating around phi?
11. **Housekeeping, not done here** (site/, docs/ and memory were out of scope):
    - Record in `prior-art-generalized-collatz-rings.md` that the round-off-rotation and 3x+1 literatures do cite each other: Vivaldi's survey cites Wirsching Thm 10.4.
    - Add Hannusch-Pethő 2021 (non-injectivity of rounded rotations on Z^2) and Pluta et al. 2016 (the source of f_q).
    - Relabel the project's V_2 as cyclic(±2,±1,0).
    - Fix the Baez Week 241 date in `prior_art.py` (2006, not 2011).

---

## 9. Skeptic corrections applied

1. **fields-ladder, census.**
   - "b in Q(sqrt5)(a) in 66/66" becomes 66 of 67. sD-18 is the exception: a = 1, F = Q(sqrt5, sqrt2).
   - The "higher" bucket is broken down (oct quartic 2, oct quintic 2, degree 4/5/6 over Q(sqrt5) 13/10/14).
   - sD-3.1, sD-16.1 and gD-15.1 are conditional on Hill's polynomials (copy errors in his approximations).
   - "UNMATCHED" = Hill's tI-5.6, corrected to {6,6}.
   - For sC and gC, a itself is not in F.
   - F is defined for any frame with a Q(sqrt5)-rational reflection group.
2. **fields-ladder, rank.**
   - "Any T_h-equivariant approximant is a Q-linear map" becomes: the substitution family is a proper subclass (89/104 orbits have more freedom).
   - The lattice part is T_h, T, O_h or O.
   - r < [F:Q] for 42 polyhedra; only tO-1.1 changes ladder existence.
   - Z[phi]^3 is not I-invariant; the icosahedral module has index 8 in it.
   - r is GL3(Q)-invariant only.
3. **fields-ladder, single-orbit premise.** Kept as refuted (7/44).
4. **dynamics, rung theorem.** Upgraded from "checked n <= 40" to **proved for all n >= 3**.
   - The maximum error is exactly F_{n+1}/(2F_n^2 + (-1)^n) on both V_n and D_n.
   - The constant (5+sqrt5)/4 is proved, and the second-order term (5-3sqrt5)/8 phi^-3n is added.
   - Citation fixed to Farinato & Pappalardo 1993.
   - Prior art added: Koca et al. 2016 for V_n and D_n; Pluta et al. 2016 for f_q.
5. **dynamics, group.**
   - The n = 1, 2 shortfalls are attributed to the low-rung quaternions; V_2 and V_1 do carry the exact A5 under higher rungs.
   - Unrestricted q (N <= 700) give only the exact sigma_g.
   - On V_1 the group has order 23040.
   - Non-isometry facts added (only 12 distance-preserving permutations; non-injective; f^5 = id at 1139/2197; composition fails 4518/24000).
6. **dynamics, the task's dodecahedron.** Kept as refuted: it has the wrong chirality, and only T preserves it.
7. **module-6d, setup.**
   - The metric statement holds only for unit-normalised frames, and "nearest point" is in R^6, not in E_par.
   - Density needs all six e_i.
   - The 240 = normaliser of I in B6; the swap elements are semilinear similarities of ratio phi, of orders 4 and 12.
   - Figure panel 3 overstated: f_q agrees with the tilted D(C5^2) on 10/12 points, and V_3, V_5 are projections only.
8. **module-6d, shells.** Novelty **refuted**.
   - rD-5 is the small rhombicosidodecahedron, tD-2 the truncated dodecahedron, tI-5 the U67 vertex set, rD-2 the U66 vertex set.
   - The norm-3 statement is already in Al-Siyabi-Koca-Koca 2020.
   - The norm-5 shell also contains the truncated icosahedron.
   - Shells are unions of orbits.
9. **cyclotomic-z5, lattice.**
   - Notation is sqrt(5/2)·A4* in length scaling.
   - The decoder is McKilliam-Clarkson-Quinn.
   - Tie-free on all of O, a stronger statement than "no ties in the sweeps".
10. **cyclotomic-z5, symmetry.** "T equals a Collatz-form rule for 3 of 15 primes" is **refuted as stated**.
    - The Collatz form is ill-defined on 10-30 classes for 9/15 primes. Tie-aware, it matches 7 of 15 (q = 11, 31, 41, 71, 131, 181, 251).
    - "Circle of inequivalent conventions" becomes: piecewise constant in t, with 2-4 maps per domain; inequivalence untested; tau sends t to 1/t.
    - "Trace metric forced" becomes: the canonical Galois-invariant choice. The field norm is Euclidean but not unique-valued.
    - Window percentages are replaced by the exact densities 10/11, 10/31, 30/61.
11. **prior-art, ladder.**
    - The earliest source is Baez Week 241, 20 Nov 2006 (Elkies-Dolan), not 2011.
    - Koca et al. list only the pseudo-icosahedron ladder explicitly.
    - The rates are elementary (edge spread × a^2 -> 1/4).
    - The novelty margin is thin.
    - The project's V_2 label names the mirror set.
12. **prior-art, Jessen.**
    - The literal coordinate label is wrong, as in 11.
    - T_h was computed, not taken from Wikipedia.
    - The Coxeter family is Coxeter 1940 (Math. Z. 46), not Regular Polytopes §3.7.
    - The skew {5,5} is not a faceting in Hill's planar sense. Its invariants are added (genus 4, edges, shared edges), along with Jessen's (volume 20, dihedral angles) and the convex hull as a third structure.
