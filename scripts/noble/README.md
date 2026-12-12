# Noble polyhedra and lattice Collatz-type maps: what maps to what

The question (project owner, 2026-10-03, after the Numberphile video "Big News in Polyhedra", 2 Oct 2026, on Connor
Hill, *The complete set of noble polyhedra*, arXiv:2607.28711v1): **can the dropping classes be modelled as noble
polyhedra, with the shapes defined on the lattices of `scripts/gaussian_rules/` (Z[i]) and `scripts/eisenstein_rules/`
(Z[w])? And are the crossed-quadrilateral ("butterfly") faces related to the Hofstadter butterfly plots?**

Five build items, run 2026-10-03:

1. noble polyhedra as data;
2. 2D lattice cycle polygons;
3. 3D digitised rotations;
4. symmetry of the integer dropping classes;
5. Hurwitz quaternions and the 24-cell.

This was run 2: run 1 was cut off by a usage limit, and its files were kept, re-run and extended. An independent
skeptic re-ran every top finding (`verify_*.py`). Where a skeptic corrected or refuted a build claim, this file
records the skeptic's version (section 10 lists every correction). Every number comes from a script in this directory,
named in brackets, or from `scripts/gaussian_rules/README.md` ("sq") or `scripts/eisenstein_rules/README.md` ("hex").
Nothing here bears on the Collatz conjecture or the Riemann Hypothesis.

Labels:
- **Status:** **established** (proved, or an exhaustive computation within a stated range), **suggestive**, **open**,
  **refuted**.
- **Relation to the owner's question:** **instantiates** (our object is literally an instance of the known
  construction), **analogous** (same shape, different content), **unrelated**.

---

## Short answer

1. **The dropping classes are not noble-polyhedron classes, and no lattice construction found here makes them so
   (unrelated).**
   - A noble polyhedron is one orbit of a *finite* point group on its vertices and one on its faces.
   - A dropping class Set_k is infinite, and its only transitive symmetries are infinite cyclic. In the three geometric
     forms the repo uses, these are translation along the stopping-point line, the parabolic shift along the
     Stopping-Circle pencil, and 2-adic tree maps on the residues.
   - Every finite group preserving a class, its residues or its circles acts on it trivially or intransitively. One
     reason is a 2-group obstruction: transitivity forces N(s) to be a power of 2, which happens only for s <= 3
     (k <= 8).
   - The three honest "polyhedron per class" constructions are all refuted (section 4).
2. **The one real bridge goes through the unit group, not through the dropping class (instantiates Hill's G(F),
   trivially).**
   - A lattice map that commutes with the units sends cycles to cycles. So the unit images of a cycle C form Hill's
     G(C): an isohedral *compound* of |U|/ord(h) polygons.
   - That compound is also isogonal iff e_q = 1. In that case C is a regular polygon centred at 0 (a lemma).
   - So the dynamics' "noble" output is the square (Z[i]), the hexagon (Z[w]), and on the Hurwitz quaternions the
     24-cell cut into 4 hexagons, 6 squares, 8 triangles or 12 digons. These are compounds of polygons, never
     polyhedra, and never bow-ties.
3. **On Z^3, digitised rotations reach only the trivial regular solids and tetragonal disphenoids.**
   - Of Hill's 146 noble polyhedra, exactly 3 (T-1, O-1, C-1) have lattice vertices. The 130 icosahedral ones cannot,
     because a 5-fold rotation has trace phi.
   - A G(cycle) search over 156 rotation classes finds:
     - the tetrahedron, octahedron and cube, only where the map acts as an exact O_h rotation;
     - tetragonal disphenoids, from genuinely digital 3-cycles.
   - The single lattice stephanoid, PC(6,3,1), is only half modelled: its vertices are two 6-cycles of one map, but
     its faces are not cycles.
4. **The butterfly is a resemblance only (unrelated).**
   - The Hofstadter butterfly is an energy spectrum plotted against flux.
   - A stephanoid face is a crossed isosceles trapezoid with a single mirror, so it is not even isogonal.
   - No crossed 4-cycle occurs in any scanned map. That covers 5,622 resonance maps, 2 x 3,601 digitised-rotation
     angles and 2 x 156 3D rotation classes (section 5).

---

## 1. Noble polyhedra   (item 1: `item1_catalogue.py`, `item1_facetings.py`, `item1_lattice_orbits.py`; skeptics `verify_noble-facts_{0,1}`)

### 1.1 Definition (established; literature; background for everything below)

**Source.** Hill 2026, arXiv:2607.28711v1:
- math.CO, cross-listed to math.MG; MSC 51M20, 52B15, 52B10;
- submitted 30 Jul 2026; the PDF is dated 3 Aug 2026; 34 pp.;
- only v1 exists.

**Def 2.4 (p.3):** "A polyhedron is noble if it is both vertex-transitive and face-transitive."

**Defs 2.1-2.3, paraphrased (skeptic-corrected wording, `verify_noble-facts_0`).**
- *Def 2.1, abstract polyhedron.* A bounded rank-3 poset in which every rank-1 section has exactly 4 elements. This
  "diamond condition" has three parts:
  - each edge has 2 vertices;
  - "each vertex of a face lies on exactly 2 edges of that face, so faces cannot revisit vertices";
  - each edge lies in exactly 2 faces.

  Every other section must be connected. That excludes compounds and makes every face and every vertex figure a
  single polygon.
- *Def 2.2, realisation.* A map from the vertices to R^3.
- *Def 2.3, nondegeneracy*, which Hill assumes throughout:
  - finite;
  - faithful: the map is injective, and no two edges or faces have the same vertex set;
  - planar faces;
  - no two faces that share an edge are coplanar.

**What Hill allows and excludes.**
- Allowed: self-intersecting faces and nonconvexity.
- A symmetry is an automorphism of the abstract polytope whose vertex permutation extends to an isometry of R^3.
  Polyhedra are counted up to similarity.
- Excluded (p.3):
  - Grünbaum's V-faced polyhedra, because their faces revisit vertices;
  - wreath polyhedra, because their coplanar adjacent triangle pairs would merge into stephanoids.
- Sec 5.3 lists possible relaxations: skew faces, nonfaithful realisations, coplanar adjacent faces, faces that revisit
  vertices, compounds, infinite polyhedra, and other ranks.

**Comparison with Grünbaum (our interpretation, not Hill's wording).** The reference is "Polyhedra with hollow faces",
in *POLYTOPES: Abstract, Convex and Computational*, Kluwer NATO ASI vol. 440, pp. 43-70. Hill's ref [10] dates it 1993;
this repo has cited it as 1994.
- Hill realises only the vertices, which fits Grünbaum's hollow-face viewpoint.
- Skeptic: "Grünbaum 1994's hollow-faced polyhedra already have planar faces by default, so 'no skew faces' is NOT a
  difference from that paper."
- Hill is genuinely stricter in these ways:
  - no coinciding vertices and no zero-length edges;
  - no faces that revisit vertices;
  - every edge in exactly two faces (Grünbaum allows any positive even number);
  - no two faces with the same vertex set;
  - no coplanar faces sharing an edge.

### 1.2 Structure: every noble polyhedron is G(F) (established; literature, re-checked)

**The characterisation.** P is noble iff P = G(F) where:
- G is a finite point group (G = Gamma(P) works);
- V is a single G-orbit;
- F is a planar polygon with its vertices in V;
- the faces are the G-images of F;
- G(F) satisfies **all** the polyhedron axioms.

Sources: Hill Lemma 3.2 (G(F) is noble whenever it is a polyhedron), Lemma 3.3 (every noble P has this form), Thm 3.5
and Lemma 3.7. "Every edge in exactly two faces" alone is not enough. The face set must also be faithful, have no
coplanar adjacent faces, be connected, and have single-cycle vertex figures with q >= 3. Many cycles of the
plane-of-vertices graph generate noble *compounds* instead. **This G(F) construction is the only point of contact with
the lattice dynamics (section 2).**

**Hill's method.**
1. Vertex sets are orbits V_G(a,b,c) under the reflection groups *332, *432, *532 and *22n. This gives 23 nonprismatic
   orbit types (Table 1) and 5 prismatic classes (Table 2), with 0-2 free parameters.
2. An orbit is "critical" at the roots of 4x4 coplanarity determinants. These are polynomials of degree <= 3 over
   Q(sqrt2, sqrt5).
3. There are finitely many classes (Thm 3.23).
4. Code: github.com/Plasmath/noble-tools-revised, GPL-3.0. We did not download it.

### 1.3 Census (established; literature; tabulated in `item1_catalogue.log`)

**The count.**
- Thm 1.2: setting aside two infinite families, there are exactly **146** noble polyhedra up to similarity.
- Thm 1.1: the only prismatic noble polyhedra are those two families, the **stephanoids** (crown polyhedra) and the
  **disphenoids**. All other noble polyhedra are finitely many, "up to the canonical mapping given in Definition 3.15".

**Breakdown of the 146.**

| Breakdown | Counts |
|---|---|
| Orbit type (Sec 5.2; equals the tally of Tables 5-9) | T, O, C, tO, tC, rC: 1 each; I 4; ID 6; D 7; tI 17; tD 6; rD 19; sC 7; gC 3; sD 33; gD 38. None in CO, tT, rT, rP, sT, gT, gP |
| Symmetry group | *332 1; *432 8; 432 7; *532 82; 532 48; none in 332 or 3*2 |
| Chirality, family | 55 chiral; tetrahedral 1, octahedral 15, icosahedral 130 |
| Vertex count V | 4:1, 6:1, 8:1, 12:4, 20:7, 24:10, 30:6, 48:3, 60:75, 120:38 |
| Free parameters of the orbit type | 0: 20; 1: 45; 2: 81 |
| Self-dual | 14 |
| Duals that are fissary, hence not counted | the duals of D-4, D-5, gD-19.1 and gD-28.1 |
| Schläfli type (after the errata below) | {5,5} 91, {6,6} 28, {4,8} 4, {8,4} 4, {3,12} 3, {12,3} 3, {3,9} 3, {9,3} 2, {3,5} 2, {5,3} 2, {3,3} 1, {3,4} 1, {4,3} 1, {4,12} 1 |
| Face p-gon (after the errata below) | 3: 10, 4: 6, 5: 93, 6: 28, 8: 4, 9: 2, 12: 3 |

**Independent re-derivation (ours, `item1_facetings.py`).**
- Method: all 105 listed orbits rebuilt from Hill's reflections and the Appendix-B minimal polynomials (to 40 digits),
  then re-faceted under every transitive nonprismatic subgroup.
- Result: all 105 orbit counts agree with Hill's, giving **146 polyhedra**, pairwise non-similar (146 distinct
  signatures; skeptic).
- Run time 51 s; the skeptic's re-run took 52 s and gave identical output.
- Coplanarity gap: in the worst orbit, gD-1, on-plane residuals are <= 3.3e-14 and off-plane distances >= 8.7e-7.
- Skeptic: "That is a consistency check, not a completeness proof." Completeness rests on Hill's computer-assisted
  criticality search.

**Errata in Hill v1 (ours; the count of 146 is unaffected).** Appendix A:
1. D-2 is printed {9,3} and D-7 {5,3}; both should be {3,9}.
2. rD-5.2 should have E = 120, F = 30.
3. tI-5.6 should "most likely" be {6,6}, E = 180. Re-faceting tI-5 gives one {6,6} with symmetry 532, matching its
   listed dual rD-5.7.
4. The dual pointers of tD-3.1 and tD-3.2 are swapped. 136 dual pointers pass the inradius test.
5. tD-1.1 (inradius 0.1140) is numbered before tD-1.2 (0.2952), contrary to Hill's ordering rule.

Appendix B: the printed approximations of sD-3 (b), sD-16 (b) and gD-15 (a) are not roots of the polynomials that the
pypdf text pairs with them. At the polynomial roots the orbits facet correctly. In the extracted text gD-15 and gD-16
carry the same a-polynomial, so these may be extraction errors rather than misprints (skeptic: "Not resolvable from
text").

**Identifications.**
- The 9 regular polyhedra are T-1, O-1, C-1, I-1, D-1, I-4, D-6, and I-2/I-3. I-2 and I-3 are the great dodecahedron
  and the small stellated dodecahedron; they tie at inradius 1/sqrt5, so the labels are not fixed.
- D-3, a {6,6} with 20 crossed hexagons, self-dual, symmetry *532, is Brückner's autopolar polyhedron (Mikloweit's
  W5_02).
- sC-5.1 is Webb's 2008 snub-cube faceting. The sC-5 orbit is the snub cube: its coordinates are in the ratio
  1 : t : t^2 with t = 1.83928675521 (the tribonacci constant).
- D-4 matches Mikloweit's "60 crossed 4-gons".

The Mikloweit and Brückner matches rest on V, F, face type and self-duality, not on comparing models.

**History (suggestive).** Earlier finds:
- Hess: 16, plus the stephanoids;
- Brückner: 10 (1900-07);
- Webb: 1 (2008);
- Mikloweit and a Stella-forum user: 33 (2020);
- Ben Klein: 2, found while the paper was in preparation.

With the 9 regular polyhedra that makes 9 + 16 + 10 + 1 + 33 + 2 = 71, so about 75 of the 146 may be new with Hill.
This is our inference: the authors used different definitions.

### 1.4 Face geometry (new data, ours, `item1_facetings.log`)

**Faces without self-crossings: 20 polyhedra.**
- Triangles: 10. Equilateral 4 (T-1, O-1, I-1, I-4), isosceles 2 (D-2, D-7), scalene 4.
- Convex quadrilaterals: 2. C-1 (a square) and tO-1.1 (irregular).
- Convex pentagons: 8, of which 2 are regular.

**Self-intersecting faces: 126 polyhedra.**
- Quadrilaterals: 4.
- Pentagons: 85. By (turning number, crossings): (0,1) 25, (1,2) 34, (2,5) 26. Only 2 of the (2,5) pentagons are
  regular {5/2}.
- Hexagons 28, octagons 4, 9-gons 2, 12-gons 3.

**Symmetry of the face polygons.** The faces are regular polygons in exactly the 9 regular polyhedra. They are
isogonal but not regular only in D-3. In the other 136, the faces are neither isogonal nor isotoxal.

**Topology.** 110 orientable, 36 non-orientable. The Euler characteristic chi ranges from 2 (7 polyhedra) down to -120.

**Crossed quadrilaterals among the 146.**
- ID-1, ID-3, ID-5 (type {4,8}, icosidodecahedron vertices): antiparallelograms, the same face type as the
  stephanoids.
- D-4 (type {4,12}): an "hourglass", made of the parallel sides plus the diagonals of an isosceles trapezoid.

Every crossed quadrilateral face among noble polyhedra is a crossed isosceles trapezoid with one mirror. No crossed
rectangle occurs.

### 1.5 Stephanoids (established)

**Faces.** Hill Defs 4.1-4.2 (= Grünbaum 1994 Sec. 6) define the two families:
- PC(n,p,q), with 2p - n < 2q < p < n. Faces a_j, b_{j+q}, a_{j+p}, b_{j+p-q}, plus the mirror-swapped family.
- AC(n,p,q), with q odd and 2p - n < q < p < n. Faces a_j, a_{j+q}, a_{j+2p}, a_{j+2p-q}.

Each face uses the two **legs and the two diagonals** of an isosceles trapezoid, which makes it an antiparallelogram
(turning number 0, one crossing).

**The face is not isogonal.** Its own symmetry group has **order 2**, with two vertex orbits and two edge orbits, so the
face is neither isogonal nor isotoxal. This holds for all 95 admissible (n,p,q) with n <= 12. It corrects the premise
that the crossed quadrilaterals are "isogonal but not regular". The polyhedron is isogonal because 3D symmetries
move the face, not because the face itself is symmetric.

**A gap in the parametrisation (ours; not found in Hill or Grünbaum; wider search not done).** PC(n,p,q) with n and p
even and q odd is a compound of two copies of AC(n/2, p/2, q), even when gcd(n,p,q) = 1. For n <= 12, a PC or AC is a
compound iff gcd > 1, or it is a PC with n, p even and q odd. That gives 95 admissible triples: 87 polyhedra and 8
compounds. The compounds with gcd 1 are PC(8,4,1), PC(10,4,1), PC(12,4,1), PC(12,6,1) and PC(12,8,3).

### 1.6 Which noble polyhedra live on a lattice (established; `item1_catalogue.log`, `item1_lattice_orbits.log`)

**Exactly 3 of the 146: T-1, O-1, C-1.**
- **Icosahedral (130): impossible.** A lattice-preserving group acts by integer matrices, but the trace of a 5-fold
  rotation is 1 + 2cos72 = phi, which is irrational.
- **Octahedral with free parameters (13): none.** T and O act absolutely irreducibly, so an orbit lies on a lattice iff
  its coordinate ratios in Hill's frame are rational. All 13 are irrational, of algebraic degree 2-5:
  - tO-1: 3;
  - tC-1, rC-1, sC-3: 2;
  - sC-2, sC-4: 4;
  - gC-1, gC-2: 5.

  A rational parameter does not give rational coordinates. For example, tC-1 at a = 1 is (1, 1+sqrt2, 1+sqrt2).
- **Direct sweep.** 276 integer-point orbits (0 <= x <= y <= z <= 7) under Oh, O, Td, Th and T carry noble facetings
  only at (0,0,1)Oh, (1,1,1)Oh and (1,1,1)Td: the octahedron, cube and tetrahedron.

**Outside the 146.**
- **Disphenoids:** all are lattice polyhedra in the broad sense (their four centred vertices span a rank-3 Z-module).
  In the strict "Z^3 up to similarity" sense they form a dense subfamily, e.g. the even-sign vertices (1,2,3),
  (1,-2,-3), (-1,2,-3), (-1,-2,3).
- **Stephanoids:** the only admissible lattice one is **PC(6,3,1)**, and it works at every height. Its vertices are
  (1,-1,0), (1,0,-1), (0,1,-1), (-1,1,0), (-1,0,1), (0,-1,1) and the same points plus (1,1,1).
  - They lie in L = {x+y+z = 0 mod 3} = A2 (+) Z(1,1,1): **the 6 Eisenstein units on two layers of the hexagonal
    lattice.**
  - Its full symmetry group D6h (order 24) preserves L, but only 12 of its elements are integer matrices on Z^3.
  - Face a1 b2 a4 b3 = (1,-1,0), (2,1,0), (-1,1,0), (1,2,0) lies in the plane z = 0. It is an integer
    antiparallelogram with sides sqrt5, 3, sqrt5, 3, whose two length-3 edges are the crossing diagonals.

### 1.7 The 2D analogue (established; literature + elementary)

A polygon is regular iff it is isogonal and isotoxal (Grünbaum 1994, preprint p.5). So a "noble polygon", meaning
vertex- and facet(edge)-transitive, is a regular {n/d}.
- A regular n-gon with rational vertices needs 2cos(2pi/n) rational, so n is 3, 4 or 6. Z^2 has only {4}; the hex
  lattice has {3} and {6}.
- **Convention used in this file.** Read literally, isohedral + isogonal applied to a polygon (which has one face) means
  only *isogonal*. Under the edges-as-facets reading it means *regular*. We report both. `lattice_polygons.log`
  mixes the two: it calls the D4 octagon "2D-noble" while also defining 2D-noble as isogonal and isotoxal. Section 2.2
  gives the counts under each reading.

---

## 2. The one real bridge: equivariant lattice maps -> cycles -> orbits of polygons

### 2.1 Mechanism (instantiates Hill's G(F), trivially)

Let L be Z[i] (units U = mu_4), Z[w] (U = mu_6), or the Hurwitz order H (U = 2T, the 24 units, acting on the right). Let
f: L -> L commute with U: f(uz) = u f(z), or f(zu) = f(z)u on H.

**Units permute cycles.** If C is a cycle then uC is a cycle. The class {uC : u in U} is exactly Hill's G(F) with
G = U and F = C. By construction it is isohedral: U is transitive on its |U|/ord(h) polygons, where h is the
holonomy, z_{j+e_q} = h z_j.

**Isogonality.** The class is isogonal (U transitive on its vertices) iff V(C) lies in one U-orbit, i.e. iff e_q = 1.

**The lemma (established; elementary; not new).** Let f(z) = hz with h in U. Then f(hz) = h f(z) = h^2 z, and so on,
so C = <h>z is traversed z, hz, h^2 z, .... This is the vertex set of a regular ord(h)-gon centred at 0.
- Every n in {1, 2, 3, 4, 6} has only the primitive steps +-1 mod n, so an e_q = 1 cycle is **never a star {n/m} with
  m >= 2 and never a crossed quadrilateral**.
- Only this direction is proved. Skeptic: "'Regular => e_q = 1' is an observation: an h = 1 cycle could in principle be
  a lattice square or a 2-cycle, and none occurs in the data."

So whenever the dynamics produces a "noble" object, it is a regular polygon (or a compound of them) centred at 0. A
polyhedron would need polygons in different planes sharing edges. No 2D map can produce that, and in 3D the group has
to be supplied from outside (section 2.3).

### 2.2 Square and hex lattices   (item 2: `lattice_polygons.py`, `hex_polygons.py`, `polygeom.py`; skeptic `verify_lattice-polygons-2d_0`)

The maps are the resonance rules of sq/hex: for a split prime p with mu = pbar, the rule is z -> round(rho z) with
rho = pbar/p, which is the nearest-point digitised rotation by -2 arg p. On every cycle in the census no division by p
occurs, so on cycles the rule is exactly the digitised rotation.

**Z[i] (74 primes 5 <= q <= 881, R = 60).**
- `resonance.jsonl`: 6994 classes. 526 have e_q = 1: 345 with h = -i (squares) and 181 with h = 1 (fixed points).
  There are 0 violations of e = ord(h) and 0 of #cycles per class = 4/ord(h).
- Re-sweep: 11065 cycles. The skeptic's exhaustive equivariance test found 0 violations in 3,250,080 checks.
  - The 1069 cycles with e_q = 1 are 345 squares and 724 fixed points, all exactly regular.
  - None of the 9996 cycles with e_q > 1 is regular.
  - All 345 cycles with e = 4 are squares.
- Holonomy census by ord(h):

  | ord(h) | cycles by symmetry |
  |---|---|
  | 1 | 724 points, 1788 asymmetric, 1336 with an extra mirror |
  | 2 | 1402 with only <h> symmetry, 968 with mirrors |
  | 4 | 345 regular squares, 2963 with only <h> symmetry, 1539 with full D4 symmetry |

- The C4-stabiliser of every vertex set is exactly <h> (11065/11065).
- Mirrors come from complex conjugation, which maps cycles to reversed cycles exactly at the 10 bijective primes
  A = B + 1: there, 2126/2126 vertex sets are conjugation-closed, against 4886/8939 at the other 64 primes.
- The bijectivity criterion is prior art: Nouvel-Rémila; Pluta-Romon-Kenmochi-Passat; Roussillon-Coeurjolly (see the
  sq README).

**Z[w] (6 primes N = 7, 13, 19, 31, 61, 67; R = 60).**
- 828 cycles, with 0/439,200 equivariance violations and 0 rounding ties.
- The 32 cycles with e_q = 1 are 14 regular hexagons (h = -w) and 18 fixed points.
- **Ties are impossible** on Z[w] for split p and z coprime to p (skeptic proof: a tie would force p | y). The
  docstring of `hex_polygons.py`, which says "ties ARE possible", is wrong for this setting.

**Missing polygons come from the choice of associate.** Triangles, digons and h = +i are absent only because of how p
was normalised. Changing the associate multiplies f by a unit (skeptic, `verify_lattice-polygons-2d_0.log` (4)):
- Z[w], q = 7, angle -158.2 deg: 3 digons (h = -1).
- Z[w], q = 13, angles -147.8 and 92.2 deg: triangles (h = w^2, w).
- Z[i], q = 13, p' = ip: squares with h = +i.

**2D nobility census.**
- Vertex-transitive under its own D4/D6 stabiliser (isogonal):
  - Z[i]: 1093 = 724 points + 345 squares + **24 D4-orbit octagons** {(+-a,+-b), (+-b,+-a)} (e = 8, e_q = 2, h = -i).
    The octagons occur only at the 8 primes whose rotation angle is 40-50 deg: q = 29, 73, 97, 137, 353, 373, 797,
    829. For example, q = 29 gives (+-12, +-5), (+-5, +-12).
  - Z[w]: 35 = 18 points + 14 hexagons + **3 D6-orbit 12-gons** (q = 13, 67).
- Isogonal **and** isotoxal (regular): only the points, squares and hexagons. That is 1069 on Z[i] and 32 on Z[w].
  The octagons and 12-gons are vertex-transitive but have two edge lengths.

**Compounds {uC} (established; trivial by construction).**
- Z[i], 2467 compounds at the focus primes: 2467/2467 consist of 4/ord(h) polygons, and their vertex sets split into
  e_q C4-orbits. 148 are D4-vertex-transitive, all with e_q = 1.
- Z[w]: 828/828 consist of 6/ord(h) polygons with e_q C6-orbits.
- So the 2D "noble compound" is just the single square or hexagon again.

### 2.3 Z^3: digitised 3D rotations   (item 3: `lattice_3d.py`; skeptics `verify_lattice-3d_{0,1}`)

**Setup.**
- f_q(v) = round(R_q v), where R_q is the rotation of a primitive Lipschitz quaternion q (v -> q v qbar / N).
- About the cube centre c = (1/2,1/2,1/2): f^c_q(v) = round(c + R_q(v - c)).
- Unlike in 2D, **f_q commutes only with the centraliser E_q of R_q in O_h**. For example, E_q = C_4h for 90 deg about
  x and S_6 for 120 deg about (1,1,1).
- So here G(C) is a *search*: take a cycle polygon C and any of the 98 subgroups G <= O_h for which V(C) is a single
  G-orbit. The dynamics does not supply G.

**(a) Exact rotations (established; textbook; scope corrected).**
- Up to conjugacy, the exact lattice rotations about the origin are q = 1+i (90 deg about x), q = 1+i+j+k (120 deg
  about (1,1,1)), and the half-turns q = i and q = i+j. For these, f_q = R_q.
- Counts in the box |x|,|y|,|z| <= 6:
  - q = 1+i: 559 cycles (13 fixed points + 546 squares);
  - q = 1+i+j+k: 741 cycles (13 + 728 triangles);
  - q = i and q = i+j: 1105 each (13 fixed points + 1092 2-cycles).
- Over all 98 subgroups, the only polyhedra G(C), for k = 1..6, are:
  - the cube [-k,k]^3, from the square of type (k,k,k) (G = T_h, O or O_h);
  - the octahedron conv(+-k e_i), from the triangle of type (0,0,k);
  - the regular tetrahedron, from the triangle of type (k,k,k) (G = D_2).

  The only polyhedron compound is the stella octangula (G = D_2h). Squares through (c,k,k) with c != +-k give only
  polygon compounds.
- **The build's universal sentence ("the regular lattice polyhedra are G(C) for cycles C of the exact lattice
  rotations") is REFUTED as stated.** Skeptic: "Scope limit: this does NOT cover all regular lattice polyhedra."
  - The lattice cube +-(1,2,2) +-(2,1,-2) +-(2,-2,1) is not G(C) for any G <= O_h: its O_h-stabiliser has order 12 and
    reaches only 6 of its 8 vertices. The same goes for the matching tetrahedron (3 of 4 vertices) and octahedron (not
    face-transitive).
  - Their faces are cycles only of *non-exact* digitised rotations with even norm, outside the search below:
    q = 3+i+2j+2k (N = 18) gives the 4-cycle (5,1,1) -> (1,5,-1) -> (-3,3,3) -> (1,-1,5), and q = 3+5i+j+k (N = 36)
    gives the 3-cycle u -> w -> v.
  - Half-integer-centred copies, such as [0,1]^3, need the centre maps.

**(b) Search over all 156 classes of primitive q with odd 3 <= N <= 50 (established as a finite computation;
reproduced twice).**

| | origin (box \|v\|_inf <= 12) | cube centre (v in [-11,12]^3) |
|---|---|---|
| cycles | 260,876 (0 ties; mean undecided fraction 0.0217) | 226,417 (0 ties; 0.0218) |
| hits (e >= 3, V(C) in one O_h-orbit) | 1,999 in 484 classes | 2,061 in 388 classes |
| distinct face sets G(C) | 2,018 | 1,687 |
| polyhedra | 18: octahedron 3, cube 2, regular tetrahedron 1, tetragonal disphenoid D_2d 7, tetragonal disphenoid S_4 5 | 8: cube 2, regular tetrahedron 2, rotated regular tetrahedron (lattice part S_4) 1, tetragonal disphenoid S_4 3 |
| polygon compounds | 1,860 | 1,505 |
| polyhedron compounds | 24 (2 parts), 5 (4), 11 (6), 5 (12) | 14 (2), 4 (4), 4 (6), 4 (12) |
| other | mixed edge multiplicities 87, edge-2 non-unicursal 2, coplanar-adjacent 2, skew 1, degenerate compounds | mixed 138, skew 2, ... |

**Rhombic disphenoids, stephanoids and anything else: none.**
- Coverage test: a face is a cycle for 19 of the 4,575 order-4-orbit lattice tetrahedra and for **0 of the 2,312
  rhombic ones**.
- Extending to odd N <= 99 (576 classes, larger boxes) still gives only T, O, C and tetragonal disphenoids: 34
  polyhedra at the origin and 13 at the centre. A rotated regular tetrahedron also appears at the origin, at N = 69.
- Skeptic: "The absence of stephanoids and of anything beyond T, O, C and disphenoids is forced in advance by Hill's
  classification plus item 1." The search's real content is *which* disphenoids and scales occur.
- The build's "everything else is a polygon compound, polyhedron compound, degenerate or skew object" leaves out the
  mixed-multiplicity and non-unicursal objects. Also, one compound of two skew {5,5} is counted among the 24
  "polyhedron compounds(2)", because the classifier does not check face planarity for compounds.

**Where the polyhedra come from (established).**
- **T, O and C arise only where f acts on the cycle as an exact O_h rotation**, so the digitisation does nothing there.
  Example: the octahedron face (1,0,0) -> (0,1,0) -> (0,0,1) is a 3-cycle for 20 listed classes, such as
  q = 2+i+j+k (N = 7).
- **Only the disphenoids come from genuinely digital cycles.**
  - The D_2d family {(-b,+-c,0), (b,0,+-c)} for (b,c) = (1,1), (1,2), (2,3), (3,4), (4,6), (5,7), (7,10) comes from
    q = 2+3i+2j (N = 17), 3+4i+2j (N = 29) and 3+5i+3j (N = 43).
  - Such a disphenoid is regular only if c/b = sqrt2. The five with c/b in {3/2, 4/3, 7/5, 10/7} are within 3.1% of
    regular. Skeptic: "(1,1) and (1,2) are not near-regular, with edge ratios 1.22 and 1.15."
  - The S_4 disphenoids come from q = 3+4i+3j+-k (N = 35).
- How f acts on the origin cycles with e >= 3:

  | | digital | O_h element | affine lattice symmetry | non-lattice isometry |
  |---|---|---|---|---|
  | all such cycles | 73,470 | 1,294 | 1,010 | 94 |
  | the 1,999 hits | 612 | 1,294 | 86 | 7 |

- The largest distance from the axis among hit cycles is 13.13 at the origin and 24.8 at the centre (doubled
  coordinates). Hits by period e: {3: 828, 4: 763, 5: 4, 6: 99, 8: 302, 10: 1, 12: 2}.
- Prior art: lattice regular tetrahedra (Ionascu, arXiv:0712.3951; Ionascu-Markov, J. Number Theory 131 (2011)
  138-145); 3D digitised rotations via Lipschitz quaternions (Pluta-Romon-Kenmochi-Passat, CTIC 2016, LNCS 9667,
  30-41). We did not search the literature for the disphenoid-from-a-digital-cycle observation and do not claim it as
  new.

**(c) The closest the lattice gets to phi (established; analogous; no novelty).**
- 5-cycles of near-144-deg rotations trace **skew** pentagrams on Jessen's icosahedron vertex set (cyclic permutations
  of (0,+-1,+-2)). Example: (-2,1,0) -> (0,-2,1) -> (-1,0,-2) -> (-1,0,2) -> (0,-2,-1), for the classes of
  q = 2+4i+3j (N = 29, 136.4 deg) and 2+5i+4j (N = 45, 145.3 deg). The face's singular values are 3.162, 3.149 and
  0.284.
- With G = T this gives a skew {5,5}: V/E/F = 12/30/12, chi = -6, symmetry T_h. Its O_h-orbit is a compound of 2.
- Replacing 2 by phi turns every face into a planar regular pentagram, giving the small stellated dodecahedron.
- The result has skew faces, so it is outside Hill's Def. 2.3.
- In the same spirit, the Petrial of the cube, {6,3}_4, arises from 6-cycles of q = 4+i+j+k and 5+2i+2j+2k about the
  cube centre. Here f acts as an O_h element, so this is trivial.

### 2.4 The hex lattice is the body-diagonal plane of Z^3   (`lattice_3d.log` (c); established; elementary embedding)

- **The embedding.** phi(a + bw) = (a, b-a, -b) maps Z[w] onto A2 = Z^3 cap {x+y+z = 0}, with |phi(z)|^2 = 2N(z).
  Multiplication by w is R_{1+i+j+k}. The six units act on the plane as O_h elements:
  - w and w^2: det +1, order 3;
  - -1: det -1, order 2;
  - -w and -w^2: det -1, order 6.

  So mu_6 acts as the group S_6 (= C_3i, order 6), a subgroup of the D_3d that stabilises the plane in O_h.
- **The 3D maps restrict to the hex maps.** For q = a + b(i+j+k), N R_q phi(z) = phi(pi^2 z) with
  pi = (a+b) + 2bw. This was checked on 3,721 points for each N = 7, 13, 19, 31, 37, 43.
  - **With A2 (hexagonal) rounding, the 3D map restricted to the plane IS the hex digitised rotation** (14641/14641,
    0 ties).
  - With cubic rounding the two agree only on a fixed set of cosets: 7/7, 7/13, 13/19, 19/31, 31/37 and 37/43.
- **Hex cycles never generate polyhedra, only polygon compounds.** Two polygons in different planes through the origin
  can share an edge only along the planes' common line through 0, which a polygon around 0 never uses.
  - Example: with G = T, the N = 7 unit hexagon gives 4 hexagons on the 12 cuboctahedron vertices (V/E/F = 12/24/4,
    symmetry O_h).
  - Single-D_6-orbit hex cycles of the pure digitised rotation: 2/530, 7/325, 4/315, 3/319, 7/326, 7/482. Every
    e_q = 1 cycle is single-orbit. The only single-orbit cycles with e_q > 1 are four 12-gons at N = 13.
  - These hex sweeps use the *pure* digitised rotation (198, 159, 163, 170, 165, 338 classes mod units). The hex
    README's full rule with a division branch (30, 45, 56, 86, 87, 263 classes) is a different map.
- Prior art for the hex digitised rotation: Pluta, Roussillon, Coeurjolly, Romon, Kenmochi, Ostromoukhov, JMIV 60
  (2018).

### 2.5 PC(6,3,1): vertices from the dynamics, faces not   (`lattice_3d.log` (e); established; elementary; analogous)

- **The lattice cannot see the full symmetry.** The full symmetry group of the realisation is D_6h (order 24; element
  orders {1:1, 2:15, 3:2, 6:6}). Only its D_3d part (order 12, about c) is a symmetry of Z^3. That D_3d is
  vertex-transitive but splits the faces 6 + 6, so **this Z^3 realisation is not G(F) for any lattice point group.**
- **The vertices are cycles.** V = C u (C + (1,1,1)), where C is a 6-cycle of f_{2+i+j+k} (N = 7, 81.79 deg):
  - on the top hexagon f acts as an O_h element, on the bottom one as an affine lattice symmetry;
  - **f restricted to the 12 vertices equals the exact 60-deg rotation R_{3+i+j+k}** (N = 12), which is not a
    symmetry of Z^3 but maps L to L;
  - f_q commutes with translation by the axis vector (0 failures in 2 x 15,600 random tests).
- **The full group is recovered with one non-lattice map.** The group <lattice D_3d, f|V> has order 24 and is
  transitive on all 12 faces. So PC(6,3,1) = G(F_1) with a group that **one digitised rotation completes**.
- Which q work, over all O-conjugates of the 156 classes: the top hexagon is a single 6-cycle for 24 of them; both
  hexagons are cycles for 6: 2+-(i+j+k), 4+-(i+j+k), 5+-2(i+j+k).
- **The faces are not cycles.** The faces fall into 2 congruence classes up to O_h and translations. Neither matches
  any of the 317 (origin) or 298 (centre) affine classes of 4-cycles found. No planar 4-cycle is crossed at all:
  0 of 6,242 at the origin and 0 of 5,973 at the centre.
- **Why a rotation cannot trace the face.** Face F_1 is concyclic about (1/2,1/2,0) at radius 1.5811. Its angular steps
  are 90.0, 143.1, -90.0 and -143.1 deg (winding 0). A near-rotation has all its steps close to one angle.
- **Open:** whether some *other* Z^3 embedding of PC(6,3,1) has a face-transitive lattice D_3d.

---

## 3. What the cycle gallery shows: lattice-perturbed regular stars {e/w}   (`lattice_polygons.*`, `hex_polygons.*`; skeptic `verify_lattice-polygons-2d_1`)

### Fourier structure and winding

**Selection rule and centroid (established; proved; elementary).** Write the holonomy as h = exp(2 pi i m / ord h).
Then omega^{k e_q} Z_k = h Z_k, so every nonzero Fourier mode has k = m (mod ord h). As consequences:
- the dominant mode w satisfies w = m (mod ord h);
- **the centroid is 0 whenever h != 1**.

Checks: 11065/11065 cycles on Z[i]; 7217/7217 cycles with h != 1 have centroid 0; 828/828 on Z[w]. The skeptic tested
every mode, not only the dominant one.

**Winding law (established empirically; open as a theorem).** The winding about the centroid is
w = round(e theta'), where theta' = arg(rho)/2pi taken in (-1/2, 1/2] is the signed rotation per step. The
quotient-map prediction round(e theta4) matches only the e = 1 fixed points (724 on Z[i]); that mismatch is expected
and not a separate finding.

No exception occurs in 35,219 cycles:

| lattice | sample | cycles |
|---|---|---|
| Z[i] | R = 60, q <= 881 | 11065 |
| Z[i] | q in (900, 1400] | 5938 |
| Z[i] | R = 140, 6 primes | 3595 |
| Z[w] | the 6 named primes | 828 |
| Z[w] | 37 primes q in (67, 500] | 13793 |

- Each cycle's winding is **certified** a posteriori by a dominance bound (the dominant mode against the sum of the
  other nonzero modes; smallest margin 3.375). There is no general proof.
- For ord(h) = 4 the law sharpens sq's empirical holonomy formula (h = the unit nearest rho^{e_q}) from a congruence
  mod 4 to an exact integer.
- The identity Z_k(omega^k - rho) = E_k holds for *any* periodic sequence, so its 1e-13 check is not evidence about
  the dynamics.

**Shapes.** When gcd(e, w) = 1, the cycle is a lattice-perturbed regular star {e/w}. When gcd(e, w) = d > 1 it is a
perturbed d-fold traversal of {(e/d)/(w/d)}, which is neither a star polygon nor a compound. This happens for 233 of
10341 Z[i] cycles with e > 1 and 37 of 810 on Z[w].
- Exactly regular only for e in {1, 2, 4} (Z[i]) and e in {1, 2, 3, 6} (Z[w]).
- Z[i]: 5377/11065 cycles are crossed. The most common types are {11/2} 416, {16/3} 319, {28/3} 294, {24/5} 231 and
  {9/2} 228. Among e > 4: 4601 convex, 5377 crossed, 18 degenerate.
- Z[w]: 437/828 crossed; the most common is {48/7} with 78.
- 4D (section 6): a q = (3,5,5,3)/2 cycle with e = 60 has total turn 23 against e theta = 22.889 in its rotation
  plane.
- In the noble language: the ideal {e/w} is a noble (regular) polygon, and the lattice cycle generally is not.

### Deviation from the ideal star (suggestive)

| | pooled log-log slope (rms vs e) | within-prime slope (white-kick model) | prefactor rms/(kappa sqrt e), median | actual / white-kick rms, median |
|---|---|---|---|---|
| Z[i] (e >= 5, n = 9996) | **0.500** (log rms = -2.665 + 0.500 log e) | 0.420 (0.567) | 0.172 (IQR 0.132-0.234) | 0.680, falling like e^-0.147 |
| Z[w] (e >= 7, n = 796) | 0.374 | 0.357 (0.561) | 0.178 | 0.685 |

- On Z[i], per-prime slopes over 72 primes have median 0.495 (IQR [0.331, 0.623]). The kick rms on cycles is 0.978
  kappa (median).
- The white-kick prefactor band is [0.289, 0.386].
- **The pooled sqrt(e) law is partly a pooling effect.** Within one map the deviation grows more slowly, and the kicks
  along a closed cycle are not white: their spectrum is depleted next to the resonant mode. Why is open.

**Prior art (analogous context, not prior art for these statements):**
- digitised rotations: Nouvel-Rémila; Pluta et al. 2016-2018; Hannusch-Pethő, arXiv:2109.01828; Akiyama-Pethő,
  arXiv:1206.3868; Vivaldi, "The arithmetic of discretized rotations";
- Reeve-Black & Vivaldi, Nonlinearity 26 (2013) 1227, arXiv:1208.1132. Theirs is a different floor-shear map, and their
  "polygons" are invariant curves, not cycle star-polygons.
- **R. Overholser, "Iterated Discrete Rotations on the Gaussian Integer Lattice" (SSRN, 2 Apr 2026).** According to
  search-result abstracts only (the SSRN page returned HTTP 403), it covers:
  - nearest-Gaussian-integer rotation;
  - all bounded orbits eventually periodic;
  - cycle lengths following the continued-fraction convergents of delta/2pi.

  It must be read before anything in sq or here is called new.

---

## 4. The integer dropping classes   (item 4: `dropping_symmetry.py`; skeptics `verify_dropping-class-symmetry_{0,1}`)

### 4.1 What the classes are (established on 2 <= n <= 2^20; Terras 1976 / Everett 1977; no novelty)

| k | s | m = k - s | N(s) = \|R_k\| (OEIS A100982) | members <= 2^20 |
|---|---|---|---|---|
| 1 | 0 | 1 | 1 | 524288 |
| 3 | 1 | 2 | 1 | 262143 |
| 6 | 2 | 4 | 1 | 65536 |
| 8 | 3 | 5 | 2 | 65536 |
| 11 | 4 | 7 | 3 | 24576 |
| 13 | 5 | 8 | 7 | 28672 |
| 16 | 6 | 10 | 12 | 12288 |
| 19 | 7 | 12 | 30 | 7680 |
| 21 | 8 | 13 | 85 | 10880 |

- sigma(n) = k <=> n mod 2^(k-s) lies in R_k, with 0 exceptions either way. Every member has orbital oddity s.
- R_k equals Terras's coefficient-stopping-time residue set. The stopping times that occur are the A122437 spectrum.
- **Scope (skeptic):** "The all-n form (sigma = tau, including the emptiness of the off-spectrum k) is Terras's open
  coefficient stopping time conjecture and is NOT claimed."
- The literal mod-2^k form is only a corollary. At k = 21, only 10880 of its 21760 lifted residues are realised by
  some n <= 2^20.
- N(s) from the DP equals Zarubin's recursion for s <= 64 and OEIS for all 32 listed terms.
- Mean stopping time: 5.238978 over all n, and 9.477956 over odd n (Wagon's constant, A122790, which is the odd-n mean).
  Empirically, for n <= 2^20: 5.2256 and 9.4513.
- **Repo library defect:** with default limits, `collatz.stopping.stopping_modulus_for_class` and
  `collatz.dropping._dropping_modulus_count` return 1 for k = 16, 19, 21 (true values 12, 30, 85). This affects the
  page / offset / signature / index / genus functions for k >= 16. The fix is flagged as task chip `task_b639d2ea`; the
  library was not edited here.

### 4.2 Their actual symmetry: infinite cyclic, never a finite point group (established)

0. **Cardinality.** Set_k is infinite, so no finite group acts on it transitively.
1. **Residues: the 2-adic tree.** The Terras map from residues to parity words is a tree isomorphism. This is
   classical (Terras 1976, Everett 1977, Lagarias 1985) and was re-confirmed for m <= 14.
2. **Stopping points (Paper 2): a translation semigroup.** The stopping points of one modulus are S_0 + t Delta with
   Delta = (3^s - 2^m, 3^s), t = 0, 1, 2, .... Their Euclidean symmetry group is {id, reflection in the line L}, which
   acts trivially.
3. **Stopping Circles (Paper 2): a parabolic shift.**
   - The circles of one modulus are a discrete part of the coaxal pencil through 0 and F.
   - Exactly, tan^2 theta_n = |F|^2 / ((n - n_F)^2 |(m-1, m)|^2), with n_F <= 0 < n. So theta decreases strictly to 0.
   - The shift t -> t+1 is the **parabolic** map cot theta -> cot theta + const on the pencil. It is not induced by any
     plane Möbius map preserving the pencil.
   - The conformal stabiliser of the circle family fixes every circle. It contains the hyperbolic maps fixing 0 and F.
     This corrects run 1's "only the identity".
4. **Rays.** The ray of class (k,s) is exactly G(m) = (m, 1-m)/(2m^2 - 2m + 1), the normal to L, with
   phi = arctan(1/m - 1) in (0, 45) deg; the rays are dense as k grows.
   - The rays for k = 3..21 lie between 3.06 and 41.12 deg.
   - No rotation or reflection preserves the arrangement.
   - The intercept sets C 2^m are reflection-symmetric only for k = 3, 6, 8.

So each class (or modulus) is an orbit of an infinite cyclic action: translation, parabolic shift or tree shift. This
is the opposite of a noble polyhedron, which is an orbit of a finite point group. Figure: `dropping_symmetry_pencil.png`.

### 4.3 Negative result on finite transitive symmetry (established, with stated ranges)

**2-group obstruction.** Aff(Z/2^m), its unit part, D_{2^m} and the full binary-tree automorphism group (all 2-adic
isometries mod 2^m) are 2-groups. A transitive action on R_k therefore needs N(s) to be a power of 2. Among s <= 64
that holds only for s in {0,1,2,3}. So **for every class with 11 <= k <= 166, no affine, dihedral or tree symmetry is
transitive.**

**Computed stabilisers** (skeptic: "Computed (not proved for all k)").

| class k | affine stabiliser | tree-stabiliser orbits on R_k |
|---|---|---|
| 11 | order 4, acts trivially | [1,2] |
| 13 | order 4, acts trivially | [1,2,2,2] |
| 16 | order 4, acts trivially | [1,1,2,2,2,4] |
| 19 | order 4, acts trivially | 18 orbits {6x1, 12x2} |
| 21 | order 4, acts trivially | 55 orbits {25x1, 30x2} |
| 24, 26 | trivial (skeptic) | never transitive (skeptic) |
| 29, 32 | trivial (skeptic) | not computed |

- The affine-stabiliser result is the build's for k = 11..21 and the skeptic's up to k <= 32; beyond k = 32 it is open.
  The tree stabiliser is never transitive for 11 <= k <= 26.
- A brute force over all of Aff(Z/2^k) on the lifted residues gives 4^s x |Stab mod 2^m| for k <= 13.
- This is not an obstruction for arbitrary permutation groups: Sym(R_k) is trivially transitive.

**Signed coordinate permutations of the parity words.** The expectation "only the identity survives" is **refuted for
small classes**. What survives is a product of symmetric groups on blocks of adjacent positions where the prefix
condition never binds.

| k | 1 | 3 | 6 | 8 | 11 | 13 | 16 | 19 | 21 |
|---|---|---|---|---|---|---|---|---|---|
| faithful image on compressed words | 1 | 1 | 1 | 2 | 6 | 12 | 36 | 72 | 144 |
| faithful image on literal length-k vectors | 1 | 1 | 1 | 2 | 2 | 2 | 1 | 2 | 2 |

The action is transitive only for k <= 11 (compressed) and k <= 8 (literal). A lemma explains why it can never be
transitive in general: every admissible word starts with 1 and ends with 0.

**The polytope conv(class).**
- It is vertex-transitive under its isometry, affine or combinatorial group only for k <= 11: a point, a segment, and
  a triangle.
- For k = 13..21 it is never vertex-transitive under any of these groups. For k = 13 (compressed words: dim 4,
  7 vertices, 6 facets, 15 edges, groups of order 12) the vertex orbits are [1,6]. The facets for k = 21 were not
  computed.

### 4.4 The honest "polyhedron per class" constructions: all refuted

| construction | test | verdict |
|---|---|---|
| (e1) the class as a vertex subset of the regular 2^m-gon, with multiplication by a in {-1, 3, 5} | is aR_k = R_k? is R_k a union of <a>-orbits? | aR_k = R_k never holds for a != 1, so **refuted** for k >= 11. The orbit {a^j R_k} of the *set* is transitive only tautologically |
| (e2) the parity words under the cyclic shift (Z/m on the m-cube) | is the class closed under the shift? | never, for s >= 1 (first bit 1, last bit 0): **refuted**. Each necklace contains at most one admissible word (cycle lemma), so N(s) <= #necklaces. That is Winkler's bound in A100982 (Dvoretzky-Motzkin / Raney) |
| (e3) dihedral symmetry of the (k,s) ray arrangement | can a rotation or reflection preserve it? | impossible: all rays lie in a sector narrower than 45 deg, and the reflection test fails. **Refuted** |

**Tautological orbit pieces.** Each vertex orbit of the isometry group of conv(class) is vertex-transitive by
construction, and always a product of regular simplices.
- The pieces that are vertex- *and* facet-transitive are only the triangle Delta2 (k = 11, 16, 19, 21) and the 4-D 3-3
  duoprism Delta2 x Delta2 (k = 16, 21).
- The only 3-D pieces are triangular prisms Delta2 x Delta1, which have two facet orbits.
- **No noble polyhedron arises, even as a piece, for k <= 21.**

**Side observation (suggestive; not proved; probably known).** For s <= 64, N(s) equals the number of necklaces exactly
at s = 1, 3, 5, 17, 29, 41. These are exactly the s where m/s is a record upper approximation of log2 3: 2/1, 5/3, 8/5,
27/17, 46/29, 65/41.

---

## 5. The butterfly: resemblance only (unrelated)

**What each "butterfly" is.**
- **Hofstadter.** The butterfly plot (`scripts/eisenstein_rules/hex_hofstadter.py`) shows the Bloch-Hamiltonian
  energy spectrum against the magnetic flux per triangle. It is a set in the (flux, energy) plane, with no vertices,
  edges or cyclic order.
- **Stephanoid.** The "butterfly" face is a 4-vertex antiparallelogram: the legs and diagonals of an isosceles
  trapezoid. It has one mirror, so it is not isogonal (section 1.5).

The two share only the word. No literature connection was found or is expected.

**What the data does say about crossed quadrilaterals (established; `bowtie_scan.py`, `lattice_3d.py`).**

1. **Parallelogram lemma (elementary).** A 4-cycle with holonomy -1 runs z, fz, -z, -fz. Its diagonals bisect each
   other at 0, so it is a parallelogram (or collinear), never crossed. Squares (h = +-i) are convex too. **A crossed
   4-cycle therefore needs trivial holonomy, h = 1 with e_q = 4.**
2. **The census found none.**

   | lattice | maps scanned | 4-cycles | shapes |
   |---|---|---|---|
   | Z[i] resonance | all 1125 primes q < 20000 x 2 associates = 2250 maps, \|a\|,\|b\| <= 60 | 60,146 | all squares (h = +-i, 30,073 each) |
   | Z[w] resonance | 1124 primes x 3 associates = 3372 maps | 61,597 | all convex h = -1 parallelograms (diagonal angle min 81.8, median 89.8 deg; diagonal ratio min 0.866, median 0.995): near-squares |
   | digitised rotations on Z[i] | phi = 0..180 deg in steps of 0.05, \|z\| <= 40 | 79,427 | all squares (only at phi in [60.05, 120] deg) |
   | digitised rotations on Z[w] | same grid | 36,174 | all parallelograms (only at phi in [76.8, 103.2] deg) |
   | Z^3 rotations | 156 classes | 6,242 planar (origin), 5,973 (centre) | 0 crossed |

   - In every row there are **0 crossed 4-cycles, 0 of stephanoid type, and 0 in the PC(6,3,1) affine class (2, 1/2).**
     Every 4-cycle found is affinely a square.
   - The rotation census is provably complete at 3518 (Z[i]) and 3534 (Z[w]) of the 3601 angles. It is incomplete
     within about 1 deg of multiples of 90 deg.
   - The vectorised maps match `gauss.make_rule` and `modulus_scan2.make_rule` with 0 mismatches on 12 test primes.
3. **The real crossed-quadrilateral statement.** The PC(6,3,1) face (1,-1), (2,1), (-1,1), (1,2), with sides sqrt5, 3,
   sqrt5, 3 and affine invariants (s,t) = (2, 1/2), **is** a Z^2 lattice polygon: it lies in the plane z = 0 of Z^3.
   But **no lattice rotation produces it, or any other bow-tie, as a cycle.**

   A proof that digitised rotations never have h = 1 4-cycles is open (thread 2).

---

## 6. Hurwitz quaternions and the 24-cell   (item 5: `hurwitz_rule.py`; skeptics `verify_hurwitz-24cell_{0,1}`)

**Setup.** H is the Hurwitz order. Its 24 units 2T are the vertices of the 24-cell. The prime above 2 is pi = 1+i, with
P = piH. Conventions: multiplication on the left, division by pi is left division, and the units act on the right.

### (a) Residues (established; standard: Conway-Smith 2003 ch. 5; Voight, *Quaternion Algebras*, GTM 288, ch. 11)

- **The ideal.** P is two-sided, since pi u pi^-1 lies in 2T (i -> i, j -> k, k -> -j). P^2 = 2H, and z is in P iff
  N(z) is even.
- **Counts.** For k = 1..5:

  | k | 1 | 2 | 3 | 4 | 5 |
  |---|---|---|---|---|---|
  | \|H/P^k\| | 4 | 16 | 64 | 256 | 1024 |
  | coprime classes | 3 | 12 | 48 | 192 | 768 |
  | classes hit by the 24 units | 3 | 12 | 24 | 24 | 24 |

- **Mod P:** the units fall into 3 classes of 8. The kernel is Q8 = {+-1, +-i, +-j, +-k}, and H/P = F_4.
- **Mod 2H:** the units form the 12 pairs {u, -u}. The unit residues equal the coprime residues *as sets* only for
  k = 1 and 2. **They are never in one-to-one correspondence**, since 24 is never 3 x 4^(k-1).
- **Groups.** (H/2H)^* is isomorphic to 2T/{+-1}, which is A_4; this was made explicit through 2T's action on its 4
  Sylow-3 subgroups. (H/P^3)^* is isomorphic to 2T x C_2 via the explicit map (u, e) -> u c^e with c = -(i+j+k).
- **Comparison.** On Z[i] (mod lam^3) and Z[w] (mod 3) the units *are* in bijection with the coprime residues. A
  Hurwitz "direction" is a unit up to sign, read mod 2H. Possible prior art for the H/2H fact is Chebolu-Lockridge,
  arXiv:1304.0143, which we have not opened.

### (b) Direction and Voronoi rules (established structure; suggestive fates)

- **Tiers.** Over the 24 units, the patterns of 0 / 1 / 2 forced divisions are 16 / 6 / 2. This holds for all 21
  coprime multipliers mu with 1 < N(mu) <= 15. The top tier is rho = +-dir(mu).
- **Extra divisions.** Over all coprime residues mod P^6 (3072) and P^7 (12288), the extra divisions have
  P(extra >= j) = 4^-j **exactly**. So the first-moment critical norm is 2^(k + 1/3): 5.040, 10.079 and 20.159 for
  k = 2, 3, 4. This is the Möller / Matthews-Watts method in a new instance, with N(P) = 4.
- **Equivariance.** Ties are broken by keys that are invariant under right multiplication by units, so the rules
  commute exactly with right unit multiplication (9600/9600).
- **Fates** on the window |coords| <= 6 (49,296 points, 92 runs, 3000 steps; "cap" = N > 10^12):

  | N/crit | reach a cycle | cross the cap |
  |---|---|---|
  | <= 0.84 | 100% | |
  | 0.89-0.94 | >= 99.2% | |
  | 0.99 | 81-99.7% | 0.08-11.9% (zero drift, so this is not evidence of divergence) |
  | 1.04 | 49-57% | 19-41% |
  | 1.09 | 1.4-59% | |
  | >= 1.29 | <= 20% | 80-100% |

### (c) Resonance rule: z in qH -> q^-1 z, else z -> round_H(rho z), rho = qbar^2/p (established structure)

- **One angle, not two.** Left multiplication by rho is a **left-isoclinic** rotation with a single angle,
  cos(alpha) = (2 Re(q)^2 - p)/p. The expected 2-torus of rotation numbers does not occur for this rule; it would need
  a two-sided map. The literal map round(qbar z/p) is a contraction, and every orbit reaches 0 by step 9.
- **The sweep.** It covers all Hurwitz primes of norm 5, 13 and 17 up to sign and the symmetries of H: 28 classes.
  The 4 classes with Re q = 0 give T(z) = -z and were not swept. On the other 24:
  - **every window orbit became periodic**, within 262-14,384 steps;
  - there are 38,264 cycles in 3,414 classes;
  - right-equivariance holds 24000/24000 per prime;
  - C u is a cycle for every unit u, each class has 24/ord(h) members, and e = e_q ord(h);
  - **the vertex orbits under right multiplication by units equal e_q for every class.**
- **Holonomy.** The holonomy is the unit nearest the exact rotation z0^-1 rho^{e_q} z0:
  - guaranteed by the covering-radius bound in 1602/1602 classes (max distance 0.392), and observed in 3300/3414
    overall;
  - all 7 conjugacy classes of 2T occur;
  - orders: {1: 603, 2: 2071, 3: 210, 4: 221, 6: 309}, so h = +-1 in 78%;
  - suggestive: for 23 of 24 primes the dominant e_q has e_q theta within 0.039 of a multiple of 1/2.
- **The e_q = 1 classes are the 24-cell's Hopf fibrations (established; instantiates classical 24-cell geometry;
  analogous to nobility).**
  - There are 241 such classes, by holonomy order {6: 41, 4: 84, 3: 83, 2: 31, 1: 2}.
  - All 208 with order >= 3 are exactly planar, equal-edged and centred at 0.
  - Each class is z0 2T: a scaled 24-cell split into 4 Clifford-parallel great hexagons, 6 squares, 8 triangles, 12
    antipodal pairs or 24 points.
  - The polygon order is predicted by cos(alpha) in 235/241 classes.
  - This is Hill's G(F) with G = 2T, transitive on vertices and on polygons. But it is **a compound of disjoint
    polygons, not a polytope**: Hill lists noble n-polytopes (vertex- and facet-transitive) as open for n > 3.
  - At |coords| <= 9 (235,296 points; 3 primes), the counts of e_q = 1 classes are unchanged: 8 / 6 / 10.
- **H contains the 2D dynamics exactly.**
  - For the 6 Gaussian primes, the in-plane H cycles equal the `gauss.py` cycles.
  - For q in Z[w_H] (w_H = (-1+i+j+k)/2): 0 mismatches against `eisenstein_rules` on 624 points each, and every
    in-plane cycle (28 / 42 / 24) is among that code's hex cycles.
- **Ties (open caveat).** 12 of the 24 primes have no rounding ties. The others have up to 951,744, with up to 106,816
  decided only by the last key. On those 12 primes the statistics depend on the (equivariant) tie convention.
- **Literature (open).** About nine searches found no Collatz-type map on a quaternion order and no 4D study of
  digitised rotations. Kionke 2017 is the template, but his multipliers are scalars. That is "not found", not "does
  not exist".

**Relation to the owner's question.** A residue class mod (1+i)^k is the closest analogue of a dropping class here. Its
groups are A_4 and 2T x C_2, but no Hurwitz stopping-time classes were computed (thread 1).

---

## 7. Table: noble polyhedra <-> lattice Collatz

| # | noble-polyhedra side | lattice / Collatz side | status | relation | where |
|---|---|---|---|---|---|
| 1 | noble = G(F): one vertex orbit, one face orbit of a finite group | unit-equivariant map: units permute cycles, {uC} = G(C) with G = U | established | **instantiates**, trivially; the result is a *compound of polygons* | 2.1, 2.2, 6 |
| 2 | vertex-transitivity | e_q = 1 (the cycle lies in one unit orbit), which gives a regular polygon centred at 0 | established (lemma; one direction) | instantiates (elementary group theory) | 2.1 |
| 3 | noble polygon = regular star {n/d} | cycle polygon = lattice-perturbed {e/w}, w = round(e theta') | selection rule established; winding law empirical; open as theorem | analogous (regular only for e in {1,2,4} or {1,2,3,6}) | 3 |
| 4 | regular T, O, C | cycles of the exact lattice rotations | established for the origin-centred, O_h-aligned copies; **refuted** as a universal statement | instantiates, trivially (no digitisation acts) | 2.3(a) |
| 5 | tetragonal disphenoids (prismatic family) | G(C) of genuinely digital 3-cycles, N = 17, 29, 35, 43 | established (finite search) | instantiates G(F) with F a digital cycle | 2.3(b) |
| 6 | rhombic disphenoids | lattice cycles | not found (0 of 2312) | unrelated as far as tested | 2.3(b) |
| 7 | stephanoid PC(6,3,1): vertex set | two 6-cycles of f_{2+i+j+k}; f\|V = exact R60 completes D_6h | established | analogous (a half model) | 2.5 |
| 8 | stephanoid / ID-1,3,5 faces: crossed quadrilaterals | 4-cycles of lattice rotations (all squares or parallelograms) | **refuted** (0 crossed in every scan) | unrelated | 5 |
| 9 | 130 icosahedral noble polyhedra | any lattice | **refuted** (5-fold trace phi irrational) | unrelated; nearest is a skew {5,5} on Jessen's icosahedron (phi -> 2) | 1.6, 2.3(c) |
| 10 | 13 parametric octahedral noble polyhedra | any lattice | **refuted** (irrational ratios, degree 2-5) | unrelated | 1.6 |
| 11 | D6h symmetry of PC(6,3,1) on two A2 layers | hex lattice = body-diagonal plane of Z^3; A2-rounded 3D map = hex map | established | instantiates (elementary embedding) | 2.4 |
| 12 | vertex set of a noble polyhedron (finite orbit) | dropping class Set_k (infinite, Z-actions only) | established negative | **unrelated** | 4.2 |
| 13 | finite transitive group on vertices | affine / dihedral / tree group on R_k | **refuted** for 11 <= k <= 166 (2-group obstruction) | unrelated | 4.3 |
| 14 | vertex-transitive polytope | conv(parity words of a class) | **refuted** for k = 13..21; tautological pieces Delta2, Delta2 x Delta2 | unrelated | 4.3, 4.4 |
| 15 | dihedral star arrangement | (k,s) pencil rays | **refuted** | unrelated | 4.4 |
| 16 | noble polytope in 4D | e_q = 1 Hurwitz classes = Hopf fibrations of the 24-cell | established | analogous (a vertex- and polygon-transitive compound, not a polytope) | 6(c) |
| 17 | residue classes behind a dropping class | Hurwitz residues mod (1+i)^k (A_4, 2T x C_2) | established algebra; dynamics not computed | analogous | 6(a) |
| 18 | crossed-quadrilateral "butterfly" face | Hofstadter butterfly (an energy spectrum) | name only | **unrelated** | 5 |

---

## 8. Files and figures

| file(s) | item | what it does or produces |
|---|---|---|
| `item1_catalogue.py`, `.log`, `.stdout`, `item1_results.json`, `item1_breakdown.png` | 1 | parses Hill's Tables 5-9 (146 rows); tallies; Appendix-A arithmetic and dual checks; lattice realisability; stephanoids for n <= 12; exact PC(6,3,1). Figure: the 146 by orbit type and symmetry, plus the stephanoid face as a crossed isosceles trapezoid |
| `item1_facetings.py`, `.log`, `.json`, `.stdout`, `item1_face_gallery.png` | 1 | re-derives all 146 from Hill's minimal polynomials; errata; face geometry (turning numbers, crossings, isogonality); stephanoid faces and the PC = 2 AC compound rule. Figure: faces drawn in their own planes |
| `item1_lattice_orbits.py`, `.log`, `.json`, `.stdout` | 1 | 276 integer-point orbits; octahedral coordinate-ratio degrees; snub cube = tribonacci; PC(6,3,1) on L = A2 (+) Z(1,1,1) |
| `sources/*.txt` | 1 | **full texts of third-party papers** (Hill 2026: pypdf, layout and raw extractions; Grünbaum hollow faces; Mikloweit 2020). **Do not commit or publish.** Adding them to `.gitignore` is the owner's call |
| `lattice_polygons.py`, `.log`, `.json`, `.stdout`, `polygeom.py` | 2 | Z[i] cycle polygons: winding, selection rule, symmetry census, compounds, fit scaling, kick spectrum |
| `lattice_polygons_gallery.png`, `lattice_compounds.png`, `lattice_fit_scaling.png` | 2 | cycles against their best-fit regular stars; unit-orbit compounds; residual against period |
| `hex_polygons.py`, `.log`, `.json`, `.stdout`, `hex_polygons_gallery.png`, `hex_compounds.png` | 2 | the same for Z[w] (6 primes). Its docstring's "ties ARE possible" is wrong for split p (section 2.2) |
| `bowtie_scan.py`, `.log`, `.json`, `.stdout`, `bowtie_scan.png` | 2 | crossed-4-cycle census over 5,622 resonance maps and 2 x 3,601 rotation angles. Figure: 4-cycles by shape (parallelograms / squares), no bow-ties |
| `lattice_3d.py`, `.log`, `.json`, `lattice_3d_hits.png`, `lattice_3d_hexplanes.png` | 3 | digitised 3D rotations; G(C) searches about the origin and the centre; coverage test; hex plane; PC(6,3,1). Figures: Hill's G(F) with F a cycle (12 panels); hex-plane cycles, A2 vs cubic rounding, O_h-orbits |
| `dropping_symmetry.py`, `.log`, `.json`, `dropping_symmetry_pencil.png` | 4 | Terras structure; 2-group obstruction; hyperoctahedral and tree stabilisers; class polytopes; Paper-2 pencil and rays; constructions e1-e3. Figure: stopping points, circles and rays (k <= 8), and one ray per class for k <= 21 |
| `hurwitz_rule.py`, `.log`, `.json`, `hurwitz_rule.png`, `hurwitz_rule_classes.png` | 5 | residues mod (1+i)^k; direction and Voronoi rules, tails and fates; resonance sweep over 24 primes. Figures: 24-cell; an e_q = 1 class as 4 hexagons on a 24-cell; a 4D cycle and its star-polygon section; fates; tails; holonomy by order; Re(h) against cos(e_q alpha) |
| `verify_noble-facts_{0,1}.*`, `verify_lattice-polygons-2d_{0,1}.*`, `verify_lattice-3d_{0,1}.*`, `verify_dropping-class-symmetry_{0,1}.*`, `verify_hurwitz-24cell_{0,1}.*` | skeptics | independent re-implementations; their corrections are applied above and listed in section 10 |

`*.stdout` files are console captures that duplicate the `.log` files. `approximants/` is empty and was not produced by
these items. Related READMEs: `scripts/gaussian_rules/README.md`, `scripts/eisenstein_rules/README.md`; Paper-2
geometry in `collatz/geometry.py` and `docs/Explorations/Hopf Fibration.md`. No file in `site/` or `docs/` was edited,
and nothing was committed.

---

## 9. Open threads, ranked by promise

**Do first (hygiene, not research):**
1. Read Overholser 2026 (SSRN) before calling anything about Gaussian rotation cycles new, in sq or here.
2. Keep `sources/*.txt` out of git.
3. Fix the library modulus counters (`task_b639d2ea`).

**Ranked threads:**

1. **Stopping-time classes of a unit-equivariant lattice rule: the one construction that touches the owner's actual
   objects.**
   - The elementary remark, not computed here: if f(zu) = f(z)u and N(zu) = N(z), then the stopping time satisfies
     sigma(zu) = sigma(z). So *every stopping-time class of such a rule is a union of unit orbits*: regular squares on
     Z[i], hexagons on Z[w], and 24-cells on H.
   - On Z no finite group acts, since 3n+1 does not commute with n -> -n. On these lattices a finite group acts
     automatically, so the 2-group obstruction of section 4 may change.
   - What to compute: classify the residues mod lam^k (Z[i] direction rule), mod pi^k (hex) and mod (1+i)^k (Hurwitz
     tier-2 rule) by their admissible division patterns (an F_2 / F_3 / F_4 analogue of Terras parity vectors). Count
     them against A100982, and ask which classes are single unit orbits.
2. **Prove that digitised rotations have no trivial-holonomy 4-cycles.** This closes the bow-tie question. Write
   f = u g with g a rotation by |eps| <= 45 deg (Z[i]) or <= 30 deg (Z[w]); then f^4 = g^4, so the question is whether
   a small-angle digitised rotation has period-4 points. The census is incomplete within about 1 deg of multiples of
   90 deg.
3. **Prove the winding law w = round(e theta')**, lifting the holonomy formula h = unit nearest rho^{e_q} from mod 4 to
   an exact integer. The dominance margin is >= 3.375 in every cycle, which suggests a kick-bound proof.
4. **Catalogue the noble compounds found** against known lists; Hill Sec 5.3 lists noble compounds as future work. They
   are:
   - 2, 4, 6 and 12 tetragonal disphenoids (symmetries D_4h, T_d, O_h);
   - 4 hexagons on the cuboctahedron;
   - D6-orbit 12-gons;
   - the 24-cell fibrations.
5. **Extend the 3D search.**
   - Even N: the cube and octahedron faces off O_h need N = 18 and 36.
   - The centres (1/2,0,0) and (1/2,1/2,0), whose stabiliser is D_4h.
   - N > 50, to see whether the near-regular disphenoids follow the sqrt2 convergents (c/b = 3/2, 4/3, 7/5, 10/7
     already).
   - Other Z^3 embeddings of PC(6,3,1), for a face-transitive lattice D_3d.
6. **Hurwitz continuation.**
   - Two-sided maps z -> round(a z b / p), which give a genuine 2-torus of rotation numbers.
   - Lipschitz-only rules (8 units, the 16-cell).
   - Tie-convention dependence on the 12 tie-heavy primes.
   - Whether each prime has finitely many e_q = 1 classes (plausible reason: round(rho z0) = z0 h forces
     |z0| |rho - h| <= 1/sqrt2).
   - The dominant e_q against the continued fractions of 2 theta and 6 theta.
7. **Kick spectrum.** Explain why the kicks along closed cycles are depleted near the resonant mode (actual/white 0.68,
   proportional to e^-0.15 within a prime). Extend the hex sample to all q = 1 mod 3 below 1000 and to all 3
   associates before trusting the hex slope 0.374.
8. **Dropping-class polytopes.**
   - Prove that conv(class) is never vertex-transitive for s >= 5; the facets for k = 21 were not computed.
   - Check Winkler's paper for "N(s) = #necklaces iff m/s is a record upper approximation of log2 3" (observed for
     s <= 64).
9. **Literature and errata.**
   - Hill's .OFF library, which needs the owner's approval to download (GPL-3.0). It would settle the I-2/I-3 labels
     and cross-check our face geometry.
   - Grünbaum 2003, "Are your polyhedra the same as my polyhedra?", for the PC = 2 x AC compound case.
   - Possibly send the Appendix A/B errata to Hill.
   - The Stella forum and Polytope Wiki pages returned 403.
10. **Hofstadter butterfly vs stephanoid faces:** none. They are unrelated, and nothing remains to test.

---

## 10. Skeptic corrections applied

1. **Noble polyhedra, definition** (`verify_noble-facts_0`; not refuted).
   - The diamond condition now includes the [vertex, face] section: "each vertex of a face lies on exactly 2 edges of
     that face, so faces cannot revisit vertices".
   - "Effectively hollow faces" is now marked as an interpretation.
   - "Hill is stricter: no skew faces" is corrected: Grünbaum's hollow-faced polyhedra already have planar faces.
     Hill's real extra restrictions are listed in 1.1.
   - Hill's ref [10] dates Grünbaum 1993.
2. **Noble polyhedra, count** (`verify_noble-facts_1`; not refuted).
   - Thm 1.1 now carries its qualifier, "up to the canonical mapping given in Definition 3.15".
   - The re-derivation is "a consistency check, not a completeness proof". The 146 are pairwise non-similar.
   - tI-5.6 is "most likely" {6,6}.
   - The Appendix-B mismatches (sD-3, sD-16, gD-15) may be extraction errors.
3. **2D lemma** (`verify_lattice-polygons-2d_0`; not refuted).
   - "Theorem" became "lemma". Only e_q = 1 => regular is proved; the converse is observed.
   - Hex ties are impossible for split p, so the `hex_polygons.py` docstring is wrong.
   - Missing triangles, digons and h = +i are artefacts of the associate (digons at q = 7, triangles at q = 13).
   - `lattice_polygons.log`'s "2D-noble" wording is inconsistent; a convention is fixed in 1.7.
   - Equivariance is now exhaustive (3,250,080 checks).
4. **Winding law** (`verify_lattice-polygons-2d_1`; not refuted, status split).
   - The selection rule and centroid = 0 are proved. The winding law is "established empirically; open as a theorem"
     (35,219 cycles, each certified).
   - theta' is now taken in (-1/2, 1/2].
   - The mode identity is not evidence.
   - Caveat added for gcd(e,w) > 1 (233/10341 and 37/810).
   - Reeve-Black & Vivaldi is now "analogous context only".
   - The law is linked to the holonomy formula.
5. **3D exact rotations** (`verify_lattice-3d_0`; **REFUTED as stated**).
   - The universal sentence is withdrawn: "Scope limit: this does NOT cover all regular lattice polyhedra". The
     counterexample cube is +-(1,2,2) +-(2,1,-2) +-(2,-2,1), with faces from N = 18 and N = 36.
   - Half-integer-centred copies need the centre maps.
   - Attributing the G(F) construction to Grünbaum 1994 was loose; it is Hill Def 3.1, Lemmas 3.2-3.3.
6. **3D search** (`verify_lattice-3d_1`; not refuted).
   - The "everything else" list is completed: mixed 87/138, non-unicursal 2/1, and a skew {5,5} compound counted as a
     polyhedron compound.
   - "Near-regular" is false for (1,1) and (1,2) (ratios 1.22, 1.15).
   - The scope is stated: odd N 3..50, G <= O_h, boxes.
   - The absence of stephanoids is "forced in advance by Hill's classification plus item 1".
   - T, O and C come only from exact O_h action.
   - The build's "re-verified with exact Fraction arithmetic" had no saved code; it now rests on `verify_lattice-3d_1`.
   - The search was extended to N <= 99 (34 / 13 polyhedra; a rotated tetrahedron at N = 69).
7. **Terras structure** (`verify_dropping-class-symmetry_0`; not refuted).
   - Every statement is scoped to n <= 2^20. "The all-n form ... is Terras's open coefficient stopping time conjecture
     and is NOT claimed."
   - The mod-2^k form is a corollary (at k = 21, 10880/21760 realised).
   - The library check was extended to 2^17 plus 50,000 random n. N(s) was checked against OEIS up to s = 32.
   - The docstring formula k = ceil(s log2 6) fails at s = 0.
8. **2-group obstruction** (`verify_dropping-class-symmetry_1`; not refuted).
   - The trivial affine stabiliser is "Computed (not proved for all k)": k <= 32, open beyond.
   - The tree stabiliser is never transitive for 11 <= k <= 26.
   - R_k = Set_k is Terras's conjecture.
   - The tree isomorphism is classical (Terras, Everett, Lagarias 1985).
   - This is no obstruction for arbitrary permutation groups.
   - |D_{2^m}| = 2^(m+1) only for m >= 2.
9. **Hurwitz residues** (`verify_hurwitz-24cell_0`; not refuted). Classified as standard (Conway-Smith; Voight GTM 288).
   The unverifiable remark that this "corrects the previous run's docstring" is dropped.
10. **Hurwitz groups** (`verify_hurwitz-24cell_1`; not refuted).
    - The isomorphisms are made explicit: A_4 via the Sylow-3 action; "(u, e) -> u c^e is an isomorphism from 2T x C_2
      onto (H/P^3)^*", with c = -(i+j+k).
    - The Z[i] and Z[w] analogues are set bijections.
    - Chebolu-Lockridge is flagged as possible, unopened prior art.

**Premise corrections made by the build items themselves:**
- the stephanoid faces are not isogonal (1.5);
- "nothing beyond the identity survives" on parity words is refuted for small classes (4.3);
- the expected 2-torus of rotation numbers does not occur for the left-isoclinic Hurwitz rule (6(c));
- run-1 errors fixed: the Möbius stabiliser of the pencil (4.2), the meaning of Wagon's mean (4.1), and the k range
  11..166 (4.3).
