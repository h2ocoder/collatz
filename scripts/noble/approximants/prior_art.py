"""
prior_art.py -- ITEM E: prior-art and novelty audit for thread 1
("lattice Collatz-type maps / digitised rotations as a rational-approximation machine for the noble
polyhedra; exact versions in higher-rank lattices Z[phi]^3 = Z^6, Z[zeta5] = Z^4").

This script only ASSEMBLES the literature catalogue gathered by web search / reading in this session
(WebSearch + WebFetch; PDFs read with pypdf where they were reachable) and merges in the computed
side-checks of prior_art_fieldcheck.py (Hill 2026 Appendix B Table 10 field classification, exact
Q(sqrt5) similarity test for the two sqrt2-located icosahedral orbits, Fibonacci/Pell ladder
constants).  Output: prior_art.json and prior_art.log in this directory.

Every source entry records HOW it was read ("full_text", "abstract", "search_summary",
"secondary_source", "bibliographic_only"), what statement was verified, and how the thread's
statement relates to it: "instantiates" (our object/statement is literally a case of theirs),
"analogous" (same method or phenomenon in a different setting), "unrelated".
Novelty labels for the planned claims: "known", "known-method-new-instance",
"not-found-in-literature".  Nothing here is a claim about the Collatz conjecture or RH.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import prior_art_fieldcheck as fc

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "prior_art.json"
OUT_LOG = HERE / "prior_art.log"

SOURCES = [
    # ------------------------------------------------------------------ (a) Jessen / pseudo-icosahedra
    {"id": "jessen1967", "topic": "a",
     "citation": "B. Jessen, 'Orthogonal icosahedra', Nordisk Mat. Tidskr. 15 (1967) no. 2, 90-96.",
     "read": "secondary_source (en.wikipedia.org/wiki/Jessen's_icosahedron fetched; original not read)",
     "verified": "Vertices = cyclic permutations of (+-2,+-1,0) (12 points); 8 equilateral + 12 isosceles "
                 "faces, 24 short convex + 6 long concave edges; all dihedral angles 90 degrees; "
                 "pyritohedral symmetry T_h; vertex-transitive; 'shaky' (not infinitesimally rigid).",
     "relation": "instantiates",
     "note": "Our V_2 = cyclic perms of (0,+-1,+-2) IS Jessen's vertex set. Jessen's polyhedron is one "
             "faceting of V_2 (20 triangles); our skew {5,5} (12/30/12, T_h) is a different faceting "
             "of the same 12 points."},
    {"id": "coxeter_rp_3_7", "topic": "a/c",
     "citation": "H.S.M. Coxeter, Regular Polytopes, Sect. 3.7 (icosahedron inscribed in octahedron); "
                 "family credited to Alicia Boole Stott (as reported by the Wikipedia Jessen page).",
     "read": "secondary_source (Wikipedia 'Jessen's icosahedron' and search summary; book not opened)",
     "verified": "A continuous family of 12-point icosahedra (8 equilateral + 12 isosceles faces) obtained "
                 "by dividing the octahedron's edges in a fixed ratio, running octahedron -> regular "
                 "icosahedron (golden section) -> cuboctahedron.",
     "relation": "analogous",
     "note": "The rational members of this family are exactly the pseudo-icosahedra (0,+-q,+-p); "
             "Coxeter does not (as far as read) discuss rational/lattice approximants."},
    {"id": "koca2016_pyritohedral", "topic": "a/c",
     "citation": "N.O. Koca, M. Koca, A. Al-Mukhaini, A. Al-Qanobi, 'Quaternionic representations of the "
                 "pyritohedral group, related polyhedra and lattices', arXiv:1506.04600 (2015); "
                 "SQU J. Sci. 21(2) (2016) 140-150.",
     "read": "full_text (arXiv PDF, pypdf)",
     "verified": "Sect. 4.4 'Fibonacci sequence of pseudoicosahedra': choosing x = F_{n+1}/F_n 'leads to an "
                 "infinite sequence of pseudoicosahedra in the simple cubic lattice'; listed members "
                 "{(+-2,+-1,0) cyclic} (x=1), {(+-3,+-2,0)} (x=2), {(+-5,+-3,0)} (x=3/2), {(+-8,+-5,0)} "
                 "(x=5/3); same for the dual pyritohedron and a 30-vertex pseudoicosidodecahedron; "
                 "Discussion: these Fibonacci sequences approach the limiting regular polyhedra. "
                 "Pyritohedral group T_h written with quaternions. No convergence rates, no star/noble "
                 "polyhedra, no dynamics.",
     "relation": "instantiates",
     "note": "Direct prior art for the Fibonacci ladder of the icosahedron / dodecahedron / "
             "icosidodecahedron vertex sets on Z^3; V_2 is their first member."},
    {"id": "goucher2013_blog", "topic": "c",
     "citation": "A.P. Goucher, 'Rational approximations to Platonic solids', Complex Projective 4-Space "
                 "(blog), 22 Sep 2013, cp4space.hatsya.com.",
     "read": "full_text (blog post fetched)",
     "verified": "Icosahedron approximants = convex hull of even permutations of (+-x,+-y,0), x,y consecutive "
                 "Fibonacci numbers; dodecahedron approximants from even perms/sign changes of (x,z,0) and "
                 "(y,y,y), x<y<z consecutive Fibonacci; quality measured by normalised edge-length "
                 "variance; conjectured optimal; no formal rates.",
     "relation": "instantiates", "note": "Non-refereed blog; same ladder as Koca et al."},
    {"id": "baez_week241_and_2011", "topic": "c",
     "citation": "J. Baez, This Week's Finds in Mathematical Physics, Week 241; and 'Fool's Gold', "
                 "Azimuth blog, 12 Sep 2011 (comment by J. Kjellman citing Hintze, Handbuch der Mineralogie).",
     "read": "full_text (both pages fetched; date of Week 241 not verified in this session)",
     "verified": "Sequence of dodecahedra with face normals (B,A,0), A,B consecutive Fibonacci numbers, "
                 "approaching the regular dodecahedron; pyrite's common pyritohedron is the 2/1 member, "
                 "3/2 occurs in nature (citing Angell); comment reports pyrite forms (5.3.0) and (13.8.0) "
                 "in Hintze's handbook.",
     "relation": "instantiates",
     "note": "Physical realisation of the Fibonacci ladder via the crystallographic law of rational "
             "indices; T_h is the symmetry of pyrite."},
    {"id": "pappalardo1993", "topic": "c/e",
     "citation": "F. Pappalardo, 'Approximate indexing of icosahedral polyhedra with Fibonacci numbers', "
                 "Phase Transitions 44 (1993) issue 1-3.",
     "read": "search_summary (Taylor & Francis page returned 403; abstract paraphrased by search engine)",
     "verified": "'Fibonacci Matrix Methods': auxiliary matrices with Fibonacci-number entries that "
                 "approximate the results of the standard five-fold rotation matrices of icosahedral "
                 "symmetry (used for indexing icosahedral polyhedra).",
     "relation": "analogous",
     "note": "Closest prior art found for 'integer (Fibonacci) approximants of the icosahedral rotations'; "
             "no digitisation/rounding dynamics as far as the abstract shows. Full text NOT read."},
    # ------------------------------------------------------------------ (b) quasicrystal approximants
    {"id": "elser_henley1985", "topic": "b",
     "citation": "V. Elser, C.L. Henley, 'Crystal and quasicrystal structures in Al-Mn-Si alloys', "
                 "Phys. Rev. Lett. 55 (1985) 2883-2886.",
     "read": "bibliographic_only (APS 403; Semantic Scholar metadata; secondary sources)",
     "verified": "Bibliographic data. Secondary sources (search summaries) attribute to it the "
                 "identification of cubic alpha-(AlMnSi) as the 1/1 rational approximant of the "
                 "icosahedral phase within cut-and-project.",
     "relation": "instantiates", "note": "Abstract not read in this session."},
    {"id": "duneau_katz1985", "topic": "b",
     "citation": "M. Duneau, A. Katz, 'Quasiperiodic patterns', Phys. Rev. Lett. 54 (1985) 2688-2691.",
     "read": "search_summary",
     "verified": "Systematised the projection (cut-and-project) method; 3D Penrose (icosahedral) tiling "
                 "obtained by projection from the 6D cubic lattice Z^6.",
     "relation": "instantiates", "note": "Basis of claims (4)/(5): icosahedral module = projection of Z^6."},
    {"id": "elser1986", "topic": "b",
     "citation": "V. Elser, 'The diffraction pattern of projected structures', Acta Cryst. A42 (1986) 36-43.",
     "read": "search_summary",
     "verified": "Method for structures obtained by projection, applied to the 3D generalisation of the "
                 "Penrose tiling; dense set of Bragg peaks with icosahedral symmetry.",
     "relation": "instantiates", "note": ""},
    {"id": "goldman_kelton1993", "topic": "b",
     "citation": "A.I. Goldman, K.F. Kelton, 'Quasicrystals and crystalline approximants', Rev. Mod. Phys. "
                 "65 (1993) 213 (erratum 65, 579).",
     "read": "bibliographic_only (APS 403)",
     "verified": "Bibliographic data only (review of approximants).",
     "relation": "instantiates", "note": "Content not read; cite as the standard review."},
    {"id": "bruhne2003", "topic": "b",
     "citation": "S. Bruehne, R. Sterzel, E. Uhrig, C. Gross, W. Assmus, 'Medium range real atomic structure "
                 "of face centred icosahedral Ho9Mg26Zn65', Phys. Rev. B (2003), arXiv:cond-mat/0302416.",
     "read": "full_text (arXiv PDF, pypdf)",
     "verified": "'A 3D rational Fibonacci p/q-approximant of the 6D hypercrystal is generated then using a "
                 "(rational) ratio of a pair of Fibonacci numbers p/q = F_{n+1}/F_n instead' of tau in the "
                 "cut-and-project matrix; 'Its Laue symmetry necessarily is a subgroup of 2/m-3-5, like m-3 "
                 "(cubic), mmm ... or 2/m'; a(3D) = 2 a(6D)(p tau + q)/sqrt(2+tau).",
     "relation": "instantiates",
     "note": "Accessible explicit statement of the tau -> F_{n+1}/F_n approximant construction and of "
             "m-3 (= T_h) as the cubic approximant symmetry. Replacing tau by p/q in the icosahedral "
             "star vectors (+-1, tau, 0)-cyclic gives the pseudo-icosahedron (0,+-q,+-p) -- this "
             "specialisation is our inference, not quoted."},
    {"id": "Th_maximal_subgroup", "topic": "b",
     "citation": "Group theory fact used throughout approximant crystallography (e.g. search summary: "
                 "'Cubic T(h) (2/m3) site symmetry is the highest crystallographic subgroup of the "
                 "noncrystallographic pseudo-icosahedral I(h)').",
     "read": "search_summary + standard group theory",
     "verified": "T_h = I_h intersect O_h (common subgroup of order 24) is the maximal crystallographic "
                 "subgroup of I_h.",
     "relation": "instantiates", "note": "Why every Z^3 approximant ladder of an icosahedral object is T_h."},
    {"id": "zappa2014", "topic": "b/e",
     "citation": "E. Zappa, E.C. Dykeman, R. Twarock, 'On the subgroup structure of the hyperoctahedral "
                 "group in six dimensions', Acta Cryst. A (2014), arXiv:1402.3136.",
     "read": "abstract",
     "verified": "Subgroups of the 6D hyperoctahedral group B6 isomorphic to the icosahedral group and "
                 "their crystallographic representations.",
     "relation": "instantiates", "note": "Exact integer action of I on Z^6 (claims 4, 5)."},
    {"id": "alsiyabi_koca2020", "topic": "b/e",
     "citation": "A. Al-Siyabi, N.O. Koca, M. Koca, 'Icosahedral polyhedra from D6 lattice and Danzer's "
                 "ABCK tiling', Symmetry 12 (2020) 1983, arXiv:2003.13449.",
     "read": "abstract",
     "verified": "Icosahedral Platonic and Archimedean solids (and Danzer's ABCK tetrahedra) obtained as "
                 "projections of D6 lattice vectors indexed by integer pairs.",
     "relation": "instantiates",
     "note": "Convex icosahedral polyhedra as Z^6/D6 orbit projections; no Kepler-Poinsot / noble cases."},
    # ------------------------------------------------------------------ (e) icosians
    {"id": "moody_patera1993", "topic": "e",
     "citation": "R.V. Moody, J. Patera, 'Quasicrystals and icosians', J. Phys. A 26 (1993) 2829-2853.",
     "read": "search_summary (Semantic Scholar abstract text via search)",
     "verified": "Quasicrystals in dims 1-4 from E8; the icosian ring (quaternions over Q(sqrt5)) gives both "
                 "physical-space and cut-and-project (double-dimension) interpretations; chain "
                 "E8 > D6 > A4 > A1xA1.",
     "relation": "instantiates", "note": ""},
    {"id": "conway_smith2003", "topic": "e",
     "citation": "J.H. Conway, D.A. Smith, On Quaternions and Octonions, A K Peters, 2003.",
     "read": "search_summary + reviews",
     "verified": "Icosians: quaternions with coefficients in Q(sqrt5) forming the binary icosahedral group "
                 "(order 120); their integer span is a ring that is the E8 lattice in 8D; Lipschitz and "
                 "Hurwitz integers.",
     "relation": "instantiates", "note": ""},
    {"id": "roth_luck1997", "topic": "e",
     "citation": "J. Roth, R. Lueck, 'Icosahedral coincidence rotations', arXiv:cond-mat/9706115 (1997).",
     "read": "abstract",
     "verified": "Coincidence rotations of 3D icosahedral discrete structures parametrised by icosian "
                 "quaternions; possible coincidence indices; catalogue for Sigma < 100.",
     "relation": "analogous",
     "note": "Exact 'rational' rotations of the icosahedral module (the Z[phi]-analogue of Lipschitz-"
             "quaternion rotations of Z^3). No rounding/digitisation."},
    {"id": "moody_morita2017", "topic": "e",
     "citation": "R.V. Moody, J. Morita, 'Discretization of SU(2) and the orthogonal group using icosahedral "
                 "symmetries and the golden numbers', arXiv:1705.04910 (2017).",
     "read": "abstract",
     "verified": "Infinite reflection group generated by five fixed reflections over Z[1/2, tau] (H4 root "
                 "system) approximates any element of SU(2) to any accuracy.",
     "relation": "analogous", "note": "Approximation of rotations by golden-number groups (reverse direction)."},
    {"id": "corradetti2026", "topic": "e",
     "citation": "D. Corradetti, 'Non-crystallographic systems of integers over composition algebras', "
                 "arXiv:2605.15075 (May 2026).",
     "read": "abstract",
     "verified": "Integer systems in composition algebras over the golden ring Z[phi]; recovers Moody-Patera "
                 "icosians; H2/H4 non-crystallographic cases. No dynamics, rounding or approximants.",
     "relation": "analogous", "note": ""},
    # ------------------------------------------------------------------ (d) digitised rotations
    {"id": "lhv1997", "topic": "d",
     "citation": "J.H. Lowenstein, S. Hatjispyros, F. Vivaldi, 'Quasi-periodicity, global stability and "
                 "scaling in a model of Hamiltonian round-off', Chaos 7 (1997) 49-66.",
     "read": "search_summary (AIP and Semantic Scholar pages 403)",
     "verified": "Round-off of a linear symplectic planar map with rational rotation number p/q gives a "
                 "permutation of Z^2; case q = 5 studied in detail; all orbits periodic; asymptotic scaling "
                 "of periodic orbits; quasi-periodicity of the phase portrait via a higher-dimensional "
                 "embedding; clustering like repetitive tilings.",
     "relation": "analogous",
     "note": "2D, 5-fold, golden-mean arithmetic: the closest prior art to 'an exact version in a "
             "higher-rank lattice' -- they already lift the round-off dynamics to a higher-dimensional "
             "torus/module."},
    {"id": "lv1998_lv2000", "topic": "d",
     "citation": "J.H. Lowenstein, F. Vivaldi, 'Anomalous transport in a model of Hamiltonian round-off', "
                 "Nonlinearity 11 (1998) 1321-1350; 'Embedding dynamics for round-off errors near a periodic "
                 "orbit', Chaos 10 (2000) 747-755.",
     "read": "bibliographic_only", "verified": "Bibliographic data.", "relation": "analogous", "note": ""},
    {"id": "bosio_vivaldi2000", "topic": "d",
     "citation": "D. Bosio, F. Vivaldi, 'Round-off errors and p-adic numbers', Nonlinearity 13 (2000) 309-322.",
     "read": "secondary_source (content as summarised in the Vivaldi survey, full text of survey read)",
     "verified": "For alpha = 2cos(2 pi theta) = q/p (p prime) the round-off map embeds into an expanding map "
                 "of the p-adic integers with complete symbolic dynamics.",
     "relation": "instantiates",
     "note": "Our 2D resonance rules (rotation by pbar/p) sit in this rational-trace regime (see memory "
             "prior-art-generalized-collatz-rings)."},
    {"id": "klv2002", "topic": "d",
     "citation": "K.L. Kouptsov, J.H. Lowenstein, F. Vivaldi, 'Quadratic rational rotations of the torus and "
                 "dual lattice maps', Nonlinearity 15 (2002) 1795-1842 (pages as cited by Vivaldi: 1795-).",
     "read": "abstract (iopscience page)",
     "verified": "Computer-assisted proofs for nonergodic piecewise affine torus maps with root-of-unity "
                 "eigenvalues; for quadratic-irrational trace ('eight maps') periodic orbits form finitely "
                 "many renormalisable families with exponentially increasing period plus finitely many "
                 "exceptional families; exact algebraic-number computation with units as scaling "
                 "parameters; duality with lattice maps representing rounded-off planar rotations gives "
                 "global periodicity on a full-density set. (Vivaldi survey: the eight cases are rotation "
                 "numbers with denominator 5, 8, 10, 12.)",
     "relation": "analogous",
     "note": "Exact Q(sqrt5) / Q(sqrt2) arithmetic + unit renormalisation for 5-fold and 8-fold "
             "round-off rotations: the 2D template for claims (5), (6) and for 'Fibonacci/Pell ladders "
             "realised by cycles' (exponentially increasing periods scaled by units)."},
    {"id": "vivaldi_survey", "topic": "d",
     "citation": "F. Vivaldi, 'The arithmetic of discretized rotations' (survey; recorded in project memory "
                 "as AIP Conf. Proc. 826 (2006); venue not re-verified this session), "
                 "webspace.maths.qmul.ac.uk/f.vivaldi/research/DiscretizedRotations.pdf.",
     "read": "full_text (PDF, pypdf)",
     "verified": "Map (x,y) -> (floor(alpha x) - y, x), alpha = 2cos(2 pi theta). Conjecture 1: all orbits "
                 "periodic -- 'proved only for finitely many parameter values, corresponding to the rotation "
                 "number theta being rational with denominator 5,8,10,12 (eight cases in all)' [KLV2002], "
                 "via exact scaling and computer-assisted proofs on a full-density set; all initial "
                 "conditions only for theta = 3/10; boundedness for theta = 1/5 in [ABPS]. Theorem 4: the "
                 "coding function is an isometric bijection of Z_p, and the survey notes 'a similar property "
                 "holds for the coding function of the p-adic version of the so-called 3x + 1 problem' "
                 "[Wirsching, Thm 10.4].",
     "relation": "instantiates",
     "note": "CORRECTION to project memory (prior-art-generalized-collatz-rings: 'the two literatures do "
             "not cite each other'): this survey explicitly compares the round-off coding function with "
             "the 3x+1 coding function and cites Wirsching's 3x+1 book."},
    {"id": "abps2006", "topic": "d",
     "citation": "S. Akiyama, H. Brunotte, A. Pethoe, W. Steiner, 'Remarks on a conjecture on certain integer "
                 "sequences', Period. Math. Hungar. 52 (2006) 1-17.",
     "read": "search_summary",
     "verified": "Periodicity of the integer sequences (discretised rotation / SRS) proved when lambda is the "
                 "golden ratio.", "relation": "analogous", "note": ""},
    {"id": "abps2008", "topic": "d",
     "citation": "S. Akiyama, H. Brunotte, A. Pethoe, W. Steiner, 'Periodicity of certain piecewise affine "
                 "planar maps', Tsukuba J. Math. 32 (2008) 197-251, arXiv:0704.3674.",
     "read": "abstract",
     "verified": "All integer sequences with 0 <= a_{k-1} + lambda a_k + a_{k+1} < 1 are periodic for "
                 "lambda in {(+-1 +- sqrt5)/2, +-sqrt2, +-sqrt3}.",
     "relation": "analogous",
     "note": "Exactly the golden (Fibonacci) and silver (Pell) quadratic cases, in 2D."},
    {"id": "abpt2006", "topic": "d",
     "citation": "S. Akiyama, H. Brunotte, A. Pethoe, J.M. Thuswaldner, 'Generalized radix representations "
                 "and dynamical systems II', Acta Arith. 121 (2006) 21-61.",
     "read": "search_summary", "verified": "Shift radix systems tau_r(a) = (a_2,...,a_d, -floor(r.a)).",
     "relation": "analogous", "note": ""},
    {"id": "akiyama_petho2013", "topic": "d",
     "citation": "S. Akiyama, A. Pethoe, 'Discretized rotation has infinitely many periodic orbits', "
                 "Nonlinearity 26 (2013) 871, arXiv:1206.3868.",
     "read": "abstract",
     "verified": "For every fixed lambda in (-2,2) the map (x,y) -> (y, -floor(x + lambda y)) on Z^2 has "
                 "infinitely many periodic orbits.", "relation": "analogous", "note": ""},
    {"id": "goetz2000", "topic": "d",
     "citation": "A. Goetz, 'A self-similar example of a piecewise isometric attractor', in Dynamical "
                 "Systems (Luminy-Marseille 1998), World Scientific 2000, 248-258.",
     "read": "search_summary",
     "verified": "Two-atom piecewise rotation with a self-similar (Sierpinski-like) structure of periodic "
                 "pentagons on its attractor.", "relation": "analogous", "note": ""},
    {"id": "akt2001", "topic": "d",
     "citation": "R. Adler, B. Kitchens, C. Tresser, 'Dynamics of non-ergodic piecewise affine maps of the "
                 "torus', Ergodic Theory Dynam. Systems 21 (2001) 959-999.",
     "read": "abstract",
     "verified": "Best-understood example: torus splits into discontinuity-orbit closure parts and a "
                 "full-measure union of periodic open octagons coded by a substitution / triadic odometer.",
     "relation": "analogous", "note": "8-fold (sqrt2) case."},
    {"id": "akiyama_harriss2011", "topic": "d",
     "citation": "S. Akiyama, E. Harriss, 'Pentagonal domain exchange', arXiv:1102.4310 (2011).",
     "read": "abstract", "verified": "Self-inducing pentagonal piecewise isometry; Pisot scaling constant.",
     "relation": "analogous", "note": ""},
    {"id": "lv2010_2014_2015", "topic": "d",
     "citation": "J.H. Lowenstein, F. Vivaldi: 'Approach to a rational rotation number in a piecewise "
                 "isometric system', Nonlinearity 23 (2010), arXiv:0909.3458; 'Renormalization of a "
                 "one-parameter family of piecewise isometries', arXiv:1406.6910 (2014); 'Continuous "
                 "self-similarity in parametric piecewise isometries', arXiv:1508.05885 (2015).",
     "read": "abstract",
     "verified": "Rotation number -> 1/4 limit; renormalisation with self-similar parameters in Q(sqrt2); "
                 "self-similarity iff parameters in Q(sqrt5) (one or both, two scenarios).",
     "relation": "analogous", "note": ""},
    {"id": "vivaldi2015_discrete_resonances", "topic": "d",
     "citation": "F. Vivaldi, 'Discrete resonances', Mod. Phys. Lett. B 29 (2015) no. 35-36.",
     "read": "search_summary",
     "verified": "Review: resonance for elliptic orbits must be reconsidered from scratch on discrete phase "
                 "spaces.", "relation": "analogous",
     "note": "Name overlap with our 'resonance rules'; cite when using the word."},
    {"id": "nouvel_remila2005", "topic": "d",
     "citation": "B. Nouvel, E. Remila, 'Configurations induced by discrete rotations: periodicity and "
                 "quasi-periodicity properties', Discrete Appl. Math. 147 (2005) 325-343.",
     "read": "abstract",
     "verified": "Local neighbourhood configurations of a discretised rotation coded by a subgroup of the "
                 "2-torus; characterisation of periodic configurations; quasi-periodicity for any angle.",
     "relation": "analogous", "note": "Static configurations (one application), not iteration."},
    {"id": "berthe_nouvel2007", "topic": "d",
     "citation": "V. Berthe, B. Nouvel, 'Discrete rotations and symbolic dynamics', Theoret. Comput. Sci. "
                 "380 (2007) 276-285.",
     "read": "search_summary",
     "verified": "Z^2-actions on the 2-torus coding discrete-rotation configurations; symbol densities.",
     "relation": "analogous", "note": ""},
    {"id": "thibault2009", "topic": "d",
     "citation": "Y. Thibault, Y. Kenmochi, A. Sugimoto, 'Computing upper and lower bounds of rotation angles "
                 "from digital images', Pattern Recognition 42 (2009) 1708-1717.",
     "read": "search_summary", "verified": "Hinge angles / admissible rotation angle sets.",
     "relation": "unrelated", "note": ""},
    {"id": "hannusch_petho2021", "topic": "d",
     "citation": "C. Hannusch, A. Pethoe, 'Rotation on the digital plane', arXiv:2109.01828 (2021).",
     "read": "abstract",
     "verified": "Nearest-integer digitised rotation of Z^2 is neither injective nor surjective; bounds on "
                 "the densities of doubly-hit and unhit points.",
     "relation": "analogous",
     "note": "Precedent (on Z^2) for the non-injectivity we found for Z[w] resonance rules."},
    {"id": "alwani_vivaldi2017", "topic": "d",
     "citation": "F. Alwani, F. Vivaldi, 'Nonlinear rotations on a lattice', arXiv:1709.08904 (2017); "
                 "H. Reeve-Black, PhD thesis 'Near-integrable behaviour in a family of discretised "
                 "rotations', arXiv:1405.7913 (2014).",
     "read": "abstract", "verified": "Further Z^2 discretised-rotation dynamics (periodic vs escaping).",
     "relation": "analogous", "note": ""},
    {"id": "overholser2026", "topic": "d",
     "citation": "R. Overholser, 'Iterated discrete rotations on the Gaussian integer lattice: periodic orbits, "
                 "continued fractions, and an emergent accumulation axis', SSRN abstract 6445919 (dated "
                 "19 Mar 2026).",
     "read": "search_summary (SSRN 403; not read)",
     "verified": "Map T_delta(z) = nearest Gaussian integer to z e^{i delta}; bounded orbits eventually "
                 "periodic; cycle lengths tied to continued-fraction convergents of delta/2pi; for the golden "
                 "angle the observed cycle lengths are exactly Fibonacci numbers (empirical).",
     "relation": "instantiates",
     "note": "Same map family as our Z[i] rules; 'Fibonacci periods from digitised rotation cycles' "
             "already reported (preprint, refereeing status unknown)."},
    # ------------------------------------------------------------------ (d) 3D digitised rotations
    {"id": "pluta2016", "topic": "d",
     "citation": "K. Pluta, P. Romon, Y. Kenmochi, N. Passat, 'Bijectivity certification of 3D digitized "
                 "rotations', CTIC 2016 (LNCS), hal-01315226.",
     "read": "full_text (HAL PDF, pypdf)",
     "verified": "Digitised 3D rotations D o R_q on Z^3 with R_q from Lipschitz quaternions (rational "
                 "rotations); 'the same characterization has remained an open problem' in 3D; algorithm "
                 "certifying bijectivity via Hermite normal forms; cites Nouvel-Remila. No iteration, "
                 "cycles, or icosahedral angles.",
     "relation": "instantiates",
     "note": "Our f_q(v) = round(R_q v) is exactly their digitised Lipschitz-quaternion rotation; the "
             "iterated-dynamics / cycle -> polyhedron use is not in it. Later works by the same group "
             "(quadric arrangements 2016; geometric-algebra and 2023 conjecture on bijective 3D "
             "digitized reflections/rotations) seen as titles only."},
    # ------------------------------------------------------------------ (f) Collatz on rings
    {"id": "kionke2017", "topic": "f",
     "citation": "S. Kionke, 'A geometric approach to divergent points of higher dimensional Collatz "
                 "mappings', Monatsh. Math. 182 (2017) 851-863, arXiv:1511.05893.",
     "read": "full_text (arXiv PDF, pypdf)",
     "verified": "Generalised Collatz maps T(x) = (m_w x + r_w)/d on a free abelian group of finite rank "
                 "(integer scalar multipliers m_w, integer d); 'the direct generalization of this conjecture "
                 "to the ring of integers of any algebraic number field K != Q does not hold'; Example 1 = "
                 "Collatz on Z[sqrt2] ('considered already in [Matthews 2010, Sect. 10]'); remark on "
                 "Kucinski's Z[i] observation; Z^2 examples with divergent density -> 1.",
     "relation": "analogous",
     "note": "Covers Z[phi] (rank 2) and Z[zeta5] (rank 4) as lattices for SCALAR-multiplier maps. Our "
             "rotation rules z -> (pbar z + c)/p use a non-scalar multiplier and an ideal modulus: outside "
             "his definition."},
    {"id": "joseph1998_kucinski2000", "topic": "f",
     "citation": "J.A. Joseph, 'A chaotic extension of the 3x+1 function to Z_2[i]', Fibonacci Quart. 36 "
                 "(1998) 309-316; G.I. Kucinski, 'Cycles for the 3x+1 map on the Gaussian integers', "
                 "preprint (2000).",
     "read": "secondary_source (Kionke's bibliography and remark; Lagarias bibliography via search)",
     "verified": "3x+1 extended to (2-adic) Gaussian integers; cycles on Z[i].",
     "relation": "analogous", "note": ""},
    {"id": "matthews2010", "topic": "f",
     "citation": "K.R. Matthews, 'Generalized 3x+1 mappings: Markov chains and ergodic theory', in The "
                 "Ultimate Challenge: the 3x+1 problem, AMS 2010, 79-103.",
     "read": "secondary_source (cited by Kionke for the Z[sqrt2] Collatz map, Sect. 10; PDF unreachable: "
             "SSL protocol error)",
     "verified": "Collatz map on Z[sqrt2] considered in Sect. 10 (per Kionke).",
     "relation": "analogous", "note": ""},
    {"id": "siegel2021", "topic": "f",
     "citation": "M.C. Siegel, 'Functional equations associated to Collatz-type maps on integer rings of "
                 "algebraic number fields', arXiv:2111.07882 (2021) -- WITHDRAWN.",
     "read": "abstract",
     "verified": "Intended: Collatz-type maps on rings of integers of arbitrary number fields; withdrawn for "
                 "errors in the description of quotients O_K / ideal.",
     "relation": "analogous", "note": "Do not rely on it."},
    {"id": "collatz_phi_zeta5_quaternion_search", "topic": "f",
     "citation": "Searches: 'Collatz cyclotomic', 'Collatz golden ratio integers', 'generalized Collatz "
                 "Z[(1+sqrt5)/2]', 'Collatz quaternions', 'Collatz Hurwitz/Lipschitz', 'Collatz Eisenstein / "
                 "Z[zeta_5]'.",
     "read": "search results",
     "verified": "No paper found defining Collatz-type maps on Z[phi], Z[zeta5], cyclotomic integers beyond "
                 "Z[i], or on quaternion orders, other than the general O_K statements of Kionke (and the "
                 "withdrawn Siegel 2021). Hits connecting 'golden ratio' and Collatz were heuristic / "
                 "unrefereed (Zeckendorf, tree models).",
     "relation": "unrelated", "note": "Absence of evidence from web search only."},
    {"id": "fibonacci_quaternions_pentagrams", "topic": "c/e",
     "citation": "Horadam-type 'Fibonacci quaternions' (e.g. arXiv:1707.05918); V. Schechtman, 'Pentagramma "
                 "mirificum II' (arXiv:2508.13586, 'Fibonacci pentagrams').",
     "read": "search_summary / abstract",
     "verified": "Fibonacci quaternions = quaternions with consecutive Fibonacci components (algebraic "
                 "identities); Schechtman: moduli of Gauss's miraculous (spherical) pentagrams with "
                 "Fibonacci examples.",
     "relation": "unrelated", "note": "Name overlap only."},
]

HILL_FINDINGS = {
    "source": "scripts/noble/sources/hill2026_noble.txt (C. Hill, 'The complete set of noble polyhedra', "
              "arXiv:2607.28711v1, 30 Jul 2026), grep for lattice|rational|golden|field|algebraic|exact|"
              "integer|coefficients|implementation",
    "statements": [
        "Abstract (l.9-18): computer-assisted proof relating existence of noble polyhedra to roots of "
        "certain univariate or bivariate cubic polynomials; exactly 146 plus stephanoids and disphenoids.",
        "Def. 3.13 (l.409-418): the *532 reflections involve the golden ratio phi.",
        "Sect. 3 (l.611-618): volume-configuration entries are polynomials of degree <= 3 in the location "
        "parameters (coordinates linear in a, b; determinant with a column of ones).",
        "l.794-795: 'when using Definitions 3.11, 3.12, 3.13, the coordinates of these orbit types are given "
        "by polynomials with coefficients in Q[sqrt2, sqrt5]'; Def. 3.25 (l.797-802): coprime polynomials "
        "= irreducible factors over Q[sqrt2, sqrt5].",
        "Sect. 5.1 (l.1243-1264): positive real roots found numerically (Jenkins-Traub); implementation in "
        "Python sympy + numpy.",
        "Appendix B, Tables 10-13 (l.1627-): minimal polynomials over Q (integer coefficients) of the orbit "
        "locations; degrees from 1 up to at least 12 (Table 13, gD orbits).",
        "No occurrence of 'lattice' or 'rational' in the extracted text; no statement about fields of "
        "definition of the polyhedra, rational/lattice approximation, or integer realisations.",
    ],
}

NOVELTY = [
    {"claim": "(1) field census of the 146 noble polyhedra (field of definition of each vertex set)",
     "label": "known-method-new-instance",
     "basis": "All input data are in Hill 2026 (Appendix B minimal polynomials over Q; coordinates linear in "
              "the parameters with coefficients in Q[sqrt2, sqrt5]). No tabulation by field of definition "
              "found in Hill or elsewhere (searches on noble polyhedra + golden ratio / algebraic / lattice).",
     "computed_side_check": "see field_checks.hill_table10_tally: of the 24 one-parameter orbit locations "
              "in Table 10 (3 octahedral, 21 icosahedral), the icosahedral ones are 2 rational, 5 in Q(sqrt5), 2 in Q(sqrt2) (rD-3, rD-8), "
              "2 in the biquadratic Q(sqrt2,sqrt5) (tI-1, rD-1) and 10 in quartic fields containing sqrt5; "
              "exact test: rD-3 and rD-8 vertex sets have squared-distance ratios NOT in Q(sqrt5), so they "
              "are not similar to any Q(sqrt5)^3 point set (control rD-5 passes).",
     "citations": ["hill2026", "duneau_katz1985"]},
    {"claim": "(2) Fibonacci / Pell approximant ladders of noble polyhedra with convergence rates",
     "label": "known-method-new-instance",
     "basis": "KNOWN for the vertex sets of the icosahedron, dodecahedron (pyritohedra) and "
              "icosidodecahedron: Koca et al. 2016 (Sect. 4.4), Goucher 2013, Baez (Week 241, 2011; pyrite "
              "{210},{320},{530},{13 8 0}); quasicrystal p/q approximants with tau -> F_{n+1}/F_n and cubic "
              "symmetry m-3 = T_h (Elser-Henley 1985, Goldman-Kelton 1993 review, Bruehne et al. 2003). "
              "Rates |phi - F_{n+1}/F_n| ~ 1/(sqrt5 F_n^2) and the Pell analogue are classical (recomputed: "
              "ladder_constants). NOT FOUND: ladders at the level of facetings (e.g. the T_h skew {5,5} on "
              "Jessen's 12 points as the 2/1 approximant of {5/2,5}), Kepler-Poinsot or general noble "
              "polyhedra, or simultaneous approximation of phi and a non-quadratic location parameter.",
     "citations": ["koca2016_pyritohedral", "goucher2013_blog", "baez_week241_and_2011", "bruhne2003",
                   "elser_henley1985", "goldman_kelton1993", "jessen1967"]},
    {"claim": "(3) digitised icosian-approximant rotations acting exactly (or not) on approximant vertex "
              "sets, and the permutation group they generate",
     "label": "not-found-in-literature",
     "basis": "Components known: digitised Lipschitz-quaternion rotations of Z^3 (Pluta et al. 2016, "
              "bijectivity only); Fibonacci-entry matrices approximating 5-fold rotations (Pappalardo 1993, "
              "indexing, abstract only); pseudo-icosahedra and T_h (Jessen 1967, Koca et al. 2016). No paper "
              "found that iterates a digitised near-icosahedral rotation on a pseudo-icosahedron, asks whether "
              "it permutes the approximant vertex set, or computes the generated permutation group.",
     "citations": ["pluta2016", "pappalardo1993", "koca2016_pyritohedral", "jessen1967"]},
    {"claim": "(4) Q(phi)-noble polyhedra = G(F) of exact Z^6 cycles",
     "label": "known-method-new-instance",
     "basis": "Cut-and-project from Z^6 (Duneau-Katz 1985, Elser 1986), the icosahedral group inside B6 "
              "acting on Z^6 (Zappa-Dykeman-Twarock 2014), convex icosahedral polyhedra as D6-orbit "
              "projections (Al-Siyabi-Koca-Koca 2020), and Hill's G(F) (Def. 3.1, Lemmas 3.2-3.3) make this "
              "close to tautological for vertex sets in Q(sqrt5)^3 (any such point, scaled by an integer, "
              "lies in the icosahedral module). The noble-specific statement was not found. Caveat from the "
              "computed side-check: some icosahedral noble vertex sets need sqrt2 (rD-3, rD-8) or quartic "
              "fields, so 'Q(phi)-noble' is a proper subset.",
     "citations": ["duneau_katz1985", "elser1986", "zappa2014", "alsiyabi_koca2020", "hill2026"]},
    {"claim": "(5) digitised rotations of the icosahedral module",
     "label": "not-found-in-literature",
     "basis": "Exact rotations of icosahedral modules (coincidence rotations via icosians: Roth-Lueck 1997; "
              "icosian ring: Moody-Patera 1993, Conway-Smith 2003) are known; the 2D template -- round-off "
              "rotations with quadratic-irrational trace analysed by embedding in higher-dimensional tori "
              "with exact Q(sqrt5) arithmetic and unit renormalisation -- is known (Lowenstein-Hatjispyros-"
              "Vivaldi 1997, Kouptsov-Lowenstein-Vivaldi 2002, Akiyama-Brunotte-Pethoe-Steiner 2006/2008). "
              "No paper found that rounds (digitises) rotations of the rank-6 icosahedral module / Z^6 with "
              "icosahedral or near-icosahedral angles.",
     "citations": ["roth_luck1997", "moody_patera1993", "conway_smith2003", "lhv1997", "klv2002",
                   "abps2006", "abps2008"]},
    {"claim": "(6) resonance rules on Z[zeta5]",
     "label": "known-method-new-instance",
     "basis": "Z[zeta5] is dense in C, so a nearest-point rule must round in the Minkowski embedding "
              "(Z[zeta5] = Z^4 in C^2 = R^4). Methods exist on both sides: Collatz-type maps on O_K / free "
              "abelian groups (Kionke 2017; Matthews 2010 for Z[sqrt2]; Joseph 1998 / Kucinski 2000 for Z[i]) "
              "and 5-fold round-off rotations analysed with Z[lambda] / Q(sqrt5) embeddings (LHV 1997, KLV "
              "2002, ABPS 2006/2008; Vivaldi survey). The specific rule z -> round((pbar/p) z) on Z[zeta5] "
              "(units as directions, ideal modulus) was not found.",
     "citations": ["kionke2017", "matthews2010", "joseph1998_kucinski2000", "lhv1997", "klv2002",
                   "abps2008", "vivaldi_survey", "collatz_phi_zeta5_quaternion_search"]},
]

THREAD_STATEMENTS = [
    {"statement": "V_2 = cyclic permutations of (0,+-1,+-2) is a 12-point pseudo-icosahedron with symmetry T_h",
     "relation": "instantiates", "of": ["jessen1967", "koca2016_pyritohedral"], "status": "known"},
    {"statement": "2/1 is a convergent of phi and replacing 2 by phi turns V_2 into the regular icosahedron "
                  "(vertex set of {5/2,5})",
     "relation": "instantiates", "of": ["koca2016_pyritohedral", "goucher2013_blog", "bruhne2003"],
     "status": "known"},
    {"statement": "the skew {5,5} (12/30/12, T_h) on V_2 is the 2/1 approximant of the small stellated "
                  "dodecahedron {5/2,5}",
     "relation": "analogous", "of": ["koca2016_pyritohedral"], "status": "not-found-in-literature (faceting level)"},
    {"statement": "Z^3 cannot hold an exact 5-fold rotation (trace of an integer matrix is an integer; trace of "
                  "a 5-fold rotation is phi)",
     "relation": "instantiates", "of": ["Th_maximal_subgroup"], "status": "known (crystallographic restriction)"},
    {"statement": "digitised rotation cycles approximate regular star polygons and their periods track "
                  "continued-fraction convergents (Fibonacci for golden angles)",
     "relation": "instantiates", "of": ["overholser2026", "vivaldi_survey", "klv2002"],
     "status": "known phenomenology (2D)"},
    {"statement": "f_q(v) = round(R_q v) with R_q from a Lipschitz quaternion",
     "relation": "instantiates", "of": ["pluta2016"], "status": "known map (bijectivity studied, not dynamics)"},
    {"statement": "an exact version lives in a higher-rank lattice (Z^6 icosahedral module; Z[zeta5] = Z^4)",
     "relation": "analogous", "of": ["duneau_katz1985", "lhv1997", "klv2002"],
     "status": "known method (cut-and-project; higher-dimensional embedding of round-off rotations)"},
    {"statement": "round-off rotation coding vs 3x+1 coding",
     "relation": "analogous", "of": ["vivaldi_survey", "bosio_vivaldi2000"],
     "status": "already remarked in the literature (Vivaldi survey cites Wirsching Thm 10.4)"},
]


def main():
    t0 = time.time()
    checks = fc.run()
    out = {
        "item": "E: prior art and novelty audit for thread 1 (approximant ladders / digitised rotations / "
                "noble polyhedra / higher-rank lattices)",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "method": "WebSearch + WebFetch in this session; PDFs read with pypdf where reachable (Koca et al. "
                  "2016, Bruehne et al. 2003, Pluta et al. 2016, Kionke 2017, Vivaldi survey); APS, AIP, "
                  "Springer, T&F, SSRN pages mostly returned 403, so those entries rest on abstracts or "
                  "search summaries as recorded per source.",
        "sources": SOURCES + [{"id": "hill2026", "topic": "g",
                                "citation": "C. Hill, 'The complete set of noble polyhedra', arXiv:2607.28711 (2026).",
                                "read": "full_text (local copy)", "verified": "see hill2026_findings",
                                "relation": "instantiates", "note": ""}],
        "hill2026_findings": HILL_FINDINGS,
        "field_checks": checks,
        "novelty_table": NOVELTY,
        "thread_statements": THREAD_STATEMENTS,
        "memory_correction": "prior-art-generalized-collatz-rings says round-off-rotation and 3x+1 literatures "
                             "'do not cite each other'; Vivaldi's survey 'The arithmetic of discretized "
                             "rotations' cites Wirsching's 3x+1 book (Thm 10.4) for the analogous coding "
                             "function property.",
        "not_found_searches": [
            "3D digitised rotations with icosahedral angles (any iteration / cycles)",
            "digitised rotations of Z^6 or of the icosahedral module",
            "integer / lattice approximants of Kepler-Poinsot or noble polyhedra (beyond vertex-set ladders)",
            "Collatz-type maps on Z[phi], Z[zeta5], cyclotomic integers (other than Z[i]), quaternion orders",
            "Hill 2026 statements on lattices / rational approximation / field census",
        ],
        "runtime_s": None,
    }
    out["runtime_s"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(out, indent=1, default=str), encoding="utf8")
    lines = [f"prior_art.py  {out['generated']}  runtime {out['runtime_s']} s",
             f"sources: {len(out['sources'])}",
             "relation counts: " + json.dumps({r: sum(1 for s in out['sources'] if s['relation'] == r)
                                               for r in ("instantiates", "analogous", "unrelated")}),
             "novelty labels:"] + [f"  {n['label']:28s} {n['claim']}" for n in NOVELTY] + \
            ["Hill Table 10 tally: " + json.dumps(checks["hill_table10_tally"])] + \
            ["sqrt2 checks: " + json.dumps([{k: c[k] for k in ("orbit", "all_sq_distance_ratios_in_Q(sqrt5)",
                                                              "n_distinct_sq_distances",
                                                              "numeric_crosscheck_distinct_sq_distances_match")}
                                             for c in checks["icosahedral_sqrt2_location_checks"]])] + \
            ["ladder constants: fib last " + str(checks["ladder_constants"]["fibonacci"]
                                                 ["rows_(F_{n+1},F_n,|phi-ratio|*F_n^2)"][-1]) +
             " limit " + str(checks["ladder_constants"]["fibonacci"]["limit_1/sqrt5"]),
             "                  pell last " + str(checks["ladder_constants"]["pell_silver"]
                                                  ["rows_(P_{n+1},P_n,|(1+sqrt2)-ratio|*P_n^2)"][-1]) +
             " limit " + str(checks["ladder_constants"]["pell_silver"]["limit_1/(2sqrt2)"])]
    OUT_LOG.write_text("\n".join(lines) + "\n", encoding="utf8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
