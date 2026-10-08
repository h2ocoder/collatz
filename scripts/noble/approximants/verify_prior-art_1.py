"""
verify_prior-art_1.py -- skeptical verification of the prior-art agent's claim (thread 1, noble approximants):

  CLAIM: "V_2 = cyclic permutations of (0,+-1,+-2) is exactly the vertex set of Jessen's orthogonal icosahedron
  (T_h symmetry, right dihedral angles).  Jessen's polyhedron and our skew {5,5} are two different facetings of
  the same 12 points."

What is checked here (exact integer / rational arithmetic wherever possible; numpy only for angles):
  1. Re-run the digitised rotations f_q(v) = round(R_q v) (half-up; imported from scripts/noble/lattice_3d.py,
     not modified) for q = (2,4,3,0) (N=29) and q = (2,5,4,0) (N=45) from (-2,1,0): the 5-cycle C.
  2. V := vertex set of the T-orbit (T = 12 rotations of the tetrahedral group, signed cyclic permutation
     matrices with det +1) of C.  Compare V LITERALLY with
        A = cyclic permutations of (0,+-1,+-2)  [the label used in the project / the claim]
        B = cyclic permutations of (+-2,+-1,0)  [the coordinates printed by Wikipedia and MathWorld for Jessen]
     and find the isometries carrying A to B.
  3. Full isometry group Iso(V) inside O(3) (brute force over images of a basis triple), its order and the
     element census (identifies T_h = pyritohedral, order 24).
  4. Jessen's icosahedron on V: faces = 8 equilateral (sq side 6) + 12 isosceles (sq sides 6,6,16) triangles;
     manifold test, Euler characteristic, edge census (24 short / 6 long), consistent orientation, signed volume,
     dihedral angle at every edge with convex/reflex determination, symmetry group of the face set.
  5. The convex hull of V (another triangulated faceting on the same points, for comparison) -- facet census.
  6. The skew {5,5} = T-orbit of C: V/E/F, edge lengths, planarity of the faces, symmetry group inside Iso(V),
     shared edges with Jessen; phi-substitution (|coord| 2 -> phi) -> planar regular pentagrams?
     Also: is the pentagon C planar or skew, i.e. is it a 'faceting' in the strict (planar-face) sense?
Output: verify_prior-art_1.log and verify_prior-art_1.json in this directory.
Nothing here concerns the Collatz conjecture or RH.
"""
from __future__ import annotations
import sys, json, itertools, math, time
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import lattice_3d as L   # read-only import

OUT_LOG = HERE / "verify_prior-art_1.log"
OUT_JSON = HERE / "verify_prior-art_1.json"
LOGF = open(OUT_LOG, "w", encoding="utf8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGF.write(s + "\n"); LOGF.flush()

t0 = time.time()
R = {}

# ---------------------------------------------------------------- helpers (exact)
def sub(u, v): return tuple(a - b for a, b in zip(u, v))
def dot(u, v): return sum(a * b for a, b in zip(u, v))
def cross(u, v): return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
def d2(u, v): return dot(sub(u, v), sub(u, v))
def matvec(M, v): return tuple(sum(M[i][j] * v[j] for j in range(3)) for i in range(3))
def det3(M):
    return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
            + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
def cyc_perms_signed(t):
    out = set()
    for s in itertools.product((1, -1), repeat=3):
        u = tuple(si * ti for si, ti in zip(s, t))
        for k in range(3):
            out.add(u[k:] + u[:k])
    return out

# ---------------------------------------------------------------- 1. the cycle
cycles = {}
for q in [(2, 4, 3, 0), (2, 5, 4, 0)]:
    f = L.make_step(q); v = (-2, 1, 0); seq = [v]
    while True:
        v = f(v)
        if v == seq[0]: break
        seq.append(v)
        if len(seq) > 100: break
    cycles[str(q)] = seq
    log("q=%s N=%d angle=%.4f deg  cycle from (-2,1,0): length %d  %s" % (q, L.qnorm(q), L.angle_deg(q), len(seq), seq))
C = cycles[str((2, 4, 3, 0))]
assert cycles[str((2, 5, 4, 0))] == C
R["cycle"] = C

# ---------------------------------------------------------------- 2. the groups T, T_h (signed permutation matrices)
def perm_matrix(p, s):
    M = [[0]*3 for _ in range(3)]
    for i in range(3): M[i][p[i]] = s[i]
    return tuple(tuple(r) for r in M)
OH = [perm_matrix(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
CYC = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
TH = [M for M in OH if tuple(next(j for j in range(3) if M[i][j]) for i in range(3)) in CYC]
T = [M for M in TH if det3(M) == 1]
log("|O_h|=%d |T_h|=%d |T|=%d" % (len(OH), len(TH), len(T)))

V = sorted({matvec(g, v) for g in T for v in C})
A = sorted(cyc_perms_signed((0, 1, 2)))
B = sorted(cyc_perms_signed((2, 1, 0)))
log("V (T-orbit vertices of the cycle): %d points" % len(V))
log("V == A (cyclic perms of (0,+-1,+-2)) ?", V == A, "  |V & A| =", len(set(V) & set(A)))
log("V == B (cyclic perms of (+-2,+-1,0), Wikipedia/MathWorld Jessen coordinates) ?", V == B, "  |V & B| =", len(set(V) & set(B)))
log("A == B ?", A == B, "  |A & B| =", len(set(A) & set(B)), "  A u B = all 24 signed perms of (0,1,2)?",
    len(set(A) | set(B)) == 24)
R["V_equals_A_cyclic_0_1_2"] = V == A
R["V_equals_B_cyclic_2_1_0_wikipedia"] = V == B
R["A_cap_B"] = len(set(A) & set(B))
AtoB = [M for M in OH if sorted(matvec(M, a) for a in A) == B]
log("O_h elements mapping A onto B: %d (dets %s); e.g. %s" % (len(AtoB), sorted({det3(M) for M in AtoB}), AtoB[0]))
rot90z = ((0, -1, 0), (1, 0, 0), (0, 0, 1))
swapxy = ((0, 1, 0), (1, 0, 0), (0, 0, 1))
log("  90-degree rotation about z maps A onto B:", rot90z in AtoB, "; swap x<->y maps A onto B:", swapxy in AtoB)
R["OhA_to_B_count"] = len(AtoB); R["rot90z_maps_A_to_B"] = rot90z in AtoB
# lattice_3d.phi_substitution's own vertex test (sorted |coords| == (0,1,2)) does not distinguish A from B:
log("  lattice_3d phi_substitution vertex test accepts A:", {tuple(sorted(abs(t) for t in v)) for v in A} == {(0, 1, 2)},
    " accepts B:", {tuple(sorted(abs(t) for t in v)) for v in B} == {(0, 1, 2)})

# ---------------------------------------------------------------- 3. full isometry group of V in O(3)
def iso_group(P):
    P = list(P); Pset = set(P)
    for tri in itertools.combinations(P, 3):
        if det3(tri) != 0: base = tri; break
    G0 = [[dot(a, b) for b in base] for a in base]
    BT = [list(map(Fraction, r)) for r in zip(*base)]  # columns = base vectors
    dB = Fraction(det3(tuple(tuple(r) for r in BT)))
    def minor(M, i, j): return [[M[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
    def det2(m): return m[0][0]*m[1][1]-m[0][1]*m[1][0]
    adj = [[(-1) ** (i + j) * det2(minor(BT, j, i)) for j in range(3)] for i in range(3)]
    Binv = [[adj[i][j] / dB for j in range(3)] for i in range(3)]
    G = []
    for img in itertools.permutations(P, 3):
        if [[dot(a, b) for b in img] for a in img] != G0: continue
        IT = [list(map(Fraction, r)) for r in zip(*img)]
        M = tuple(tuple(sum(IT[i][k] * Binv[k][j] for k in range(3)) for j in range(3)) for i in range(3))
        if all(matvec(M, p) in Pset for p in P): G.append(M)
    return G
IsoV = iso_group(V)
def mclass(M):
    Mf = np.array(M, float); d = round(np.linalg.det(Mf)); tr = round(float(np.trace(Mf)), 9)
    k = 1; X = Mf.copy()
    while not np.allclose(X, np.eye(3)): X = X @ Mf; k += 1
    return (d, tr, k)
census = Counter(str(mclass(M)) for M in IsoV)
allint = all(x.denominator == 1 for M in IsoV for r in M for x in r)
IsoV_int = [tuple(tuple(int(x) for x in r) for r in M) for M in IsoV]
log("Iso(V) in O(3): order %d; all integer signed permutation matrices: %s; equals T_h: %s" %
    (len(IsoV), allint, sorted(IsoV_int) == sorted(TH)))
log("  element census (det, trace, order): %s" % dict(sorted(census.items())))
log("  contains -I:", ((-1, 0, 0), (0, -1, 0), (0, 0, -1)) in IsoV_int)
R["IsoV_order"] = len(IsoV); R["IsoV_is_Th"] = sorted(IsoV_int) == sorted(TH); R["IsoV_census"] = dict(census)

# ---------------------------------------------------------------- 4. Jessen's icosahedron on V
D = {frozenset((a, b)): d2(a, b) for a, b in itertools.combinations(V, 2)}
log("squared distances in V: %s" % dict(sorted(Counter(D.values()).items())))
def sides(t): return sorted(D[frozenset(p)] for p in itertools.combinations(t, 2))
tri_eq = [t for t in itertools.combinations(V, 3) if sides(t) == [6, 6, 6]]
tri_is = [t for t in itertools.combinations(V, 3) if sides(t) == [6, 6, 16]]
log("triangles of V with sq sides (6,6,6): %d ; (6,6,16): %d" % (len(tri_eq), len(tri_is)))
J = tri_eq + tri_is
def edge_census(faces):
    ec = Counter(); ef = defaultdict(list)
    for fi, F in enumerate(faces):
        for i in range(len(F)):
            e = frozenset((F[i], F[(i + 1) % len(F)])); ec[e] += 1; ef[e].append(fi)
    return ec, ef
ecJ, efJ = edge_census(J)
log("Jessen: F=%d E=%d V=%d  chi=%d  edge multiplicities %s  edge sq-lengths %s" %
    (len(J), len(ecJ), len({v for F in J for v in F}), len(V) - len(ecJ) + len(J), dict(Counter(ecJ.values())),
     dict(Counter(D[e] for e in ecJ))))
def vertex_links_ok(faces, ef):
    for v in V:
        fl = [i for i, F in enumerate(faces) if v in F]
        adj = defaultdict(set)
        for i in fl:
            F = list(faces[i]); k = F.index(v)
            for nb in (F[k - 1], F[(k + 1) % len(F)]):
                for j in ef[frozenset((v, nb))]:
                    if j != i: adj[i].add(j)
        if any(len(adj[i]) != 2 for i in fl): return False
        seen = {fl[0]}; st = [fl[0]]
        while st:
            a = st.pop()
            for b in adj[a]:
                if b not in seen: seen.add(b); st.append(b)
        if len(seen) != len(fl): return False
    return True
log("Jessen vertex links are single cycles:", vertex_links_ok(J, efJ),
    " faces per vertex:", sorted(set(Counter(v for F in J for v in F).values())))
def orient(faces, ef):
    faces = [list(F) for F in faces]; done = {0}; st = [0]
    while st:
        i = st.pop(); F = faces[i]
        for k in range(len(F)):
            a, b = F[k], F[(k + 1) % len(F)]
            for j in ef[frozenset((a, b))]:
                if j == i or j in done: continue
                G = faces[j]; m = G.index(a)
                if G[(m + 1) % len(G)] == b: faces[j] = G[::-1]
                done.add(j); st.append(j)
    dirs = Counter()
    for F in faces:
        for k in range(len(F)): dirs[(F[k], F[(k + 1) % len(F)])] += 1
    return faces, all(c == 1 for c in dirs.values())
JO, okJ = orient(J, efJ)
vol6 = sum(det3((F[0], F[1], F[2])) for F in JO)
if vol6 < 0: JO = [F[::-1] for F in JO]; vol6 = -vol6
log("Jessen consistently orientable:", okJ, "  6*volume =", vol6, " volume =", Fraction(vol6, 6))
def normal(F): return cross(sub(F[1], F[0]), sub(F[2], F[0]))
dih = []
for e, fl in efJ.items():
    i, j = fl
    Fi, Fj = JO[i], JO[j]
    ni, nj = normal(Fi), normal(Fj)
    a = next(iter(e))
    cj = next(p for p in Fj if p not in e)
    convex = dot(ni, sub(cj, a)) < 0
    cosang = dot(ni, nj) / math.sqrt(dot(ni, ni) * dot(nj, nj))
    ang_n = math.degrees(math.acos(max(-1, min(1, cosang))))
    interior = 180 - ang_n if convex else 180 + ang_n
    dih.append((D[e], convex, dot(ni, nj), round(interior, 9)))
dc = Counter((sqlen, cv, round(ang, 6)) for sqlen, cv, nd, ang in dih)
log("Jessen dihedral census (sq edge length, convex?, interior angle deg): %s" % dict(dc))
log("  exact: n_i . n_j = 0 at every edge:", all(nd == 0 for _, _, nd, _ in dih))
R["jessen"] = dict(F=len(J), E=len(ecJ), chi=len(V) - len(ecJ) + len(J), n_eq=len(tri_eq), n_iso=len(tri_is),
                   orientable=okJ, volume=str(Fraction(vol6, 6)),
                   dihedral_census={str(k): v for k, v in dc.items()},
                   all_normals_orthogonal=all(nd == 0 for _, _, nd, _ in dih))
def face_key(faces): return sorted(tuple(sorted(F)) for F in faces)
def stab(faces, G):
    k = face_key(faces)
    return [M for M in G if face_key([[matvec(M, v) for v in F] for F in faces]) == k]
SJ = stab(J, IsoV_int)
log("Jessen face-set symmetry inside Iso(V): order %d (= T_h? %s); rotations %d" %
    (len(SJ), sorted(SJ) == sorted(TH), sum(1 for M in SJ if det3(M) == 1)))
R["jessen"]["sym_order"] = len(SJ)
log("Jessen vertex-transitive under its symmetry group:", len({matvec(M, V[0]) for M in SJ}) == 12)

# ---------------------------------------------------------------- 5. convex hull of V
hull = []
for t in itertools.combinations(V, 3):
    n = normal(t)
    if n == (0, 0, 0): continue
    s = [dot(n, sub(p, t[0])) for p in V]
    if (all(x <= 0 for x in s) or all(x >= 0 for x in s)) and sum(1 for x in s if x == 0) == 3: hull.append(t)
hc = Counter(tuple(sides(t)) for t in hull)
log("convex hull of V: %d triangular facets, sq-side census %s" % (len(hull), dict(hc)))
log("  hull facets shared with Jessen: %d (the 8 equilateral ones expected)" % len(set(face_key(hull)) & set(face_key(J))))
# Coxeter/Stott family check: Jessen on V = member x = 1/2 of {cyclic perms of (0,+-1,+-x)} (scaled by 2) with the
# regular-icosahedron connection pattern (edge (0,1,x)-(0,-1,x)); the convex hull = mirror image of member x = 2.
fam_half = sorted(tuple(2 * Fraction(t) for t in v) for v in cyc_perms_signed((0, 1, Fraction(1, 2))))
log("  2 * cyclic perms of (0,+-1,+-1/2) == V:", [tuple(int(t) for t in v) for v in fam_half] == V,
    "; the pattern edge (0,1,x)-(0,-1,x) scaled = (0,2,1)-(0,-2,1) has sq length", d2((0, 2, 1), (0, -2, 1)),
    "and is a Jessen edge:", frozenset(((0, 2, 1), (0, -2, 1))) in ecJ)
R["hull_facets"] = {str(k): v for k, v in hc.items()}

# ---------------------------------------------------------------- 6. skew {5,5}
S = sorted({tuple(L.canon_poly([matvec(g, v) for v in C])) for g in T})
ecS, efS = edge_census(S)
log("skew {5,5} (T-orbit of C): F=%d E=%d V=%d chi=%d edge mult %s, edge sq-lengths %s" %
    (len(S), len(ecS), len({v for F in S for v in F}), len(V) - len(ecS) + len(S), dict(Counter(ecS.values())),
     dict(Counter(D[e] for e in ecS))))
log("  vertex links single cycles:", vertex_links_ok(S, efS), " faces per vertex:",
    sorted(set(Counter(v for F in S for v in F).values())))
def planar(F):
    n = normal(F); return all(dot(n, sub(p, F[0])) == 0 for p in F)
log("  face C planar?", planar(C), "; any face planar?", any(planar(F) for F in S))
SO, okS = orient(S, efS)
log("  consistently orientable:", okS)
SS = stab(S, IsoV_int)
log("  face-set symmetry inside Iso(V): order %d, equals T_h: %s, T_h-orbit of C equals T-orbit: %s" %
    (len(SS), sorted(SS) == sorted(TH), set(face_key([[matvec(g, v) for v in C] for g in TH])) == set(face_key(S))))
log("  T-stabiliser of C (as unoriented polygon): %d ; T_h-stabiliser of C: %d" %
    (sum(1 for g in T if sorted(matvec(g, v) for v in C) == sorted(C) and
         L.canon_poly([matvec(g, v) for v in C]) == L.canon_poly(C)),
     sum(1 for g in TH if L.canon_poly([matvec(g, v) for v in C]) == L.canon_poly(C))))
shared = set(ecS) & set(ecJ)
log("  edges shared with Jessen: %d (sq lengths %s); faces shared: %d" %
    (len(shared), dict(Counter(D[e] for e in shared)), len(set(face_key(S)) & set(face_key(J)))))
R["skew55"] = dict(F=len(S), E=len(ecS), chi=len(V) - len(ecS) + len(S), any_planar_face=any(planar(F) for F in S),
                   orientable=okS, sym_order=len(SS), sym_is_Th=sorted(SS) == sorted(TH),
                   edge_sq_lengths={str(k): v for k, v in Counter(D[e] for e in ecS).items()},
                   shared_edges_with_jessen=len(shared))
ps = L.phi_substitution(S)
log("  lattice_3d.phi_substitution(skew {5,5}) ->", ps)
PHI = (1 + 5 ** 0.5) / 2
def subphi(v): return np.array([math.copysign(PHI if abs(t) == 2 else abs(t), t) if t != 0 else 0.0 for t in v])
Vp = np.array([subphi(v) for v in V])
dp = sorted({round(float(np.linalg.norm(a - b)), 9) for a, b in itertools.combinations(Vp, 2)})
log("  phi-substituted V: distinct distances %s (regular icosahedron, edge 2: expect 2, 2phi=%.6f, diameter %.6f)" %
    (dp, 2 * PHI, 2 * math.sqrt(PHI ** 2 + 1)))
jp = Counter(tuple(sorted(round(float(np.linalg.norm(subphi(a) - subphi(b))), 6) for a, b in itertools.combinations(F, 2))) for F in J)
log("  Jessen faces after 2->phi: side-length census %s" % dict(jp))
R["phi_sub_skew55"] = ps
els = [round(math.sqrt(d2(C[i], C[(i + 1) % 5])), 6) for i in range(5)]
log("cycle C edge lengths: %s" % els)
R["cycle_edge_lengths"] = els
R["runtime_s"] = round(time.time() - t0, 2)
json.dump(R, open(OUT_JSON, "w", encoding="utf8"), indent=1, default=str)
log("runtime %.2f s" % (time.time() - t0))
