"""Digitised rotations of Z^3 and noble lattice polyhedra  (ITEM 3 of the noble study, scripts/noble).

Question (project owner, after Numberphile 'Big News in Polyhedra' on Hill, arXiv 2607.28711): can the
noble polyhedra (isohedral + isogonal) be modelled by the cycle polygons of the lattice Collatz-type rules?
Here the 3D analogue of the Z[i] / Z[w] resonance maps is studied: for a Lipschitz quaternion
q = a + b i + c j + d k of norm N = a^2 + b^2 + c^2 + d^2 the map v -> q v qbar / N is a rational rotation
R_q (denominator N, axis (b, c, d), angle 2 atan2(|(b,c,d)|, a)); the lattice map is

        f_q(v) = round(R_q v)        (nearest point of Z^3, coordinatewise; half-up tie rule, ties counted)

the setting of Pluta, Romon, Kenmochi, Passat, 'Bijectivity certification of 3D digitized rotations'
(CTIC 2016, LNCS 9667) and Pluta-Romon-Kenmochi-Passat, 'Bijective digitized rigid motions on subsets of the
plane' / 3D follow-ups (JMIV 2017-2018) -- their Lipschitz-quaternion parametrisation of rational 3D rotations is
used verbatim; nothing about digitised rotations here is new.  The point group of Z^3 is O_h (48 signed
permutation matrices).  Every noble polyhedron is G(F) = the G-orbit of one face F for G its symmetry group
(Hill 2026, Def. 3.1 and Lemmas 3.2/3.3; the same construction is in Grunbaum 1994).  So the test performed here
is Hill's faceting construction with F restricted to cycles of f_q.

(a) Exact lattice symmetries.  For q = 1 + i (N = 2, 90 deg about x) and q = 1 + i + j + k (N = 4, 120 deg
    about (1,1,1)) R_q is in O (the 24 rotations of the cube), f_q = R_q exactly, and every cycle is the
    <R_q>-orbit of its start: a square / an equilateral triangle, automatically inside one O_h-orbit.  The
    cube, octahedron and tetrahedron are the G(F) of these cycles (G = O_h / T_h, T_h, D_2 / T_d).  Triviality:
    the face of a regular polyhedron is the orbit of a vertex under the cyclic rotation group about the face
    normal, which is a subgroup of the symmetry group; the cycle of an exact lattice rotation is that orbit.
(b) Search.  All 156 primitive Lipschitz quaternions of odd norm 3 <= N <= 50 up to sign and O-conjugation
    (= O_h-conjugation of the rotation).  For each class: cycles of f_q from every start in the box
    |x|, |y|, |z| <= 12 (memoised fate dictionary as in gaussian_rules/gauss.sweep_cycles), per cycle: e,
    planarity (exact rank of the difference vectors), O_h-stabiliser of vertex set and polygon, number of
    O_h-orbit types among the vertices (1 = 'noble test' hit, 2 = near-hit), winding about the axis,
    self-crossings, and HOW f_q acts on the cycle: as an element of O_h ('O_h'), as an affine lattice symmetry
    v -> g v + t ('affine'), as an isometry of the vertex set that is not a lattice symmetry ('isometry';
    exact test: the Gram / distance matrix of (v_0..v_{e-1}) equals that of (v_1..v_e)), or not isometrically
    ('digital').  For every hit with e >= 3 and every subgroup G of O_h for which V(C) lies in one G-orbit, the
    object G(C) is built and classified: polyhedron (every edge in exactly two faces, face-adjacency connected,
    every vertex figure a single circuit, no coplanar adjacent faces, no coincident faces = Hill's
    nondegeneracy) / polyhedron compound / polygon compound (edges in one face) / mixed.
(b') The same search for the digitised rotation about the cube centre c = (1/2,1/2,1/2):
    f^c_q(v) = round(c + R_q (v - c)), studied in the doubled coordinates u = 2v - (1,1,1) (odd vectors), where
    O_h again acts linearly.  No ties for odd N (M = I mod 2, so M u is odd).
(c) The hex plane x + y + z = 0 is the A2 lattice ~ Z[w] via phi(a + b w) = (a, b - a, -b).  For q = a + b(i+j+k)
    (N = a^2 + 3b^2 = N(a + b sqrt(-3))) R_q restricted to the plane is multiplication by pi/pibar with
    pi = (a + b) + 2b w, so the plane-restricted map with A2 (hexagonal Voronoi) rounding IS the hex resonance
    map z -> round((pbar/p) z) of scripts/eisenstein_rules for p = pibar -- checked exactly.  Cubic rounding is
    NOT the same thing in general: a plane point stays in the plane iff its image's fractional part falls in the
    cube's central section (a hexagon of area 3/4 of the A2 Voronoi cell).  Both maps are periodic modulo
    phi(pibar Z[w]) (index N), so the exact in-plane fraction is (#good cosets)/N: 7/7 for N = 7 (there the cubic
    3D map restricts EXACTLY to the hex map), 7/13, 13/19, 19/31, 31/37, 37/43 (3/4 is only a large-N heuristic).
    Hex cycles are swept for N = 7, 13, 19, 31, 37, 43,
    their vertex sets tested for the D_6 (= D_3d restricted to the plane) single-orbit condition, their O_h-orbits
    (polygons in the four body-diagonal planes) classified, and their survival as cycles of the cubic f_q counted.
(d) Coverage: which of the lattice noble polyhedra (tetrahedron, octahedron, cube, axis-aligned disphenoids
    D_2(a,b,c), the stephanoid PC(6,3,1) of item 1) have a face that is a cycle of some f_q / f^c_q?
(e) PC(6,3,1) (item 1: hexagons perm(1,-1,0) in x+y+z = 0 and perm(2,1,0) in x+y+z = 3): symmetry group of the
    realisation, the sublattice L = {x+y+z = 0 mod 3} = A2 (+) Z(1,1,1) on which it lives, the action of
    f_{2+i+j+k} on its 12 vertices, and whether its crossed-quadrilateral faces are cycles of any f_q / f^c_q up
    to lattice isometry (O_h and integer translations).
Figures: lattice_3d_hits.png (the polyhedra / compounds found + PC(6,3,1)), lattice_3d_hexplanes.png (hex cycles
in the body-diagonal planes + the cube-section vs Voronoi picture).  Log: lattice_3d.log.  Data: lattice_3d.json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/lattice_3d.py  [--quick]
Nothing here is about the convergence of 3x+1; the rotations are the resonance rules' linear parts only.
"""
from __future__ import annotations
import os, sys, math, json, time, itertools
from collections import Counter, defaultdict
from fractions import Fraction
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts", "eisenstein_rules"))
import explore as hexmod                      # Z[w] arithmetic (a + b w) as (a, b)
from modulus_scan import small_rep as hex_small_rep, conj as hex_conj
from modulus_scan2 import Prime as HexPrime

QUICK = "--quick" in sys.argv
LOG = None
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True)
    if LOG is not None: LOG.write(s + "\n"); LOG.flush()

# =====================================================================================================
# 1. quaternions, rotations, the lattice maps
# =====================================================================================================
def qnorm(q): return sum(x * x for x in q)

def rot_matrix_int(q):
    """N * R_q as an integer 3x3 (tuple of rows), v -> q v qbar."""
    a, b, c, d = q
    return ((a*a + b*b - c*c - d*d, 2*(b*c - a*d), 2*(b*d + a*c)),
            (2*(b*c + a*d), a*a - b*b + c*c - d*d, 2*(c*d - a*b)),
            (2*(b*d - a*c), 2*(c*d + a*b), a*a - b*b - c*c + d*d))

def angle_deg(q):
    a, b, c, d = q
    return math.degrees(2 * math.atan2(math.sqrt(b*b + c*c + d*d), a))

def make_step(q, count_ties=None):
    """f_q(v) = round(R_q v) with round(x/N) = floor((2x + N) / (2N)) (half-up).  A tie needs (2x + N) = 0
    mod 2N, impossible for odd N (2x + N odd); for the exact symmetries x = 0 mod N so never either."""
    M = rot_matrix_int(q); N = qnorm(q); N2 = 2 * N
    (m00, m01, m02), (m10, m11, m12), (m20, m21, m22) = M
    if count_ties is None:
        def step(v):
            x, y, z = v
            w0 = m00*x + m01*y + m02*z; w1 = m10*x + m11*y + m12*z; w2 = m20*x + m21*y + m22*z
            return ((2*w0 + N) // N2, (2*w1 + N) // N2, (2*w2 + N) // N2)
    else:
        def step(v):
            x, y, z = v
            w0 = m00*x + m01*y + m02*z; w1 = m10*x + m11*y + m12*z; w2 = m20*x + m21*y + m22*z
            for w in (w0, w1, w2):
                if (2*w + N) % N2 == 0: count_ties[0] += 1
            return ((2*w0 + N) // N2, (2*w1 + N) // N2, (2*w2 + N) // N2)
    return step

def make_step_centre(q, count_ties=None):
    """Digitised rotation about the cube centre c = (1/2,1/2,1/2), in doubled coordinates u = 2v - (1,1,1)
    (odd vectors):  v' = round(c + R_q (v - c)) = floor((M u + 2N) / (2N)),  u' = 2 v' - 1.  A tie needs
    M u = 0 mod 2N; M = N I mod 2 for odd N (off-diagonal entries even, diagonal odd) so M u is odd: no ties."""
    M = rot_matrix_int(q); N = qnorm(q); N2 = 2 * N
    (m00, m01, m02), (m10, m11, m12), (m20, m21, m22) = M
    def step(u):
        x, y, z = u
        w0 = m00*x + m01*y + m02*z; w1 = m10*x + m11*y + m12*z; w2 = m20*x + m21*y + m22*z
        if count_ties is not None:
            for w in (w0, w1, w2):
                if w % N2 == 0: count_ties[0] += 1
        return (2*((w0 + N2) // N2) - 1, 2*((w1 + N2) // N2) - 1, 2*((w2 + N2) // N2) - 1)
    return step

def canonical(cyc):
    """Rotate the cycle to start at the lexicographically smallest (norm, point)."""
    k = min(range(len(cyc)), key=lambda i: (sum(t*t for t in cyc[i]), cyc[i]))
    return tuple(cyc[k:] + cyc[:k])

def sweep(step, starts, cap=48, maxlen=20000):
    """All cycles reached from the given starts; orbits leaving |v|_inf <= cap or longer than maxlen are
    'undecided'.  Returns (list of (cycle, basin count), undecided fraction, #points visited)."""
    fate = {}; cycles = {}; basin = Counter()
    for v0 in starts:
        if v0 in fate: continue
        path = []; seen = {}; v = v0; res = None
        while True:
            if v in fate: res = fate[v]; break
            if v in seen: res = cycles.setdefault(canonical(path[seen[v]:]), len(cycles)); break
            if max(abs(v[0]), abs(v[1]), abs(v[2])) > cap or len(path) > maxlen: res = "und"; break
            seen[v] = len(path); path.append(v); v = step(v)
        for p in path: fate[p] = res
        basin[res] += 1
    tot = sum(basin.values())
    out = [(cyc, basin[cid]) for cyc, cid in cycles.items()]
    return out, basin["und"] / tot, len(fate)

def box_starts(R):
    rng = range(-R, R + 1)
    return [(x, y, z) for x in rng for y in rng for z in rng]

def odd_box_starts(R):
    """odd u with |u_i| <= 2R + 1, i.e. v = (u+1)/2 in [-R, R+1]^3 (a box symmetric about c)."""
    rng = range(-2*R - 1, 2*R + 2, 2)
    return [(x, y, z) for x in rng for y in rng for z in rng]

# =====================================================================================================
# 2. the point group O_h, its subgroups, labels
# =====================================================================================================
PERMS = list(itertools.permutations(range(3)))
SIGNS = list(itertools.product((1, -1), repeat=3))
OH = [(p, s) for p in PERMS for s in SIGNS]                    # 48 elements: out[i] = s[i] * v[p[i]]
OH_INDEX = {g: i for i, g in enumerate(OH)}
def gapply(g, v):
    p, s = g; return (s[0] * v[p[0]], s[1] * v[p[1]], s[2] * v[p[2]])
def gcompose(g, h):
    """(g o h)(v) = g(h(v))."""
    gp, gs = g; hp, hs = h
    return (tuple(hp[gp[i]] for i in range(3)), tuple(gs[i] * hs[gp[i]] for i in range(3)))
def gdet(g):
    p, s = g; par = 1
    for i in range(3):
        for j in range(i + 1, 3):
            if p[i] > p[j]: par = -par
    return par * s[0] * s[1] * s[2]
IDENT = ((0, 1, 2), (1, 1, 1)); INV = ((0, 1, 2), (-1, -1, -1))
MULT = [[OH_INDEX[gcompose(g, h)] for h in OH] for g in OH]
def gorder(i):
    j = i; n = 1
    while OH[j] != IDENT: j = MULT[j][i]; n += 1
    return n
ORDER = [gorder(i) for i in range(48)]
DET = [gdet(g) for g in OH]
O_ROT = frozenset(i for i in range(48) if DET[i] == 1)
def gmatrix(i):
    p, s = OH[i]; M = np.zeros((3, 3), int)
    for r in range(3): M[r, p[r]] = s[r]
    return M

def closure(gens):
    S = {OH_INDEX[IDENT]}; frontier = list(gens)
    S.update(frontier)
    changed = True
    while changed:
        changed = False
        for a in list(S):
            for b in list(S):
                c = MULT[a][b]
                if c not in S: S.add(c); changed = True
    return frozenset(S)

def all_subgroups():
    subs = {closure([i]) for i in range(48)}
    while True:
        new = set()
        L = list(subs)
        for i, A in enumerate(L):
            for B in L[i + 1:]:
                if A <= B or B <= A: continue
                C = closure(A | B)
                if C not in subs: new.add(C)
        if not new: break
        subs |= new
    return sorted(subs, key=lambda S: (-len(S), sorted(S)))

def group_label(S):
    n = len(S); rot = [i for i in S if DET[i] == 1]; nrot = len(rot); inv = OH_INDEX[INV] in S
    maxrot = max(ORDER[i] for i in rot); imp = [ORDER[i] for i in S if DET[i] == -1]; maximp = max(imp) if imp else 0
    key = (n, nrot, inv, maxrot, maximp)
    table = {(48, 24, True, 4, 6): "O_h", (24, 24, False, 4, 0): "O", (24, 12, True, 3, 6): "T_h",
             (24, 12, False, 3, 4): "T_d", (16, 8, True, 4, 4): "D_4h", (12, 12, False, 3, 0): "T",
             (12, 6, True, 3, 6): "D_3d", (8, 8, False, 4, 0): "D_4", (8, 4, True, 4, 4): "C_4h",
             (8, 4, True, 2, 2): "D_2h", (8, 4, False, 4, 2): "C_4v", (8, 4, False, 2, 4): "D_2d",
             (6, 6, False, 3, 0): "D_3", (6, 3, True, 3, 6): "S_6", (6, 3, False, 3, 2): "C_3v",
             (4, 4, False, 4, 0): "C_4", (4, 4, False, 2, 0): "D_2", (4, 2, True, 2, 2): "C_2h",
             (4, 2, False, 2, 4): "S_4", (4, 2, False, 2, 2): "C_2v", (3, 3, False, 3, 0): "C_3",
             (2, 2, False, 2, 0): "C_2", (2, 1, True, 1, 2): "C_i", (2, 1, False, 1, 2): "C_s",
             (1, 1, False, 1, 0): "C_1"}
    return table.get(key, "G%d(rot%d%s)" % (n, nrot, ",inv" if inv else ""))

SUBGROUPS = all_subgroups()
SUBLABEL = {S: group_label(S) for S in SUBGROUPS}
OH_ALL = frozenset(range(48))
def glabel(S): return SUBLABEL.get(S, group_label(S))

def orbit_type(v):
    return tuple(sorted(abs(t) for t in v))

def stabiliser_set(V):
    """Elements of O_h fixing the vertex SET V (a frozenset)."""
    return frozenset(i for i in range(48) if frozenset(gapply(OH[i], v) for v in V) == V)

def canon_poly(seq):
    """Unoriented cyclic polygon: min over rotations and reversal."""
    seq = tuple(seq); e = len(seq); rev = seq[::-1]
    best = None
    for s in (seq, rev):
        for k in range(e):
            t = s[k:] + s[:k]
            if best is None or t < best: best = t
    return best

def stabiliser_poly(C):
    cp = canon_poly(C)
    return frozenset(i for i in range(48) if canon_poly([gapply(OH[i], v) for v in C]) == cp)

def oh_class_poly(C):
    return min(canon_poly([gapply(g, v) for v in C]) for g in OH)

def affine_class_poly(C):
    """Canonical form of a polygon up to O_h, ALL translations, cyclic relabelling and reversal."""
    best = None
    for g in OH:
        Q = [gapply(g, v) for v in C]; e = len(Q)
        for s in (Q, Q[::-1]):
            for k in range(e):
                t = s[k:] + s[:k]; t0 = t[0]
                tt = tuple((v[0]-t0[0], v[1]-t0[1], v[2]-t0[2]) for v in t)
                if best is None or tt < best: best = tt
    return best

def equivariance_group(q):
    """E_q = {g in O_h : g R_q g^-1 = R_q}.  For improper g = -g', g R g^-1 = g' R g'^-1, so the condition is
    det(g) g n = n (n the axis), plus det(g) g n = -n when R_q is a half-turn (a = 0).  f_q commutes with E_q
    because coordinatewise rounding commutes with signed permutations when there are no ties."""
    n = (q[1], q[2], q[3]); negn = (-n[0], -n[1], -n[2])
    ok = (n, negn) if q[0] == 0 else (n,)
    return frozenset(i for i in range(48) if tuple(DET[i] * t for t in gapply(OH[i], n)) in ok)

def axis_type(q):
    n = (q[1], q[2], q[3])
    stab = frozenset(i for i in range(48) if gapply(OH[i], n) in (n, tuple(-t for t in n)))
    return glabel(stab), orbit_type(n)

# =====================================================================================================
# 3. geometry of a cycle
# =====================================================================================================
def sub3(u, v): return (u[0]-v[0], u[1]-v[1], u[2]-v[2])
def add3(u, v): return (u[0]+v[0], u[1]+v[1], u[2]+v[2])
def cross3(u, v): return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
def dot3(u, v): return u[0]*v[0]+u[1]*v[1]+u[2]*v[2]
def primitive(n):
    g = math.gcd(math.gcd(abs(n[0]), abs(n[1])), abs(n[2]))
    if g == 0: return n
    n = (n[0]//g, n[1]//g, n[2]//g)
    for t in n:
        if t != 0: return n if t > 0 else (-n[0], -n[1], -n[2])
    return n

def rank_and_normal(C):
    """Exact rank of {v_i - v_0} (0, 1, 2 or 3) and, for rank 2, the primitive integer normal."""
    v0 = C[0]; d1 = None
    for v in C[1:]:
        d = sub3(v, v0)
        if d != (0, 0, 0): d1 = d; break
    if d1 is None: return 0, None
    n = None
    for v in C[1:]:
        c = cross3(d1, sub3(v, v0))
        if c != (0, 0, 0): n = c; break
    if n is None: return 1, None
    for v in C[1:]:
        if dot3(n, sub3(v, v0)) != 0: return 3, None
    return 2, primitive(n)

def project2d(C, n):
    """Exact 2D integer coordinates of a planar lattice polygon: drop the coordinate with the largest |n_k|
    (a parallel projection along e_k, injective on the plane since n_k != 0)."""
    k = max(range(3), key=lambda i: abs(n[i]))
    keep = [i for i in range(3) if i != k]
    return [(v[keep[0]], v[keep[1]]) for v in C]

def _orient(a, b, c): return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])

def crossings2d(P):
    """Number of properly crossing pairs of non-adjacent edges (exact)."""
    e = len(P); cnt = 0
    if e < 4: return 0
    for i in range(e):
        a, b = P[i], P[(i+1) % e]
        for j in range(i + 2, e):
            if i == 0 and j == e - 1: continue
            c, d = P[j], P[(j+1) % e]
            o1, o2 = _orient(a, b, c), _orient(a, b, d); o3, o4 = _orient(c, d, a), _orient(c, d, b)
            if o1 * o2 < 0 and o3 * o4 < 0: cnt += 1
    return cnt

def winding_about_axis(C, n):
    """Winding number of the polygon projected onto the plane perpendicular to n, about the axis."""
    n = np.array(n, float); n /= np.linalg.norm(n)
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(n, a); u /= np.linalg.norm(u); w = np.cross(n, u)
    P = np.array(C, float); x = P @ u; y = P @ w
    if np.any((np.abs(x) < 1e-12) & (np.abs(y) < 1e-12)): return None, None
    ang = np.angle((x + 1j*y))
    d = np.diff(np.concatenate([ang, ang[:1]])); d = (d + np.pi) % (2*np.pi) - np.pi
    rperp = float(np.mean(np.hypot(x, y)))
    return float(np.sum(d) / (2*np.pi)), rperp

def edge_lengths(C):
    e = len(C); return [math.sqrt(sum(t*t for t in sub3(C[(i+1) % e], C[i]))) for i in range(e)]

def action_type(C):
    """How the map acts on the cycle C (v_i -> v_{i+1}):
       'O_h'      : v_{i+1} = g v_i for one g in O_h (an exact linear lattice symmetry about the centre);
       'affine'   : v_{i+1} = g v_i + t, g in O_h, t integer, t != 0 (exact affine lattice symmetry);
       'isometry' : some isometry of R^3 maps v_i -> v_{i+1} for all i (squared-distance matrix shift-invariant),
                    but no lattice symmetry does;
       'digital'  : no isometry does.  Returns (type, g-index or None)."""
    e = len(C)
    for gi in range(48):
        g = OH[gi]
        if all(gapply(g, C[i]) == C[(i+1) % e] for i in range(e)): return "O_h", gi
    for gi in range(48):
        g = OH[gi]; t = sub3(C[1 % e], gapply(g, C[0]))
        if all(add3(gapply(g, C[i]), t) == C[(i+1) % e] for i in range(e)): return "affine", gi
    for i in range(e):
        for j in range(i + 1, e):
            d1 = sub3(C[i], C[j]); d2 = sub3(C[(i+1) % e], C[(j+1) % e])
            if dot3(d1, d1) != dot3(d2, d2): return "digital", None
    return "isometry", None

def analyse_cycle(C, q, Eq, full=True):
    e = len(C); rank, nrm = rank_and_normal(C)
    V = frozenset(C); types = {orbit_type(v) for v in C}
    SV = stabiliser_set(V) if (full or len(types) <= 2) else frozenset()
    SC = stabiliser_poly(C) if (e >= 3 and len(types) <= 2) else SV
    axis = (q[1], q[2], q[3])
    w, rperp = winding_about_axis(C, axis)
    cr = crossings2d(project2d(C, nrm)) if (rank == 2 and e >= 4 and (len(types) <= 2 or e <= 40)) else None
    els = edge_lengths(C) if e >= 2 else [0.0]
    act, g_act = action_type(C) if e >= 3 else ("trivial", None)
    # quotient data w.r.t. the equivariance group: smallest j with v_j = g v_0, g in E_q (prefer the g whose
    # order equals e / j, i.e. the holonomy acting as a shift by j on the cycle)
    v0 = C[0]; eq = None; h = None
    for j in range(1, e + 1):
        vj = C[j % e]; cands = [g for g in Eq if gapply(OH[g], v0) == vj]
        if cands:
            eq = j; good = [g for g in cands if ORDER[g] == e // j]; h = (good or cands)[0]; break
    return dict(e=e, rank=rank, normal=nrm, planar=rank <= 2, n_types=len(types), types=sorted(types),
                SV=len(SV), SV_label=glabel(SV) if SV else "-", SC=len(SC),
                SC_label=glabel(SC) if SC else "-", winding=w, rperp=rperp, crossings=cr,
                edge_min=min(els), edge_max=max(els), eq=eq, h=h, h_ord=(ORDER[h] if h is not None else None),
                action=act, g_action=g_act, minnorm=sum(t*t for t in C[0]))

# =====================================================================================================
# 4. objects G(C): Hill's faceting construction with F = a cycle polygon
# =====================================================================================================
def face_normal(F):
    r, n = rank_and_normal(F); return n if r == 2 else None

def classify_faces(faces):
    """Classify a set of polygons (each a tuple of points) as polyhedron / compound / etc."""
    faces = sorted(set(faces)); V = sorted({v for F in faces for v in F})
    edges = Counter()
    edge_faces = defaultdict(list)
    for fi, F in enumerate(faces):
        e = len(F)
        for i in range(e):
            ed = frozenset((F[i], F[(i+1) % e])); edges[ed] += 1; edge_faces[ed].append(fi)
    mult = Counter(edges.values())
    vsets = Counter(frozenset(F) for F in faces); coincident = any(c > 1 for c in vsets.values())
    normals = [face_normal(F) for F in faces]; planar = all(n is not None for n in normals)
    parent = list(range(len(faces)))
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    coplanar_adj = False
    for ed, fl in edge_faces.items():
        for a in fl:
            for b in fl:
                if a < b:
                    parent[find(a)] = find(b)
                    if planar and cross3(normals[a], normals[b]) == (0, 0, 0): coplanar_adj = True
    roots = defaultdict(list)
    for i in range(len(faces)): roots[find(i)].append(faces[i])
    components = sorted(roots.values(), key=lambda L: L[0])
    ncomp = len(components)
    all2 = set(mult) == {2}; all1 = set(mult) == {1}
    unicursal = None
    if all2:
        unicursal = True
        for v in V:
            fl = [fi for fi, F in enumerate(faces) if v in F]
            adj = defaultdict(set)
            for fi in fl:
                F = faces[fi]; e = len(F); i = F.index(v)
                for nb in (F[(i-1) % e], F[(i+1) % e]):
                    for fj in edge_faces[frozenset((v, nb))]:
                        if fj != fi: adj[fi].add(fj)
            seen = {fl[0]}; st = [fl[0]]
            while st:
                a = st.pop()
                for b in adj[a]:
                    if b not in seen: seen.add(b); st.append(b)
            if len(seen) != len(fl) or any(len(adj[fi]) != 2 for fi in fl): unicursal = False; break
    if all2 and ncomp == 1 and unicursal and not coincident and not coplanar_adj:
        cls = "polyhedron" if planar else "polyhedron(skew faces)"
    elif all2 and ncomp == 1 and unicursal and coplanar_adj: cls = "polyhedron(coplanar adjacent faces)"
    elif all2 and ncomp > 1 and unicursal and not coincident and not coplanar_adj: cls = "polyhedron compound(%d)" % ncomp
    elif all2 and ncomp > 1 and unicursal: cls = "degenerate compound(%d)" % ncomp
    elif all2: cls = "edge-2 but not unicursal"
    elif all1: cls = "polygon compound"
    else: cls = "mixed"
    fpv = Counter(v for F in faces for v in F)
    return dict(cls=cls, nV=len(V), nE=len(edges), nF=len(faces), mult=dict(sorted(mult.items())), planar=planar,
                ncomp=ncomp, unicursal=unicursal, coincident=coincident, coplanar_adj=coplanar_adj,
                faces_per_vertex=sorted(set(fpv.values())), faces=faces, components=components,
                chi=len(V) - len(edges) + len(faces))

def build_object(C, G):
    """Faces = {g C : g in G} (unoriented polygons).  Returns a classification dict or None if V(C) is not
    inside a single G-orbit."""
    orb0 = {gapply(OH[g], C[0]) for g in G}
    if not all(v in orb0 for v in C): return None
    faces = sorted({canon_poly([gapply(OH[g], v) for v in C]) for g in G})
    ob = classify_faces(faces)
    stab = frozenset(i for i in range(48) if sorted({canon_poly([gapply(OH[i], v) for v in F]) for F in faces}) == ob["faces"])
    ob.update(G=glabel(G), Gorder=len(G), stab=glabel(stab), stab_order=len(stab),
              schlafli="{%d,%s}" % (len(C), "/".join(str(k) for k in ob["faces_per_vertex"])))
    return ob

def objects_for_cycle(C):
    """All distinct G(C), G <= O_h, with V(C) in a single G-orbit; deduplicated by face set, keeping the
    smallest G that produces each face set (and the full O_h-stabiliser)."""
    out = {}
    for G in SUBGROUPS:
        ob = build_object(C, G)
        if ob is None: continue
        key = tuple(ob["faces"])
        if key not in out or ob["Gorder"] < out[key]["Gorder"]: out[key] = ob
    return list(out.values())

def face_set_stabiliser(faces):
    key = sorted({canon_poly(F) for F in faces})
    return frozenset(i for i in range(48) if sorted({canon_poly([gapply(OH[i], v) for v in F]) for F in faces}) == key)

PHI = (1 + 5 ** 0.5) / 2
def phi_substitution(faces):
    """For faces on the 12 points cyclic-perm(0, +-1, +-2): replace |coordinate| 2 by phi.  If the result is the
    icosahedron (0, +-1, +-phi) and every face becomes a planar regular pentagon or pentagram, return the name of the
    Kepler-Poinsot / Platonic object obtained, else None."""
    V = sorted({v for F in faces for v in F})
    if {tuple(sorted(abs(t) for t in v)) for v in V} != {(0, 1, 2)}: return None
    sub = lambda v: np.array([np.sign(t) * (PHI if abs(t) == 2 else abs(t)) for t in v], float)
    kinds = set()
    for F in faces:
        P = np.array([sub(v) for v in F]); c = P.mean(axis=0)
        n = np.cross(P[1] - P[0], P[2] - P[0]); n /= np.linalg.norm(n)
        if np.max(np.abs((P - c) @ n)) > 1e-9: return None
        a = np.cross(n, [1, 0, 0] if abs(n[0]) < 0.9 else [0, 1, 0]); a /= np.linalg.norm(a); b = np.cross(n, a)
        ang = np.degrees(np.arctan2((P - c) @ b, (P - c) @ a)); st = ((np.diff(np.r_[ang, ang[0]]) + 180) % 360) - 180
        r = np.linalg.norm(P - c, axis=1)
        if np.ptp(r) > 1e-9: return None
        if np.allclose(np.abs(st), 72): kinds.add("pentagon")
        elif np.allclose(np.abs(st), 144): kinds.add("pentagram")
        else: return None
    if kinds == {"pentagram"}: return "small stellated dodecahedron {5/2,5} (planar pentagrams)"
    if kinds == {"pentagon"}: return "great dodecahedron {5,5/2} (planar pentagons)"
    return None

def tetra_name(faces, S):
    """A face-transitive tetrahedron is a disphenoid (opposite edges equal); name it by its distinct edge lengths and
    record which part of its symmetry is a lattice symmetry (stabiliser in O_h)."""
    V = sorted({v for F in faces for v in F})
    d = {frozenset((x, y)): sum((a - b) ** 2 for a, b in zip(x, y)) for x, y in itertools.combinations(V, 2)}
    pairs = [(frozenset((V[0], V[1])), frozenset((V[2], V[3]))), (frozenset((V[0], V[2])), frozenset((V[1], V[3]))),
             (frozenset((V[0], V[3])), frozenset((V[1], V[2])))]
    if not all(d[a] == d[b] for a, b in pairs): return "non-isohedral tetrahedron?"
    k = len({d[a] for a, b in pairs})
    nm = {1: "regular tetrahedron", 2: "tetragonal disphenoid", 3: "rhombic disphenoid"}[k]
    full = {1: "T_d", 2: "D_2d", 3: "D_2"}[k]
    return nm if S == full else "%s (lattice part of its %s: %s)" % (nm, full, S)

def name_object(ob, e):
    """Identify the noble polyhedra among the objects (Hill's list restricted to lattice point groups) and a few
    known non-Hill objects (compounds, skew-faced)."""
    c, nV, nF, S = ob["cls"], ob["nV"], ob["nF"], ob["stab"]
    if c == "polyhedron" and e == 3 and nV == 4 and nF == 4:
        return tetra_name(ob["faces"], S)
    if c == "polyhedron" and e == 3 and nV == 6 and nF == 8 and S == "O_h": return "octahedron"
    if c == "polyhedron" and e == 4 and nV == 8 and nF == 6 and S == "O_h": return "cube"
    if c.startswith("polyhedron compound"):
        if e == 3 and nV == 8 and nF == 8 and S == "O_h": return "stella octangula (2 regular tetrahedra)"
        comp = ob["components"][0]; sub = classify_faces(comp); sub["stab"] = glabel(face_set_stabiliser(comp))
        sn = name_object(sub, e) or sub["cls"]
        return "compound of %d %ss" % (ob["ncomp"], sn)
    if c.startswith("degenerate compound"): return "degenerate compound (coplanar adjacent faces)"
    if c == "polyhedron(skew faces)" and e == 6 and nV == 8 and nF == 4 and S == "O_h": return "Petrial of the cube {6,3}_4 (skew hexagons)"
    if c == "polyhedron(skew faces)" and e == 5 and nV == 12 and nF == 12:
        ps = phi_substitution(ob["faces"])
        if ps: return "skew {5,5} on the pseudo-icosahedron (0,+-1,+-2); 2 -> phi gives the %s" % ps
    if c == "polyhedron(skew faces)": return "skew-faced (outside Hill Def. 2.3)"
    if c == "polyhedron(coplanar adjacent faces)": return "degenerate (coplanar adjacent faces)"
    if c.startswith("polyhedron"): return "OTHER (inspect)"
    return ""

# =====================================================================================================
# 5. quaternion classes
# =====================================================================================================
O_ELEMS = [OH[i] for i in sorted(O_ROT)]
def q_class_key(q):
    a, b, c, d = q; best = None
    for s in (1, -1):
        for g in O_ELEMS:
            v = gapply(g, (s*b, s*c, s*d)); t = (s*a,) + v
            if best is None or t > best: best = t
    return best

def quaternion_classes(Nmax=50, odd_only=True):
    B = int(math.sqrt(Nmax)) + 1; classes = {}
    for a in range(0, B + 1):
        for b in range(-B, B + 1):
            for c in range(-B, B + 1):
                for d in range(-B, B + 1):
                    N = a*a + b*b + c*c + d*d
                    if N < 3 or N > Nmax or (odd_only and N % 2 == 0): continue
                    if math.gcd(math.gcd(a, abs(b)), math.gcd(abs(c), abs(d))) != 1: continue
                    if b == c == d == 0: continue
                    classes.setdefault(q_class_key((a, b, c, d)), N)
    return sorted(classes, key=lambda q: (qnorm(q), tuple(-t for t in q)))

def conjugates(q):
    """All quaternions (a, g v) for g in O (the O-conjugates of the rotation), as a set."""
    a, b, c, d = q
    return sorted({(a,) + gapply(g, (b, c, d)) for g in O_ELEMS})

# =====================================================================================================
# 6. hex plane
# =====================================================================================================
def phi(z):
    a, b = z; return (a, b - a, -b)
def phi_inv(v):
    x, y, z = v; assert x + y + z == 0; return (x, -z)

def a2_round(num, N):
    """Nearest point of A2 = {v in Z^3 : sum v = 0} to num/N (num integer 3-vector with sum 0): Conway-Sloane
    (1982) decoder.  Returns (point, tie_flag)."""
    f = [(2*m + N) // (2*N) for m in num]
    d = [num[i] - N*f[i] for i in range(3)]          # N * (w_i - f_i) in (-N/2, N/2)
    delta = sum(f); tie = False
    if delta > 0:
        order = sorted(range(3), key=lambda i: d[i])   # most negative first (rounded up the most)
        if delta < 3 and d[order[delta-1]] == d[order[delta]]: tie = True
        for i in order[:delta]: f[i] -= 1
    elif delta < 0:
        order = sorted(range(3), key=lambda i: -d[i])
        k = -delta
        if k < 3 and d[order[k-1]] == d[order[k]]: tie = True
        for i in order[:k]: f[i] += 1
    return tuple(f), tie

def hex_resonance_map(a, b):
    """The hex resonance map z -> round((pbar/p) z) (Voronoi rounding, = (mu z + c(z))/p with c(z) the smallest
    representative of -mu z mod p) for pi = (a+b) + 2b w, p = pibar, mu = pbar = pi.  NB: the full rule of
    scripts/eisenstein_rules additionally divides by p when p | z; this is the pure digitised rotation."""
    pi_ = (a + b, 2*b); p = hex_conj(pi_); P = HexPrime("p", p); N = P.N; mu = pi_
    negmu = (-mu[0], -mu[1])
    def step(z):
        c = hex_small_rep(hexmod.mul(negmu, z), p, N)
        w = hexmod.add(hexmod.mul(mu, z), c)
        return P.div(w)
    return step, pi_, p, N

def hex_sweep(step, R=60, cap=10**12, maxlen=20000):
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(hexmod.canonical(path[seen[z]:]), len(cycles)); break
                if hexmod.norm(z) > cap or len(path) > maxlen: res = "und"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p_ in path: fate[p_] = res
            basin[res] += 1
    tot = sum(basin.values())
    return [(c, basin[i]) for c, i in cycles.items()], basin["und"] / tot

HEX_UNITS = hexmod.UNITS
def hex_unit_class(cyc):
    return min(hexmod.canonical([hexmod.mul(u, z) for z in cyc]) for u in HEX_UNITS)
def hex_quotient(cyc):
    z0 = cyc[0]; e = len(cyc)
    for j in range(1, e + 1):
        zj = cyc[j % e]
        for u in HEX_UNITS:
            if hexmod.mul(u, z0) == zj: return j, u
    return None, None
HEX_UNIT_ORD = {hexmod.ONE: 1, hexmod.neg(hexmod.ONE): 2, hexmod.W: 3, hexmod.W2: 3, hexmod.neg(hexmod.W): 6, hexmod.neg(hexmod.W2): 6}

# =====================================================================================================
# 7. plotting
# =====================================================================================================
def draw_object(ax, faces, title, color="C0", alpha=0.35, show_vertices=True, highlight=None, centre=None):
    polys = [np.array(F, float) for F in faces]
    pc = Poly3DCollection(polys, alpha=alpha, facecolor=color, edgecolor="k", linewidths=0.7)
    ax.add_collection3d(pc)
    pts = np.array(sorted({v for F in faces for v in F}), float)
    if show_vertices: ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2], color="k", s=8)
    if highlight:
        for k, (cyc, col) in enumerate(highlight):
            P = np.array(list(cyc) + [cyc[0]], float)
            ax.plot(P[:, 0], P[:, 1], P[:, 2], color=col, lw=2.2)
    c = np.zeros(3) if centre is None else np.array(centre, float)
    m = float(np.abs(pts - c).max()) if len(pts) else 1
    ax.set_xlim(c[0]-m, c[0]+m); ax.set_ylim(c[1]-m, c[1]+m); ax.set_zlim(c[2]-m, c[2]+m)
    ax.set_box_aspect((1, 1, 1)); ax.set_title(title, fontsize=7.5)
    ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])

# =====================================================================================================
# 8. the search (shared by the origin-centred and the cube-centre-centred maps)
# =====================================================================================================
def run_search(QS, mode, R, CAP):
    """mode 'origin': f_q on Z^3, starts |v|_inf <= R.  mode 'centre': f^c_q in odd coordinates u = 2v - 1."""
    log("\n" + "-" * 100)
    log("SEARCH mode = %s   (%s)" % (mode, "f_q(v) = round(R_q v), starts |x|,|y|,|z| <= %d, cap |v|_inf <= %d" % (R, CAP)
        if mode == "origin" else "f^c_q = round(c + R_q(v - c)) in u = 2v-1, starts v in [-%d, %d]^3, cap |u|_inf <= %d" % (R, R + 1, 2*CAP)))
    starts = box_starts(R) if mode == "origin" else odd_box_starts(R)
    cap = CAP if mode == "origin" else 2 * CAP
    per_q = []; hit_classes = {}; hit_table = Counter(); hit_rows = []; near_e = Counter(); near_examples = []
    small_classes = defaultdict(set)          # O_h-class (unoriented polygon) -> set of q, e <= 8, all cycles
    affine4 = defaultdict(set)                # affine class of every 4-cycle -> set of q
    act_all = Counter(); act_hits = Counter(); bowties = []; n_planar4 = 0
    tot_cycles = tot_ties = 0; tot_und = 0.0
    for qi, q in enumerate(QS):
        ties = [0]
        step = make_step(q, count_ties=ties) if mode == "origin" else make_step_centre(q, count_ties=ties)
        Eq = equivariance_group(q); N = qnorm(q); ax_label, ax_type = axis_type(q); theta = angle_deg(q)
        t1 = time.time(); cycles, und, npts = sweep(step, starts, cap=cap); dt = time.time() - t1
        tot_ties += ties[0]; tot_und += und; tot_cycles += len(cycles)
        classes = set(); n_hit = n_near = n_small = n_planar = 0; emax = 0; hit_r = []; acts = Counter()
        quo_ok = quo_n = 0
        for C, bas in cycles:
            C = list(C); e = len(C); emax = max(emax, e)
            classes.add(min(canonical([gapply(OH[g], v) for v in C]) for g in Eq))
            if e <= 8: small_classes[oh_class_poly(C)].add(q)
            if e <= 2: n_small += 1; continue
            info = analyse_cycle(C, q, Eq, full=False)
            if info["eq"] is not None:
                quo_n += 1; quo_ok += (e == info["eq"] * info["h_ord"])
            acts[info["action"]] += 1; act_all[info["action"]] += 1
            if info["planar"]: n_planar += 1
            if e == 4:
                affine4[affine_class_poly(C)].add(q)
                if info["planar"]:
                    n_planar4 += 1
                    if info["crossings"] and len(bowties) < 2000: bowties.append(dict(q=q, C=C, action=info["action"]))
            if info["n_types"] == 1:
                n_hit += 1; hit_r.append(info["rperp"] or 0); act_hits[info["action"]] += 1
                hit_table[(N, ax_label, e, info["planar"], info["action"])] += 1
                key = oh_class_poly(C)
                hc = hit_classes.setdefault(key, dict(C=C, e=e, planar=info["planar"], type=info["types"][0],
                                                      SV=info["SV_label"], SC=info["SC_label"], crossings=info["crossings"],
                                                      rperp=info["rperp"], winding=info["winding"], edge_min=info["edge_min"],
                                                      edge_max=info["edge_max"], action=info["action"], sources=[]))
                hc["sources"].append((q, N))
                hit_rows.append(dict(q=q, N=N, axis=ax_label, e=e, planar=info["planar"], type=info["types"][0],
                                     SV=info["SV_label"], rperp=info["rperp"], minnorm=info["minnorm"], action=info["action"]))
            elif info["n_types"] == 2:
                n_near += 1; near_e[e] += 1
                if len(near_examples) < 60: near_examples.append(dict(q=q, N=N, e=e, planar=info["planar"], types=info["types"], C=C, action=info["action"]))
        row = dict(q=q, N=N, angle=theta, axis=ax_label, axis_type=ax_type, Eq=glabel(Eq), ncyc=len(cycles),
                   nclasses=len(classes), undecided=und, visited=npts, ties=ties[0], emax=emax, n_e_le_2=n_small,
                   n_planar=n_planar, n_hits=n_hit, n_near=n_near, max_rperp_hit=(max(hit_r) if hit_r else 0.0),
                   quo_ok=quo_ok, quo_n=quo_n, actions=dict(acts), seconds=dt)
        per_q.append(row)
        log("[%3d/%3d] q=%-14s N=%2d ang=%6.1f axis=%-5s E_q=%-4s cyc=%5d cls=%5d und=%.3f ties=%d emax=%4d e<=2:%4d"
            " planar(e>=3):%4d HITS:%3d near:%4d rperp(hit)<=%.2f act=%s e=eq*ord(h):%d/%d %.1fs"
            % (qi + 1, len(QS), q, N, theta, ax_label, glabel(Eq), len(cycles), len(classes), und, ties[0], emax, n_small,
               n_planar, n_hit, n_near, row["max_rperp_hit"], dict(acts), quo_ok, quo_n, dt))
    log("\nTOTAL (%s): %d cycles over %d classes; ties %d; mean undecided fraction %.4f" % (mode, tot_cycles, len(QS), tot_ties, tot_und / len(QS)))
    log("how f acts on its cycles with e >= 3 (all cycles): %s" % dict(act_all))
    log("how f acts on the HIT cycles (e >= 3, vertex set in one O_h-orbit): %s" % dict(act_hits))
    log("\nHIT TABLE (cycles with e >= 3 whose vertex set lies in ONE O_h-orbit), by (N, axis type, e, planar, action):")
    log("  %4s %-6s %3s %-6s %-9s %s" % ("N", "axis", "e", "planar", "action", "count"))
    for (N, axl, e, pl, act), c in sorted(hit_table.items()):
        log("  %4d %-6s %3d %-6s %-9s %d" % (N, axl, e, str(pl), act, c))
    by_e = Counter(); by_N = Counter()
    for (N, axl, e, pl, act), c in hit_table.items(): by_e[e] += c; by_N[N] += c
    log("  hits by e: %s" % dict(sorted(by_e.items())))
    log("  hits by N: %s" % dict(sorted(by_N.items())))
    log("  max r_perp over all hit cycles: %.3f;  hits with r_perp > 2: %d of %d"
        % (max([r["rperp"] or 0 for r in hit_rows] or [0]), sum(1 for r in hit_rows if (r["rperp"] or 0) > 2), len(hit_rows)))
    log("  near-hits (vertex set = union of exactly two O_h-orbits): %d cycles; e distribution %s"
        % (sum(r["n_near"] for r in per_q), dict(sorted(near_e.items()))))
    log("  planar 4-cycles: %d; of them crossed ('bowtie'): %d %s" % (n_planar4, len(bowties),
        ("e.g. %s q=%s action=%s" % (bowties[0]["C"], bowties[0]["q"], bowties[0]["action"])) if bowties else ""))
    log("\nDISTINCT HIT POLYGON CLASSES (up to O_h): %d" % len(hit_classes))
    log("  %-3s %-6s %-10s %-5s %-5s %-5s %-7s %-6s %-9s %-4s %s" % ("e", "planar", "type", "SV", "SC", "cross", "rperp", "wind", "action", "#q", "example / edge min-max"))
    obj_table = {}
    for key, hc in sorted(hit_classes.items(), key=lambda kv: (kv[1]["e"], kv[1]["type"], kv[0])):
        obs = objects_for_cycle(hc["C"]); hc["objects"] = obs
        ohob = build_object(hc["C"], OH_ALL); hc["Oh_object"] = ohob["cls"] if ohob else None
        log("  %-3d %-6s %-10s %-5s %-5s %-5s %-7.2f %-6s %-9s %-4d %s  edges %.2f-%.2f  | O_h-orbit: %s" % (hc["e"], hc["planar"], hc["type"], hc["SV"], hc["SC"],
            "-" if hc["crossings"] is None else hc["crossings"], hc["rperp"] or 0, ("%.2f" % hc["winding"]) if hc["winding"] is not None else "-",
            hc["action"], len(set(hc["sources"])), hc["C"], hc["edge_min"], hc["edge_max"], hc["Oh_object"]))
        for ob in obs:
            nm = name_object(ob, hc["e"])
            if ob["cls"] != "polygon compound" or hc["e"] >= 5:
                log("       -> %-36s G=%-4s V/E/F=%2d/%3d/%2d mult=%s Sym=%-4s %s %s" % (ob["cls"], ob["G"], ob["nV"], ob["nE"], ob["nF"], ob["mult"], ob["stab"], ob["schlafli"], nm))
            obj_table.setdefault(tuple(ob["faces"]), dict(ob, polygon=hc["C"], e=hc["e"], type=hc["type"], action=hc["action"], name=nm,
                                                           sources=sorted(set(hc["sources"]))))
    polyhedra = [ob for ob in obj_table.values() if ob["cls"].startswith("polyhedron")]
    log("\nOBJECTS G(C) FROM %s-SEARCH HITS: %d distinct face sets; classes %s" % (mode.upper(), len(obj_table), dict(Counter(ob["cls"] for ob in obj_table.values()))))
    log("  POLYHEDRA and polyhedron compounds (named):")
    for ob in sorted(polyhedra, key=lambda o: (o["nV"], o["nF"], o["cls"], o["type"])):
        log("   %-30s %-24s V/E/F=%2d/%3d/%2d %s G=%-4s Sym=%-4s face e=%d type %s action %s polygon %s  from %d q, e.g. %s"
            % (ob["name"], ob["cls"], ob["nV"], ob["nE"], ob["nF"], ob["schlafli"], ob["G"], ob["stab"], ob["e"], ob["type"],
               ob["action"], ob["polygon"], len(ob["sources"]), ob["sources"][:4]))
    names = Counter(ob["name"] for ob in polyhedra)
    log("  name tally: %s" % dict(names))
    return dict(per_q=per_q, hit_classes=hit_classes, hit_table=hit_table, hit_rows=hit_rows, near_e=near_e,
                near_examples=near_examples, obj_table=obj_table, polyhedra=polyhedra, small_classes=small_classes,
                affine4=affine4, act_all=act_all, act_hits=act_hits, bowties=bowties, n_planar4=n_planar4,
                tot_cycles=tot_cycles, tot_ties=tot_ties, mean_und=tot_und / len(QS))

def search_json(S, mode, R, CAP, QS):
    return dict(mode=mode, R=R, cap=CAP, n_classes=len(QS), per_q=S["per_q"], total_cycles=S["tot_cycles"], ties=S["tot_ties"],
                mean_undecided=S["mean_und"], action_all=dict(S["act_all"]), action_hits=dict(S["act_hits"]),
                hit_table=[dict(N=N, axis=a, e=e, planar=p, action=act, count=c) for (N, a, e, p, act), c in sorted(S["hit_table"].items())],
                hit_classes=[dict(C=[list(v) for v in hc["C"]], e=hc["e"], planar=hc["planar"], type=list(hc["type"]), SV=hc["SV"], SC=hc["SC"],
                                  crossings=hc["crossings"], rperp=hc["rperp"], winding=hc["winding"], action=hc["action"], Oh_object=hc["Oh_object"],
                                  sources=sorted(set(hc["sources"])),
                                  objects=[{k: v for k, v in ob.items() if k not in ("faces", "components")} for ob in hc["objects"]]) for hc in S["hit_classes"].values()],
                objects=[dict({k: v for k, v in ob.items() if k not in ("faces", "components")}, polygon=[list(v) for v in ob["polygon"]]) for ob in S["obj_table"].values()],
                polyhedra=[dict({k: v for k, v in ob.items() if k not in ("faces", "components")}, polygon=[list(v) for v in ob["polygon"]]) for ob in S["polyhedra"]],
                near_hits_total=sum(r["n_near"] for r in S["per_q"]), near_e=dict(S["near_e"]),
                near_examples=[dict(x, C=[list(v) for v in x["C"]]) for x in S["near_examples"]],
                planar_4cycles=S["n_planar4"], bowtie_4cycles=len(S["bowties"]),
                bowtie_examples=[dict(x, C=[list(v) for v in x["C"]]) for x in S["bowties"][:20]])

# =====================================================================================================
# 9. PC(6,3,1)
# =====================================================================================================
def pc631():
    top = [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]
    T = (1, 1, 1); bot = [add3(v, T) for v in top]
    A = {j + 1: top[j] for j in range(6)}; B = {j + 1: bot[j] for j in range(6)}
    w = lambda k: (k - 1) % 6 + 1
    faces = []
    for j in range(1, 7):              # Hill Def. 4.1 / item1_catalogue.stephanoid_faces('PC', 6, 3, 1)
        faces.append((A[j], B[w(j + 1)], A[w(j + 3)], B[w(j + 2)]))
        faces.append((B[j], A[w(j + 1)], B[w(j + 3)], A[w(j + 2)]))
    return top, bot, faces

def isometry_group(V, faces, centre):
    """All orthogonal maps about `centre` preserving the vertex set and the face set (numerical, exact check by
    rounding).  Returns list of 3x3 matrices."""
    c = np.array(centre, float); P = np.array(V, float) - c
    Vset = {tuple(np.round(p * 2).astype(int)) for p in P}   # doubled coords are integral here
    Fset = {canon_poly([tuple(np.round((np.array(v, float) - c) * 2).astype(int)) for v in F]) for F in faces}
    # a basis of 3 vertices
    idx = None
    for i, j, k in itertools.combinations(range(len(P)), 3):
        if abs(np.linalg.det(P[[i, j, k]])) > 1e-9: idx = (i, j, k); break
    X = P[list(idx)].T; Xinv = np.linalg.inv(X); out = []
    for a, b, d in itertools.permutations(range(len(P)), 3):
        Y = P[[a, b, d]].T; M = Y @ Xinv
        if not np.allclose(M @ M.T, np.eye(3), atol=1e-9): continue
        img = {tuple(np.round(M @ p * 2).astype(int)) for p in P}
        if img != Vset: continue
        fimg = {canon_poly([tuple(np.round(M @ (np.array(v, float) - c) * 2).astype(int)) for v in F]) for F in faces}
        if fimg != Fset: continue
        out.append(M)
    return out

# =====================================================================================================
# main
# =====================================================================================================
def main():
    global LOG
    LOG = open(os.path.join(HERE, "lattice_3d_quick.log" if QUICK else "lattice_3d.log"), "w", encoding="utf-8")
    t0 = time.time()
    log("=" * 100)
    log("lattice_3d.py -- digitised rotations round(R_q v) on Z^3 and Hill's faceting G(F) with F = a cycle")
    log("run %s;" % time.strftime("%Y-%m-%d %H:%M"), "quick mode" if QUICK else "full mode", "| O_h has", len(OH), "elements,",
        len(SUBGROUPS), "subgroups; labels:", dict(Counter(SUBLABEL.values())))
    assert len(SUBGROUPS) == 98, len(SUBGROUPS)
    RES = {"subgroups_of_Oh": len(SUBGROUPS), "subgroup_labels": dict(Counter(SUBLABEL.values()))}

    # ---- sanity of the rotation formula ----
    for q in [(1, 1, 0, 0), (1, 1, 1, 1), (2, 1, 1, 1), (3, 2, 1, 0), (5, 3, 1, 1)]:
        M = np.array(rot_matrix_int(q), float) / qnorm(q)
        assert np.allclose(M @ M.T, np.eye(3)) and abs(np.linalg.det(M) - 1) < 1e-12
        n = np.array(q[1:], float); assert np.allclose(M @ n, n)
        tr = np.trace(M); assert abs(math.degrees(math.acos(max(-1, min(1, (tr - 1) / 2)))) - min(angle_deg(q), 360 - angle_deg(q))) < 1e-9
    log("rotation formula checked: orthogonal, det 1, fixes the axis, trace gives the stated angle")

    # =====================================================================================
    # (a) exact symmetries
    # =====================================================================================
    Ra = 4 if QUICK else 6
    log("\n" + "=" * 100 + "\n(a) EXACT LATTICE SYMMETRIES  q = 1+i (90 deg about x), q = 1+i+j+k (120 deg about (1,1,1))")
    log("    (the other exact rotations: q = i (180 about x) and q = i+j (180 about (1,1,0)) have only fixed points and 2-cycles)")
    exact_rows = []; exact_objects = {}
    for q in [(1, 0, 0, 0), (0, 1, 0, 0), (0, 1, 1, 0), (1, 1, 0, 0), (1, 1, 1, 1)]:
        ties = [0]; step = make_step(q, count_ties=ties); Eq = equivariance_group(q)
        N = qnorm(q)
        g_elem = None
        for i in range(48):
            if all(gapply(OH[i], v) == step(v) for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 2, 3)]): g_elem = i
        assert g_elem is not None and DET[g_elem] == 1
        cycles, und, npts = sweep(step, box_starts(Ra), cap=20)
        es = Counter(len(c) for c, _ in cycles)
        log("q = %s  N = %d  angle %.1f  R_q = O_h element #%d of order %d, det %+d; ties %d; E_q = %s (%d);"
            " cycles from box R=%d: %d, undecided %.3f, periods %s" % (q, N, angle_deg(q), g_elem, ORDER[g_elem], DET[g_elem],
            ties[0], glabel(Eq), len(Eq), Ra, len(cycles), und, dict(sorted(es.items()))))
        if max(es) < 3: continue
        n_single = 0; polys = {}
        for C, bas in cycles:
            C = list(C); info = analyse_cycle(C, q, Eq)
            assert info["n_types"] == 1 and (info["e"] < 3 or info["action"] == "O_h")
            n_single += 1
            if info["e"] >= 3:
                polys.setdefault(oh_class_poly(C), (C, info))
        log("  all %d cycles have vertex sets inside ONE O_h-orbit and f acts on each as the O_h element R_q (trivial:"
            " the cycle is a <R_q>-orbit); distinct polygon classes with e >= 3: %d" % (n_single, len(polys)))
        for key, (C, info) in sorted(polys.items(), key=lambda kv: (kv[1][1]["minnorm"], kv[0])):
            obs = objects_for_cycle(C)
            for ob in obs:
                exact_objects.setdefault(tuple(ob["faces"]), dict(q=q, C=C, e=info["e"], type=info["types"][0], name=name_object(ob, info["e"]),
                                                                 **{k: v for k, v in ob.items() if k not in ("faces", "components")}))
            row = dict(q=q, C=C, e=info["e"], type=info["types"][0], SV=info["SV_label"], n_objects=len(obs),
                       objects=[(ob["cls"], ob["G"], ob["nV"], ob["nE"], ob["nF"], ob["stab"], name_object(ob, info["e"])) for ob in obs])
            exact_rows.append(row)
            if max(info["types"][0]) <= 2:
                log("  cycle %s  e=%d  orbit type %s  Stab(V)=%s  -> %s" % (C, info["e"], info["types"][0], info["SV_label"],
                    "; ".join("%s [G=%s, V/E/F=%d/%d/%d, Sym=%s]%s" % (ob["cls"], ob["G"], ob["nV"], ob["nE"], ob["nF"], ob["stab"],
                              (" = " + name_object(ob, info["e"])) if name_object(ob, info["e"]) else "") for ob in obs)))
    poly_exact = [(k, v) for k, v in exact_objects.items() if v["cls"].startswith("polyhedron")]
    log("\n  exact-symmetry objects that are POLYHEDRA (edge-2, connected, unicursal, nondegenerate) or polyhedron compounds:")
    for k, v in sorted(poly_exact, key=lambda kv: (kv[1]["nV"], kv[1]["nF"], kv[1]["cls"], kv[1]["type"])):
        log("   %-30s %-24s V/E/F=%2d/%2d/%2d  %s  G=%-4s Sym=%-4s  face type=%s  (q=%s, start %s)" % (v["name"], v["cls"], v["nV"], v["nE"], v["nF"],
            v["schlafli"], v["G"], v["stab"], v["type"], v["q"], v["C"][0]))
    log("  name tally (exact): %s" % dict(Counter(v["name"] for k, v in poly_exact)))
    log("  scaling: the same objects recur for every scale k (vertex types (k,k,k), (0,0,k)); the square through (c,1,1) with c != 1"
        " gives only polygon compounds (6 squares, no shared edges) -- only c = 1 closes up into the cube.")
    RES["exact"] = dict(rows=[dict(r, C=[list(v) for v in r["C"]]) for r in exact_rows],
                        polyhedra=[dict(v, C=[list(x) for x in v["C"]], q=list(v["q"])) for k, v in poly_exact])

    # =====================================================================================
    # (b) the search, origin-centred
    # =====================================================================================
    log("\n" + "=" * 100 + "\n(b) SEARCH: primitive Lipschitz quaternions of odd norm 3..50 up to sign and O-conjugation")
    Nmax = 20 if QUICK else 50; R = 8 if QUICK else 12; CAP = 48
    QS = quaternion_classes(Nmax)
    log("classes: %d   (N: count) %s" % (len(QS), dict(sorted(Counter(qnorm(q) for q in QS).items()))))
    log("list (a, b, c, d) = a + bi + cj + dk:")
    for N in sorted(set(qnorm(q) for q in QS)):
        log("  N=%2d: %s" % (N, " ".join("%s" % (q,) for q in QS if qnorm(q) == N)))
    # axis-translation equivariance f(v + k n) = f(v) + k n (n primitive axis) -- verified on random points
    import random; random.seed(1); bad = 0; tests = 0
    for q in QS:
        f = make_step(q); fc = make_step_centre(q); n = primitive((q[1], q[2], q[3]))
        for _ in range(100):
            v = tuple(random.randint(-40, 40) for _ in range(3)); k = random.randint(-6, 6); tests += 1
            if sub3(f(add3(v, tuple(k*t for t in n))), tuple(k*t for t in n)) != f(v): bad += 1
            u = tuple(2*random.randint(-40, 40) + 1 for _ in range(3))
            if sub3(fc(add3(u, tuple(2*k*t for t in n))), tuple(2*k*t for t in n)) != fc(u): bad += 1
    log("axis-translation equivariance f_q(v + k n) = f_q(v) + k n (n = primitive axis vector), both maps: %d failures in %d x 2 random tests"
        % (bad, tests))
    RES["axis_translation_equivariance"] = dict(tests=2 * tests, failures=bad)
    S0 = run_search(QS, "origin", R, CAP)
    RES["search"] = search_json(S0, "origin", R, CAP, QS)
    RES["search"]["classes"] = [list(q) for q in QS]

    # =====================================================================================
    # (b') the search, cube-centre-centred
    # =====================================================================================
    log("\n" + "=" * 100 + "\n(b') SEARCH about the cube centre c = (1/2,1/2,1/2): f^c_q(v) = round(c + R_q (v - c)), doubled coords u = 2v - 1")
    Rc = 7 if QUICK else 11
    S1 = run_search(QS, "centre", Rc, CAP)
    RES["search_centre"] = search_json(S1, "centre", Rc, CAP, QS)

    # =====================================================================================
    # (c) the hex plane
    # =====================================================================================
    log("\n" + "=" * 100 + "\n(c) THE HEX PLANE x+y+z = 0 (A2 = Z[w] via phi(a + b w) = (a, b-a, -b)) and q = a + b(i+j+k)")
    for z in [(1, 0), (0, 1), (-1, -1), (3, 1), (2, 5)]:
        assert sum(phi(z)) == 0 and sum(t*t for t in phi(z)) == 2 * hexmod.norm(z)
    g120 = [i for i in range(48) if all(gapply(OH[i], v) == make_step((1, 1, 1, 1))(v) for v in [(1, 0, 0), (0, 1, 0), (0, 0, 1)])][0]
    assert all(phi(hexmod.mul(hexmod.W, z)) == gapply(OH[g120], phi(z)) for z in [(1, 0), (0, 1), (3, -2), (5, 7)])
    # the six units act on the plane as elements of D_3d (lattice symmetries)
    unit_g = {}
    for u in HEX_UNITS:
        cands = [i for i in range(48) if all(phi(hexmod.mul(u, z)) == gapply(OH[i], phi(z)) for z in [(1, 0), (0, 1), (2, 5)])]
        unit_g[u] = cands
    log("phi is an isometry up to sqrt2 (|phi(z)|^2 = 2 N(z)) and intertwines w with R_{1+i+j+k}: checked;"
        " every unit acts on the plane as an O_h element: %s" % {hexmod.UNIT_NAME[u]: ["det%+d ord%d" % (DET[i], ORDER[i]) for i in c] for u, c in unit_g.items()})
    hex_rows = []; hex_cycle_sets = {}
    hex_params = [(2, 1), (1, 2), (4, 1), (2, 3), (5, 2), (4, 3)]      # N = 7, 13, 19, 31, 37, 43
    if QUICK: hex_params = hex_params[:2]
    area_cube_section = (3 * math.sqrt(3) / 2) * (math.sqrt(2) / 2) ** 2
    area_voronoi = (3 * math.sqrt(3) / 2) * (math.sqrt(2) / math.sqrt(3)) ** 2
    log("A2 Voronoi cell: regular hexagon, circumradius sqrt(2/3) = %.4f, area %.4f; cube central section: regular hexagon,"
        " circumradius sqrt2/2 = %.4f, area %.4f; ratio %.4f -> in-plane fraction of cubic rounding -> 3/4 only if the N fractional-part classes equidistribute (large N)"
        % (math.sqrt(2/3), area_voronoi, math.sqrt(2)/2, area_cube_section, area_cube_section / area_voronoi))
    for (a, b) in hex_params:
        q = (a, b, b, b); N = qnorm(q); hstep, pi_, p, Nh = hex_resonance_map(a, b)
        assert Nh == N
        M = rot_matrix_int(q); step3 = make_step(q)
        pi2 = hexmod.mul(pi_, pi_); ok = 0; Rz = 30
        for x in range(-Rz, Rz + 1):
            for y in range(-Rz, Rz + 1):
                v = phi((x, y)); Mv = tuple(sum(M[i][k] * v[k] for k in range(3)) for i in range(3))
                assert Mv == phi(hexmod.mul(pi2, (x, y))), (q, (x, y)); ok += 1
        Rw = 60; n_tot = n_inplane = n_match = n_tie = n_mismatch_nontie = 0
        for x in range(-Rw, Rw + 1):
            for y in range(-Rw, Rw + 1):
                z = (x, y); v = phi(z); Mv = tuple(sum(M[i][k] * v[k] for k in range(3)) for i in range(3))
                a2, tie = a2_round(Mv, N); hz = phi(hstep(z)); n_tot += 1
                if a2 == hz: n_match += 1
                elif tie: n_tie += 1
                else: n_mismatch_nontie += 1
                cub = step3(v)
                if sum(cub) == 0:
                    n_inplane += 1; assert cub == hz or tie, (q, z, cub, hz)
        # exact: f_q(v + t) = f_q(v) + R_q t and hex(z + pibar w) = hex(z) + pi w, with R_q phi(pibar w) = phi(pi w) in A2,
        # so both maps are periodic mod phi(pibar Z[w]) (index N in A2); the integers 0..N-1 represent Z[w]/pibar.
        ex_in = 0; ex_eq = 0
        for z0 in range(N):
            z = (z0, 0); v = phi(z); cub = step3(v); hz = phi(hstep(z))
            if sum(cub) == 0: ex_in += 1; ex_eq += (cub == hz)
        for tw in [(3, -2), (1, 0), (0, 1), (-4, 5)]:
            for zz in [(5, 7), (0, 0), (-3, 2)]:
                tshift = hexmod.mul(p, tw)
                assert step3(add3(phi(zz), phi(tshift))) == add3(step3(phi(zz)), phi(hexmod.mul(pi_, tw))), "periodicity 3D"
                assert hstep(hexmod.add(zz, tshift)) == hexmod.add(hstep(zz), hexmod.mul(pi_, tw)), "periodicity hex"
        exact_line = ("  EXACT (both maps periodic mod phi(pibar Z[w]); N = %d coset representatives): cubic f_q keeps %d / %d cosets in the plane = %.4f,"
                      " and equals the hex map on all of them: %s" % (N, ex_in, N, ex_in / N, ex_eq == ex_in))
        cycles, und = hex_sweep(hstep, R=60)
        ncls = len({hex_unit_class(list(c)) for c, _ in cycles})
        tally = Counter(); single = 0; single_list = []; objs = {}; surv = 0; surv_single = 0; acts = Counter()
        for c, bas in cycles:
            c = list(c); C3 = [phi(z) for z in c]; e = len(c); eq, h = hex_quotient(c); ho = HEX_UNIT_ORD[h]
            types = {orbit_type(v) for v in C3}
            tally[(eq, ho)] += 1
            survives = all(step3(C3[i]) == C3[(i + 1) % e] for i in range(e))
            surv += survives
            act = action_type(C3)[0] if e >= 3 else "trivial"; acts[act] += 1
            if len(types) == 1:
                single += 1; surv_single += survives
                single_list.append(dict(e=e, eq=eq, h_ord=ho, type=sorted(types)[0], C=C3, basin=bas, survives=survives, action=act))
                if e >= 3:
                    for ob in objects_for_cycle(C3):
                        objs.setdefault(tuple(ob["faces"]), dict({k: v for k, v in ob.items() if k not in ("faces", "components")}, e=e, eq=eq, h_ord=ho, polygon=C3,
                                                                 faces=ob["faces"], name=name_object(ob, e)))
            hex_cycle_sets.setdefault(N, []).append((C3, e, eq, ho, len(types), bas, survives))
        nonsingle_eq1 = sum(1 for c, bas in cycles if hex_quotient(list(c))[0] == 1 and len({orbit_type(phi(z)) for z in c}) != 1)
        log("\nq = %s  N = %d  pi = %s (N %d)  p = pibar = %s  angle %.2f deg  theta6 = %.4f" % (q, N, hexmod.fmt(pi_), hexmod.norm(pi_), hexmod.fmt(p),
            angle_deg(q), (6 * angle_deg(q) / 360) % 1))
        log("  N R_q phi(z) == phi(pi^2 z) for all |x|,|y| <= %d: %d checks OK  (R_q|plane = multiplication by pi/pibar)" % (Rz, ok))
        log("  A2-rounded map == hex resonance map (p = pibar, mu = pi): %d / %d agree, %d A2-ties, %d non-tie mismatches" % (n_match, n_tot, n_tie, n_mismatch_nontie))
        log("  cubic rounding f_q stays in the plane for %d / %d = %.4f of plane points (box |x|,|y| <= 60); where it stays it equals the hex map" % (n_inplane, n_tot, n_inplane / n_tot))
        log(exact_line)
        log("  hex sweep R=60 (pure digitised rotation, no division branch): %d cycles, %d classes mod units, undecided %.3f"
            "   [full rule with division, eisenstein_rules README: %s classes]" % (len(cycles), ncls, und,
            {7: 30, 13: 45, 19: 56, 31: 86, 37: 87, 43: 263}.get(N, "n/a")))
        log("  (e_q, ord h) tally: %s;  action of the map on cycles with e>=3: %s" % (dict(sorted(tally.items())), dict(acts)))
        log("  cycles whose vertex set is in ONE D_6 (= D_3d|plane = O_h-orbit cap plane) orbit: %d of %d  -> (e, e_q, ord h): %s;"
            " e_q = 1 cycles that are NOT single-orbit: %d" % (single, len(cycles), dict(Counter((s["e"], s["eq"], s["h_ord"]) for s in single_list)), nonsingle_eq1))
        log("  hex cycles that are also cycles of the CUBIC 3D map f_q: %d of %d (single-orbit ones: %d of %d)" % (surv, len(cycles), surv_single, single))
        for ob in objs.values():
            log("    object from hex cycle e=%d (eq=%d, ord h=%d): %-28s G=%-4s V/E/F=%d/%d/%d mult=%s Sym=%s %s" % (ob["e"], ob["eq"], ob["h_ord"], ob["cls"], ob["G"], ob["nV"], ob["nE"], ob["nF"], ob["mult"], ob["stab"], ob["name"]))
        hex_rows.append(dict(q=list(q), N=N, pi=list(pi_), p=list(p), angle=angle_deg(q), theta6=(6 * angle_deg(q) / 360) % 1,
                             identity_checks=ok, a2_vs_hex=dict(agree=n_match, total=n_tot, ties=n_tie, mismatches=n_mismatch_nontie),
                             cubic_inplane=dict(n=n_inplane, total=n_tot, frac=n_inplane / n_tot, exact_cosets_in=ex_in, exact_frac=ex_in / N), ncyc=len(cycles), ncls=ncls, undecided=und,
                             tally={"%d,%d" % k: v for k, v in sorted(tally.items())}, single_orbit=single, eq1_not_single=nonsingle_eq1,
                             survive_cubic=surv, survive_cubic_single=surv_single, actions=dict(acts),
                             single_orbit_breakdown={"%d,%d,%d" % k: v for k, v in Counter((s["e"], s["eq"], s["h_ord"]) for s in single_list).items()},
                             objects=[dict({k: v for k, v in ob.items() if k not in ("polygon", "faces", "components")}, polygon=[list(v) for v in ob["polygon"]]) for ob in objs.values()]))
    RES["hex"] = hex_rows

    # =====================================================================================
    # (d) coverage of the lattice noble polyhedra
    # =====================================================================================
    log("\n" + "=" * 100 + "\n(d) COVERAGE: is a face of each lattice noble polyhedron a cycle of some f_q (origin) or f^c_q (centre)?")
    log("    (cycle classes are stored up to O_h for e <= 8 over all %d quaternion classes; a face found means: for some O-conjugate"
        " q' of a listed q, the face polygon, in some orientation, IS a cycle of f_q')" % len(QS))
    cov = []
    def face_hit(F, store): return sorted(store.get(oh_class_poly(F), set()), key=lambda q: (qnorm(q), q))
    Kmax = 6 if QUICK else 12
    for k in range(1, Kmax + 1):
        items = [("cube k=%d" % k, ((k, k, k), (k, -k, k), (-k, -k, k), (-k, k, k)), "origin"),
                 ("octahedron k=%d" % k, ((k, 0, 0), (0, k, 0), (0, 0, k)), "origin"),
                 ("tetrahedron k=%d" % k, ((k, k, k), (k, -k, -k), (-k, k, -k)), "origin")]
        if k % 2 == 1:
            items += [("cube(centred) u-scale %d" % k, ((k, k, k), (k, -k, k), (-k, -k, k), (-k, k, k)), "centre"),
                      ("tetrahedron(centred) u-scale %d" % k, ((k, k, k), (k, -k, -k), (-k, k, -k)), "centre")]
        for nm, F, mode in items:
            hits = face_hit(F, S0["small_classes"] if mode == "origin" else S1["small_classes"])
            cov.append(dict(name=nm, face=[list(v) for v in F], mode=mode, n_q=len(hits), q=[list(x) for x in hits[:12]]))
    # every disphenoid G(F) with G one of the four D_2 subgroups of O_h (two conjugacy classes: the normal D_2 of
    # coordinate half-turns, and D_2' = one coordinate axis + two face diagonals), vertex v0 in the box
    D2s = [S for S in SUBGROUPS if glabel(S) in ("D_2", "S_4")]
    normal_D2 = [S for S in D2s if all(np.count_nonzero(gmatrix(i) - np.diag(np.diag(gmatrix(i)))) == 0 for i in S)]
    dis = []; seen_dis = set()
    for mode, store, rng in (("origin", S0["small_classes"], range(-Kmax, Kmax + 1)), ("centre", S1["small_classes"], range(-2*Kmax - 1, 2*Kmax + 2, 2))):
        for G in D2s:
            dtype = ("D_2 (coordinate axes)" if G in normal_D2 else "D_2' (axis + 2 face diagonals)") if glabel(G) == "D_2" else "S_4 (rotoreflection)"
            gl = sorted(G)
            for v0 in itertools.product(rng, repeat=3):
                orb = sorted({gapply(OH[i], v0) for i in gl})
                if len(orb) != 4: continue
                if rank_and_normal(orb)[0] != 3: continue
                key = (mode, min(tuple(sorted(gapply(g, v) for v in orb)) for g in OH))
                if key in seen_dis: continue
                seen_dis.add(key)
                obj = classify_faces([canon_poly(list(t)) for t in itertools.combinations(orb, 3)])
                d2 = sorted({sum((a - b) ** 2 for a, b in zip(x, y)) for x, y in itertools.combinations(orb, 2)})
                if len(d2) > 3: continue
                kind = {1: "regular", 2: "tetragonal", 3: "rhombic"}[len(d2)]
                hits = sorted(set().union(*[set(store.get(oh_class_poly(list(t)), set())) for t in itertools.combinations(orb, 3)]), key=lambda q: (qnorm(q), q))
                dis.append(dict(vertices=[list(v) for v in orb], D2=dtype, kind=kind, mode=mode, polyhedron=obj["cls"], n_q=len(hits),
                                q=[list(x) for x in hits[:12]]))
    for r in cov:
        if r["n_q"] or "k=1" in r["name"] or "scale 1" in r["name"]:
            log("  %-34s %-6s face %s : a cycle of %d listed classes %s" % (r["name"], r["mode"], r["face"], r["n_q"], r["q"][:6]))
    log("  regular faces realised as cycles (any scale <= %d): %s" % (Kmax, sorted({r["name"].split(" ")[0] + "/" + r["mode"] for r in cov if r["n_q"]})))
    dr = [d for d in dis if d["n_q"]]
    log("  tetrahedra G(v0) for the 4 D_2 and 3 S_4 subgroups G of O_h (every lattice-noble tetrahedron is one of these), v0 in the box (|v|_inf <= %d; centre mode: u odd, |u|_inf <= %d), up to O_h:"
        " %d origin + %d centre; classification of the 4-face objects: %s" % (Kmax, 2*Kmax + 1, sum(1 for d in dis if d["mode"] == "origin"),
        sum(1 for d in dis if d["mode"] == "centre"), dict(Counter(d["polyhedron"] for d in dis))))
    log("  tested by (mode, D_2 type, kind): %s" % dict(sorted(Counter((d["mode"], d["D2"], d["kind"]) for d in dis).items())))
    log("  a face is a cycle of some listed f_q / f^c_q for %d of them, by (mode, D_2 type, kind): %s" % (len(dr),
        dict(sorted(Counter((d["mode"], d["D2"], d["kind"]) for d in dr).items()))))
    for d in sorted(dr, key=lambda d: (d["mode"], max(abs(t) for v in d["vertices"] for t in v)))[:40]:
        log("    %-6s %-30s %-10s vertices %s  <- q %s" % (d["mode"], d["D2"], d["kind"], d["vertices"], d["q"][:4]))
    RES["coverage"] = dict(regular=cov, tetrahedra_tested={" | ".join(k): v for k, v in sorted(Counter((d["mode"], d["D2"], d["kind"]) for d in dis).items())},
                           tetrahedra_found=dr, n_tested=len(dis))

    # =====================================================================================
    # (e) PC(6,3,1)
    # =====================================================================================
    log("\n" + "=" * 100 + "\n(e) THE STEPHANOID PC(6,3,1) OF ITEM 1 (hexagons perm(1,-1,0) in x+y+z=0, perm(2,1,0) = +(1,1,1) in x+y+z=3)")
    top, bot, pfaces = pc631(); Vpc = top + bot
    pc_obj = classify_faces([canon_poly(F) for F in pfaces])
    log("  structure: %s V/E/F = %d/%d/%d chi=%d planar=%s mult=%s faces/vertex=%s" % (pc_obj["cls"], pc_obj["nV"], pc_obj["nE"], pc_obj["nF"], pc_obj["chi"],
        pc_obj["planar"], pc_obj["mult"], pc_obj["faces_per_vertex"]))
    nb = sum(1 for F in pfaces if crossings2d(project2d(list(F), face_normal(F))) == 1)
    log("  faces that are crossed quadrilaterals (exactly one self-crossing): %d of %d; example face %s" % (nb, len(pfaces), pfaces[0]))
    # full symmetry group of the realisation (about the centroid c = (1/2,1/2,1/2))
    G = isometry_group(Vpc, pfaces, (0.5, 0.5, 0.5))
    nprop = sum(1 for M in G if np.linalg.det(M) > 0)
    orders = Counter()
    for M in G:
        P = np.eye(3); o = 0
        for o in range(1, 25):
            P = P @ M
            if np.allclose(P, np.eye(3)): break
        orders[o] += 1
    lattice_like = sum(1 for M in G if np.allclose(M, np.round(M)))
    has_inv = any(np.allclose(M, -np.eye(3)) for M in G)
    log("  full symmetry group of the realisation (about c): order %d, proper %d, element orders %s, contains -I: %s -> D_6h;"
        " of these, %d are integral matrices (signed permutations = lattice symmetries of Z^3 about c)" % (len(G), nprop, dict(sorted(orders.items())), has_inv, lattice_like))
    # lattice subgroup in doubled coords; transitivity
    U = lambda v: (2*v[0] - 1, 2*v[1] - 1, 2*v[2] - 1)
    UV = frozenset(U(v) for v in Vpc); Ufaces = [tuple(U(v) for v in F) for F in pfaces]
    Hc = frozenset(i for i in range(48) if frozenset(gapply(OH[i], u) for u in UV) == UV and
                   {canon_poly([gapply(OH[i], u) for u in F]) for F in Ufaces} == {canon_poly(F) for F in Ufaces})
    vorb = {gapply(OH[i], U(top[0])) for i in Hc}
    forb = {canon_poly([gapply(OH[i], u) for u in Ufaces[0]]) for i in Hc}
    log("  lattice part: stabiliser in O_h (about c) = %s of order %d; its orbit of a1 has %d of 12 vertices, its orbit of F_1 has %d of 12 faces"
        " -> PC(6,3,1) is G(F) with G = this lattice group (Hill Def. 3.1): %s" % (glabel(Hc), len(Hc), len(vorb), len(forb), len(vorb) == 12 and len(forb) == 12))
    # adding the digitised rotation f_{2+i+j+k} restricted to V (a permutation of V) to the lattice group
    f7_ = make_step((2, 1, 1, 1)); Vidx = {v: i for i, v in enumerate(Vpc)}
    def lattice_perm(i):
        return tuple(Vidx[tuple((t + 1) // 2 for t in gapply(OH[i], U(v)))] for v in Vpc)
    gens = [lattice_perm(i) for i in Hc] + [tuple(Vidx[f7_(v)] for v in Vpc)]
    grp = {tuple(range(12))}; frontier = list(grp)
    while frontier:
        new_ = []
        for a in frontier:
            for g in gens:
                c_ = tuple(g[a[k]] for k in range(12))
                if c_ not in grp: grp.add(c_); new_.append(c_)
        frontier = new_
    F1 = [Vidx[v] for v in pfaces[0]]
    face_keys = {canon_poly([Vidx[v] for v in F]) for F in pfaces}
    forb2 = {canon_poly([perm[k] for k in F1]) for perm in grp}
    log("  the permutation group of V generated by the 12 lattice maps and f_{2+i+j+k}|V has order %d; its orbit of F_1 = %d faces"
        " (= all faces of PC(6,3,1): %s) -> PC(6,3,1) = G(F_1) with G = <D_3d lattice symmetries, f_q|V> (order 24 = |D_6h|)" % (len(grp), len(forb2), forb2 == face_keys))
    # the sublattice L
    L_ok = all((v[0] + v[1] + v[2]) % 3 == 0 for v in Vpc)
    R60 = [[Fraction(2, 3), Fraction(-1, 3), Fraction(2, 3)], [Fraction(2, 3), Fraction(2, 3), Fraction(-1, 3)], [Fraction(-1, 3), Fraction(2, 3), Fraction(2, 3)]]
    def R60v(v): return tuple(sum(R60[i][k] * v[k] for k in range(3)) for i in range(3))
    R60_is_Rq = np.allclose(np.array(R60, float), np.array(rot_matrix_int((3, 1, 1, 1)), float) / 12)
    Lbasis = [(1, -1, 0), (0, 1, -1), (1, 1, 1)]
    L_pres = all(all(x.denominator == 1 for x in R60v(b)) and sum(R60v(b)) % 3 == 0 for b in Lbasis)
    log("  all 12 vertices lie in L = {x+y+z = 0 mod 3} = A2 (+) Z(1,1,1) (orthogonal sum; the simple hexagonal lattice, index 3 in Z^3): %s;"
        " R60 (60 deg about (1,1,1)) = R_{3+i+j+k} (N = 12): %s; R60 maps a basis of L into L: %s  -> D_6h is a point group of L,"
        " only its D_3d part is a symmetry of Z^3" % (L_ok, R60_is_Rq, L_pres))
    # the digitised rotations acting on V
    f7 = make_step((2, 1, 1, 1))
    act_top = action_type(top)[0]; act_bot = action_type(bot)[0]
    top_cyc = all(f7(top[j]) == top[(j + 1) % 6] for j in range(6)); bot_cyc = all(f7(bot[j]) == bot[(j + 1) % 6] for j in range(6))
    on_V_R60 = all(f7(v) == R60v(v) for v in Vpc)
    log("  f_{2+i+j+k} (N=7, 81.79 deg): top hexagon a1->a2->...->a6 is a 6-cycle: %s (action on it: %s); bottom hexagon b1->...->b6 is a 6-cycle: %s"
        " (action: %s); f restricted to the 12 vertices EQUALS the exact rotation R60 (not a symmetry of Z^3): %s"
        % (top_cyc, act_top, bot_cyc, act_bot, on_V_R60))
    log("  so V(PC(6,3,1)) = C u (C + (1,1,1)) with C a 6-cycle of f_q and (1,1,1) the axis vector (f_q commutes with the translation);"
        " the faces F_j = (a_j, b_{j+1}, a_{j+3}, b_{j+2}) = (C_j, T C_{j+1}, C_{j+3}, T C_{j+2}) are NOT orbits of f_q (they alternate layers)")
    # which listed quaternions (any O-conjugate) have the top/bottom hexagon, or both, as cycles
    which_top = []; which_bot = []; which_both = []
    topset = frozenset(top); botset = frozenset(bot)
    def is_one_cycle(step, S):
        S = list(S); v = S[0]; seen = [v]
        for _ in range(len(S)):
            v = step(v)
            if v not in S: return False
            if v == S[0]: break
            seen.append(v)
        return len(seen) == len(S) and v == S[0]
    for q in QS:
        for qq in conjugates(q):
            if qq[1:] == (0, 0, 0): continue
            st = make_step(qq); t = is_one_cycle(st, topset); bb = is_one_cycle(st, botset)
            if t: which_top.append(qq)
            if bb: which_bot.append(qq)
            if t and bb: which_both.append(qq)
    log("  among all O-conjugates of the %d listed q: top hexagon is a single 6-cycle for %d (%s), bottom for %d (%s), both for %d (%s)"
        % (len(QS), len(which_top), which_top[:8], len(which_bot), which_bot[:8], len(which_both), which_both[:8]))
    # are the faces cycles of anything (up to O_h and integer translation)?
    face_aff = {affine_class_poly(list(F)) for F in pfaces}
    in0 = {k: sorted(S0["affine4"].get(k, set())) for k in face_aff}
    UF_aff = {affine_class_poly(list(F)) for F in Ufaces}
    in1 = {k: sorted(S1["affine4"].get(k, set())) for k in UF_aff}
    n_face_cls = len(face_aff)
    found0 = sum(1 for v in in0.values() if v); found1 = sum(1 for v in in1.values() if v)
    log("  PC(6,3,1) faces: %d congruence class(es) up to O_h + translations; found among the 4-cycles of f_q (origin, %d distinct affine classes"
        " of 4-cycles): %d; among the 4-cycles of f^c_q (centre, %d classes): %d" % (n_face_cls, len(S0["affine4"]), found0, len(S1["affine4"]), found1))
    log("  bowtie (crossed planar) 4-cycles exist at all: origin %d of %d planar 4-cycles, centre %d of %d" % (len(S0["bowties"]), S0["n_planar4"], len(S1["bowties"]), S1["n_planar4"]))
    if S0["bowties"]:
        bt = Counter(x["action"] for x in S0["bowties"]); log("    origin bowties by action: %s; first few: %s" % (dict(bt), [(x["q"], x["C"]) for x in S0["bowties"][:3]]))
    if S1["bowties"]:
        bt = Counter(x["action"] for x in S1["bowties"]); log("    centre bowties by action: %s; first few: %s" % (dict(bt), [(x["q"], x["C"]) for x in S1["bowties"][:3]]))
    # angular-step argument for the face about its circumcentre
    F0 = pfaces[0]; nrm = face_normal(F0)
    P = np.array(F0, float)
    A_, B_, C_ = P[0], P[1], P[2]; ab = B_ - A_; ac = C_ - A_; nx = np.cross(ab, ac)
    cc = A_ + (np.cross(nx, ab) * (ac @ ac) + np.cross(ac, nx) * (ab @ ab)) / (2 * (nx @ nx))   # circumcentre
    nn = np.array(nrm, float) / np.linalg.norm(nrm); aa = np.cross(nn, [1, 0, 0] if abs(nn[0]) < 0.9 else [0, 1, 0]); aa /= np.linalg.norm(aa); bb = np.cross(nn, aa)
    ang = [math.degrees(math.atan2((p - cc) @ bb, (p - cc) @ aa)) for p in P]
    steps = [((ang[(i + 1) % 4] - ang[i] + 180) % 360) - 180 for i in range(4)]
    rad = [float(np.linalg.norm(p - cc)) for p in P]
    log("  face F_1 %s: radii about the circumcentre %s of A,B,C: %s (concyclic); angular steps %s deg (sum %.1f = winding 0) -- a near-rotation"
        " has all steps ~ the same angle, so no digitised rotation about the face normal through the centroid can trace it"
        % (F0, [round(float(x), 4) for x in cc], [round(r, 4) for r in rad], [round(s, 1) for s in steps], sum(steps)))
    RES["pc631"] = dict(structure={k: v for k, v in pc_obj.items() if k not in ("faces", "components")}, crossed_faces=nb, sym_order=len(G), sym_proper=nprop,
                        sym_element_orders=dict(orders), sym_integral=lattice_like, lattice_group=glabel(Hc), lattice_group_order=len(Hc),
                        lattice_vertex_orbit=len(vorb), lattice_face_orbit=len(forb), group_with_f_order=len(grp), group_with_f_face_orbit=len(forb2), on_sublattice_L=L_ok, R60_preserves_L=L_pres,
                        f7_top_cycle=top_cyc, f7_bot_cycle=bot_cyc, f7_action_top=act_top, f7_action_bot=act_bot, f7_on_V_equals_R60=on_V_R60,
                        q_top=[list(x) for x in which_top], q_bot=[list(x) for x in which_bot], q_both=[list(x) for x in which_both],
                        faces_as_cycles_origin=found0, faces_as_cycles_centre=found1, face_angular_steps=steps)

    # =====================================================================================
    # figures
    # =====================================================================================
    panels = []
    def add_panel(faces, title, hl=None, centre=None):
        panels.append((faces, title, hl, centre))
    def qs(q): return "%d%+di%+dj%+dk" % q
    # row 1: exact lattice rotations (trivial instances)
    for want in ("regular tetrahedron", "octahedron", "cube", "stella octangula (2 regular tetrahedra)"):
        cands = [(k, v) for k, v in poly_exact if v["name"] == want]
        if not cands: continue
        k, v = min(cands, key=lambda kv: max(kv[1]["type"]))
        add_panel([tuple(F) for F in k], "(a) %s\nexact rotation q=%s, G=%s" % (want.split(" (")[0], qs(v["q"]), v["G"]), hl=[(v["C"], "r")])
    # rows 2-3: search objects (pick the smallest example of each named kind; prefer a near-regular disphenoid)
    def pick(S, pred, key):
        c = [ob for ob in S["polyhedra"] if pred(ob)]
        return min(c, key=key) if c else None
    small = lambda o: max(abs(t) for v in o["polygon"] for t in v)
    choices = [
        (S0, lambda o: o["name"] == "octahedron", small, "(b) octahedron, digitised q"),
        (S0, lambda o: o["name"] == "tetragonal disphenoid", lambda o: -small(o), "(b) tetragonal disphenoid"),
        (S0, lambda o: o["name"].startswith("tetragonal disphenoid (lattice part"), small, "(b) tetragonal disphenoid, lattice S_4"),
        (S0, lambda o: o["name"] == "compound of 6 tetragonal disphenoids", small, "(b) noble compound: 6 disphenoids"),
        (S1, lambda o: o["name"].startswith("regular tetrahedron (lattice part"), small, "(b') regular tetrahedron, lattice S_4"),
        (S0, lambda o: o["name"].startswith("skew {5,5}"), small, "(b) skew {5,5} on (0,+-1,+-2)\n= pseudo small stellated dodecahedron"),
        (S1, lambda o: o["name"].startswith("Petrial"), small, "(b') Petrial of the cube {6,3}_4 (skew)"),
    ]
    for S, pred, key, label in choices:
        ob = pick(S, pred, key)
        if ob is None: continue
        ex = min(ob["sources"], key=lambda s: (s[1], s[0]))
        add_panel([tuple(F) for F in ob["faces"]], "%s\nface = %d-cycle of q=%s (N=%d), %s; Sym%s %s" % (label, ob["e"], qs(ex[0]), ex[1], ob["action"],
                  "(lattice)" if "lattice" in label or ob["stab"] != "O_h" else "", ob["stab"]), hl=[(ob["polygon"], "r")])
    add_panel([tuple(F) for F in pfaces], "(e) PC(6,3,1): vertices = two 6-cycles of\nf for q=2+i+j+k (red, blue); bowtie faces are not cycles",
              hl=[(top, "r"), (bot, "b")], centre=(0.5, 0.5, 0.5))
    ncol = 4; nrow = max(1, math.ceil(len(panels) / ncol))
    fig = plt.figure(figsize=(4 * ncol, 4 * nrow))
    for i, (faces, title, hl, centre) in enumerate(panels):
        ax = fig.add_subplot(nrow, ncol, i + 1, projection="3d")
        draw_object(ax, faces, title, color="C%d" % (i % 10), highlight=hl, centre=centre)
    fig.suptitle("Hill's G(F) with F = a cycle (red) of the digitised rotation round(R_q v) on Z^3 [(b') = about the cube centre]", fontsize=11, y=0.995)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "lattice_3d_hits.png" if not QUICK else "lattice_3d_hits_quick.png"), dpi=105); plt.close(fig)
    log("\nwrote lattice_3d_hits.png with %d panels" % len(panels))

    # ---- hex planes figure
    fig = plt.figure(figsize=(17, 5.6))
    ax = fig.add_subplot(1, 4, 1)
    u_ = np.array([1, -1, 0]) / math.sqrt(2); w_ = np.array([1, 1, -2]) / math.sqrt(6)
    def to2d(v): v = np.array(v, float); return np.array([v @ u_, v @ w_])
    vor = [to2d(np.array(c) / 3.0) for c in [(1, 1, -2), (2, -1, -1), (1, -2, 1), (-1, -1, 2), (-2, 1, 1), (-1, 2, -1)]]
    sec = [to2d(np.array(c) / 2.0) for c in [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]]
    ax.add_patch(plt.Polygon(vor, closed=True, fill=True, facecolor="#dddddd", edgecolor="k", lw=1.2, label="A2 Voronoi cell (hex map)"))
    ax.add_patch(plt.Polygon(sec, closed=True, fill=True, facecolor="#88aaff", edgecolor="b", lw=1.2, label="cube section (cubic rounding stays in plane)"))
    for c in [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (0, 0, 0)]:
        ax.plot(*to2d(c), "ko", ms=3)
    ax.set_aspect("equal"); ax.set_xlim(-1.7, 1.7); ax.set_ylim(-1.7, 1.9); ax.legend(fontsize=6.5, loc="upper right")
    ax.text(-1.65, -1.65, "exact in-plane fraction (cosets):\n" + "\n".join("N=%d: %d/%d" % (r["N"], r["cubic_inplane"]["exact_cosets_in"], r["N"]) for r in hex_rows),
            fontsize=6.5, va="bottom")
    ax.set_title("plane x+y+z=0: cubic rounding stays in-plane only\ninside the cube section (area 3/4 of the A2 cell)", fontsize=8)
    shown = 0; picks = []
    for N in sorted(hex_cycle_sets):
        lst = hex_cycle_sets[N]
        a1 = [t for t in lst if t[1] == 6 and t[2] == 1 and t[4] == 1]
        a2 = [t for t in lst if t[1] >= 6 and t[4] == 1 and t[2] > 1]
        a3 = [t for t in lst if t[1] >= 7 and t[4] > 1]
        if not picks and a1: picks.append((N, sorted(a1, key=lambda t: sum(x*x for x in t[0][0]))[0]))
        if len(picks) == 1 and a2: picks.append((N, sorted(a2, key=lambda t: t[1])[0]))
        if len(picks) == 2 and a3 and N >= 13: picks.append((N, sorted(a3, key=lambda t: t[1])[0]))
        if len(picks) >= 3: break
    for N, (C3, e, eq, ho, ntypes, bas, survives) in picks:
        ax = fig.add_subplot(1, 4, 2 + shown, projection="3d")
        faces = sorted({canon_poly([gapply(OH[g], v) for v in C3]) for g in range(48)})
        draw_object(ax, faces, "N=%d hex cycle e=%d (e_q=%d, ord h=%d): vertices in %s\nO_h-orbit = %d polygons in %d planes (%s)\nalso a cycle of the cubic 3D map: %s"
                    % (N, e, eq, ho, "ONE D_6-orbit" if ntypes == 1 else "%d D_6-orbits" % ntypes, len(faces), len({face_normal(F) for F in faces}),
                       classify_faces(faces)["cls"], survives), color="C%d" % shown, highlight=[(C3, "r")], alpha=0.25)
        ax.view_init(elev=35.26, azim=45)          # look down (1,1,1): the cycle's own plane face-on
        shown += 1
    fig.suptitle("Hex-plane cycles of round(R_q v), q = a + b(i+j+k): A2 vs cubic rounding, and the O_h-orbits of hex cycle polygons (red: the cycle)", fontsize=9)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "lattice_3d_hexplanes.png" if not QUICK else "lattice_3d_hexplanes_quick.png"), dpi=105); plt.close(fig)
    log("wrote lattice_3d_hexplanes.png (%d hex panels: %s)" % (shown, [(N, t[1], t[2], t[3], t[4]) for N, t in picks]))

    RES["seconds"] = time.time() - t0
    def default(o):
        if isinstance(o, (frozenset, set, tuple)): return list(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, np.bool_): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        return str(o)
    with open(os.path.join(HERE, "lattice_3d.json" if not QUICK else "lattice_3d_quick.json"), "w", encoding="utf-8") as f:
        json.dump(RES, f, indent=1, default=default)
    log("wrote lattice_3d.json; total %.1f s" % RES["seconds"])

if __name__ == "__main__":
    main()
