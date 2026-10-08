"""Independent verifier for the 'lattice-3d' item-3 claim (a): exact lattice rotations and regular polyhedra.

Claim under test (from the lattice_3d.py build agent):
  (a) The regular lattice polyhedra are G(C) for cycles C of the exact lattice rotations (q = 1+i: 90 deg about x;
      q = 1+i+j+k: 120 deg about (1,1,1)).  Box R = 6: 559 cycles (13 fixed + 546 squares) and 741 cycles
      (13 fixed + 728 triangles).  Every cycle is a <R_q>-orbit inside one O_h-orbit.  Polyhedra G(C), G <= O_h, at
      every scale k <= 6: cube (G = T_h), octahedron (G = T_h), regular tetrahedron (G = D_2), stella octangula
      (G = D_2h, compound).  Squares through (c,1,1), c != 1: only polygon compounds.  Half-turns: only fixed points
      and 2-cycles.

This script re-derives everything WITHOUT importing lattice_3d.py:
  1. own quaternion -> rotation matrix, own half-up rounding, own cycle sweep on |x|,|y|,|z| <= 6;
  2. own O_h (48 signed permutation matrices) and own enumeration of ALL its subgroups (closure of pairs, then
     closure under adding one more generator until stable);
  3. for every cycle with e >= 3 and every subgroup G with V(C) in one G-orbit, G(C) = {g(C)} as a set of
     (undirected, cyclically-unordered) polygons, classified: polyhedron (each edge in exactly 2 faces, connected
     face-adjacency, every vertex figure one circuit, no two adjacent faces coplanar), polyhedron compound
     (components each polyhedra), polygon compound (every edge in one face), else mixed;
  4. scope test: a regular lattice cube / octahedron / tetrahedron NOT aligned with O_h (built from the orthogonal
     integer triple u=(1,2,2), v=(2,1,-2), w=(2,-2,1)); its symmetry group is not inside O_h, so it is not a G(C) with
     G <= O_h; we check whether its faces are cycles of a (non-exact) digitised rotation f_q instead.
Nothing here concerns 3x+1 convergence.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_lattice-3d_0.py
"""
from __future__ import annotations
import os, sys, json, itertools
from collections import Counter, defaultdict
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
LOGF = open(os.path.join(HERE, "verify_lattice-3d_0.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGF.write(s + "\n")

OUT = {}

# ---------------------------------------------------------------- quaternion rotations
def Mint(q):
    a, b, c, d = q
    return ((a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)),
            (2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)),
            (2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d))

def rnd_half_up(fr: Fraction) -> int:
    # floor(x + 1/2)
    return (fr + Fraction(1, 2)).__floor__()

def make_f(q):
    M = Mint(q); N = sum(x*x for x in q)
    def f(v):
        return tuple(rnd_half_up(Fraction(sum(M[r][s]*v[s] for s in range(3)), N)) for r in range(3))
    return f, M, N

def is_integral(M, N):
    return all(x % N == 0 for row in M for x in row)

def cycles_in_box(f, R):
    pts = list(itertools.product(range(-R, R+1), repeat=3))
    seen = set(); cyc = []
    for p in pts:
        if p in seen: continue
        orbit = [p]; x = f(p)
        while x != p:
            orbit.append(x); x = f(x)
            assert len(orbit) < 100
        for y in orbit: seen.add(y)
        cyc.append(orbit)
    return cyc

# ---------------------------------------------------------------- O_h and subgroups
OH = []
for perm in itertools.permutations(range(3)):
    for sg in itertools.product((1, -1), repeat=3):
        OH.append(tuple(tuple(sg[r] if perm[r] == c else 0 for c in range(3)) for r in range(3)))
assert len(OH) == 48
def mm(A, B): return tuple(tuple(sum(A[r][k]*B[k][c] for k in range(3)) for c in range(3)) for r in range(3))
def ap(A, v): return tuple(sum(A[r][k]*v[k] for k in range(3)) for r in range(3))
def det(A):
    return (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1]) - A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
            + A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))
IDX = {g: i for i, g in enumerate(OH)}
MUL = [[IDX[mm(OH[i], OH[j])] for j in range(48)] for i in range(48)]
def closure(gens):
    S = {IDX[((1,0,0),(0,1,0),(0,0,1))]} | set(gens)
    frontier = list(S)
    while frontier:
        new = []
        for a in frontier:
            for b in list(S):
                for c in (MUL[a][b], MUL[b][a]):
                    if c not in S: S.add(c); new.append(c)
        frontier = new
    return frozenset(S)
subs = set()
for i in range(48):
    for j in range(i, 48):
        subs.add(closure([i, j]))
changed = True
while changed:
    changed = False
    for H in list(subs):
        for g in range(48):
            if g not in H:
                K = closure(list(H) + [g])
                if K not in subs: subs.add(K); changed = True
SUBS = sorted(subs, key=len)
log(f"O_h subgroups enumerated independently: {len(SUBS)}  (literature: 98)")
OUT["n_subgroups"] = len(SUBS)

def has(H, M): return IDX[M] in H
NEG = ((-1,0,0),(0,-1,0),(0,0,-1))
def name_group(H):
    # just enough to identify the groups named in the claim
    n = len(H); mats = [OH[i] for i in H]
    alldiag = all(all(M[r][c] == 0 for r in range(3) for c in range(3) if r != c) for M in mats)
    cyc3 = ((0,0,1),(1,0,0),(0,1,0))
    if n == 48: return "O_h"
    if n == 24:
        if IDX[NEG] in H: return "T_h"   # the only order-24 subgroup of O_h containing -I
        return "O" if all(det(M) == 1 for M in mats) else "T_d"
    if n == 4 and alldiag and all(det(M) == 1 for M in mats): return "D_2(diag)"
    if n == 8 and alldiag: return "D_2h(diag)"
    if n == 12 and all(det(M) == 1 for M in mats) and has(H, cyc3): return "T"
    return f"order{n}"

# ---------------------------------------------------------------- G(C) classification
def poly_key(P):
    """undirected cyclic polygon key"""
    n = len(P); best = None
    for seq in (list(P), list(reversed(P))):
        for k in range(n):
            t = tuple(seq[k:] + seq[:k])
            if best is None or t < best: best = t
    return best

def sub(u, v): return tuple(a-b for a, b in zip(u, v))
def cross(u, v): return (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0])
def dot(u, v): return sum(a*b for a, b in zip(u, v))
def plane(P):
    n = None
    for i in range(1, len(P)):
        for j in range(i+1, len(P)):
            c = cross(sub(P[i], P[0]), sub(P[j], P[0]))
            if c != (0, 0, 0): n = c; break
        if n: break
    from math import gcd
    g = gcd(gcd(abs(n[0]), abs(n[1])), abs(n[2])); n = tuple(x//g for x in n)
    if n < tuple(-x for x in n): n = tuple(-x for x in n)
    return n, dot(n, P[0])

def classify(faces):
    faces = list(faces)
    ef = defaultdict(list)
    for fi, F in enumerate(faces):
        for i in range(len(F)):
            ef[frozenset((F[i], F[(i+1) % len(F)]))].append(fi)
    mult = Counter(len(v) for v in ef.values())
    V = set(v for F in faces for v in F)
    # components by edge adjacency
    adj = defaultdict(set)
    for fl in ef.values():
        for a in fl:
            for b in fl:
                if a != b: adj[a].add(b)
    comp = {}; ncomp = 0
    for s in range(len(faces)):
        if s in comp: continue
        st = [s]; comp[s] = ncomp
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in comp: comp[y] = ncomp; st.append(y)
        ncomp += 1
    nE = len(ef); nF = len(faces); nV = len(V)
    if set(mult) == {1}:
        return dict(cls="polygon compound", V=nV, E=nE, F=nF, comps=ncomp)
    if set(mult) != {2}:
        return dict(cls="mixed", V=nV, E=nE, F=nF, comps=ncomp, mult=dict(mult))
    # vertex figures: at each vertex, faces through v linked when they share an edge at v -> must be one circuit
    ok_vf = True
    for v in V:
        fv = [fi for fi, F in enumerate(faces) if v in F]
        g = defaultdict(set)
        for e, fl in ef.items():
            if v in e:
                a, b = fl; g[a].add(b); g[b].add(a)
        if any(len(g[x]) != 2 for x in fv): ok_vf = False; break
        st = [fv[0]]; seen = {fv[0]}
        while st:
            x = st.pop()
            for y in g[x]:
                if y not in seen: seen.add(y); st.append(y)
        if len(seen) != len(fv): ok_vf = False; break
    coplanar = any(plane(faces[a]) == plane(faces[b]) for e, (a, b) in ((e, fl) for e, fl in ef.items()))
    if not ok_vf or coplanar:
        return dict(cls="degenerate edge-2", V=nV, E=nE, F=nF, comps=ncomp)
    cls = "polyhedron" if ncomp == 1 else f"polyhedron compound({ncomp})"
    return dict(cls=cls, V=nV, E=nE, F=nF, comps=ncomp, chi=nV-nE+nF)

def objects(C):
    VC = set(C); res = []; seen = set()
    for H in SUBS:
        orb = set(ap(OH[g], C[0]) for g in H)
        if not VC <= orb: continue
        faces = {}
        for g in H:
            P = [ap(OH[g], v) for v in C]
            faces[poly_key(P)] = P
        key = frozenset(faces)
        if key in seen: continue
        seen.add(key)
        r = classify(list(faces.values())); r["G"] = name_group(H); r["|G|"] = len(H)
        res.append(r)
    return res

def otype(v): return tuple(sorted(abs(x) for x in v))

# ---------------------------------------------------------------- 1. exact rotations
R = 6
log("=" * 100)
log("1. exact lattice rotations, box |x|,|y|,|z| <= 6 (2197 points), half-up rounding (irrelevant: exact)")
for q, label in [((1,1,0,0), "1+i"), ((1,1,1,1), "1+i+j+k"), ((0,1,0,0), "i"), ((0,1,1,0), "i+j")]:
    f, M, N = make_f(q)
    integ = is_integral(M, N)
    Rm = tuple(tuple(x // N for x in row) for row in M) if integ else None
    cyc = cycles_in_box(f, R)
    per = Counter(len(c) for c in cyc)
    one_orbit = all(len(set(otype(v) for v in c)) == 1 for c in cyc)
    is_Roh = integ and Rm in IDX
    rorbit = all(all(ap(Rm, c[i]) == c[(i+1) % len(c)] for i in range(len(c))) for c in cyc) if integ else False
    log(f"q={label:8s} N={N} R_q integral={integ} in O_h={is_Roh} det={det(Rm) if integ else None}  cycles={len(cyc)} "
        f"periods={dict(sorted(per.items()))}  every cycle in one O_h orbit-type={one_orbit}  every cycle a <R_q>-orbit={rorbit}")
    OUT[f"exact_{label}"] = dict(N=N, cycles=len(cyc), periods=dict(sorted(per.items())), one_orbit=one_orbit, rorbit=rorbit)

# ---------------------------------------------------------------- 2. G(C) for all cycles e>=3
log("=" * 100)
log("2. G(C) over ALL subgroups G <= O_h with V(C) in one G-orbit, for every cycle (e >= 3) of 1+i and 1+i+j+k, box 6")
summary = {}
for q, label in [((1,1,0,0), "1+i"), ((1,1,1,1), "1+i+j+k")]:
    f, M, N = make_f(q)
    cyc = [c for c in cycles_in_box(f, R) if len(c) >= 3]
    # reduce to O_h classes of polygons
    classes = {}
    for c in cyc:
        k = min(poly_key([ap(g, v) for v in c]) for g in OH)
        classes.setdefault(k, c)
    log(f"q={label}: cycles e>=3: {len(cyc)}; O_h-classes of polygons: {len(classes)}")
    hits = []; cls_count = Counter()
    for k, c in classes.items():
        for r in objects(c):
            cls_count[r["cls"]] += 1
            if r["cls"].startswith("polyhedron"):
                hits.append((otype(c[0]), c, r))
    log(f"  object classes tally: {dict(cls_count)}")
    for t, c, r in sorted(hits, key=lambda h: (h[0][2], h[0], h[2]['cls'])):
        log(f"  HIT type={t} start={c[0]} e={len(c)} -> {r['cls']} G={r['G']}(|G|={r['|G|']}) V/E/F={r['V']}/{r['E']}/{r['F']} chi={r.get('chi')}")
    summary[label] = dict(n_cycles=len(cyc), n_classes=len(classes), tally=dict(cls_count),
                          hits=[dict(type=t, start=c[0], **r) for t, c, r in hits])
OUT["GC"] = summary

# ---------------------------------------------------------------- 3. squares through (c,1,1)
log("=" * 100)
log("3. squares of 1+i through (c,k,k), c != +-k: any polyhedron?")
f, M, N = make_f((1,1,0,0))
for k in (1, 2, 3):
    for c in range(-6, 7):
        if abs(c) == k: continue
        p = (c, k, k); C = [p]; x = f(p)
        while x != p: C.append(x); x = f(x)
        obs = objects(C)
        poly = [o for o in obs if o["cls"].startswith("polyhedron")]
        log(f"  start {p}: e={len(C)} objects={len(obs)} polyhedra/compounds={len(poly)} classes={sorted(Counter(o['cls'] for o in obs).items())}")

# ---------------------------------------------------------------- 4. scope: non-O_h-aligned regular lattice polyhedra
log("=" * 100)
log("4. scope: regular lattice polyhedra whose symmetry group is NOT inside O_h")
u, v, w = (1, 2, 2), (2, 1, -2), (2, -2, 1)
assert dot(u, v) == dot(u, w) == dot(v, w) == 0 and dot(u, u) == dot(v, v) == dot(w, w) == 9
cube = [tuple(a*u[i] + b*v[i] + c*w[i] for i in range(3)) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
octa = [u, v, w, tuple(-x for x in u), tuple(-x for x in v), tuple(-x for x in w)]
tet = [tuple(a*u[i] + b*v[i] + c*w[i] for i in range(3)) for a in (1, -1) for b in (1, -1) for c in (1, -1) if a*b*c == 1]
def stab(Vs):
    S = set(Vs); return [g for g in OH if set(ap(g, x) for x in Vs) == S]
for name, Vs in (("cube +-u+-v+-w", cube), ("octahedron +-u,+-v,+-w", octa), ("tetrahedron (abc=+1)", tet)):
    st = stab(Vs)
    # transitive on vertices?
    orb = set(ap(g, Vs[0]) for g in st)
    log(f"  {name}: vertices {sorted(Vs)}; |Stab_Oh(V)| = {len(st)}; Stab_Oh-orbit of a vertex has {len(orb)} of {len(Vs)} points"
        f" -> {'NOT' if len(orb) < len(Vs) else ''} a G(F) with G <= O_h acting vertex-transitively")
    OUT[f"scope_{name}"] = dict(stab_order=len(st), orbit=len(orb), nV=len(Vs))
# face of the rotated cube with normal u: u+v+w, u+w-v? order by 90deg rotation about u
face = [tuple(u[i] + s*v[i] + t*w[i] for i in range(3)) for s, t in ((1, 1), (-1, 1), (-1, -1), (1, -1))]
for q in ((3, 1, 2, 2), (3, -1, -2, -2)):
    f, M, N = make_f(q)
    imgs = [f(x) for x in face]
    integ = is_integral(M, N)
    # does f_q act exactly on the face?  does f_q differ from R_q elsewhere (non-exact)?
    exact_on_face = all(tuple(Fraction(sum(M[r][s]*x[s] for s in range(3)), N) for r in range(3)) == tuple(map(Fraction, f(x))) for x in face)
    C = [face[0]]; y = f(face[0])
    while y != face[0] and len(C) < 50: C.append(y); y = f(y)
    log(f"  q={q} N={N} (90 deg about u=(1,2,2)); R_q integral: {integ}; f_q cycle from {face[0]}: {C} (e={len(C)}); "
        f"equals the cube face: {set(C) == set(face)}; R_q exact on these 4 points: {exact_on_face}")
    OUT[f"rotcube_face_q{q}"] = dict(N=N, integral=integ, cycle=C, is_face=set(C) == set(face))
# 120 deg about u+v+w for the rotated octahedron face (u, v, w)
s3 = tuple(a + b + c for a, b, c in zip(u, v, w))
log(f"  octahedron face (u,v,w) has normal u+v+w = {s3}")
for q in ((3, 5, 1, 1), (3, -5, -1, -1)):
    f, M, N = make_f(q)
    C = [u]; y = f(u)
    while y != u and len(C) < 50: C.append(y); y = f(y)
    log(f"  q={q} N={N}: R_q integral {is_integral(M, N)}; f_q cycle from u: {C} (e={len(C)}); equals face {{u,v,w}}: {set(C) == {u, v, w}}")
    OUT[f"rotocta_face_q{q}"] = dict(N=N, cycle=C, is_face=set(C) == {u, v, w})

# odd-edge axis cube [0,1]^3: centred at (1/2,1/2,1/2), not at a lattice point
log("  axis-aligned cubes of ODD edge (e.g. [0,1]^3) are lattice cubes centred at half-integer points: not G(C) for rotations"
    " about the origin; they need the centre-(1/2,1/2,1/2) maps (lattice_3d.py part b'), not checked here")


# ---------------------------------------------------------------- 5. the specific groups named in the claim
log("=" * 100)
log("5. named groups: D_2 = diag det+1 (order 4) and D_2h = all diag (order 8) on the (k,k,k) triangle; T_h on cube/octahedron faces")
D2 = frozenset(IDX[((a,0,0),(0,b,0),(0,0,a*b))] for a in (1,-1) for b in (1,-1))
D2h = frozenset(IDX[((a,0,0),(0,b,0),(0,0,c))] for a in (1,-1) for b in (1,-1) for c in (1,-1))
Th = [H for H in SUBS if len(H) == 24 and IDX[NEG] in H][0]
def GC(H, C):
    faces = {}
    for g in H:
        P = [ap(OH[g], v) for v in C]; faces[poly_key(P)] = P
    return classify(list(faces.values()))
for k in range(1, 7):
    tri = [(-k,-k,k), (k,-k,-k), (-k,k,-k)]
    sq = [(-k,-k,-k), (-k,k,-k), (-k,k,k), (-k,-k,k)]
    oc = [(-k,0,0), (0,-k,0), (0,0,-k)]
    log(f"  k={k}: D_2(tri)={GC(D2, tri)}  D_2h(tri)={GC(D2h, tri)}  T_h(square)={GC(Th, sq)}  T_h(oct tri)={GC(Th, oc)}")

with open(os.path.join(HERE, "verify_lattice-3d_0.json"), "w") as fh:
    json.dump(OUT, fh, indent=1, default=str)
log("done")
LOGF.close()
