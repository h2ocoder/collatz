"""verify_lattice-3d_1.py -- skeptical, independent re-check of the item-3 claim (b, b') of lattice_3d.py.

Claim under test (build agent "lattice-3d"): over the 156 classes of primitive Lipschitz quaternions q of odd norm
N <= 50 (up to sign and O-conjugation), for the digitised rotations f_q(v) = round(R_q v) (origin) and
f^c_q(v) = round(c + R_q (v - c)), c = (1/2,1/2,1/2) (cube centre), the only planar nondegenerate polyhedra G(C)
(G a subgroup of O_h with V(C) in one G-orbit, faces = the G-orbit of the cycle polygon C) are the regular
tetrahedron, octahedron, cube and tetragonal disphenoids; no rhombic disphenoid; counts 18 (origin) and 8 (centre).

Everything below is re-implemented from scratch (nothing imported from lattice_3d.py):
  1. rotation matrices from the Hamilton product q v qbar (not the closed formula), class enumeration up to
     sign + conjugation by the 24 proper signed permutations;
  2. the lattice maps by divmod rounding, cycles found by VECTORISED index-array composition on a box (all cycles
     lying inside the box, period <= 48; a hit has all vertices in one O_h-orbit, so period <= 48 and all vertices
     share |v|_inf -- a hit with a vertex in the box lies wholly in the box);
  3. the 98 subgroups of O_h, G(C), and a polyhedron test written against Hill 2026 Defs. 2.1-2.3 (every edge in
     exactly two faces, connected, every vertex figure one circuit, faithful = no two faces with the same vertex set,
     planar faces, no two edge-sharing faces coplanar);
  4. exact Fraction checks of the specific faces quoted in the claim;
  5. a direct, sweep-free coverage test: every D_2- / S_4-orbit tetrahedron in the box, every face, both
     orientations, against ALL primitive q of odd norm <= 50 (all conjugates, not class representatives);
  6. an extension (box |v|_inf <= 20, odd N <= 99) to see whether 'no rhombic disphenoid' survives a larger range.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_lattice-3d_1.py
Outputs: verify_lattice-3d_1.log / .json in scripts/noble.  Nothing here concerns the Collatz conjecture.
"""
from __future__ import annotations
import os, sys, math, json, time, itertools
from fractions import Fraction
from collections import Counter, defaultdict
import numpy as np
import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
LOGF = open(os.path.join(HERE, "verify_lattice-3d_1.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGF.write(s + "\n"); LOGF.flush()

# ----------------------------------------------------------------------------------------------------------
# quaternions via the Hamilton product
# ----------------------------------------------------------------------------------------------------------
def hmul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
def qconj(q): return (q[0], -q[1], -q[2], -q[3])
def qnorm(q): return sum(t*t for t in q)
def NR(q):
    """integer matrix N*R_q, column j = vector part of q e_j qbar."""
    cols = []
    for e in ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)):
        r = hmul(hmul(q, e), qconj(q)); assert r[0] == 0; cols.append(r[1:])
    return np.array(cols, dtype=np.int64).T

# ----------------------------------------------------------------------------------------------------------
# O_h, subgroups
# ----------------------------------------------------------------------------------------------------------
OH = []
for p in itertools.permutations(range(3)):
    for s in itertools.product((1, -1), repeat=3):
        M = np.zeros((3, 3), dtype=np.int64)
        for r in range(3): M[r, p[r]] = s[r]
        OH.append(M)
KEY = {M.tobytes(): i for i, M in enumerate(OH)}
MUL = [[KEY[(OH[i] @ OH[j]).tobytes()] for j in range(48)] for i in range(48)]
DET = [int(round(np.linalg.det(M))) for M in OH]
ID = KEY[np.eye(3, dtype=np.int64).tobytes()]
PROPER = [i for i in range(48) if DET[i] == 1]
def order(i):
    k, j = 1, i
    while j != ID: j = MUL[j][i]; k += 1
    return k
ORD = [order(i) for i in range(48)]

def close(S):
    S = set(S) | {ID}
    while True:
        new = {MUL[a][b] for a in S for b in S} - S
        if not new: return frozenset(S)
        S |= new
SUBS = {close({i}) for i in range(48)}
while True:
    L = list(SUBS); new = set()
    for A in L:
        for B in L:
            if not (A <= B or B <= A):
                C = close(A | B)
                if C not in SUBS: new.add(C)
    if not new: break
    SUBS |= new
SUBS = sorted(SUBS, key=len)

PS = [(tuple(int(np.nonzero(OH[i][r])[0][0]) for r in range(3)), tuple(int(OH[i][r].sum()) for r in range(3))) for i in range(48)]
def gv(i, v):
    p, s = PS[i]; return (s[0] * v[p[0]], s[1] * v[p[1]], s[2] * v[p[2]])
assert all(gv(i, (1, 2, 3)) == tuple(int(x) for x in OH[i] @ np.array((1, 2, 3))) for i in range(48))

# ----------------------------------------------------------------------------------------------------------
# quaternion classes
# ----------------------------------------------------------------------------------------------------------
def all_q(Nmax):
    """all primitive q with odd 3 <= N <= Nmax, (b,c,d) != 0, one of each pair +-q."""
    B = int(math.isqrt(Nmax)); out = []
    for a in range(0, B + 1):
        for b in range(-B, B + 1):
            for c in range(-B, B + 1):
                for d in range(-B, B + 1):
                    N = a*a + b*b + c*c + d*d
                    if N < 3 or N > Nmax or N % 2 == 0 or (b, c, d) == (0, 0, 0): continue
                    if math.gcd(math.gcd(a, abs(b)), math.gcd(abs(c), abs(d))) != 1: continue
                    if a == 0 and (b, c, d) < (0, 0, 0): continue     # -q gives the same rotation
                    out.append((a, b, c, d))
    return out

def classes(Nmax):
    Q = all_q(Nmax); seen = {}
    for q in Q:
        M = NR(q)
        k = min(tuple((OH[g] @ M @ OH[g].T).ravel()) for g in PROPER)
        seen.setdefault((qnorm(q), k), q)
    return Q, sorted(seen.values(), key=lambda q: (qnorm(q), q))

# ----------------------------------------------------------------------------------------------------------
# vectorised maps and cycles
# ----------------------------------------------------------------------------------------------------------
def image(P, M, N, mode):
    W = P @ M.T
    if mode == "origin":
        k, r = np.divmod(W, N); return k + (2 * r > N)
    k, r = np.divmod(W + N, 2 * N); k = k + (r > N); return 2 * k - 1

def box(mode, R):
    rng = np.arange(-R, R + 1) if mode == "origin" else np.arange(-R, R + 1, 2)   # centre: R odd, odd coords
    X, Y, Z = np.meshgrid(rng, rng, rng, indexing="ij")
    return np.stack([X.ravel(), Y.ravel(), Z.ravel()], 1).astype(np.int64), rng

def cycles_in_box(M, N, mode, R, emax=48):
    P, rng = box(mode, R); n = len(rng)
    I = image(P, M, N, mode)
    k = (I + R) if mode == "origin" else (I + R) // 2
    inside = np.all((k >= 0) & (k < n), axis=1)
    F = np.where(inside, k[:, 0] * n * n + k[:, 1] * n + k[:, 2], len(P))
    F = np.append(F, len(P))                                   # sink
    T = F.copy(); per = np.zeros(len(P) + 1, dtype=np.int64); idx = np.arange(len(P) + 1)
    for e in range(1, emax + 1):
        hit = (T == idx) & (per == 0); per[hit] = e
        T = F[T]
    per[-1] = 0
    out = []; done = np.zeros(len(P) + 1, bool)
    for i in np.nonzero(per >= 1)[0]:
        if done[i]: continue
        cyc = []; j = i
        while not done[j]: done[j] = True; cyc.append(tuple(int(t) for t in P[j])); j = F[j]
        out.append(cyc)
    return out

def otype(v): return tuple(sorted(abs(t) for t in v))
def canon(seq):
    seq = tuple(seq); best = None
    for s in (seq, seq[::-1]):
        for k in range(len(s)):
            t = s[k:] + s[:k]
            if best is None or t < best: best = t
    return best
def ohclass(C): return min(canon([gv(g, v) for v in C]) for g in range(48))

# ----------------------------------------------------------------------------------------------------------
# polyhedron test (Hill Defs 2.1-2.3)
# ----------------------------------------------------------------------------------------------------------
def plane_normal(F):
    A = np.array(F, dtype=np.int64); D = A[1:] - A[0]
    if np.linalg.matrix_rank(D.astype(float)) != 2: return None
    for i in range(len(D)):
        for j in range(i + 1, len(D)):
            n = np.cross(D[i], D[j])
            if np.any(n): return n
    return None

def analyse(faces):
    faces = sorted(set(faces)); edges = defaultdict(list)
    for fi, F in enumerate(faces):
        for i in range(len(F)): edges[frozenset((F[i], F[(i + 1) % len(F)]))].append(fi)
    mult = Counter(len(v) for v in edges.values())
    normals = [plane_normal(F) for F in faces]
    planar = all(n is not None for n in normals)
    faithful = len({frozenset(F) for F in faces}) == len(faces)
    G = nx.Graph(); G.add_nodes_from(range(len(faces)))
    copl = False
    for fl in edges.values():
        for a, b in itertools.combinations(fl, 2):
            G.add_edge(a, b)
            if planar and not np.any(np.cross(normals[a], normals[b])): copl = True
    comps = [sorted(c) for c in nx.connected_components(G)]
    vfig = True
    if set(mult) == {2}:
        verts = {v for F in faces for v in F}
        for v in verts:
            H = nx.MultiGraph(); fl = [fi for fi, F in enumerate(faces) if v in F]; H.add_nodes_from(fl)
            for ed, fs in edges.items():
                if v in ed: H.add_edge(fs[0], fs[1])
            if not nx.is_connected(H) or any(d != 2 for _, d in H.degree()): vfig = False; break
    edge2 = set(mult) == {2}
    if edge2 and vfig and planar and faithful and not copl:
        kind = "polyhedron" if len(comps) == 1 else "polyhedron compound(%d)" % len(comps)
    elif set(mult) == {1}: kind = "polygon compound"
    elif edge2 and vfig and not planar: kind = "skew-faced"
    elif edge2 and vfig and copl: kind = "coplanar-adjacent (degenerate)"
    elif edge2: kind = "edge-2, vertex figure not one circuit / unfaithful"
    else: kind = "mixed edge multiplicities %s" % dict(sorted(mult.items()))
    return dict(kind=kind, faces=faces, nV=len({v for F in faces for v in F}), nE=len(edges), nF=len(faces))

def stab_order(faces):
    key = sorted(faces)
    return sum(1 for g in range(48) if sorted(canon([gv(g, v) for v in F]) for F in faces) == key)

def name(ob, e):
    V = sorted({v for F in ob["faces"] for v in F}); so = stab_order(ob["faces"])
    d2 = sorted({sum((a - b) ** 2 for a, b in zip(x, y)) for x, y in itertools.combinations(V, 2)})
    if e == 3 and ob["nV"] == 4:
        k = {1: "regular tetrahedron", 2: "tetragonal disphenoid", 3: "rhombic disphenoid"}.get(len(d2), "tetra?")
        return "%s [lattice stabiliser order %d]" % (k, so)
    E = sorted({sum((a - b) ** 2 for a, b in zip(F[i], F[(i + 1) % len(F)])) for F in ob["faces"] for i in range(len(F))})
    if e == 3 and ob["nV"] == 6 and ob["nF"] == 8 and len(E) == 1: return "octahedron [stab %d]" % so
    if e == 4 and ob["nV"] == 8 and ob["nF"] == 6 and len(E) == 1: return "cube [stab %d]" % so
    return "OTHER V/E/F=%d/%d/%d e=%d [stab %d]" % (ob["nV"], ob["nE"], ob["nF"], e, so)

def objects(C):
    out = {}
    for G in SUBS:
        orb = {gv(g, C[0]) for g in G}
        if not all(v in orb for v in C): continue
        faces = tuple(sorted({canon([gv(g, v) for v in C]) for g in G}))
        if faces not in out: out[faces] = (len(G), analyse(list(faces)))
    return out

def search(QS, mode, R, label):
    t0 = time.time(); ncyc = 0; hits = 0; hitcls = {}
    for q in QS:
        M = NR(q); N = qnorm(q)
        for C in cycles_in_box(M, N, mode, R):
            ncyc += 1
            if len(C) >= 3 and len({otype(v) for v in C}) == 1:
                hits += 1; hitcls.setdefault(ohclass(C), (C, q))
    facesets = {}
    for key, (C, q) in hitcls.items():
        for faces, (go, ob) in objects(C).items():
            if faces not in facesets: facesets[faces] = (ob, len(C), q, go)
    kinds = Counter(ob["kind"] for ob, e, q, go in facesets.values())
    poly = [(name(ob, e), q) for ob, e, q, go in facesets.values() if ob["kind"] == "polyhedron"]
    log("[%s] mode=%s box=%d classes=%d: cycles inside box %d, hit cycles (e>=3, one O_h-orbit) %d, hit classes %d, face sets %d (%.0fs)"
        % (label, mode, R, len(QS), ncyc, hits, len(hitcls), len(facesets), time.time() - t0))
    log("    kinds: %s" % dict(sorted(kinds.items())))
    tally = Counter(n for n, q in poly)
    log("    POLYHEDRA (%d): %s" % (len(poly), dict(sorted(tally.items()))))
    for n, q in sorted(poly): log("       %-55s e.g. q=%s N=%d" % (n, q, qnorm(q)))
    return dict(cycles=ncyc, hits=hits, hit_classes=len(hitcls), face_sets=len(facesets), kinds=dict(kinds),
                polyhedra=dict(tally), polyhedra_list=[[n, list(q)] for n, q in sorted(poly)])

# ----------------------------------------------------------------------------------------------------------
def main():
    RES = {}
    log("verify_lattice-3d_1.py  run %s" % time.strftime("%Y-%m-%d %H:%M"))
    log("O_h: 48 elements; subgroups found: %d (literature value 98)" % len(SUBS)); RES["subgroups"] = len(SUBS)
    for q in [(2, 1, 1, 1), (3, 2, 1, 0), (5, 3, 1, 1)]:
        M = NR(q) / qnorm(q); assert np.allclose(M @ M.T, np.eye(3)) and abs(np.linalg.det(M) - 1) < 1e-12
    Q50, QS = classes(50)
    log("primitive q (one per +-pair), odd 3 <= N <= 50: %d; classes up to O-conjugation: %d (claim: 156)" % (len(Q50), len(QS)))
    log("    by N: %s" % dict(sorted(Counter(qnorm(q) for q in QS).items())))
    RES["n_q_all"] = len(Q50); RES["n_classes"] = len(QS)

    # ---- 4. exact Fraction checks of quoted faces ----
    log("\n== exact Fraction checks (round half up written out; ties reported)")
    def fr_step(q, v, centre=False):
        N = qnorm(q); M = NR(q); out = []; tie = False
        if not centre:
            for i in range(3):
                x = Fraction(int(sum(M[i, k] * v[k] for k in range(3))), N)
                fl = math.floor(x); fr = x - fl
                tie |= fr == Fraction(1, 2); out.append(fl + (1 if fr >= Fraction(1, 2) else 0))
        else:   # v is in doubled odd coordinates u; real point = u/2 about c; image u' = 2 round(c + R u/2) - 1
            for i in range(3):
                x = Fraction(1, 2) + Fraction(int(sum(M[i, k] * v[k] for k in range(3))), 2 * N)
                fl = math.floor(x); fr = x - fl
                tie |= fr == Fraction(1, 2); out.append(2 * (fl + (1 if fr >= Fraction(1, 2) else 0)) - 1)
        return tuple(out), tie
    def which_q(face, qlist, centre=False):
        """all q (any conjugate in qlist) for which face, in some orientation, is a cycle; exact."""
        found = []
        for q in qlist:
            for F in (tuple(face), tuple(face[::-1])):
                ok = True; anytie = False
                for i in range(len(F)):
                    w, t = fr_step(q, F[i], centre); anytie |= t
                    if w != F[(i + 1) % len(F)]: ok = False; break
                if ok: found.append((q, "fwd" if F == tuple(face) else "rev", anytie)); break
        return found
    exact = {}
    checks = [("octahedron face (1,0,0)(0,1,0)(0,0,1)", [(1, 0, 0), (0, 1, 0), (0, 0, 1)], False)]
    for b, c in [(1, 1), (1, 2), (2, 3), (3, 4), (4, 6), (5, 7), (7, 10)]:
        checks.append(("D_2d disphenoid (b,c)=(%d,%d) face (-b,c,0),(b,0,c),(b,0,-c)" % (b, c), [(-b, c, 0), (b, 0, c), (b, 0, -c)], False))
    checks += [("S_4 disphenoid face from log (1,2,3)", [(-3, 2, -1), (-1, -2, 3), (1, -2, -3)], False),
               ("S_4 disphenoid face from log (3,8,11)", [(-11, 8, -3), (-3, -8, 11), (3, -8, -11)], False),
               ("centre: rotated regular tetrahedron face (u-coords)", [(-7, 5, 1), (1, -5, 7), (-1, -5, -7)], True),
               ("centre: S_4 disphenoid (1,3,5) (u-coords)", [(-5, 3, -1), (-1, -3, 5), (1, -3, -5)], True),
               ("cube face (1,1,1)(1,-1,1)(-1,-1,1)(-1,1,1)", [(1, 1, 1), (1, -1, 1), (-1, -1, 1), (-1, 1, 1)], False)]
    for nm, F, cen in checks:
        # the 4th vertex of each disphenoid: check D_2 orbit structure separately below
        fq = which_q(F, Q50, cen)
        Ns = sorted({qnorm(q) for q, o, t in fq})
        log("  %-70s cycle of %3d q (all conjugates); norms %s; any tie: %s; e.g. %s" % (nm, len(fq), Ns, any(t for _, _, t in fq), [q for q, o, t in fq[:4]]))
        exact[nm] = dict(n_q=len(fq), norms=Ns, examples=[list(q) for q, o, t in fq[:8]])
    RES["exact_checks"] = exact
    # the specific q named in the claim
    for q, F in [((2, 1, 1, 1), [(1, 0, 0), (0, 1, 0), (0, 0, 1)])]:
        seq = [F[0]]
        for _ in range(3): seq.append(fr_step(q, seq[-1])[0])
        log("  q=2+i+j+k orbit of (1,0,0): %s" % seq)

    # ---- near-regularity of the D_2d family ----
    log("\n== D_2d disphenoids {(-b,+-c,0),(b,0,+-c)}: squared edges 4c^2 (x2) and 4b^2+2c^2 (x4); regular iff c^2 = 2b^2")
    nr = []
    for b, c in [(1, 1), (1, 2), (2, 3), (3, 4), (4, 6), (5, 7), (7, 10)]:
        V = [(-b, c, 0), (-b, -c, 0), (b, 0, c), (b, 0, -c)]
        d2 = sorted(sum((x - y) ** 2 for x, y in zip(u, v)) for u, v in itertools.combinations(V, 2))
        ratio = math.sqrt(max(d2) / min(d2))
        log("  (b,c)=(%d,%d) c/b=%.4f squared edges %s  long/short edge ratio %.4f" % (b, c, c / b, d2, ratio))
        nr.append(dict(b=b, c=c, d2=d2, ratio=ratio))
    RES["near_regular"] = nr

    # ---- 2/3. independent searches on the claim's range ----
    log("\n== independent vectorised search, claim's range (origin box |v|<=12; centre odd |u|<=23, i.e. v in [-11,12]^3)")
    RES["search_origin"] = search(QS, "origin", 12, "claim range")
    RES["search_centre"] = search(QS, "centre", 23, "claim range")

    # ---- 5. direct sweep-free coverage of D_2 / S_4 tetrahedra ----
    log("\n== direct coverage: tetrahedra G(v0), G of order 4 acting regularly (D_2 or S_4 type), up to O_h; faces tested against ALL q")
    ord4 = [G for G in SUBS if len(G) == 4 and all(ORD[g] <= 2 for g in G) and all(DET[g] == 1 for g in G)]           # D_2
    s4 = [G for G in SUBS if len(G) == 4 and any(ORD[g] == 4 and DET[g] == -1 for g in G)]                              # S_4
    log("  D_2 subgroups: %d, S_4 subgroups: %d" % (len(ord4), len(s4)))
    Ms = np.array([NR(q) for q in Q50]); Ns = np.array([qnorm(q) for q in Q50])
    def is_cycle_any(F, mode):
        P = np.array(F, dtype=np.int64)
        ok = np.ones(len(Q50), bool)
        for i in range(len(F)):
            W = np.einsum("qij,j->qi", Ms, P[i])
            if mode == "origin":
                k, r = np.divmod(W, Ns[:, None]); img = k + (2 * r > Ns[:, None])
            else:
                k, r = np.divmod(W + Ns[:, None], 2 * Ns[:, None]); img = 2 * (k + (r > Ns[:, None])) - 1
            ok &= np.all(img == P[(i + 1) % len(F)], axis=1)
        return np.nonzero(ok)[0]
    cov = {}
    for mode, K in (("origin", 12), ("centre", 25)):
        rng = range(-K, K + 1) if mode == "origin" else range(-K, K + 1, 2)
        seen = set(); tally = Counter(); found = Counter(); found_list = []
        for G in ord4 + s4:
            for v0 in itertools.product(rng, repeat=3):
                orb = sorted({gv(g, v0) for g in G})
                if len(orb) != 4: continue
                if np.linalg.matrix_rank((np.array(orb[1:]) - np.array(orb[0])).astype(float)) != 3: continue
                key = min(tuple(sorted(gv(g, v) for v in orb)) for g in range(48))
                if key in seen: continue
                seen.add(key)
                d2 = {sum((a - b) ** 2 for a, b in zip(x, y)) for x, y in itertools.combinations(orb, 2)}
                kind = {1: "regular", 2: "tetragonal", 3: "rhombic"}[len(d2)]
                tally[kind] += 1
                hitq = set()
                for tri in itertools.combinations(orb, 3):
                    for F in (tri, tri[::-1]):
                        hitq |= set(int(i) for i in is_cycle_any(list(F), mode))
                if hitq:
                    found[kind] += 1; found_list.append((orb, kind, sorted({Q50[i] for i in hitq})[:3]))
        log("  %-6s box %d: tetrahedra up to O_h %d by kind %s; with a face that is a cycle of some q: %d by kind %s"
            % (mode, K, len(seen), dict(tally), sum(found.values()), dict(found)))
        for orb, kind, qq in found_list: log("     %-10s %s <- %s" % (kind, orb, qq))
        cov[mode] = dict(tested=len(seen), by_kind=dict(tally), found=dict(found))
    RES["coverage_direct"] = cov
    log("  total tested: %d (claim 4575); rhombic tested: %d (claim 2312)" % (sum(c["tested"] for c in cov.values()),
        sum(c["by_kind"].get("rhombic", 0) for c in cov.values())))

    # ---- 6. extension ----
    log("\n== extension: odd N <= 99, origin box 20, centre odd |u| <= 39")
    Q99, QS99 = classes(99)
    log("  classes N <= 99: %d" % len(QS99))
    RES["ext_origin"] = search(QS99, "origin", 20, "extended")
    RES["ext_centre"] = search(QS99, "centre", 39, "extended")
    with open(os.path.join(HERE, "verify_lattice-3d_1.json"), "w", encoding="utf-8") as f:
        json.dump(RES, f, indent=1, default=str)
    log("wrote verify_lattice-3d_1.json")

if __name__ == "__main__":
    main()
