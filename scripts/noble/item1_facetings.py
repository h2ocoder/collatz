"""
item1_facetings.py -- ITEM 1 (continued): independent numerical re-derivation of Hill's census
from his own orbit data, plus a geometric classification of every face.

Why: Hill (arXiv:2607.28711v1) tabulates each noble polyhedron only by its abstract Schlaefli type
{p,q}, V/E/F, symmetry and dual (Appendix A, Tables 5-9).  He does NOT say which faces are convex,
star (pentagram-like) or crossed ("butterfly"), and the appendix has arithmetic typos (see
item1_catalogue.log).  Appendix B (Tables 10-13) gives, for every 1- and 2-parameter orbit that
carries noble facetings, the minimal polynomials and 14-digit approximations of its location.  That
is enough to rebuild every vertex set numerically and re-run the faceting step.

What this script does
  1. Parses Tables 10-13 (sources/hill2026_noble_pypdf.txt, pp. 27-34), checks every approximate
     location against its minimal polynomial and refines it to 40 digits (mpmath.findroot).
  2. Builds Hill's reflection groups *332, *432, *532 from Defs. 3.11-3.13 (r3 of *532 read off the
     garbled PDF and verified to be a reflection generating a group of order 120), the generating
     point at mirror distances (a,b,c) (Sec. 3.2), and the orbit V_G(a,b,c) or the chiral orbit
     V_N(a,b,1) for N = 432, 532.  The 0-dof orbits T, O, C, CO, I, D, ID come from Table 1.
  3. For every orbit: full isometry group S(V) of the vertex set; candidate nonprismatic point groups
     G <= S(V) acting transitively (S, S+ = S n SO(3), and the T/Th/Td signed-permutation subgroups);
     planes of vertices through v0 (Def. 3.4); Hill's adjacency graph of each plane (Def. 3.6);
     all cycles through v0 in it (Lemma 3.7); G(F) for every cycle F; keeps G(F) iff it satisfies
     Defs. 2.1-2.3: faithful (distinct vertex sets), every edge in exactly two faces, vertex figure a
     single cycle with q >= 3, no two faces sharing an edge coplanar, connected (not a compound).
     Polyhedra are identified up to S(V) (so up to congruence).
  4. Symmetry group Gamma(P) = stabiliser of the face set in S(V) -> orbifold label; inradius;
     chi = V - E + F; orientability; Hill's T-x.y numbering (faceting index y by decreasing inradius).
  5. Compares, orbit by orbit, with the rows of Tables 5-9, and classifies the generating face in its
     plane: winding number about the circle centre, number of self-crossings, symmetry group of the
     planar polygon (isogonal / isotoxal / regular in Gruenbaum's sense), and for quadrilaterals
     whether the face is an antiparallelogram (crossed isosceles trapezoid, the stephanoid face).

Limits: this re-derives the facetings OF THE ORBITS HILL LISTS.  It does not re-prove completeness
(that needs Hill's criticality machinery over all critical orbits).  Numerical coplanarity
tolerance 1e-9 on the unit sphere; the log reports the gap between the largest "coplanar" residual
and the smallest "non-coplanar" one per orbit.

Outputs: item1_facetings.json, item1_facetings.log, item1_face_gallery.png
Run:     /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/item1_facetings.py
"""
from __future__ import annotations

import json
import math
import re
import sys
import time
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources" / "hill2026_noble_pypdf.txt"
LOG = HERE / "item1_facetings.log"
OUT = HERE / "item1_facetings.json"
FIG = HERE / "item1_face_gallery.png"

TOL = 1e-9
_log: list[str] = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.append(s)


PHI = (1 + 5 ** 0.5) / 2

# --------------------------------------------------------------------------------------------
# 1. Appendix B parsing
# --------------------------------------------------------------------------------------------
ORBIT_LINE = re.compile(r"^((?:tO|tC|rC|tI|tD|rD|sC|gC|sD|gD)-(?:\d+|F))\s+([\d.]+)\s+(.*a.*)$")
B_LINE = re.compile(r"^([\d.]+)\s+(.*b.*)$")


def parse_poly(s: str, var: str):
    s = s.replace("−", "-").replace("∗", "").replace("*", "")
    coeffs = defaultdict(int)
    for sign, body in re.findall(r"([+-]?)\s*([^+-]+)", s):
        body = body.replace(" ", "")
        if not body:
            continue
        m = re.fullmatch(r"(\d*)([ab]?)(\d*)", body)
        if not m:
            raise ValueError(f"cannot parse term {body!r} in {s!r}")
        c, v, e = m.groups()
        if v:
            assert v == var, (v, var, s)
            coef = int(c) if c else 1
            exp = int(e) if e else 1
        else:
            coef, exp = int(c), 0
        coeffs[exp] += -coef if sign == "-" else coef
    deg = max(coeffs)
    return [coeffs.get(k, 0) for k in range(deg, -1, -1)]  # highest first


def peval(cs, x):
    r = 0
    for c in cs:
        r = r * x + c
    return r


def parse_appendix_b():
    txt = SRC.read_text(encoding="utf-8")
    txt = txt[txt.index("Appendix B"):]
    rows, cur = [], None
    for line in txt.splitlines():
        line = line.strip()
        m = ORBIT_LINE.match(line)
        if m:
            cur = {"orbit": m.group(1), "a_approx": float(m.group(2)), "a_poly": parse_poly(m.group(3), "a"),
                   "a_poly_text": m.group(3)}
            rows.append(cur)
            continue
        m = B_LINE.match(line)
        if m and cur is not None and "b_poly" not in cur:
            cur["b_approx"] = float(m.group(1))
            cur["b_poly"] = parse_poly(m.group(2), "b")
            cur["b_poly_text"] = m.group(2)
    mp.mp.dps = 40
    for r in rows:
        for k in ("a", "b"):
            if f"{k}_poly" not in r:
                continue
            cs, x0 = r[f"{k}_poly"], r[f"{k}_approx"]
            scale = sum(abs(c) * abs(x0) ** (len(cs) - 1 - i) for i, c in enumerate(cs))
            r[f"{k}_relres_at_approx"] = abs(peval(cs, x0)) / scale
            root = mp.findroot(lambda x: peval(cs, x), mp.mpf(x0))
            r[f"{k}_refined"] = float(root)
            r[f"{k}_refined_str"] = mp.nstr(root, 25)
            r[f"{k}_degree"] = len(cs) - 1
            r[f"{k}_shift"] = abs(float(root) - x0)
    return rows


# --------------------------------------------------------------------------------------------
# 2. Hill's reflection groups and orbits
# --------------------------------------------------------------------------------------------
def M(rows):
    return np.array(rows, dtype=float)


REFL = {
    "*332": [M([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), M([[0, -1, 0], [-1, 0, 0], [0, 0, 1]]),
             M([[1, 0, 0], [0, 0, 1], [0, 1, 0]])],
    "*432": [M([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]), M([[0, 1, 0], [1, 0, 0], [0, 0, 1]]),
             M([[1, 0, 0], [0, 0, 1], [0, 1, 0]])],
    "*532": [M([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]), M([[1, 0, 0], [0, -1, 0], [0, 0, 1]]),
             0.5 * M([[1 - PHI, -PHI, 1], [-PHI, 1, PHI - 1], [1, PHI - 1, PHI]])],
}


def mkey(m):
    return tuple(np.round(m, 8).ravel())


def closure(gens):
    elems = {mkey(np.eye(3)): np.eye(3)}
    frontier = [np.eye(3)]
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                c = g @ a
                k = mkey(c)
                if k not in elems:
                    elems[k] = c
                    nxt.append(c)
        frontier = nxt
    return list(elems.values())


GROUPS = {k: closure(v) for k, v in REFL.items()}


def chamber_normals(refl):
    ns = []
    for r in refl:
        P = (np.eye(3) - r) / 2
        i = int(np.argmax(np.diag(P)))
        ns.append(P[:, i] / math.sqrt(P[i, i]))
    for signs in [(s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]:
        N = [s * n for s, n in zip(signs, ns)]
        if all(N[i] @ N[j] <= 1e-12 for i, j in ((0, 1), (0, 2), (1, 2))):
            return np.array(N)
    raise RuntimeError("no chamber")


def generating_point(gname, a, b, c):
    N = chamber_normals(REFL[gname])
    return np.linalg.solve(N, np.array([a, b, c], dtype=float))


def orbit(gname, a, b, c, chiral=False):
    p = generating_point(gname, a, b, c)
    G = GROUPS[gname]
    if chiral:
        G = [g for g in G if np.linalg.det(g) > 0]
    pts = []
    for g in G:
        q = g @ p
        if all(np.linalg.norm(q - r) > 1e-9 * max(1, np.linalg.norm(p)) for r in pts):
            pts.append(q)
    X = np.array(pts)
    return X / np.linalg.norm(X[0]), p


# Table 1 / Table 2 orbit types -> (group, pattern, chiral)
ORBIT_TYPES = {
    "T": ("*332", (1, 0, 0), False), "O": ("*432", (0, 0, 1), False), "CO": ("*432", (0, 1, 0), False),
    "C": ("*432", (1, 0, 0), False), "I": ("*532", (0, 1, 0), False), "ID": ("*532", (0, 0, 1), False),
    "D": ("*532", (1, 0, 0), False),
    "tO": ("*432", ("0", "a", "1"), False), "tC": ("*432", ("a", "1", "0"), False),
    "rC": ("*432", ("a", "0", "1"), False), "tI": ("*532", ("0", "a", "1"), False),
    "tD": ("*532", ("a", "0", "1"), False), "rD": ("*532", ("a", "1", "0"), False),
    "sC": ("*432", ("a", "b", "1"), True), "gC": ("*432", ("a", "b", "1"), False),
    "sD": ("*532", ("a", "b", "1"), True), "gD": ("*532", ("a", "b", "1"), False),
}


def build_orbit(otype, a=None, b=None):
    g, pat, chiral = ORBIT_TYPES[otype]
    vals = []
    for x in pat:
        vals.append({"0": 0.0, "1": 1.0, "a": a, "b": b}[x] if isinstance(x, str) else float(x))
    return orbit(g, *vals, chiral=chiral)


# --------------------------------------------------------------------------------------------
# 3. symmetry group of a point set, permutations, candidate groups
# --------------------------------------------------------------------------------------------
def match_perm(X, Y):
    D = np.linalg.norm(X[:, None, :] - Y[None, :, :], axis=2)
    j = D.argmin(axis=1)
    if D[np.arange(len(X)), j].max() > 1e-7 or len(set(j.tolist())) != len(X):
        return None
    return j


def point_symmetry_group(X):
    n = len(X)
    G = X @ X.T
    # pick a basis triple
    i0 = 0
    i1 = next(i for i in range(1, n) if np.linalg.norm(np.cross(X[i0], X[i])) > 1e-6)
    i2 = next(i for i in range(1, n) if abs(np.linalg.det(X[[i0, i1, i]])) > 1e-6)
    B = X[[i0, i1, i2]].T
    Binv = np.linalg.inv(B)
    mats, perms = [], []
    seen = set()
    for w0 in range(n):
        c1 = [w for w in range(n) if abs(G[w0, w] - G[i0, i1]) < 1e-8 and w != w0]
        c2 = [w for w in range(n) if abs(G[w0, w] - G[i0, i2]) < 1e-8 and w != w0]
        for w1 in c1:
            for w2 in c2:
                if w2 == w1 or abs(G[w1, w2] - G[i1, i2]) > 1e-8:
                    continue
                Mx = X[[w0, w1, w2]].T @ Binv
                if np.abs(Mx @ Mx.T - np.eye(3)).max() > 1e-7:
                    continue
                pm = match_perm(X @ Mx.T, X)
                if pm is None:
                    continue
                k = tuple(pm.tolist())
                if k in seen:
                    continue
                seen.add(k)
                mats.append(Mx)
                perms.append(pm)
    return mats, np.array(perms)


def is_signed_perm(m):
    a = np.abs(np.round(m, 9))
    return np.all((np.abs(a - 1) < 1e-9) | (a < 1e-9)) and np.all(np.abs(a.sum(0) - 1) < 1e-9)


def perm_parity_even(m):
    P = np.abs(np.round(m)).astype(int)
    return round(np.linalg.det(P)) == 1


def n_minus(m):
    return int(np.sum(np.round(m) < -0.5))


SUBGROUP_TESTS = {
    "S": lambda m: True,
    "S+": lambda m: np.linalg.det(m) > 0,
    "Th": lambda m: is_signed_perm(m) and perm_parity_even(m),
    "Td": lambda m: is_signed_perm(m) and n_minus(m) % 2 == 0,
    "T": lambda m: is_signed_perm(m) and perm_parity_even(m) and n_minus(m) % 2 == 0,
}


def candidate_groups(mats, perms, n):
    out = {}
    seen = set()
    for name, test in SUBGROUP_TESTS.items():
        idx = [i for i, m in enumerate(mats) if test(m)]
        if not idx:
            continue
        P = perms[idx]
        if len(set(P[:, 0].tolist())) != n:      # transitive?
            continue
        key = frozenset(idx)
        if key in seen:
            continue
        seen.add(key)
        out[name] = (idx, P)
    return out


def orbifold_label(mats_sub, family):
    n = len(mats_sub)
    chiral = all(np.linalg.det(m) > 0 for m in mats_sub)
    has_inv = any(np.allclose(m, -np.eye(3)) for m in mats_sub)
    if n == 120:
        return "*532"
    if n == 60:
        return "532" if family == "ico" else "?60"
    if n == 48:
        return "*432"
    if n == 24:
        return "432" if chiral else ("3*2" if has_inv else "*332")
    if n == 12:
        return "332" if chiral else "?12"
    return f"order{n}"


# --------------------------------------------------------------------------------------------
# 4. faceting
# --------------------------------------------------------------------------------------------
def canon(face):
    k = face.index(min(face))
    f1 = face[k:] + face[:k]
    f2 = (f1[0],) + tuple(reversed(f1[1:]))
    return min(f1, f2)


def planes_through_v0(X):
    n = len(X)
    pairs = np.array([(i, j) for i in range(1, n) for j in range(i + 1, n)])
    u = X[pairs[:, 0]] - X[0]
    v = X[pairs[:, 1]] - X[0]
    nr = np.cross(u, v)
    ln = np.linalg.norm(nr, axis=1)
    ok = ln > 1e-10
    nr = nr[ok] / ln[ok, None]
    D = np.abs((X - X[0]) @ nr.T)          # n x m
    on = D < TOL
    # tolerance gap diagnostics
    off = D[~on]
    gap = (float(D[on].max()) if on.any() else 0.0, float(off.min()) if off.size else float("inf"))
    planes = {}
    for col in range(on.shape[1]):
        mem = tuple(np.nonzero(on[:, col])[0].tolist())
        if len(mem) >= 3:
            planes[mem] = nr[col]
    return planes, gap


def adjacency_edges(P, perms):
    Pa = np.array(P)
    img = perms[:, Pa]                       # |G| x |P|
    inP = np.isin(img, Pa)
    cnt = inP.sum(axis=1)
    edges = set()
    for r in np.nonzero(cnt == 2)[0]:
        e = tuple(sorted(img[r][inP[r]].tolist()))
        edges.add(e)
    return edges


def cycles_through_0(nodes, edges, cap=400000):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    out = []
    path = [0]
    onpath = {0}

    def dfs(u):
        if len(out) > cap:
            return
        for w in adj[u]:
            if w == 0 and len(path) >= 3:
                if path[1] < path[-1]:
                    out.append(tuple(path))
            elif w not in onpath and w != 0:
                path.append(w)
                onpath.add(w)
                dfs(w)
                path.pop()
                onpath.discard(w)

    dfs(0)
    return out, len(out) > cap


def face_plane(X, f):
    P = X[list(f)]
    for k in range(2, len(f)):
        nr = np.cross(P[1] - P[0], P[k] - P[0])
        if np.linalg.norm(nr) > 1e-9:
            nr /= np.linalg.norm(nr)
            return nr, float(nr @ P[0])
    raise RuntimeError("degenerate face")


def test_polyhedron(F, perms, X):
    imgs = perms[:, list(F)]
    faces = sorted({canon(tuple(r.tolist())) for r in imgs})
    if len({frozenset(f) for f in faces}) != len(faces):
        return None, "not faithful"
    ecount = defaultdict(list)
    for fi, f in enumerate(faces):
        k = len(f)
        for i in range(k):
            ecount[tuple(sorted((f[i], f[(i + 1) % k])))].append(fi)
    if any(len(v) != 2 for v in ecount.values()):
        return None, "edge not in exactly two faces"
    # vertex figure at v0 (vertex-transitive => enough)
    vf = defaultdict(list)
    for f in faces:
        if 0 in f:
            i = f.index(0)
            u, w = f[i - 1], f[(i + 1) % len(f)]
            vf[u].append(w)
            vf[w].append(u)
    if any(len(v) != 2 for v in vf.values()):
        return None, "vertex figure not 2-regular"
    start = next(iter(vf))
    seen, stack = {start}, [start]
    while stack:
        x = stack.pop()
        for y in vf[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    if len(seen) != len(vf):
        return None, "vertex figure disconnected"
    q = len(vf)
    if q < 3:
        return None, "q<3"
    # coplanar adjacent faces
    planes = [face_plane(X, f) for f in faces]
    for e, (f1, f2) in ecount.items():
        nr, d = planes[f1]
        if np.all(np.abs(X[list(faces[f2])] @ nr - d) < 1e-7):
            return None, "coplanar adjacent faces"
    # connectivity
    adjf = defaultdict(set)
    for e, (f1, f2) in ecount.items():
        adjf[f1].add(f2)
        adjf[f2].add(f1)
    seen, stack = {0}, [0]
    while stack:
        x = stack.pop()
        for y in adjf[x]:
            if y not in seen:
                seen.add(y)
                stack.append(y)
    if len(seen) != len(faces):
        return None, "compound"
    return {"faces": faces, "edges": list(ecount.keys()), "q": q, "planes": planes}, "ok"


def orientable(faces):
    # BFS orientation propagation
    k = len(faces)
    edge_faces = defaultdict(list)
    for fi, f in enumerate(faces):
        for i in range(len(f)):
            edge_faces[frozenset((f[i], f[(i + 1) % len(f)]))].append(fi)
    orient = {0: 1}
    stack = [0]

    def directed(fi, s):
        f = faces[fi] if s == 1 else tuple(reversed(faces[fi]))
        return {(f[i], f[(i + 1) % len(f)]) for i in range(len(f))}

    while stack:
        x = stack.pop()
        dx = directed(x, orient[x])
        for (u, w) in dx:
            for y in edge_faces[frozenset((u, w))]:
                if y == x:
                    continue
                need = -1 if (u, w) in directed(y, 1) else 1
                if y in orient:
                    if orient[y] != need:
                        return False
                else:
                    orient[y] = need
                    stack.append(y)
    return True


# --------------------------------------------------------------------------------------------
# 5. planar face geometry
# --------------------------------------------------------------------------------------------
def segs_cross(p1, p2, p3, p4):
    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2 = orient(p3, p4, p1), orient(p3, p4, p2)
    d3, d4 = orient(p1, p2, p3), orient(p1, p2, p4)
    return (d1 * d2 < -1e-12) and (d3 * d4 < -1e-12)


def face_geometry(X, f):
    P = X[list(f)]
    nr, d = face_plane(X, f)
    c = nr * d                                   # circle centre (projection of origin)
    e1 = P[0] - c
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(nr, e1)
    Q = np.array([[(x - c) @ e1, (x - c) @ e2] for x in P])
    rho = float(np.linalg.norm(Q[0]))
    k = len(f)
    ang = np.arctan2(Q[:, 1], Q[:, 0])
    steps = [(ang[(i + 1) % k] - ang[i] + math.pi) % (2 * math.pi) - math.pi for i in range(k)]
    winding = abs(round(sum(steps) / (2 * math.pi)))
    # turning number (tangent winding / 'density'): sum of signed exterior angles / 2 pi
    turn = 0.0
    for i in range(k):
        u = Q[i] - Q[i - 1]
        w = Q[(i + 1) % k] - Q[i]
        turn += math.atan2(u[0] * w[1] - u[1] * w[0], u @ w)
    turning = abs(round(turn / (2 * math.pi)))
    diam_steps = sum(1 for s in steps if abs(abs(s) - math.pi) < 1e-7)
    crossings = 0
    for i in range(k):
        for j in range(i + 1, k):
            if (j - i) % k in (1, k - 1):
                continue
            if segs_cross(Q[i], Q[(i + 1) % k], Q[j], Q[(j + 1) % k]):
                crossings += 1
    Dm = np.linalg.norm(Q[:, None] - Q[None, :], axis=2)
    # dihedral relabelings preserving the distance matrix = symmetries of the planar polygon
    sym = []
    for s in range(k):
        for refl in (False, True):
            sig = [((-i if refl else i) + s) % k for i in range(k)]
            if np.allclose(Dm[np.ix_(sig, sig)], Dm, atol=1e-8):
                sym.append(sig)
    refl_through_vertices = sum(1 for sg in sym[1:] if any(sg[i] == i for i in range(k))
                                and any(sg[i] != i for i in range(k)) and sg[1] != (sg[0] + 1) % k)
    vorb = {sg[0] for sg in sym}
    eorb = {frozenset((sg[0], sg[1])) for sg in sym}
    isogonal = len(vorb) == k
    isotoxal = len(eorb) == k
    sides = [float(Dm[i, (i + 1) % k]) for i in range(k)]
    n_side_classes = len({round(x, 7) for x in sides})
    info = {"p": k, "winding_about_centre": int(winding), "turning_number": int(turning),
            "diametral_steps": diam_steps, "self_crossings": crossings,
            "side_lengths": [round(x, 9) for x in sides],
            "reflections_through_a_vertex": refl_through_vertices,
            "polygon_symmetry_order": len(sym), "isogonal": isogonal, "isotoxal": isotoxal,
            "regular": isogonal and isotoxal, "side_length_classes": n_side_classes,
            "inradius": abs(d), "circle_radius": rho, "coords2d": Q.round(10).tolist()}
    if k == 4:
        opp_equal = abs(sides[0] - sides[2]) < 1e-8 and abs(sides[1] - sides[3]) < 1e-8
        info["antiparallelogram"] = bool(crossings == 1 and opp_equal)
        info["crossed_rectangle"] = bool(info["antiparallelogram"] and len(sym) == 4)
    # label
    if crossings == 0:
        lab = "convex" if turning == 1 else f"simple?t{turning}"
        if lab == "convex" and k == 4 and len(sym) == 2:
            lab = "convex (kite)" if refl_through_vertices else "convex (isosceles trapezoid)"
    elif info["regular"]:
        lab = f"regular star {{{k}/{turning}}}"
    elif k == 4 and info.get("crossed_rectangle"):
        lab = "crossed rectangle"
    elif k == 4 and info.get("antiparallelogram"):
        lab = "antiparallelogram (crossed isosceles trapezoid)"
    elif k == 4 and len(sym) == 2 and refl_through_vertices:
        lab = "crossed kite (mirror through two vertices)"
    elif k == 4 and crossings == 1 and len(sym) == 2 and abs(sides[1] - sides[3]) < 1e-8 or \
            k == 4 and crossings == 1 and len(sym) == 2 and abs(sides[0] - sides[2]) < 1e-8:
        lab = "hourglass (crossed isosceles trapezoid: parallel sides + diagonals)"
    else:
        lab = f"self-intersecting, turning number {turning}" + (", isogonal" if isogonal else "")
    if k == 3:
        lab = "triangle (" + {1: "equilateral", 2: "isosceles", 3: "scalene"}[n_side_classes] + ")"
    elif crossings == 0 and info["regular"]:
        lab = f"regular convex {k}-gon"
    info["label"] = lab
    return info


# --------------------------------------------------------------------------------------------
# 6. driver
# --------------------------------------------------------------------------------------------
def facet_orbit(name, X, family):
    t0 = time.time()
    mats, perms = point_symmetry_group(X)
    n = len(X)
    cands = candidate_groups(mats, perms, n)
    planes, gap = planes_through_v0(X)
    found = {}
    stats = Counter()
    for gname, (idx, P) in cands.items():
        for pl in planes:
            edges = adjacency_edges(pl, P)
            if len(edges) < 3:
                continue
            cyc, capped = cycles_through_0(pl, edges)
            if capped:
                stats["capped_planes"] += 1
            for F in cyc:
                stats["candidates"] += 1
                res, why = test_polyhedron(F, P, X)
                stats[why] += 1
                if res is None:
                    continue
                faces = res["faces"]
                fset = frozenset(faces)
                # canonical key up to S(V)
                key = min(tuple(sorted(canon(tuple(pm[list(f)].tolist())) for f in faces)) for pm in perms)
                if key in found:
                    continue
                gam = [i for i, pm in enumerate(perms)
                       if frozenset(canon(tuple(pm[list(f)].tolist())) for f in faces) == fset]
                gmats = [mats[i] for i in gam]
                geo = face_geometry(X, faces[0])
                found[key] = {
                    "generated_by": gname, "p": len(faces[0]), "q": res["q"], "V": n,
                    "E": len(res["edges"]), "F": len(faces),
                    "chi": n - len(res["edges"]) + len(faces),
                    "orientable": orientable(faces),
                    "symmetry_order": len(gam), "symmetry": orbifold_label(gmats, family),
                    "inradius": geo["inradius"], "face": geo,
                    "generating_face_vertices": list(faces[0]),
                }
    polys = sorted(found.values(), key=lambda r: -r["inradius"])
    log(f"  {name:6s} |V|={n:3d} |S(V)|={len(mats):3d} groups={ {k: len(v[0]) for k, v in cands.items()} } "
        f"planes={len(planes):5d} candidates={stats['candidates']:6d} polyhedra={len(polys)} "
        f"coplanarity gap: max on-plane {gap[0]:.1e}, min off-plane {gap[1]:.1e}  ({time.time() - t0:.1f}s)")
    return polys, {"S_order": len(mats), "groups": {k: len(v[0]) for k, v in cands.items()},
                   "n_planes_through_v0": len(planes), "coplanarity_gap": gap, "stats": dict(stats)}


def make_gallery(results, steph_faces):
    """Small multiples of representative faces, each drawn in its own plane (unit circumcircle)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#c3c2b7", "#fcfcfb"
    S1, S2 = "#2a78d6", "#eb6834"
    bysym = {p["hill_symbol"]: p for ps in results.values() for p in ps}

    def short(f):
        lab = f["label"]
        if lab.startswith("regular star"):
            return lab.replace("regular star ", "regular star ")
        for k in ("antiparallelogram", "hourglass", "convex"):
            if lab.startswith(k):
                return k
        return "crossed, isogonal" if f["isogonal"] else "crossed"
    panels = [("PC(6,3,1) on Z^2 (z = 0 face)", steph_faces["PC631int"], "integer antiparallelogram; sides 5^.5, 3, 5^.5, 3")]
    panels.append(("PC(5,3,1) stephanoid", steph_faces["PC531"], "antiparallelogram (every stephanoid face)"))
    for sym in ("ID-1", "D-4", "tO-1.1", "I-3", "sC-5.1", "D-3", "gC-3.1", "gD-22.1"):
        if sym in bysym:
            f = bysym[sym]["face"]
            panels.append((f"{sym}  {{{bysym[sym]['p']},{bysym[sym]['q']}}}  {bysym[sym]['symmetry']}",
                           np.array(f["coords2d"]),
                           f"{short(f)}; turning {f['turning_number']}; {f['self_crossings']} crossing(s)"))
    fig, axes = plt.subplots(2, 5, figsize=(16, 7.0), facecolor=SURF)
    for ax, (title, Q, sub) in zip(axes.ravel(), panels):
        Q = np.asarray(Q, dtype=float)
        ax.set_facecolor(SURF)
        ax.set_aspect("equal")
        ax.axis("off")
        if title.startswith("PC(6,3,1)"):
            gx, gy = np.meshgrid(np.arange(-2, 4), np.arange(-2, 4))
            ax.scatter(gx, gy, s=6, color=MUTED, zorder=1)
        else:
            c = Q.mean(axis=0) * 0
            r = np.linalg.norm(Q[0])
            t = np.linspace(0, 2 * np.pi, 200)
            ax.plot(r * np.cos(t), r * np.sin(t), color=MUTED, lw=0.8, zorder=1)
        k = len(Q)
        ax.plot(np.r_[Q[:, 0], Q[0, 0]], np.r_[Q[:, 1], Q[0, 1]], color=S1, lw=2, zorder=2)
        ax.scatter(Q[:, 0], Q[:, 1], s=36, color=S1, edgecolor=SURF, linewidth=1.5, zorder=4)
        # crossing points
        for i in range(k):
            for j in range(i + 2, k):
                if (j - i) % k in (1, k - 1):
                    continue
                p1, p2, p3, p4 = Q[i], Q[(i + 1) % k], Q[j], Q[(j + 1) % k]
                d = (p2[0] - p1[0]) * (p4[1] - p3[1]) - (p2[1] - p1[1]) * (p4[0] - p3[0])
                if abs(d) < 1e-12:
                    continue
                s_ = ((p3[0] - p1[0]) * (p4[1] - p3[1]) - (p3[1] - p1[1]) * (p4[0] - p3[0])) / d
                u_ = ((p3[0] - p1[0]) * (p2[1] - p1[1]) - (p3[1] - p1[1]) * (p2[0] - p1[0])) / d
                if 1e-9 < s_ < 1 - 1e-9 and 1e-9 < u_ < 1 - 1e-9:
                    x = p1 + s_ * (p2 - p1)
                    ax.scatter([x[0]], [x[1]], s=14, color=S2, zorder=3)
        ax.set_title(title, fontsize=9.5, color=INK, loc="left")
        ax.text(0.0, -0.04, sub, transform=ax.transAxes, fontsize=8, color=INK2, va="top", ha="left", wrap=True)
    fig.suptitle("Noble-polyhedron faces drawn in their own planes (blue = face polygon, orange = self-crossing points, "
                 "grey = circumcircle / Z^2 grid)", fontsize=11, color=INK, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG, dpi=140, facecolor=SURF)
    log(f"figure -> {FIG}")


def hill_rows():
    sys.path.insert(0, str(HERE))
    from item1_catalogue import parse_tables  # noqa
    return parse_tables()


def main():
    t_start = time.time()
    log("== Appendix B: minimal polynomials")
    B = parse_appendix_b()
    log(f"  parsed {len(B)} orbit rows (expected 3+19+3 + 6+3 + 29 + 38 = 101 incl. 2 fissary)")
    worst = max(max(r.get("a_relres_at_approx", 0), r.get("b_relres_at_approx", 0)) for r in B)
    log(f"  worst relative residual of printed approximation in its printed minimal polynomial: {worst:.2e}")
    bad = [(r["orbit"], r.get("a_relres_at_approx"), r.get("b_relres_at_approx")) for r in B
           if max(r.get("a_relres_at_approx", 0), r.get("b_relres_at_approx", 0)) > 1e-10]
    log(f"  rows with residual > 1e-10: {bad}")
    degs = Counter()
    for r in B:
        if r["orbit"].endswith("-F"):
            continue
        ot = r["orbit"].split("-")[0]
        fam = "1dof" if "b_poly" not in r else "2dof"
        degs[(fam, "a", r["a_degree"])] += 1
        if "b_poly" in r:
            degs[(fam, "b", r["b_degree"])] += 1
    log("  degree over Q of minimal polynomials (family, param, degree): count")
    for k in sorted(degs):
        log(f"    {k}: {degs[k]}")
    rational = [r["orbit"] for r in B if r["a_degree"] == 1 or r.get("b_degree") == 1]
    log(f"  orbits with a rational parameter: {rational}")

    log("\n== group sanity: |*332|, |*432|, |*532| =", [len(GROUPS[k]) for k in ("*332", "*432", "*532")])
    for ot in ("T", "O", "CO", "C", "I", "D", "ID"):
        X, p = build_orbit(ot)
        log(f"  0-dof orbit {ot:2s}: {len(X)} points, generating point {np.round(p, 6).tolist()}")

    rows = hill_rows()
    by_orbit_hill = defaultdict(list)
    for r in rows:
        o = r["sym"] if r["sym"].split("-")[0] in ("T", "O", "C", "I", "ID", "D") else r["sym"].rsplit(".", 1)[0]
        if r["sym"].split("-")[0] in ("T", "O", "C", "I", "ID", "D"):
            o = r["sym"].split("-")[0]
        by_orbit_hill[o].append(r)

    jobs = [(ot, ot, None, None) for ot in ("T", "O", "C", "CO", "I", "ID", "D")]
    for r in B:
        if r["orbit"].endswith("-F"):
            continue
        ot = r["orbit"].split("-")[0]
        jobs.append((r["orbit"], ot, r["a_refined"], r.get("b_refined")))

    only = sys.argv[1:] or None
    results = {}
    diag = {}
    log("\n== faceting every listed orbit")
    for name, ot, a, b in jobs:
        if only and not any(name.startswith(o) for o in only):
            continue
        X, _ = build_orbit(ot, a, b)
        family = "ico" if ORBIT_TYPES[ot][0] == "*532" else "oct"
        polys, dg = facet_orbit(name, X, family)
        results[name] = polys
        diag[name] = dg

    # ---- compare with Hill
    log("\n== comparison with Hill Tables 5-9")
    log("   Hill rows corrected for the arithmetic typos found in item1_catalogue.log: D-2 and D-7 -> {3,9};")
    log("   rD-5.2 -> E=120, F=30.  Matching: by (p,q,V,E,F,symmetry), then by decreasing inradius.")
    CORR = {"D-2": {"p": 3, "q": 9}, "D-7": {"p": 3, "q": 9}, "rD-5.2": {"E": 120, "F": 30}}

    def idx(r):
        return int(r["sym"].rsplit(".", 1)[1]) if "." in r["sym"] else int(r["sym"].split("-")[1])

    def key(r):
        return (r["p"], r["q"], r["V"], r["E"], r["F"], r["symmetry"])

    mism, n_count_match, n_total_found, order_issues = [], 0, 0, []
    for name, polys in results.items():
        hr = [dict(r, **CORR.get(r["sym"], {})) for r in by_orbit_hill.get(name, [])]
        hr.sort(key=idx)
        n_total_found += len(polys)
        mine, theirs = Counter(key(p) for p in polys), Counter(key(r) for r in hr)
        same = mine == theirs
        n_count_match += len(polys) == len(hr)
        status = "MATCH" if same else ("COUNT-MATCH, TYPE DIFF" if len(polys) == len(hr) else "COUNT DIFF")
        log(f"  {name:6s} Hill {len(hr):2d} | ours {len(polys):2d}  {status}")
        if not same:
            mism.append(name)
            log(f"      Hill : {sorted(theirs.items())}")
            log(f"      ours : {sorted(mine.items())}")
        pool = defaultdict(list)
        for r in hr:
            pool[key(r)].append(r)
        for p_ in polys:                       # polys already sorted by decreasing inradius
            lst = pool.get(key(p_), [])
            p_["hill_symbol"] = lst.pop(0)["sym"] if lst else "UNMATCHED"
        seq = [(idx({"sym": p_["hill_symbol"]}), round(p_["inradius"], 9)) for p_ in polys
               if p_["hill_symbol"] != "UNMATCHED"]
        for (i1, r1), (i2, r2) in zip(seq, seq[1:]):
            if i2 < i1 and abs(r1 - r2) > 1e-9:
                order_issues.append((name, i1, i2, r1, r2))
    log(f"  orbits with equal counts: {n_count_match}/{len(results)}; total polyhedra found: {n_total_found}")
    log(f"  orbits with any type difference after corrections: {mism}")
    log(f"  inradius-order violations of Hill's .y numbering (beyond ties): {order_issues}")
    ties = set()
    for name, ps in results.items():
        for q_ in ps:
            t = tuple(sorted(p_["hill_symbol"] for p_ in ps if abs(p_["inradius"] - q_["inradius"]) < 1e-9))
            if len(t) > 1:
                ties.add((name, t))
    ties = sorted(ties)
    log(f"  inradius ties (Hill orders these by discovery): {ties}")

    # ---- dual pointers: Hill's polar dual (Sec. 2.2) maps a unit-circumradius polyhedron with inradius d
    #      to one whose normalised inradius is again d, and swaps {p,q}; check every listed dual pair.
    allp = [(name, p) for name, ps in results.items() for p in ps]
    dual_of = {r["sym"]: r["dual"] for r in rows}
    bysym = {p["hill_symbol"]: p for _, p in allp}
    dual_ok, dual_bad = 0, []
    for _, p in allp:
        d = dual_of.get(p["hill_symbol"])
        if d not in bysym:
            continue
        q_ = bysym[d]
        if abs(q_["inradius"] - p["inradius"]) < 1e-9 and (q_["p"], q_["q"]) == (p["q"], p["p"]) \
                and q_["symmetry"] == p["symmetry"]:
            dual_ok += 1
        else:
            dual_bad.append((p["hill_symbol"], round(p["inradius"], 9), "->", d, round(q_["inradius"], 9)))
    log(f"\n== dual pointers consistent (equal normalised inradius, swapped type, same symmetry): {dual_ok}; "
        f"inconsistent: {dual_bad}")

    # ---- face geometry tallies
    lab = Counter(p["face"]["label"] for _, p in allp)
    log("\n== geometric face types over all polyhedra found (label: count):")
    for k, v in lab.most_common():
        log(f"  {v:4d}  {k}")
    wind = Counter((p["p"], p["face"]["turning_number"], p["face"]["self_crossings"]) for _, p in allp)
    log("== (p, turning number, self-crossings): count")
    for k in sorted(wind):
        log(f"  {k}: {wind[k]}")
    iso = Counter((p["face"]["isogonal"], p["face"]["isotoxal"]) for _, p in allp)
    log("== faces as planar polygons (isogonal, isotoxal): count", dict(iso))
    regular_faces = [(n_, p["hill_symbol"], p["face"]["label"]) for n_, p in allp if p["face"]["regular"]]
    log("== polyhedra with regular faces:", regular_faces)
    iso_only = [(n_, p["hill_symbol"], p["face"]["label"]) for n_, p in allp
                if p["face"]["isogonal"] and not p["face"]["isotoxal"]]
    log("== polyhedra whose faces are isogonal but not regular:", iso_only)
    q4 = [(p["hill_symbol"], p["face"]["label"], p["face"]["side_lengths"]) for _, p in allp if p["p"] == 4]
    log("== all quadrilateral-faced polyhedra (non-prismatic):")
    for t in q4:
        log("   ", t)
    chi = Counter((p["chi"], p["orientable"]) for _, p in allp)
    log("== (Euler characteristic, orientable): count", dict(sorted(chi.items())))
    tau = [(p["hill_symbol"], f"{{{p['p']},{p['q']}}}", p["symmetry"], p["face"]["label"]) for name, p in allp
           if name in ("T", "O", "C", "CO") or name.startswith(("tO", "tC", "rC", "sC", "gC"))]
    log("== tetrahedral/octahedral noble polyhedra -> face types:")
    for t in tau:
        log("   ", t)
    by_p_label = Counter((p["p"], p["face"]["label"]) for _, p in allp)
    log("== (p, label): count")
    for k in sorted(by_p_label):
        log(f"   {k}: {by_p_label[k]}")

    # ---- stephanoids: face geometry and compound structure (prismatic, not among the 146)
    log("\n== stephanoids PC/AC(n,p,q), n <= 12: face geometry and compound decomposition")
    from item1_catalogue import stephanoid_faces, stephanoid_coords  # noqa
    steph = []
    for n in range(2, 13):
        for pp in range(1, n):
            for qq in range(1, n):
                for kind in ("PC", "AC"):
                    if kind == "PC" and not (2 * pp - n < 2 * qq < pp < n):
                        continue
                    if kind == "AC" and not (qq % 2 == 1 and 2 * pp - n < qq < pp < n):
                        continue
                    verts, faces = stephanoid_faces(kind, n, pp, qq)
                    co = stephanoid_coords(kind, n)
                    lab_index = {v: i for i, v in enumerate(verts)}
                    Xs = np.array([co[v] for v in verts])
                    Xs = Xs / np.linalg.norm(Xs[0])
                    g = face_geometry(Xs, tuple(lab_index[v] for v in faces[0]))
                    rec = {"kind": kind, "n": n, "p": pp, "q": qq, "label": g["label"],
                           "polygon_symmetry_order": g["polygon_symmetry_order"], "isogonal": g["isogonal"],
                           "turning_number": g["turning_number"]}
                    if kind == "PC" and n % 2 == 0 and pp % 2 == 0 and qq % 2 == 1:
                        # claim: PC(2m, 2p', q) = AC(m, p', q) + rotated copy,
                        # via a_j (j odd) -> c_j, b_j (j even) -> c_j  (same angle, same ring)
                        m_ = n // 2
                        _, acf = stephanoid_faces("AC", m_, pp // 2, qq)

                        def to_pc(lab_):
                            return ("a", lab_[1]) if lab_[1] % 2 == 1 else ("b", lab_[1])
                        ac_as_pc = {frozenset(to_pc(v) for v in f) for f in acf}
                        comp1 = {frozenset(f) for f in faces if all((s_ == "a") == (j % 2 == 1) for s_, j in f)}
                        rec["compound_of_two_AC"] = f"AC({m_},{pp // 2},{qq})"
                        rec["component_equals_AC"] = (comp1 == ac_as_pc)
                    steph.append(rec)
    lab_st = Counter(r["label"] for r in steph)
    log("  face labels:", dict(lab_st))
    log("  any stephanoid face isogonal as a planar polygon:", any(r["isogonal"] for r in steph),
        "; polygon symmetry orders:", dict(Counter(r["polygon_symmetry_order"] for r in steph)))
    comp = [(r["kind"], r["n"], r["p"], r["q"], r["compound_of_two_AC"], r["component_equals_AC"]) for r in steph
            if "compound_of_two_AC" in r]
    log("  PC(n,p,q) with n,p even, q odd = two copies of AC(n/2,p/2,q)?", comp)

    # gallery
    vs, fs = stephanoid_faces("PC", 5, 3, 1)
    co = stephanoid_coords("PC", 5)
    li = {v: i for i, v in enumerate(vs)}
    Xs = np.array([co[v] for v in vs])
    Xs = Xs / np.linalg.norm(Xs[0])
    g531 = face_geometry(Xs, tuple(li[v] for v in fs[0]))
    if not only:
        make_gallery(results, {"PC531": g531["coords2d"],
                               "PC631int": [(1, -1), (2, 1), (-1, 1), (1, 2)]})

    OUT.write_text(json.dumps({"appendix_B": B, "diagnostics": diag, "polyhedra": results,
                               "face_label_tally": dict(lab),
                               "p_turning_crossings_tally": {str(k): v for k, v in wind.items()},
                               "p_label_tally": {str(k): v for k, v in by_p_label.items()},
                               "stephanoids": steph,
                               "mismatched_orbits": mism, "inradius_ties": ties,
                               "inradius_order_violations": order_issues,
                               "dual_pointer_check": {"consistent": dual_ok, "inconsistent": dual_bad}}, indent=1, default=str), encoding="utf-8")
    log(f"\nresults -> {OUT}\nlog -> {LOG}\ntotal time {time.time() - t_start:.0f}s")
    LOG.write_text("\n".join(_log), encoding="utf-8")


if __name__ == "__main__":
    main()
