"""verify_module-6d_1.py -- skeptical re-check of module6d.py section (b)(i): small shells of Z^6 -> Hill vertex orbits.

Claim under test (module-6d): with Z^6 -> E_par (+) E_perp the standard icosahedral cut-and-project embedding
(e_i -> the six 5-fold axes of Hill's icosahedron cyclic(0, +-1, +-phi), and their Galois conjugates in E_perp),
the shells |v|^2 = 1, 2, 3, 5 contain I_h-orbits whose E_par images are Hill's vertex orbits
  |v|^2 = 1: I;   2: ID, ID;   3: D, D, rD-5, tI-5;   5: (I,) tD-2, rD-2 (+ three non-Hill 60-orbits),
and in E_perp the members of each pair swap (rD-5 <-> tI-5, tD-2 <-> rD-2).

This script is INDEPENDENT of module6d.py: own exact Q(phi) arithmetic (Fractions), own closure of I_h from Hill's three
*532 reflection matrices (copied from the paper's Section 3 conventions as transcribed in item1_facetings.REFL), own
signed-permutation action on Z^6, own chamber (Hill's fundamental domain) and Hill-parameter extraction, and the
identification is EXACT: the Hill parameter a of each lattice orbit is computed in Q(phi) and substituted into Hill's
printed minimal polynomial (parsed here from sources/hill2026_noble.txt, Appendix B, Table 10), with the printed
approximate location used to pick the root.  Secondary cross-check: numerical set equality with item1_facetings.
build_orbit (imported read-only).  Also: (1) is the x<->y swap a legitimate frame map for E_perp (S sigma(I_h) S^-1 =
I_h)?  (2) the swap of pairs is forced by a Galois-swapping signed permutation of Z^6 (structural, not a coincidence).
(3) unmatched norm-4/5 orbits: their Hill parameter, and a check that they are absent from Table 10.
(4) prior-art lens: exact set equality of every 60-point orbit image with the vertex sets of the Archimedean
truncated icosahedron / truncated dodecahedron / small rhombicosidodecahedron and of the uniform star polyhedra
U67 (nonconvex great rhombicosidodecahedron) and U66 (great stellated truncated dodecahedron), textbook / Wikipedia
coordinates, both icosahedral frames.  Result: rD-5 = small rhombicosidodecahedron, tD-2 = truncated dodecahedron
(Archimedean), tI-5 = U67 vertex set, rD-2 = U66 vertex set.

Outputs: verify_module-6d_1.log / .json (this directory).  Nothing about Collatz or RH.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/verify_module-6d_1.py
"""
from __future__ import annotations

import itertools
import json
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NOBLE = HERE.parent
SRC = NOBLE / "sources" / "hill2026_noble.txt"
LOG = HERE / "verify_module-6d_1.log"
OUT = HERE / "verify_module-6d_1.json"
_log = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.append(s)


PHIF = (1 + 5 ** 0.5) / 2


class Q:
    """a + b phi exactly; phi^2 = phi + 1."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    @staticmethod
    def c(x):
        return x if isinstance(x, Q) else Q(x)

    def __add__(s, o):
        o = Q.c(o)
        return Q(s.a + o.a, s.b + o.b)

    __radd__ = __add__

    def __neg__(s):
        return Q(-s.a, -s.b)

    def __sub__(s, o):
        return s + (-Q.c(o))

    def __rsub__(s, o):
        return Q.c(o) - s

    def __mul__(s, o):
        o = Q.c(o)
        return Q(s.a * o.a + s.b * o.b, s.a * o.b + s.b * o.a + s.b * o.b)

    __rmul__ = __mul__

    def sig(s):  # phi -> 1 - phi
        return Q(s.a + s.b, -s.b)

    def nrm(s):
        t = s * s.sig()
        assert t.b == 0
        return t.a

    def inv(s):
        n = s.nrm()
        c = s.sig()
        return Q(c.a / n, c.b / n)

    def __truediv__(s, o):
        return s * Q.c(o).inv()

    def __float__(s):
        return float(s.a) + float(s.b) * PHIF

    def __eq__(s, o):
        o = Q.c(o)
        return s.a == o.a and s.b == o.b

    def __hash__(s):
        return hash((s.a, s.b))

    def iszero(s):
        return s.a == 0 and s.b == 0

    def sign(s):
        # exact sign of a + b phi
        if s.iszero():
            return 0
        f = float(s)
        if abs(f) > 1e-9:
            return 1 if f > 0 else -1
        raise RuntimeError("near-zero")

    def __repr__(s):
        return f"({s.a}+{s.b}phi)"


PH = Q(0, 1)
ONE, ZERO = Q(1), Q(0)


def mat(rows):
    return [[Q.c(x) for x in r] for r in rows]


def mm(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(len(B))), Q(0)) for j in range(len(B[0]))] for i in range(len(A))]


def mv(A, v):
    return [sum((A[i][k] * v[k] for k in range(len(v))), Q(0)) for i in range(len(A))]


def key(M):
    return tuple((x.a, x.b) for r in M for x in r)


def fl(M):
    return np.array([[float(x) for x in r] for r in M])


# ---------------- I_h from Hill's three *532 reflections (exact) ----------------
half = Fraction(1, 2)
R1 = mat([[-1, 0, 0], [0, 1, 0], [0, 0, 1]])
R2 = mat([[1, 0, 0], [0, -1, 0], [0, 0, 1]])
R3 = [[x * half for x in r] for r in mat([[ONE - PH, -PH, 1], [-PH, 1, PH - 1], [1, PH - 1, PH]])]
I3 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
grp = {key(I3): I3}
front = [I3]
while front:
    nxt = []
    for a in front:
        for r in (R1, R2, R3):
            c = mm(r, a)
            k = key(c)
            if k not in grp:
                grp[k] = c
                nxt.append(c)
    front = nxt
G = list(grp.values())
log("=" * 96)
log("verify_module-6d_1: shells of Z^6 vs Hill vertex orbits (independent, exact in Q(phi))")
log("=" * 96)
log(f"|I_h| from closure of Hill's *532 reflections (exact Q(phi)): {len(G)}")
assert len(G) == 120

# ---------------- embedding Z^6 -> E_par ----------------
AX = [mat([[0, 1, PH]])[0], mat([[0, -1, PH]])[0], mat([[PH, 0, 1]])[0], mat([[-PH, 0, 1]])[0],
      mat([[1, PH, 0]])[0], mat([[-1, PH, 0]])[0]]


def dot(u, v):
    return sum((x * y for x, y in zip(u, v)), Q(0))


# the 12 icosahedron vertices +-AX are a G-orbit?
ico = {tuple((x.a, x.b) for x in s_a) for a in AX for s_a in (a, [-x for x in a])}
for g in G:
    for a in AX:
        assert tuple((x.a, x.b) for x in mv(g, a)) in ico
log("cyclic(0,+-1,+-phi) (the 6 axes and negatives) is I_h-invariant: True")

# signed permutations D(g): g a_i = s a_j
D6 = []
for g in G:
    D = np.zeros((6, 6), dtype=np.int64)
    for i, a in enumerate(AX):
        y = mv(g, a)
        hit = [(j, s) for j in range(6) for s in (1, -1) if all(yy == (b if s == 1 else -b) for yy, b in zip(y, AX[j]))]
        assert len(hit) == 1
        D[hit[0][0], i] = hit[0][1]
    D6.append(D)
assert len({D.tobytes() for D in D6}) == 120
Gk = {key(g): i for i, g in enumerate(G)}
ok = True
for i, g in enumerate(G):
    for j, h in enumerate(G[:40]):
        k = Gk[key(mm(g, h))]
        ok &= bool((D6[k] == D6[i] @ D6[j]).all())
log(f"D(g) signed permutations: 120 distinct; homomorphism D(gh) = D(g)D(h): {ok} (checked 120 x 40)")


def xpar(v):
    return [sum((AX[i][r] * int(v[i]) for i in range(6)), Q(0)) for r in range(3)]


def xperp(v):
    return [t.sig() for t in xpar(v)]


# normalisation: |a_i|^2 = phi + 2; E_par coordinate of e_i has length 1/sqrt2 when divided by sqrt(2(phi+2))
CP = 2 * (2 + PHIF)
CQ = 2 * (3 - PHIF)

# ---------------- Hill's chamber ----------------
n1 = mat([[1, 0, 0]])[0]
n2 = mat([[0, 1, 0]])[0]
# (I - R3)/2 = n n^T  -> n = +-(phi/2, 1/2, -1/(2 phi))
nn = [[(I3[i][j] - R3[i][j]) * half for j in range(3)] for i in range(3)]
n3 = [-(PH * half), -Q(half), (PH.inv()) * half]
for i in range(3):
    for j in range(3):
        assert nn[i][j] == n3[i] * n3[j]
NRM = [n1, n2, n3]
dots = [float(dot(NRM[i], NRM[j])) for i, j in ((0, 1), (0, 2), (1, 2))]
log(f"chamber normals n1 n2 n3 (unit, exact), pairwise dots {np.round(dots, 6).tolist()} "
    f"(= cos of pi/2, 4pi/5, 2pi/3: dihedral angles pi/2, pi/5, pi/3)")


def hill_params(X):
    """X: list of exact 3-vectors (one G-orbit). Return (pattern, a) with Hill's V(.,.,.) convention."""
    inside = []
    for x in X:
        d = [dot(n, x) for n in NRM]
        if all(t.sign() >= 0 for t in d):
            inside.append(d)
    assert len(inside) >= 1
    d = inside[0]
    z = [t.iszero() for t in d]
    if z == [True, False, False]:
        return "tI", d[1] / d[2], len(inside)        # V(0, a, 1)
    if z == [False, True, False]:
        return "tD", d[0] / d[2], len(inside)        # V(a, 0, 1)
    if z == [False, False, True]:
        return "rD", d[0] / d[1], len(inside)        # V(a, 1, 0)
    if sum(z) == 2:
        return {(False, True, True): "D(0dof:V(1,0,0))", (True, False, True): "I(0dof:V(0,1,0))", (True, True, False): "ID(0dof:V(0,0,1))"}[tuple(z)], None, len(inside)
    return "generic", (d[0] / d[2], d[1] / d[2]), len(inside)


def zero_dof_name(X):
    n = len(X)
    return {12: "I", 20: "D", 30: "ID"}.get(n)


# ---------------- Hill's Table 10 (1-dof minimal polynomials) parsed from the source text ----------------
txt = SRC.read_text(encoding="latin-1")
seg = txt[txt.index("Table 10"):txt.index("Table 11")]
rows10 = {}
for m in re.finditer(r"^\s*((?:tO|tC|rC|tI|tD|rD)-(?:\d+|F))\s+([\d.]+)\s+(.+?)\s*$", seg, re.M):
    rows10[m.group(1)] = (float(m.group(2)), m.group(3))


def parse_poly(s):
    s = s.replace(" ", "").replace("−", "-")
    terms = re.findall(r"([+-]?)(\d*)(a(\d*))?", s)
    coeffs = defaultdict(int)
    for sg, c, apart, p in terms:
        if not c and not apart:
            continue
        cv = int(c) if c else 1
        if sg == "-":
            cv = -cv
        pw = (int(p) if p else 1) if apart else 0
        coeffs[pw] += cv
    return dict(coeffs)


def peval(cs, x):
    r = Q(0)
    for p, c in cs.items():
        t = Q(1)
        for _ in range(p):
            t = t * x
        r = r + c * t
    return r


log(f"Hill Table 10 rows parsed from {SRC.name}: {len(rows10)}: {sorted(rows10)}")


def hill_match(typ, a):
    """all Table-10 rows of this type whose printed polynomial vanishes EXACTLY at a and whose printed
    approximate location agrees with a to 1e-10."""
    hits = []
    for name, (approx, ptxt) in rows10.items():
        if not name.startswith(typ + "-"):
            continue
        cs = parse_poly(ptxt)
        if peval(cs, a).iszero() and abs(float(a) - approx) < 1e-10:
            hits.append(name)
    return hits


# ---------------- shells ----------------
S = mat([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
# is the x<->y swap a legitimate frame map from the Galois-conjugate action to Hill's I_h?
Gset = set(grp)
conj_ok = all(key(mm(mm(S, [[x.sig() for x in r] for r in g]), S)) in Gset for g in G)
log(f"x<->y swap S conjugates sigma(I_h) onto Hill's I_h (S sigma(g) S^-1 in I_h for all 120 g): {conj_ok}")
# other choices of frame map differ by an element of the normaliser; check S composed with I_h gives the
# same identification by repeating the identification with S' = R_z(90) (a rotation):
S2 = mat([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
S2inv = mat([[0, 1, 0], [-1, 0, 0], [0, 0, 1]])
conj_ok2 = all(key(mm(mm(S2, [[x.sig() for x in r] for r in g]), S2inv)) in Gset for g in G)
log(f"alternative frame map R_z(90deg) also conjugates sigma(I_h) onto I_h: {conj_ok2}")

shells = defaultdict(list)
for v in itertools.product(range(-2, 3), repeat=6):
    n = sum(t * t for t in v)
    if 1 <= n <= 5:
        shells[n].append(v)
res = {"shells": []}
orbit_store = {}
for n in sorted(shells):
    pts = set(shells[n])
    orbs = []
    while pts:
        v = min(pts)
        o = {tuple(int(t) for t in D @ np.array(v)) for D in D6}
        assert o <= pts
        pts -= o
        orbs.append(sorted(o))
    log(f"\n|v|^2 = {n}: {len(shells[n])} vectors, {len(orbs)} I_h-orbits, sizes {sorted(len(o) for o in orbs)}")
    for o in sorted(orbs, key=lambda o: (len(o), float(sum(float(t) ** 2 for t in xpar(o[0]))))):
        Xp = [xpar(v) for v in o]
        Xq = [mv(S, xperp(v)) for v in o]
        Xq2 = [mv(S2, xperp(v)) for v in o]
        rp = float(sum(float(t) ** 2 for t in Xp[0])) ** 0.5 / CP ** 0.5
        rq = float(sum(float(t) ** 2 for t in xperp(o[0]))) ** 0.5 / CQ ** 0.5
        # projection injective on the orbit?
        inj = len({tuple(map(float, x)) for x in Xp}) == len(o)
        row = {"size": len(o), "rep": list(o[0]), "r_par": rp, "r_perp": rq, "inj": inj}
        for lab, X in (("par", Xp), ("perp", Xq), ("perp_alt", Xq2)):
            typ, a, nin = hill_params(X)
            if typ in ("tI", "tD", "rD"):
                hits = hill_match(typ, a)
                row[lab] = {"type": typ, "a": str(a), "a_float": float(a), "hill": hits, "n_in_chamber": nin}
            elif a is None:
                row[lab] = {"type": typ, "hill": [zero_dof_name(X)], "n_in_chamber": nin}
            else:
                row[lab] = {"type": typ, "a": str(a), "hill": [], "n_in_chamber": nin}
        res["shells"].append({"norm": n, **row})
        orbit_store[(n, tuple(o[0]))] = o

        def show(d):
            s = d["type"]
            if "a_float" in d:
                s += f"(a={d['a']}~{d['a_float']:.6f})"
            return s + f" -> {d['hill'] or 'NOT in Table 10'}"
        log(f"  size {len(o):3d} rep {list(o[0])}  r_par {rp:.4f} r_perp {rq:.4f} r^2 sum {rp*rp+rq*rq:.4f} inj {inj}")
        log(f"      E_par : {show(row['par'])}")
        log(f"      E_perp: {show(row['perp'])}   (alt frame map R_z90: {show(row['perp_alt'])})")

# ---------------- secondary: numerical set equality with item1's rebuilt Hill orbits ----------------
log("\nsecondary cross-check: numerical set equality with item1_facetings.build_orbit(type, a_refined)")
sys.path.insert(0, str(NOBLE))
import item1_facetings as IF  # noqa: E402  (read-only)
B = {r["orbit"]: r for r in IF.parse_appendix_b()}
setcheck = {}
for rec in res["shells"]:
    for lab in ("par", "perp"):
        d = rec[lab]
        if d.get("hill") and d["type"] in ("tI", "tD", "rD") and len(d["hill"]) == 1:
            nm = d["hill"][0]
            Xh, _ = IF.build_orbit(nm.split("-")[0], B[nm]["a_refined"], B[nm].get("b_refined"))
            o = orbit_store[(rec["norm"], tuple(rec["rep"]))]
            if lab == "par":
                Y = np.array([[float(t) for t in xpar(v)] for v in o])
            else:
                Y = np.array([[float(t) for t in mv(S, xperp(v))] for v in o])
            Y /= np.linalg.norm(Y, axis=1, keepdims=True)
            Dm = np.linalg.norm(Y[:, None, :] - Xh[None, :, :], axis=2)
            err = max(Dm.min(axis=1).max(), Dm.min(axis=0).max())
            bij = len(set(Dm.argmin(axis=1).tolist())) == len(Y) == len(Xh)
            setcheck[f"{rec['norm']}:{rec['rep']}:{lab}"] = (nm, float(err), bij)
            log(f"  |v|^2={rec['norm']} rep {rec['rep']} {lab:4s}: {nm:5s} Hausdorff err {err:.2e}, bijection {bij}")
res["setcheck"] = setcheck

# ---------------- structural reason for the swap: Galois-swapping signed permutations ----------------
log("\nGalois-swapping signed permutations T of Z^6 (UPAR T UPERP^T orthogonal & UPERP T UPAR^T orthogonal):")
AP = np.array([[float(AX[i][r]) for i in range(6)] for r in range(3)])
AQ = np.array([[float(AX[i][r].sig()) for i in range(6)] for r in range(3)])
UP, UQ = AP / CP ** 0.5, AQ / CQ ** 0.5
Ts = []
for perm in itertools.permutations(range(6)):
    for signs in itertools.product((1, -1), repeat=6):
        T = np.zeros((6, 6))
        for i, (p, s) in enumerate(zip(perm, signs)):
            T[p, i] = s
        M1 = UP @ T @ UQ.T
        if np.allclose(M1 @ M1.T, np.eye(3), atol=1e-9):
            Ts.append(T)
log(f"  count: {len(Ts)}")
T = Ts[0]
pairs = []
for (n, rep), o in orbit_store.items():
    img = {tuple(int(round(t)) for t in T @ np.array(v)) for v in o}
    for (n2, rep2), o2 in orbit_store.items():
        if set(o2) == img:
            pairs.append(((n, list(rep)), (n2, list(rep2))))
log("  T maps orbits (norm, rep) -> (norm, rep):")
for a, b in pairs:
    if a[0] in (2, 3, 5):
        log(f"    {a} -> {b}")
res["galois_swap_count"] = len(Ts)
res["galois_swap_pairs"] = pairs

# ---------------- which Hill 60-point I_h orbits in Q(phi) are NOT reached within |v|^2 <= 5 ----------------
qphi_rows = [nm for nm, (ap, pt) in rows10.items() if nm[:2] in ("tI", "tD", "rD") and not nm.endswith("F")
             and max(parse_poly(pt)) <= 2]
reached = sorted({h for rec in res["shells"] for lab in ("par",) for h in rec[lab].get("hill") or [] if h})
log(f"\nHill tI/tD/rD orbits with minimal polynomial of degree <= 2: {sorted(qphi_rows)}")
log(f"  reached as E_par images within |v|^2 <= 5: {reached}")
res["qphi_1dof_rows"] = sorted(qphi_rows)
res["reached"] = reached

LOG.write_text("\n".join(_log) + "\n", encoding="utf-8")
OUT.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")

# ---------------- are some of the matched 'noble' orbits simply Archimedean vertex sets? ----------------
# Hill's V(a,b,c) = point at distances a, b, c from mirrors 1, 2, 3; a uniform (Wythoff) point is EQUIDISTANT from its
# active mirrors, so tD(a=1) = V(1,0,1), rD(a=1) = V(1,1,0), tI(a=1) = V(0,1,1) are the Archimedean truncated
# dodecahedron, rhombicosidodecahedron and truncated icosahedron.  Independent check: exact set equality (up to
# scale) with the textbook coordinates (same frame: icosahedron = cyclic(0, +-1, +-phi)), and nearest-neighbour counts.
log("\nArchimedean check (exact, textbook coordinates, cyclic permutations with all sign changes):")


def cyc_signed(gens):
    out = set()
    for g in gens:
        for k in range(3):
            c = g[k:] + g[:k]
            for sg in itertools.product((1, -1), repeat=3):
                out.add(tuple((s * x) for s, x in zip(sg, c)))
    return out


P2, P3 = PH * PH, PH * PH * PH
ARCH = {
    "rhombicosidodecahedron": cyc_signed([(Q(1), Q(1), P3), (P2, PH, 2 * PH), (2 + PH, Q(0), P2)]),
    "truncated dodecahedron": cyc_signed([(Q(0), PH.inv(), 2 + PH), (PH.inv(), PH, 2 * PH), (PH, Q(2), PH + 1)]),
    "truncated icosahedron": cyc_signed([(Q(0), Q(1), 3 * PH), (Q(1), 2 + PH, 2 * PH), (PH, Q(2), P3)]),
}
ARCH = {k: {tuple((t.a, t.b) for t in p) for p in v} for k, v in ARCH.items()}
# textbook (Wikipedia-style) coordinates come in either of the two icosahedral frames; add the x<->y-swapped copies
ARCH.update({k + " [x<->y frame]": {(p[1], p[0], p[2]) for p in v} for k, v in list(ARCH.items())})
log("  textbook sizes:", {k: len(v) for k, v in ARCH.items()})


def nrm2(x):
    return dot(x, x)


arch_hits = {}
for (n, rep), o in orbit_store.items():
    if len(o) != 60:
        continue
    for lab, fn in (("par", xpar), ("perp", lambda v: mv(S, xperp(v)))):
        X = [fn(v) for v in o]
        r2 = nrm2(X[0])
        for nm, Y in ARCH.items():
            y0 = next(iter(Y))
            y0 = [Q(a, b) for a, b in y0]
            s2 = r2 / nrm2(y0)               # scale^2 in Q(phi); need scale itself: try s = sqrt(s2) in Q(phi)
            # find s in Q(phi) with s^2 = s2 by testing X[0]/y for y in Y
            hit = None
            for yy in Y:
                y = [Q(a, b) for a, b in yy]
                idx = next(i for i in range(3) if not y[i].iszero())
                s = X[0][idx] / y[idx]
                if all((X[0][i] == s * y[i]) for i in range(3)):
                    hit = s
                    break
            if hit is None:
                continue
            Xs = {tuple(((t / hit).a, (t / hit).b) for t in x) for x in X}
            if Xs == Y:
                arch_hits[f"{n}:{list(rep)}:{lab}"] = nm
                break
        Xf = np.array([[float(t) for t in x] for x in X])
        Dm = np.linalg.norm(Xf[:, None] - Xf[None], axis=2)
        np.fill_diagonal(Dm, np.inf)
        mn = Dm.min()
        nnb = int(np.sum(np.abs(Dm[0] - mn) < 1e-9))
        log(f"  |v|^2={n} rep {list(rep)} {lab:4s}: Archimedean set? {arch_hits.get(f'{n}:{list(rep)}:{lab}', 'no')}; "
            f"nearest neighbours per vertex at min distance: {nnb}")
res["archimedean"] = arch_hits
LOG.write_text("\n".join(_log) + "\n", encoding="utf-8")
OUT.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")

# ---------------- the non-Archimedean partners: vertex sets of uniform STAR polyhedra? ----------------
# Coordinates as printed on Wikipedia (fetched 2026-10-03): nonconvex great rhombicosidodecahedron U67 (shares its
# vertex arrangement with the truncated great dodecahedron) and great stellated truncated dodecahedron U66 (shares
# with small icosicosidodecahedron, small ditrigonal dodecicosidodecahedron, small dodecicosahedron).
log("\nuniform star polyhedra check (exact, Wikipedia coordinates, even = cyclic permutations, all signs, both frames):")
iP = PH.inv()
STAR = {
    "nonconvex great rhombicosidodecahedron U67": cyc_signed([(iP * iP, Q(0), 2 - iP), (Q(1), iP * iP * iP, Q(1)),
                                                              (iP, iP * iP, 2 * iP)]),
    "great stellated truncated dodecahedron U66": cyc_signed([(Q(0), PH, 2 - iP), (PH, iP, 2 * iP),
                                                              (iP * iP, iP, Q(2))]),
}
STAR = {k: {tuple((t.a, t.b) for t in p) for p in v} for k, v in STAR.items()}
STAR.update({k + " [x<->y frame]": {(p[1], p[0], p[2]) for p in v} for k, v in list(STAR.items())})
log("  sizes:", {k: len(v) for k, v in STAR.items()})
star_hits = {}
for (n, rep), o in orbit_store.items():
    if len(o) != 60:
        continue
    for lab, fn in (("par", xpar), ("perp", lambda v: mv(S, xperp(v)))):
        X = [fn(v) for v in o]
        for nm, Y in STAR.items():
            hit = None
            for yy in Y:
                y = [Q(a, b) for a, b in yy]
                idx = next(i for i in range(3) if not y[i].iszero())
                s = X[0][idx] / y[idx]
                if all((X[0][i] == s * y[i]) for i in range(3)):
                    hit = s
                    break
            if hit is None:
                continue
            Xs = {tuple(((t / hit).a, (t / hit).b) for t in x) for x in X}
            if Xs == Y:
                star_hits[f"{n}:{list(rep)}:{lab}"] = nm
                break
        if f"{n}:{list(rep)}:{lab}" in star_hits:
            log(f"  |v|^2={n} rep {list(rep)} {lab:4s}: = vertex set of {star_hits[f'{n}:{list(rep)}:{lab}']}")
res["uniform_star"] = star_hits
LOG.write_text("\n".join(_log) + "\n", encoding="utf-8")
OUT.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
