"""module6d.py -- ITEM C of the noble 'approximants' thread: the EXACT icosahedral picture on Z^6 (cut and project).

Thread question: do the lattice Collatz-type maps (digitised rotations, our 'resonance rules') act as a rational-
approximation machine for the noble polyhedra, and is there an EXACT version in a higher-rank lattice?  Z^3 cannot hold
phi (the trace of a 5-fold rotation), so the icosahedral polyhedra only appear there through skew 'pseudo' versions
(lattice_3d.py: the skew pentagram on Jessen's 12 points cyclic(0,+-1,+-2)).  Here the standard rank-6 setting is
built and checked, everything with EXACT arithmetic in Q(phi) (pairs of Fractions a + b phi, phi^2 = phi + 1).

(a) Setup.  e_1..e_6 -> the six 5-fold axes a_i (one vertex of each antipodal pair of the icosahedron
    cyclic(0, +-1, +-phi) = Hill's orbit 'I') in physical space E_par, and -> their Galois conjugates sigma(a_i)
    (phi -> 1 - phi = -1/phi) in E_perp.  Exact checks: A A^T = 2(phi+2) I (tight frame), P_par = A^T A / (2(phi+2))
    symmetric, idempotent, trace 3; P_perp = sigma(P_par); P_par + P_perp = I (so the metric making E_par and E_perp
    orthogonal with the two unit-normalised frames is the standard metric of R^6 -- rounding to Z^6 coordinatewise IS
    nearest-point rounding in that metric); P_par P_perp = 0.  Injectivity of Z^6 -> E_par and density of the image
    (multiplication by phi^3 is an integral unimodular 6x6 matrix: the primitive module is tau^3-self-similar).  The
    icosahedral group: each of Hill's 120 matrices of *532 permutes the 12 vertices, giving a 6x6 signed permutation
    D(g); D(g) is verified EXACTLY (g = A D A^T / 2(phi+2) in Q(phi), g A = A D, g g^T = I), closure (order 120,
    rotations a subgroup of order 60), D(-1) = -I_6, characters (trace D = tr g + sigma(tr g)).  Extra: all 46080
    signed permutations of Z^6 are scanned for those preserving E_par (expected exactly I_h) and those exchanging
    E_par <-> E_perp (Galois-swapping lattice automorphisms).
(b) Exactness.  Lifts: x in Q(phi)^3 has a unique preimage in Q^6 (v_i = Tr_{Q(phi)/Q}((a_i . x)/2(phi+2))), scaled to
    a primitive integer vector; the full set of lifts of the ray R x is the rank-2 lattice Z^6 cap span(v, Phi v),
    Gauss-reduced to the minimal-6D-norm lift.  (i) Shells of Z^6 of norm 1..5 split into I_h-orbits, identified
    (E_par AND E_perp image) against Hill's 105 vertex orbits (rebuilt by item1_facetings.build_orbit, imported
    read-only).  (ii) Field of definition of all 105 Hill vertex orbits (generating point recomputed at 60 digits,
    coordinate ratios tested with PSLQ against Q, Q(sqrt5), Q(sqrt2)).  (iii) For every Hill polyhedron on a
    Q(phi)-orbit: exact lift of the whole vertex set, the subgroup G6 = I_h cap S(V) acting on Z^6, whether V is ONE
    G6-orbit, the minimal 6D norm, whether the generating face F is an EXACT cycle of some D(g) (g in I_h), whether
    G6(F) reproduces P (Hill's G(F) inside the lattice), and the Galois image sigma(P) (the same lattice points
    projected to E_perp) identified in Hill's census (an involution on the Q(phi)-noble polyhedra; for the regular
    ones it is the classical pentagon <-> pentagram correspondence).
(c) Digitised NON-icosahedral rotations of the module.  R in SO(3, Q(phi)) from a quaternion with Z[phi]
    coefficients acts on Q(phi)^3 = Q^6 as B = A^-1 (R (+) sigma(R)) A, a RATIONAL orthogonal 6x6 matrix (checked
    exactly; B = D(g) for g in I).  F(v) = round(B v) (coordinatewise, half away from zero = nearest point in the
    E_par (+) E_perp metric; ties counted).  F commutes with D(h) for h in the centraliser of R in I_h (checked on the
    window).  All starts in the window |v_i| <= 3 (117,649 points): functional graph, cycles, periods, exact cycles
    (F = B on the cycle), regular-polygon test of the E_par and E_perp projections, winding numbers about the axis in
    both spaces vs round(e theta), holonomy in the centraliser (e = e_q ord(h)), and the rounding error split
    |P_par err|^2 vs |P_perp err|^2.
(d) The approximant ladder.  E^(n) = row space of A^(n) (phi -> F_{n+1}/F_n, scaled: columns cyclic(0, +-F_n,
    +-F_{n+1})) is a RATIONAL 3-space in R^6 (the standard periodic-approximant construction of quasicrystal
    theory).  Checks: tight frame for every n; the tilted projection of +-e_i is exactly cyclic(0,+-F_n,+-F_{n+1});
    principal angle between E^(n) and E_par; index of A^(n) Z^6 in Z^3; which D(g) extend to linear maps / isometries
    of E^(n) (expected T_h only) although all 120 act on the 12 tilted points by the same signed permutations.  Link
    to lattice_3d: the digital 5-cycle of f_q, q = (2,4,3,0) / (2,5,4,0), on V_2 is identified with an exact 6D cycle
    of D(g) and its tilted projections for n = 2..12 converge to the planar regular pentagram (planarity defect law).
    (The f_q search along the ladder is item B, dynamics_ladder.py -- not duplicated here.)

Prior art (searched 2026-10-03; nothing here is claimed as new unless the log says otherwise):
  * Z^6 / cut-and-project icosahedral tilings: Duneau & Katz, PRL 54 (1985) 2688; approximants: Elser & Henley,
    PRL 55 (1985) 2883; review Goldman & Kelton, Rev. Mod. Phys. 65 (1993) 213.  P/F/B icosahedral modules and the
    tau^3 self-similarity of the primitive one: standard (e.g. Baake-Grimm, 'Aperiodic Order').
  * Icosahedral polyhedra as projections of Z^6 / D6 orbits: Koca et al., arXiv:2003.13449; crystallographic embeddings
    of H3: arXiv:1411.2115; Baez 'Icosidodecahedron from D6' (Visual Insight 2015).
  * Galois conjugation sqrt5 -> -sqrt5 pairing icosahedron <-> great icosahedron, dodecahedron <-> great stellated
    dodecahedron, great dodecahedron <-> small stellated dodecahedron: Conway-Burgiel-Goodman-Strauss 'The Symmetries
    of Things' (2008); Baez blog 'From Pentagons to Pentagrams' (2026-05-29).
  * Discretised rotations with quadratic-irrational cosines embedded in higher-dimensional tori: Kouptsov, Lowenstein &
    Vivaldi, Nonlinearity 15 (2002) 1795; Lowenstein-Hatjispyros-Vivaldi Chaos 7 (1997).
Nothing here is about the Collatz conjecture or RH.

Outputs (this directory): module6d.log, module6d.json, module6d.png
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/module6d.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
NOBLE = HERE.parent
sys.path.insert(0, str(NOBLE))
import item1_facetings as IF  # noqa: E402  (read-only reuse: Hill's orbits, groups, polyhedron test)

LOG = HERE / "module6d.log"
OUT = HERE / "module6d.json"
FIG = HERE / "module6d.png"
_log: list[str] = []
T0 = time.time()


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.append(s)


PHI = (1 + 5 ** 0.5) / 2
RES: dict = {}


# =====================================================================================================
# exact arithmetic in Q(phi)
# =====================================================================================================
class QF:
    """a + b*phi with a, b Fractions; phi^2 = phi + 1; sigma: phi -> 1 - phi."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    @staticmethod
    def c(x):
        return x if isinstance(x, QF) else QF(x, 0)

    def __add__(self, o):
        o = QF.c(o)
        return QF(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return QF(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-QF.c(o))

    def __rsub__(self, o):
        return QF.c(o) - self

    def __mul__(self, o):
        o = QF.c(o)
        a, b, c, d = self.a, self.b, o.a, o.b
        return QF(a * c + b * d, a * d + b * c + b * d)

    __rmul__ = __mul__

    def conj(self):
        return QF(self.a + self.b, -self.b)

    def norm(self):
        return self.a * self.a + self.a * self.b - self.b * self.b

    def inv(self):
        n = self.norm()
        c = self.conj()
        return QF(c.a / n, c.b / n)

    def __truediv__(self, o):
        return self * QF.c(o).inv()

    def __rtruediv__(self, o):
        return QF.c(o) * self.inv()

    def tr(self):
        return 2 * self.a + self.b

    def __float__(self):
        return float(self.a) + float(self.b) * PHI

    def __eq__(self, o):
        o = QF.c(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def iszero(self):
        return self.a == 0 and self.b == 0

    def __repr__(self):
        if self.b == 0:
            return str(self.a)
        if self.a == 0:
            return f"{self.b}*phi"
        return f"({self.a}{'+' if self.b > 0 else '-'}{abs(self.b)}*phi)"


PH = QF(0, 1)
ZERO = QF(0)
ONE = QF(1)


def qv(t):
    return [QF.c(x) for x in t]


def qdot(u, v):
    s = QF(0)
    for x, y in zip(u, v):
        s = s + x * y
    return s


def qmatvec(M, v):
    return [qdot(r, v) for r in M]


def qmatmul(A, B):
    Bt = list(zip(*B))
    return [[qdot(r, c) for c in Bt] for r in A]


def qconjM(M):
    return [[x.conj() for x in r] for r in M]


def qf_arr(M):
    return np.array([[float(x) for x in r] for r in M])


def frac_lcm(xs):
    return reduce(lambda a, b: a * b // math.gcd(a, b), [Fraction(x).denominator for x in xs], 1)


# =====================================================================================================
# (a) setup
# =====================================================================================================
AXES = [qv(t) for t in [(0, 1, PH), (0, -1, PH), (PH, 0, 1), (-PH, 0, 1), (1, PH, 0), (-1, PH, 0)]]
A_PAR = [[AXES[i][r] for i in range(6)] for r in range(3)]          # 3 x 6, columns a_i
A_PERP = qconjM(A_PAR)
C_PAR = 2 * QF(2, 1)                                                 # 2 (phi + 2) = 2 |a_i|^2
APAR_F = qf_arr(A_PAR)
APERP_F = qf_arr(A_PERP)
UPAR = APAR_F / math.sqrt(float(C_PAR))                              # orthonormal coordinates on E_par
UPERP = APERP_F / math.sqrt(float(C_PAR.conj()))
U6 = np.vstack([UPAR, UPERP])
SWAP = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 1]], float)           # conjugates sigma(I_h) to Hill's I_h frame


def xpar(V):
    return np.asarray(V, float) @ UPAR.T


def xperp(V):
    return np.asarray(V, float) @ UPERP.T


def lift(x):
    """x in Q(phi)^3 (list of QF) -> primitive integer 6-vector v with A_par v = lam x, lam in Q_{>0}."""
    v = [(qdot(AXES[i], x) / C_PAR).tr() for i in range(6)]
    den = frac_lcm(v)
    num = [int(t * den) for t in v]
    g = reduce(math.gcd, [abs(t) for t in num])
    w = tuple(t // g for t in num)
    lam = Fraction(den, g)                                           # A_par w = lam * x
    chk = qmatvec(A_PAR, list(w))
    assert all(c == xi * lam for c, xi in zip(chk, x)), "lift failed"
    return w


def section_a():
    log("=" * 100)
    log("(a) SETUP: Z^6 -> E_par (+) E_perp, icosahedral group as signed permutations")
    log("=" * 100)
    out = {}
    G = qmatmul(A_PAR, [list(r) for r in zip(*A_PAR)])
    tight = all(G[i][j] == (C_PAR if i == j else ZERO) for i in range(3) for j in range(3))
    Gp = qmatmul(A_PERP, [list(r) for r in zip(*A_PERP)])
    tight_p = all(Gp[i][j] == (C_PAR.conj() if i == j else ZERO) for i in range(3) for j in range(3))
    cross = qmatmul(A_PAR, [list(r) for r in zip(*A_PERP)])
    orth = all(c.iszero() for r in cross for c in r)
    log(f"  axes a_i (columns): {[[str(c) for c in a] for a in AXES]}")
    log(f"  A_par A_par^T = 2(phi+2) I exactly: {tight};  A_perp A_perp^T = 2(3-phi) I: {tight_p};  "
        f"A_par A_perp^T = 0: {orth}")
    P = [[qdot(AXES[i], AXES[j]) / C_PAR for j in range(6)] for i in range(6)]
    Pp = qconjM(P)
    sym = all(P[i][j] == P[j][i] for i in range(6) for j in range(6))
    P2 = qmatmul(P, P)
    idem = all(P2[i][j] == P[i][j] for i in range(6) for j in range(6))
    trP = reduce(lambda s, i: s + P[i][i], range(6), QF(0))
    sumI = all((P[i][j] + Pp[i][j]) == (ONE if i == j else ZERO) for i in range(6) for j in range(6))
    PPp = qmatmul(P, Pp)
    ortho = all(x.iszero() for r in PPp for x in r)
    offd = sorted({str(P[i][j]) for i in range(6) for j in range(6) if i != j})
    log(f"  P_par symmetric {sym}, idempotent {idem}, trace {trP} (=> rank 3); diag {P[0][0]}, off-diagonal values "
        f"{offd} (= +-1/(2 sqrt5): sqrt5 = 2phi-1)")
    log(f"  P_perp = sigma(P_par);  P_par + P_perp = I exactly: {sumI};  P_par P_perp = 0: {ortho}")
    log(f"  => with unit-normalised frames the E_par (+) E_perp metric is the standard metric of R^6 (c = 1 after "
        f"normalisation; c = 2 for the raw unit columns): U6 U6^T = I numerically, err "
        f"{np.abs(U6 @ U6.T - np.eye(6)).max():.1e}")
    A6 = np.vstack([APAR_F, APERP_F])
    log(f"  det[A_par; A_perp] = {np.linalg.det(A6):.6f} != 0  => A_par v = 0 with v in Q^6 forces A_perp v = "
        f"sigma(A_par v) = 0 => v = 0: Z^6 -> E_par is injective")
    out.update(tight=tight, tight_perp=tight_p, par_perp_orth=orth, P_symmetric=sym, P_idempotent=idem,
               P_trace=str(trP), P_par_plus_P_perp_is_I=sumI, P_par_P_perp_zero=ortho, P_offdiag=offd)
    # multiplication by phi
    PHI6 = [[(qdot(AXES[i], [PH * c for c in AXES[j]]) / C_PAR).tr() for j in range(6)] for i in range(6)]
    PHI6n = np.array([[float(x) for x in r] for r in PHI6])
    ok = np.allclose(APAR_F @ PHI6n, PHI * APAR_F) and np.allclose(APERP_F @ PHI6n, (1 - PHI) * APERP_F)
    pw = {}
    Mf = [[Fraction(int(i == j)) for j in range(6)] for i in range(6)]
    for k in (1, 2, 3):
        Mf = [[sum(Mf[i][l] * PHI6[l][j] for l in range(6)) for j in range(6)] for i in range(6)]
        pw[k] = all(x.denominator == 1 for r in Mf for x in r)
    PHI3 = np.array([[int(x) for x in r] for r in Mf], dtype=np.int64)
    det3 = round(np.linalg.det(PHI3.astype(float)))
    log(f"  Phi (= multiplication by phi on Q^6): A_par Phi = phi A_par, A_perp Phi = phi' A_perp: {ok}; "
        f"integral powers Phi^k? {pw}  (Phi^3 integral, det {det3}: unimodular)")
    log(f"    entries of Phi: {sorted({str(x) for r in PHI6 for x in r})}  (Phi = (I + S)/2, S the +-1 Seidel matrix)")
    inv3 = np.round(np.linalg.inv(PHI3.astype(float))).astype(np.int64)
    assert (inv3 @ PHI3 == np.eye(6, dtype=np.int64)).all()
    v = np.zeros(6, dtype=np.int64)
    v[0] = 1
    dens = []
    for k in range(1, 7):
        v = inv3 @ v
        dens.append((k, int(np.abs(v).max()), float(np.linalg.norm(xpar(v))), float(np.linalg.norm(xperp(v)))))
    log("  density: v_k = Phi^(-3k) e_1 in Z^6 has |x_par| = phi^(-3k)|x_par(e_1)| -> 0 (while |x_perp| grows):")
    for k, mx, a, b in dens:
        log(f"    k={k}: max|coord| {mx:6d}  |x_par| {a:.3e}  |x_perp| {b:.3e}")
    out["phi_matrix_integral_powers"] = pw
    out["phi3_det"] = det3
    out["density_sequence"] = dens
    return out, PHI6


def build_group():
    """D(g) for Hill's 120 matrices of *532, verified exactly."""
    elems = []
    AF = APAR_F
    for g in IF.GROUPS["*532"]:
        D = np.zeros((6, 6), dtype=np.int64)
        for i in range(6):
            y = g @ AF[:, i]
            hit = None
            for j in range(6):
                for s in (1, -1):
                    if np.allclose(y, s * AF[:, j], atol=1e-9):
                        hit = (j, s)
            assert hit is not None
            D[hit[0], i] = hit[1]
        AD = [[sum((A_PAR[r][k] * int(D[k, c]) for k in range(6)), QF(0)) for c in range(6)] for r in range(3)]
        gx = [[qdot(AD[r], A_PAR[s]) / C_PAR for s in range(3)] for r in range(3)]
        assert np.allclose(qf_arr(gx), g, atol=1e-9)
        gA = qmatmul(gx, A_PAR)
        assert all(gA[r][c] == AD[r][c] for r in range(3) for c in range(6))
        ggT = qmatmul(gx, [list(r) for r in zip(*gx)])
        assert all(ggT[r][c] == (ONE if r == c else ZERO) for r in range(3) for c in range(3))
        det = round(float(np.linalg.det(g)))
        tr = gx[0][0] + gx[1][1] + gx[2][2]
        elems.append({"D": D, "g": g, "gx": gx, "det": det, "tr": tr})
    keys = {tuple(e["D"].ravel()) for e in elems}
    assert len(keys) == 120
    closed = all(tuple((a["D"] @ b["D"]).ravel()) in keys for a in elems for b in elems)
    for e in elems:
        t = e["tr"] * e["det"]                                       # trace of the rotation part (+-g)
        kind = {str(QF(3)): "E", str(QF(-1)): "C2", str(QF(0)): "C3", str(PH): "C5", str(ONE - PH): "C5^2"}[str(t)]
        if e["det"] < 0:
            kind = {"E": "-E(inversion)", "C2": "mirror", "C3": "S6(-C3)", "C5": "S10(-C5)",
                    "C5^2": "S10^3(-C5^2)"}[kind]
        e["kind"] = kind
        M = e["D"]
        o, P = 1, M.copy()
        while not (P == np.eye(6, dtype=np.int64)).all():
            P = P @ M
            o += 1
        e["order"] = o
        e["tr6"] = int(np.trace(M))
        g3 = e["g"]
        e["Th"] = bool(IF.is_signed_perm(g3) and IF.perm_parity_even(g3))
        e["T"] = e["Th"] and e["det"] > 0
    return elems, closed


# =====================================================================================================
# (b) exactness
# =====================================================================================================
def hill_orbits():
    B = IF.parse_appendix_b()
    jobs = [(ot, ot, None, None, None) for ot in ("T", "O", "C", "CO", "I", "ID", "D")]
    for r in B:
        if r["orbit"].endswith("-F"):
            continue
        jobs.append((r["orbit"], r["orbit"].split("-")[0], r["a_refined"], r.get("b_refined"), r))
    lib = {}
    for name, ot, a, b, r in jobs:
        X, p = IF.build_orbit(ot, a, b)
        lib[name] = {"otype": ot, "a": a, "b": b, "row": r, "X": X}
    return lib


def identify_orbit(lib, x, n=None):
    """Hill orbit containing the unit vector x (and of size n if given)."""
    x = x / np.linalg.norm(x)
    for name, d in lib.items():
        if n is not None and len(d["X"]) != n:
            continue
        if np.min(np.linalg.norm(d["X"] - x, axis=1)) < 1e-8:
            return name
    return None


def mp_refl(gname, phi):
    R = []
    for r in IF.REFL[gname]:
        if gname == "*532" and not np.allclose(r, np.round(r)):
            R.append(mp.matrix([[1 - phi, -phi, 1], [-phi, 1, phi - 1], [1, phi - 1, phi]]) * mp.mpf("0.5"))
        else:
            R.append(mp.matrix([[int(round(x)) for x in row] for row in r]))
    return R


def generating_point_mp(otype, a, b):
    gname, pat, chiral = IF.ORBIT_TYPES[otype]
    phi = (1 + mp.sqrt(5)) / 2
    Nf = IF.chamber_normals(IF.REFL[gname])
    rows = []
    for r, nf in zip(mp_refl(gname, phi), Nf):
        P = (mp.eye(3) - r) / 2
        i = int(np.argmax([float(P[k, k]) for k in range(3)]))
        n = [P[k, i] / mp.sqrt(P[i, i]) for k in range(3)]
        if sum(float(n[k]) * nf[k] for k in range(3)) < 0:
            n = [-t for t in n]
        rows.append(n)
    vals = [{"0": mp.mpf(0), "1": mp.mpf(1), "a": a, "b": b}[x] if isinstance(x, str) else mp.mpf(x) for x in pat]
    p = mp.lu_solve(mp.matrix(rows), mp.matrix(vals))
    pf = np.array([float(p[k]) for k in range(3)])
    pf_ref = IF.generating_point(gname, *[float(v) for v in vals])
    assert np.allclose(pf, pf_ref, atol=1e-9), (otype, pf, pf_ref)
    return p


def refine(r, key):
    cs = r[f"{key}_poly"]
    return mp.findroot(lambda x: IF.peval(cs, x), mp.mpf(r[f"{key}_refined_str"]))


def in_field(x, d):
    """integer relation c0 x + c1 + c2 sqrt(d) = 0 with c0 != 0, or None."""
    if abs(x) < mp.mpf(10) ** (-50):
        return (1, 0, 0)
    rel = mp.pslq([x, 1, mp.sqrt(d)], maxcoeff=10 ** 7, maxsteps=10 ** 6)
    if rel is None or rel[0] == 0:
        return None
    if abs(rel[0] * x + rel[1] + rel[2] * mp.sqrt(d)) > mp.mpf(10) ** (-45):
        return None
    return tuple(int(t) for t in rel)


def field_of_orbit(d):
    mp.mp.dps = 60
    r = d["row"]
    a = refine(r, "a") if r is not None else None
    b = refine(r, "b") if (r is not None and "b_poly" in r) else None
    p = generating_point_mp(d["otype"], a, b)
    coords = [p[k] for k in range(3)]
    piv = max(range(3), key=lambda k: abs(coords[k]))
    ratios = [c / coords[piv] for c in coords]
    res = {}
    for dd in (5, 2):
        rels = [in_field(t, dd) for t in ratios]
        res[dd] = rels if all(x is not None for x in rels) else None
    rational = res[5] is not None and all(rel[2] == 0 for rel in res[5])
    if rational:
        field = "Q"
    elif res[5] is not None:
        field = "Q(sqrt5)"
    elif res[2] is not None:
        field = "Q(sqrt2)"
    else:
        field = "other"
    if IF.ORBIT_TYPES[d["otype"]][0] == "*532":
        # the icosahedral group has entries in Q(phi): the ORBIT field is Q(phi)(generating point)
        field = {"Q": "Q(sqrt5)", "Q(sqrt5)": "Q(sqrt5)", "Q(sqrt2)": "other", "other": "other"}[field]
    x0 = None
    if res[5] is not None:
        # c0 x + c1 + c2 sqrt5 = 0,  sqrt5 = 2 phi - 1  =>  x = -(c1 - c2 + 2 c2 phi) / c0
        x0 = [QF(Fraction(-(c1 - c2), c0), Fraction(-2 * c2, c0)) for (c0, c1, c2) in res[5]]
        assert all(abs(float(x0[k]) - float(ratios[k])) < 1e-12 for k in range(3))
    mp.mp.dps = 15
    return field, x0


def saturate2(w1, w2):
    B = [list(w1), list(w2)]
    while True:
        minors = [B[0][i] * B[1][j] - B[0][j] * B[1][i] for i in range(6) for j in range(i + 1, 6)]
        g = reduce(math.gcd, [abs(m) for m in minors])
        if g == 1:
            return B
        p = next(q for q in range(2, g + 1) if g % q == 0)
        done = False
        for x in range(p):
            for y in range(p):
                if (x, y) == (0, 0):
                    continue
                c = [x * B[0][k] + y * B[1][k] for k in range(6)]
                if all(ck % p == 0 for ck in c):
                    nv = [ck // p for ck in c]
                    if y % p:
                        B[1] = nv
                    else:
                        B[0] = nv
                    done = True
                    break
            if done:
                break
        assert done


def gauss_reduce(u, v):
    def dot(x, y):
        return sum(a * b for a, b in zip(x, y))
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        m = round(Fraction(dot(u, v), dot(u, u)))
        if m == 0:
            return u, v
        v = [b - m * a for a, b in zip(u, v)]


def min_lift(v0, PHI6):
    w2 = [sum(PHI6[i][j] * v0[j] for j in range(6)) for i in range(6)]
    den = frac_lcm(w2)
    w2 = [int(t * den) for t in w2]
    u, v = gauss_reduce(*saturate2(v0, w2))
    n_u = sum(t * t for t in u)
    xu = qmatvec(A_PAR, list(u))
    x0 = qmatvec(A_PAR, list(v0))
    mu = qdot(xu, x0) / qdot(x0, x0)
    return tuple(u), n_u, mu, tuple(v), sum(t * t for t in v)


def face_key(faces, perms):
    return min(tuple(sorted(IF.canon(tuple(pm[list(f)].tolist())) for f in faces)) for pm in perms)


def vertex_figure_winding(X, faces):
    vf = defaultdict(list)
    for f in faces:
        if 0 in f:
            i = f.index(0)
            u, w = f[i - 1], f[(i + 1) % len(f)]
            vf[u].append(w)
            vf[w].append(u)
    start = next(iter(vf))
    cyc, prev = [start], None
    while True:
        nb = [y for y in vf[cyc[-1]] if y != prev]
        nxt = nb[0]
        if nxt == start or len(cyc) > len(vf):
            break
        prev = cyc[-1]
        cyc.append(nxt)
    ax = X[0] / np.linalg.norm(X[0])
    e1 = np.cross(ax, [1, 0, 0] if abs(ax[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(ax, e1)
    ang = [math.atan2(X[k] @ e2, X[k] @ e1) for k in cyc]
    tot = sum(((ang[(i + 1) % len(ang)] - ang[i] + math.pi) % (2 * math.pi)) - math.pi for i in range(len(ang)))
    return len(cyc), abs(round(tot / (2 * math.pi)))


REGULAR_NAMES = {(3, 1, 3, 1): "tetrahedron {3,3}", (3, 1, 4, 1): "octahedron {3,4}", (4, 1, 3, 1): "cube {4,3}",
                 (3, 1, 5, 1): "icosahedron {3,5}", (5, 1, 3, 1): "dodecahedron {5,3}",
                 (5, 2, 5, 1): "small stellated dodecahedron {5/2,5}", (5, 1, 5, 2): "great dodecahedron {5,5/2}",
                 (5, 2, 3, 1): "great stellated dodecahedron {5/2,3}", (3, 1, 5, 2): "great icosahedron {3,5/2}"}


def section_b(lib, elems, PHI6, poly_json):
    log("\n" + "=" * 100)
    log("(b) EXACTNESS: lattice orbits of Z^6 projecting to icosahedral / noble vertex sets")
    log("=" * 100)
    out = {}
    Dall = [e["D"] for e in elems]
    # ---------------- (i) shells
    log("  (i) shells of Z^6, |v|^2 = 1..5, split into I_h-orbits; E_par and E_perp images identified in Hill's list")
    rng = range(-2, 3)
    shells = defaultdict(list)
    for v in itertools.product(rng, repeat=6):
        n = sum(t * t for t in v)
        if 1 <= n <= 5:
            shells[n].append(v)
    shell_out = []
    for n in sorted(shells):
        pts = set(shells[n])
        orbits = []
        while pts:
            v = next(iter(pts))
            orb = {tuple(int(t) for t in D @ np.array(v)) for D in Dall}
            pts -= orb
            orbits.append(sorted(orb))
        rows = []
        for orb in sorted(orbits, key=lambda o: (len(o), np.linalg.norm(xpar(o[0])))):
            v = np.array(orb[0])
            rp, rq = float(np.linalg.norm(xpar(v))), float(np.linalg.norm(xperp(v)))
            name_par = identify_orbit(lib, xpar(v), len(orb))
            name_perp = identify_orbit(lib, SWAP @ xperp(v), len(orb))
            rows.append({"size": len(orb), "rep": list(map(int, v)), "r_par": rp, "r_perp": rq,
                         "E_par": name_par, "E_perp": name_perp})
        tally = Counter(r["size"] for r in rows)
        log(f"    |v|^2 = {n}: {len(shells[n])} vectors = {len(rows)} I_h-orbits, sizes {dict(sorted(tally.items()))}")
        for r in rows:
            if r["E_par"] or r["E_perp"] or r["size"] <= 30:
                log(f"       size {r['size']:3d} rep {r['rep']}  r_par {r['r_par']:.4f} r_perp {r['r_perp']:.4f}  "
                    f"E_par: {r['E_par'] or '-'}   E_perp: {r['E_perp'] or '-'}")
        nn = sum(1 for r in rows if not r["E_par"])
        if nn:
            log(f"       ({nn} orbits whose E_par image is not one of Hill's 105 noble vertex orbits)")
        shell_out.append({"norm": n, "n_vectors": len(shells[n]), "orbits": rows})
    out["shells"] = shell_out

    # ---------------- (ii) fields of definition of all 105 orbits
    log("\n  (ii) field of definition of Hill's 105 vertex orbits (coordinate ratios, PSLQ at 60 digits)")
    fields, x0s = {}, {}
    for name, d in lib.items():
        f, x0 = field_of_orbit(d)
        fields[name] = f
        if x0 is not None:
            x0s[name] = x0

    def fam(nm):
        g = IF.ORBIT_TYPES[lib[nm]["otype"]][0]
        return {"*532": "ico", "*332": "tet", "*432": "oct"}[g]
    tally = Counter((fam(nm), f) for nm, f in fields.items())
    log(f"    (family, field): count  {dict(sorted(tally.items()))}")
    qphi = [nm for nm in lib if nm in x0s]
    log(f"    orbits with coordinates in Q(phi) (incl. Q): {len(qphi)}: {qphi}")
    for nm in qphi:
        log(f"      {nm:6s} generating point (scaled) = {[str(t) for t in x0s[nm]]}")
    out["fields"] = fields

    # ---------------- (iii) lifts + polyhedra
    log("\n  (iii) every Hill polyhedron on a Q(phi)-orbit: lift, single orbit?, 6D norm, face = exact cycle?, "
        "G6(F) = P?, Galois image sigma(P)")
    poly_rows = []
    cache = {}

    def hill_polys(name):
        if name in cache:
            return cache[name]
        X = lib[name]["X"]
        mats, perms = IF.point_symmetry_group(X)
        cands = IF.candidate_groups(mats, perms, len(X))
        polys = []
        for rec in poly_json.get(name, []):
            idx, P = cands[rec["generated_by"]]
            res, why = IF.test_polyhedron(tuple(rec["generating_face_vertices"]), P, X)
            assert res is not None, (name, why)
            polys.append({"rec": rec, "faces": res["faces"], "key": face_key(res["faces"], perms)})
        cache[name] = (X, mats, perms, polys)
        return cache[name]

    def exact_orbit(x0, mats):
        pts = {}
        for gx in mats:
            y = qmatvec(gx, x0)
            pts[tuple(y)] = np.array([float(t) for t in y])
        return list(pts.keys()), np.array(list(pts.values()))

    SP = []
    for pm in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            SP.append([[QF(sg[r]) if pm[r] == c else ZERO for c in range(3)] for r in range(3)])
    n_single = n_cycle = n_G6 = 0
    regular_found = {}
    for name in qphi:
        X, mats, perms, polys = hill_polys(name)
        x0 = x0s[name]
        chiral = IF.ORBIT_TYPES[lib[name]["otype"]][2]
        if fam(name) == "ico":
            G3 = [e["gx"] for e in elems if (e["det"] > 0 or not chiral)]
        elif fam(name) == "tet":
            G3 = [m for m in SP if sum(1 for r in m for t in r if t == QF(-1)) % 2 == 0]   # T_d (*332)
        else:
            G3 = [m for m in SP if (not chiral or round(np.linalg.det(qf_arr(m))) == 1)]
        keys, Yf = exact_orbit(x0, G3)
        Yu = Yf / np.linalg.norm(Yf[0])
        perm = IF.match_perm(X, Yu)
        assert perm is not None and len(Yu) == len(X), f"exact orbit of {name} does not match Hill's"
        L = [lift(list(keys[perm[k]])) for k in range(len(X))]          # lattice point of Hill vertex k
        Larr = np.array(L, dtype=np.int64)
        norms = sorted({int((v * v).sum()) for v in Larr})
        Lset = {tuple(v) for v in L}
        G6 = [i for i, e in enumerate(elems) if all(tuple(int(t) for t in e["D"] @ v) in Lset for v in Larr)]
        orb0 = {tuple(int(t) for t in elems[i]["D"] @ Larr[0]) for i in G6}
        single = orb0 == Lset
        n_orbits, rest = 0, set(Lset)
        while rest:
            v = np.array(next(iter(rest)))
            rest -= {tuple(int(t) for t in elems[i]["D"] @ v) for i in G6}
            n_orbits += 1
        u, n_u, mu, vv, n_v = min_lift(L[0], PHI6)
        idx_of = {tuple(v): k for k, v in enumerate(L)}
        perms6 = np.array([[idx_of[tuple(int(t) for t in elems[i]["D"] @ Larr[k])] for k in range(len(X))]
                           for i in G6])
        Yp = (SWAP @ xperp(Larr).T).T
        Yp = Yp / np.linalg.norm(Yp, axis=1)[:, None]
        perp_name = identify_orbit(lib, Yp[0], len(X))
        perp_mirror = False
        if perp_name is None:
            perp_name = identify_orbit(lib, -Yp[0], len(X))
            if perp_name is not None:
                Yp = -Yp
                perp_mirror = True
        perp_perm = IF.match_perm(Yp, lib[perp_name]["X"]) if perp_name else None
        for P in polys:
            rec = P["rec"]
            faces = P["faces"]
            F = list(faces[0])
            cyc_g = [i for i, e in enumerate(elems)
                     if all(tuple(int(t) for t in e["D"] @ Larr[F[k]]) == L[F[(k + 1) % len(F)]]
                            for k in range(len(F)))]
            kinds = sorted({elems[i]["kind"] for i in cyc_g})
            in_G6 = sorted({elems[i]["kind"] for i in cyc_g if i in G6})
            fset = set(map(tuple, faces))
            G6P = [j for j in range(len(G6)) if {IF.canon(tuple(perms6[j][list(f)].tolist())) for f in faces} == fset]
            res6, why6 = IF.test_polyhedron(tuple(F), perms6[G6P], X) if G6P else (None, "empty")
            G6F = res6 is not None and set(map(tuple, res6["faces"])) == fset
            sig = None
            sig_valid = None
            if perp_perm is not None:
                XH, matsH, permsH, polysH = hill_polys(perp_name)
                sfaces = [tuple(int(perp_perm[k]) for k in f) for f in faces]
                k_s = face_key(sfaces, permsH)
                hit = [Q["rec"]["hill_symbol"] for Q in polysH if Q["key"] == k_s]
                sig = hit[0] if hit else "NOT-IN-CENSUS"
                if perp_mirror:
                    sig = sig + " (mirror)"
                sres, swhy = IF.test_polyhedron(tuple(sfaces[0]), permsH[[j for j in range(len(permsH)) if
                                                {IF.canon(tuple(permsH[j][list(f)].tolist())) for f in sfaces} ==
                                                set(IF.canon(f) for f in sfaces)]], XH)
                sig_valid = sres is not None
            else:
                sig_valid = None
            fg = rec["face"]
            vfq, vfw = vertex_figure_winding(X, faces)
            reg = REGULAR_NAMES.get((rec["p"], fg["turning_number"], rec["q"], vfw)) \
                if fg.get("regular") and rec["V"] in (4, 6, 8, 12, 20) else None
            if reg:
                regular_found[reg] = rec["hill_symbol"]
            row = {"hill": rec["hill_symbol"], "orbit": name, "field": fields[name], "p": rec["p"], "q": rec["q"],
                   "V": rec["V"], "E": rec["E"], "F": rec["F"], "symmetry": rec["symmetry"],
                   "face_label": fg["label"], "face_regular": bool(fg.get("regular")),
                   "vertex_figure_winding": vfw, "regular_polyhedron": reg,
                   "lift_rep": list(map(int, L[0])), "lift_norms": norms, "G6_order": len(G6),
                   "single_G6_orbit": bool(single), "n_G6_orbits": n_orbits,
                   "min_lift": list(map(int, u)), "min_lift_norm": n_u, "min_lift_mu": str(mu),
                   "second_basis_norm": n_v,
                   "face_is_exact_cycle": bool(cyc_g), "cycle_generator_kinds": kinds,
                   "cycle_generator_kinds_in_G6": in_G6,
                   "G6P_order": len(G6P), "G6_of_F_is_P": bool(G6F), "galois_image": sig,
                   "galois_image_valid_polyhedron": sig_valid, "perp_orbit": perp_name}
            poly_rows.append(row)
            n_single += bool(single)
            n_cycle += bool(cyc_g)
            n_G6 += bool(G6F)
    log(f"    {len(poly_rows)} Hill polyhedra live on the {len(qphi)} Q(phi)-orbits")
    log(f"    {'Hill':9s} {'orbit':6s} {'field':8s} {'{p,q}':7s} {'V':>3s} {'sym':5s} {'|G6|':>4s} {'1orb':4s} "
        f"{'lift|v|^2':>9s} {'min':>4s} {'F exact cycle of':18s} {'G6(F)=P':7s} {'sigma(P)':10s} face")
    for r in poly_rows:
        log(f"    {r['hill']:9s} {r['orbit']:6s} {r['field']:8s} {'{%d,%d}' % (r['p'], r['q']):7s} {r['V']:3d} "
            f"{r['symmetry']:5s} {r['G6_order']:4d} {str(r['single_G6_orbit'])[0]:4s} {str(r['lift_norms']):>9s} "
            f"{r['min_lift_norm']:4d} {(','.join(r['cycle_generator_kinds']) or 'no'):18s} "
            f"{str(r['G6_of_F_is_P'])[0]:7s} {str(r['galois_image']):10s} {r['face_label']}"
            + (f"  <- {r['regular_polyhedron']}" if r['regular_polyhedron'] else ""))
    log(f"    single G6-orbit lift: {n_single}/{len(poly_rows)};  generating face an exact cycle of some D(g), "
        f"g in I_h: {n_cycle}/{len(poly_rows)};  G6(F) = P: {n_G6}/{len(poly_rows)}")
    reg_face = [r for r in poly_rows if r["face_regular"]]
    log(f"    faces that are regular polygons: {len(reg_face)}; of these exact cycles: "
        f"{sum(r['face_is_exact_cycle'] for r in reg_face)};  non-regular faces that are cycles: "
        f"{sum(r['face_is_exact_cycle'] for r in poly_rows if not r['face_regular'])}")
    log(f"    regular polyhedra among them: {len(regular_found)}: {regular_found}")
    log(f"    sigma(P) passes Hill's polyhedron test: {sum(bool(r['galois_image_valid_polyhedron']) for r in poly_rows)}"
        f"/{len(poly_rows)};  |Gamma(P) cap I_h| tally: {dict(Counter(r['G6P_order'] for r in poly_rows))}")
    inv = {r["hill"]: r["galois_image"].replace(" (mirror)", "") if r["galois_image"] else None for r in poly_rows}
    invol = all(inv.get(v) == k for k, v in inv.items() if v in inv)
    fixed = sorted(k for k, v in inv.items() if v == k)
    pairs = sorted({tuple(sorted((k, v))) for k, v in inv.items() if v != k and v in inv})
    log(f"    Galois map sigma on these polyhedra: involution {invol}; fixed {len(fixed)}: {fixed}")
    log(f"      swapped pairs {len(pairs)}: {pairs}")
    out["polyhedra"] = poly_rows
    out["regular_found"] = regular_found
    out["galois_involution"] = {"is_involution": invol, "fixed": fixed, "pairs": pairs}
    out["counts"] = {"qphi_orbits": len(qphi), "polyhedra": len(poly_rows), "single_orbit": n_single,
                     "face_exact_cycle": n_cycle, "G6F_is_P": n_G6, "regular_faces": len(reg_face)}
    return out, qphi, x0s


# =====================================================================================================
# (c) digitised non-icosahedral rotations
# =====================================================================================================
def rot_QF(q):
    a, b, c, d = [QF.c(t) for t in q]
    N = a * a + b * b + c * c + d * d
    M = [[a * a + b * b - c * c - d * d, 2 * (b * c - a * d), 2 * (b * d + a * c)],
         [2 * (b * c + a * d), a * a - b * b + c * c - d * d, 2 * (c * d - a * b)],
         [2 * (b * d - a * c), 2 * (c * d + a * b), a * a - b * b - c * c + d * d]]
    return [[m / N for m in r] for r in M], N


def B_of_R(R):
    return [[(qdot(AXES[i], qmatvec(R, AXES[j])) / C_PAR).tr() for j in range(6)] for i in range(6)]


OFF, BASE, LIM = 64, 128, 60
POW = BASE ** np.arange(6, dtype=np.int64)


def enc(V):
    return ((V + OFF) * POW).sum(axis=1)


def dec(K):
    out = np.empty((len(K), 6), dtype=np.int64)
    for i in range(6):
        out[:, i] = (K // POW[i]) % BASE - OFF
    return out


def make_F(Bn, d):
    def F(V):
        W = V @ Bn.T
        A = np.abs(W)
        R = np.sign(W) * ((2 * A + d) // (2 * d))
        ties = int(((2 * A + d) % (2 * d) == 0).sum())
        return R, ties
    return F


def functional_graph(F, starts, maxstates=4_000_000):
    known = set(enc(starts).tolist())
    allV = [starts]
    frontier = starts
    it = 0
    while len(frontier):
        img, _ = F(frontier)
        ok = np.abs(img).max(axis=1) <= LIM
        k = np.unique(enc(img[ok]))
        new = np.array([t for t in k.tolist() if t not in known], dtype=np.int64)
        if not len(new):
            break
        known.update(new.tolist())
        nv = dec(new)
        allV.append(nv)
        frontier = nv
        it += 1
        if len(known) > maxstates:
            break
    V = np.vstack(allV)
    K = enc(V)
    order = np.argsort(K)
    Ks = K[order]
    img, ties = F(V)
    ok = np.abs(img).max(axis=1) <= LIM
    n = len(V)
    succ = np.full(n + 1, n, dtype=np.int64)
    ki = enc(np.where(ok[:, None], img, 0))
    pos = np.clip(np.searchsorted(Ks, ki), 0, n - 1)
    found = ok & (Ks[pos] == ki)
    succ[:n][found] = order[pos[found]]
    n_lost = int((~found).sum())
    return V, succ, n_lost, ties, it


def cycles_of(succ, n):
    P = succ.copy()
    for _ in range(int(math.ceil(math.log2(n + 2))) + 2):
        P = P[P]
    oncyc = np.unique(P[:n])
    oncyc = oncyc[oncyc != n]
    cid = -np.ones(n + 1, dtype=np.int64)
    cycles = []
    for p in oncyc:
        if cid[p] >= 0:
            continue
        cyc = [p]
        cid[p] = len(cycles)
        x = succ[p]
        while x != p:
            cyc.append(x)
            cid[x] = len(cycles)
            x = succ[x]
        cycles.append(np.array(cyc))
    return cycles, cid, P


def regular_polygon(P, tol=1e-9):
    """P (e x 3).  Returns (regular?, w, planarity defect, radius spread, step spread); {e/w} if regular."""
    e = len(P)
    c = P.mean(axis=0)
    Q = P - c
    _, s, vt = np.linalg.svd(Q)
    nrm = vt[2]
    planar = float(np.abs(Q @ nrm).max())
    e1, e2 = vt[0], vt[1]
    xy = np.c_[Q @ e1, Q @ e2]
    r = np.linalg.norm(xy, axis=1)
    rs = float(r.max() - r.min())
    ang = np.arctan2(xy[:, 1], xy[:, 0])
    st = (np.roll(ang, -1) - ang + np.pi) % (2 * np.pi) - np.pi
    ss = float(np.abs(st - st[0]).max())
    w = int(round(e * abs(st[0]) / (2 * np.pi)))
    reg = planar < tol and rs < tol and ss < tol and r.min() > 1e-6
    return reg, w, planar, rs, ss


def winding(X, axis, theta):
    """winding number of a closed sequence about `axis`, increments taken in (theta - pi, theta + pi]."""
    e1 = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    ang = np.arctan2(X @ e2, X @ e1)
    rad = np.hypot(X @ e1, X @ e2)
    if rad.min() < 1e-9:
        return None
    raw = np.roll(ang, -1) - ang
    inc = theta + ((raw - theta + np.pi) % (2 * np.pi) - np.pi)
    return int(round(inc.sum() / (2 * np.pi)))


ROTATIONS = [
    ("R0 exact C5 72deg (in I, control)", (QF(1, 1), 1, PH, 0)),
    ("R1 36deg about a 5-fold axis (C10)", (QF(1, 3), 1, PH, 0)),
    ("R2 irrational angle about a 5-fold axis", (1, 1, PH, 0)),
    ("R3 90deg about a 2-fold axis", (1, 1, 0, 0)),
    ("R4 60deg about a 3-fold axis", (3, 1, 1, 1)),
    ("R5 2atan(1/2) about a 2-fold axis", (2, 1, 0, 0)),
    ("R6 generic axis (2,1,0,phi)", (2, 1, 0, PH)),
]


def orient_axis(Rm, a, t):
    e1 = np.cross(a, [1, 0, 0] if abs(a[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(a, e1)
    y = Rm @ e1
    return a if math.atan2(y @ e2, y @ e1) >= 0 else -a


def section_c(elems):
    log("\n" + "=" * 100)
    log("(c) DIGITISED NON-ICOSAHEDRAL ROTATIONS OF THE MODULE: F(v) = round(B v), B = A^-1 (R (+) sigma R) A")
    log("=" * 100)
    R = 3
    rng = np.arange(-R, R + 1)
    starts = np.array(list(itertools.product(rng, repeat=6)), dtype=np.int64)
    log(f"  window |v_i| <= {R}: {len(starts)} starts; states capped at |v_i| <= {LIM}; rounding half away from 0")
    out = []
    keep = {}
    for label, q in ROTATIONS:
        t0 = time.time()
        Rq, N = rot_QF(q)
        Rp = qconjM(Rq)
        B = B_of_R(Rq)
        BtB = [[sum(B[k][i] * B[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
        orth = all(BtB[i][j] == (1 if i == j else 0) for i in range(6) for j in range(6))
        Bf = np.array([[float(x) for x in r] for r in B])
        ok_par = np.allclose(APAR_F @ Bf, qf_arr(Rq) @ APAR_F) and np.allclose(APERP_F @ Bf, qf_arr(Rp) @ APERP_F)
        d = frac_lcm([x for r in B for x in r])
        Bn = np.array([[int(x * d) for x in r] for r in B], dtype=np.int64)
        trR, trRp = float(Rq[0][0] + Rq[1][1] + Rq[2][2]), float(Rp[0][0] + Rp[1][1] + Rp[2][2])
        th = math.acos(max(-1, min(1, (trR - 1) / 2)))
        thp = math.acos(max(-1, min(1, (trRp - 1) / 2)))
        Rf, Rpf = qf_arr(Rq), qf_arr(Rp)
        w, vecs = np.linalg.eig(Rf)
        ax = np.real(vecs[:, np.argmin(np.abs(w - 1))])
        ax /= np.linalg.norm(ax)
        w2, vecs2 = np.linalg.eig(Rpf)
        axp = np.real(vecs2[:, np.argmin(np.abs(w2 - 1))])
        axp /= np.linalg.norm(axp)
        ax, axp = orient_axis(Rf, ax, th), orient_axis(Rpf, axp, thp)
        cent = [i for i, e in enumerate(elems) if (e["D"] @ Bn == Bn @ e["D"]).all()]
        ckinds = Counter(elems[i]["kind"] for i in cent)
        log(f"\n  {label}: q = {[str(QF.c(t)) for t in q]}, N(q) = {N} (field norm {N.norm()})")
        log(f"    B rational orthogonal exactly: {orth}; A_par B = R A_par, A_perp B = sigma(R) A_perp: {ok_par}; "
            f"common denominator d = {d}{'  (B integral: an exact lattice automorphism)' if d == 1 else ''}")
        log(f"    angle in E_par {math.degrees(th):.4f} deg about {np.round(ax, 4).tolist()}, in E_perp "
            f"{math.degrees(thp):.4f} deg about {np.round(axp, 4).tolist()}")
        log(f"    centraliser of R in I_h: order {len(cent)} {dict(ckinds)}")
        # does B factor as D(h) M with h in I_h and M a rational reflection (M = M^T, M^2 = I)?
        facts = []
        Bfr = [[Fraction(x) for x in r] for r in B]
        for i, e in enumerate(elems):
            Mx = [[sum(int(e["D"][k, r]) * Bfr[k][c] for k in range(6)) for c in range(6)] for r in range(6)]
            if all(Mx[r][c] == Mx[c][r] for r in range(6) for c in range(6)):
                M2 = [[sum(Mx[r][k] * Mx[k][c] for k in range(6)) for c in range(6)] for r in range(6)]
                if all(M2[r][c] == (1 if r == c else 0) for r in range(6) for c in range(6)):
                    rk = int(round(sum(1 - Mx[r][r] for r in range(6)) / 2))   # dim of the (-1)-eigenspace
                    facts.append((e["kind"], rk, i in cent))
        fc = sorted({(k, r) for k, r, c in facts if c})
        log(f"    B = D(h) M with M a rational involution M^T = M, M^2 = I [(kind of h, dim of M's (-1)-space)]: "
            f"any h in I_h: {sorted({(k, r) for k, r, c in facts})};  h in the centraliser: {fc or 'none'}")
        if any(r == 2 for k, r in fc):
            log("      -> with h in the centraliser and M the reflection in the 2-dim axis plane, F = D(h) o round(M .) "
                "= exact rotoreflection D(h) followed by a rounded reflection along the axis: rigid dynamics")
        Fm = make_F(Bn, d)
        Bk = [[Fraction(int(i == j)) for j in range(6)] for i in range(6)]
        kint = None
        for k in range(1, 13):
            Bk = [[sum(Bk[i][l] * B[l][j] for l in range(6)) for j in range(6)] for i in range(6)]
            if all(x.denominator == 1 for r in Bk for x in r):
                kint = k
                Bk_int = np.array([[int(x) for x in r] for r in Bk], dtype=np.int64)
                break
        img0, ties0 = Fm(starts)
        eqv = all((Fm(starts @ elems[i]["D"].T)[0] == img0 @ elems[i]["D"].T).all() for i in cent)
        err = img0 - starts @ (Bn.T / d)
        e_par2 = float(((err @ UPAR.T) ** 2).sum(1).mean())
        e_perp2 = float(((err @ UPERP.T) ** 2).sum(1).mean())
        log(f"    equivariant under the centraliser on the window: {eqv};  ties on the window: {ties0}")
        log(f"    rounding error over the window: <|P_par err|^2> = {e_par2:.4f}, <|P_perp err|^2> = {e_perp2:.4f}"
            f" (independent uniform coordinate errors would give 0.25 each)")
        V, succ, n_lost, ties, iters = functional_graph(Fm, starts)
        n = len(V)
        cycles, cid, Pfin = cycles_of(succ, n)
        Ks = enc(V)
        order = np.argsort(Ks)
        sidx = order[np.searchsorted(Ks[order], enc(starts))]
        fin = Pfin[sidx]
        lost_starts = int((fin == n).sum())
        basin = Counter(cid[fin[fin != n]].tolist())
        log(f"    states explored {n} ({iters} closure rounds), images leaving |v|<= {LIM}: {n_lost}; window starts "
            f"ending outside: {lost_starts}; ties during closure: {ties}")
        log(f"    cycles: {len(cycles)}")
        powinfo = None
        if kint is not None and d > 1:
            W = V.copy()
            for _ in range(kint):
                W = Fm(W)[0]
            agree = int((W == V @ Bk_int.T).all(axis=1).sum())
            gk = [elems[i]["kind"] for i, e in enumerate(elems) if (e["D"] == Bk_int).all()]
            powinfo = {"k": kint, "Bk_in_Ih": gk, "Fk_eq_Bk_on_states": agree, "states": n}
            log(f"    B^{kint} is integral (= D(g), g of kind {gk}); F^{kint} = B^{kint} on {agree}/{n} explored states")
        per = Counter()
        exact_n = 0
        regpar, regperp = Counter(), Counter()
        hol_tally = Counter()
        law_ok = 0
        wind_par_ok = wind_perp_ok = wind_n = 0
        err_par_c = err_perp_c = 0.0
        nstep = 0
        rows = []
        for ci, C in enumerate(cycles):
            Vc = V[C]
            e = len(C)
            per[e] += 1
            nxt = np.roll(Vc, -1, axis=0)
            is_exact = bool((Vc @ Bn.T == d * nxt).all())
            exact_n += is_exact
            er = nxt - Vc @ (Bn.T / d)
            err_par_c += float(((er @ UPAR.T) ** 2).sum())
            err_perp_c += float(((er @ UPERP.T) ** 2).sum())
            nstep += e
            Xp, Xq = xpar(Vc), xperp(Vc)
            rp = rq = None
            if e >= 3:
                rp = regular_polygon(Xp)
                rq = regular_polygon(Xq)
                if rp[0]:
                    regpar[f"{{{e}/{rp[1]}}}"] += 1
                if rq[0]:
                    regperp[f"{{{e}/{rq[1]}}}"] += 1
            wp = winding(Xp, ax, th)
            wq = winding(Xq, axp, thp)
            if wp is not None and wq is not None:
                wind_n += 1
                wind_par_ok += wp == round(e * th / (2 * math.pi))
                wind_perp_ok += wq == round(e * thp / (2 * math.pi))
            eq_, hk, ho = e, "E", 1
            pos = {kk: j for j, kk in enumerate(enc(Vc).tolist())}
            hv = enc(np.array([elems[i]["D"] @ Vc[0] for i in cent])).tolist()
            cand = [(pos[kk], i) for kk, i in zip(hv, cent) if kk in pos and pos[kk] > 0]
            if cand:
                k_, i_ = min(cand)
                eq_, hk, ho = k_, elems[i_]["kind"], elems[i_]["order"]
            hol_tally[hk] += 1
            law_ok += e == eq_ * ho
            rows.append({"e": e, "exact": is_exact, "basin": basin.get(ci, 0),
                         "r_par": float(np.linalg.norm(Xp, axis=1).mean()),
                         "r_perp": float(np.linalg.norm(Xq, axis=1).mean()),
                         "w_par": wp, "w_perp": wq, "e_q": eq_, "hol": hk,
                         "reg_par": (f"{{{e}/{rp[1]}}}" if rp and rp[0] else None),
                         "reg_perp": (f"{{{e}/{rq[1]}}}" if rq and rq[0] else None),
                         "start": Vc[0].tolist()})
        DD = np.array([e["D"] for e in elems])
        acts = Counter()
        for C in cycles:
            Vc = V[C]
            if len(C) < 2:
                continue
            img_all = np.einsum("gij,ej->gei", DD, Vc)
            nx = np.roll(Vc, -1, axis=0)[None]
            hit = np.where((img_all == nx).all(axis=(1, 2)))[0]
            if len(hit):
                acts["linear D(g), g " + elems[hit[0]]["kind"]] += 1
                continue
            tt = nx - img_all
            hit = np.where((tt == tt[:, :1]).all(axis=(1, 2)))[0]
            if len(hit):
                acts["affine D(g)v + t, g " + elems[hit[0]]["kind"]] += 1
            else:
                acts["digital (no affine I_h-symmetry)"] += 1
        log(f"    how F acts on each cycle of length >= 2 (v_k+1 = D(g) v_k [+ t], g in I_h): {dict(acts)}")
        pe = dict(sorted(per.items())[:25])
        log(f"    period histogram (first 25 periods): {pe}  max period {max(per) if per else 0}")
        log(f"    exact cycles (F = B on the cycle): {exact_n}/{len(cycles)}")
        log(f"    E_par projection an exact regular polygon: {dict(regpar)}")
        log(f"    E_perp projection an exact regular polygon: {dict(regperp)}")
        log(f"    holonomy (h in centraliser, F^(e_q) v0 = D(h) v0, e_q minimal): {dict(hol_tally)}; e = e_q ord(h): "
            f"{law_ok}/{len(cycles)}")
        log(f"    winding about the axis = round(e theta / 2pi): E_par {wind_par_ok}/{wind_n}, "
            f"E_perp {wind_perp_ok}/{wind_n} (cycles avoiding the axis)")
        log(f"    rounding error on cycle steps: <|P_par err|^2> = {err_par_c / max(nstep, 1):.4f}, "
            f"<|P_perp err|^2> = {err_perp_c / max(nstep, 1):.4f}  ({nstep} steps)  [{time.time() - t0:.1f}s]")
        top = sorted(rows, key=lambda r: -r["basin"])[:6]
        for r in top:
            log(f"      big basin: e={r['e']:4d} basin {r['basin']:6d} exact {r['exact']!s:5s} r_par "
                f"{r['r_par']:.3f} r_perp {r['r_perp']:.3f} w_par {r['w_par']} w_perp {r['w_perp']} hol {r['hol']} "
                f"e_q {r['e_q']} reg_par {r['reg_par']} reg_perp {r['reg_perp']} start {r['start']}")
        # exact vs digital cycle radii
        ex_r = [(r["r_par"], r["r_perp"]) for r in rows if r["exact"] and r["e"] > 1]
        dg_r = [(r["r_par"], r["r_perp"]) for r in rows if not r["exact"]]
        if dg_r:
            a = np.array(dg_r)
            log(f"    digital cycles: mean r_par {a[:, 0].mean():.3f}, mean r_perp {a[:, 1].mean():.3f}; "
                f"exact cycles (e>1): {len(ex_r)}")
        out.append({"label": label, "q": [str(QF.c(t)) for t in q], "N": str(N), "B_denominator": d,
                     "B_orthogonal": orth, "angle_par_deg": math.degrees(th), "angle_perp_deg": math.degrees(thp),
                     "axis_par": ax.tolist(), "axis_perp": axp.tolist(), "centraliser_order": len(cent),
                     "centraliser_kinds": dict(ckinds), "equivariant": eqv, "ties_window": ties0,
                     "ties_closure": ties, "states": n, "lost_images": n_lost, "starts_ending_outside": lost_starts,
                     "n_cycles": len(cycles), "periods": {str(k): v for k, v in sorted(per.items())},
                     "exact_cycles": exact_n, "regular_par": dict(regpar), "regular_perp": dict(regperp),
                     "holonomy": dict(hol_tally), "law_e_eq_ordh": law_ok,
                     "winding_par_ok": wind_par_ok, "winding_perp_ok": wind_perp_ok, "winding_n": wind_n,
                     "err_window_par": e_par2, "err_window_perp": e_perp2,
                     "err_cycles_par": err_par_c / max(nstep, 1), "err_cycles_perp": err_perp_c / max(nstep, 1),
                     "top_basins": top, "power_check": powinfo, "F_acts_as": dict(acts),
                     "involution_factorisations": sorted(set(facts)), "centraliser_factorisations": fc})
        if ties0 > 0:
            def Fup(Vv, Bn=Bn, d=d):
                W = Vv @ Bn.T
                return (2 * W + d) // (2 * d), 0
            V2, succ2, lost2, _, _ = functional_graph(Fup, starts)
            cyc2, _, _ = cycles_of(succ2, len(V2))
            per2 = Counter(len(c) for c in cyc2)
            ex2 = sum(bool((V2[c] @ Bn.T == d * np.roll(V2[c], -1, axis=0)).all()) for c in cyc2)
            eqv2 = all((Fup(starts @ elems[i]["D"].T)[0] == Fup(starts)[0] @ elems[i]["D"].T).all() for i in cent)
            log(f"    [tie-rule sensitivity] half-UP rounding instead: {len(cyc2)} cycles, periods "
                f"{dict(sorted(per2.items())[:15])}, exact {ex2}, lost images {lost2}, centraliser-equivariant {eqv2}")
            out[-1]["half_up"] = {"n_cycles": len(cyc2), "periods": {str(k): v for k, v in sorted(per2.items())},
                                  "exact": ex2, "equivariant": eqv2}
        keep[label] = {"V": V, "cycles": cycles, "ax": ax, "axp": axp, "Bn": Bn, "d": d, "basin": basin}
    return out, keep


# =====================================================================================================
# (d) approximants
# =====================================================================================================
def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def tilt(c, n):
    """coordinate c = x + y phi (QF) -> x F_n + y F_{n+1}."""
    return int(c.a * fib(n) + c.b * fib(n + 1))


def tilted_A(n):
    return np.array([[tilt(A_PAR[r][i], n) for i in range(6)] for r in range(3)], dtype=np.int64)


def section_d(elems):
    log("\n" + "=" * 100)
    log("(d) THE APPROXIMANT LADDER: tilted rational 3-spaces E^(n) (phi -> F_{n+1}/F_n)")
    log("=" * 100)
    out = {"rungs": []}
    Qpar = np.linalg.qr(UPAR.T)[0]
    nth = sum(e["Th"] for e in elems)
    for n in range(1, 13):
        An = tilted_A(n)
        s = fib(n) ** 2 + fib(n + 1) ** 2
        tight = bool((An @ An.T == 2 * s * np.eye(3, dtype=np.int64)).all())
        V12 = {tuple(int(t) for t in sg * An[:, i]) for i in range(6) for sg in (1, -1)}
        Fn, Fn1 = fib(n), fib(n + 1)
        cyc = set()
        for x, y in itertools.product((Fn, -Fn), (Fn1, -Fn1)):
            for t in ((0, x, y), (y, 0, x), (x, y, 0)):
                cyc.add(t)
        eq_cyc = V12 == cyc
        Pn = An.T @ An / (2 * s)
        # orthogonal projection of e_i onto E^(n), in the orthonormal basis rows(An)/sqrt(2s): coordinates An[:, i]/sqrt(2s)
        On = An / math.sqrt(2 * s)
        proj_ok = bool(np.allclose(On @ Pn, On) and np.allclose(Pn @ Pn, Pn))
        Qn = np.linalg.qr(On.T)[0]
        sv = np.linalg.svd(Qn.T @ Qpar, compute_uv=False)
        maxang = float(np.degrees(np.arccos(min(1.0, sv.min()))))
        minors = [round(np.linalg.det(An[:, list(c)].astype(float))) for c in itertools.combinations(range(6), 3)]
        idx = reduce(math.gcd, [abs(m) for m in minors])
        lin = iso = comm = 0
        lin_kinds = Counter()
        for e in elems:
            L = An @ e["D"] @ An.T / (2 * s)
            if np.allclose(L @ An, An @ e["D"]):
                lin += 1
                lin_kinds[e["kind"]] += 1
                iso += bool(np.allclose(L @ L.T, np.eye(3)))
            comm += bool(np.allclose(e["D"] @ Pn, Pn @ e["D"]))
        X12 = np.array([sg * APAR_F[:, i] for i in range(6) for sg in (1, -1)])
        T12 = np.array([sg * An[:, i] for i in range(6) for sg in (1, -1)], float)
        dX = np.linalg.norm(X12[:, None] - X12[None], axis=2)
        emin = dX[dX > 1e-9].min()
        edges = [(i, j) for i in range(12) for j in range(i + 1, 12) if abs(dX[i, j] - emin) < 1e-9]
        elen = Counter(round(float(np.linalg.norm(T12[i] - T12[j])) ** 2) for i, j in edges)
        row = {"n": n, "F_n": Fn, "F_n+1": Fn1, "tight_frame": tight, "tilted_images_eq_cyclic": eq_cyc,
               "projector_ok": proj_ok, "max_principal_angle_deg": maxang, "index_AZ6_in_Z3": idx,
               "n_linear": lin, "n_isometric": iso, "n_commute_with_P": comm, "linear_kinds": dict(lin_kinds),
               "n_icosahedral_edges": len(edges), "edge_len2": {str(k): v for k, v in elen.items()}}
        out["rungs"].append(row)
        log(f"  n={n:2d} (F_n,F_n+1)=({Fn},{Fn1}): tight {tight}, +-e_i -> cyclic(0,+-F_n,+-F_n+1) {eq_cyc}, "
            f"angle(E^(n),E_par) {maxang:.3e} deg, [Z^3 : A^(n)Z^6] = {idx}, D(g) linear on E^(n): {lin} "
            f"(isometric {iso}, commuting with P^(n) {comm}; |T_h| = {nth}); 30 icosahedral edges |.|^2: "
            f"{dict(elen)}")
    rat = [out["rungs"][k]["max_principal_angle_deg"] / out["rungs"][k + 1]["max_principal_angle_deg"]
           for k in range(2, 11)]
    log(f"  linear D(g) kinds at n=2: {out['rungs'][1]['linear_kinds']}")
    log(f"  ratio of successive principal angles (n = 3..12): {np.round(rat, 4).tolist()}  (phi^2 = {PHI ** 2:.4f})")
    out["angle_ratios"] = rat
    # ---- the lattice_3d 5-cycle
    C3 = [(-2, 1, 0), (0, -2, 1), (-1, 0, -2), (-1, 0, 2), (0, -2, -1)]
    # lattice_3d's 12 points cyclic(0, +-2, +-1) are the OTHER chirality of Hill's frame cyclic(0, +-1, +-phi) -> 2:
    # the coordinate swap x <-> y (an element of O_h, a lattice isometry of Z^3) maps them onto V_2 of this frame.
    sw = lambda p: (p[1], p[0], p[2])
    C3h = [sw(p) for p in C3]
    log("")
    log(f"  lattice_3d's 12-point set cyclic(0,+-2,+-1) = mirror frame; x<->y swap maps its 5-cycle to {C3h} in V_2 "
        f"of Hill's frame")
    A2 = tilted_A(2)
    lifts = []
    for p in C3h:
        hit = [(i, sg) for i in range(6) for sg in (1, -1) if tuple(int(t) for t in sg * A2[:, i]) == p]
        assert len(hit) == 1
        v = np.zeros(6, dtype=np.int64)
        v[hit[0][0]] = hit[0][1]
        lifts.append(v)
    gs = [i for i, e in enumerate(elems) if all((e["D"] @ lifts[k] == lifts[(k + 1) % 5]).all() for k in range(5))]
    log(f"\n  lattice_3d digital 5-cycle {C3} (f_q, q=(2,4,3,0) and (2,5,4,0)) lifts to "
        f"{[tuple(map(int, v)) for v in lifts]};")
    log(f"    elements g of I_h with D(g) mapping the lifted cycle cyclically: {[elems[i]['kind'] for i in gs]}, "
        f"in T_h: {[elems[i]['Th'] for i in gs]}")
    g = elems[gs[0]]
    Xp = xpar(np.array(lifts))
    Xq = xperp(np.array(lifts))
    rp, rq = regular_polygon(Xp), regular_polygon(Xq)
    log(f"    E_par image: regular {rp[0]} {{5/{rp[1]}}} (planarity {rp[2]:.1e});  E_perp image: regular {rq[0]} "
        f"{{5/{rq[1]}}}")
    import lattice_3d as L3  # noqa: E402  (read-only)
    fq = {}
    for qq in ((2, 4, 3, 0), (2, 5, 4, 0)):
        st = L3.make_step(qq)
        okc = all(st(C3[k]) == C3[(k + 1) % 5] for k in range(5))
        agree = 0
        for i in range(6):
            for sg in (1, -1):
                v = np.zeros(6, dtype=np.int64)
                v[i] = sg
                p = sw(tuple(int(t) for t in A2 @ v))
                agree += st(p) == sw(tuple(int(t) for t in A2 @ (g["D"] @ v)))
        fq[str(qq)] = {"maps_cycle": okc, "agree_on_V2": agree}
        log(f"    f_{qq}: maps the 5 points cyclically {okc}; agrees with the tilted D(g) on {agree}/12 points of V_2")
    ladder = []
    for n in range(2, 13):
        An = tilted_A(n).astype(float)
        P = np.array([An @ v for v in lifts])
        R_ = np.linalg.norm(P[0])
        reg, w, pl, rs, ss = regular_polygon(P)
        ladder.append({"n": n, "points": P.astype(int).tolist(), "planarity_rel": pl / R_,
                       "radius_spread_rel": rs / R_, "step_spread_rad": ss})
    for r in ladder:
        log(f"    n={r['n']:2d}: tilted cycle starts {r['points'][:2]}  planarity defect/|v| {r['planarity_rel']:.3e}"
            f"  radius spread/|v| {r['radius_spread_rel']:.3e}  step-angle spread {r['step_spread_rad']:.3e} rad")
    rr = [ladder[k]["planarity_rel"] / ladder[k + 1]["planarity_rel"] for k in range(len(ladder) - 1)]
    log(f"    successive planarity-defect ratios: {np.round(rr, 4).tolist()}")
    out["five_cycle"] = {"points_V2": C3, "lifts": [list(map(int, v)) for v in lifts],
                         "g_kinds": [elems[i]["kind"] for i in gs], "par_regular": [bool(rp[0]), rp[1]],
                         "perp_regular": [bool(rq[0]), rq[1]], "f_q_checks": fq, "ladder": ladder,
                         "defect_ratios": rr}
    return out, lifts, gs


# =====================================================================================================
# figure
# =====================================================================================================
C1, C2, C3c, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#8a8984"


def plane_coords(X, axis):
    e1 = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    return np.c_[X @ e1, X @ e2]


def draw_poly(ax, P2, color, lw=1.8, ms=5, label=None, ls="-"):
    Q = np.vstack([P2, P2[:1]])
    ax.plot(Q[:, 0], Q[:, 1], ls, color=color, lw=lw, label=label)
    ax.plot(P2[:, 0], P2[:, 1], "o", color=color, ms=ms)


def make_figure(elems, keep, lifts, gs):
    fig, axs = plt.subplots(2, 3, figsize=(16, 12))
    for ax in axs.ravel():
        ax.set_aspect("equal")
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ax.spines.values():
            s.set_color("#d0cfca")
    ico = np.array([sg * np.eye(6, dtype=np.int64)[i] for i in range(6) for sg in (1, -1)])
    axis5 = APAR_F[:, 0] / np.linalg.norm(APAR_F[:, 0])
    g72 = next(e for e in elems if e["kind"] == "C5" and np.allclose(e["g"] @ axis5, axis5))
    g144 = next(e for e in elems if e["kind"] == "C5^2" and np.allclose(e["g"] @ axis5, axis5))
    axisp = APERP_F[:, 0] / np.linalg.norm(APERP_F[:, 0])
    for col, (space, f, axv) in enumerate([("E_par", xpar, axis5), ("E_perp", xperp, axisp)]):
        ax = axs[0, col]
        pts = plane_coords(f(ico), axv)
        ax.plot(pts[:, 0], pts[:, 1], "o", color=MUTED, ms=4)
        for e, colr, lab in ((g72, C1, "cycle of D(g), g = C5 (72 deg in E_par)"),
                             (g144, C2, "cycle of D(g), g = C5^2 (144 deg in E_par)")):
            v = np.zeros(6, dtype=np.int64)
            v[2] = 1
            cyc = [v]
            for _ in range(4):
                cyc.append(e["D"] @ cyc[-1])
            draw_poly(ax, plane_coords(f(np.array(cyc)), axv), colr, label=lab)
        ax.set_title(f"exact 5-cycles on the 12-point orbit |v|^2 = 1, {space}\nview down the 5-fold axis of e_1 "
                     f"(grey: all 12 points)", fontsize=10, color=INK)
        ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.06), frameon=False)
    ax = axs[0, 2]
    for n, colr in ((2, C2), (3, C3c), (5, C1)):
        An = tilted_A(n).astype(float)
        P = np.array([An @ v for v in lifts])
        P = P / np.linalg.norm(P[0])
        c = P.mean(axis=0)
        nrm = np.linalg.svd(P - c)[2][2]
        draw_poly(ax, plane_coords(P - c, nrm), colr, lw=1.4, ms=4,
                  label=f"V_{n}: tilted projection, phi -> {fib(n + 1)}/{fib(n)}")
    P = xpar(np.array(lifts))
    P = P / np.linalg.norm(P[0])
    c = P.mean(axis=0)
    nrm = np.linalg.svd(P - c)[2][2]
    draw_poly(ax, plane_coords(P - c, nrm), INK, lw=1.0, ms=3, ls="--", label="E_par (exact): regular pentagram")
    ax.set_title("lattice_3d's digital 5-cycle = tilted image of an exact 6D cycle\n(best-fit-plane view, "
                 "unit vertex norm)", fontsize=10, color=INK)
    ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.06), frameon=False)
    lab = "R1 36deg about a 5-fold axis (C10)"
    kk = keep[lab]
    V, cycles = kk["V"], kk["cycles"]
    ordc = sorted(range(len(cycles)), key=lambda i: -kk["basin"].get(i, 0))
    exs = [i for i in range(len(cycles)) if len(cycles[i]) == 10 and
           (V[cycles[i]] @ kk["Bn"].T == kk["d"] * np.roll(V[cycles[i]], -1, axis=0)).all()]
    big = [i for i in ordc if len(cycles[i]) >= 5 and i not in exs][:2]
    for col, (space, f, axv) in enumerate([("E_par", xpar, kk["ax"]), ("E_perp", xperp, kk["axp"])]):
        ax = axs[1, col]
        if exs:
            ex = exs[0]
            Pe = plane_coords(f(V[cycles[ex]]), axv)
            draw_poly(ax, Pe, C1, label=f"exact 10-cycle (F = B), start {V[cycles[ex]][0].tolist()}")
        for j, i in enumerate(big):
            Pd = plane_coords(f(V[cycles[i]]), axv)
            draw_poly(ax, Pd, (C2, C3c)[j], lw=1.0, ms=3,
                      label=f"digital cycle e = {len(cycles[i])} (basin {kk['basin'].get(i, 0)})")
        ax.set_title(f"F = round(B v), R = 36 deg about a 5-fold axis: {space}\n(sigma(R) = 108 deg in E_perp; "
                     f"view down the axis)", fontsize=10, color=INK)
        ax.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.06), frameon=False)
    ax = axs[1, 2]
    ax.set_aspect("auto")
    for lab2, colr in (("R1 36deg about a 5-fold axis (C10)", C1), ("R2 irrational angle about a 5-fold axis", C2),
                       ("R6 generic axis (2,1,0,phi)", C3c)):
        cyc = keep[lab2]["cycles"]
        per = Counter(len(c) for c in cyc)
        ks = sorted(per)
        ax.plot(ks, [per[k] for k in ks], "o", color=colr, ms=4, alpha=0.85, label=lab2.split(" ", 1)[1])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("period e", fontsize=9, color=INK)
    ax.set_ylabel("number of cycles (all starts |v_i| <= 3)", fontsize=9, color=INK)
    ax.set_title("cycle periods of three digitised module rotations", fontsize=10, color=INK)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.5, frameon=False)
    fig.suptitle("module6d: exact icosahedral cycles on Z^6 (top) and digitised non-icosahedral rotations (bottom)",
                 fontsize=12, color=INK)
    fig.tight_layout(rect=(0, 0.025, 1, 0.98))
    fig.savefig(FIG, dpi=130)
    plt.close(fig)


# =====================================================================================================
def main():
    outa, PHI6 = section_a()
    elems, closed = build_group()
    rot = [e for e in elems if e["det"] > 0]
    rot_keys = {tuple(e["D"].ravel()) for e in rot}
    rot_closed = all(tuple((a["D"] @ b["D"]).ravel()) in rot_keys for a in rot for b in rot)
    inv = [e for e in elems if (e["D"] == -np.eye(6, dtype=np.int64)).all()]
    char = defaultdict(set)
    for e in elems:
        char[e["kind"]].add((e["tr6"], str(e["tr"]), e["order"]))
    log(f"\n  I_h on Z^6: 120 signed permutation matrices, each verified exactly (g = A D A^T/2(phi+2), g A = A D, "
        f"g g^T = I); closed under products: {closed}; the 60 rotations closed: {rot_closed}; D(-1) = -I_6: "
        f"{len(inv) == 1}")
    log("  classes  kind: count {(trace D, trace g, order of D)}:")
    for k, v in sorted(char.items()):
        log(f"    {k:14s}: {sum(1 for e in elems if e['kind'] == k):3d} {sorted(v)}")
    log(f"  T_h = elements that are signed permutations of R^3 with even underlying permutation: "
        f"{sum(e['Th'] for e in elems)}; T: {sum(e['T'] for e in elems)}")
    P = APAR_F.T @ APAR_F / float(C_PAR)
    S = np.sign(np.round(P * 2 * math.sqrt(5)))
    pres = swap = 0
    for pm in itertools.permutations(range(6)):
        Sp = S[np.ix_(pm, pm)]
        for sg in itertools.product((1, -1), repeat=6):
            sg = np.array(sg)
            M = np.outer(sg, sg) * S
            if (M == Sp).all():
                pres += 1
            if (np.where(np.eye(6) > 0, M, -M) == Sp).all():
                swap += 1
    log(f"  of all 46080 signed permutations of Z^6: {pres} preserve E_par (expected 120 = I_h), {swap} exchange "
        f"E_par and E_perp (Galois-swapping lattice automorphisms)")
    outa.update(group_closed=closed, rotations_closed=rot_closed, signed_perms_preserving=pres,
                signed_perms_swapping=swap, classes={k: sorted(map(list, v)) for k, v in char.items()})
    RES["a"] = outa
    lib = hill_orbits()
    poly_json = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))["polyhedra"]
    ladder_json = HERE / "fields_ladder.json"
    log(f"\n  fields_ladder.json present at start of (b): {ladder_json.exists()} (the Q(phi) list below is computed "
        f"independently here)")
    outb, qphi, x0s = section_b(lib, elems, PHI6, poly_json)
    if ladder_json.exists():
        try:
            other = json.loads(ladder_json.read_text(encoding="utf-8"))["census_per_orbit"]
            theirs = {k for k, v in other.items() if v.get("field") in ("Q", "Q(sqrt5)")}
            ours = set(qphi)
            log("")
            log(f"  cross-check with fields_ladder.json (sibling item): their Q/Q(sqrt5) orbits {len(theirs)}, ours {len(ours)}; "
                f"only ours: {sorted(ours - theirs)}; only theirs: {sorted(theirs - ours)}")
            outb["crosscheck_fields_ladder"] = {"theirs": sorted(theirs), "only_ours": sorted(ours - theirs),
                                                "only_theirs": sorted(theirs - ours)}
        except Exception as ex:  # noqa: BLE001
            log(f"  fields_ladder.json unreadable: {ex}")
    RES["b"] = outb
    outc, keep = section_c(elems)
    RES["c"] = outc
    outd, lifts, gs = section_d(elems)
    RES["d"] = outd
    make_figure(elems, keep, lifts, gs)
    log(f"\nfigure: {FIG}")
    log(f"total time {time.time() - T0:.1f}s")
    OUT.write_text(json.dumps(RES, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)),
                   encoding="utf-8")
    LOG.write_text("\n".join(_log), encoding="utf-8")


if __name__ == "__main__":
    main()
