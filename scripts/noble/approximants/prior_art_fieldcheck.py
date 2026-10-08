"""
prior_art_fieldcheck.py -- computed side-checks for ITEM E (prior-art / novelty audit, thread 1).

ITEM E itself is a literature audit; the catalogue is written by prior_art.py into prior_art.json.
This helper does the only computations the audit quotes, so that every number in prior_art.json
comes from code run in this session:

  (A) Hill 2026, Appendix B, Table 10 (orbit types with 1 degree of freedom): parse the 24 rows (3 octahedral, 21 icosahedral)
      (orbit, approximate location a, minimal polynomial over Q) from
      scripts/noble/sources/hill2026_noble.txt, check the stated root numerically, and classify the
      field Q(a): degree, whether sqrt5 in Q(a), whether sqrt2 in Q(a)  (f factors over Q(sqrt d)
      <=> sqrt d in Q(a), for f irreducible over Q).
  (B) Hill's *532 orbit types (tI, tD, rD) put the generating point at N^{-1}(pattern) where N are
      the unit mirror normals, which have entries in Q(sqrt5).  For the two icosahedral orbits whose
      location lies in Q(sqrt2) (rD-3: a = 1/sqrt2, rD-8: a = 1 + sqrt2) we test EXACTLY (arithmetic in
      Q(sqrt5)) whether all squared-distance ratios of the orbit lie in Q(sqrt5).  If they do not,
      the vertex set is not similar to any point set in Q(sqrt5)^3, so it cannot be the projection of
      an orbit of the icosahedral module (Z^6) -- relevant to novelty claims (1) and (4).
  (C) Classical convergence constants of the Fibonacci and Pell ladders
      |phi - F_{n+1}/F_n| * F_n^2 -> 1/sqrt5 and |(1+sqrt2) - P_{n+1}/P_n| * P_n^2 -> 1/(2 sqrt2),
      evaluated numerically (textbook facts, recomputed only so the JSON quotes session numbers).

Conventions copied (not imported: item1_facetings.py runs its whole pipeline at import time) from
scripts/noble/item1_facetings.py: REFL["*532"], chamber_normals sign choice, ORBIT_TYPES patterns
tI=(0,a,1), tD=(a,0,1), rD=(a,1,0).

Output: returns a dict (used by prior_art.py); run standalone it prints the dict as JSON.
"""
from __future__ import annotations

import json
import math
import re
from fractions import Fraction as Fr
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
HILL = HERE.parent / "sources" / "hill2026_noble.txt"

# ---------------------------------------------------------------- (A) Hill Table 10
ROW = re.compile(r"^\s*((?:tO|tC|rC|tI|tD|rD)-(?:\d+|F))\s+([\d.]+)\s+(.+?)\s*$")
FAMILY = {"tO": "octahedral", "tC": "octahedral", "rC": "octahedral",
          "tI": "icosahedral", "tD": "icosahedral", "rD": "icosahedral"}
a = sp.Symbol("a")


def to_sympy(poly_txt: str):
    s = poly_txt.replace(" ", "")
    s = re.sub(r"a(\d+)", r"a**\1", s)
    s = re.sub(r"(\d)a", r"\1*a", s)
    return sp.sympify(s, locals={"a": a})


def parse_table10():
    lines = HILL.read_text(encoding="utf8", errors="replace").splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.strip().startswith("Table 10"))
    i1 = next(i for i, l in enumerate(lines) if l.strip().startswith("Table 11"))
    rows = []
    for l in lines[i0:i1]:
        m = ROW.match(l)
        if m:
            rows.append((m.group(1), m.group(2), m.group(3)))
    return rows


def classify(f):
    P = sp.Poly(f, a)
    deg = P.degree()
    irreducible = len(sp.factor_list(f)[1]) == 1 and sp.factor_list(f)[1][0][1] == 1
    has5 = len(sp.factor_list(f, extension=sp.sqrt(5))[1]) > 1 if deg > 1 else False
    has2 = len(sp.factor_list(f, extension=sp.sqrt(2))[1]) > 1 if deg > 1 else False
    if deg == 1:
        field = "Q"
    elif deg == 2:
        disc = sp.discriminant(f, a)
        field = f"Q({sp.sqrt(disc).simplify()})"
        field = "Q(sqrt5)" if has5 else ("Q(sqrt2)" if has2 else field)
    else:
        field = f"degree-{deg} field" + (" containing sqrt5" if has5 else "") + \
                (" containing sqrt2" if has2 else "")
    return deg, irreducible, has5, has2, field


def table10_census():
    out = []
    for name, approx, ptxt in parse_table10():
        f = to_sympy(ptxt)
        roots = [complex(r) for r in sp.Poly(f, a).nroots(n=30)]
        x = float(approx)
        err = min(abs(r - x) for r in roots)
        deg, irr, has5, has2, field = classify(f)
        out.append({"orbit": name, "family": FAMILY[name.split("-")[0]], "location": x,
                    "minpoly": str(sp.expand(f)), "degree": deg, "irreducible_over_Q": irr,
                    "root_check_abs_err": err, "sqrt5_in_Q(a)": has5, "sqrt2_in_Q(a)": has2,
                    "field_of_location": field})
    return out


# ---------------------------------------------------------------- (B) exact Q(sqrt5) arithmetic
class Q5:
    """x + y*sqrt5 with x, y rational."""
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = Fr(x), Fr(y)

    def __add__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.x + o.x, s.y + o.y)

    __radd__ = __add__

    def __neg__(s):
        return Q5(-s.x, -s.y)

    def __sub__(s, o):
        return s + (-(o if isinstance(o, Q5) else Q5(o)))

    def __rsub__(s, o):
        return Q5(o) - s

    def __mul__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.x * o.x + 5 * s.y * o.y, s.x * o.y + s.y * o.x)

    __rmul__ = __mul__

    def inv(s):
        n = s.x * s.x - 5 * s.y * s.y
        return Q5(s.x / n, -s.y / n)

    def __truediv__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return s * o.inv()

    def iszero(s):
        return s.x == 0 and s.y == 0

    def key(s):
        return (s.x, s.y)

    def __float__(s):
        return float(s.x) + float(s.y) * math.sqrt(5)


PHI5 = Q5(Fr(1, 2), Fr(1, 2))


def mat(rows):
    return [[e if isinstance(e, Q5) else Q5(e) for e in r] for r in rows]


def mmul(A, B):
    return [[sum((A[i][k] * B[k][j] for k in range(3)), Q5(0)) for j in range(3)] for i in range(3)]


def mkey(A):
    return tuple(e.key() for r in A for e in r)


def mT(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def det3(A):
    return (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
            - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
            + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))


def inv3(A):
    d = det3(A)
    C = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [x for x in range(3) if x != i]
            c = [y for y in range(3) if y != j]
            minor = A[r[0]][c[0]] * A[r[1]][c[1]] - A[r[0]][c[1]] * A[r[1]][c[0]]
            C[j][i] = minor * (1 if (i + j) % 2 == 0 else -1) / d
    return C


# Hill Def. 3.13 reflections for *532 (as in item1_facetings.REFL["*532"])
R1 = mat([[-1, 0, 0], [0, 1, 0], [0, 0, 1]])
R2 = mat([[1, 0, 0], [0, -1, 0], [0, 0, 1]])
h = Q5(Fr(1, 2))
R3 = [[h * (1 - PHI5), h * (-PHI5), h * 1],
      [h * (-PHI5), h * 1, h * (PHI5 - 1)],
      [h * 1, h * (PHI5 - 1), h * PHI5]]
I3 = mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])


def closure(gens):
    G = {mkey(I3): I3}
    frontier = [I3]
    while frontier:
        nxt = []
        for A in frontier:
            for g in gens:
                C = mmul(g, A)
                k = mkey(C)
                if k not in G:
                    G[k] = C
                    nxt.append(C)
        frontier = nxt
    return list(G.values())


def exact_normals():
    """Unit mirror normals as in item1_facetings.chamber_normals, exactly in Q(sqrt5)."""
    ns = []
    for r in (R1, R2, R3):
        P = [[(I3[i][j] - r[i][j]) * Q5(Fr(1, 2)) for j in range(3)] for i in range(3)]
        i = int(np.argmax([float(P[k][k]) for k in range(3)]))
        # sqrt(P[i][i]) must lie in Q(sqrt5): find it as s with s*s == P[i][i]
        target = P[i][i]
        s = sqrt_q5(target)
        ns.append([P[k][i] / s for k in range(3)])
    for signs in product((1, -1), repeat=3):
        N = [[e * sg for e in n] for sg, n in zip(signs, ns)]
        ok = all(float(sum((N[p][k] * N[q][k] for k in range(3)), Q5(0))) <= 1e-12
                 for p, q in ((0, 1), (0, 2), (1, 2)))
        if ok:
            return N
    raise RuntimeError("no chamber")


def sqrt_q5(t: Q5) -> Q5:
    """Square root of t in Q(sqrt5) (raises if none): solve (u+v sqrt5)^2 = x + y sqrt5."""
    x, y = t.x, t.y
    if y == 0:
        r = sp.sqrt(sp.Rational(x.numerator, x.denominator))
        if r.is_rational:
            return Q5(Fr(int(sp.numer(r)), int(sp.denom(r))))
        r5 = sp.sqrt(sp.Rational(x.numerator, 5 * x.denominator))
        if r5.is_rational:
            return Q5(0, Fr(int(sp.numer(r5)), int(sp.denom(r5))))
        raise ValueError("no sqrt")
    # u^2 + 5 v^2 = x, 2 u v = y  ->  u^2 roots of z^2 - x z + 5 y^2/4 = 0
    z = sp.Symbol("z")
    for sol in sp.solve(z ** 2 - sp.Rational(x.numerator, x.denominator) * z
                        + 5 * sp.Rational(y.numerator, y.denominator) ** 2 / 4, z):
        u = sp.sqrt(sol)
        if u.is_rational and u != 0:
            uf = Fr(int(sp.numer(u)), int(sp.denom(u)))
            v = y / (2 * uf)
            cand = Q5(uf, v)
            if (cand * cand).key() == t.key():
                return cand
            cand = Q5(-uf, -v)
            if (cand * cand).key() == t.key():
                return cand
    raise ValueError("no sqrt in Q(sqrt5)")


def qform(u, S, v):
    return sum((u[i] * S[i][j] * v[j] for i in range(3) for j in range(3)), Q5(0))


def sqrt2_location_test(G, N, a_parts, label):
    """a = alpha + beta*sqrt2 (alpha, beta rational).  Generating point p = a*u + w with
    u = N^{-1} e1, w = N^{-1} e2 (rD pattern (a,1,0)).  |p - g p|^2 = X_g + sqrt2 * Y_g, X, Y in Q(sqrt5).
    All ratios in Q(sqrt5)  <=>  all (X_g, Y_g) proportional."""
    Ninv = inv3(N)
    u = [Ninv[i][0] for i in range(3)]
    w = [Ninv[i][1] for i in range(3)]
    al, be = a_parts
    # a^2 = al^2 + 2 be^2 + 2 al be sqrt2
    a2_rat, a2_s2 = al * al + 2 * be * be, 2 * al * be
    pairs = []
    for g in G:
        S = [[(2 if i == j else 0) - g[i][j] - g[j][i] for j in range(3)] for i in range(3)]
        S = [[e if isinstance(e, Q5) else Q5(e) for e in r] for r in S]
        A = qform(u, S, u)
        B = qform(u, S, w)
        C = qform(w, S, w)
        # d = a^2 A + 2 a B + C
        X = A * Q5(a2_rat) + B * Q5(2 * al) + C
        Y = A * Q5(a2_s2) + B * Q5(2 * be)
        if not (X.iszero() and Y.iszero()):
            pairs.append((X, Y))
    ref = max(pairs, key=lambda t: abs(float(t[0])) + abs(float(t[1])))
    nonprop = sum(1 for X, Y in pairs if not (X * ref[1] - Y * ref[0]).iszero())
    n_distinct = len({(X.key(), Y.key()) for X, Y in pairs})
    # numeric cross-check of one distance against float geometry
    phi = (1 + 5 ** 0.5) / 2
    a_num = float(al) + float(be) * math.sqrt(2)
    p = np.array([a_num * float(u[i]) + float(w[i]) for i in range(3)])
    gnum = [np.array([[float(e) for e in r] for r in g]) for g in G]
    dists = sorted({round(float(np.sum((p - gg @ p) ** 2)), 9) for gg in gnum} - {0.0})
    exact_d = sorted({round(float(X) + math.sqrt(2) * float(Y), 9) for X, Y in pairs})
    return {"orbit": label, "a": f"{al} + {be}*sqrt2", "group_order": len(G),
            "n_nonzero_distance_classes": n_distinct,
            "n_pairs_not_proportional_to_reference": nonprop,
            "all_sq_distance_ratios_in_Q(sqrt5)": nonprop == 0,
            "numeric_crosscheck_distinct_sq_distances_match": dists == exact_d,
            "n_distinct_sq_distances": len(dists)}


# ---------------------------------------------------------------- (C) ladder constants
def ladder_constants(nmax=30):
    mp.mp.dps = 50
    phi = (1 + mp.sqrt(5)) / 2
    silver = 1 + mp.sqrt(2)
    F = [1, 1]
    while len(F) < nmax + 2:
        F.append(F[-1] + F[-2])
    P = [1, 2]  # Pell-type: P_{n+1} = 2 P_n + P_{n-1}; ratios -> 1 + sqrt2
    while len(P) < nmax + 2:
        P.append(2 * P[-1] + P[-2])
    fib = [(F[n + 1], F[n], float(abs(phi - mp.mpf(F[n + 1]) / F[n]) * F[n] ** 2)) for n in (2, 5, 10, 20, nmax)]
    pell = [(P[n + 1], P[n], float(abs(silver - mp.mpf(P[n + 1]) / P[n]) * P[n] ** 2)) for n in (2, 5, 10, 20, nmax)]
    return {"fibonacci": {"rows_(F_{n+1},F_n,|phi-ratio|*F_n^2)": fib, "limit_1/sqrt5": float(1 / mp.sqrt(5))},
            "pell_silver": {"rows_(P_{n+1},P_n,|(1+sqrt2)-ratio|*P_n^2)": pell,
                            "limit_1/(2sqrt2)": float(1 / (2 * mp.sqrt(2)))}}


def run():
    census = table10_census()
    G = closure([R1, R2, R3])
    N = exact_normals()
    checks = [sqrt2_location_test(G, N, (Fr(0), Fr(1, 2)), "rD-3 (a = 1/sqrt2 = 0 + (1/2) sqrt2)"),
              sqrt2_location_test(G, N, (Fr(1), Fr(1)), "rD-8 (a = 1 + sqrt2)")]
    # control: an rD orbit with a in Q(sqrt5) must pass (rD-2: a = phi - 1 is not of the form
    # alpha + beta sqrt2 -> use rD-5: a = 1 rational) -> ratios trivially in Q(sqrt5)
    checks.append(sqrt2_location_test(G, N, (Fr(1), Fr(0)), "control rD-5 (a = 1)"))
    tally = {}
    for r in census:
        key = (r["family"], r["field_of_location"])
        tally[" | ".join(key)] = tally.get(" | ".join(key), 0) + 1
    return {"hill_table10_census": census, "hill_table10_tally": tally,
            "icosahedral_sqrt2_location_checks": checks, "ladder_constants": ladder_constants()}


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, default=str))
