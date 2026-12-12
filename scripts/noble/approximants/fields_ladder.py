"""
fields_ladder.py -- ITEM A of the 'rational approximant' thread: field census of Hill's 146 noble polyhedra and
the Fibonacci / Lucas / Pell approximant ladders of the ones whose coordinates lie in a real quadratic field.

Question.  Do lattice maps act as a rational-approximation machine for the noble polyhedra?  Before any
dynamics: WHICH noble polyhedra can be approximated by a one-parameter ladder phi -> F_{n+1}/F_n (or
sqrt2 -> Pell convergents), and how good are the rungs?

(a) Field census.  Every noble polyhedron of Hill (arXiv:2607.28711) is a faceting of one vertex orbit
    V = G.p of a reflection group G in {*332, *432, *532} (Hill's frames: *532 has the three coordinate planes
    as mirrors, so I_h is generated over Q(sqrt5) and I_h n O_h = T_h = signed even-cyclic permutations; *432 and
    *332 are the standard cube frame).  The generating point is p = N^{-1}(a, b, c) where N holds the unit
    mirror normals and (a, b, c) are Hill's mirror distances (Sec. 3.2; c = 1 or 0, a, b from Appendix B).
      * field of definition F = Q(all coordinate ratios of all vertices).
        - *532: N has entries in Q(sqrt5), so F <= Q(sqrt5)(a, b); a, b are ratios of Q(sqrt5)-linear forms in p,
          and F contains phi = trace of a 5-fold rotation written in a vertex basis; hence F = Q(sqrt5, a, b).
        - *432: normals e1, (e1-e2)/sqrt2, (e2-e3)/sqrt2 (signs aside): F = Q(a/sqrt2, b) for sC/gC (a,b,1),
          Q(a/sqrt2) for tC (a,1,0) and rC (a,0,1), Q(a) for tO (0,a,1), Q for T, O, C.
        Degrees are computed with exact factorisation (sympy, over Q(sqrt5)) of Hill's minimal polynomials
        and a PSLQ tower (mpmath, 500 digits) whose every relation is re-verified to >= 450 digits; when b is
        found in Q(sqrt5)(a) the relation is also checked EXACTLY (g_b(h(x)) = 0 mod g_a(x) over Q(sqrt5)).
      * coordinate-module rank r = dim_Q span_Q{all vertex coordinates} (scale invariant).  For *532,
        M = Q(phi) p_x + Q(phi) p_y + Q(phi) p_z, so r = 2 dim_{Q(phi)} span{1, a, b} in {2, 4, 6}; for *432,
        r = dim_Q span{p_x, p_y, p_z}.  The vertex set lives in M^3 = Q^{3r} (r = 2: Z[phi]^3 = Z^6, the
        icosahedral module).  A T_h-equivariant rational 'substitution' approximant is any Q-linear map
        M -> Q applied coordinatewise; it needs r - 1 rational parameters.  So r (not [F:Q]) is what decides
        whether a ONE-parameter ladder exists.
(b) Ladders for every polyhedron with r = 2 and F real quadratic (F = Q(phi): Fibonacci and Lucas; F = Q(sqrt2):
    Pell), plus one r = 2 cubic case (tO-1.1, continued-fraction convergents of the cubic a) for contrast.
    Normalisation: vertex coordinates scaled into Z[w]^3 (w = phi or sqrt2), divided by the gcd of all coordinates
    (Z[w] is norm-Euclidean, so this is canonical up to a unit), and the unit power fixed by minimal total
    coefficient height.  Multiplying by the fundamental unit only shifts the ladder by one rung (checked).
    Rung n: w -> num_n/den_n, integer coordinates x*den_n + y*num_n.  Measured per rung:
      (1) planarity defect   max_face max_vertex dist(vertex, least-squares plane) / circumradius;
      (2) isohedrality defect max_face min_{O in O(3), dihedral relabelling} RMS(O F_0 - F) / R (about the centre);
          (2') isogonality defect, the same for vertex stars (vertex + neighbours in vertex-figure order);
      (3) lattice part Gamma_lat = Gamma(P) n O_h acts on the rung with the same permutations (exact);
          number of Gamma_lat-orbits on vertices and faces;
      (4) Hill nondegeneracy (Def. 2.3): distinct vertices, planar faces (exact integer test), every edge in two
          faces, no coplanar faces sharing an edge; exact symmetry group of the rung (float candidates from
          item1_facetings.point_symmetry_group, each re-verified in rational arithmetic) -> noble or not;
      (5) fit defect_n ~ C lambda^n over n = 6..14 and compare lambda with phi^-2 = 0.381966 / (1+sqrt2)^-2;
      (6) faces planar at EVERY rung.  Lemma (elementary): for vertices v_i = x_i + w y_i, every 3x3 determinant of
          difference vectors at w -> q is a polynomial D(q) in Q[q] of degree <= 3 with D(w) = 0, hence divisible by
          the minimal polynomial of w; so a face is either planar for EVERY rational q or for AT MOST ONE.  14 rungs
          therefore classify every face rigorously (planar at >= 4 rungs => identically planar).  Sufficient for
          'always planar': triangle, lift (x_i, y_i) of affine rank <= 2 in Q^6, or a rational normal direction.
    Check: rung n = 2 of the small stellated dodecahedron vs the skew {5,5} of lattice_3d.py.
(D) rank-2 cubic case tO-1.1 (a^3 - a^2 - 2a - 1 = 0): one-parameter ladder by CF convergents of a.
(E) rank-4 case rD-3.1 (Q(sqrt5, sqrt2)): product ladder vs LLL simultaneous approximation, defect vs H.
Prior art (checked, see log section F): the substitution phi -> F(n+1)/F(n) in a Z[phi]^3 = Z^6 description is the
standard rational-approximant construction of icosahedral quasicrystals (Elser-Henley 1985; Goldman-Kelton 1993),
whose cubic approximants keep m-3 = T_h; Goucher ('Rational approximations to Platonic solids', cp4space 2013)
gives exactly our I- and D-orbit rungs (even perms of (0, F_n, F_{n+1}); (y,y,y) and (x,z,0) with x<y<z consecutive
Fibonacci, faces not planar); Coxeter's pyritohedral icosahedra (0, +-1, +-t) and Jessen's icosahedron (same 12
points as rung 2, different faces).  Nothing about dynamics is done here.
Outputs (this folder): fields_ladder.log, fields_ladder.json, fields_ladder_kepler.png, fields_ladder_defects.png
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/fields_ladder.py
Reuses (imports, does not modify) scripts/noble/item1_facetings.py.  Nothing here concerns 3x+1 or RH.
"""
from __future__ import annotations

import json
import math
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import reduce
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
NOBLE = HERE.parent
sys.path.insert(0, str(NOBLE))
import item1_facetings as IF  # noqa: E402

LOG = HERE / "fields_ladder.log"
OUT = HERE / "fields_ladder.json"
FIG_K = HERE / "fields_ladder_kepler.png"
FIG_D = HERE / "fields_ladder_defects.png"

_log: list[str] = []


def log(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    _log.append(s)


DPS = 500          # working precision for algebraic numbers
PSLQ_DPS = 320     # precision handed to PSLQ
X = sp.Symbol("x")
PHI_F = (1 + 5 ** 0.5) / 2
NRUNG = 14


# ============================================================================================================
# A. field census
# ============================================================================================================
def hp_root(cs, x0, dps=DPS):
    """Newton-refine a real root of the integer polynomial cs (highest first) from x0 to dps digits."""
    d = [c * (len(cs) - 1 - i) for i, c in enumerate(cs[:-1])]
    with mp.workdps(dps + 30):
        x = mp.mpf(x0)
        for _ in range(80):
            x2 = x - IF.peval(cs, x) / IF.peval(d, x)
            if abs(x2 - x) < mp.mpf(10) ** (-(dps + 10)):
                x = x2
                break
            x = x2
    return x


def exact_normals_mp(gname):
    """Unit mirror normals of Hill's chamber, exact formulas evaluated at DPS, signs matched to item1_facetings."""
    Nf = IF.chamber_normals(IF.REFL[gname])
    with mp.workdps(DPS + 30):
        phi = (1 + mp.sqrt(5)) / 2
        h = mp.sqrt(2) / 2
        if gname == "*532":
            cand = [[1, 0, 0], [0, 1, 0], [phi / 2, mp.mpf(1) / 2, -(phi - 1) / 2]]
        elif gname == "*432":
            cand = [[1, 0, 0], [h, -h, 0], [0, h, -h]]
        else:  # *332
            cand = [[h, -h, 0], [h, h, 0], [0, h, -h]]
        rows = []
        for c, nf in zip(cand, Nf):
            c = [mp.mpf(t) for t in c]
            s = 1 if sum(float(ci) * ni for ci, ni in zip(c, nf)) > 0 else -1
            rows.append([s * t for t in c])
            assert max(abs(float(s * t) - ni) for t, ni in zip(c, nf)) < 1e-12, (gname, c, nf)
    return rows


def gen_point_mp(gname, vals):
    N = exact_normals_mp(gname)
    with mp.workdps(DPS + 30):
        return list(mp.lu_solve(mp.matrix(N), mp.matrix([mp.mpf(v) for v in vals])))


def find_relation(vec, dps=PSLQ_DPS, maxcoeff=10 ** 80):
    """PSLQ at dps digits; verify the relation at the full precision of vec (>= DPS - 50 digits)."""
    with mp.workdps(dps):
        rel = mp.pslq([+v for v in vec], maxcoeff=maxcoeff, maxsteps=400000)
    if rel is None:
        return None, None
    with mp.workdps(DPS):
        terms = [c * v for c, v in zip(rel, vec)]
        res = abs(mp.fsum(terms))
        scale = max(abs(t) for t in terms)
        rel_res = res / scale if scale else mp.mpf(0)
    ok = rel_res < mp.mpf(10) ** (-(DPS - 60))
    return (rel if ok else None), float(mp.log10(rel_res)) if rel_res > 0 else -9999.0


def q_rank(vals):
    """dim_Q span of the given high-precision reals (greedy, PSLQ-verified)."""
    basis = []
    for v in vals:
        if abs(v) < mp.mpf(10) ** (-(DPS - 50)):
            continue
        if not basis:
            basis.append(v)
            continue
        rel, _ = find_relation(basis + [v])
        if rel is not None and rel[-1] != 0:
            continue
        basis.append(v)
    return len(basis), basis


def factor_over_sqrt(cs, val, D):
    """Exact factor (over Q(sqrt D)) of the integer polynomial cs vanishing at val; returns (Poly, degree)."""
    f = sp.Poly(cs, X).as_expr()
    best = None
    for g, _m in sp.factor_list(f, X, extension=sp.sqrt(D))[1]:
        gp = sp.Poly(g, X)
        with mp.workdps(60):
            cv = [mp.mpf(sp.N(c, 70)) for c in gp.all_coeffs()]
            r = abs(IF.peval(cv, val)) / max(abs(c) for c in cv)
        if best is None or r < best[0]:
            best = (r, gp)
    return best[1], best[1].degree()


def minpoly_over_Q_of_scaled(cs, val, scale_sq):
    """Minimal polynomial over Q of alpha = a / sqrt(scale_sq) (a root of cs), via a resultant."""
    y = sp.Symbol("y")
    fa = sp.Poly(cs, y).as_expr()
    R = sp.resultant(fa, y ** 2 - scale_sq * X ** 2, y)
    best = None
    for g, _m in sp.factor_list(R, X)[1]:
        gp = sp.Poly(g, X)
        cv = [int(c) for c in gp.all_coeffs()]
        with mp.workdps(60):
            r = abs(IF.peval(cv, val)) / max(abs(c) for c in cv)
        if best is None or r < best[0]:
            best = (r, cv)
    return best[1]


def tower(gens, known_deg=None):
    """Field degree [Q(gens):Q] via a PSLQ tower.  gens = [(name, value, degree_bound)].  Returns degree,
    per-step degrees and the relations found."""
    basis = [mp.mpf(1)]
    steps = []
    for g in gens:
        name, val, dbound = g[:3]
        kmin = g[3] if len(g) > 3 else 1
        kfound, rel_found, logres = None, None, None
        for k in range(kmin, dbound + 1):
            with mp.workdps(DPS):
                vec = [val ** k] + [bb * val ** j for j in range(k) for bb in basis]
            if len(vec) > 60:
                break
            rel, lr = find_relation(vec)
            if rel is not None and rel[0] != 0:
                kfound, rel_found, logres = k, rel, lr
                break
        if kfound is None:
            steps.append({"gen": name, "degree_over_previous": None, "note": "no relation found (lower bound)"})
            return None, steps
        steps.append({"gen": name, "degree_over_previous": kfound, "log10_rel_residual": logres,
                      "max_coeff_digits": len(str(max(abs(c) for c in rel_found)))})
        with mp.workdps(DPS):
            basis = [bb * val ** j for j in range(kfound) for bb in basis]
    return len(basis), steps


def exact_membership_check(ga: sp.Poly, gb: sp.Poly, rel, k_a, D):
    """rel: integer relation c0*b + sum_{j<k_a} (c_{j,0} + c_{j,1} sqrt D) a^j = 0 found with basis order
    [1, sqrt D] (x) [a^0..a^{k_a-1}] (outer loop a-power, inner loop sqrtD-power, as built by tower()).
    Build h(x) with b = h(a) and test g_b(h(x)) == 0 mod g_a(x) exactly over Q(sqrt D)."""
    s = sp.sqrt(D)
    c0 = rel[0]
    coeffs = rel[1:]
    # tower basis after gens [sqrtD, a]: [1, s] then times a^j  ->  index = j*2 + e
    h = 0
    for j in range(k_a):
        for e in range(2):
            h += sp.Rational(-coeffs[j * 2 + e], c0) * s ** e * X ** j
    K = sp.QQ.algebraic_field(s)
    hp = sp.Poly(sp.expand(h), X, domain=K)
    gbp = sp.Poly(gb.as_expr(), X, domain=K)
    gap = sp.Poly(ga.as_expr(), X, domain=K)
    comp = gbp.compose(hp)
    rem = comp.rem(gap)
    return rem.is_zero


def quadratic_structure(gp: sp.Poly, D=5):
    """For a monic-able quadratic g over Q(sqrt5): Galois type of Q(sqrt5)(root) over Q."""
    c = gp.all_coeffs()
    beta, gamma = c[1] / c[0], c[2] / c[0]
    Delta = sp.expand(sp.radsimp(beta ** 2 - 4 * gamma))
    s = sp.sqrt(D)
    y = sp.expand(Delta).coeff(s)
    xr = sp.expand(Delta - y * s)
    Nm = sp.Rational(xr) ** 2 - D * sp.Rational(y) ** 2
    Tr = 2 * sp.Rational(xr)

    def is_sq(q):
        q = sp.Rational(q)
        return q >= 0 and sp.sqrt(q).is_rational
    if is_sq(Nm):
        for sg in (1, -1):
            val = Tr + sg * 2 * sp.sqrt(Nm)
            if val != 0:
                dd = sp.Rational(val)
                sf = sp.factorint(dd.p * dd.q)
                d = int(np.prod([p ** (e % 2) for p, e in sf.items()])) * (1 if dd > 0 else -1)
                sf5 = sp.factorint(abs(5 * d))
                d5 = int(np.prod([p ** (e % 2) for p, e in sf5.items()])) * (1 if d > 0 else -1)
                dm = min((d, d5), key=abs)
                return {"type": "V4 biquadratic", "field": f"Q(sqrt5, sqrt{dm})",
                        "quadratic_subfields": sorted({5, d, d5}), "Delta": str(Delta)}
        return {"type": "V4 biquadratic", "field": "?", "Delta": str(Delta)}
    if is_sq(Nm / D):
        return {"type": "C4 cyclic quartic", "Delta": str(Delta)}
    return {"type": "D4 (non-Galois quartic)", "Delta": str(Delta), "norm": str(Nm)}


def census_orbit(name, ot, row):
    gname, pat, chiral = IF.ORBIT_TYPES[ot]
    fam = {"*532": "ico", "*432": "oct", "*332": "tet"}[gname]
    out = {"orbit": name, "family": fam, "chiral_orbit": chiral}
    a = b = None
    if row is not None:
        a = hp_root(row["a_poly"], row["a_refined"])
        out["a_poly"] = row["a_poly_text"]
        if "b_poly" in row:
            b = hp_root(row["b_poly"], row["b_refined"])
            out["b_poly"] = row["b_poly_text"]
        out["printed_approx_off_polynomial"] = bool(max(row.get("a_relres_at_approx", 0),
                                                        row.get("b_relres_at_approx", 0)) > 1e-10)
    vals = []
    for t in pat:
        vals.append({"0": 0, "1": 1, "a": a, "b": b}[t] if isinstance(t, str) else t)
    p = gen_point_mp(gname, vals)
    pf = np.array([float(t) for t in p])
    if row is not None or True:
        pif = IF.generating_point(gname, *[float(v) for v in vals])
        out["gen_point_check"] = float(np.abs(pf - pif).max())
    with mp.workdps(DPS):
        phi = (1 + mp.sqrt(5)) / 2
        elems = list(p) + ([phi * t for t in p] if fam == "ico" else [])
    r, _ = q_rank(elems)
    out["module_rank"] = r
    out["ladder_parameters"] = r - 1
    # ---- field
    if fam == "tet" or (row is None and fam == "oct"):
        out.update(field_degree=1, field="Q", deg_over_K0=1)
        return out, p
    if row is None and fam == "ico":
        out.update(field_degree=2, field="Q(sqrt5)", deg_over_K0=1)
        return out, p
    gens = []
    exact = {}
    if fam == "ico":
        with mp.workdps(DPS):
            s5 = mp.sqrt(5)
        gens.append(("sqrt5", s5, 2, 2))
        ga, ka = factor_over_sqrt(row["a_poly"], a, 5)
        exact["a_factor_over_Q(sqrt5)"] = str(ga.as_expr())
        exact["deg_a_over_Q(sqrt5)"] = ka
        gens.append(("a", a, ka, ka))
        if b is not None:
            gb, kb = factor_over_sqrt(row["b_poly"], b, 5)
            exact["deg_b_over_Q(sqrt5)"] = kb
            exact["b_factor_over_Q(sqrt5)"] = str(gb.as_expr())
            gens.append(("b", b, kb))
    else:
        if ot == "tO":
            gens.append(("a", a, len(row["a_poly"]) - 1, len(row["a_poly"]) - 1))
            exact["generator_minpoly"] = {"a": row["a_poly"]}
        else:
            with mp.workdps(DPS):
                al = a / mp.sqrt(2)
            mpa = minpoly_over_Q_of_scaled(row["a_poly"], al, 2)
            exact["generator_minpoly"] = {"a/sqrt2": mpa}
            gens.append(("a/sqrt2", al, len(mpa) - 1, len(mpa) - 1))
            if b is not None:
                gens.append(("b", b, len(row["b_poly"]) - 1))
    deg, steps = tower(gens)
    out["field_degree"] = deg
    out["tower"] = steps
    out["exact"] = exact
    # exact cross-check of b in Q(sqrt5)(a)
    if fam == "ico" and b is not None and deg is not None:
        ka = exact["deg_a_over_Q(sqrt5)"]
        if steps[2]["degree_over_previous"] == 1 and steps[1]["degree_over_previous"] == ka:
            with mp.workdps(DPS):
                vec = [b] + [s5 ** e * a ** j for j in range(ka) for e in range(2)]
            rel, _ = find_relation(vec)
            if rel is not None and rel[0] != 0:
                ga, _ = factor_over_sqrt(row["a_poly"], a, 5)
                gb, _ = factor_over_sqrt(row["b_poly"], b, 5)
                out["b_in_Q(sqrt5,a)_exact"] = bool(exact_membership_check(ga, gb, rel, ka, 5))
    # labels
    if fam == "ico":
        m = deg // 2 if deg else None
        out["deg_over_K0"] = m
        if m == 1:
            lab = "Q(sqrt5)"
        elif m == 2:
            gq = None
            for g_name in ("a", "b"):
                kk = exact.get(f"deg_{g_name}_over_Q(sqrt5)")
                if kk == 2:
                    gq = factor_over_sqrt(row[f"{g_name}_poly"], a if g_name == "a" else b, 5)[0]
                    break
            st = quadratic_structure(gq) if gq is not None else {"type": "?"}
            out["quartic_structure"] = st
            lab = "quadratic over Q(sqrt5): " + st["type"] + (" " + st["field"] if "field" in st else "")
        elif m == 3:
            lab = "cubic over Q(sqrt5)"
        else:
            lab = f"degree {m} over Q(sqrt5)" if m else "undetermined"
    else:
        out["deg_over_K0"] = deg
        if deg == 1:
            lab = "Q"
        elif deg == 2:
            # which quadratic field?
            g0 = gens[0]
            with mp.workdps(DPS):
                s2 = mp.sqrt(2)
            rel, _ = find_relation([g0[1], mp.mpf(1), s2])
            lab = "Q(sqrt2)" if rel is not None and rel[0] != 0 else "other real quadratic"
        elif deg == 3:
            lab = "cubic over Q"
        else:
            lab = f"degree {deg} over Q" if deg else "undetermined"
    out["field"] = lab
    # every coordinate ratio of p lies in the field: checked by membership in the tower basis
    return out, p


def field_census():
    log("== A. FIELD CENSUS of Hill's 146 noble polyhedra")
    B = IF.parse_appendix_b()
    rows = {r["orbit"]: r for r in B}
    mp.mp.dps = 30
    fac = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))
    polys = fac["polyhedra"]
    orbit_names = [k for k, v in polys.items() if v]
    log(f"  orbits carrying noble polyhedra: {len(orbit_names)}; polyhedra: {sum(len(polys[k]) for k in orbit_names)}")
    census = {}
    P = {}
    t0 = time.time()
    for name in orbit_names:
        ot = name.split("-")[0] if "-" in name else name
        row = rows.get(name)
        c, p = census_orbit(name, ot, row)
        census[name] = c
        P[name] = p
    log(f"  computed in {time.time() - t0:.0f}s; generating-point check vs item1_facetings: max |dp| = "
        f"{max(c['gen_point_check'] for c in census.values()):.1e}")
    bad_b = [k for k, c in census.items() if c.get("b_in_Q(sqrt5,a)_exact") is False]
    nb = sum(1 for c in census.values() if "b_in_Q(sqrt5,a)_exact" in c)
    log(f"  2-parameter icosahedral orbits with b in Q(sqrt5)(a) EXACTLY verified: "
        f"{sum(1 for c in census.values() if c.get('b_in_Q(sqrt5,a)_exact'))}/{nb}; failures {bad_b}")
    undet = [k for k, c in census.items() if c.get("field_degree") is None]
    log(f"  orbits with undetermined degree: {undet}")
    flagged = [k for k, c in census.items() if c.get("printed_approx_off_polynomial")]
    log(f"  orbits whose printed approximation is off its printed polynomial (field reported for the root that "
        f"item1_facetings used, which reproduces a polyhedron of Hill's type): {flagged}")
    log("\n  per orbit: family | field | [F:Q] | module rank r | ladder parameters r-1 | polyhedra")
    for name, c in census.items():
        syms = [q["hill_symbol"] for q in polys[name]]
        log(f"   {name:6s} {c['family']:3s} | {c['field']:40s} | [F:Q]={c['field_degree']} | r={c['module_rank']}"
            f" | {c['ladder_parameters']} | {' '.join(syms)}")
    # per polyhedron tallies
    per_poly = []
    for name in orbit_names:
        for q in polys[name]:
            c = census[name]
            per_poly.append({"hill_symbol": q["hill_symbol"], "orbit": name, "family": c["family"],
                             "field": c["field"], "field_degree": c["field_degree"],
                             "module_rank": c["module_rank"], "p": q["p"], "q": q["q"], "V": q["V"],
                             "F": q["F"], "symmetry": q["symmetry"], "face_label": q["face"]["label"]})

    def bucket(r):
        f = r["field"]
        if f in ("Q", "Q(sqrt2)", "Q(sqrt5)"):
            return f
        if f.startswith("quadratic over Q(sqrt5)"):
            return "quadratic over Q(sqrt5)"
        if f == "cubic over Q(sqrt5)":
            return "cubic over Q(sqrt5)"
        if f == "cubic over Q":
            return "cubic over Q"
        return "higher"
    tb = Counter(bucket(r) for r in per_poly)
    log("\n  TALLY over the 146 polyhedra by field bucket:", dict(tb))
    log("  by (family, field):", dict(Counter((r["family"], r["field"]) for r in per_poly)))
    log("  by [F:Q]:", dict(sorted(Counter(r["field_degree"] for r in per_poly).items(), key=lambda t: (t[0] is None, t[0] or 0))))
    log("  by module rank r (ladder parameters r-1):", dict(sorted(Counter(r["module_rank"] for r in per_poly).items())))
    log("  by (family, r):", dict(sorted(Counter((r["family"], r["module_rank"]) for r in per_poly).items())))
    fib = [r["hill_symbol"] for r in per_poly if r["field"] == "Q(sqrt5)"]
    pell = [r["hill_symbol"] for r in per_poly if r["field"] == "Q(sqrt2)"]
    rat = [r["hill_symbol"] for r in per_poly if r["field"] == "Q"]
    cub = [(r["hill_symbol"], r["field"], r["module_rank"]) for r in per_poly if "cubic" in r["field"]]
    log(f"  Fibonacci-approximable (all coordinates in Q(phi)): {len(fib)}: {fib}")
    log(f"  Pell-approximable (Q(sqrt2)): {len(pell)}: {pell}")
    log(f"  rational (exact lattice polyhedra up to scale): {rat}")
    log(f"  cubic fields: {cub}")
    one_param_nonquad = [(r["hill_symbol"], r["field"]) for r in per_poly
                         if r["module_rank"] == 2 and r["field"] not in ("Q(sqrt5)", "Q(sqrt2)")]
    log(f"  module rank 2 but field not Q(phi)/Q(sqrt2) (1-parameter ladder by CF convergents): {one_param_nonquad}")
    quart = Counter(census[r["orbit"]].get("quartic_structure", {}).get("field", census[r["orbit"]].get("quartic_structure", {}).get("type"))
                    for r in per_poly if r["field"].startswith("quadratic over"))
    log(f"  quadratic-over-Q(sqrt5) fields among polyhedra: {dict(quart)}")
    return census, per_poly, P


# ============================================================================================================
# B. exact quadratic-field arithmetic and the ladders
# ============================================================================================================
class QF:
    """Q(w), w^2 = U + V w.  Elements are pairs (x, y) of Fractions meaning x + y w."""

    def __init__(self, U, V, name, wval, D):
        self.U, self.V, self.name, self.w, self.D = Fr(U), Fr(V), name, wval, D

    def add(self, a, b):
        return (a[0] + b[0], a[1] + b[1])

    def sub(self, a, b):
        return (a[0] - b[0], a[1] - b[1])

    def mul(self, a, b):
        return (a[0] * b[0] + self.U * a[1] * b[1], a[0] * b[1] + a[1] * b[0] + self.V * a[1] * b[1])

    def norm(self, a):
        return a[0] * a[0] + self.V * a[0] * a[1] - self.U * a[1] * a[1]

    def inv(self, a):
        n = self.norm(a)
        return ((a[0] + self.V * a[1]) / n, -a[1] / n)

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def f(self, a):
        return float(a[0]) + float(a[1]) * self.w

    def from_sqrtD(self, xr, yr):
        """x + y sqrt(D) -> (x', y') in the w basis."""
        if self.name == "phi":            # sqrt5 = 2 phi - 1
            return (Fr(xr) - Fr(yr), 2 * Fr(yr))
        return (Fr(xr), Fr(yr))


KPHI = QF(1, 1, "phi", PHI_F, 5)
KS2 = QF(2, 0, "sqrt2", 2 ** 0.5, 2)
ZERO, ONE = (Fr(0), Fr(0)), (Fr(1), Fr(0))


def det3(K, M):
    (a, b, c), (d, e, f), (g, h, i) = M
    m = K.mul
    t1 = m(a, K.sub(m(e, i), m(f, h)))
    t2 = m(b, K.sub(m(d, i), m(f, g)))
    t3 = m(c, K.sub(m(d, h), m(e, g)))
    return K.add(K.sub(t1, t2), t3)


def solve3(K, M, rhs):
    D = det3(K, M)
    out = []
    for j in range(3):
        Mj = [list(r) for r in M]
        for i in range(3):
            Mj[i][j] = rhs[i]
        out.append(K.div(det3(K, Mj), D))
    return out


def matmul_exact(K, A, B):
    return tuple(tuple(reduce(K.add, (K.mul(A[i][k], B[k][j]) for k in range(3)), ZERO) for j in range(3))
                 for i in range(3))


def matvec_exact(K, A, v):
    return tuple(reduce(K.add, (K.mul(A[i][k], v[k]) for k in range(3)), ZERO) for i in range(3))


def exact_group(K, gname):
    h = (Fr(1, 2), Fr(0))
    if gname == "*532":                 # entries of Hill's r3 in Q(phi): (1-phi)/2, -phi/2, 1/2, (phi-1)/2, phi/2
        e = lambda x, y: (Fr(x), Fr(y))  # noqa: E731
        r1 = ((e(-1, 0), ZERO, ZERO), (ZERO, ONE, ZERO), (ZERO, ZERO, ONE))
        r2 = ((ONE, ZERO, ZERO), (ZERO, e(-1, 0), ZERO), (ZERO, ZERO, ONE))
        r3 = ((e(Fr(1, 2), Fr(-1, 2)), e(0, Fr(-1, 2)), h), (e(0, Fr(-1, 2)), h, e(Fr(-1, 2), Fr(1, 2))),
              (h, e(Fr(-1, 2), Fr(1, 2)), e(0, Fr(1, 2))))
        gens = [r1, r2, r3]
    else:
        gens = []
        for Mf in IF.REFL[gname]:
            gens.append(tuple(tuple((Fr(int(round(t))), Fr(0)) for t in row) for row in Mf))
    I3 = ((ONE, ZERO, ZERO), (ZERO, ONE, ZERO), (ZERO, ZERO, ONE))
    seen = {I3}
    frontier = [I3]
    while frontier:
        nxt = []
        for A in frontier:
            for g in gens:
                C = matmul_exact(K, g, A)
                if C not in seen:
                    seen.add(C)
                    nxt.append(C)
        frontier = nxt
    return list(seen)


def exact_normals(K, gname):
    Nf = IF.chamber_normals(IF.REFL[gname])
    if gname == "*532":
        cand = [[ONE, ZERO, ZERO], [ZERO, ONE, ZERO], [(Fr(0), Fr(1, 2)), (Fr(1, 2), Fr(0)), (Fr(1, 2), Fr(-1, 2))]]
    else:   # sqrt2/2 = (0, 1/2) in Q(sqrt2)
        h, mh = (Fr(0), Fr(1, 2)), (Fr(0), Fr(-1, 2))
        cand = {"*432": [[ONE, ZERO, ZERO], [h, mh, ZERO], [ZERO, h, mh]],
                "*332": [[h, mh, ZERO], [h, h, ZERO], [ZERO, h, mh]]}[gname]
    rows = []
    for c, nf in zip(cand, Nf):
        cf = np.array([K.f(t) for t in c])
        s = 1 if cf @ nf > 0 else -1
        assert np.abs(s * cf - nf).max() < 1e-12
        rows.append([(s * t[0], s * t[1]) for t in c])
    return rows


def exact_param(cs, approx, K):
    """Root of integer polynomial cs near approx, as an element of K (None if not in K)."""
    f = sp.Poly(cs, X).as_expr()
    s = sp.sqrt(K.D)
    for g, _m in sp.factor_list(f, X, extension=s)[1]:
        gp = sp.Poly(g, X)
        if gp.degree() != 1:
            continue
        c1, c0 = gp.all_coeffs()
        r = sp.expand(sp.radsimp(-c0 / c1))
        if abs(float(r) - approx) > 1e-9:
            continue
        y = r.coeff(s)
        xr = sp.expand(r - y * s)
        return K.from_sqrtD(sp.Rational(xr), sp.Rational(y))
    return None


def exact_orbit(name, ot, row, K):
    gname, pat, chiral = IF.ORBIT_TYPES[ot]
    a = b = None
    if row is not None:
        a = exact_param(row["a_poly"], row["a_refined"], K)
        if "b_poly" in row:
            b = exact_param(row["b_poly"], row["b_refined"], K)
    vals = []
    for t in pat:
        if isinstance(t, str):
            vals.append({"0": ZERO, "1": ONE, "a": a, "b": b}[t])
        else:
            vals.append((Fr(t), Fr(0)))
    assert all(v is not None for v in vals), (name, vals)
    N = exact_normals(K, gname)
    p = tuple(solve3(K, N, vals))
    G = exact_group(K, gname)
    if chiral:
        G = [g for g in G if K.f(det3(K, g)) > 0]
    V = []
    seen = set()
    for g in G:
        v = matvec_exact(K, g, p)
        if v not in seen:
            seen.add(v)
            V.append(v)
    return V, p, len(G)


# ---------- Z[w] gcd / normalisation
def zround(K, a):
    return (Fr(round(a[0])), Fr(round(a[1])))


def zgcd(K, a, b):
    while b != ZERO:
        q = zround(K, K.div(a, b))
        a, b = b, K.sub(a, K.mul(q, b))
    return a


def normalise(K, V):
    coords = [c for v in V for c in v]
    den = reduce(math.lcm, [t.denominator for c in coords for t in c], 1)
    W = [tuple((t[0] * den, t[1] * den) for t in v) for v in V]
    g = reduce(lambda u, w: zgcd(K, u, w), [c for v in W for c in v if c != ZERO])
    W = [tuple(K.div(c, g) for c in v) for v in W]
    assert all(t.denominator == 1 for v in W for c in v for t in c)
    unit = (Fr(0), Fr(1)) if K.name == "phi" else (Fr(1), Fr(1))
    uinv = K.inv(unit)
    best = None
    for k in range(-10, 11):
        u = ONE
        for _ in range(abs(k)):
            u = K.mul(u, unit if k > 0 else uinv)
        Wk = [tuple(K.mul(u, c) for c in v) for v in W]
        height = sum(abs(t) for v in Wk for c in v for t in c)
        size = max(abs(K.f(c)) for v in Wk for c in v)
        key = (height, size, abs(k))
        if best is None or key < best[0]:
            best = (key, k, Wk)
    _, k, Wk = best
    x = np.array([[int(c[0]) for c in v] for v in Wk], dtype=object)
    y = np.array([[int(c[1]) for c in v] for v in Wk], dtype=object)
    return x, y, k


# ---------- convergent sequences
def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def luc(n):
    a, b = 2, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def ladder_seq(kind, n):
    """(num, den) of the rung-n rational replacing w."""
    if kind == "fib":
        return fib(n + 1), fib(n)
    if kind == "luc":
        return luc(n + 1), luc(n)
    if kind == "pell":   # convergents of sqrt2: 1/1, 3/2, 7/5, 17/12, ...
        h, k = 1, 1
        for _ in range(n - 1):
            h, k = h + 2 * k, h + k
        return h, k
    raise ValueError(kind)


# ---------- geometry at a rung
def int_rank_affine(P):
    """Affine rank of integer points (list of tuples), exact."""
    P = [tuple(int(t) for t in r) for r in P]
    D = [tuple(a - b for a, b in zip(r, P[0])) for r in P[1:]]
    D = [d for d in D if any(d)]
    if not D:
        return 0
    u = D[0]
    cr = None
    for d in D[1:]:
        c = (u[1] * d[2] - u[2] * d[1], u[2] * d[0] - u[0] * d[2], u[0] * d[1] - u[1] * d[0])
        if any(c):
            cr = c
            break
    if cr is None:
        return 1
    return 3 if any(sum(a * b for a, b in zip(cr, d)) for d in D) else 2


def rank_Q(vectors):
    """Exact rank over Q of integer vectors."""
    M = sp.Matrix([[int(t) for t in v] for v in vectors]) if vectors else sp.zeros(0, 0)
    return M.rank() if vectors else 0


def plane_defect(P):
    c = P.mean(axis=0)
    _, _, vt = np.linalg.svd(P - c)
    return float(np.abs((P - c) @ vt[-1]).max())


def procrustes(A, B):
    """min over orthogonal Q (reflections allowed) of RMS(A Q - B), rows = points, no translation."""
    U, _, Vt = np.linalg.svd(A.T @ B)
    Q = U @ Vt
    return float(np.sqrt(np.mean(np.sum((A @ Q - B) ** 2, axis=1))))


def dihedral(seq):
    k = len(seq)
    for s in range(k):
        r = seq[s:] + seq[:s]
        yield r
        yield [r[0]] + r[1:][::-1]


def vertex_figures(faces, nV):
    vf = {}
    for v in range(nV):
        adj = defaultdict(list)
        for f in faces:
            if v in f:
                i = f.index(v)
                u, w = f[i - 1], f[(i + 1) % len(f)]
                adj[u].append(w)
                adj[w].append(u)
        start = min(adj)
        cyc = [start]
        prev, cur = start, adj[start][0]
        while cur != start:
            cyc.append(cur)
            u0, u1 = adj[cur]
            prev, cur = cur, (u1 if u0 == prev else u0)
        assert len(cyc) == len(adj), (v, cyc, dict(adj))
        vf[v] = cyc
    return vf


def defects(Xf, faces, vfig):
    R = float(np.linalg.norm(Xf, axis=1).max())
    pl = max(plane_defect(Xf[list(f)]) for f in faces) / R
    A0 = Xf[list(faces[0])]
    iso_f = 0.0
    cache = {}
    for f in faces[1:]:
        B = Xf[list(f)]
        best = min(procrustes(Xf[list(r)], B) for r in dihedral(list(faces[0])))
        iso_f = max(iso_f, best)
    v0 = 0
    iso_v = 0.0
    for v in range(1, len(Xf)):
        B = Xf[[v] + vfig[v]]
        best = min(procrustes(Xf[[v0] + r], B) for r in dihedral(vfig[v0]))
        iso_v = max(iso_v, best)
    return pl, iso_f / R, iso_v / R, R


def exact_symmetries(Xint, faces):
    """Exact symmetry group of the realised polyhedron: candidates from item1_facetings.point_symmetry_group
    (float, tolerance 1e-8 on the normalised Gram matrix), each verified in integer arithmetic
    (M = Wp adj(W) / det W must satisfy M M^T = I and map the integer vertex set onto itself)."""
    Xi = [tuple(int(t) for t in r) for r in Xint]
    Xf = np.array(Xi, dtype=float)
    R = np.linalg.norm(Xf, axis=1).max()
    try:
        mats, perms = IF.point_symmetry_group(Xf / R)
        i1 = next(i for i in range(1, len(Xi)) if np.linalg.norm(np.cross(Xf[0], Xf[i])) > 1e-9 * R * R)
        i2 = next(i for i in range(1, len(Xi)) if abs(np.linalg.det(Xf[[0, i1, i]])) > 1e-9 * R ** 3)
    except Exception:
        return None
    index = {v: i for i, v in enumerate(Xi)}
    fset = {IF.canon(tuple(f)) for f in faces}
    Wc = [Xi[0], Xi[i1], Xi[i2]]                       # columns
    W = [[Wc[c][r] for c in range(3)] for r in range(3)]
    adj = [[0] * 3 for _ in range(3)]
    for r in range(3):
        for c in range(3):
            m = [[W[i][j] for j in range(3) if j != r] for i in range(3) if i != c]
            adj[r][c] = (-1) ** (r + c) * (m[0][0] * m[1][1] - m[0][1] * m[1][0])
    d = sum(W[0][c] * adj[c][0] for c in range(3))
    good = []
    for pm in perms:
        Pc = [Xi[int(pm[0])], Xi[int(pm[i1])], Xi[int(pm[i2])]]
        Wp = [[Pc[c][r] for c in range(3)] for r in range(3)]
        A = [[sum(Wp[r][k] * adj[k][c] for k in range(3)) for c in range(3)] for r in range(3)]
        if any(sum(A[r][k] * A[c][k] for k in range(3)) != (d * d if r == c else 0) for r in range(3) for c in range(3)):
            continue
        perm = []
        for v in Xi:
            w = [sum(A[r][k] * v[k] for k in range(3)) for r in range(3)]
            if any(t % d for t in w):
                break
            j = index.get(tuple(t // d for t in w))
            if j is None:
                break
            perm.append(j)
        if len(perm) != len(Xi):
            continue
        if {IF.canon(tuple(perm[t] for t in f)) for f in faces} == fset:
            good.append(perm)
    return good


def orbits_of(perms, n):
    seen, orbs = set(), []
    for s in range(n):
        if s in seen:
            continue
        orb = {s}
        stack = [s]
        while stack:
            x = stack.pop()
            for pm in perms:
                y = pm[x]
                if y not in orb:
                    orb.add(y)
                    stack.append(y)
        seen |= orb
        orbs.append(sorted(orb))
    return orbs


def face_orbits(perms, faces):
    idx = {IF.canon(tuple(f)): i for i, f in enumerate(faces)}
    fperms = [[idx[IF.canon(tuple(pm[t] for t in f))] for f in faces] for pm in perms]
    return orbits_of(fperms, len(faces))


def rung_record(x, y, num, den, faces, edges, vfig, lat_perms, lat_mats, full=True):
    rec, Xi = rung_record_int(x * den + y * num, faces, vfig, lat_perms, lat_mats, full)
    rec["q"] = f"{num}/{den}"
    return rec, Xi


def rung_record_int(Xint, faces, vfig, lat_perms, lat_mats, full=True):
    """All per-rung measurements for an integer realisation Xint (object array of python ints, rows = vertices
    in item1_facetings order)."""
    g = reduce(math.gcd, [abs(int(t)) for t in Xint.ravel()], 0) or 1
    Xint = Xint // g
    Xi = [tuple(int(t) for t in r) for r in Xint]
    rec = {"H": max(abs(t) for r in Xi for t in r)}
    rec["distinct_vertices"] = len(set(Xi)) == len(Xi)
    planar = [int_rank_affine([Xi[t] for t in f]) <= 2 for f in faces]
    rec["n_planar_faces"] = sum(planar)
    rec["planar_mask"] = "".join("1" if t else "0" for t in planar)
    rec["all_faces_planar"] = all(planar)
    rec["degenerate_faces"] = sum(1 for f in faces if int_rank_affine([Xi[t] for t in f]) <= 1)
    ef = defaultdict(list)
    for fi, f in enumerate(faces):
        for i in range(len(f)):
            ef[tuple(sorted((f[i], f[(i + 1) % len(f)])))].append(fi)
    rec["every_edge_in_two_faces"] = all(len(v) == 2 for v in ef.values())
    cop = 0
    for e, (f1, f2) in ef.items():
        if int_rank_affine([Xi[t] for t in set(faces[f1]) | set(faces[f2])]) <= 2:
            cop += 1
    rec["coplanar_adjacent_face_pairs"] = cop
    Xf = np.array(Xi, dtype=float)
    if rec["distinct_vertices"]:
        pl, isf, isv, R = defects(Xf, faces, vfig)
    else:
        pl = isf = isv = float("nan")
    rec.update(planarity_defect=pl, isohedrality_defect=isf, isogonality_defect=isv)
    # lattice part acts with the same permutations
    index = {v: i for i, v in enumerate(Xi)}
    lat_ok = True
    for M, pm in zip(lat_mats, lat_perms):
        for i, v in enumerate(Xi):
            w = tuple(int(sum(M[r][c] * v[c] for c in range(3))) for r in range(3))
            if index.get(w) != pm[i]:
                lat_ok = False
                break
        if not lat_ok:
            break
    rec["lattice_part_acts_identically"] = lat_ok
    rec["hill_nondegenerate"] = bool(rec["distinct_vertices"] and rec["all_faces_planar"] and rec["degenerate_faces"] == 0
                                     and rec["every_edge_in_two_faces"] and cop == 0)
    if full and rec["distinct_vertices"]:
        S = exact_symmetries(Xint, faces)
        if S is not None:
            rec["sym_order"] = len(S)
            rec["isogonal"] = len(orbits_of(S, len(Xi))) == 1
            rec["isohedral"] = len(face_orbits(S, faces)) == 1
            rec["noble_combinatorial"] = rec["isogonal"] and rec["isohedral"]
            rec["noble_hill"] = rec["noble_combinatorial"] and rec["hill_nondegenerate"]
            rec["skew_noble"] = bool(rec["noble_combinatorial"] and not rec["all_faces_planar"] and rec["distinct_vertices"]
                                     and rec["degenerate_faces"] == 0 and cop == 0)
    return rec, Xi


def fit_lambda(ns, ds, nmin=6, floor=1e-13):
    pts = [(n, d) for n, d in zip(ns, ds) if n >= nmin and d is not None and np.isfinite(d) and d > floor]
    if len(pts) < 4:
        return None
    A = np.array(pts)
    sl, ic = np.polyfit(A[:, 0], np.log(A[:, 1]), 1)
    return {"lambda": float(math.exp(sl)), "C": float(math.exp(ic)), "n_points": len(pts),
            "n_range": [int(A[0, 0]), int(A[-1, 0])]}


def face_lift_rank(x, y, f):
    """Affine rank of the face's lift (x_i, y_i) in Q^6."""
    L = [list(x[t]) + list(y[t]) for t in f]
    D = [[int(a) - int(b) for a, b in zip(r, L[0])] for r in L[1:]]
    return rank_Q(D)


def face_normal_rational(x, y, f, K):
    """Is the limit face plane's normal a rational direction?  normal = u + w*v with u, v in Q^3."""
    P = [[(Fr(int(x[t][i])), Fr(int(y[t][i]))) for i in range(3)] for t in f]
    d1 = [K.sub(P[1][i], P[0][i]) for i in range(3)]
    nrm = None
    for k in range(2, len(f)):
        d2 = [K.sub(P[k][i], P[0][i]) for i in range(3)]
        c = [K.sub(K.mul(d1[(i + 1) % 3], d2[(i + 2) % 3]), K.mul(d1[(i + 2) % 3], d2[(i + 1) % 3])) for i in range(3)]
        if any(K.f(t) != 0 for t in c) and max(abs(K.f(t)) for t in c) > 1e-12:
            nrm = c
            break
    u = [t[0] for t in nrm]
    v = [t[1] for t in nrm]
    cr = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return all(t == 0 for t in cr)


def build_ladders(census, per_poly):
    log("\n== B. APPROXIMANT LADDERS")
    B = IF.parse_appendix_b()
    rows = {r["orbit"]: r for r in B}
    fac = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))
    polys = fac["polyhedra"]
    targets = [r for r in per_poly if r["field"] in ("Q(sqrt5)", "Q(sqrt2)")]
    log(f"  ladders for {len(targets)} polyhedra: {[r['hill_symbol'] for r in targets]}")
    out = {}
    lifted = {}
    orbit_cache = {}
    for r in targets:
        name, sym = r["orbit"], r["hill_symbol"]
        ot = name.split("-")[0] if "-" in name else name
        K = KPHI if r["field"] == "Q(sqrt5)" else KS2
        row = rows.get(name)
        if name not in orbit_cache:
            V, p, gorder = exact_orbit(name, ot, row, K)
            a = row["a_refined"] if row else None
            b = row.get("b_refined") if row else None
            Xif, _ = IF.build_orbit(ot, a, b)
            Vf = np.array([[K.f(c) for c in v] for v in V])
            Vf = Vf / np.linalg.norm(Vf[0])
            perm = IF.match_perm(Xif, Vf)
            assert perm is not None, name
            Vord = [V[int(j)] for j in perm]
            x, y, kunit = normalise(K, Vord)
            mats, perms = IF.point_symmetry_group(Xif)
            cands = IF.candidate_groups(mats, perms, len(Xif))
            orbit_cache[name] = (Vord, x, y, kunit, Xif, mats, perms, cands, gorder)
        Vord, x, y, kunit, Xif, mats, perms, cands, gorder = orbit_cache[name]
        q = next(t for t in polys[name] if t["hill_symbol"] == sym)
        _, P = cands[q["generated_by"]]
        res, why = IF.test_polyhedron(tuple(q["generating_face_vertices"]), P, Xif)
        assert why == "ok", (sym, why)
        faces = [list(f) for f in res["faces"]]
        assert len(faces) == q["F"]
        fset = {IF.canon(tuple(f)) for f in faces}
        gam = [i for i, pm in enumerate(perms) if {IF.canon(tuple(int(pm[t]) for t in f)) for f in faces} == fset]
        lat = [i for i in gam if IF.is_signed_perm(mats[i])]
        lat_mats = [np.round(mats[i]).astype(int).tolist() for i in lat]
        lat_perms = [perms[i].tolist() for i in lat]
        nV = len(Xif)
        vorb = orbits_of(lat_perms, nV)
        forb = face_orbits(lat_perms, faces)
        vfig = vertex_figures(faces, nV)
        # limit (w exact) defect sanity
        Xlim = np.array([[float(x[i][c]) + float(y[i][c]) * K.w for c in range(3)] for i in range(nV)])
        dl = defects(Xlim, faces, vfig)
        lift_ranks = [face_lift_rank(x, y, f) for f in faces]
        ratn = [face_normal_rational(x, y, f, K) for f in faces]
        rec = {"orbit": name, "field": K.name, "p": q["p"], "q": q["q"], "V": nV, "F": len(faces),
               "symmetry": q["symmetry"], "face_label": q["face"]["label"], "unit_power_chosen": kunit,
               "Gamma_order": len(gam), "lattice_part_order": len(lat),
               "lattice_vertex_orbits": [len(o) for o in vorb], "lattice_face_orbits": [len(o) for o in forb],
               "limit_defects": {"planarity": dl[0], "isohedrality": dl[1], "isogonality": dl[2]},
               "face_lift_affine_ranks": dict(Counter(lift_ranks)),
               "face_lift_rank_per_face": lift_ranks,
               "faces_with_rational_normal": sum(ratn),
               "face_rational_normal_per_face": ratn,
               "generating_point_xy": [[int(t) for t in x[0]], [int(t) for t in y[0]]]}
        kinds = ["fib", "luc"] if K.name == "phi" else ["pell"]
        for kind in kinds:
            ladder = []
            for n in range(1, NRUNG + 1):
                num, den = ladder_seq(kind, n)
                rr, Xi = rung_record(x, y, num, den, faces, res["edges"], vfig, lat_perms, lat_mats,
                                     full=(kind != "luc"))
                rr["n"] = n
                with mp.workdps(30):
                    w = (1 + mp.sqrt(5)) / 2 if K.name == "phi" else mp.sqrt(2)
                    rr["approx_error"] = float(abs(mp.mpf(num) / den - w))
                ladder.append(rr)
                if kind != "luc" and n <= 5:
                    lifted.setdefault(sym, {})[n] = Xi
            ns = [t["n"] for t in ladder]
            fits = {m: fit_lambda(ns, [t[m] for t in ladder]) for m in
                    ("planarity_defect", "isohedrality_defect", "isogonality_defect", "approx_error")}
            rec[kind] = {"rungs": ladder, "fits": fits}
        lifted.setdefault(sym, {})["x"] = x
        lifted.setdefault(sym, {})["y"] = y
        lifted[sym]["faces"] = faces
        lifted[sym]["K"] = K.name
        out[sym] = rec
        L = rec[kinds[0]]["rungs"]
        f = rec[kinds[0]]["fits"]
        planar_all = all(t["all_faces_planar"] for t in L)
        def fl(m):
            if f[m]:
                return f"{f[m]['lambda']:.4f}"
            if all((t[m] is not None and t[m] < 1e-13) for t in L if t["distinct_vertices"]):
                return "0(exact)"
            return "  -   "
        log(f"  {sym:8s} {{{q['p']},{q['q']}}} V={nV:3d} F={len(faces):3d} {q['symmetry']:5s} {K.name:5s} "
            f"|Gamma|={len(gam):3d} |lat|={len(lat):2d} lat-orbits V{rec['lattice_vertex_orbits']} "
            f"F{rec['lattice_face_orbits']} lift-ranks {rec['face_lift_affine_ranks']} | planar all rungs: "
            f"{planar_all} | lambda: plan {fl('planarity_defect')} isoh {fl('isohedrality_defect')} "
            f"isog {fl('isogonality_defect')} err {fl('approx_error')} | nondegen rungs "
            f"{[t['n'] for t in L if t['hill_nondegenerate']]} | noble_hill rungs {[t['n'] for t in L if t.get('noble_hill')]}"
            f" | skew-noble rungs {[t['n'] for t in L if t.get('skew_noble')]}")
    return out, lifted, orbit_cache


def ladder_summary(ladders):
    log("\n== B'. LADDER SUMMARY")
    kinds_of = lambda r: [k for k in ("fib", "luc", "pell") if k in r]  # noqa: E731
    ok3 = all(t["lattice_part_acts_identically"] for r in ladders.values() for k in kinds_of(r)
              for t in r[k]["rungs"] if t["distinct_vertices"])
    log(f"  (3) lattice part Gamma(P) n O_h acts on every rung with the limit's permutations (exact): {ok3}")
    sv = [s for s, r in ladders.items() if len(r["lattice_vertex_orbits"]) == 1]
    sf = [s for s, r in ladders.items() if len(r["lattice_face_orbits"]) == 1]
    log(f"  (3) vertex set a SINGLE lattice-part orbit: {len(sv)}/{len(ladders)}: {sv}")
    log(f"      face set a single lattice-part orbit: {len(sf)}/{len(ladders)}: {sf}")
    log("      vertex-orbit patterns:", dict(Counter(str(r["lattice_vertex_orbits"]) for r in ladders.values())))
    rel = Counter()
    for s, r in ladders.items():
        k = "fib" if "fib" in r else "pell"
        masks = [t["planar_mask"] for t in r[k]["rungs"]]
        for fi, lr in enumerate(r["face_lift_rank_per_face"]):
            rel[(r["p"], lr, sum(m[fi] == "1" for m in masks))] += 1
    log(f"  (6) faces by (p, affine rank of 6D lift, number of rungs n=1..{NRUNG} at which the face is exactly "
        f"planar): {dict(sorted(rel.items()))}")
    rel2 = Counter()
    always = defaultdict(list)
    for s, r in ladders.items():
        k = "fib" if "fib" in r else "pell"
        masks = [t["planar_mask"] for t in r[k]["rungs"]]
        for fi, (lr, rn) in enumerate(zip(r["face_lift_rank_per_face"], r["face_rational_normal_per_face"])):
            c = sum(m[fi] == "1" for m in masks)
            rel2[(r["p"], "rational normal" if rn else "irrational normal", c)] += 1
            if c == len(masks) and r["p"] > 3:
                always[s].append(fi)
    log(f"  (6) faces by (p, normal direction in the limit, rungs planar): {dict(sorted(rel2.items()))}")
    log(f"      lemma check: every face is planar at all {NRUNG} rungs or at <= 1 rung: "
        f"{all(c in (0, 1, NRUNG) for (_, _, c) in rel.keys())}")
    always_cnt = {s: "%d/%d" % (len(v), ladders[s]["F"]) for s, v in always.items()}
    log(f"      ladders with non-triangular faces planar at every rung (count of such faces / F): {always_cnt}")
    allpl = [s for s, r in ladders.items()
             if all(t["all_faces_planar"] for t in r["fib" if "fib" in r else "pell"]["rungs"])]
    log(f"  (6) ladders with every face exactly planar at every rung: {allpl}  (face sizes: "
        f"{sorted({ladders[s]['p'] for s in allpl})})")
    log(f"      faces with a rational normal direction in the limit (would stay planar): "
        f"{sum(r['faces_with_rational_normal'] for r in ladders.values())} of {sum(r['F'] for r in ladders.values())}")
    for s in allpl:
        r = ladders[s]
        bad = [(t["n"], ("collision" if not t["distinct_vertices"] else "") +
                (f" coplanar-adjacent x{t['coplanar_adjacent_face_pairs']}" if t["coplanar_adjacent_face_pairs"] else "") +
                (f" degenerate-faces x{t['degenerate_faces']}" if t["degenerate_faces"] else ""))
               for t in r["fib"]["rungs"] if not t["hill_nondegenerate"]]
        acc = [(t["n"], t.get("sym_order")) for t in r["fib"]["rungs"] if t.get("sym_order", 0) > r["lattice_part_order"]]
        iso = [(t["n"], t.get("isogonal"), t.get("isohedral")) for t in r["fib"]["rungs"]]
        log(f"      {s:6s} {{{r['p']},{r['q']}}}: degenerate rungs {bad}; rungs with symmetry larger than the lattice "
            f"part: {acc}; isogonal at rungs {[n for n, a_, b_ in iso if a_]}; isohedral at rungs {[n for n, a_, b_ in iso if b_]}")
    hn = {s: [t["n"] for k in kinds_of(r) if k != "luc" for t in r[k]["rungs"] if t.get("noble_hill")]
          for s, r in ladders.items()}
    sk = {s: [t["n"] for k in kinds_of(r) if k != "luc" for t in r[k]["rungs"] if t.get("skew_noble")]
          for s, r in ladders.items()}
    hn_nz = {s: v for s, v in hn.items() if v}
    log(f"  (4) rungs that are Hill-noble (nondegenerate, planar, vertex- and face-transitive): "
        f"{hn_nz if hn_nz else 'NONE in any ladder'}")
    log(f"      skew-noble rungs (transitive, faces skew) (min n, max n, count): "
        f"{ {s: (min(v), max(v), len(v)) for s, v in sk.items() if v} }")
    acc_all = {s: [(t["n"], t["sym_order"]) for t in r["fib" if "fib" in r else "pell"]["rungs"]
                   if t.get("sym_order", 0) > r["lattice_part_order"]] for s, r in ladders.items()}
    log(f"      rungs with accidental symmetry beyond the lattice part: { {s: v for s, v in acc_all.items() if v} }")
    for kind, ref in (("fib", PHI_F ** -2), ("luc", PHI_F ** -2), ("pell", (1 + 2 ** 0.5) ** -2)):
        for m in ("planarity_defect", "isohedrality_defect", "isogonality_defect", "approx_error"):
            lams = [r[kind]["fits"][m]["lambda"] for r in ladders.values() if kind in r and r[kind]["fits"][m]]
            if lams:
                log(f"  (5) {kind:4s} {m:20s}: {len(lams):2d} fits, lambda in [{min(lams):.5f}, {max(lams):.5f}], "
                    f"median {np.median(lams):.5f}  (reference {ref:.6f})")
    cs, fh, lh = [], [], []
    for s, r in ladders.items():
        if "fib" not in r:
            continue
        t, u = r["fib"]["rungs"][-1], r["luc"]["rungs"][-1]
        if t["planarity_defect"] > 1e-13:
            cs.append(t["planarity_defect"] / t["approx_error"])
            fh.append(t["planarity_defect"] * t["H"] ** 2)
            lh.append(u["planarity_defect"] * u["H"] ** 2)
    if cs:
        log(f"  (5) planarity defect / |q_n - phi| at n = {NRUNG}: median {np.median(cs):.3f}, range "
            f"[{min(cs):.3f}, {max(cs):.3f}] over {len(cs)} skew ladders (defect linear in the approximation error)")
        log(f"      defect * H^2 at n = {NRUNG}: Fibonacci median {np.median(fh):.3f}, Lucas median {np.median(lh):.3f} "
            f"(H = largest integer coordinate)")


def structure_for(sym, name, Xif, polys):
    """Faces, lattice part, vertex figures of Hill polyhedron sym on the float orbit Xif (item1_facetings order)."""
    mats, perms = IF.point_symmetry_group(Xif)
    cands = IF.candidate_groups(mats, perms, len(Xif))
    q = next(t for t in polys[name] if t["hill_symbol"] == sym)
    _, P = cands[q["generated_by"]]
    res, why = IF.test_polyhedron(tuple(q["generating_face_vertices"]), P, Xif)
    assert why == "ok", (sym, why)
    faces = [list(f) for f in res["faces"]]
    fset = {IF.canon(tuple(f)) for f in faces}
    gam = [i for i, pm in enumerate(perms) if {IF.canon(tuple(int(pm[t]) for t in f)) for f in faces} == fset]
    lat = [i for i in gam if IF.is_signed_perm(mats[i])]
    return {"q": q, "faces": faces, "vfig": vertex_figures(faces, len(Xif)),
            "lat_mats": [np.round(mats[i]).astype(int).tolist() for i in lat],
            "lat_perms": [perms[i].tolist() for i in lat], "gamma_order": len(gam)}


def integerise(cols):
    """cols: list of (nV,3) object arrays of Fractions -> integer arrays, common denominator, no common factor."""
    den = reduce(math.lcm, [Fr(t).denominator for c in cols for t in c.ravel()], 1)
    ints = [np.array([[int(Fr(t) * den) for t in row] for row in c], dtype=object) for c in cols]
    g = reduce(math.gcd, [abs(int(t)) for c in ints for t in c.ravel()], 0) or 1
    return [c // g for c in ints]


def cf_convergents(val, kmax=40, qmax=10 ** 9):
    out = []
    with mp.workdps(150):
        x = +val
        h0, h1, k0, k1 = 0, 1, 1, 0
        for _ in range(kmax):
            a = int(mp.floor(x))
            h0, h1 = h1, a * h1 + h0
            k0, k1 = k1, a * k1 + k0
            if k1 > qmax:
                break
            out.append((a, h1, k1))
            fr = x - a
            if fr == 0:
                break
            x = 1 / fr
    return out


def cubic_cf_ladder(polys, rows):
    """tO-1.1: field Q(a) cubic, module rank 2 -> one-parameter ladder a -> continued-fraction convergents."""
    log("\n== D. rank-2 CUBIC case tO-1.1: one-parameter ladder by continued-fraction convergents of the cubic a")
    name, sym, row = "tO-1", "tO-1.1", rows["tO-1"]
    a = hp_root(row["a_poly"], row["a_refined"])
    p = gen_point_mp("*432", [0, a, 1])
    with mp.workdps(DPS):
        mu = p[2] - p[1]
        xy = []
        for c in p:
            if abs(c) < mp.mpf(10) ** (-(DPS - 50)):
                xy.append((Fr(0), Fr(0)))
                continue
            rel, _ = find_relation([c / mu, mp.mpf(1), a])
            assert rel is not None and rel[0] != 0
            xy.append((Fr(-rel[1], rel[0]), Fr(-rel[2], rel[0])))
    log(f"  a = root of {row['a_poly_text']} = {mp.nstr(a, 20)}; generating point / (p_z - p_y) = "
        f"{[f'{x0} + {y0} a' for x0, y0 in xy]}  (scale p_z - p_y = {mp.nstr(mu, 12)})")
    G = [np.round(g).astype(int) for g in IF.GROUPS["*432"]]
    x0 = [t[0] for t in xy]
    y0 = [t[1] for t in xy]
    seen, VX, VY = set(), [], []
    for g in G:
        vx = tuple(sum(int(g[i][k]) * x0[k] for k in range(3)) for i in range(3))
        vy = tuple(sum(int(g[i][k]) * y0[k] for k in range(3)) for i in range(3))
        if (vx, vy) not in seen:
            seen.add((vx, vy))
            VX.append(vx)
            VY.append(vy)
    af = float(a)
    Vf = np.array([[float(vx[i]) + float(vy[i]) * af for i in range(3)] for vx, vy in zip(VX, VY)])
    Xif, _ = IF.build_orbit("tO", row["a_refined"])
    perm = IF.match_perm(Xif, Vf / np.linalg.norm(Vf[0]))
    assert perm is not None
    x, y = integerise([np.array([VX[int(j)] for j in perm], dtype=object),
                       np.array([VY[int(j)] for j in perm], dtype=object)])
    st = structure_for(sym, name, Xif, polys)
    lift = [face_lift_rank(x, y, f) for f in st["faces"]]
    conv = cf_convergents(a, kmax=30, qmax=10 ** 6)     # beyond q ~ 1e6 the float defects hit 1e-15 noise
    log(f"  CF partial quotients of a (convergents with q <= 1e6): {[t[0] for t in conv]}")
    rungs = []
    for k, (_pq, h, kk) in enumerate(conv[1:], start=1):
        rr, _ = rung_record(x, y, h, kk, st["faces"], None, st["vfig"], st["lat_perms"], st["lat_mats"], full=True)
        with mp.workdps(40):
            rr["approx_error"] = float(abs(mp.mpf(h) / kk - a))
        rr["k"] = k
        rungs.append(rr)
    for rr in rungs:
        ratio = rr["planarity_defect"] / rr["approx_error"] if rr["approx_error"] else float("nan")
        log(f"   k={rr['k']:2d} a->{rr['q']:>18s} H={rr['H']:>10d} err={rr['approx_error']:.2e} "
            f"plan.def={rr['planarity_defect']:.2e} ratio={ratio:.3f} planar faces {rr['n_planar_faces']}/{len(st['faces'])}"
            f" |Gamma_n|={rr.get('sym_order')} skew-noble={rr.get('skew_noble')} nondegenerate-but-skew="
            f"{rr['distinct_vertices'] and rr['coplanar_adjacent_face_pairs'] == 0}")
    rat = [rr["planarity_defect"] / rr["approx_error"] for rr in rungs[3:] if rr["approx_error"] > 0]
    log(f"  face lift ranks {dict(Counter(lift))}; |Gamma|={st['gamma_order']}, lattice part {len(st['lat_mats'])} "
        f"(all of it: O_h is rational); planarity defect / |a - p/q| for k >= 4: [{min(rat):.3f}, {max(rat):.3f}]")
    return {"symbol": sym, "a_poly": row["a_poly_text"], "cf": [t[0] for t in conv], "rungs": rungs,
            "lift_ranks": dict(Counter(lift))}


def rank4_demo(polys, rows, sym="rD-3.1", name="rD-3"):
    """Module rank 4 (field Q(sqrt5, sqrt2)): coordinates c = c1 + c2 phi + c3 a + c4 phi a (a = 1/sqrt2).
    (i) product ladder phi -> F(n+1)/F(n), a -> CF convergent, phi a -> product; (ii) simultaneous rational
    approximations (Q, P1, P2, P3) of (phi, a, phi a) from LLL (sympy DomainMatrix.lll).  Defect vs H."""
    log(f"\n== E. module rank 4 case {sym} (field Q(sqrt5, sqrt2), a = 1/sqrt2): what replaces the one-parameter ladder")
    from sympy.polys.matrices import DomainMatrix
    ot = name.split("-")[0]
    row = rows[name]
    K = KPHI
    gname, pat, chiral = IF.ORBIT_TYPES[ot]
    N = exact_normals(K, gname)
    ucol, wcol = [ZERO, ZERO, ZERO], [ZERO, ZERO, ZERO]
    for i, t in enumerate(pat):
        if t == "1":
            ucol[i] = ONE
        elif t == "a":
            wcol[i] = ONE
    u = tuple(solve3(K, N, ucol))
    w = tuple(solve3(K, N, wcol))
    G = exact_group(K, gname)
    seen, U, W = set(), [], []
    for g in G:
        gu, gw = matvec_exact(K, g, u), matvec_exact(K, g, w)
        if (gu, gw) not in seen:
            seen.add((gu, gw))
            U.append(gu)
            W.append(gw)
    a = hp_root(row["a_poly"], row["a_refined"])
    af = float(a)
    Vf = np.array([[K.f(gu[i]) + af * K.f(gw[i]) for i in range(3)] for gu, gw in zip(U, W)])
    Xif, _ = IF.build_orbit(ot, row["a_refined"])
    perm = IF.match_perm(Xif, Vf / np.linalg.norm(Vf[0]))
    assert perm is not None
    U = [U[int(j)] for j in perm]
    W = [W[int(j)] for j in perm]
    cols = [np.array([[t[0] for t in v] for v in U], dtype=object), np.array([[t[1] for t in v] for v in U], dtype=object),
            np.array([[t[0] for t in v] for v in W], dtype=object), np.array([[t[1] for t in v] for v in W], dtype=object)]
    C1, C2, C3, C4 = integerise(cols)
    st = structure_for(sym, name, Xif, polys)
    with mp.workdps(DPS):
        phi = (1 + mp.sqrt(5)) / 2
        theta = [phi, a, phi * a]
    r_, _ = q_rank([mp.mpf(1)] + theta)
    log(f"  a = {mp.nstr(a, 15)} (root of {row['a_poly_text']}); dim_Q span(1, phi, a, phi a) = {r_}; "
        f"|V| = {len(Xif)}, faces {len(st['faces'])} ({st['q']['p']}-gons), lattice part {len(st['lat_mats'])}")

    # stage-1 check: keep phi exact, replace the mirror-distance parameter a by rationals r: the vertex set is the
    # exact I_h-orbit of p(r) = u + r w, so isogonality/isohedrality are exact and only planarity is lost
    stage1 = []
    for r_ in (Fr(1, 1), Fr(2, 3), Fr(5, 7), Fr(12, 17), Fr(29, 41)):
        Xr = np.array([[K.f(gu[i]) + float(r_) * K.f(gw[i]) for i in range(3)] for gu, gw in zip(U, W)])
        dl = defects(Xr, st["faces"], st["vfig"])
        stage1.append((str(r_), dl[0], dl[1], dl[2]))
    log("  stage 1 (phi exact, a -> r rational): (r, planarity, isohedrality, isogonality defect) =",
        [(r_, f"{d0:.2e}", f"{d1:.1e}", f"{d2:.1e}") for r_, d0, d1, d2 in stage1])

    def rec_for(Q, P1, P2, P3):
        Xint = C1 * Q + C2 * P1 + C3 * P2 + C4 * P3
        rr, _ = rung_record_int(Xint, st["faces"], st["vfig"], st["lat_perms"], st["lat_mats"], full=False)
        with mp.workdps(40):
            rr["approx_error"] = float(max(abs(mp.mpf(P) / Q - t) for P, t in zip((P1, P2, P3), theta)))
        rr["Q"] = Q
        return rr
    prod = []
    aconv = cf_convergents(a, kmax=30, qmax=10 ** 7)
    for n in range(2, 16):
        for (_, h, k) in aconv[1:]:
            Q = fib(n) * k
            if Q > 10 ** 8:
                continue
            rr = rec_for(Q, fib(n + 1) * k, fib(n) * h, fib(n + 1) * h)
            rr["n"], rr["conv_den"] = n, k
            prod.append(rr)
    lll = {}
    for kexp in range(4, 72, 2):
        Cc = 2 ** kexp
        with mp.workdps(80):
            row0 = [1] + [int(mp.nint(Cc * t)) for t in theta]
        M = DomainMatrix([[sp.ZZ(v) for v in row0], [sp.ZZ(0), sp.ZZ(Cc), sp.ZZ(0), sp.ZZ(0)],
                          [sp.ZZ(0), sp.ZZ(0), sp.ZZ(Cc), sp.ZZ(0)], [sp.ZZ(0), sp.ZZ(0), sp.ZZ(0), sp.ZZ(Cc)]],
                         (4, 4), sp.ZZ)
        Rm = M.lll().to_Matrix()
        for i in range(4):
            Q = abs(int(Rm[i, 0]))
            if Q == 0 or Q in lll or Q > 10 ** 12:
                continue
            with mp.workdps(80):
                Ps = [int(mp.nint(Q * t)) for t in theta]
            lll[Q] = rec_for(Q, *Ps)
    lll = sorted(lll.values(), key=lambda r: r["H"])

    def frontier(recs, key):
        out, best = [], float("inf")
        for r in sorted(recs, key=lambda r: r["H"]):
            d = r[key]
            if np.isfinite(d) and 1e-14 < d < best:
                best = d
                out.append(r)
        return out

    def slope(recs, key, hmin=100):
        pts = [(math.log(r["H"]), math.log(r[key])) for r in recs if r["H"] >= hmin and r[key] > 1e-14]
        if len(pts) < 3:
            return None
        A = np.array(pts)
        return float(np.polyfit(A[:, 0], A[:, 1], 1)[0])
    out = {"symbol": sym, "stage1_phi_exact_a_rational": stage1}
    for lab, recs in (("product", prod), ("lll", lll)):
        fr = frontier(recs, "planarity_defect")
        frs = frontier(recs, "isohedrality_defect")
        s1, s2 = slope(fr, "planarity_defect"), slope(frs, "isohedrality_defect")
        nm = {"product": "product ladder (F_n x CF convergents of a)", "lll": "LLL simultaneous approximation"}[lab]
        log(f"  {nm}: {len(recs)} realisations, Pareto frontier {len(fr)} points; fitted defect ~ H^alpha (H >= 100): "
            f"planarity alpha = {None if s1 is None else round(s1, 3)}, isohedrality alpha = {None if s2 is None else round(s2, 3)}")
        for r in fr[-5:]:
            log(f"     H={r['H']:>14d} Q={r['Q']:>13d} max|theta-P/Q|={r['approx_error']:.2e} "
                f"plan.def={r['planarity_defect']:.2e} isoh.def={r['isohedrality_defect']:.2e} "
                f"planar faces {r['n_planar_faces']}/{len(st['faces'])} lattice part ok {r['lattice_part_acts_identically']}")
        keep = ("H", "Q", "approx_error", "planarity_defect", "isohedrality_defect")
        out[lab] = {"frontier": [{k: r[k] for k in keep} for r in fr],
                    "frontier_isoh": [{k: r[k] for k in keep} for r in frs],
                    "all": [{k: r[k] for k in keep} for r in recs],
                    "alpha_planarity": s1, "alpha_isohedrality": s2}
    log("  expected: rank 2 + CF convergents of a quadratic irrational: H^-2; rank 4 product ladder with balanced "
        "errors: H^-1; best common-denominator simultaneous approximation of 3 numbers (Dirichlet): H^-(4/3)")
    return out


# ============================================================================================================
# C. checks: unit shift, Lucas = Fibonacci of sqrt5 * V, SSD rung 2 vs lattice_3d
# ============================================================================================================
def checks(lifted, ladders):
    log("\n== C. CHECKS")
    # (i) unit shift: Fibonacci ladder of phi*V at rung n is proportional to that of V at rung n+1
    sym = "I-1"
    x, y = lifted[sym]["x"], lifted[sym]["y"]
    xs, ys = y, x + y                                   # phi*(x + y phi) = y + (x + y) phi
    ok = True
    for n in range(1, 13):
        A = xs * fib(n) + ys * fib(n + 1)                # Fibonacci rung n of phi*V
        Bm = x * fib(n + 1) + y * fib(n + 2)             # Fibonacci rung n+1 of V
        ok &= all(int(a) == int(b) for a, b in zip(A.ravel(), Bm.ravel()))
    log(f"  unit shift: phi*V at rung n == V at rung n+1 (integer coordinates identical) for n=1..12 [{sym}]: {ok}")
    # (ii) Lucas ladder of V == Fibonacci ladder of sqrt5*V: sqrt5 (x + y phi) = (2y - x) + (2x + y) phi
    xs, ys = 2 * y - x, 2 * x + y
    ok2 = True
    for n in range(1, 13):
        A = xs * fib(n) + ys * fib(n + 1)                # Fibonacci rung n of sqrt5 V
        Bm = x * luc(n) + y * luc(n + 1)                 # Lucas rung n of V
        ok2 &= all(int(a) == int(b) for a, b in zip(A.ravel(), Bm.ravel()))
    log(f"  Lucas rung n of V == Fibonacci rung n of sqrt5*V (identical integer coordinates) n=1..12 [{sym}]: {ok2}")
    # (iii) SSD at rung 2 vs lattice_3d skew {5,5}
    ssd = [s for s, r in ladders.items() if r["orbit"] == "I" and r["p"] == 5 and "star" in r["face_label"]]
    gd = [s for s, r in ladders.items() if r["orbit"] == "I" and r["p"] == 5 and "star" not in r["face_label"]]
    log(f"  I-orbit pentagon/pentagram facetings: SSD (pentagram faces) = {ssd}, GD (pentagon faces) = {gd}")
    cyc = [(-2, 1, 0), (0, -2, 1), (-1, 0, -2), (-1, 0, 2), (0, -2, -1)]
    T = []
    import itertools
    for perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for s in itertools.product((1, -1), repeat=3):
            if s[0] * s[1] * s[2] == 1:
                T.append((perm, s))
    ap = lambda g, v: tuple(g[1][i] * v[g[0][i]] for i in range(3))  # noqa: E731
    lat_faces = {IF.canon(tuple(ap(g, v) for v in cyc)) for g in T}
    OH = [(perm, s) for perm in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
    res = {}
    for sym in ssd + gd:
        Xi = lifted[sym][2]
        faces = lifted[sym]["faces"]
        fset = {IF.canon(tuple(Xi[t] for t in f)) for f in faces}
        match = [g for g in OH if {IF.canon(tuple(ap(g, v) for v in F)) for F in lat_faces} == fset]
        res[sym] = len(match)
        verts = sorted(set(Xi))
        log(f"  {sym} rung 2 (phi -> 2/1): vertices {verts[:4]}... ({len(verts)} = cyclic perms of (0,+-1,+-2): "
            f"{sorted({tuple(sorted(abs(t) for t in v)) for v in verts})}); equals T-orbit of the lattice_3d 5-cycle "
            f"up to O_h: {len(match) > 0} ({len(match)} O_h elements)")
    log(f"  lattice_3d 5-cycle T-orbit: {len(lat_faces)} faces")
    # (iv) Goucher 2013 comparison: |coordinate| patterns of the I-1 and D-1 rungs n = 3, 4, 5
    gou = {}
    for sym in ("I-1", "D-1"):
        for n in (3, 4, 5):
            pats = sorted({tuple(sorted(abs(t) for t in v)) for v in lifted[sym][n]})
            gou[f"{sym} n={n}"] = pats
    log(f"  Goucher-2013 comparison, sorted |coordinate| patterns per rung (F_n, F_n+1, F_n+2 = 2,3,5 / 3,5,8 / 5,8,13 "
        f"at n = 3/4/5): {gou}")
    return {"unit_shift_ok": ok, "lucas_is_fib_of_sqrt5V": ok2, "ssd_rung2_matches_lattice_3d": res}


# ============================================================================================================
# D. figures
# ============================================================================================================
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#c3c2b7", "#fcfcfb"
S1, S2, S3 = "#2a78d6", "#eb6834", "#1baf7a"


def draw_poly(ax, P, faces, title, color, skew_face_mask=None):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    P = np.asarray(P, float)
    P = P / np.linalg.norm(P, axis=1).max()
    polys = [P[list(f)] for f in faces]
    pc = Poly3DCollection(polys, facecolor=color, alpha=0.13, edgecolor=color, linewidths=0.6)
    ax.add_collection3d(pc)
    ax.scatter(P[:, 0], P[:, 1], P[:, 2], s=6, color=INK, depthshade=False)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=22, azim=33)
    ax.set_axis_off()
    ax.set_title(title, fontsize=8.5, color=INK, pad=-2)


def cubic_identifications():
    """Exact identification of the cubic parameters of the 'cubic' orbits with named Pisot numbers."""
    log("\n== G. CUBIC PARAMETERS: discriminants and exact identifications (sympy minimal_polynomial)")
    B = IF.parse_appendix_b()
    rows = {r["orbit"]: r for r in B}
    psi = sp.CRootOf(X ** 3 - X ** 2 - 1, 0)          # supergolden ratio, disc -31
    rho = sp.CRootOf(X ** 3 - X - 1, 0)               # plastic number, disc -23
    trib = sp.CRootOf(X ** 3 - X ** 2 - X - 1, 0)     # tribonacci constant, disc -44
    named = {"psi (supergolden)": psi, "psi^2": psi ** 2, "rho (plastic)": rho, "1/rho": 1 / rho,
             "T (tribonacci)": trib, "1/T": 1 / trib}
    mins = {k: sp.Poly(sp.minimal_polynomial(v, X), X) for k, v in named.items()}
    out = {}
    for orb in ("tO-1", "sC-1", "sC-5", "sC-6", "gC-3", "sD-22"):
        r = rows[orb]
        for k in ("a", "b"):
            if f"{k}_poly" not in r:
                continue
            f = sp.Poly(r[f"{k}_poly"], X)
            if f.degree() != 3:
                continue
            disc = int(sp.discriminant(f.as_expr(), X))
            val = r[f"{k}_refined"]
            fc = [sp.Rational(c) for c in f.monic().all_coeffs()]
            hit = [nm for nm, m in mins.items() if [sp.Rational(c) for c in m.monic().all_coeffs()] == fc
                   and abs(float(named[nm]) - val) < 1e-12]
            out[f"{orb} {k}"] = {"poly": r[f"{k}_poly_text"], "disc": disc, "value": val, "equals": hit}
            log(f"  {orb} {k}: {r[f'{k}_poly_text']:22s} disc {disc:5d} value {val:.12f}  exact match: {hit or '-'}")
    return out


def prior_art_note():
    log("")
    log("== F. PRIOR ART / STATUS LABELS (literature checked this session)")
    for line in (
        "  * phi -> F(n+1)/F(n) in a 6D (Z[phi]^3) description = rational approximants of icosahedral quasicrystals "
        "(Elser & Henley 1985; Goldman & Kelton 1993 review); their cubic approximants keep point group m-3 = T_h. "
        "Our 'lattice part = T_h' INSTANTIATES this.",
        "  * Goucher, 'Rational approximations to Platonic solids' (cp4space, 22 Sep 2013): icosahedron = even perms of "
        "(+-x, +-y, 0), dodecahedron = even perms of (x, z, 0) and (y, y, y), consecutive Fibonacci x<y<z, faces of the "
        "dodecahedron NOT planar.  Our I-1 and D-1 rungs are these (see the Goucher comparison line in section C).",
        "  * Coxeter's pyritohedral icosahedra (0, +-1, +-t) / Jessen's icosahedron (Jessen 1967): rung-2 vertex set = "
        "Jessen's 12 points, but the I-1 rung uses the icosahedron's edges (convex), Jessen flips 6 edges.",
        "  * Lowenstein-Vivaldi (Chaos 1997) and Kouptsov-Lowenstein-Vivaldi (Nonlinearity 2002): golden-mean "
        "discretised rotations embedded in Z[phi]-modules -- ANALOGOUS to (not used by) this static census.",
        "  * Simultaneous approximation: Dirichlet exponent 1 + 1/k; LLL (Lenstra-Lenstra-Lovasz 1982; Lagarias 1985 "
        "for simultaneous Diophantine approximation); Jacobi-Perron periodicity for cubic irrationals = Hermite's "
        "problem, open in general.",
        "  * Hill 2026 factors over Q[sqrt2, sqrt5] (Def. 3.25) but does not tabulate the field or module rank of each "
        "vertex set; the census in section A is derived from his Appendix B, not copied from it.",
        "  * The finitely-many-exceptional-rungs lemma (face planarity, vertex coincidence) is an elementary degree "
        "argument written here; not searched for as a named result -- treat as routine, not new."):
        log(line)


def figures(ladders, lifted, cub, r4):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # ---- Kepler ladder figure
    ssd = next(s for s, r in ladders.items() if r["orbit"] == "I" and r["p"] == 5 and "star" in r["face_label"])
    gi = next(s for s, r in ladders.items() if r["orbit"] == "I" and r["p"] == 3 and s != "I-1")
    rowsP = [(ssd, "small stellated dodecahedron {5/2,5}", S1), (gi, "great icosahedron {3,5/2}", S2)]
    fig = plt.figure(figsize=(15, 5.8), facecolor=SURF)
    for ri, (sym, nm, col) in enumerate(rowsP):
        L = ladders[sym]["fib"]["rungs"]
        x, y, faces = lifted[sym]["x"], lifted[sym]["y"], lifted[sym]["faces"]
        for ci, n in enumerate(range(1, 7)):
            ax = fig.add_subplot(2, 6, ri * 6 + ci + 1, projection="3d")
            ax.set_facecolor(SURF)
            if n <= 5:
                P = np.array(lifted[sym][n], float)
                t = L[n - 1]
                if not t["distinct_vertices"]:
                    stt = "vertices collide"
                elif t["all_faces_planar"]:
                    stt = "planar faces"
                else:
                    stt = f"skew ({t['n_planar_faces']}/{len(faces)} planar)"
                vs = sorted({tuple(sorted(abs(c) for c in v)) for v in lifted[sym][n]})
                ttl = f"n={n}: phi -> {t['q']}\n|coords| {vs[0]}; {stt}"
            else:
                P = np.array([[float(x[i][c]) + float(y[i][c]) * PHI_F for c in range(3)] for i in range(len(x))])
                ttl = "limit: phi\n(the noble polyhedron)"
            draw_poly(ax, P, faces, ttl, col)
        fig.text(0.005, 0.895 - ri * 0.455, f"{sym}: {nm}", fontsize=11, color=INK, ha="left", weight="bold")
    fig.suptitle("Fibonacci approximant ladders phi -> F(n+1)/F(n): T_h-symmetric integer polyhedra converging to "
                 "Kepler-Poinsot polyhedra (rung 2 = the 12 points cyclic (0,+-1,+-2))", fontsize=11.5, color=INK,
                 x=0.005, ha="left", y=0.995)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.01, hspace=0.42, wspace=0.02)
    fig.savefig(FIG_K, dpi=130, facecolor=SURF)
    plt.close(fig)
    log(f"figure -> {FIG_K}")

    # ---- defect figure: 2 x 2 panels
    fig, axes = plt.subplots(2, 2, figsize=(14, 9.5), facecolor=SURF)
    axes = axes.ravel()
    for ax in axes:
        ax.set_facecolor(SURF)
        for sd in ("top", "right"):
            ax.spines[sd].set_visible(False)
        for sd in ("left", "bottom"):
            ax.spines[sd].set_color(MUTED)
        ax.tick_params(colors=INK2, labelsize=8.5)
        ax.grid(True, color=MUTED, alpha=0.35, lw=0.5)
    ns = np.arange(1, NRUNG + 1)
    hi = {ssd: S1, gi: S2, "D-1": S3}
    for ax, m, ttl in ((axes[0], "planarity_defect", "(a) planarity defect, Fibonacci ladders (Q(phi))"),
                       (axes[1], "isohedrality_defect", "(b) isohedrality defect, Fibonacci ladders (Q(phi))")):
        drawn = 0
        for sym, r in ladders.items():
            if "fib" not in r:
                continue
            d = np.array([t[m] if t[m] is not None else np.nan for t in r["fib"]["rungs"]], float)
            d[~(d > 1e-15)] = np.nan
            if np.all(np.isnan(d)):
                continue
            isH = sym in hi
            ax.semilogy(ns, d, color=hi.get(sym, MUTED), lw=1.8 if isH else 0.8, alpha=1.0 if isH else 0.8,
                        marker="o" if isH else None, ms=3.5, zorder=3 if isH else 2)
            if isH and np.isfinite(d[-1]):
                ax.annotate(sym, (ns[-1], d[-1]), xytext=(4, 0), textcoords="offset points", fontsize=8,
                            color=INK2, va="center")
            drawn += 1
        ref = 0.3 * PHI_F ** (-2.0 * ns)
        ax.semilogy(ns, ref, color=INK, lw=1.0, ls="--", zorder=1)
        ax.annotate("slope phi^-2 per rung", (ns[2], ref[2]), xytext=(6, -12), textcoords="offset points",
                    fontsize=8, color=INK)
        ax.set_title(f"{ttl}  [{drawn} ladders drawn]", fontsize=10, color=INK, loc="left")
        ax.set_xlabel("rung n  (phi -> F(n+1)/F(n))", fontsize=9, color=INK2)
        ax.set_ylabel("defect / circumradius", fontsize=9, color=INK2)
        ax.set_xlim(0.5, NRUNG + 2.5)
    # (c) Pell + cubic CF
    ax = axes[2]
    pell_cols = [S1, S2, S3]
    for ci, (sym, r) in enumerate([(s, r) for s, r in ladders.items() if "pell" in r]):
        d = np.array([t["planarity_defect"] for t in r["pell"]["rungs"]], float)
        d[~(d > 1e-15)] = np.nan
        ax.semilogy(ns, d, color=pell_cols[ci % 3], lw=1.8, marker="o", ms=3.5, label=f"{sym}, Pell ladder (Q(sqrt2))")
    ref = 0.5 * (1 + 2 ** 0.5) ** (-2.0 * ns)
    ax.semilogy(ns, ref, color=INK, lw=1.0, ls="--")
    ax.annotate("slope (1+sqrt2)^-2", (ns[2], ref[2]), xytext=(6, -12), textcoords="offset points", fontsize=8, color=INK)
    kk = np.array([t["k"] for t in cub["rungs"]])
    dc = np.array([t["planarity_defect"] for t in cub["rungs"]], float)
    ax.semilogy(kk, dc, color=INK2, lw=1.4, marker="s", ms=3.5, ls=":",
                label=f"{cub['symbol']}, cubic a, CF convergent k (irregular steps = partial quotients)")
    leg = ax.legend(fontsize=8, frameon=False, loc="lower left")
    for txt in leg.get_texts():
        txt.set_color(INK2)
    ax.set_title("(c) octahedral ladders: Pell (Q(sqrt2)) and CF of a cubic (module rank 2)", fontsize=10,
                 color=INK, loc="left")
    ax.set_xlabel("rung n (Pell) / convergent index k (cubic)", fontsize=9, color=INK2)
    ax.set_ylabel("planarity defect / circumradius", fontsize=9, color=INK2)
    ax.set_xlim(0.5, max(NRUNG, kk.max()) + 1)
    # (d) defect vs H
    ax = axes[3]
    Ls = ladders[ssd]["fib"]["rungs"]
    H = np.array([t["H"] for t in Ls], float)
    d = np.array([t["planarity_defect"] for t in Ls], float)
    ax.loglog(H, d, color=S1, lw=1.8, marker="o", ms=3.5, label=f"{ssd} SSD, module rank 2, Fibonacci")
    for lab, col, mk, nm in (("product", S2, "^", "rank 4, product ladder F_n x CF(a)"),
                             ("lll", S3, "D", "rank 4, LLL simultaneous approximation")):
        fr = r4[lab]["frontier"]
        ax.loglog([t["H"] for t in fr], [t["planarity_defect"] for t in fr], color=col, lw=1.8, marker=mk, ms=4,
                  label=f"{r4['symbol']} {nm}")
    Hr = np.logspace(1, 9, 50)
    for ex, ls in ((2, "--"), (4 / 3, "-."), (1, ":")):
        ax.loglog(Hr, 0.5 * Hr ** (-ex), color=INK, lw=0.9, ls=ls)
        ax.annotate(f"H^-{ex:.3g}", (Hr[-8], 0.5 * Hr[-8] ** (-ex)), xytext=(3, 3), textcoords="offset points",
                    fontsize=8, color=INK)
    ax.set_xlabel("H = largest integer coordinate of the approximant", fontsize=9, color=INK2)
    ax.set_ylabel("planarity defect / circumradius (Pareto frontier)", fontsize=9, color=INK2)
    ax.set_title("(d) cost of a rung: one parameter (rank 2) vs three (rank 4)", fontsize=10, color=INK, loc="left")
    leg = ax.legend(fontsize=8, frameon=False, loc="lower left")
    for txt in leg.get_texts():
        txt.set_color(INK2)
    fig.text(0.005, 0.003, "Grey: every other Q(phi) ladder.  Zero defects (exactly planar / exactly isohedral rungs) are "
             "not drawn.  Dashed/dotted: reference rates.", fontsize=8.5, color=INK2)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(FIG_D, dpi=140, facecolor=SURF)
    plt.close(fig)
    log(f"figure -> {FIG_D}")


# ============================================================================================================
def main():
    t0 = time.time()
    census, per_poly, P = field_census()
    ladders, lifted, oc = build_ladders(census, per_poly)
    ladder_summary(ladders)
    B = IF.parse_appendix_b()
    rows = {r["orbit"]: r for r in B}
    polys = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))["polyhedra"]
    cub = cubic_cf_ladder(polys, rows)
    r4 = rank4_demo(polys, rows)
    chk = checks(lifted, ladders)
    cid = cubic_identifications()
    prior_art_note()
    figures(ladders, lifted, cub, r4)
    OUT.write_text(json.dumps({"census_per_orbit": census, "census_per_polyhedron": per_poly,
                               "ladders": ladders, "cubic_cf_ladder_tO-1.1": cub, "rank4_demo": r4, "cubic_identifications": cid,
                               "checks": chk}, indent=1, default=str), encoding="utf-8")
    log(f"\nresults -> {OUT}\nlog -> {LOG}\ntotal {time.time() - t0:.0f}s")
    LOG.write_text("\n".join(_log), encoding="utf-8")


if __name__ == "__main__":
    main()
