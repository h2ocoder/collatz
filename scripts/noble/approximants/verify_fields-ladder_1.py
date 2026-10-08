"""
verify_fields-ladder_1.py -- skeptical re-derivation of the 'fields-ladder' claim (coordinate-module rank census).

CLAIM under test (fields_ladder.py, section A):
  r = dim_Q span_Q{all vertex coordinates} decides the number of ladder parameters (r - 1), not [F:Q];
  for icosahedral orbits r = 2 dim_{Q(phi)} span{1, a, b} in {2, 4, 6}; census over Hill's 146 noble polyhedra
  r = 1: 3, 2: 45, 3: 9, 4: 37, 6: 52; by family ico r2 41 / r4 37 / r6 52, oct r1 2 / r2 4 / r3 9, tet r1 1;
  tO-1.1 has a cubic field but r = 2 because p / (p_z - p_y) = (0, a, 1 + a).

What this script does INDEPENDENTLY of fields_ladder.py (only Hill's Appendix-B polynomials, the orbit-type table
and the reflection matrices are taken from item1_facetings.py, which is the shared source of truth):
  V1  rebuild every vertex orbit at 160 digits with its OWN group closure (full reflection group, or the rotation
      subgroup for the snub/chiral orbits sC, sD) and its OWN chamber normals; take ALL coordinates of ALL vertices
      (not just {p_k, phi p_k}) and compute dim_Q of their span by a greedy PSLQ (160 digits, maxcoeff 1e25;
      each relation re-checked at full precision).
  V2  EXACT certificate of r without PSLQ for independence: ico: r = 2 dim_{Q(phi)} span{1,a,b} decided by the
      degrees of a, b over Q(sqrt5) (exact sympy factorisation) and, when deg a = deg b >= 2, by solving the exact
      affine-substitution identity g_b(alpha + beta x) = beta^d g_a(x) over Q(sqrt5); oct: r = dim_Q span{1, x, y}
      with x = a/sqrt2 (tC, rC, sC, gC) or a (tO), y = b, decided the same way over Q.
  V3  exact (symbolic) check of the tO-1 normal form p / (p_z - p_y) = (0, a, 1 + a).
  V4  is 'a T_h-equivariant rational approximant = a Q-linear map M -> Q applied coordinatewise' a characterisation
      or a definition?  Count the dimension of ALL lattice-part-equivariant placements V -> R^3 (sum over
      lattice-part orbits of dim Fix(stabiliser)) and compare with r.
  V5  is Z[phi]^3 'the icosahedral module'?  Test I-invariance of Z[phi]^3 in Hill's frame and the index of the
      Z-span of the 12 icosahedron vertices in Z[phi]^3 = Z^6.
  V6  tallies (per polyhedron) and the relation r <= [F:Q]; list where r < [F:Q] (the only cases where the
      claim 'r, not [F:Q]' has content).
Outputs: verify_fields-ladder_1.log, verify_fields-ladder_1.json (this folder).  Nothing here concerns 3x+1 or RH.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/verify_fields-ladder_1.py
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
NOBLE = HERE.parent
sys.path.insert(0, str(NOBLE))
import item1_facetings as IF  # noqa: E402  (read-only use: Appendix B parser, ORBIT_TYPES)

LOG = HERE / "verify_fields-ladder_1.log"
OUT = HERE / "verify_fields-ladder_1.json"
DPS = 160
_log = []


def log(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    _log.append(s)


mp.mp.dps = DPS + 20
PHI = (1 + mp.sqrt(5)) / 2
X = sp.Symbol("x")


# ---------------------------------------------------------------------------------------------------------------
# V1: own high-precision groups, normals, orbits, rank of ALL coordinates
# ---------------------------------------------------------------------------------------------------------------
def refl_mats():
    I3 = lambda rows: mp.matrix([[mp.mpf(t) for t in r] for r in rows])  # noqa: E731
    h = mp.mpf(1) / 2
    return {
        "*332": [I3([[0, 1, 0], [1, 0, 0], [0, 0, 1]]), I3([[0, -1, 0], [-1, 0, 0], [0, 0, 1]]),
                 I3([[1, 0, 0], [0, 0, 1], [0, 1, 0]])],
        "*432": [I3([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]), I3([[0, 1, 0], [1, 0, 0], [0, 0, 1]]),
                 I3([[1, 0, 0], [0, 0, 1], [0, 1, 0]])],
        "*532": [I3([[-1, 0, 0], [0, 1, 0], [0, 0, 1]]), I3([[1, 0, 0], [0, -1, 0], [0, 0, 1]]),
                 mp.matrix([[h * (1 - PHI), -h * PHI, h], [-h * PHI, h, h * (PHI - 1)], [h, h * (PHI - 1), h * PHI]])],
    }


def key(m):
    return tuple(round(float(m[i, j]), 9) for i in range(3) for j in range(3))


def closure(gens):
    e = mp.eye(3)
    seen = {key(e): e}
    fr = [e]
    while fr:
        nxt = []
        for a in fr:
            for g in gens:
                c = g * a
                k = key(c)
                if k not in seen:
                    seen[k] = c
                    nxt.append(c)
        fr = nxt
    return list(seen.values())


def normals(gens):
    ns = []
    for R in gens:
        P = (mp.eye(3) - R) / 2
        i = max(range(3), key=lambda t: P[t, t])
        col = [P[t, i] / mp.sqrt(P[i, i]) for t in range(3)]
        ns.append(col)
    for s in product((1, -1), repeat=3):
        N = [[si * t for t in n] for si, n in zip(s, ns)]
        if all(mp.fsum(N[i][k] * N[j][k] for k in range(3)) <= mp.mpf(10) ** -30 for i, j in ((0, 1), (0, 2), (1, 2))):
            return mp.matrix(N)
    raise RuntimeError


def root(cs, x0):
    """Newton refinement of a real root of the integer polynomial cs (highest first) from x0 (own code)."""
    d = [c * (len(cs) - 1 - i) for i, c in enumerate(cs[:-1])]
    x = mp.mpf(x0)
    for _ in range(200):
        x2 = x - IF.peval(cs, x) / IF.peval(d, x)
        if abs(x2 - x) < mp.mpf(10) ** (-(DPS + 15)):
            return x2
        x = x2
    raise RuntimeError("Newton did not converge")


def qrank(values, maxcoeff=10 ** 25):
    basis, rels = [], 0
    for v in values:
        if not basis:
            basis.append(v)
            continue
        with mp.workdps(DPS - 10):
            rel = mp.pslq(basis + [v], maxcoeff=maxcoeff, maxsteps=200000)
        if rel is not None and rel[-1] != 0:
            res = abs(mp.fsum(c * t for c, t in zip(rel, basis + [v])))
            if res < mp.mpf(10) ** (-(DPS - 30)):
                rels += 1
                continue
        basis.append(v)
    return len(basis), rels


def orbit_coords(gname, vals, chiral, G):
    N = normals(refl_mats()[gname])
    p = mp.lu_solve(N, mp.matrix([mp.mpf(v) for v in vals]))
    Gs = [g for g in G if mp.det(g) > 0] if chiral else G
    pts = {}
    for g in Gs:
        q = g * p
        k = tuple(round(float(q[i]), 9) for i in range(3))
        pts[k] = q
    return p, list(pts.values())


# ---------------------------------------------------------------------------------------------------------------
# V2: exact certificates
# ---------------------------------------------------------------------------------------------------------------
def factor_vanishing(poly_expr, val, ext):
    """irreducible factor (over Q or Q(sqrt ext)) of poly_expr vanishing at val (numeric identification)."""
    fl = sp.factor_list(poly_expr, X, extension=sp.sqrt(ext))[1] if ext else sp.factor_list(poly_expr, X)[1]
    best = None
    for g, _ in fl:
        gp = sp.Poly(g, X)
        c = [mp.mpf(sp.N(t, DPS)) for t in gp.all_coeffs()]
        r = abs(IF.peval(c, val)) / max(abs(t) for t in c)
        if best is None or r < best[0]:
            best = (r, sp.Poly(gp.monic().as_expr(), X))
    assert best[0] < mp.mpf(10) ** (-(DPS - 40)), best[0]
    return best[1]


def affine_dependent(ga, gb, aval, bval, ext):
    """Exact: is b = alpha + beta a with alpha, beta in K = Q or Q(sqrt5), beta != 0?  (deg ga = deg gb = d >= 2)
    Solve coefficient identity gb(alpha + beta x) = beta^d ga(x)."""
    d = ga.degree()
    al, be = sp.symbols("al be")
    expr = sp.expand(gb.as_expr().subs(X, al + be * X) - be ** d * ga.as_expr())
    P = sp.Poly(expr, X)
    # coefficient of x^k, k = d-1 .. 0 (the x^d coefficient cancels identically)
    coeffs = [sp.expand(P.coeff_monomial(X ** k)) for k in range(d - 1, -1, -1)]
    # x^{d-1} coefficient is linear in al:  solve, substitute
    c1 = sp.Poly(coeffs[0], al)
    assert c1.degree() == 1, c1
    al_sol = sp.solve(coeffs[0], al)[0]
    eqs = [sp.together(sp.expand(c.subs(al, al_sol))) for c in coeffs[1:]]
    nums = [sp.numer(e) for e in eqs if sp.simplify(e) != 0]
    if not nums:
        return None, "identity holds for all beta?"
    K = sp.QQ.algebraic_field(sp.sqrt(ext)) if ext else sp.QQ
    G = sp.Poly(nums[0], be, domain=K)
    for n in nums[1:]:
        G = G.gcd(sp.Poly(n, be, domain=K))
    cands = []
    if G.degree() >= 1:
        for fac, _ in sp.factor_list(G.as_expr(), be, extension=sp.sqrt(ext) if ext else None)[1]:
            fp = sp.Poly(fac, be)
            if fp.degree() == 1:
                bsol = sp.solve(fac, be)[0]
                if bsol != 0:
                    cands.append(bsol)
    for bsol in cands:
        asol = al_sol.subs(be, bsol)
        lhs = mp.mpf(sp.N(asol, DPS)) + mp.mpf(sp.N(bsol, DPS)) * aval
        if abs(lhs - bval) < mp.mpf(10) ** (-(DPS - 40)):
            return True, f"b = ({sp.nsimplify(asol)}) + ({sp.nsimplify(bsol)}) * a"
    return False, f"{len(cands)} K-rational beta candidate(s), none gives b (gcd degree {G.degree()})"


def exact_rank(fam, ot, row, aval, bval):
    pat = IF.ORBIT_TYPES[ot][1]
    has_a = "a" in pat
    has_b = "b" in pat
    if fam == "tet" or row is None:
        return (2 if fam == "ico" else 1), "no free parameter"
    if fam == "ico":
        ext = 5
        ga = factor_vanishing(sp.Poly(row["a_poly"], X).as_expr(), aval, 5)
        da = ga.degree()
        if not has_b:
            dim = 1 if da == 1 else 2
            return 2 * dim, f"deg_Q(phi) a = {da}"
        gb = factor_vanishing(sp.Poly(row["b_poly"], X).as_expr(), bval, 5)
        db = gb.degree()
        xv, yv, gx, gy, dx, dy = aval, bval, ga, gb, da, db
        mult = 2
    else:
        ext = None
        if ot == "tO":
            xv = aval
            gx = factor_vanishing(sp.Poly(row["a_poly"], X).as_expr(), xv, None)
        else:
            xv = aval / mp.sqrt(2)
            yy = sp.Symbol("yy")
            R = sp.resultant(sp.Poly(row["a_poly"], yy).as_expr(), yy ** 2 - 2 * X ** 2, yy)
            gx = factor_vanishing(R, xv, None)
        dx = gx.degree()
        if not has_b:
            return (1 if dx == 1 else 2), f"deg_Q x = {dx}"
        yv = bval
        gy = factor_vanishing(sp.Poly(row["b_poly"], X).as_expr(), yv, None)
        dy = gy.degree()
        mult = 1
    note = f"deg x = {dx}, deg y = {dy}"
    if dx == 1 and dy == 1:
        return mult * 1, note
    if dx == 1 or dy == 1:
        return mult * 2, note
    if dx != dy:
        return mult * 3, note + " (different degrees => independent)"
    dep, why = affine_dependent(gx, gy, xv, yv, ext)
    return mult * (2 if dep else 3), note + "; affine test: " + str(why)


# ---------------------------------------------------------------------------------------------------------------
def main():
    t0 = time.time()
    res = {}
    B = IF.parse_appendix_b()          # NOTE: this sets mp.mp.dps = 40 globally -> reset below
    mp.mp.dps = DPS + 20
    assert mp.mp.dps == DPS + 20
    rows = {r["orbit"]: r for r in B}
    fac = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))
    polys = fac["polyhedra"]
    names = [k for k, v in polys.items() if v]
    builder = json.loads((HERE / "fields_ladder.json").read_text(encoding="utf-8"))
    bc = builder["census_per_orbit"]
    G = {g: closure(m) for g, m in refl_mats().items()}
    log("== V1/V2  rank of ALL vertex coordinates (own group closure, 160 digits) and exact certificate")
    log(f"  group orders: { {g: len(v) for g, v in G.items()} }; orbits {len(names)}; polyhedra "
        f"{sum(len(polys[k]) for k in names)}")
    per = {}
    for name in names:
        ot = name.split("-")[0]
        gname, pat, chiral = IF.ORBIT_TYPES[ot]
        fam = {"*532": "ico", "*432": "oct", "*332": "tet"}[gname]
        row = rows.get(name)
        aval = bval = None
        if row is not None:
            aval = root(row["a_poly"], row["a_refined"])
            if "b_poly" in row:
                bval = root(row["b_poly"], row["b_refined"])
        vals = [{"0": 0, "1": 1, "a": aval, "b": bval}[t] if isinstance(t, str) else t for t in pat]
        p, pts = orbit_coords(gname, vals, chiral, G[gname])
        pf = np.array([float(t) for t in p])
        pif = IF.generating_point(gname, *[float(v) for v in vals])
        coords = []
        seenk = set()
        for q in pts:
            for i in range(3):
                v = abs(q[i])
                if v < mp.mpf(10) ** (-(DPS - 20)):
                    continue
                k = round(float(v), 10)
                if k in seenk:
                    continue
                seenk.add(k)
                coords.append(v)
        r_num, nrel = qrank(coords)
        r_ex, why = exact_rank(fam, ot, row, aval, bval)
        r_b = bc[name]["module_rank"]
        per[name] = {"family": fam, "chiral_orbit": chiral, "nV": len(pts), "distinct_|coords|": len(coords),
                     "r_numeric_all_coords": r_num, "r_exact": r_ex, "r_builder": r_b, "exact_note": why,
                     "field_degree_builder": bc[name]["field_degree"], "n_poly": len(polys[name]),
                     "gen_point_vs_IF": float(np.abs(pf - pif).max())}
        flag = "" if r_num == r_ex == r_b else "   <-- MISMATCH"
        log(f"  {name:6s} {fam} V={len(pts):3d} |coords|={len(coords):3d} r_num={r_num} r_exact={r_ex} "
            f"r_builder={r_b} [F:Q]={bc[name]['field_degree']} | {why}{flag}")
    res["per_orbit"] = per
    mism = [k for k, v in per.items() if not (v["r_numeric_all_coords"] == v["r_exact"] == v["r_builder"])]
    log(f"  mismatches (numeric-all-coords vs exact vs builder): {mism}")
    log(f"  max |p - IF.generating_point| = {max(v['gen_point_vs_IF'] for v in per.values()):.2e}")
    nV_ok = all(v["nV"] == polys[k][0]["V"] for k, v in per.items())
    log(f"  orbit sizes equal the polyhedra vertex counts in item1_facetings.json: {nV_ok}")
    # tallies per polyhedron
    tal = Counter()
    tal_f = Counter()
    lt = []
    for k, v in per.items():
        tal[v["r_exact"]] += v["n_poly"]
        tal_f[(v["family"], v["r_exact"])] += v["n_poly"]
        if v["r_exact"] < v["field_degree_builder"]:
            lt.append((k, v["r_exact"], v["field_degree_builder"], v["n_poly"]))
    gt = [k for k, v in per.items() if v["r_exact"] > v["field_degree_builder"]]
    log(f"\n== V6 tallies over polyhedra by r (exact): {dict(sorted(tal.items()))}")
    log(f"  by (family, r): {dict(sorted(tal_f.items()))}")
    log(f"  orbits with r > [F:Q] (should be none, coordinates/p_z lie in F): {gt}")
    log(f"  orbits with r < [F:Q] (the only cases where 'r, not [F:Q]' changes the parameter count): "
        f"{len(lt)} orbits, {sum(t[3] for t in lt)} polyhedra")
    log(f"     {[(k, r, d) for k, r, d, _ in lt]}")
    res["tallies"] = {"by_r": dict(tal), "by_family_r": {f"{a}|{b}": c for (a, b), c in tal_f.items()},
                      "r_lt_degree": lt, "r_gt_degree": gt}

    # ---- V3 tO-1 exact
    log("\n== V3 tO-1 normal form (symbolic, any a)")
    a = sp.Symbol("a", positive=True)
    h = sp.sqrt(2) / 2
    Nf = IF.chamber_normals(IF.REFL["*432"])
    cand = [[1, 0, 0], [h, -h, 0], [0, h, -h]]
    rows_s = []
    for c, nf in zip(cand, Nf):
        s = 1 if sum(float(ci) * ni for ci, ni in zip(c, nf)) > 0 else -1
        rows_s.append([s * t for t in c])
    Ns = sp.Matrix(rows_s)
    ps = Ns.LUsolve(sp.Matrix([0, a, 1]))
    nf_ = sp.simplify(ps / (ps[2] - ps[1]))
    log(f"  N (signs matched to IF float normals) = {rows_s}")
    log(f"  p = {list(sp.simplify(ps))};  p/(p_z - p_y) = {list(nf_)}  (claim: (0, a, 1+a)) -> "
        f"{[sp.simplify(u - w) == 0 for u, w in zip(nf_, [0, a, 1 + a])]}")
    res["tO_normal_form"] = [str(t) for t in nf_]

    # ---- V4 general equivariant placements vs r
    log("\n== V4 dimension of ALL lattice-part-equivariant placements V -> R^3 vs r (substitution maps)")
    sp_mats = []
    for perm in [(0, 1, 2), (1, 2, 0), (2, 0, 1), (1, 0, 2), (0, 2, 1), (2, 1, 0)]:
        for sg in product((1, -1), repeat=3):
            m = np.zeros((3, 3))
            for i in range(3):
                m[i, perm[i]] = sg[i]
            sp_mats.append(m)
    v4 = {}
    for name in names:
        ot = name.split("-")[0]
        gname, pat, chiral = IF.ORBIT_TYPES[ot]
        row = rows.get(name)
        vals = []
        for t in pat:
            if isinstance(t, str):
                vals.append({"0": 0.0, "1": 1.0, "a": row["a_refined"] if row else None,
                             "b": row.get("b_refined") if row else None}[t])
            else:
                vals.append(float(t))
        Xv, _ = IF.orbit(gname, *vals, chiral=chiral)
        # lattice part of the VERTEX SET = signed perms preserving Xv
        L = []
        for m in sp_mats:
            Y = Xv @ m.T
            D = np.linalg.norm(Y[:, None, :] - Xv[None, :, :], axis=2)
            if np.all(D.min(axis=1) < 1e-7):
                L.append(m)
        # orbits and stabiliser fixed spaces
        unseen = set(range(len(Xv)))
        dim = 0
        norb = 0
        while unseen:
            i = min(unseen)
            stab = []
            orb = set()
            for m in L:
                y = m @ Xv[i]
                j = int(np.argmin(np.linalg.norm(Xv - y, axis=1)))
                orb.add(j)
                if j == i:
                    stab.append(m)
            unseen -= orb
            norb += 1
            P = sum(stab) / len(stab)
            dim += int(round(np.trace(P)))
        v4[name] = {"lattice_part_order": len(L), "lattice_orbits": norb, "equivariant_dim": dim,
                    "r": per[name]["r_exact"]}
    sel = [k for k in names if per[k]["r_exact"] == 2]
    for k in sel:
        log(f"  {k:6s} |L|={v4[k]['lattice_part_order']:2d} L-orbits={v4[k]['lattice_orbits']} "
            f"dim(all L-equivariant placements)={v4[k]['equivariant_dim']} vs r={v4[k]['r']}")
    gtr = [k for k in names if v4[k]["equivariant_dim"] > v4[k]["r"]]
    log(f"  orbits (all r) where general equivariant placements have MORE freedom than r: {len(gtr)}/{len(names)}")
    log(f"  lattice-part orders on vertex sets: {dict(Counter(v['lattice_part_order'] for v in v4.values()))}")
    res["equivariant_dims"] = v4

    # ---- V5 Z[phi]^3 vs icosahedral module
    log("\n== V5 is Z[phi]^3 I-invariant in Hill's frame? index of the icosahedron-vertex Z-module in Z[phi]^3")
    t = sp.GoldenRatio
    R3 = sp.Rational(1, 2) * sp.Matrix([[1 - t, -t, 1], [-t, 1, t - 1], [1, t - 1, t]])
    Gs = [sp.diag(-1, 1, 1), sp.diag(1, -1, 1), R3]
    # a 5-fold rotation = product of two reflections at angle pi/5
    rot = sp.simplify(Gs[0] * R3)
    ords = [k for k in range(1, 11) if sp.simplify(rot ** k - sp.eye(3)) == sp.zeros(3, 3)]
    img = sp.simplify(rot * sp.Matrix([1, 0, 0]))
    log(f"  rotation r0*r3 has order {ords[0] if ords else '?'}; image of (1,0,0) = {list(img)}")

    def zphi(z):
        z = sp.nsimplify(sp.expand(z), [sp.sqrt(5)])
        z = sp.expand(z)
        c5 = z.coeff(sp.sqrt(5))
        c0 = z - c5 * sp.sqrt(5)
        # m + n phi = (m + n/2) + (n/2) sqrt5
        n = 2 * c5
        m = c0 - n / 2
        return m, n
    mi = [zphi(u) for u in img]
    log(f"  (m, n) with coordinate = m + n phi: {mi}  -> in Z[phi]^3: {all(x.is_integer and y.is_integer for x, y in mi)}")
    ico = []
    for (x, y, z) in [(0, 1, t), (1, t, 0), (t, 0, 1)]:
        for s1, s2 in product((1, -1), repeat=2):
            v = [x, y, z]
            nz = [i for i in range(3) if v[i] != 0]
            v[nz[0]] = s1 * v[nz[0]]
            v[nz[1]] = s2 * v[nz[1]]
            ico.append(v)
    rowsZ = []
    for v in ico:
        r_ = []
        for u in v:
            m, n = zphi(u)
            r_ += [int(m), int(n)]
        rowsZ.append(r_)
    Mz = sp.Matrix(rowsZ)
    from sympy.matrices.normalforms import smith_normal_form
    snf = smith_normal_form(Mz, domain=sp.ZZ)
    diag = [snf[i, i] for i in range(min(snf.shape)) if snf[i, i] != 0]
    log(f"  Z-span of the 12 vertices (0,+-1,+-phi) cyclic: rank {len(diag)}, Smith invariants {diag}, index in "
        f"Z[phi]^3 = {abs(sp.prod(diag))}")
    # invariance of that module under rot: images of the 12 vertices are vertices again
    keys = {tuple(sp.nsimplify(sp.expand(u)) for u in v) for v in ico}
    inv = all(tuple(sp.nsimplify(sp.expand(u)) for u in sp.simplify(rot * sp.Matrix(v))) in keys for v in ico)
    log(f"  12-vertex set invariant under that rotation: {inv}")
    res["Zphi3"] = {"image_e1": [str(u) for u in img], "smith": [int(d) for d in diag]}

    log(f"\ntotal {time.time() - t0:.0f}s")
    OUT.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    LOG.write_text("\n".join(_log) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
