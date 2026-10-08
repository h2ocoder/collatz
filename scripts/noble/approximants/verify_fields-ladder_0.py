"""
verify_fields-ladder_0.py -- skeptical, independent re-check of the FIELD CENSUS claim of fields_ladder.py
(section A of fields_ladder.log): field F = Q(all vertex-coordinate ratios) in Hill's frame for every orbit
carrying one of Hill's 146 noble polyhedra, tallied per polyhedron.

Independence from fields_ladder.py:
  * roots a, b of Hill's Appendix-B polynomials are recomputed with mpmath.polyroots at 1500 digits (root chosen
    nearest to the value item1_facetings actually used, which is what the census claims to report);
  * the generating point p is rebuilt from my own exact mirror normals (derived from IF.REFL by hand, signs
    matched to IF.chamber_normals) and compared with IF.generating_point;
  * the field is NOT obtained from the a, b tower.  Instead I take coordinate ratios of p and of g.p for an
    exact group element g (for *532: the third mirror, entries in Q(sqrt5)), find the minimal polynomial over Q of
    a ratio theta by PSLQ (found at 700 digits, accepted only if the residual at 1500 digits is < 1e-1350),
    prove it irreducible EXACTLY (sympy factor_list over Q), and then show every other ratio, sqrt5 (for *532),
    and Hill's a, b lie in Q(theta) (PSLQ, same acceptance rule).  Then F = Q(theta), [F:Q] = deg theta.
  * Galois type of quartic fields: sympy galois_group (exact) on the minimal polynomial of theta; quadratic
    subfields Q(sqrt m) detected by EXACT factorisation of the minimal polynomial over Q(sqrt m).
  * containment of sqrt5 / degree over Q(sqrt5): exact factorisation over Q(sqrt5).
  * also: are the 104 orbits pairwise distinct?  For the 3 rows whose printed approximation does not satisfy
    the printed polynomial (sD-3, sD-16, gD-15): which root was used and how many positive real roots exist.
Outputs: verify_fields-ladder_0.log / .json in this folder.  Imports (does not modify) scripts/noble/item1_facetings.py.
Nothing here concerns 3x+1 or RH.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/verify_fields-ladder_0.py
"""
from __future__ import annotations

import json
import sys
import time
from collections import Counter
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

HERE = Path(__file__).resolve().parent
NOBLE = HERE.parent
sys.path.insert(0, str(NOBLE))
import item1_facetings as IF  # noqa: E402

LOG = HERE / "verify_fields-ladder_0.log"
OUT = HERE / "verify_fields-ladder_0.json"
DV = 1500          # digits of every value
DP = 700           # digits handed to PSLQ
ACC = DV - 150     # accept a relation only if relative residual < 10^-ACC at DV digits
X = sp.Symbol("x")
_log = []


def log(*a):
    s = " ".join(str(t) for t in a)
    print(s, flush=True)
    _log.append(s)


def root_near(cs, x0):
    with mp.workdps(DV):
        rs = mp.polyroots([mp.mpf(c) for c in cs], maxsteps=4000, extraprec=4000)
        real = [mp.re(z) for z in rs if abs(mp.im(z)) < mp.mpf(10) ** -(DV - 100)]
        z = min(real, key=lambda t: abs(t - x0))
        npos = sum(1 for t in real if t > 0)
    return z, npos, sorted(float(t) for t in real)


def rel_of(vec, maxc=10 ** 40, dps=DP):
    with mp.workdps(dps):
        rel = mp.pslq([+v for v in vec], maxcoeff=maxc, maxsteps=10 ** 6)
    if rel is None:
        return None
    with mp.workdps(DV):
        t = [c * v for c, v in zip(rel, vec)]
        sc = max(abs(u) for u in t)
        res = abs(mp.fsum(t)) / sc if sc else mp.mpf(1)
    return rel if res < mp.mpf(10) ** (-ACC) else None


def minpoly(theta, dmax=24):
    for maxc, dps in ((10 ** 40, DP), (10 ** 200, 1200)):
        for d in range(1, dmax + 1):
            with mp.workdps(DV):
                vec = [theta ** k for k in range(d + 1)]
            rel = rel_of(vec, maxc, dps)
            if rel is not None and rel[-1] != 0:
                return [int(c) for c in reversed(rel)]  # highest first
    return None


def in_field(g, theta, d):
    """is g in Q(theta) (deg d)?  PSLQ on [g, 1, theta, ..., theta^(d-1)]."""
    for maxc, dps in ((10 ** 60, DP), (10 ** 300, 1300)):
        with mp.workdps(DV):
            vec = [g] + [theta ** k for k in range(d)]
        rel = rel_of(vec, maxc, dps)
        if rel is not None and rel[0] != 0:
            return True, max(len(str(abs(c))) for c in rel)
    return False, None


# exact unit normals, before sign matching
def exact_normals(gname):
    with mp.workdps(DV + 20):
        phi = (1 + mp.sqrt(5)) / 2
        r2 = 1 / mp.sqrt(2)
        if gname == "*532":
            cand = [[1, 0, 0], [0, 1, 0], [phi / 2, mp.mpf(1) / 2, (1 - phi) / 2]]
        elif gname == "*432":
            cand = [[1, 0, 0], [r2, -r2, 0], [0, r2, -r2]]
        else:
            cand = [[r2, -r2, 0], [r2, r2, 0], [0, r2, -r2]]
        Nf = IF.chamber_normals(IF.REFL[gname])
        rows = []
        for c, nf in zip(cand, Nf):
            c = [mp.mpf(t) for t in c]
            s = 1 if sum(float(ci) * ni for ci, ni in zip(c, nf)) > 0 else -1
            c = [s * t for t in c]
            assert max(abs(float(t) - ni) for t, ni in zip(c, nf)) < 1e-12
            assert abs(mp.fsum(t * t for t in c) - 1) < mp.mpf(10) ** -(DV - 10)
            rows.append(c)
    return mp.matrix(rows)


def exact_R3_532():
    with mp.workdps(DV + 20):
        phi = (1 + mp.sqrt(5)) / 2
        return mp.matrix([[1 - phi, -phi, 1], [-phi, 1, phi - 1], [1, phi - 1, phi]]) / 2


def factor_degrees(cs, ext):
    f = sp.Poly(cs, X).as_expr()
    fl = sp.factor_list(f, X, extension=ext) if ext is not None else sp.factor_list(f, X)
    return sorted(sp.Poly(g, X).degree() for g, m in fl[1] for _ in range(m))


def main():
    t0 = time.time()
    rows = {r["orbit"]: r for r in IF.parse_appendix_b()}
    fac = json.loads((NOBLE / "item1_facetings.json").read_text(encoding="utf-8"))
    polys = {k: v for k, v in fac["polyhedra"].items() if v}
    log("== verify_fields-ladder_0: independent field census")
    log(f"  orbits with polyhedra: {len(polys)}; polyhedra: {sum(len(v) for v in polys.values())}")
    claimed = json.loads((HERE / "fields_ladder.json").read_text(encoding="utf-8"))["census_per_orbit"]

    res = {}
    gp_dev = 0.0
    pts_float = {}
    for name in polys:
        ot = name.split("-")[0] if "-" in name else name
        gname, pat, chiral = IF.ORBIT_TYPES[ot]
        fam = {"*532": "ico", "*432": "oct", "*332": "tet"}[gname]
        row = rows.get(name)
        a = b = None
        info = {"orbit": name, "family": fam}
        if row is not None:
            a, npa, reala = root_near(row["a_poly"], row["a_refined"])
            info["a_used"] = mp.nstr(a, 20)
            info["a_positive_real_roots"] = npa
            info["a_printed_approx"] = row["a_approx"]
            if "b_poly" in row:
                b, npb, realb = root_near(row["b_poly"], row["b_refined"])
                info["b_used"] = mp.nstr(b, 20)
                info["b_positive_real_roots"] = npb
                info["b_printed_approx"] = row["b_approx"]
        vals = [{"0": 0, "1": 1, "a": a, "b": b}[t] if isinstance(t, str) else t for t in pat]
        N = exact_normals(gname)
        with mp.workdps(DV):
            p = mp.lu_solve(N, mp.matrix([mp.mpf(v) for v in vals]))
            p = [p[i] for i in range(3)]
        pf = np.array([float(t) for t in p])
        pif = IF.generating_point(gname, *[float(v) for v in vals])
        gp_dev = max(gp_dev, float(np.abs(pf - pif).max()))
        pts_float[name] = (gname, chiral, pf)
        # F-generators: coordinate ratios of p (and of R3.p for *532)
        pts = [p]
        if fam == "ico":
            R3 = exact_R3_532()
            with mp.workdps(DV):
                q = R3 * mp.matrix(p)
                pts.append([q[i] for i in range(3)])
        gens = []
        with mp.workdps(DV):
            for v in pts:
                den = max(v, key=lambda t: abs(t))
                for t in v:
                    rr = t / den
                    if abs(rr) > mp.mpf(10) ** -(DV - 50) and abs(abs(rr) - 1) > mp.mpf(10) ** -(DV - 50):
                        gens.append(rr)
        extra = []
        with mp.workdps(DV):
            if fam == "ico":
                extra.append(("sqrt5", mp.sqrt(5)))
            if a is not None:
                extra.append(("a", a))
            if b is not None:
                extra.append(("b", b))
        # theta: try single ratios, then combinations, until every generator is in Q(theta)
        best = None
        cands = list(gens)
        with mp.workdps(DV):
            if len(gens) >= 2:
                cands += [gens[0] + 2 * gens[1], gens[0] + 3 * gens[-1] + 5 * gens[1]]
        if not gens:
            best = (mp.mpf(1), [1, -1], 1)
        for th in cands:
            if best is not None:
                break
            mpol = minpoly(th)
            if mpol is None:
                continue
            d = len(mpol) - 1
            ok = all(in_field(g, th, d)[0] for g in gens)
            if ok:
                best = (th, mpol, d)
        if best is None:
            info["error"] = "no primitive element found"
            res[name] = info
            log(f"  {name}: NO PRIMITIVE ELEMENT FOUND")
            continue
        th, mpol, d = best
        info["deg"] = d
        info["minpoly_theta"] = mpol
        fl = sp.factor_list(sp.Poly(mpol, X).as_expr(), X)
        info["minpoly_irreducible_exact"] = (len(fl[1]) == 1 and fl[1][0][1] == 1)
        memb = {}
        for nm, val in extra:
            okk, dig = in_field(val, th, d) if d > 1 else (rel_of([val, mp.mpf(1)]) is not None, 1)
            memb[nm] = okk
        info["in_F"] = memb
        # classification
        if d >= 2:
            info["factor_degrees_over_Q(sqrt5)"] = factor_degrees(mpol, sp.sqrt(5))
        if d == 4:
            G, _ = galois_group(sp.Poly(mpol, X))
            order = G.order()
            info["galois_order"] = order
            info["galois_cyclic"] = bool(G.is_cyclic)
            subs = []
            for m in (2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 26, 29, 30, 33, 34, 35, 37, 41, 85, 51, 65, 55):
                if max(factor_degrees(mpol, sp.sqrt(m))) < 4:
                    subs.append(m)
            info["quadratic_subfields_sqrt_m"] = subs
        if d == 2:
            disc = mpol[1] ** 2 - 4 * mpol[0] * mpol[2]
            sf = sp.factorint(abs(disc))
            info["quadratic_field_sqrt"] = int(np.prod([pp ** (e % 2) for pp, e in sf.items()])) * (1 if disc > 0 else -1)
        if d == 3:
            info["cubic_disc"] = int(sp.discriminant(sp.Poly(mpol, X)))
        res[name] = info
        cl = claimed[name]
        agree = (cl["field_degree"] == d)
        log(f"  {name:6s} {fam:3s} deg {d:2d} (claimed {cl['field_degree']}) {'OK ' if agree else 'DIFF'} "
            f"irreducible={info['minpoly_irreducible_exact']} in_F={memb} "
            f"over_Q5={info.get('factor_degrees_over_Q(sqrt5)')} "
            + (f"G_order={info.get('galois_order')} cyclic={info.get('galois_cyclic')} sub={info.get('quadratic_subfields_sqrt_m')}" if d == 4 else "")
            + (f"Q(sqrt{info['quadratic_field_sqrt']})" if d == 2 else "")
            + f" | claimed: {cl['field']}")
    log(f"\n  generating-point check vs IF.generating_point: max |dp| = {gp_dev:.1e}")

    # ---- classification into the claimed buckets
    def bucket(info):
        d = info["deg"]
        fam = info["family"]
        has5 = info.get("in_F", {}).get("sqrt5", False) or (d >= 2 and max(info["factor_degrees_over_Q(sqrt5)"]) <= d // 2)
        if d == 1:
            return "Q", "Q"
        if d == 2:
            return {2: "Q(sqrt2)", 5: "Q(sqrt5)"}.get(info["quadratic_field_sqrt"], f"Q(sqrt{info['quadratic_field_sqrt']})"), None
        if d == 3:
            return "cubic over Q", None
        if d == 4 and has5:
            if info["galois_order"] == 4 and not info["galois_cyclic"]:
                sub = [m for m in info["quadratic_subfields_sqrt_m"] if m != 5]
                return "quadratic over Q(sqrt5)", f"V4 Q(sqrt5, sqrt{min(sub)})"
            if info["galois_order"] == 4:
                return "quadratic over Q(sqrt5)", "C4"
            return "quadratic over Q(sqrt5)", f"non-Galois (|Gal|={info['galois_order']})"
        if d == 6 and has5:
            return "cubic over Q(sqrt5)", None
        return "higher", None

    per_poly = []
    for name, lst in polys.items():
        if "deg" not in res[name]:
            continue
        bk, sub = bucket(res[name])
        for q in lst:
            per_poly.append({"sym": q["hill_symbol"], "orbit": name, "deg": res[name]["deg"], "bucket": bk, "sub": sub})
    tb = Counter(r["bucket"] for r in per_poly)
    td = Counter(r["deg"] for r in per_poly)
    ts = Counter(r["sub"] for r in per_poly if r["bucket"] == "quadratic over Q(sqrt5)")
    log("\n  TALLY (this check) by bucket:", dict(tb))
    log("  TALLY (this check) by [F:Q]:", dict(sorted(td.items())))
    log("  quadratic-over-Q(sqrt5) split:", dict(ts))
    claim_b = {"Q": 3, "Q(sqrt2)": 3, "Q(sqrt5)": 41, "cubic over Q": 6, "quadratic over Q(sqrt5)": 37,
               "cubic over Q(sqrt5)": 15, "higher": 41}
    claim_d = {1: 3, 2: 44, 3: 6, 4: 39, 5: 2, 6: 15, 8: 13, 10: 10, 12: 14}
    log(f"  bucket tally equals claim: {dict(tb) == claim_b}; [F:Q] tally equals claim: {dict(td) == claim_d}")
    diffs = [n for n in res if "deg" in res[n] and res[n]["deg"] != claimed[n]["field_degree"]]
    log(f"  orbits whose degree differs from the claim: {diffs}")
    log(f"  irreducibility proved exactly for all minimal polynomials: {all(r.get('minpoly_irreducible_exact') for r in res.values())}")
    notin = {n: r["in_F"] for n, r in res.items() if not all(r.get("in_F", {}).values())}
    log(f"  orbits where sqrt5 / a / b NOT found in F: {notin}")
    log(f"  UNMATCHED symbols in item1_facetings: {[r['orbit'] + ':' + r['sym'] for r in per_poly if r['sym'] == 'UNMATCHED']}")

    # ---- 2-parameter icosahedral orbits and the b in Q(sqrt5)(a) statement
    two_ico = [n for n in res if res[n]["family"] == "ico" and n.split("-")[0] in ("sD", "gD")]
    log(f"\n  two-parameter icosahedral orbits carrying polyhedra: {len(two_ico)}")
    for n in two_ico:
        r = rows[n]
        da = factor_degrees(r["a_poly"], sp.sqrt(5))
        if len(r["a_poly"]) == 2:
            log(f"    {n}: a rational (a_poly {r['a_poly_text']}), so b is NOT in Q(sqrt5)(a) = Q(sqrt5); F = Q(sqrt5, b)")

    # ---- flagged rows
    log("\n  rows whose printed approximation is off the printed polynomial:")
    for n in ("sD-3", "sD-16", "gD-15"):
        r = rows[n]
        log(f"    {n}: a printed {r['a_approx']} used {res[n].get('a_used')} (#positive real roots {res[n].get('a_positive_real_roots')}); "
            f"b printed {r.get('b_approx')} used {res[n].get('b_used')} (#positive real roots {res[n].get('b_positive_real_roots')})")
    # duplicate a polynomials / approximations in Appendix B (copy typos)
    seen = {}
    for n, r in rows.items():
        for k in ("a", "b"):
            if f"{k}_poly" in r:
                seen.setdefault((k, tuple(r[f"{k}_poly"])), []).append(n)
    dup = {f"{k}:{list(v)}": names for (k, v), names in seen.items() if len(names) > 1 and len(v) > 2}
    log(f"    identical printed minimal polynomials shared by several rows (deg > 1): {dup}")

    # ---- orbit distinctness (sorted squared-distance spectrum of normalised orbits)
    sig = {}
    for n, (gname, chiral, pf) in pts_float.items():
        G = IF.GROUPS[gname]
        if chiral:
            G = [g for g in G if np.linalg.det(g) > 0]
        pts = []
        for g in G:
            v = g @ pf
            if all(np.linalg.norm(v - w) > 1e-9 * np.linalg.norm(pf) for w in pts):
                pts.append(v)
        P = np.array(pts) / np.linalg.norm(pf)
        D = np.round(np.sort(np.linalg.norm(P[0] - P[1:], axis=1)), 8)
        sig[n] = (len(P), tuple(D.tolist()))
    inv = Counter(sig.values())
    dups = [[n for n in sig if sig[n] == k] for k, c in inv.items() if c > 1]
    log(f"\n  orbits with identical (|V|, distance spectrum from one vertex): {dups}")
    log(f"\n  total time {time.time() - t0:.0f}s")
    OUT.write_text(json.dumps({"per_orbit": res, "tally_bucket": dict(tb), "tally_degree": {str(k): v for k, v in td.items()},
                               "quadratic_split": {str(k): v for k, v in ts.items()}, "degree_diffs": diffs,
                               "duplicate_orbits": dups}, indent=1, default=str), encoding="utf-8")
    LOG.write_text("\n".join(_log) + "\n", encoding="utf-8")


if __name__ == "__main__" and not (len(sys.argv) > 1 and sys.argv[1] == "exact"):
    main()


# ============================================================================================================
# EXACT side check (run with argument 'exact'): degrees [Q(sqrt5, a):Q], [Q(sqrt5, b):Q] (ico) and
# [Q(a/sqrt2):Q], [Q(b):Q] (oct) by resultants + exact factorisation over Q, independent of factoring over
# Q(sqrt5) and of PSLQ.  Since sqrt5, a, b (ico) resp. a/sqrt2, b (oct) all lie in F (ratio argument), these are
# exact LOWER bounds for [F:Q]; equality with the PSLQ degree pins [F:Q] from both sides.
# ============================================================================================================
def _deg_of_combo(polys_vals, coeffs):
    """exact degree over Q of sum c_i * alpha_i, alpha_i root of integer poly P_i (given with numeric value)."""
    ys = sp.symbols(f"y0:{len(polys_vals)}")
    # iterated resultants: theta = sum c_i y_i
    R = sp.Poly(polys_vals[0][0], ys[0]).as_expr().subs(ys[0], (X - sum(c * y for c, y in zip(coeffs[1:], ys[1:]))) / coeffs[0])
    R = sp.together(R)
    R = sp.numer(R)
    for (cs, _), y in zip(polys_vals[1:], ys[1:]):
        R = sp.resultant(sp.expand(R), sp.Poly(cs, y).as_expr(), y)
    val = sum(c * v for c, (_, v) in zip(coeffs, polys_vals))
    best = None
    for g, _m in sp.factor_list(sp.expand(R), X)[1]:
        gp = sp.Poly(g, X)
        cv = [int(c) for c in gp.all_coeffs()]
        with mp.workdps(80):
            r = abs(IF.peval([mp.mpf(c) for c in cv], val)) / max(abs(c) for c in cv)
        if best is None or r < best[0]:
            best = (r, gp.degree())
    return best[1], float(best[0])


def exact_section():
    rows = {r["orbit"]: r for r in IF.parse_appendix_b()}
    claimed = json.loads((HERE / "fields_ladder.json").read_text(encoding="utf-8"))["census_per_orbit"]
    out = {}
    lines = ["== EXACT degree bounds by resultants (verify_fields-ladder_0.py exact)"]
    bad = []
    for name, cl in claimed.items():
        row = rows.get(name)
        if row is None:
            continue
        ot = name.split("-")[0]
        gname = IF.ORBIT_TYPES[ot][0]
        with mp.workdps(120):
            a = mp.findroot(lambda z: IF.peval(row["a_poly"], z), mp.mpf(row["a_refined"]))
            b = mp.findroot(lambda z: IF.peval(row["b_poly"], z), mp.mpf(row["b_refined"])) if "b_poly" in row else None
            s5, s2 = mp.sqrt(5), mp.sqrt(2)
        rec = {}
        if gname == "*532":
            d1, r1 = _deg_of_combo([(row["a_poly"], a), ([1, 0, -5], s5)], [1, 1])
            d2, r2 = _deg_of_combo([(row["a_poly"], a), ([1, 0, -5], s5)], [1, 3])
            rec["deg_Q(sqrt5,a)"] = max(d1, d2)
            if b is not None:
                e1, _ = _deg_of_combo([(row["b_poly"], b), ([1, 0, -5], s5)], [1, 1])
                e2, _ = _deg_of_combo([(row["b_poly"], b), ([1, 0, -5], s5)], [1, 3])
                rec["deg_Q(sqrt5,b)"] = max(e1, e2)
            lower = max(rec.values())
        else:
            if ot == "tO":
                rec["deg_Q(a)"] = max(sp.Poly(g, X).degree() for g, _ in sp.factor_list(sp.Poly(row["a_poly"], X).as_expr(), X)[1])
                lower = rec["deg_Q(a)"]
            else:
                # a/sqrt2: root of a_poly(sqrt2 * y) -> resultant with y^2 - 2 z^2 handled as combo a * (1/sqrt2)
                y = sp.Symbol("y")
                R = sp.resultant(sp.Poly(row["a_poly"], y).as_expr(), y ** 2 - 2 * X ** 2, y)
                val = a / s2
                best = None
                for g, _m in sp.factor_list(R, X)[1]:
                    gp = sp.Poly(g, X)
                    cv = [int(c) for c in gp.all_coeffs()]
                    with mp.workdps(80):
                        r = abs(IF.peval([mp.mpf(c) for c in cv], val)) / max(abs(c) for c in cv)
                    if best is None or r < best[0]:
                        best = (r, gp.degree())
                rec["deg_Q(a/sqrt2)"] = best[1]
                if b is not None:
                    fl = sp.factor_list(sp.Poly(row["b_poly"], X).as_expr(), X)[1]
                    bb = None
                    for g, _m in fl:
                        gp = sp.Poly(g, X)
                        cv = [int(c) for c in gp.all_coeffs()]
                        with mp.workdps(80):
                            r = abs(IF.peval([mp.mpf(c) for c in cv], b)) / max(abs(c) for c in cv)
                        if bb is None or r < bb[0]:
                            bb = (r, gp.degree())
                    rec["deg_Q(b)"] = bb[1]
                lower = max(rec.values())
        rec["exact_lower_bound"] = lower
        rec["claimed"] = cl["field_degree"]
        rec["lower_bound_attains_claim"] = (lower == cl["field_degree"])
        if lower != cl["field_degree"]:
            bad.append(name)
        out[name] = rec
        lines.append(f"  {name:6s} {rec}")
    lines.append(f"  orbits where the exact lower bound is BELOW the claimed degree (claim then rests on PSLQ only): {bad}")
    lines.append(f"  orbits where the exact lower bound EXCEEDS the claim: {[n for n, r in out.items() if r['exact_lower_bound'] > r['claimed']]}")
    for s in lines:
        print(s, flush=True)
    (HERE / "verify_fields-ladder_0_exact.log").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (HERE / "verify_fields-ladder_0_exact.json").write_text(json.dumps(out, indent=1), encoding="utf-8")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "exact":
    exact_section()
