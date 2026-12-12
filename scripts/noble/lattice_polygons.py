"""Cycle polygons of the Z[i] resonance maps as candidate 'noble faces'  (ITEM 2 a, b, c, e of the noble study).

Setting.  For a split prime q = N(p), p = A + Bi (A > B > 0), the resonance rule (scripts/gaussian_rules/gauss.py)
z -> pbar z + c(z) (then forced division by p) acts on the coprime points as g(z) = round(rho z), rho = pbar/p,
a digitised rotation by -2 arg p.  g is EQUIVARIANT under the unit group U = {1, i, -1, -i}: g(uz) = u g(z)
(rounding to the nearest point of the square lattice commutes with the units; no ties since q is odd).

(a) Theory (two lines).  Let f commute with a finite group U of isometries and let C = {z, f z, f^2 z, ...} be a
    cycle whose vertex set lies in one U-orbit, C subset U z.  Then f(z) = h z for some h in U, and by equivariance
    f^j(z) = h^j z.  So C = <h> z, e = ord(h), and the polygon z -> hz -> h^2 z -> ... is the REGULAR ord(h)-gon
    traversed in rotation order: on Z[i] a square (h = +-i), a digon (h = -1) or a point (h = 1); on Z[w] a hexagon,
    triangle, digon or point.  Conversely e_q = 1 (first expansion lands in U z) forces this.  A crossed
    quadrilateral (bow-tie) has 4 vertices but is not a <h>-orbit traversed in rotation order, so it never arises
    this way; more generally no star polygon {n/m} with m >= 2 can, because the crystallographic restriction
    allows only n in {1, 2, 4} (square lattice) or {1, 2, 3, 6} (hex lattice).  This is a triviality of equivariance.
    Checked on the data: resonance.jsonl classes with eq = 1 (e = ord(h)), and the actual point sets from re-sweeps.

(b) For q in {13, 41, 61, 113, 181, 241, 313, 421} (R = 60): every cycle, vertices = expansion inputs in orbit
    order; e, eq, h; winding number w_geo about the centroid; prediction round(e theta') with theta' = theta - 1
    in (-1/2, 1/2] (theta = arg(rho)/2pi in [0,1)) and, for comparison, round(e theta4) with theta4 = {4 theta};
    the D4 stabiliser (units x conjugation) of the vertex set and of the polygon; vertex/edge transitivity;
    best-fit regular star {e/w} by the DFT (polygeom.fourier_fit), rms residual / radius, and kappa sqrt(e)/radius.
    Selection rule (derived in the log): if the cycle is h-invariant with h = exp(2 pi i m/ord h), the nonzero
    Fourier modes satisfy k = m (mod ord h) (Z_k = h omega^{-k e_q} Z_k); in particular w = m (mod ord h).
(c) Compounds: the U-images {uC} of a cycle with e_q > 1 are 4/ord(h) congruent polygons, each <h>-invariant;
    the compound's vertex set is a union of e_q unit-orbits, so it is C4-vertex-transitive iff e_q = 1.
(e) Crossed quadrilaterals.  e = 4, h = -1 (eq = 2): vertices z, f z, -z, -f z in this order -- the diagonals
    bisect each other at 0, so it is a PARALLELOGRAM (convex, or collinear-degenerate iff f z in R z); never a
    bow-tie.  e = 4, h = +-i: square.  Only e = 4, h = 1 (eq = 4) cycles can be crossed.  Census over all 74 primes.

Outputs (this directory): lattice_polygons.log, lattice_polygons.json, lattice_polygons_gallery.png,
lattice_compounds.png, lattice_fit_scaling.png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/lattice_polygons.py
"""
from __future__ import annotations
import os, sys, json, math, cmath, time
from collections import Counter, defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "gaussian_rules"))
import gauss  # noqa: E402
from gauss import (mul, conj, norm, UNITS, UNIT_NAME, ORD, Prime, Modulus, make_rule, sweep_cycles,  # noqa: E402
                   quotient_data, rotation_theta, split_primes, to_complex, fmt)
import polygeom as pg  # noqa: E402

LOG = os.path.join(HERE, "lattice_polygons.log"); JS = os.path.join(HERE, "lattice_polygons.json")
JL_SRC = os.path.join(HERE, "..", "gaussian_rules", "resonance.jsonl")
R, MAXLEN = 60, 60000
FOCUS = [13, 41, 61, 113, 181, 241, 313, 421]

_logf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

# D4 = units x {id, conj}; element names "u" and "u*" (u then conjugation applied first)
D4 = [(UNIT_NAME[u], (lambda u: (lambda z: mul(u, z)))(u)) for u in UNITS] + \
     [(UNIT_NAME[u] + "*", (lambda u: (lambda z: mul(u, conj(z))))(u)) for u in UNITS]
HM = {"1": 0, "i": 1, "-1": 1, "-i": 3}          # h = exp(2 pi i m / ord(h)):  i -> 1/4, -1 -> 1/2, -i -> 3/4

def kick_diagnostic(zs, rho, kstar):
    """Exact mode identity Z_k = E_k / (omega^k - rho) with kicks eps_j = z_{j+1} - rho z_j (E_k = DFT of eps).
    Returns (kick rms over the cycle, residual predicted if the kick spectrum were flat ('white'), max identity error)."""
    e = len(zs); eps = np.roll(zs, -1) - rho * zs
    Z = np.fft.fft(zs) / e; E = np.fft.fft(eps) / e; om = np.exp(2j * math.pi * np.arange(e) / e)
    err = float(np.max(np.abs(Z * (om - rho) - E)))
    kr = float(np.sqrt(np.mean(np.abs(eps) ** 2)))
    mask = np.ones(e, bool); mask[0] = False; mask[kstar] = False
    white = math.sqrt(kr ** 2 / e * float(np.sum(1.0 / np.abs(om[mask] - rho) ** 2))) if mask.any() else 0.0
    return kr, white, err

def analyse_cycle(c, step, M, theta, kappa, keep_pts=200, rho=None):
    """Geometry of one cycle dict from sweep_cycles."""
    cyc = c["cyc"]; V = [z for z in cyc if M.coprime(z)]; e = len(V)
    assert e == c["e"]
    eq, h = quotient_data(cyc, step, M.coprime); hn = UNIT_NAME[h]; oh = ORD[h]
    assert e == eq * oh
    zs = np.array([to_complex(z) for z in V])
    ff = pg.fourier_fit(zs)
    kick_rms, white, id_err = kick_diagnostic(zs, rho, ff["k"]) if (rho is not None and e >= 2) else (None, None, None)
    cen = ff["center"]
    wg = pg.winding(zs, cen) if e >= 2 else 0.0
    tp = theta - 1.0 if theta > 0.5 else theta                 # theta' in (-1/2, 1/2]
    t4 = (4 * theta) % 1; t4p = t4 - 1.0 if t4 > 0.5 else t4
    w_pred = int(round(e * tp)); w_pred4 = int(round(e * t4p))
    st = pg.stabiliser(V, D4)
    shp = pg.shape(V)
    pr, im = pg.crossings(V)
    regular = (e >= 1 and ff["rms"] <= 1e-9 * max(ff["radius"], 1.0))
    sel_ok = (e == 1) or ((ff["w"] - HM[hn]) % oh == 0)
    rec = dict(e=e, eq=eq, h=hn, ordh=oh, len=c["len"], minN=c["minN"], basin=c["basin"],
               w_fit=ff["w"], k_fit=ff["k"], w_geo=(None if wg is None else int(round(wg))), w_geo_err=(None if wg is None else abs(wg - round(wg))),
               w_pred=w_pred, w_pred4=w_pred4, radius=ff["radius"], rms=ff["rms"], rms_over_r=ff["rms_over_r"],
               kse_over_r=(kappa * math.sqrt(e) / ff["radius"] if ff["radius"] > 0 else None),
               center=[cen.real, cen.imag], center_zero=(abs(cen) < 1e-12),
               stab_vset=st["vset"], stab_poly=st["poly"], vset_orbits=st["vset_orbits"], poly_orbits=st["poly_orbits"], edge_orbits=st["edge_orbits"],
               isogonal_vset=(st["vset_orbits"] == 1), isogonal_poly=(st["poly_orbits"] == 1), isotoxal_poly=(st["edge_orbits"] == 1),
               shape=shp, crossings=pr, contacts=im, regular=regular, selection_rule_ok=sel_ok,
               dist_etheta=abs(e * tp - round(e * tp)), kick_rms=kick_rms, white_pred=white, mode_identity_err=id_err)
    if e <= keep_pts: rec["pts"] = [list(z) for z in V]
    return rec, V, ff

def sym_class(r):
    """(i) regular polygon, (ii) h-symmetric only (polygon stabiliser = <h>), (iii) asymmetric, (iv) extra symmetry."""
    S = set(r["stab_poly"]); H = {"1": {"1"}, "-1": {"1", "-1"}, "i": {"1", "i", "-1", "-i"}, "-i": {"1", "i", "-1", "-i"}}[r["h"]]
    if r["regular"] and r["e"] >= 2: return "regular"
    if r["e"] == 1: return "point"
    if S == H: return "h-symmetric only" if r["h"] != "1" else "asymmetric"
    if S > H: return "extra symmetry"
    return "UNEXPECTED(stab smaller than <h>)"

def main():
    T0 = time.time()
    log("Z[i] resonance cycle polygons as 'noble faces' -- R = %d, maxlen = %d" % (R, MAXLEN))
    # ---------------- (a) jsonl tally ----------------
    recs = [json.loads(l) for l in open(JL_SRC, encoding="utf-8")]
    tot = sum(len(r["classes"]) for r in recs); eq1 = Counter(); bad = 0; nc_bad = 0
    for r in recs:
        for c in r["classes"]:
            if c["eq"] == 1: eq1[c["h"]] += 1; bad += (c["e"] != ORD[{"1": (1, 0), "i": (0, 1), "-1": (-1, 0), "-i": (0, -1)}[c["h"]]])
            nc_bad += (c["ncyc"] != 4 // ORD[{"1": (1, 0), "i": (0, 1), "-1": (-1, 0), "-i": (0, -1)}[c["h"]]])
    log("\n== (a) resonance.jsonl: %d primes, %d unit classes; eq = 1 classes: %d  by holonomy %s; e != ord(h) violations: %d; ncyc != 4/ord(h): %d"
        % (len(recs), tot, sum(eq1.values()), dict(eq1), bad, nc_bad))
    log("   eq = 1 means the first expansion lands in U z, so the cycle is {h^j z}: h = -i -> square, h = 1 -> fixed point.")
    log("   No eq = 1 class has h = -1 (digon) or h = +i: the rotation angle -2 arg p lies in (-90 deg, 0), so round(rho z) = -z")
    log("   would need |1 + rho| |z| < 1/sqrt2, impossible for |1 + rho| >= sqrt2; and h = +i would need a 3/4 turn in one step.")

    # ---------------- (b) sweeps ----------------
    out = dict(R=R, maxlen=MAXLEN, focus=FOCUS, primes={}, census={})
    all_cycles = []            # over all 74 primes (light records)
    focus_cycles = {}          # q -> list of (rec, V, ff)
    extra_examples = []        # (q, rec, V, ff): isogonal e > 4 polygons of non-focus primes (gallery)
    reps = {q: rep for q, rep in split_primes(5, 900)}
    for q, rep in sorted(reps.items()):
        p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep); step = make_rule(M, mu)
        theta, theta4 = rotation_theta(mu, rep); kappa = gauss.kappa_rms(rep)
        cyc, dv = sweep_cycles(M, mu, R=R, maxlen=MAXLEN)
        # equivariance spot-check on the window (should be exact)
        viol = 0
        for a in range(-R, R + 1, 7):
            for b in range(-R, R + 1, 7):
                z = (a, b)
                if z == (0, 0): continue
                for u in UNITS[1:]:
                    if step(mul(u, z)) != mul(u, step(z)): viol += 1
        # conjugation closure: is conj(C) the vertex set of a cycle (traversed backwards)?  and does round(rhobar w) invert g on the window?
        vsets = {}
        for c in cyc:
            Vc = [z for z in c["cyc"] if M.coprime(z)]; vsets[frozenset(Vc)] = Vc
        conj_closed = 0; conj_reversed = 0
        for Vc in vsets.values():
            W = [conj(z) for z in Vc]; key = frozenset(W)
            if key in vsets:
                conj_closed += 1
                U = vsets[key]; idx = {v: i for i, v in enumerate(U)}; s0 = idx[W[0]]; L = len(U)
                conj_reversed += all(W[j] == U[(s0 - j) % L] for j in range(L)) if L > 2 else 1
        def g_fwd(z):
            w = step(z)
            while not M.coprime(w): w = step(w)
            return w
        rho = to_complex(mu) / to_complex(rep)
        def dig_rot(w, r):
            v = r * to_complex(w); return (int(round(v.real)), int(round(v.imag)))
        inv_ok = inv_n = 0                                   # pure digitised rotation: round(rhobar round(rho z)) == z ?
        for a in range(-R, R + 1, 3):
            for b in range(-R, R + 1, 3):
                z = (a, b)
                if z == (0, 0): continue
                inv_n += 1; inv_ok += (dig_rot(dig_rot(z, rho), rho.conjugate()) == z)
        bij = (abs(rep[0] - rep[1]) == 1)
        rows = []
        for c in cyc:
            rec, V, ff = analyse_cycle(c, step, M, theta, kappa, keep_pts=(200 if q in FOCUS else 12), rho=rho)
            rec.update(q=q); rows.append(rec)
            if q in FOCUS: focus_cycles.setdefault(q, []).append((rec, V, ff))
            elif rec["isogonal_poly"] and rec["e"] > 4 and not any(t[0] == q for t in extra_examples):
                extra_examples.append((q, rec, V, ff))     # e.g. the D4-orbit octagons, for the gallery
        all_cycles.extend(rows)
        out["primes"][q] = dict(rep=list(rep), theta=theta, theta_prime=(theta - 1 if theta > .5 else theta), theta4=theta4, kappa=kappa,
                                ncyc=len(cyc), div=dv, equivariance_violations=viol, bijective_AeqBplus1=bij,
                                conj_closed=[conj_closed, len(vsets)], conj_reversed=conj_reversed, inverse_rotation_check=[inv_ok, inv_n],
                                cycles=[{k: v for k, v in r.items() if k != "pts"} for r in rows] if q in FOCUS else None)
    log("\n== (b) per-cycle geometry: %d cycles over %d primes (all cycles, not classes); equivariance violations on the window: %d"
        % (len(all_cycles), len(reps), sum(v["equivariance_violations"] for v in out["primes"].values())))

    # consistency checks over all cycles
    chk = Counter()
    for r in all_cycles:
        chk["w_geo==w_fit"] += (r["w_geo"] == r["w_fit"])
        chk["w_geo==w_pred(theta')"] += (r["w_geo"] == r["w_pred"])
        chk["w_geo==w_pred(theta4)"] += (r["w_geo"] == r["w_pred4"])
        chk["w_geo==w_pred4 mod e"] += ((r["w_geo"] - r["w_pred4"]) % r["e"] == 0)
        chk["selection_rule"] += r["selection_rule_ok"]
        chk["center==0 (h!=1)"] += (r["h"] == "1" or r["center_zero"])
        chk["eq1<->regular"] += ((r["eq"] == 1) == (r["regular"] and r["e"] >= 2 or r["e"] == 1))
        chk["crystallographic: e not in {1,2,4} => rms>0"] += (r["e"] <= 2 or r["e"] == 4 or r["rms"] > 0)
        chk["C4-stab==<h>"] += (set(n for n in r["stab_vset"] if not n.endswith("*")) == {"1": {"1"}, "-1": {"1", "-1"}, "i": {"1", "i", "-1", "-i"}, "-i": {"1", "i", "-1", "-i"}}[r["h"]])
        chk["w_geo_int"] += (r["w_geo_err"] is not None and r["w_geo_err"] < 1e-6)
    n = len(all_cycles)
    log("   checks (count of cycles satisfying / %d):" % n)
    for k, v in chk.items(): log("     %-26s %d" % (k, v))
    log("   -> the winding number is round(e theta') with theta' = theta - 1 the SIGNED rotation per step (clockwise, negative);")
    log("      round(e theta4) is the quotient-map prediction and agrees only mod ord(h) structure, not as the planar winding.")
    log("   -> C4-stabiliser of every vertex set is exactly <h> (units u with uC = C are the holonomy powers): proved, confirmed.")
    log("")
    log("   reflections: conj o g o conj = round(rhobar .) is the digitised INVERSE rotation; when g is bijective (A = B + 1, Nouvel-Remila /")
    log("   Roussillon-Coeurjolly, already in scripts/gaussian_rules/README.md) it is g^-1, so conjugation maps cycles to reversed cycles and D4")
    log("   (not only C4) acts on the cycle set.  Per prime: bijective (A = B + 1)?  round(rhobar round(rho z)) = z on a window sample  |  conj(C) is a cycle (reversed) / #vertex sets")
    for q in sorted(out["primes"]):
        P = out["primes"][q]
        log("     q=%-4d A-B=%-3d bij=%-5s inverse %5d/%-5d  conj-closed %4d/%-4d reversed %4d  %s" % (q, P["rep"][0] - P["rep"][1], P["bijective_AeqBplus1"], P["inverse_rotation_check"][0], P["inverse_rotation_check"][1],
            P["conj_closed"][0], P["conj_closed"][1], P["conj_reversed"], "<-- focus" if q in FOCUS else ""))
    nb = [q for q in out["primes"] if out["primes"][q]["bijective_AeqBplus1"]]
    cb = sum(out["primes"][q]["conj_closed"][0] for q in nb); tb = sum(out["primes"][q]["conj_closed"][1] for q in nb)
    cn = sum(out["primes"][q]["conj_closed"][0] for q in out["primes"] if q not in nb); tn = sum(out["primes"][q]["conj_closed"][1] for q in out["primes"] if q not in nb)
    log("   bijective primes (%d): conj-closed %d/%d; non-bijective primes (%d): %d/%d" % (len(nb), cb, tb, len(out["primes"]) - len(nb), cn, tn))
    octs = [r for r in all_cycles if r["isogonal_poly"] and r["e"] > 4]
    log("")
    log("   isogonal (vertex-transitive under own stabiliser) polygons with e > 4: %d -- by (q, e, h, shape, stab): %s" % (len(octs),
        sorted(Counter((r["q"], r["e"], r["h"], r["shape"], ",".join(r["stab_poly"])) for r in octs).items())))
    for r in octs[:4]:
        log("     example q=%d e=%d h=%s eq=%d shape=%s w=%d isotoxal=%s pts=%s" % (r["q"], r["e"], r["h"], r["eq"], r["shape"], r["w_fit"], r["isotoxal_poly"], r.get("pts", "(not kept)")))
    log("   (an 8-point D4-orbit {(+-a, +-b), (+-b, +-a)} of a lattice point, all on the circle of radius sqrt(a^2+b^2), traversed in angular order:")
    log("    isogonal (D4 transitive on vertices) but NOT isotoxal (two edge lengths 2b and (a-b) sqrt2) and NOT regular -- the crystallographic")
    log("    restriction forbids a regular octagon.  They occur only for primes whose rotation angle is near 45 deg: %s)" % sorted({(r["q"], round(360 * abs(out["primes"][r["q"]]["theta_prime"]), 1)) for r in octs}))
    degs = [r for r in all_cycles if r["shape"] == "degenerate"]
    log("   degenerate (edge-through-vertex / collinear contact) polygons: %d -- (q, e, h): %s" % (len(degs), sorted(Counter((r["q"], r["e"], r["h"]) for r in degs).items())[:12]))

    # ---------------- focus-prime tables ----------------
    for q in FOCUS:
        P = out["primes"][q]; rows = [r for r, _, _ in focus_cycles[q]]
        log("\n-- q = %d, p = %s, theta' = %+.4f (%.1f deg/step), theta4 = %.4f, kappa = %.3f, %d cycles, div %.1f%%"
            % (q, fmt(tuple(P["rep"])), P["theta_prime"], 360 * P["theta_prime"], P["theta4"], P["kappa"], P["ncyc"], 100 * P["div"]))
        groups = defaultdict(list)
        for r in rows: groups[(r["e"], r["eq"], r["h"], r["w_fit"], r["shape"])].append(r)
        log("   %5s %4s %3s %5s %7s %-16s %4s %8s %9s %9s %8s %7s" % ("e", "eq", "h", "w", "{e/|w|}", "shape", "n", "r(med)", "rms/r med", "ks_e/r md", "n_refl", "n_isog"))
        for key in sorted(groups)[:45]:
            g = groups[key]
            log("   %5d %4d %3s %5d %7s %-16s %4d %8.1f %9.3f %9.3f %8d %7d" % (key[0], key[1], key[2], key[3], "{%d/%d}" % (key[0], abs(key[3])), key[4], len(g),
                np.median([r["radius"] for r in g]), np.median([r["rms_over_r"] for r in g]) if key[0] > 1 else 0, np.median([r["kse_over_r"] for r in g]) if key[0] > 1 else 0,
                sum(1 for r in g if any(n.endswith("*") for n in r["stab_poly"])), sum(r["isogonal_poly"] for r in g)))
        if len(groups) > 45: log("   ... (%d more groups)" % (len(groups) - 45))
        log("   checks: w_geo == w_fit == round(e theta') for all %d cycles: %s" % (len(rows), all(r["w_geo"] == r["w_fit"] == r["w_pred"] for r in rows)))
        cnt = Counter((r["ordh"], sym_class(r)) for r in rows)
        log("   symmetry classes by holonomy order: " + "; ".join("ord %d: %s = %d" % (k[0], k[1], v) for k, v in sorted(cnt.items())))
        shp = Counter(r["shape"] for r in rows); log("   shapes: %s" % dict(shp))
        log("   isogonal polygons (vertex-transitive under own D4-stabiliser): %d; isotoxal: %d; both (= 'noble' 2D, i.e. regular or regular star): %d"
            % (sum(r["isogonal_poly"] for r in rows), sum(r["isotoxal_poly"] for r in rows), sum(r["isogonal_poly"] and r["isotoxal_poly"] for r in rows)))

    # ---------------- totals over all 74 primes ----------------
    log("\n== totals over all %d primes (%d cycles) ==" % (len(reps), n))
    cnt = Counter((r["ordh"], sym_class(r)) for r in all_cycles)
    log("   (i) regular / (ii) h-symmetric only / (iii) asymmetric / extra symmetry, by holonomy order:")
    for oh in (1, 2, 4):
        sub = {k[1]: v for k, v in cnt.items() if k[0] == oh}
        log("     ord(h) = %d: %s" % (oh, dict(sub)))
    extra = [r for r in all_cycles if sym_class(r) == "extra symmetry"]
    log("   cycles whose polygon stabiliser is larger than <h> (self-conjugate cycles; conjugation maps cycles to reversed cycles when g is bijective): %d; examples: %s"
        % (len(extra), "; ".join("q=%d e=%d h=%s stab=%s" % (r["q"], r["e"], r["h"], ",".join(r["stab_poly"])) for r in extra[:8])))
    isog = [r for r in all_cycles if r["isogonal_poly"]]
    log("   isogonal polygons: %d  (e values %s); isogonal AND isotoxal: %d (e values %s)"
        % (len(isog), sorted(Counter(r["e"] for r in isog).items()), sum(r["isotoxal_poly"] for r in isog),
           sorted(Counter(r["e"] for r in isog if r["isotoxal_poly"]).items())))
    isv = [r for r in all_cycles if r["isogonal_vset"]]
    log("   vertex SET a single orbit of its D4-stabiliser ('noble' in the 2D sense asked for): %d cycles (e values %s; by (e, h): %s)"
        % (len(isv), sorted(Counter(r["e"] for r in isv).items()), sorted(Counter((r["e"], r["h"]) for r in isv).items())))
    log("   -> 2D-noble = point, lattice square (e_q = 1), or the D4-orbit octagon {(+-a,+-b),(+-b,+-a)} (e = 8, e_q = 2, h = -i).")
    shp = Counter((r["e"] if r["e"] <= 4 else ">4", r["shape"]) for r in all_cycles)
    log("   shapes: %s" % sorted(shp.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])))
    crossed = [r for r in all_cycles if r["shape"] == "crossed"]
    log("   self-intersecting (crossed) polygons: %d of %d; by e: %s" % (len(crossed), n, sorted(Counter(r["e"] for r in crossed).items())[:20]))
    log("   star types among crossed: %s" % sorted(Counter("{%d/%d}" % (r["e"], abs(r["w_fit"])) for r in crossed).items(), key=lambda kv: -kv[1])[:15])

    # ---------------- (e) crossed quadrilateral census ----------------
    e4 = [r for r in all_cycles if r["e"] == 4]
    c4 = Counter((r["h"], r["shape"]) for r in e4)
    log("\n== (e) e = 4 cycles over all primes: %d; (holonomy, shape): %s" % (len(e4), sorted(c4.items())))
    log("   h = +-i -> square (regular, eq = 1); h = -1 -> parallelogram z, fz, -z, -fz (diagonals bisect each other at 0): convex or collinear;")
    log("   h = 1 (eq = 4) is the only case that CAN be a bow-tie.  Bow-ties found: %d (all with h = 1: %s)"
        % (sum(1 for r in e4 if r["shape"] == "crossed"), all(r["h"] == "1" for r in e4 if r["shape"] == "crossed")))
    for r in [r for r in e4 if r["shape"] == "crossed"][:10]:
        log("     q=%d  bow-tie cycle %s" % (r["q"], r.get("pts") or "(points not kept)"))
    # the Hofstadter remark
    log("   The 'butterfly' in the Hofstadter plots of this project is a SPECTRUM (energy vs flux) -- a set of points in the")
    log("   (flux, energy) plane, not a polygon; the stephanoid face is a crossed quadrilateral.  Shared content: the word only.")

    # ---------------- (c) compounds ----------------
    log("\n== (c) compounds {uC : u in U} ==")
    comp_rows = []
    for q in FOCUS:
        for rec, V, ff in focus_cycles[q]:
            images = {}
            for u in UNITS:
                W = tuple(mul(u, z) for z in V); key = min(W[k:] + W[:k] for k in range(len(W)))
                images[key] = u
            npoly = len(images); allpts = set(mul(u, z) for u in UNITS for z in V)
            st = pg.stabiliser(sorted(allpts), D4)      # vertex-set stabiliser of the compound
            c4_orbits = len({min(mul(u, z) for u in UNITS) for z in allpts})
            comp_rows.append(dict(q=q, e=rec["e"], eq=rec["eq"], h=rec["h"], npoly=npoly, nverts=len(allpts), c4_orbits=c4_orbits,
                                  c4_transitive=(c4_orbits == 1), d4_stab=st["vset"], d4_transitive=(st["vset_orbits"] == 1)))
    ok = sum(1 for r in comp_rows if r["npoly"] == 4 // ORD[{"1": (1, 0), "i": (0, 1), "-1": (-1, 0), "-i": (0, -1)}[r["h"]]])
    ok2 = sum(1 for r in comp_rows if r["c4_orbits"] == r["eq"])
    ok3 = sum(1 for r in comp_rows if r["c4_transitive"] == (r["eq"] == 1))
    log("   %d compounds (focus primes): #distinct polygons = 4/ord(h) in %d; #C4-orbits of the compound vertex set = e_q in %d;"
        % (len(comp_rows), ok, ok2))
    log("   C4-vertex-transitive iff e_q = 1 in %d; D4-vertex-transitive compounds: %d (with e_q > 1: %d -- accidental reflection symmetry)"
        % (ok3, sum(r["d4_transitive"] for r in comp_rows), sum(r["d4_transitive"] and r["eq"] > 1 for r in comp_rows)))
    log("   -> every compound is 'isohedral' (C4 permutes its 4/ord(h) polygons transitively) by construction; it is 'isogonal' iff e_q = 1,")
    log("      i.e. iff it is a single square -- the 2D 'noble compound' is just the square again.")
    out["census"] = dict(n_cycles=n, by_ord_symclass={"%d|%s" % k: v for k, v in cnt.items()}, shapes={"%s|%s" % k: v for k, v in shp.items()},
                         e4={"%s|%s" % k: v for k, v in c4.items()}, n_crossed=len(crossed), n_isogonal=len(isog),
                         checks=dict(chk), compounds=comp_rows)

    # ---------------- fit-residual scaling ----------------
    big = [r for r in all_cycles if r["e"] >= 5]        # e in {1,2,4} can be exactly regular (rms = 0)
    x = np.log([r["e"] for r in big]); y = np.log([r["rms"] for r in big])
    A = np.vstack([np.ones_like(x), x]).T; coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    kap = np.array([out["primes"][r["q"]]["kappa"] for r in big]); ratio = np.array([r["rms"] for r in big]) / (kap * np.sqrt([r["e"] for r in big]))
    log("\n== fit residual scaling (all cycles with e >= 5, n = %d) ==" % len(big))
    log("   log rms = %.3f + %.3f log e   (random-walk kick prediction: slope 1/2); residual sd %.2f" % (coef[0], coef[1], resid.std()))
    log("   rms / (kappa sqrt e): median %.3f, IQR [%.3f, %.3f]  (a Brownian bridge of e steps has rms deviation about its mean ~ sqrt(1/12) = 0.289 of kappa sqrt e)"
        % (np.median(ratio), np.percentile(ratio, 25), np.percentile(ratio, 75)))
    rr = np.array([r["rms_over_r"] for r in big]); dd = np.array([r["dist_etheta"] for r in big])
    cc = np.corrcoef(np.log(rr), np.log(np.maximum(dd, 1e-9)))[0, 1]
    log("   corr(log rms/r, log ||e theta'||) = %.3f  (radius law r|1-rho^e| ~ kappa sqrt e makes rms/r ~ 2 pi ||e theta'|| up to a constant)" % cc)
    # mode identity and the white-kick model
    ide = max(r["mode_identity_err"] for r in big); kr = np.array([r["kick_rms"] for r in big]); wp = np.array([r["white_pred"] for r in big])
    rmsb = np.array([r["rms"] for r in big]); kq = kr / kap; rw = rmsb / wp
    log("   exact mode identity Z_k (omega^k - rho) = E_k (kicks eps_j = z_{j+1} - rho z_j): max error %.1e over %d cycles" % (ide, len(big)))
    log("   white-kick model (flat kick spectrum, iid kicks of rms kappa): rms = kappa sqrt(e) sqrt((pi^2/sin^2(pi d) - 1/d^2)/(4 pi^2)),")
    log("   d = e theta' - k*  ->  between sqrt(1/12) = 0.289 (d = 0) and 0.386 (|d| = 1/2) times kappa sqrt e.")
    log("   kick rms on cycles / kappa: median %.3f IQR [%.3f, %.3f];  actual rms / white-model rms (cycle's own kicks): median %.3f IQR [%.3f, %.3f]"
        % (np.median(kq), np.percentile(kq, 25), np.percentile(kq, 75), np.median(rw), np.percentile(rw, 25), np.percentile(rw, 75)))
    # within-prime (fixed-effects) slopes: pooling primes with different e-ranges can manufacture a slope
    def fe_slope(rows, key):
        num = den = 0.0
        for q in {r["q"] for r in rows}:
            g = [r for r in rows if r["q"] == q]
            if len({r["e"] for r in g}) < 2: continue
            x = np.log([r["e"] for r in g]); y = np.log([key(r) for r in g]); x -= x.mean(); y -= y.mean()
            num += float(x @ y); den += float(x @ x)
        return num / den
    fe_rms = fe_slope(big, lambda r: r["rms"]); fe_white = fe_slope(big, lambda r: r["white_pred"]); fe_ratio = fe_slope(big, lambda r: r["rms"] / r["white_pred"])
    pps = []
    for q in sorted({r["q"] for r in big}):
        g = [r for r in big if r["q"] == q]
        if len(g) >= 10 and len({r["e"] for r in g}) >= 3:
            pps.append(float(np.polyfit(np.log([r["e"] for r in g]), np.log([r["rms"] for r in g]), 1)[0]))
    log("   WITHIN-prime slopes (prime fixed effects): log rms vs log e %.3f; white-model prediction %.3f; log(actual/white) vs log e %.3f"
        % (fe_rms, fe_white, fe_ratio))
    log("   per-prime OLS slopes (%d primes with >= 10 cycles and >= 3 distinct e): median %.3f, IQR [%.3f, %.3f], range [%.3f, %.3f]"
        % (len(pps), np.median(pps), np.percentile(pps, 25), np.percentile(pps, 75), min(pps), max(pps)))
    if fe_rms < 0.45 and fe_ratio < -0.05:
        log("   -> the pooled slope (%.3f) is NOT a clean within-prime sqrt(e) law: inside one map the deviation grows more slowly (%.3f) than the"
            % (coef[1], fe_rms))
        log("      flat-kick model (%.3f within prime); the shortfall grows with e (actual/white falls like e^%.3f: kick spectrum increasingly depleted near k*)."
            % (fe_white, fe_ratio))
    else:
        log("   -> within-prime slope %.3f, consistent with the pooled value %.3f" % (fe_rms, coef[1]))
    out["scaling_within"] = dict(fe_rms=fe_rms, fe_white=fe_white, fe_ratio=fe_ratio, per_prime_slopes=pps)
    band = "below" if np.median(ratio) < 0.289 else ("inside" if np.median(ratio) <= 0.386 else "above")
    log("   -> slope %.3f vs 1/2; prefactor median %.3f is %s the white-kick band [0.289, 0.386]; actual/white median %.3f (%s 1:"
        % (coef[1], np.median(ratio), band, np.median(rw), "<" if np.median(rw) < 1 else ">="))
    log("      %s)" % ("the kicks along a cycle are NOT white: their spectrum is depleted next to the resonant mode k*" if np.median(rw) < 0.9
                       else "consistent with a flat kick spectrum"))
    out["scaling"] = dict(n=len(big), intercept=coef[0], slope=coef[1], resid_sd=float(resid.std()), ratio_median=float(np.median(ratio)),
                          ratio_q25=float(np.percentile(ratio, 25)), ratio_q75=float(np.percentile(ratio, 75)), corr_rms_r_vs_dist=cc,
                          mode_identity_max_err=ide, kick_rms_over_kappa_median=float(np.median(kq)), rms_over_white_median=float(np.median(rw)),
                          rms_over_white_q25=float(np.percentile(rw, 25)), rms_over_white_q75=float(np.percentile(rw, 75)))

    fig, ax = plt.subplots(1, 4, figsize=(22, 5.2))
    es = np.array([r["e"] for r in big]); rm = np.array([r["rms"] for r in big])
    ax[0].scatter(es, rm, s=6, alpha=.4, c=np.log([r["q"] for r in big]), cmap="viridis")
    ee = np.array(sorted(set(es)))
    ax[0].fill_between(ee, 0.289 * 0.408 * np.sqrt(ee), 0.386 * 0.408 * np.sqrt(ee), color="0.7", alpha=.5, label="white-kick band [0.289, 0.386] kappa sqrt e")
    ax[0].plot(ee, np.exp(coef[0]) * ee ** coef[1], "r-", lw=1, label="pooled fit slope %.3f (within-prime %.3f)" % (coef[1], fe_rms))
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("period e"); ax[0].set_ylabel("rms deviation from best regular star {e/w}"); ax[0].legend(fontsize=8)
    ax[0].set_title("Z[i]: residual vs period (colour = log q), n = %d" % len(big), fontsize=9)
    kse = np.array([r["kse_over_r"] for r in big])
    ax[1].scatter(kse, rr, s=6, alpha=.4); lo, hi = min(kse.min(), rr.min()), max(kse.max(), rr.max())
    ax[1].plot([lo, hi], [0.289 * lo, 0.289 * hi], "k--", lw=.8, label="0.289 x"); ax[1].plot([lo, hi], [np.median(ratio) * lo, np.median(ratio) * hi], "r:", lw=.8, label="median %.3f x" % np.median(ratio))
    ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("kappa sqrt(e) / radius"); ax[1].set_ylabel("rms / radius"); ax[1].legend(fontsize=8)
    ax[1].set_title("relative deviation vs kick-driven scale", fontsize=9)
    ax[2].scatter(dd, rr, s=6, alpha=.4); ax[2].set_xscale("log"); ax[2].set_yscale("log")
    ax[2].set_xlabel("||e theta'|| (distance of e theta' to nearest integer)"); ax[2].set_ylabel("rms / radius"); ax[2].set_title("corr(log, log) = %.2f" % cc, fontsize=9)
    ax[3].hist(np.log10(rw), bins=60, color="C2"); ax[3].axvline(0, color="k", lw=.8)
    ax[3].set_xlabel("log10(actual rms / white-kick rms from the cycle's own kicks)"); ax[3].set_ylabel("# cycles")
    ax[3].set_title("kick spectrum along cycles: median ratio %.3f" % np.median(rw), fontsize=9)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "lattice_fit_scaling.png"), dpi=130); plt.close(fig)

    # ---------------- gallery (curated: one square, the D4-orbit octagon, the q = 241 dodecagon, then distinct (e, h) types) ----------------
    picks = []
    sq = next((q, t) for q in FOCUS for t in focus_cycles[q] if t[0]["eq"] == 1 and t[0]["e"] == 4)
    picks.append(sq)
    if extra_examples:
        q8, r8, V8, f8 = extra_examples[0]; picks.append((q8, (r8, V8, f8)))
    cand = {q: [t for t in sorted(focus_cycles[q], key=lambda t: (t[0]["e"], t[0]["minN"])) if 5 <= t[0]["e"] <= 60] for q in FOCUS}
    taken = set(); rnd = 0
    while len(picks) < 24 and any(cand.values()) and rnd < 50:
        rnd += 1
        for q in FOCUS:
            while cand[q]:
                t = cand[q].pop(0); key = (t[0]["e"], t[0]["h"], t[0]["w_fit"])
                if key in taken: continue
                taken.add(key); picks.append((q, t)); break
            if len(picks) >= 24: break
    nc = 6; nr = math.ceil(len(picks) / nc)
    fig, axes = plt.subplots(nr, nc, figsize=(3.3 * nc, 3.5 * nr)); axes = np.array(axes).ravel()
    for ax, (q, (rec, V, ff)) in zip(axes, picks):
        zs = np.array([to_complex(z) for z in V]); closed = np.append(zs, zs[0]); fit = np.append(ff["fit"], ff["fit"][0])
        ax.plot(fit.real, fit.imag, "-", color="0.65", lw=1.4, label="best regular {%d/%d}" % (rec["e"], abs(rec["w_fit"])))
        ax.plot(closed.real, closed.imag, "-", color="C0", lw=1); ax.plot(zs.real, zs.imag, "o", color="C3", ms=3)
        ax.plot([0], [0], "k+", ms=6); ax.set_aspect("equal"); ax.tick_params(labelsize=6)
        ax.set_title("q=%d  e=%d  e_q=%d  h=%s  w=%d\n%s, stab=%s, rms/r=%.3f" % (q, rec["e"], rec["eq"], rec["h"], rec["w_geo"], rec["shape"],
                     "{" + ",".join(rec["stab_poly"]) + "}", rec["rms_over_r"]), fontsize=7)
        ax.legend(fontsize=6, loc="upper right")
    for ax in axes[len(picks):]: ax.axis("off")
    fig.suptitle("Z[i] resonance cycles as closed polygons (blue; vertices = expansion inputs in orbit order) vs best-fit regular star {e/|w|} (grey); + = origin",
                 fontsize=10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "lattice_polygons_gallery.png"), dpi=130); plt.close(fig)

    # compounds figure: the square (e_q = 1) and cycles with h = 1 (4 polygons), -1 (2), +-i (1)
    cp = [sq]; used_q = set()
    for h in ("1", "1", "-1", "-1", "i", "-i", "-i"):
        best = None
        for q in FOCUS:
            for t in focus_cycles[q]:
                if t[0]["h"] == h and t[0]["eq"] > 1 and t[0]["e"] <= 30 and (q, t[0]["e"]) not in used_q:
                    if best is None or (t[0]["e"], t[0]["minN"]) < (best[1][0]["e"], best[1][0]["minN"]): best = (q, t)
        if best: cp.append(best); used_q.add((best[0], best[1][0]["e"]))
    fig, axes = plt.subplots(2, 4, figsize=(16, 8.4)); axes = axes.ravel()
    cols = ["C0", "C1", "C2", "C4"]
    for ax, (q, (rec, V, ff)) in zip(axes, cp):
        seen = set(); k = 0; allpts = set()
        for u in UNITS:
            W = [mul(u, z) for z in V]; key = frozenset(W); allpts |= key
            if key in seen: continue
            seen.add(key); zs = np.array([to_complex(z) for z in W]); closed = np.append(zs, zs[0])
            ax.plot(closed.real, closed.imag, "-", color=cols[k % 4], lw=1, alpha=.9); ax.plot(zs.real, zs.imag, "o", color=cols[k % 4], ms=3); k += 1
        c4o = len({min(mul(u, z) for u in UNITS) for z in allpts})
        ax.plot([0], [0], "k+", ms=7); ax.set_aspect("equal"); ax.tick_params(labelsize=6)
        ax.set_title("q=%d e=%d e_q=%d h=%s: %d polygon(s), %d vertices in %d C4-orbits\nC4-vertex-transitive: %s" % (q, rec["e"], rec["eq"], rec["h"], k, len(allpts), c4o, c4o == 1), fontsize=8)
    for ax in axes[len(cp):]: ax.axis("off")
    fig.suptitle("unit-orbit compounds {uC}: 4/ord(h) congruent <h>-invariant polygons, permuted transitively by C4; vertex-transitive under C4 iff e_q = 1 (the square)", fontsize=10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "lattice_compounds.png"), dpi=130); plt.close(fig)

    with open(JS, "w", encoding="utf-8") as f: json.dump(out, f, indent=1, default=float)
    log("\nwrote %s, %s, lattice_polygons_gallery.png, lattice_compounds.png, lattice_fit_scaling.png  (%.1f s)" % (LOG, JS, time.time() - T0))

if __name__ == "__main__":
    main()
