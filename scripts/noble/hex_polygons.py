"""Cycle polygons of the Z[w] (hex-lattice) resonance maps as candidate 'noble faces'  (ITEM 2 d of the noble study).

Same programme as lattice_polygons.py on the Eisenstein integers Z[w], w = e^{2 pi i/3} (scripts/eisenstein_rules):
for a split prime p (N(p) = q = 1 mod 3) the modulus-(p) rule with mu = pbar is the digitised rotation
g(z) = round_hex(rho z), rho = pbar/p (nearest point of the hex lattice; ties ARE possible on the hex lattice --
counted and reported, they break unit-equivariance at those residues).  Point group D6 = six units x conjugation.
(a) e_q = 1 cycles are <h> z: regular hexagon (ord h = 6), triangle (3), digon (2) or point (1) -- equivariance.
(b) per cycle: e, e_q, h, winding number w (= round(e theta')), D6 stabiliser of the vertex set / polygon,
    vertex- and edge-transitivity, DFT best-fit regular star {e/w} and rms/radius, kappa sqrt(e)/radius.
(c) compounds {uC}: 6/ord(h) congruent polygons, C6-vertex-transitive iff e_q = 1.
(e) e = 4 cycles (h in {1, -1} only on the hex lattice): parallelogram (h = -1) or arbitrary (h = 1) -- bow-tie census.
Also: isogonal (vertex-transitive) 12-gons = D6-orbits of a generic point, expected only for rotation angles near 30 deg.

Primes: p7 = 3+w, p13 = 4+w, p19 = 5+2w, p31 = 6+w, p61 = 9+4w, p67 = 9+2w  (R = 60, maxlen 60000).
Outputs: hex_polygons.log, hex_polygons.json, hex_polygons_gallery.png, hex_compounds.png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/hex_polygons.py
"""
from __future__ import annotations
import os, sys, json, math, cmath, time
from collections import Counter, defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "..", "eisenstein_rules"))
from explore import mul, add, norm, fmt, to_complex, UNITS, UNIT_NAME, ONE, W, W2  # noqa: E402
from modulus_scan import conj, small_rep, sub  # noqa: E402
from modulus_scan2 import Prime, Modulus, make_rule  # noqa: E402
from cycles import sweep_cycles  # noqa: E402
import polygeom as pg  # noqa: E402

LOG = os.path.join(HERE, "hex_polygons.log"); JS = os.path.join(HERE, "hex_polygons.json")
R, MAXLEN = 60, 60000
PRIMES = [("p7", (3, 1)), ("p13", (4, 1)), ("p19", (5, 2)), ("p31", (6, 1)), ("p61", (9, 4)), ("p67", (9, 2))]
NEG = lambda z: (-z[0], -z[1])
ORD = {ONE: 1, NEG(ONE): 2, W: 3, W2: 3, NEG(W): 6, NEG(W2): 6}
# h = exp(2 pi i m / ord h):  w = e^{2pi i/3} (m=1, ord 3), w2 (m=2), -w = e^{2 pi i 5/6} (m=5), -w2 = e^{2 pi i/6} (m=1), -1 (m=1, ord 2)
HM = {"1": 0, "-1": 1, "w": 1, "w2": 2, "-w": 5, "-w2": 1}
D6 = [(UNIT_NAME[u], (lambda u: (lambda z: mul(u, z)))(u)) for u in UNITS] + \
     [(UNIT_NAME[u] + "*", (lambda u: (lambda z: mul(u, conj(z))))(u)) for u in UNITS]
HSUB = {"1": {"1"}, "-1": {"1", "-1"}, "w": {"1", "w", "w2"}, "w2": {"1", "w", "w2"}, "-w": set(UNIT_NAME.values()), "-w2": set(UNIT_NAME.values())}

_logf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

def unit_mult(z, w):
    for h in UNITS:
        if mul(h, z) == w: return h
    return None

def quotient_data(cyc_pts, step, coprime):
    z0 = cyc_pts[0]; z = z0; eq = 0
    for _ in range(1, len(cyc_pts) + 1):
        if coprime(z): eq += 1
        z = step(z); h = unit_mult(z0, z)
        if h is not None: return eq, h
    return None, None

def kappa_rms(p):
    Nm = norm(p); reps = {small_rep((a, b), p, Nm) for a in range(Nm) for b in range(Nm)}
    return (sum(norm(c) / Nm for c in reps) / len(reps)) ** 0.5

def tie_residues(p):
    """Residues z mod p (as kick keys) where the nearest point of pZ[w] to -pbar z is not unique."""
    Nm = norm(p); m = p; ties = 0; tot = 0; seen = set()
    for a in range(Nm):
        for b in range(Nm):
            z = (a, b); key = z
            if key in seen: continue
            seen.add(key); tot += 1
            num = mul(z, conj(m)); x0, y0 = num[0] // Nm, num[1] // Nm
            cands = []
            for dx in (0, 1):
                for dy in (0, 1):
                    r = sub(z, mul((x0 + dx, y0 + dy), m)); cands.append(norm(r))
            # also check the two extra neighbours of the hex cell (dx,dy) in {(-1,0),(0,-1),(2,..)}: the 4 corners suffice (equilateral triangles)
            mn = min(cands); ties += (cands.count(mn) > 1)
    return ties, tot

def round_hex(v):
    """nearest point of Z[w] to the complex number v, in (a, b) coordinates; (point, tie?)"""
    b = v.imag / (math.sqrt(3) / 2); a = v.real + b / 2
    best = None; tie = False
    for da in (math.floor(a), math.ceil(a)):
        for db in (math.floor(b), math.ceil(b)):
            z = (int(da), int(db)); d = abs(to_complex(z) - v)
            if best is None or d < best[0] - 1e-9: best = (d, z); tie = False
            elif abs(d - best[0]) <= 1e-9 and z != best[1]: tie = True
    return best[1], tie

def analyse_cycle(c, step, M, theta, kappa, keep_pts=200, rho=None):
    cyc = c["cyc"]; V = [z for z in cyc if M.coprime(z)]; e = len(V); assert e == c["e"]
    eq, h = quotient_data(cyc, step, M.coprime); hn = UNIT_NAME[h]; oh = ORD[h]
    assert e == eq * oh, (e, eq, hn)
    zs = np.array([to_complex(z) for z in V]); ff = pg.fourier_fit(zs); cen = ff["center"]
    kick_rms, white, id_err = kick_diagnostic(zs, rho, ff["k"]) if (rho is not None and e >= 2) else (None, None, None)
    wg = pg.winding(zs, cen) if e >= 2 else 0.0
    tp = theta - 1.0 if theta > 0.5 else theta
    w_pred = int(round(e * tp))
    st = pg.stabiliser(V, D6); shp = pg.shape(V); pr, im = pg.crossings(V)
    regular = ff["rms"] <= 1e-9 * max(ff["radius"], 1.0)
    sel_ok = (e == 1) or ((ff["w"] - HM[hn]) % oh == 0)
    rec = dict(e=e, eq=eq, h=hn, ordh=oh, len=c["len"], minN=c["minN"], basin=c["basin"], w_fit=ff["w"],
               w_geo=(None if wg is None else int(round(wg))), w_pred=w_pred, radius=ff["radius"], rms=ff["rms"], rms_over_r=ff["rms_over_r"],
               kse_over_r=(kappa * math.sqrt(e) / ff["radius"] if ff["radius"] > 0 else None), center_zero=(abs(cen) < 1e-9),
               stab_vset=st["vset"], stab_poly=st["poly"], vset_orbits=st["vset_orbits"], poly_orbits=st["poly_orbits"], edge_orbits=st["edge_orbits"],
               isogonal_poly=(st["poly_orbits"] == 1), isotoxal_poly=(st["edge_orbits"] == 1), shape=shp, crossings=pr, contacts=im,
               regular=regular, selection_rule_ok=sel_ok, c6_stab=sorted(n for n in st["vset"] if not n.endswith("*")),
               isogonal_vset=(st["vset_orbits"] == 1), kick_rms=kick_rms, white_pred=white, mode_identity_err=id_err)
    if e <= keep_pts: rec["pts"] = [list(z) for z in V]
    return rec, V, ff

def kick_diagnostic(zs, rho, kstar):
    """Exact mode identity Z_k = E_k/(omega^k - rho), eps_j = z_{j+1} - rho z_j; (kick rms, flat-spectrum residual prediction, identity error)."""
    e = len(zs); eps = np.roll(zs, -1) - rho * zs
    Z = np.fft.fft(zs) / e; E = np.fft.fft(eps) / e; om = np.exp(2j * math.pi * np.arange(e) / e)
    err = float(np.max(np.abs(Z * (om - rho) - E))); kr = float(np.sqrt(np.mean(np.abs(eps) ** 2)))
    mask = np.ones(e, bool); mask[0] = False; mask[kstar] = False
    white = math.sqrt(kr ** 2 / e * float(np.sum(1.0 / np.abs(om[mask] - rho) ** 2))) if mask.any() else 0.0
    return kr, white, err

def sym_class(r):
    S = set(r["stab_poly"]); H = HSUB[r["h"]]
    if r["e"] == 1: return "point"
    if r["regular"] and r["e"] >= 2: return "regular"
    if S == H: return "h-symmetric only" if r["h"] != "1" else "asymmetric"
    if S > H: return "extra symmetry"
    return "UNEXPECTED"

def main():
    T0 = time.time(); out = dict(R=R, maxlen=MAXLEN, primes={})
    log("Z[w] (hex) resonance cycle polygons -- R = %d, maxlen = %d; point group D6 (6 units x conjugation)" % (R, MAXLEN))
    allc = []; store = {}
    for name, rep in PRIMES:
        p = Prime(name, rep); M = Modulus(name, [p]); mu = conj(rep); assert norm(mu) == p.N and M.coprime(mu)
        step = make_rule(M, mu); rho = to_complex(mu) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        tp = theta - 1 if theta > .5 else theta; kappa = kappa_rms(rep)
        ties, nres = tie_residues(rep)
        viol = 0; nchk = 0
        for a in range(-R, R + 1, 2):
            for b in range(-R, R + 1, 2):
                z = (a, b)
                if z == (0, 0): continue
                for u in UNITS[1:]:
                    nchk += 1; viol += (step(mul(u, z)) != mul(u, step(z)))
        inv_ok = inv_n = 0; coll = 0
        img = {}
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                z = (a, b)
                if z == (0, 0): continue
                w, _ = round_hex(rho * to_complex(z)); inv_n += 1
                z2, _ = round_hex(rho.conjugate() * to_complex(w)); inv_ok += (z2 == z)
                if w in img: coll += 1
                img[w] = z
        cyc, dv = sweep_cycles(M, mu, R=R, maxlen=MAXLEN)
        vsets = {}
        for c in cyc:
            Vc = [z for z in c["cyc"] if M.coprime(z)]; vsets[frozenset(Vc)] = Vc
        conj_closed = sum(1 for Vc in vsets.values() if frozenset(conj(z) for z in Vc) in vsets)
        rows = []
        for c in cyc:
            rec, V, ff = analyse_cycle(c, step, M, theta, kappa, rho=rho); rec["q"] = p.N; rows.append(rec); store.setdefault(p.N, []).append((rec, V, ff))
        allc.extend(rows)
        out["primes"][p.N] = dict(name=name, rep=list(rep), theta=theta, theta_prime=tp, angle_deg=360 * tp, kappa=kappa, ties=[ties, nres],
                                  equivariance_violations=[viol, nchk], inverse_check=[inv_ok, inv_n], collisions=coll, ncyc=len(cyc), div=dv,
                                  conj_closed=[conj_closed, len(vsets)], cycles=[{k: v for k, v in r.items() if k != "pts"} for r in rows])
        log("\n-- %s = %s, N = %d, angle %+.1f deg/step (theta' = %+.4f), kappa = %.3f; tie residues %d/%d, equivariance violations %d/%d;"
            % (name, fmt(rep), p.N, 360 * tp, tp, kappa, ties, nres, viol, nchk))
        log("   pure digitised rotation: round(rhobar round(rho z)) = z for %d/%d window points, %d image collisions (0 = injective on the window);"
            % (inv_ok, inv_n, coll))
        log("   %d cycles, div %.1f%%, conj-closed vertex sets %d/%d" % (len(cyc), 100 * dv, conj_closed, len(vsets)))
        groups = defaultdict(list)
        for r in rows: groups[(r["e"], r["eq"], r["h"], r["w_fit"], r["shape"])].append(r)
        log("   %5s %4s %4s %5s %8s %-16s %4s %8s %9s %9s %7s %7s" % ("e", "eq", "h", "w", "{e/|w|}", "shape", "n", "r(med)", "rms/r med", "ks_e/r md", "n_refl", "n_isog"))
        for key in sorted(groups)[:40]:
            g = groups[key]
            log("   %5d %4d %4s %5d %8s %-16s %4d %8.1f %9.3f %9.3f %7d %7d" % (key[0], key[1], key[2], key[3], "{%d/%d}" % (key[0], abs(key[3])), key[4], len(g),
                np.median([r["radius"] for r in g]), np.median([r["rms_over_r"] for r in g]) if key[0] > 1 else 0, np.median([r["kse_over_r"] for r in g]) if key[0] > 1 else 0,
                sum(1 for r in g if any(n.endswith("*") for n in r["stab_poly"])), sum(r["isogonal_poly"] for r in g)))
        if len(groups) > 40: log("   ... (%d more groups)" % (len(groups) - 40))
        cnt = Counter((r["ordh"], sym_class(r)) for r in rows)
        log("   symmetry classes by ord(h): " + "; ".join("ord %d: %s = %d" % (k[0], k[1], v) for k, v in sorted(cnt.items())))
        log("   checks: w_geo == w_fit == round(e theta'): %s; selection rule w = m (mod ord h): %d/%d; C6-stab == <h>: %d/%d; centre = 0 for h != 1: %d/%d"
            % (all(r["w_geo"] == r["w_fit"] == r["w_pred"] for r in rows), sum(r["selection_rule_ok"] for r in rows), len(rows),
               sum(set(r["c6_stab"]) == HSUB[r["h"]] for r in rows), len(rows), sum(r["center_zero"] for r in rows if r["h"] != "1"), sum(1 for r in rows if r["h"] != "1")))

    n = len(allc)
    log("\n== totals over %d primes (%d cycles) ==" % (len(PRIMES), n))
    cnt = Counter((r["ordh"], sym_class(r)) for r in allc)
    for oh in (1, 2, 3, 6): log("   ord(h) = %d: %s" % (oh, {k[1]: v for k, v in cnt.items() if k[0] == oh}))
    eq1 = [r for r in allc if r["eq"] == 1]
    log("   (a) e_q = 1 cycles: %d; by (h, e, shape, regular): %s" % (len(eq1), sorted(Counter((r["h"], r["e"], r["shape"], r["regular"]) for r in eq1).items())))
    log("       -> regular hexagons (ord 6), triangles (ord 3), digons, points only, as equivariance forces; no e_q = 1 class can be anything else.")
    isog = [r for r in allc if r["isogonal_poly"]]
    log("   isogonal polygons: %d (e: %s); isogonal AND isotoxal: %d (e: %s)" % (len(isog), sorted(Counter(r["e"] for r in isog).items()),
        sum(r["isotoxal_poly"] for r in isog), sorted(Counter(r["e"] for r in isog if r["isotoxal_poly"]).items())))
    for r in [r for r in isog if r["e"] > 6][:4]:
        log("     isogonal irregular example q=%d e=%d h=%s shape=%s stab=%s pts=%s" % (r["q"], r["e"], r["h"], r["shape"], ",".join(r["stab_poly"]), r.get("pts")))
    isv = [r for r in allc if r["isogonal_vset"]]
    log("   vertex SET a single orbit of its D6-stabiliser ('noble' in the 2D sense asked for): %d (by (e, h): %s)"
        % (len(isv), sorted(Counter((r["e"], r["h"]) for r in isv).items())))
    shp = Counter((r["e"] if r["e"] <= 6 else ">6", r["shape"]) for r in allc)
    log("   shapes: %s" % sorted(shp.items(), key=lambda kv: (str(kv[0][0]), kv[0][1])))
    e4 = [r for r in allc if r["e"] == 4]
    log("   (e) e = 4 cycles: %d; (h, shape): %s; bow-ties: %d" % (len(e4), sorted(Counter((r["h"], r["shape"]) for r in e4).items()), sum(r["shape"] == "crossed" for r in e4)))
    crossed = [r for r in allc if r["shape"] == "crossed"]
    log("   crossed (self-intersecting) polygons: %d of %d; star types: %s" % (len(crossed), n, sorted(Counter("{%d/%d}" % (r["e"], abs(r["w_fit"])) for r in crossed).items(), key=lambda kv: -kv[1])[:12]))
    # compounds
    comp = []
    for q, lst in store.items():
        for rec, V, ff in lst:
            images = {min((tuple(mul(u, z) for z in V)[k:] + tuple(mul(u, z) for z in V)[:k]) for k in range(len(V))) for u in UNITS}
            allpts = {mul(u, z) for u in UNITS for z in V}; c6o = len({min(mul(u, z) for u in UNITS) for z in allpts})
            comp.append(dict(q=q, e=rec["e"], eq=rec["eq"], h=rec["h"], npoly=len(images), c6_orbits=c6o))
    log("   (c) compounds: #polygons = 6/ord(h) in %d/%d; C6-orbits of the compound vertex set = e_q in %d/%d (C6-vertex-transitive iff e_q = 1)"
        % (sum(c["npoly"] == 6 // ORD[{v: k for k, v in UNIT_NAME.items()}[c["h"]]] for c in comp), len(comp), sum(c["c6_orbits"] == c["eq"] for c in comp), len(comp)))
    big = [r for r in allc if r["e"] >= 7]
    if len(big) > 5:
        x = np.log([r["e"] for r in big]); y = np.log([r["rms"] for r in big]); A = np.vstack([np.ones_like(x), x]).T
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        ratio = np.array([r["rms"] for r in big]) / np.array([out["primes"][r["q"]]["kappa"] * math.sqrt(r["e"]) for r in big])
        log("   fit residual scaling (e >= 7, n = %d): log rms = %.3f + %.3f log e (prediction 1/2); rms/(kappa sqrt e) median %.3f IQR [%.3f, %.3f]"
            % (len(big), coef[0], coef[1], np.median(ratio), np.percentile(ratio, 25), np.percentile(ratio, 75)))
        kr = np.array([r["kick_rms"] for r in big]) / np.array([out["primes"][r["q"]]["kappa"] for r in big])
        rw = np.array([r["rms"] / r["white_pred"] for r in big]); ide = max(r["mode_identity_err"] for r in big)
        log("   mode identity max error %.1e; kick rms on cycles / kappa median %.3f; actual rms / flat-kick-spectrum prediction median %.3f IQR [%.3f, %.3f]"
            % (ide, np.median(kr), np.median(rw), np.percentile(rw, 25), np.percentile(rw, 75)))
        per = {q: [r for r in big if r["q"] == q] for q in sorted({r["q"] for r in big})}
        log("   per prime (q, n, slope of log rms vs log e): %s" % [(q, len(v), round(float(np.polyfit(np.log([r["e"] for r in v]), np.log([r["rms"] for r in v]), 1)[0]), 3))
                                                              for q, v in per.items() if len({r["e"] for r in v}) > 2])
        def fe_slope(rows, key):
            num = den = 0.0
            for q in {r["q"] for r in rows}:
                g = [r for r in rows if r["q"] == q]
                if len({r["e"] for r in g}) < 2: continue
                x = np.log([r["e"] for r in g]); y = np.log([key(r) for r in g]); x -= x.mean(); y -= y.mean()
                num += float(x @ y); den += float(x @ x)
            return num / den
        fe = (fe_slope(big, lambda r: r["rms"]), fe_slope(big, lambda r: r["white_pred"]), fe_slope(big, lambda r: r["rms"] / r["white_pred"]))
        log("   WITHIN-prime slopes (prime fixed effects): log rms vs log e %.3f; flat-kick prediction %.3f; log(actual/white) vs log e %.3f" % fe)
        out["scaling"] = dict(n=len(big), intercept=coef[0], slope=coef[1], ratio_median=float(np.median(ratio)), kick_rms_over_kappa_median=float(np.median(kr)),
                              rms_over_white_median=float(np.median(rw)), fe_rms=fe[0], fe_white=fe[1], fe_ratio=fe[2])
    out["census"] = dict(n=n, by_ord_symclass={"%d|%s" % k: v for k, v in cnt.items()}, shapes={"%s|%s" % k: v for k, v in shp.items()},
                         n_isogonal=len(isog), n_crossed=len(crossed), e4=sorted(Counter((r["h"], r["shape"]) for r in e4).items()))

    # gallery (curated): one hexagon, the D6-orbit 12-gon, then distinct (e, h, w) types with 5 <= e <= 60, round robin over primes
    picks = []
    hexa = next(((q, t) for q, lst in store.items() for t in lst if t[0]["eq"] == 1 and t[0]["e"] == 6), None)
    if hexa: picks.append(hexa)
    dod = next(((q, t) for q, lst in store.items() for t in lst if t[0]["isogonal_poly"] and t[0]["e"] == 12), None)
    if dod: picks.append(dod)
    skip = {id(x[1]) for x in (hexa, dod) if x}
    cand = {q: [t for t in sorted(lst, key=lambda t: (t[0]["e"], t[0]["minN"])) if 5 <= t[0]["e"] <= 60 and id(t) not in skip] for q, lst in store.items()}
    taken = {(t[0]["e"], t[0]["h"], t[0]["w_fit"]) for _, t in picks}; rnd = 0
    while len(picks) < 24 and any(cand.values()) and rnd < 60:
        rnd += 1
        for q in cand:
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
        ax.plot(closed.real, closed.imag, "-", color="C2", lw=1); ax.plot(zs.real, zs.imag, "o", color="C3", ms=3); ax.plot([0], [0], "k+", ms=6)
        ax.set_aspect("equal"); ax.tick_params(labelsize=6); ax.legend(fontsize=6, loc="upper right")
        ax.set_title("N(p)=%d  e=%d  e_q=%d  h=%s  w=%d\n%s, stab=%s, rms/r=%.3f" % (q, rec["e"], rec["eq"], rec["h"], rec["w_geo"], rec["shape"],
                     "{" + ",".join(rec["stab_poly"]) + "}", rec["rms_over_r"]), fontsize=6.5)
    for ax in axes[len(picks):]: ax.axis("off")
    fig.suptitle("Z[w] (hex lattice) resonance cycles as closed polygons (green) vs best-fit regular star (grey); + = origin", fontsize=10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "hex_polygons_gallery.png"), dpi=130); plt.close(fig)
    # compounds figure: a hexagon (e_q = 1), then h = 1 (6 polygons), -1 (3), w / w2 (2), -w / -w2 (1)
    cp = [hexa] if hexa else []; used = set()
    for hs in (("1",), ("1",), ("-1",), ("-1",), ("w", "w2"), ("-w", "-w2"), ("w", "w2")):
        best = None
        for q, lst in store.items():
            for t in lst:
                if t[0]["h"] in hs and t[0]["eq"] > 1 and t[0]["e"] <= 30 and (q, t[0]["e"]) not in used:
                    if best is None or (t[0]["e"], t[0]["minN"]) < (best[1][0]["e"], best[1][0]["minN"]): best = (q, t)
        if best: cp.append(best); used.add((best[0], best[1][0]["e"]))
    cp = cp[:8]
    fig, axes = plt.subplots(2, 4, figsize=(16, 8.4)); axes = axes.ravel(); cols = ["C0", "C1", "C2", "C4", "C5", "C6"]
    for ax, (q, (rec, V, ff)) in zip(axes, cp):
        seen = set(); k = 0; allpts = set()
        for u in UNITS:
            Wp = [mul(u, z) for z in V]; key = frozenset(Wp); allpts |= key
            if key in seen: continue
            seen.add(key); zs = np.array([to_complex(z) for z in Wp]); closed = np.append(zs, zs[0])
            ax.plot(closed.real, closed.imag, "-", color=cols[k % 6], lw=1); ax.plot(zs.real, zs.imag, "o", color=cols[k % 6], ms=3); k += 1
        c6o = len({min(mul(u, z) for u in UNITS) for z in allpts}); ax.plot([0], [0], "k+", ms=7); ax.set_aspect("equal"); ax.tick_params(labelsize=6)
        ax.set_title("N(p)=%d e=%d e_q=%d h=%s: %d polygon(s), %d vertices in %d C6-orbits\nC6-vertex-transitive: %s" % (q, rec["e"], rec["eq"], rec["h"], k, len(allpts), c6o, c6o == 1), fontsize=8)
    for ax in axes[len(cp):]: ax.axis("off")
    fig.suptitle("hex-lattice unit-orbit compounds {uC}: 6/ord(h) congruent <h>-invariant polygons, permuted transitively by C6; vertex-transitive under C6 iff e_q = 1", fontsize=10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "hex_compounds.png"), dpi=130); plt.close(fig)
    with open(JS, "w", encoding="utf-8") as f: json.dump(out, f, indent=1, default=float)
    log("\nwrote %s, %s, hex_polygons_gallery.png, hex_compounds.png (%.1f s)" % (LOG, JS, time.time() - T0))

if __name__ == "__main__":
    main()
