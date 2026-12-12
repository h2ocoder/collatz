"""Independent verifier for the 'lattice-polygons-2d' claim (equivariance theorem for e_q = 1 cycles).

Claim checked: for a unit-equivariant lattice map f, a cycle whose vertex set lies in one unit orbit (e_q = 1)
is <h> z traversed z, hz, h^2 z, ... -- a regular ord(h)-gon (Z[i]: square/digon/point; Z[w]: hexagon/triangle/
digon/point); never a crossed quadrilateral nor a star {n/m}, m >= 2.  Evidence numbers re-derived here WITHOUT
the build agent's code paths (no gauss.make_rule / sweep_cycles / polygeom): own exact-integer rounding, own sweep,
own exact regularity test (d_{j+1} = zeta d_j, d_j = e z_j - sum z, zeta a root of unity of the field).

  (1) resonance.jsonl tally: #primes, #classes, eq = 1 classes by h, e = ord(h) and ncyc = 4/ord(h) checks.
  (2) Z[i], 74 split primes 5 <= q <= 900, p = A + Bi (A > B > 0), mu = pbar, R = 60, maxlen 60000:
      S(z) = z / p if p | z, else p * round(pbar z / p)  (exact; ties impossible since q odd).
      - S agrees with gauss.make_rule's step on the whole window (cross-check of the replication only);
      - exhaustive equivariance S(uz) = u S(z) on the window, all units;
      - all cycles reached from the window; e, e_q, h; exact regularity; shapes of e = 4 cycles (bow-tie test);
      - (e_q = 1) <=> regular, counts by h.
  (3) Z[w], the six primes of hex_polygons.py: same, with exact nearest-point rounding on the hex lattice
      (3x3 neighbourhood search, exact integer norms, ties detected and counted).
  (4) Associate check: replacing p by an associate multiplies the map by a unit (f' = u f), which changes the
      holonomies h -> u^k h on e_q = 1 cycles: triangles / digons DO occur for other associates.

Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_lattice-polygons-2d_0.py
Writes verify_lattice-polygons-2d_0.log / .json next to this file.
"""
from __future__ import annotations
import os, sys, json, time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "verify_lattice-polygons-2d_0.log"); JS = os.path.join(HERE, "verify_lattice-polygons-2d_0.json")
_lf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _lf.write(s + "\n"); _lf.flush()

R, MAXLEN, CAP = 60, 60000, 10 ** 15

# ------------------------------------------------------------------ ring arithmetic (pure integers)
class GaussRing:
    name = "Z[i]"
    units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    uname = {(1, 0): "1", (0, 1): "i", (-1, 0): "-1", (0, -1): "-i"}
    uord = {(1, 0): 1, (0, 1): 4, (-1, 0): 2, (0, -1): 4}
    @staticmethod
    def mul(x, y): return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])
    @staticmethod
    def conj(x): return (x[0], -x[1])
    @staticmethod
    def norm(x): return x[0] * x[0] + x[1] * x[1]
    @staticmethod
    def cx(x): return complex(x[0], x[1])

class EisRing:
    name = "Z[w]"
    # (a, b) = a + b w, w = e^{2 pi i/3}
    units = [(1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1)]       # 1, -w^2 (=1+w), w, -1, w^2, -w
    uname = {(1, 0): "1", (1, 1): "-w2", (0, 1): "w", (-1, 0): "-1", (-1, -1): "w2", (0, -1): "-w"}
    uord = {(1, 0): 1, (1, 1): 6, (0, 1): 3, (-1, 0): 2, (-1, -1): 3, (0, -1): 6}
    @staticmethod
    def mul(x, y):
        a, b = x; c, d = y
        return (a * c - b * d, a * d + b * c - b * d)
    @staticmethod
    def conj(x): return (x[0] - x[1], -x[1])
    @staticmethod
    def norm(x): return x[0] * x[0] - x[0] * x[1] + x[1] * x[1]
    @staticmethod
    def cx(x): return complex(x[0] - x[1] / 2, x[1] * 3 ** 0.5 / 2)

def floordiv_round(x, q):
    """nearest integer to x/q for odd q (no ties)."""
    return (2 * x + q) // (2 * q)

def make_S(Rg, p, assoc=(1, 0)):
    """S(z) = z/p if p | z, else p * nearest(rho z), rho = pbar/p (pbar of the given p).  Exact.  Returns (S, coprime, ties)."""
    q = Rg.norm(p); pb = Rg.conj(p); pb2 = Rg.mul(pb, pb); ties = [0]
    def divides(z):
        t = Rg.mul(z, pb); return t[0] % q == 0 and t[1] % q == 0
    def nearest(z):
        n = Rg.mul(z, pb2)                                 # rho z = n / q
        if Rg is GaussRing:
            return (floordiv_round(n[0], q), floordiv_round(n[1], q))
        a0, b0 = n[0] // q, n[1] // q; best = None; nbest = 0
        for da in (-1, 0, 1, 2):
            for db in (-1, 0, 1, 2):
                c = (a0 + da, b0 + db); d = (q * c[0] - n[0], q * c[1] - n[1]); N = Rg.norm(d)
                if best is None or N < best[0]: best = (N, c); nbest = 1
                elif N == best[0]: nbest += 1
        if nbest > 1: ties[0] += 1
        return best[1]
    def S(z):
        if divides(z):
            t = Rg.mul(z, pb); return (t[0] // q, t[1] // q)
        return Rg.mul(p, nearest(z))
    return S, (lambda z: not divides(z)), ties

def sweep(Rg, S, coprime):
    fate = {}; cycles = {}; ndiv = 0; tot = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen:
                    cyc = path[seen[z]:]; key = frozenset(cyc)
                    if key not in cycles: cycles[key] = cyc
                    res = key; break
                if Rg.norm(z) > CAP or len(path) > MAXLEN: res = "div"; break
                seen[z] = len(path); path.append(z); z = S(z)
            for pnt in path: fate[pnt] = res
    return list(cycles.values()), sum(1 for v in fate.values() if v == "div")

def cycle_data(Rg, cyc, coprime):
    """vertices (coprime points in orbit order), e, e_q, h (from vertices: first j >= 1 with V_j in U V_0)."""
    V = [z for z in cyc if coprime(z)]; e = len(V)
    if e == 0: return V, 0, None, None
    for j in range(1, e + 1):
        w = V[j % e]
        for u in Rg.units:
            if Rg.mul(u, V[0]) == w: return V, e, j, u
    return V, e, None, None

def exact_regular(Rg, V):
    """True iff V (in order) is a regular polygon traversed with a constant rotation step about its centroid:
    d_{j+1} = zeta d_j with d_j = e V_j - sum V, zeta a unit of the ring (the only roots of unity in the field)."""
    e = len(V)
    if e == 1: return True, "point"
    sx = sum(v[0] for v in V); sy = sum(v[1] for v in V)
    D = [(e * v[0] - sx, e * v[1] - sy) for v in V]
    if e == 2: return True, "digon(any 2 points)"
    for zeta in Rg.units:
        if all(Rg.mul(zeta, D[j]) == D[(j + 1) % e] for j in range(e)): return True, Rg.uname[zeta]
    return False, None

def orient(a, b, c): return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
def seg_cross(a, b, c, d):
    d1, d2, d3, d4 = orient(c, d, a), orient(c, d, b), orient(a, b, c), orient(a, b, d)
    return (d1 * d2 < 0) and (d3 * d4 < 0)
def quad_shape(Rg, V):
    """e = 4 polygon in planar coordinates (exact for Z[i]; Z[w] via the linear map (a,b) -> (2a - b, b) * sqrt3 scaling
    which preserves orientation signs: x = a - b/2, y = b sqrt3/2 -> use (2a - b, b) up to positive scaling of y)."""
    P = [(v[0], v[1]) if Rg is GaussRing else (2 * v[0] - v[1], v[1]) for v in V]
    if seg_cross(P[0], P[1], P[2], P[3]) or seg_cross(P[1], P[2], P[3], P[0]): return "crossed"
    return "not-crossed"

def run_ring(Rg, primes, gauss_step_factory=None):
    rows = []; per = {}
    for q, p in primes:
        S, coprime, ties = make_S(Rg, p)
        # replication cross-check against the repo's rule (only to confirm we model the same map)
        agree = None
        if gauss_step_factory is not None:
            st = gauss_step_factory(p); agree = 0; n = 0
            for a in range(-R, R + 1):
                for b in range(-R, R + 1):
                    z = (a, b); n += 1; agree += (st(z) == S(z))
            agree = (agree, n)
        # exhaustive equivariance on the window
        viol = 0; nchk = 0
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                z = (a, b)
                if z == (0, 0): continue
                Sz = S(z)
                for u in Rg.units[1:]:
                    nchk += 1; viol += (S(Rg.mul(u, z)) != Rg.mul(u, Sz))
        cycs, ndiv = sweep(Rg, S, coprime)
        cnt = Counter(); e4 = Counter(); bad = []
        for cyc in cycs:
            V, e, eq, h = cycle_data(Rg, cyc, coprime)
            reg, zeta = exact_regular(Rg, V)
            r = dict(q=q, e=e, eq=eq, h=Rg.uname[h], ordh=Rg.uord[h], regular=reg, zeta=zeta)
            rows.append(r)
            cnt[(eq == 1, reg)] += 1
            if eq == 1 and not (e == Rg.uord[h]): bad.append(("e!=ord(h)", r))
            if eq == 1 and e >= 3 and zeta != Rg.uname[h]: bad.append(("zeta!=h", r))
            if e == 4: e4[(Rg.uname[h], quad_shape(Rg, V))] += 1
        per[q] = dict(p=list(p), ncyc=len(cycs), ndiv=ndiv, equiv_viol=[viol, nchk], ties=ties[0], agree=agree,
                      eq1_regular=cnt[(True, True)], eq1_irregular=cnt[(True, False)], eqgt1_regular=cnt[(False, True)],
                      e4=dict(("%s|%s" % k, v) for k, v in e4.items()), bad=len(bad))
        if bad: log("   BAD q=%d: %s" % (q, bad[:3]))
    return rows, per

def main():
    T0 = time.time(); out = {}
    # ---------------- (1) resonance.jsonl
    JL = os.path.join(HERE, "..", "gaussian_rules", "resonance.jsonl")
    recs = [json.loads(l) for l in open(JL, encoding="utf-8")]
    ORDN = {"1": 1, "i": 4, "-1": 2, "-i": 4}
    ncls = sum(len(r["classes"]) for r in recs); eq1 = Counter(); b1 = b2 = b3 = 0
    for r in recs:
        for c in r["classes"]:
            if c["eq"] == 1:
                eq1[c["h"]] += 1; b1 += (c["e"] != ORDN[c["h"]]); b2 += (c["ncyc"] != 4 // ORDN[c["h"]])
            b3 += (c["ncyc"] != 4 // ORDN[c["h"]])
    Rset = sorted({r["R"] for r in recs})
    log("(1) resonance.jsonl: %d primes, R values %s, %d classes; eq=1 classes %d by h %s; e!=ord(h) among eq=1: %d; ncyc!=4/ord(h) among eq=1: %d, among all classes: %d"
        % (len(recs), Rset, ncls, sum(eq1.values()), dict(eq1), b1, b2, b3))
    out["jsonl"] = dict(primes=len(recs), classes=ncls, eq1=dict(eq1), viol_e=b1, viol_ncyc_eq1=b2, viol_ncyc_all=b3)

    # ---------------- (2) Z[i]
    def isprime(n): return n > 1 and all(n % d for d in range(2, int(n ** .5) + 1))
    gp = []
    for q in range(5, 901):
        if q % 4 == 1 and isprime(q):
            A, B = next((A, B) for A in range(1, 31) for B in range(1, A) if A * A + B * B == q); gp.append((q, (A, B)))
    sys.path.insert(0, os.path.join(HERE, "..", "gaussian_rules")); import gauss
    def gfac(p):
        P = gauss.Prime("p", p); M = gauss.Modulus("p", [P]); return gauss.make_rule(M, gauss.conj(p))
    rows, per = run_ring(GaussRing, gp, gfac)
    tot = len(rows); c = Counter((r["eq"] == 1, r["regular"]) for r in rows)
    eqh = Counter((r["h"], r["e"]) for r in rows if r["eq"] == 1)
    log("(2) Z[i]: %d primes; cycles %d; total equivariance violations %d / %d checks; ties %d; replication agreement %d / %d"
        % (len(gp), tot, sum(v["equiv_viol"][0] for v in per.values()), sum(v["equiv_viol"][1] for v in per.values()),
           sum(v["ties"] for v in per.values()), sum(v["agree"][0] for v in per.values()), sum(v["agree"][1] for v in per.values())))
    log("    (eq==1, exact-regular) counts: %s ; eq=1 by (h, e): %s" % (dict(c), dict(eqh)))
    log("    eq>1 regular (incl. e=2 'digons' trivially regular): %d; eq>1 cycles with e=2: %d" % (c[(False, True)], sum(1 for r in rows if r["eq"] > 1 and r["e"] == 2)))
    e4 = Counter()
    for v in per.values():
        for k, n in v["e4"].items(): e4[k] += n
    log("    e = 4 cycles by (h, shape): %s" % dict(e4))
    log("    holonomies over all cycles (h, e_q>1): %s" % dict(Counter(r["h"] for r in rows if r["eq"] > 1)))
    log("    divergent starts (maxlen/cap hit): %d" % sum(v["ndiv"] for v in per.values()))
    out["gauss"] = dict(n_primes=len(gp), n_cycles=tot, counts={"%s|%s" % k: v for k, v in c.items()}, eq1_by_h_e={"%s|%d" % k: v for k, v in eqh.items()},
                        e4={k: v for k, v in e4.items()}, per={q: {k: v for k, v in d.items()} for q, d in per.items()})

    # ---------------- (3) Z[w]
    hp = [(7, (3, 1)), (13, (4, 1)), (19, (5, 2)), (31, (6, 1)), (61, (9, 4)), (67, (9, 2))]
    for q, p in hp: assert EisRing.norm(p) == q
    sys.path.insert(0, os.path.join(HERE, "..", "eisenstein_rules"))
    from modulus_scan2 import Prime as EP, Modulus as EM, make_rule as emake
    from modulus_scan import conj as econj
    def efac(p):
        P = EP("p", p); M = EM("p", [P]); return emake(M, econj(p))
    hrows, hper = run_ring(EisRing, hp, efac)
    htot = len(hrows); hc = Counter((r["eq"] == 1, r["regular"]) for r in hrows)
    heqh = Counter((r["h"], r["e"]) for r in hrows if r["eq"] == 1)
    log("(3) Z[w]: %d primes; cycles %d; equivariance violations %d / %d; ties %d; replication agreement %d / %d"
        % (len(hp), htot, sum(v["equiv_viol"][0] for v in hper.values()), sum(v["equiv_viol"][1] for v in hper.values()),
           sum(v["ties"] for v in hper.values()), sum(v["agree"][0] for v in hper.values()), sum(v["agree"][1] for v in hper.values())))
    log("    per prime ncyc: %s" % {q: v["ncyc"] for q, v in hper.items()})
    log("    (eq==1, exact-regular): %s ; eq=1 by (h, e): %s" % (dict(hc), dict(heqh)))
    he4 = Counter()
    for v in hper.values():
        for k, n in v["e4"].items(): he4[k] += n
    log("    e = 4 cycles by (h, shape): %s" % dict(he4))
    import cmath, math
    for q, p in hp:
        rho = EisRing.cx(EisRing.conj(p)) / EisRing.cx(p); log("    q=%d rotation angle %.1f deg" % (q, math.degrees(cmath.phase(rho))))
    out["eis"] = dict(n_cycles=htot, counts={"%s|%s" % k: v for k, v in hc.items()}, eq1_by_h_e={"%s|%d" % k: v for k, v in heqh.items()},
                      e4=dict(he4), per=hper)

    # ---------------- (4) associates: f' = u f -> other holonomies (triangles / digons appear)
    log("(4) associates (Z[w] q = 7, 13; Z[i] q = 13): eq = 1 cycles for p' = u p")
    assoc = {}
    for Rg, q, p in ((EisRing, 7, (3, 1)), (EisRing, 13, (4, 1)), (GaussRing, 13, (3, 2))):
        for u in Rg.units:
            pp = Rg.mul(u, p); S, cop, _ = make_S(Rg, pp)
            cycs, _ = sweep(Rg, S, cop)
            cc = Counter()
            for cyc in cycs:
                V, e, eq, h = cycle_data(Rg, cyc, cop)
                if eq == 1:
                    reg, _ = exact_regular(Rg, V); cc[(Rg.uname[h], e, reg)] += 1
            rho = Rg.cx(Rg.conj(pp)) / Rg.cx(pp)
            key = "%s q=%d p'=%s*p angle=%.1f" % (Rg.name, q, Rg.uname[u], math.degrees(cmath.phase(rho)))
            assoc[key] = {"%s|%d|%s" % k: v for k, v in cc.items()}
            log("    %-38s eq=1 cycles (h, e, regular): %s" % (key, dict(cc)))
    out["assoc"] = assoc
    with open(JS, "w", encoding="utf-8") as f: json.dump(out, f, indent=1, default=str)
    log("done %.1f s" % (time.time() - T0))

if __name__ == "__main__":
    main()
