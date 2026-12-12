"""Skeptical verification of the 'resonance-cycles' claim (Z[i] quotient structure):
    e = e_q * ord(h) for every class; four associates u*pbar induce the same map on Z[i]/units;
    divergence 0; holonomy h = unit nearest to rho^{e_q} = i^{round(e_q theta4) + 3 e_q} (wedge arg p in (0, 45 deg)).

Independent re-implementation (no use of gauss.make_rule / sweep_cycles / quotient_data for the main checks):
  A. exact rounding identity step(z)/p == round(pbar^2 z / q) (integer floor formula, odd q => no ties) and
     unit-equivariance step(u z) == u step(z), step_{u mu}(z) == u step_mu(z) on coprime z / == step_mu(z) on p | z,
     for ALL 74 primes on the full R = 60 window (this is the content of the 'associates conjugate' theorem).
  B. independent sweep (own orbit code) of the lattice rule for the 74 primes at R = 60: #classes, e_q multiset,
     holonomy histogram, #cycles, divergence, and whether any cycle contains an extra division (len != 2 e).
     Compared record by record with resonance.jsonl.
  C. holonomy formula: h == argmin_u |rho^{e_q} - u| computed in complex arithmetic (independent of the
     i^(round(e theta4) + 3e) bookkeeping); margin analysis: for how many classes is the nearest-unit holonomy
     FORCED by the trivial kick bound |K_e| <= e_q/sqrt2 (then it is a theorem) vs only observed.
  D. counterexample search for the holonomy formula on a wider prime range (q <= 4000, R = 30) and on small
     windows for q <= 20000 (R = 8), where small-norm long cycles (the only possible violators) would live.
  E. robustness of the holonomy-order percentages (per-prime, leave-one-out q = 241, baseline comparison).
Writes verify_resonance-cycles_1.log / .json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_resonance-cycles_1.py
"""
from __future__ import annotations
import os, sys, json, math, time, statistics
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gauss import mul, conj, norm, UNITS, UNIT_NAME, ORD, Prime, Modulus, make_rule, split_primes

LOG = os.path.join(HERE, "verify_resonance-cycles_1.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()
OUT = {}

# ---------- independent arithmetic ----------
def rnd(w, q):
    """round(w / q) for integer w, odd q > 0 (no ties): floor((2w + q) / (2q))."""
    return (2 * w + q) // (2 * q)

def make_quot(rep):
    """z -> round(rho z), rho = pbar/p = pbar^2/q, exact."""
    q = norm(rep); pb = conj(rep); pb2 = mul(pb, pb)
    def Q(z):
        w = mul(pb2, z); return (rnd(w[0], q), rnd(w[1], q))
    return Q

def p_divides(rep, z):
    q = norm(rep); w = mul(z, conj(rep)); return w[0] % q == 0 and w[1] % q == 0
def p_div(rep, z):
    q = norm(rep); w = mul(z, conj(rep)); return (w[0] // q, w[1] // q)

def make_lattice_rule(rep, u=(1, 0)):
    """Own implementation of the Modulus rule for m = (p), mu = u pbar: p | z -> z/p ; else u (pbar z + c(z))
    where (pbar z + c)/p = round(pbar z / p)  (so the expansion image is p * u * round(rho z))."""
    Q = make_quot(rep)
    def step(z):
        if p_divides(rep, z): return p_div(rep, z)
        return mul(u, mul(rep, Q(z)))
    return step

def canon(cyc):
    k = min(range(len(cyc)), key=lambda i: (norm(cyc[i]), cyc[i])); return tuple(cyc[k:] + cyc[:k])
def unit_class(cyc): return min(canon([mul(u, z) for z in cyc]) for u in UNITS)

def sweep(step, R, cap=10 ** 15, maxlen=60000):
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canon(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap or len(path) > maxlen: res = "div"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for pt in path: fate[pt] = res
            basin[res] += 1
    return list(cycles), basin["div"] / sum(basin.values())

def holonomy(cyc, rep, step):
    """(e_q, h, #divisions before first return): walk from z0 = cyc[0] until step^j(z0) = h z0."""
    z0 = cyc[0]; z = z0; eq = 0; ndiv = 0
    for j in range(1, len(cyc) + 1):
        if p_divides(rep, z): ndiv += 1
        else: eq += 1
        z = step(z)
        for h in UNITS:
            if mul(h, z0) == z: return eq, h, ndiv
    return None, None, ndiv

def nearest_unit(rho_e):
    return min(UNITS, key=lambda u: abs(rho_e - complex(*u)))
def second_gap(rho_e):
    d = sorted(abs(rho_e - complex(*u)) for u in UNITS); return d[0], d[1]

recs = {}
for l in open(os.path.join(HERE, "resonance.jsonl"), encoding="utf-8"):
    r = json.loads(l); recs[r["q"]] = r
primes = split_primes(5, 900); assert [q for q, _ in primes] == sorted(recs), "prime list mismatch"
log("verify resonance-cycles: %d primes 5 <= q <= 900 from resonance.jsonl" % len(primes))

# ---------- A. identities on the full window ----------
log("\n== A. exact identities on the full R = 60 window, all %d primes ==" % len(primes))
R = 60; tA = time.time(); nA = 0; badA = Counter()
for q, rep in primes:
    p = Prime("p", rep); M = Modulus("p", [p]); mu = conj(rep); step = make_rule(M, mu); Q = make_quot(rep)
    steps_u = {u: make_rule(M, mul(u, mu)) for u in UNITS}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0): continue
            nA += 1; s = step(z)
            if p.divides(z):
                for u in UNITS:
                    if steps_u[u](z) != s: badA["assoc_div"] += 1
            else:
                if p.div(s) != Q(z): badA["rounding"] += 1
                for u in UNITS:
                    if steps_u[u](z) != mul(u, s): badA["assoc_cop"] += 1
            for u in UNITS:
                if step(mul(u, z)) != mul(u, s): badA["equivariance"] += 1
log("  points checked %d x (4 units): rounding identity failures %d, step(uz)=u step(z) failures %d, step_{u mu} = u step_mu (coprime) failures %d, = step_mu (p|z) failures %d  [%.1f s]"
    % (nA, badA["rounding"], badA["equivariance"], badA["assoc_cop"], badA["assoc_div"], time.time() - tA))
OUT["A"] = dict(points=nA, failures=dict(badA))

# ---------- B. independent sweep, compare with jsonl ----------
log("\n== B. independent sweep at R = 60 (own code), record-by-record comparison with resonance.jsonl ==")
tB = time.time(); cmp = Counter(); extra_div_classes = 0; tot_cls = 0; q1 = 0; holo_pred_ok = 0; forced = 0; mism = []
hol_tot = Counter(); per_prime = []; class_rows = []
for q, rep in primes:
    step = make_lattice_rule(rep); cycs, dv = sweep(step, R)
    rho = complex(*conj(rep)) / complex(*rep)
    seen = {}; cls = []
    for c in cycs:
        k = unit_class(c)
        if k in seen: seen[k] += 1; continue
        seen[k] = 1
        e = sum(1 for z in c if not p_divides(rep, z)); L = len(c)
        eq, h, nd = holonomy(c, rep, step)
        cls.append(dict(e=e, L=L, eq=eq, h=h, minN=norm(c[0])))
    r = recs[q]
    my_eq = sorted(x["eq"] for x in cls); my_hol = Counter(UNIT_NAME[x["h"]] for x in cls)
    same_n = len(cls) == r["ncls"]; same_eq = my_eq == sorted(r["qp_all"]); same_hol = dict(my_hol) == r["hol"]; same_ncyc = len(cycs) == r["ncyc"]
    cmp["ncls"] += same_n; cmp["eq"] += same_eq; cmp["hol"] += same_hol; cmp["ncyc"] += same_ncyc; cmp["div0"] += (dv == 0)
    if not (same_n and same_eq and same_hol and same_ncyc): mism.append((q, len(cls), r["ncls"], same_eq, same_hol, len(cycs), r["ncyc"]))
    n4 = 0
    for x in cls:
        tot_cls += 1
        q1 += (x["e"] == x["eq"] * ORD[x["h"]])
        if x["L"] != 2 * x["e"]: extra_div_classes += 1
        re = rho ** x["eq"]; hn = nearest_unit(re); d0, d1 = second_gap(re)
        ok = (hn == x["h"]); holo_pred_ok += ok
        # trivial bound: |K| <= eq / sqrt2 ; a non-nearest h' needs |rho^e - h'| |z0| = |K|, so forced if eq/sqrt2 < d1 sqrt(minN)
        f = (x["eq"] / math.sqrt(2) < d1 * math.sqrt(x["minN"])); forced += f
        hol_tot[ORD[x["h"]]] += 1; n4 += (ORD[x["h"]] == 4)
        class_rows.append((q, x["eq"], x["minN"], ORD[x["h"]], ok, f))
    per_prime.append(dict(q=q, ncls=len(cls), frac4=n4 / len(cls), frac1=sum(1 for x in cls if ORD[x["h"]] == 1) / len(cls), frac2=sum(1 for x in cls if ORD[x["h"]] == 2) / len(cls)))
log("  per-prime agreement with jsonl: #classes %d/74, e_q multiset %d/74, holonomy histogram %d/74, #cycles %d/74, divergence 0: %d/74  [%.1f s]"
    % (cmp["ncls"], cmp["eq"], cmp["hol"], cmp["ncyc"], cmp["div0"], time.time() - tB))
if mism: log("  MISMATCHES: %s" % mism[:10])
log("  classes %d: e = e_q ord(h) %d/%d; cycles with an extra division (len != 2e) %d; holonomy == nearest unit to rho^e_q (complex argmin) %d/%d"
    % (tot_cls, q1, tot_cls, extra_div_classes, holo_pred_ok, tot_cls))
log("  nearest-unit holonomy FORCED by the trivial kick bound e_q/sqrt2 < |rho^e - h_2nd| sqrt(minN): %d/%d (%.1f%%); the rest is empirical"
    % (forced, tot_cls, 100 * forced / tot_cls))
OUT["B"] = dict(agree=dict(cmp), n_classes=tot_cls, q1=q1, extra_div=extra_div_classes, holo_nearest=holo_pred_ok, forced=forced, mismatches=mism)

# ---------- E. order statistics ----------
log("\n== E. holonomy-order statistics (orders 1/2/4), robustness ==")
tot = sum(hol_tot.values())
log("  pooled: 1: %d (%.1f%%), 2: %d (%.1f%%), 4: %d (%.1f%%); uniform-over-units baseline 25/25/50%%" % (hol_tot[1], 100 * hol_tot[1] / tot, hol_tot[2], 100 * hol_tot[2] / tot, hol_tot[4], 100 * hol_tot[4] / tot))
big = sorted(per_prime, key=lambda d: -d["ncls"])[:5]
log("  largest primes by class count (q, #classes, order-4 fraction): %s" % [(d["q"], d["ncls"], round(d["frac4"], 3)) for d in big])
ex = [d for d in per_prime if d["q"] != 241]; t2 = sum(d["ncls"] for d in ex); n4x = sum(d["frac4"] * d["ncls"] for d in ex)
log("  excluding q = 241 (929 classes, all order 4): order-4 fraction %.1f%% of %d" % (100 * n4x / t2, t2))
f4 = [d["frac4"] for d in per_prime]; f1 = [d["frac1"] for d in per_prime]; f2 = [d["frac2"] for d in per_prime]
log("  unweighted per-prime mean order-4 fraction %.3f, median %.3f, IQR [%.3f, %.3f]; order-1 mean %.3f, order-2 mean %.3f"
    % (statistics.mean(f4), statistics.median(f4), sorted(f4)[len(f4) // 4], sorted(f4)[3 * len(f4) // 4], statistics.mean(f1), statistics.mean(f2)))
log("  per-prime order-4 fraction range [%.2f, %.2f]: %d primes below 0.5, %d above 0.9" % (min(f4), max(f4), sum(1 for x in f4 if x < .5), sum(1 for x in f4 if x > .9)))
log("  hex 'generators' = order 6 (phi(6) = 2 of 6 units, baseline 33%%): 68.3%% = 2.05x baseline; here order 4 (phi(4) = 2 of 4, baseline 50%%): %.1f%% = %.2fx baseline -> 'equal' only as raw percentages" % (100 * hol_tot[4] / tot, hol_tot[4] / tot / 0.5))
OUT["E"] = dict(pooled={k: hol_tot[k] for k in (1, 2, 4)}, excl241_frac4=n4x / t2, per_prime_mean4=statistics.mean(f4), per_prime_median4=statistics.median(f4), per_prime=per_prime)

# ---------- C/D. holonomy formula: wider counterexample search ----------
log("\n== C/D. holonomy-formula counterexample search beyond the 74 primes ==")
def scan(lo, hi, R, label):
    t0 = time.time(); n = 0; bad = []; frc = 0; nd = 0; minmargin = (9e9, None); qs = split_primes(lo, hi); ndiv = 0
    for q, rep in qs:
        step = make_lattice_rule(rep); cycs, dv = sweep(step, R); rho = complex(*conj(rep)) / complex(*rep)
        ndiv += (dv > 0)
        seen = set()
        for c in cycs:
            k = unit_class(c)
            if k in seen: continue
            seen.add(k); n += 1
            eq, h, _ = holonomy(c, rep, step); L = len(c); e = sum(1 for z in c if not p_divides(rep, z))
            assert e == eq * ORD[h], (q, c[0], e, eq, h)
            if L != 2 * e: nd += 1
            re = rho ** eq; hn = nearest_unit(re); d0, d1 = second_gap(re)
            if hn != h: bad.append((q, rep, c[0], eq, UNIT_NAME[h], UNIT_NAME[hn], norm(c[0])))
            f = eq / math.sqrt(2) < d1 * math.sqrt(norm(c[0])); frc += f
            m = d1 - abs(re - complex(*h))
            if m < minmargin[0]: minmargin = (m, (q, c[0], eq, UNIT_NAME[h]))
    log("  %s: %d primes (%d with divergence > 0), %d classes, extra-division cycles %d, nearest-unit holonomy violations %d, forced by trivial bound %d (%.1f%%), min (d_2nd - d_actual) margin %.4f at %s  [%.1f s]"
        % (label, len(qs), ndiv, n, nd, len(bad), frc, 100 * frc / max(n, 1), minmargin[0], minmargin[1], time.time() - t0))
    if bad: log("    VIOLATIONS (first 10): %s" % bad[:10])
    return dict(primes=len(qs), div_primes=ndiv, classes=n, extra_div=nd, violations=len(bad), forced=frc, bad=bad[:50], minmargin=[minmargin[0], str(minmargin[1])])
OUT["D"] = {}
OUT["D"]["901<q<=4000,R=30"] = scan(901, 4000, 30, "901 < q <= 4000, R = 30")
OUT["D"]["4001<q<=20000,R=8"] = scan(4001, 20000, 8, "4001 < q <= 20000, R = 8 (small-norm classes)")
OUT["D"]["5<=q<=900,R=12"] = scan(5, 900, 12, "5 <= q <= 900, R = 12 (small-norm classes)")

rows = sorted(class_rows, key=lambda t: math.sqrt(t[2]) / t[1])[:12]
log("\n  classes (74 primes, R = 60) with the smallest sqrt(minN)/e_q (most exposed to a holonomy mismatch): (q, e_q, minN, ord h, nearest ok, forced)")
for t in rows: log("    %s" % (t,))
OUT["exposed"] = rows

json.dump(OUT, open(os.path.join(HERE, "verify_resonance-cycles_1.json"), "w"), indent=1, default=str)
log("\nwrote verify_resonance-cycles_1.json")
