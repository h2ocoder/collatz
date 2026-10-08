"""Resonance as a discretised rotation on Z[i]  (square-lattice twin of eisenstein_rules/resonance*.py).

For every split prime 5 <= q <= 900 (q = 1 mod 4, p = A + Bi with A > B > 0, gauss.split_primes), modulus (p),
multiplier mu = pbar (N(mu) = N(p) = q): the coprime step z -> pbar z + c(z) followed by the forced division by p
is z -> round(rho z), rho = pbar/p = e^{-2 i arg p} -- the nearest-integer rounding of a rotation by the
Pythagorean angle (cos = (A^2 - B^2)/q, sin = -2AB/q).  Verified EXACTLY (rational arithmetic, no ties since
q is odd) on three primes over the whole window.

Per prime (window |a|,|b| <= R = 60, sweep_cycles maxlen 60000, cap 1e15):
    theta = arg(rho)/2pi, theta4 = {4 theta} (intrinsic rotation number mod the four units), CF of theta4,
    #cycles, #classes mod units, divergent fraction, per class the quotient period e_q and holonomy h
    (gauss.quotient_data), the check e = e_q * ORD[h], the fraction of distinct quotient periods that are
    best-approximation denominators of theta4 (best_approx_denoms up to 10000), holonomy histogram,
    and the conjugacy of the four associates u pbar: step_{u mu} = u o step_mu and step_mu commutes with units,
    so all four associates induce the same map on Z[i]/units; checked EXACTLY by comparing the sets of reduced
    quotient cycles (each point reduced to its first-quadrant associate) across the four associates.
Runtime cap: if a prime takes > 180 s at R = 60 it is redone at R = 40 and flagged (field R).

Output: resonance.jsonl (one record per prime), resonance.log.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/resonance.py
"""
from __future__ import annotations
import os, sys, json, math, time
from fractions import Fraction
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gauss  # noqa: E402
from gauss import (mul, conj, norm, UNITS, UNIT_NAME, ORD, Prime, Modulus, make_rule, sweep_cycles,  # noqa: E402
                   quotient_data, rotation_theta, cf, best_approx_denoms, split_primes)

JL = os.path.join(HERE, "resonance.jsonl"); LOG = os.path.join(HERE, "resonance.log")
R_DEFAULT, MAXLEN, TIME_CAP = 60, 60000, 180.0

_logf = None
def log(s=""):
    global _logf
    if _logf is None: _logf = open(LOG, "w", encoding="utf-8")
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

# ---------- exact rounding identity ----------
def round_half_away(fr: Fraction) -> int:
    """nearest integer; raises on a tie (cannot happen for odd denominators)."""
    fl = math.floor(fr); d = fr - fl
    if d == Fraction(1, 2): raise ValueError("tie")
    return fl if d < Fraction(1, 2) else fl + 1

def verify_rounding(q, rep, R=60):
    """step(z)/p == round(rho z) exactly for every coprime z in the window; returns (#checked, #ok)."""
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep); step = make_rule(M, mu)
    mu2 = mul(mu, mu)                     # rho = pbar/p = pbar^2 / q
    n = ok = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0) or not M.coprime(z): continue
            w = mul(mu2, z); target = (round_half_away(Fraction(w[0], q)), round_half_away(Fraction(w[1], q)))
            n += 1; ok += (p.div(step(z)) == target)
    return n, ok

# ---------- reduced quotient cycles (for the associate-conjugacy check) ----------
def reduce_unit(z):
    """first-quadrant associate: a > 0, b >= 0."""
    return min((mul(u, z) for u in UNITS), key=lambda w: (not (w[0] > 0 and w[1] >= 0), w))

def reduced_quotient_cycle(cyc):
    pts = [reduce_unit(z) for z in cyc]; L = len(pts)
    for d in range(1, L + 1):
        if L % d == 0 and all(pts[i] == pts[(i + d) % L] for i in range(L)):
            core = pts[:d]; break
    return min(tuple(core[k:] + core[:k]) for k in range(len(core)))

# ---------- per-prime run ----------
def run_prime(q, rep, R=R_DEFAULT, check_assoc=True):
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep)
    assert norm(mu) == q and M.coprime(mu)
    step = make_rule(M, mu)
    theta, theta4 = rotation_theta(mu, rep)
    t0 = time.time(); cyc, dv = sweep_cycles(M, mu, R=R, maxlen=MAXLEN); t_sweep = time.time() - t0
    seen = {}; classes = []
    for c in cyc:
        if c["cls"] in seen: seen[c["cls"]]["ncyc"] += 1; continue
        eq, h = quotient_data(c["cyc"], step, M.coprime)
        rec = dict(e=c["e"], len=c["len"], eq=eq, h=UNIT_NAME[h] if h else None, ord=ORD[h] if h else None,
                   ok=(eq is not None and c["e"] == eq * ORD[h]), minN=c["minN"], basin=c["basin"], ncyc=1,
                   rq=reduced_quotient_cycle(c["cyc"]))
        seen[c["cls"]] = rec; classes.append(rec)
    ok = sum(r["ok"] for r in classes)
    a = cf(theta4, 12); ba = set(best_approx_denoms(theta4, 10000))
    qps = [r["eq"] for r in classes if r["eq"]]; qp = sorted(set(qps))
    hol = Counter(r["h"] for r in classes); hol_ord = Counter(r["ord"] for r in classes)
    # associates: exact comparison of the reduced quotient-cycle sets
    assoc = None
    if check_assoc:
        base = {r["rq"] for r in classes}; assoc = dict(same_rq_set=[], ncls=[], ncyc=[], eq_multiset_same=[], hol=[])
        base_eq = sorted(qps)
        for u in UNITS[1:]:
            mu_u = mul(u, mu); step_u = make_rule(M, mu_u)
            cyc_u, _ = sweep_cycles(M, mu_u, R=R, maxlen=MAXLEN)
            seen_u = set(); rq_u = set(); eq_u = []; hol_u = Counter()
            for c in cyc_u:
                if c["cls"] in seen_u: continue
                seen_u.add(c["cls"]); rq_u.add(reduced_quotient_cycle(c["cyc"]))
                eq, h = quotient_data(c["cyc"], step_u, M.coprime); eq_u.append(eq); hol_u[UNIT_NAME[h] if h else None] += 1
            assoc["same_rq_set"].append(rq_u == base); assoc["ncls"].append(len(seen_u)); assoc["ncyc"].append(len(cyc_u))
            assoc["eq_multiset_same"].append(sorted(e for e in eq_u if e) == base_eq); assoc["hol"].append(dict(hol_u))
    rec = dict(q=q, rep=list(rep), R=R, theta=theta, theta4=theta4, cf=a[:10], ncyc=len(cyc), ncls=len(classes), div=dv,
               q1=[ok, len(classes)], qp=qp, qp_all=sorted(qps), ba_frac=(sum(1 for e in qp if e in ba) / max(len(qp), 1)),
               n_ba=sum(1 for e in qp if e in ba), hol=dict(hol), hol_ord={str(k): v for k, v in hol_ord.items()},
               kappa=gauss.kappa_rms(rep), t_sweep=t_sweep,
               classes=[dict(e=r["e"], eq=r["eq"], h=r["h"], minN=r["minN"], basin=r["basin"], ncyc=r["ncyc"]) for r in classes],
               assoc=assoc)
    return rec

if __name__ == "__main__":
    primes = split_primes(5, 900)
    log("Gaussian resonance sweep: %d split primes 5 <= q <= 900, mu = pbar, R = %d, maxlen = %d" % (len(primes), R_DEFAULT, MAXLEN))
    log("\n== exact rounding identity: step(z)/p == round(pbar z / p) on the whole window (coprime z) ==")
    for q, rep in [(5, (2, 1)), (13, (3, 2)), (17, (4, 1))]:
        n, ok = verify_rounding(q, rep, 60); log("  q=%d p=%s: %d/%d exact (no ties possible, q odd)" % (q, gauss.fmt(rep), ok, n))
    if os.path.exists(JL): os.remove(JL)
    log("\n%-5s %-8s %7s %7s %-22s %5s %5s %6s %7s %-16s %6s  %s" % ("q", "p", "theta", "theta4", "cf(theta4)", "ncyc", "ncls", "div%", "Q1", "hol(1,-1,i,-i)", "ba%", "quotient periods"))
    T0 = time.time(); flagged = []
    for q, rep in primes:
        t0 = time.time(); R = R_DEFAULT
        rec = run_prime(q, rep, R=R, check_assoc=True)
        if time.time() - t0 > TIME_CAP:
            flagged.append(q); R = 40; rec = run_prime(q, rep, R=R, check_assoc=True); rec["note"] = "R reduced to 40 (R=60 took > 180 s)"
        with open(JL, "a", encoding="utf-8") as f: f.write(json.dumps(rec) + "\n")
        hol = rec["hol"]; a = rec["assoc"]
        log("%-5d %-8s %7.4f %7.4f %-22s %5d %5d %6.2f %7s %-16s %5.0f%%  %s%s" % (
            q, gauss.fmt(rep), rec["theta"], rec["theta4"], str(rec["cf"][:7]), rec["ncyc"], rec["ncls"], 100 * rec["div"], "%d/%d" % tuple(rec["q1"]),
            "%d,%d,%d,%d" % (hol.get("1", 0), hol.get("-1", 0), hol.get("i", 0), hol.get("-i", 0)), 100 * rec["ba_frac"], rec["qp"][:12],
            "" if all(a["same_rq_set"]) else "  ASSOC-MISMATCH %s" % a["same_rq_set"]))
    log("\ntotal %.1f s; primes redone at R = 40: %s" % (time.time() - T0, flagged or "none"))
    log("wrote %s" % JL)
