"""Direct test of the random-residue assumption behind the no-extra-division penalty (1 - 1/N(p))^e.

For the resonance rule (modulus p split, mu = pbar) every cycle has exactly one division per expansion
(README).  The pattern-count heuristic for e-cycles therefore carries the factor
    (1 - 1/N(p))^e = P(no extra division in e expansions)
IF the residue after the forced division is uniform mod p (so an extra division has hazard 1/N per
expansion).  bridge_penalty.py found that inserting this factor into the README tongue model
over-corrects by ~2x for N(p) <= 43 (p7, e = 11: 7 predicted vs 20 observed).  Here the hazard is
measured directly on the actual rule (make_rule of modulus_scan2.py):

  * all lattice points coprime to p in the window |a|,|b| <= 60 (the window of resonance3.jsonl), and
    in a bulk annulus 200 <= max(|a|,|b|) <= 240 where cycles are rare;
  * each orbit is followed for up to EMAX expansions; the event is the first EXTRA division (a division
    step immediately following a division step); orbits that return to their start are 'periodic';
    orbits that enter a cycle not through the start are 'captured' and are censored at that point;
  * Kaplan-Meier hazard h(e) = (#extras at expansion e) / (#at risk), pooled over e = 1..20, vs 1/N;
    and the survival S(20) vs (1 - 1/N)^20.
If transient orbits show h ~ 1/N, the random model is right for typical points and the over-correction
is a selection effect (orbits that close avoid extra divisions); otherwise the random model is off.
"""
import os, sys, json, math
import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
EIS = os.path.normpath(os.path.join(OUT, "..", "eisenstein_rules"))
sys.path.insert(0, EIS)
from modulus_scan2 import Prime, Modulus, make_rule   # noqa: E402

EMAX = 40


def conj(z):
    return (z[0] - z[1], -z[1])


def follow(step, M, z0, emax=EMAX):
    """(status, e): status in extra / periodic / captured / censored; e = expansions completed at the event."""
    z = z0; e = 0; last_div = False; seen = {z0}
    while True:
        if M.coprime(z):
            if e >= emax:
                return "censored", e
            z = step(z); e += 1; last_div = False
        else:
            if last_div:
                return "extra", e
            z = step(z); last_div = True
        if z == z0:
            return "periodic", e
        if z in seen:
            return "captured", e
        seen.add(z)


def km_hazard(events, N, emax=20):
    """pooled hazard over e = 1..emax and survival S(emax), from (status, e) records of non-periodic points."""
    d = np.zeros(emax + 2); atrisk = np.zeros(emax + 2)
    for status, e in events:
        if status == "periodic":
            continue
        for j in range(1, min(e, emax) + 1):
            atrisk[j] += 1
        if status == "extra" and 1 <= e <= emax:
            d[e] += 1
            atrisk[e] += 0  # already counted
    # at risk at expansion j: points whose event expansion >= j (extra at e means e expansions completed, the extra happens after the e-th)
    h = np.where(atrisk[1:emax + 1] > 0, d[1:emax + 1] / np.maximum(atrisk[1:emax + 1], 1), np.nan)
    S = np.nanprod(1 - h)
    pooled = d[1:emax + 1].sum() / max(atrisk[1:emax + 1].sum(), 1)
    return pooled, S, h, int(d[1:emax + 1].sum()), int(atrisk[1].sum())


recs = {r["q"]: r for r in (json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8"))}
print("%5s %-8s %6s %7s %7s %7s | %8s %8s | %8s %8s" % ("p", "region", "points", "period%", "capt%", "extra%", "hazard", "1/N", "S(20)", "(1-1/N)^20"))
rows = []
for q in (7, 13, 19, 31, 43, 181):
    r = recs[q]; rep = tuple(r["rep"]); p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); step = make_rule(M, conj(rep))
    for region, pts in (("window60", [(a, b) for a in range(-60, 61) for b in range(-60, 61)]),
                        ("annulus", [(a, b) for a in range(-240, 241) for b in range(-240, 241) if 200 <= max(abs(a), abs(b)) <= 240])):
        pts = [z for z in pts if z != (0, 0) and M.coprime(z)]
        ev = [follow(step, M, z) for z in pts]
        n = len(ev); per = sum(1 for s, _ in ev if s == "periodic") / n; cap = sum(1 for s, _ in ev if s == "captured") / n
        ext = sum(1 for s, _ in ev if s == "extra") / n
        pooled, S, h, dsum, n1 = km_hazard(ev, q)
        print("%5d %-8s %6d %7.3f %7.3f %7.3f | %8.4f %8.4f | %8.4f %8.4f" % (q, region, n, per, cap, ext, pooled, 1 / q, S, (1 - 1 / q) ** 20))
        rows.append((q, region, pooled, 1 / q, S, (1 - 1 / q) ** 20, h))
print("\nhazard by expansion index e = 1..10 (window60), to see whether the first steps differ from the bulk:")
for q, region, pooled, inv, S, S0, h in rows:
    if region == "window60":
        print("  p%-4d " % q + " ".join("%.3f" % x for x in h[:10]) + "   (1/N = %.3f)" % inv)
