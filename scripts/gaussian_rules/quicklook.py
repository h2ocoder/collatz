"""Quick look while the workflow runs: direction-rule cycles for tiny mu, and resonance class counts for the
first split primes (R = 40). Orchestrator sanity preview only; the workflow items do the real sweeps."""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gauss import *

print("== family A (direction rule): lam | z -> z/lam, else mu z + rho * direction(z); R = 16 ==")
coprime = lambda z: not lam_divides(z)
for mu in [(1, 0), (2, 1), (1, 2), (3, 0), (3, 2), (4, 1), (2, 3)]:
    for rho in UNITS:
        t = int(min(v_lam(add(mu, rho)), 3))
        cyc, dv = sweep_cycles(None, None, R=16, step=make_direction_rule(mu, rho), coprime=coprime, maxlen=400, cap=10 ** 9)
        desc = "  ".join("%d:%d n%d %.0f%%" % (c["len"], c["e"], c["minN"], 100 * c["basin"]) for c in sorted(cyc, key=lambda c: -c["basin"])[:5])
        print("mu=%-5s rho=%-2s N=%2d tier %d  div %5.1f%%  cycles %2d classes %2d  %s" % (fmt(mu), UNIT_NAME[rho], norm(mu), t, 100 * dv, len(cyc), len({c["cls"] for c in cyc}), desc))

print("\n== resonance mu = pbar, R = 30 ==")
for q, rep in split_primes(5, 62):
    p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep)
    theta, theta4 = rotation_theta(mu, rep)
    cyc, dv = sweep_cycles(M, mu, R=30, maxlen=5000)
    step = make_rule(M, mu); classes = {}
    for c in cyc:
        if c["cls"] in classes: continue
        eq, h = quotient_data(c["cyc"], step, M.coprime); classes[c["cls"]] = (c["e"], eq, h)
    ok = sum(1 for e, eq, h in classes.values() if eq is not None and e == eq * ORD[h])
    ba = set(best_approx_denoms(theta4, 5000)); qps = sorted({eq for e, eq, h in classes.values() if eq})
    print("q=%-4d p=%-6s theta4 %.4f cf %-22s classes %3d  e=eq*ord(h) %d/%d  div %.1f%%  qp %s  ba-frac %.2f" % (
        q, fmt(rep), theta4, cf(theta4, 8)[:7], len(classes), ok, len(classes), 100 * dv, qps[:10], sum(1 for e in qps if e in ba) / max(len(qps), 1)))
