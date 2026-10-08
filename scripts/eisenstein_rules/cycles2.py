"""Three follow-ups on cycle structure.
B. Resonance N(mu) = N(p): the step on coprime z is z -> (mu z + c)/p, a rotation by
   alpha = arg(mu/p) plus a bounded kick.  Compare observed periods e with the continued
   fraction of alpha/(2 pi) and of alpha/(pi/3) (hexagonal symmetry).
C. Honest Diophantine test: for single-prime moduli and cycles with e >= 4, k != e,
   quality q = e^2 |k/e - x|, x = log N(mu)/log N(p).  Convergents have q < 1.
D. Multi-prime balance: r = e log N(mu) - sum_p k_p log N(p); compare |r| with the bound
   from the kicks, ~ e * |c|/sqrt(minN).
"""
import sys, os, math, cmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt, to_complex, UNITS
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from cycles import sweep_cycles, convergents, mus_by_norm, P
from fractions import Fraction

def cf_denominators(x, n=10):
    out = []; r = x
    h0, h1, k0, k1 = 0, 1, 1, 0
    for _ in range(n):
        a = math.floor(r); h0, h1 = h1, a * h1 + h0; k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
        if abs(r - a) < 1e-12: break
        r = 1 / (r - a)
    return out

# ---------------- B ----------------
print("=== B. Resonance N(mu) = N(p): periods vs rotation angle ===")
PR = dict(P); PR["p43"] = Prime("p43", (7, 1)); PR["p61"] = Prime("p61", (9, 4)); PR["p67"] = Prime("p67", (9, 2))
for name in ("p7", "p13", "p19", "p31", "p37", "p43", "p61", "p67"):
    p = PR[name]; M = Modulus(name, [p])
    # all multipliers of norm N(p) coprime to p = associates of pbar; take each distinct one (6 units)
    mus = [(a, b) for a in range(-12, 13) for b in range(-12, 13) if norm((a, b)) == p.N and M.coprime((a, b))]
    mu = mus[0]
    cyc, dv = sweep_cycles(M, mu, R=50)
    periods = sorted({c["e"] for c in cyc})
    rot = to_complex(mu) / to_complex(p.p); alpha = cmath.phase(rot) % (2 * math.pi)
    x1 = alpha / (2 * math.pi); x6 = (alpha / (math.pi / 3)) % 1
    print("\n  %s: mu=%s  |mu/p|=%.3f  alpha=%.1f deg   #cycles %d (all e=k: %s), div %.1f%%"
          % (name, fmt(mu), abs(rot), math.degrees(alpha), len(cyc), all(c["e"] == sum(c["k"].values()) for c in cyc), 100 * dv))
    print("     periods e        : %s" % periods)
    print("     CF denoms alpha/2pi : %s" % [k for h, k in cf_denominators(x1, 9)])
    print("     CF denoms alpha/60d : %s" % [k for h, k in cf_denominators(x6, 9)])
    # rotation-number check: for each cycle, winding = sum of angle changes / (2 pi) over expansions; compare h/k
    for c in sorted(cyc, key=lambda c: c["e"])[:6]:
        pts = [to_complex(z) for z in c["cyc"]]
        wind = sum(((cmath.phase(q) - cmath.phase(pp) + math.pi) % (2 * math.pi) - math.pi) for pp, q in zip(pts, pts[1:] + pts[:1])) / (2 * math.pi)
        print("     e=%3d  winding %+6.2f  winding/e = %+.4f  (alpha/2pi = %.4f)  minN %d" % (c["e"], wind, wind / max(c["e"], 1), x1, c["minN"]))

# ---------------- C ----------------
print("\n\n=== C. Diophantine quality of (e, k), single-prime moduli, e >= 4, k != e ===")
qs = []
for name in ("p7", "p13", "p19", "p31"):
    M = Modulus(name, [P[name]]); p = P[name]
    cands = mus_by_norm(M, int(1.7 * M.pred) + 1)
    for n, mu in sorted(cands.items()):
        if n == p.N: continue
        cyc, _ = sweep_cycles(M, mu, R=40)
        x = math.log(n) / math.log(p.N)
        for c in cyc:
            e, k = c["e"], sum(c["k"].values())
            if e >= 4 and k != e:
                q = e * e * abs(k / e - x); conv = {(h, kk) for h, kk in cf_denominators(x, 12)}
                isconv = any(k * kk == e * h for h, kk in conv)
                qs.append((name, n, e, k, x, q, isconv))
print("  %-4s %5s %5s %5s %8s %8s %6s" % ("m", "N(mu)", "e", "k", "k/e", "x", "q"))
for name, n, e, k, x, q, isconv in sorted(qs, key=lambda t: t[5]):
    print("  %-4s %5d %5d %5d %8.4f %8.4f %6.2f %s" % (name, n, e, k, k / e, x, q, "convergent" if isconv else ""))
good = sum(1 for t in qs if t[5] < 1); conv = sum(1 for t in qs if t[6])
print("  %d nontrivial cycles: q < 1 (Dirichlet quality) for %d; exact convergent for %d; median q = %.2f"
      % (len(qs), good, conv, sorted(t[5] for t in qs)[len(qs) // 2] if qs else float("nan")))
print("  baseline: for random (e, k) with k = round(e x) the expected q is ~ e/4; here median e = %d" % (sorted(t[2] for t in qs)[len(qs) // 2] if qs else 0))

# ---------------- D ----------------
print("\n\n=== D. Multi-prime balance residual r = e log N(mu) - sum k_p log N(p) ===")
for name, primes in (("2*p7", [P["2"], P["p7"]]), ("2*p19", [P["2"], P["p19"]]), ("2pi", [P["2"], P["pi"]])):
    M = Modulus(name, primes); cands = mus_by_norm(M, int(1.5 * M.pred) + 1)
    print("  m = %s" % name)
    print("  %5s %5s %12s %6s %8s %8s %8s" % ("N(mu)", "len", "e / k_p", "minN", "r", "|r|/e", "bound"))
    for n, mu in sorted(cands.items()):
        if n / M.pred < 0.75: continue
        cyc, _ = sweep_cycles(M, mu, R=40)
        for c in sorted(cyc, key=lambda c: -c["len"])[:2]:
            if c["e"] < 4: continue
            r = c["e"] * math.log(n) - sum(c["k"][p.name] * math.log(p.N) for p in primes)
            # kick bound: each expansion changes log N by about 2|c|/(|mu||z|) <= 2 sqrt(N(m))/sqrt(N(mu) * minN)
            bound = c["e"] * 2 * math.sqrt(M.N) / math.sqrt(n * c["minN"])
            print("  %5d %5d %12s %6d %+8.3f %8.4f %8.3f" % (n, c["len"], "%d / %s" % (c["e"], "+".join(str(v) for v in c["k"].values())), c["minN"], r, abs(r) / c["e"], bound))
