"""Quotient dynamics at resonance.
step_{u mu} = u o step_mu and both commute with units, so all six associates induce the
same map on Z[w]/units.  Intrinsic data: quotient period e_q, holonomy unit h with
step^{e_q}(z) = h z, full period e = e_q * ord(h).  Rotation number of the quotient:
theta6 = {6 theta}.  Tests:
  Q1  e == e_q * ord(h) for every cycle; quotient period multisets equal across associates.
  Q2  e_q are best-approximation denominators of theta6 (vs baseline density).
  Q3  radius law with the right closing condition:  r |h - rho^{e_q}| = |kick sum|.
  Q4  #classes vs Diophantine type of theta6 across 14 primes.
"""
import sys, os, math, cmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt, to_complex, UNITS, UNIT_NAME
from modulus_scan2 import Prime, Modulus, make_rule
from cycles import sweep_cycles
from resonance import conj, cf, best_approx_denoms, dist
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
PRIMES = [Prime("p7", (3, 1)), Prime("p13", (4, 1)), Prime("p19", (5, 2)), Prime("p31", (6, 1)),
          Prime("p37", (7, 3)), Prime("p43", (7, 1)), Prime("p61", (9, 4)), Prime("p67", (9, 2)),
          Prime("p73", (9, 1)), Prime("p79", (10, 3)), Prime("p97", (11, 3)), Prime("p103", (11, 2)),
          Prime("p109", (12, 5)), Prime("p127", (13, 6))]
ORD = {(1, 0): 1, (-1, 0): 2, (0, 1): 3, (-1, -1): 3, (0, -1): 6, (1, 1): 6}   # orders of the units

def unit_mult(z, w):
    """unit h with w = h z, or None."""
    for h in UNITS:
        if mul(h, z) == w: return h
    return None

def quotient_data(cyc_pts, step, M):
    """(e_q, h): e_q = number of EXPANSIONS until step^j(z0) = h z0 for a unit h."""
    z0 = cyc_pts[0]; z = z0; eq = 0
    for j in range(1, len(cyc_pts) + 1):
        if M.coprime(z): eq += 1
        z = step(z); h = unit_mult(z0, z)
        if h is not None: return eq, h
    return None, None

R = 60
summary = []
print("%-5s %-3s %7s %6s %6s %7s %6s  %s" % ("p", "u", "theta6", "#cls", "Q1ok", "Q2 %", "base%", "quotient periods (first 14)"))
for p in PRIMES:
    M = Modulus(p.name, [p]); pbar = conj(p.p)
    assocs = UNITS[:2] if p.N <= 43 else UNITS[:1]      # check conjugacy on two associates for the smaller primes
    qsets = []
    for u in assocs:
        mu = mul(u, pbar); step = make_rule(M, mu)
        rho = to_complex(mu) / to_complex(p.p); theta = (cmath.phase(rho) / (2 * math.pi)) % 1; theta6 = (6 * theta) % 1
        cyc, dv = sweep_cycles(M, mu, R=R)
        seen = set(); q_periods = []; ok = 0; tot = 0; radii = []
        for c in cyc:
            if c["cls"] in seen: continue
            seen.add(c["cls"])
            eq, h = quotient_data(c["cyc"], step, M); tot += 1
            if eq is not None and c["e"] == eq * ORD[h]: ok += 1
            q_periods.append(eq)
            r = sum(abs(to_complex(z)) for z in c["cyc"]) / len(c["cyc"])
            radii.append((eq, h, r, abs(to_complex(h) - rho ** eq), c["e"]))
        ba = set(best_approx_denoms(theta6, 5000)); qp = sorted(set(q_periods))
        q2 = sum(1 for e in qp if e in ba) / max(len(qp), 1)
        base = len([q for q in ba if q <= max(qp)]) / max(qp) if qp else 0
        qsets.append(tuple(sorted(q_periods)))
        print("%-5s %-3s %7.4f %6d %6s %6.0f %6.1f  %s" % (p.name, UNIT_NAME[u], theta6, len(seen), "%d/%d" % (ok, tot), 100 * q2, 100 * base, qp[:14]))
        if u == UNITS[0]:
            summary.append(dict(p=p, theta6=theta6, ncls=len(seen), qp=qp, cf6=cf(theta6)[:9], radii=radii, ba=ba, rho=rho))
    if len(qsets) == 2:
        print("      quotient-period multisets identical across the two associates: %s" % (qsets[0] == qsets[1]))

# ---- Q2 pooled ----
print("\n=== Q2 pooled: quotient periods vs best approximations of theta6 ===")
allq = sum(len(s["qp"]) for s in summary); hit = sum(sum(1 for e in s["qp"] if e in s["ba"]) for s in summary)
nonba = [(s["p"].name, e) for s in summary for e in s["qp"] if e not in s["ba"]]
mult = sum(1 for s in summary for e in s["qp"] if e not in s["ba"] and any(e % q == 0 for q in s["ba"] if 1 < q < e))
print("  distinct quotient periods: %d; best-approximation denominators of theta6: %d (%.0f%%); of the rest, multiples of one: %d"
      % (allq, hit, 100 * hit / allq, mult))
print("  cf(theta6) per prime: " + "; ".join("%s %s" % (s["p"].name, s["cf6"][:7]) for s in summary))

# ---- Q3 radius law with the unit holonomy ----
print("\n=== Q3: r |h - rho^e_q| = |kick sum| ===")
pts = [(math.log(eq), math.log(r * d)) for s in summary for (eq, h, r, d, e) in s["radii"] if eq and eq >= 2 and d > 0]
n = len(pts); mx = sum(x for x, y in pts) / n; my = sum(y for x, y in pts) / n
slope = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, y in pts); icpt = my - slope * mx
sd = (sum((y - icpt - slope * x) ** 2 for x, y in pts) / n) ** .5
print("  %d classes: log(r |h - rho^eq|) = %.3f + %.3f log e_q ; residual sd %.2f" % (n, icpt, slope, sd))
pred = [icpt + slope * math.log(eq) - math.log(d) for s in summary for (eq, h, r, d, e) in s["radii"] if eq and eq >= 2 and d > 0]
obs = [math.log(r) for s in summary for (eq, h, r, d, e) in s["radii"] if eq and eq >= 2 and d > 0]
mp = sum(pred) / n; mo = sum(obs) / n
corr = sum((a - mp) * (b - mo) for a, b in zip(pred, obs)) / math.sqrt(sum((a - mp) ** 2 for a in pred) * sum((b - mo) ** 2 for b in obs))
print("  correlation predicted vs observed log radius: %.3f   (was 0.687 with the naive |1 - rho^e| law)" % corr)
# how often is the holonomy trivial?
from collections import Counter
hc = Counter(ORD[h] for s in summary for (eq, h, r, d, e) in s["radii"] if eq)
print("  holonomy orders (1,2,3,6): %s" % dict(sorted(hc.items())))

# ---- Q4 count vs Diophantine type of theta6 ----
print("\n=== Q4: #classes vs N(p) and vs Diophantine type of theta6 ===")
def S(t, E=400): return sum(1 / max(dist(e * t), 1e-9) for e in range(1, E + 1))
xs_n = [math.log(s["p"].N) for s in summary]; xs_s = [math.log(S(s["theta6"])) for s in summary]
xs_q = [math.log(max(s["cf6"][1:7])) for s in summary]; ys = [math.log(s["ncls"]) for s in summary]
def corrf(xs):
    mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
print("  corr(log #classes, log N(p)) = %.3f ; corr(., log S(theta6)) = %.3f ; corr(., log max pq of theta6) = %.3f" % (corrf(xs_n), corrf(xs_s), corrf(xs_q)))
# residual after N(p): fit log ncls = a + b log N, then correlate residual with Diophantine data
mx = sum(xs_n) / len(xs_n); my = sum(ys) / len(ys)
b = sum((a - mx) * (c - my) for a, c in zip(xs_n, ys)) / sum((a - mx) ** 2 for a in xs_n); a0 = my - b * mx
res = [y - a0 - b * x for x, y in zip(xs_n, ys)]
def corr2(xs, ys2):
    mx = sum(xs) / len(xs); my = sum(ys2) / len(ys2)
    return sum((a - mx) * (c - my) for a, c in zip(xs, ys2)) / math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((c - my) ** 2 for c in ys2))
print("  #classes ~ N(p)^%.2f ; residual corr with log S(theta6) = %.3f, with log max pq = %.3f" % (b, corr2(xs_s, res), corr2(xs_q, res)))
for s, r_ in sorted(zip(summary, res), key=lambda t: -t[1]):
    print("    %-5s N=%3d classes %4d  residual %+.2f  theta6 %.4f  cf %s  S %.0f" % (s["p"].name, s["p"].N, s["ncls"], r_, s["theta6"], s["cf6"][:7], S(s["theta6"])))

fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
ax[0].scatter(pred, obs, s=8, alpha=.5); lo, hi = min(pred + obs), max(pred + obs); ax[0].plot([lo, hi], [lo, hi], "k--", lw=.7)
ax[0].set_xlabel("predicted log radius from |h - rho^e_q|"); ax[0].set_ylabel("observed log radius"); ax[0].set_title("Q3 radius law, corr %.2f" % corr)
ax[1].scatter([s["p"].N for s in summary], [s["ncls"] for s in summary])
for s in summary: ax[1].annotate(s["p"].name, (s["p"].N, s["ncls"]), fontsize=8, textcoords="offset points", xytext=(3, 2))
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlabel("N(p)"); ax[1].set_ylabel("#cycle classes mod units (R=60)"); ax[1].set_title("Q4: count ~ N(p)^%.2f" % b)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "resonance2.png"), dpi=130); print("wrote resonance2.png")
