"""Resonance N(mu) = N(p) as a perturbed rotation: predictions and tests.
mu = u * pbar for each unit u gives rotation rho = mu/p, angle alpha, theta = alpha/(2 pi).
Exact identity on a cycle:  z0 (1 - rho^e) = (1/p) sum_j rho^(e-1-j) c_j.
Tests:
  T1  periods e are best-approximation denominators of theta (per associate).
  T2  radius: log(r |1-rho^e|) vs log e  (random-walk kicks predict slope 1/2, intercept log kappa_rms)
  T3  cycle count vs Diophantine data of theta (largest partial quotient, sum 1/||e theta||).
"""
import sys, os, math, cmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt, to_complex, UNITS, UNIT_NAME
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from cycles import sweep_cycles
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
PRIMES = [Prime("p7", (3, 1)), Prime("p13", (4, 1)), Prime("p19", (5, 2)), Prime("p31", (6, 1)),
          Prime("p37", (7, 3)), Prime("p43", (7, 1)), Prime("p61", (9, 4)), Prime("p67", (9, 2))]

def conj(z): return (z[0] - z[1], -z[1])
def cf(x, n=14):
    a = []; r = x
    for _ in range(n):
        q = math.floor(r); a.append(q)
        if abs(r - q) < 1e-13: break
        r = 1 / (r - q)
    return a
def convergent_denoms(a):
    k0, k1 = 1, 0; out = []
    for ai in a: k0, k1 = k1, ai * k1 + k0; out.append(k1)
    return out[1:]
def best_approx_denoms(theta, emax):
    """denominators of best approximations of the first kind up to emax (||q theta|| record lows)."""
    best = 1.0; out = []
    for q in range(1, emax + 1):
        d = abs(q * theta - round(q * theta))
        if d < best: best = d; out.append(q)
    return out
def dist(x): return abs(x - round(x))

rows = []; allcyc = []
R = 60
print("%-5s %-4s %8s %8s %6s %6s %6s %5s %6s   %s" % ("p", "u", "alpha", "theta", "#cyc", "#cls", "T1 %", "maxpq", "span", "periods (first 12)"))
for p in PRIMES:
    M = Modulus(p.name, [p]); pbar = conj(p.p)
    kappa2 = 0.0; cnt = 0
    for u in UNITS:
        mu = mul(u, pbar); assert norm(mu) == p.N and M.coprime(mu)
        rho = to_complex(mu) / to_complex(p.p); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
        cyc, dv = sweep_cycles(M, mu, R=R)
        a = cf(theta); cd = set(convergent_denoms(a)); ba = set(best_approx_denoms(theta, 5000))
        periods = sorted({c["e"] for c in cyc}); classes = len({c["cls"] for c in cyc})
        t1 = sum(1 for e in periods if e in ba) / max(len(periods), 1)
        maxpq = max(a[1:8]) if len(a) > 1 else 0
        # kick rms from the actual offsets along cycles
        for c in cyc:
            zs = c["cyc"]; e = c["e"]
            kicks = []
            for z in zs:
                if M.coprime(z):
                    cc = small_rep(mul((-mu[0], -mu[1]), z), M.m, M.N); kicks.append(abs(to_complex(cc)) / abs(to_complex(p.p)))
            r = sum(abs(to_complex(z)) for z in zs) / len(zs)
            allcyc.append(dict(p=p.name, u=UNIT_NAME[u], e=e, r=r, one_minus=abs(1 - rho ** e), theta=theta, minN=c["minN"],
                               kick_rms=(sum(k * k for k in kicks) / len(kicks)) ** .5 if kicks else 0, cls=c["cls"]))
        span = max(periods) if periods else 0
        rows.append(dict(p=p.name, u=UNIT_NAME[u], theta=theta, ncyc=len(cyc), ncls=classes, t1=t1, maxpq=maxpq, periods=periods, a=a[:9], div=dv))
        print("%-5s %-4s %8.2f %8.4f %6d %6d %6.0f %5d %6d   %s" % (p.name, UNIT_NAME[u], math.degrees(cmath.phase(rho)) % 360, theta, len(cyc), classes, 100 * t1, maxpq, span, periods[:12]))
    print("      cf(theta) for the six associates: " + " | ".join(str(r["a"][:7]) for r in rows[-6:]))

# ---- T1 summary: are periods best-approximation denominators? baseline = density of such denominators ----
print("\n=== T1: periods vs best-approximation denominators of theta ===")
tot_p = sum(len(r["periods"]) for r in rows); hit = sum(r["t1"] * len(r["periods"]) for r in rows)
base = sum(len(best_approx_denoms(r["theta"], max(r["periods"]) if r["periods"] else 1)) / max(max(r["periods"]) if r["periods"] else 1, 1) for r in rows) / len(rows)
print("  distinct periods: %d; fraction that are best-approximation denominators: %.1f%%; baseline density of such denominators up to the max period: %.1f%%"
      % (tot_p, 100 * hit / tot_p, 100 * base))
# periods that are NOT best approximations: are they multiples of one?
nonba = 0; mult = 0
for r in rows:
    ba = set(best_approx_denoms(r["theta"], 5000))
    for e in r["periods"]:
        if e not in ba:
            nonba += 1
            if any(e % q == 0 for q in ba if q > 1 and q < e): mult += 1
print("  non-best-approximation periods: %d, of which multiples of a best-approximation denominator: %d" % (nonba, mult))

# ---- T2: radius prediction ----
print("\n=== T2: radius law  r |1 - rho^e| = |kick sum| ~ sqrt(e) kappa ===")
pts = [(math.log(c["e"]), math.log(c["r"] * c["one_minus"])) for c in allcyc if c["e"] >= 2]
n = len(pts); mx = sum(x for x, y in pts) / n; my = sum(y for x, y in pts) / n
slope = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, y in pts); icpt = my - slope * mx
resid = [(y - (icpt + slope * x)) for x, y in pts]; sd = (sum(v * v for v in resid) / n) ** .5
kap = sum(c["kick_rms"] for c in allcyc) / len(allcyc)
print("  %d cycles: log(r|1-rho^e|) = %.3f + %.3f log e   (random walk predicts slope 0.5, intercept log kappa = %.3f); residual sd %.2f"
      % (n, icpt, slope, math.log(kap), sd))
# correlation of radius with 1/|1-rho^e| at fixed-ish e: Spearman-ish via ranks of log r vs log(sqrt(e)/|1-rho^e|)
pred = [math.log(math.sqrt(c["e"]) * kap / c["one_minus"]) for c in allcyc if c["e"] >= 2]
obs = [math.log(c["r"]) for c in allcyc if c["e"] >= 2]
mp = sum(pred) / n; mo = sum(obs) / n
corr = sum((a - mp) * (b - mo) for a, b in zip(pred, obs)) / math.sqrt(sum((a - mp) ** 2 for a in pred) * sum((b - mo) ** 2 for b in obs))
print("  correlation between predicted log radius  log(sqrt(e) kappa/|1-rho^e|)  and observed log radius: %.3f" % corr)
big = sorted(allcyc, key=lambda c: -c["r"])[:8]
print("  largest-radius cycles: " + "; ".join("%s/%s e=%d r=%.0f pred=%.0f" % (c["p"], c["u"], c["e"], c["r"], math.sqrt(c["e"]) * kap / c["one_minus"]) for c in big))

# ---- T3: count vs Diophantine data ----
print("\n=== T3: cycle count vs Diophantine type of theta ===")
def S(theta, E=400): return sum(1 / max(dist(e * theta), 1e-9) for e in range(1, E + 1))
xs = [math.log(S(r["theta"])) for r in rows]; ys = [math.log(r["ncls"]) for r in rows]
mx = sum(xs) / len(xs); my = sum(ys) / len(ys)
corr3 = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
xq = [math.log(r["maxpq"]) for r in rows]; mq = sum(xq) / len(xq)
corrq = sum((a - mq) * (b - my) for a, b in zip(xq, ys)) / math.sqrt(sum((a - mq) ** 2 for a in xq) * sum((b - my) ** 2 for b in ys))
xn = [math.log(int(r["p"][1:])) for r in rows]; mn = sum(xn) / len(xn)
corrn = sum((a - mn) * (b - my) for a, b in zip(xn, ys)) / math.sqrt(sum((a - mn) ** 2 for a in xn) * sum((b - my) ** 2 for b in ys))
print("  corr(log #classes, log sum_{e<=400} 1/||e theta||) = %.3f" % corr3)
print("  corr(log #classes, log max partial quotient a_1..a_7) = %.3f" % corrq)
print("  corr(log #classes, log N(p))                          = %.3f" % corrn)
print("  per associate: #classes vs max pq vs S:")
for r in sorted(rows, key=lambda r: -r["ncls"]):
    print("    %-5s %-4s classes %4d  maxpq %4d  S %9.0f  theta %.4f  cf %s" % (r["p"], r["u"], r["ncls"], r["maxpq"], S(r["theta"]), r["theta"], r["a"][:7]))

# ---- plots ----
fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
ax[0].scatter([c["e"] for c in allcyc], [c["r"] * c["one_minus"] for c in allcyc], s=8, alpha=.5)
es = sorted({c["e"] for c in allcyc}); ax[0].plot(es, [math.sqrt(e) * kap for e in es], "k-", lw=1, label="sqrt(e) kappa")
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("period e"); ax[0].set_ylabel("r |1 - rho^e|  (= |kick sum|)"); ax[0].legend(); ax[0].set_title("T2: kick sums behave like a random walk")
ax[1].scatter(pred, obs, s=8, alpha=.5); lo, hi = min(pred + obs), max(pred + obs); ax[1].plot([lo, hi], [lo, hi], "k--", lw=.7)
ax[1].set_xlabel("predicted log radius  log(sqrt(e) kappa / |1-rho^e|)"); ax[1].set_ylabel("observed log mean radius"); ax[1].set_title("T2: radius prediction, corr %.2f" % corr)
ax[2].scatter(xs, ys);
for r, x, y in zip(rows, xs, ys): ax[2].annotate("%s/%s" % (r["p"][1:], r["u"]), (x, y), fontsize=6, textcoords="offset points", xytext=(3, 2))
ax[2].set_xlabel("log sum 1/||e theta||"); ax[2].set_ylabel("log #cycle classes"); ax[2].set_title("T3: count vs Diophantine type, corr %.2f" % corr3)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "resonance.png"), dpi=130); print("wrote resonance.png")
