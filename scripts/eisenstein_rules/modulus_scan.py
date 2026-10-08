"""General modulus rules on Z[w]: read z mod m (m built from 2 and pi), contract by the
primes of m when they divide z, otherwise z -> mu z + c(z) with c(z) the smallest-norm
representative of  -mu z (mod m), so the expansion always lands in the ideal (m).
Reduces to family A (m = 3), family B (m = 2) and the mod-2pi rule where the offsets
happen to be units.

Question: how does the critical multiplier norm scale with N(m)?
"""
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, add, norm, fmt, canonical, to_complex, pi_divides, div_pi, PI
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))

def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def conj(z): return (z[0] - z[1], -z[1])          # a + b w^2 = (a-b) - b w
def two_divides(z): return z[0] % 2 == 0 and z[1] % 2 == 0
def div2(z): return (z[0] // 2, z[1] // 2)

def small_rep(z, m, Nm):
    """Smallest-norm element of z + (m) (Euclidean rounding; 4 corners suffice on the hex lattice)."""
    num = mul(z, conj(m)); x0, y0 = num[0] // Nm, num[1] // Nm
    best = None
    for dx in (0, 1):
        for dy in (0, 1):
            r = sub(z, mul((x0 + dx, y0 + dy), m)); cand = (norm(r), r)
            if best is None or cand < best: best = cand
    return best[1]

class Modulus:
    def __init__(self, name, m):
        self.name, self.m, self.N = name, m, norm(m)
        self.has2 = two_divides(m) if True else False
        # primes of m: 2 if 2 | m, pi if pi | m
        self.has2 = two_divides(m); self.haspi = pi_divides(m)
    def coprime(self, z):
        return not ((self.has2 and two_divides(z)) or (self.haspi and pi_divides(z)))

def make_rule(M, mu):
    Nm, m = M.N, M.m; cache = {}
    negmu = (-mu[0], -mu[1])
    def step(z):
        if M.has2 and two_divides(z): return div2(z)
        if M.haspi and pi_divides(z): return div_pi(z)
        key = (z[0] % Nm, z[1] % Nm)
        c = cache.get(key)
        if c is None:
            c = small_rep(mul(negmu, z), m, Nm); cache[key] = c
        return add(mul(mu, z), c)
    return step

def sweep(step, M, R, cap=10 ** 15, maxlen=20000):
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap or len(path) > maxlen: res = "div"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
    tot = sum(basin.values())
    return 1 - basin["div"] / tot, len(cycles), {v: k for k, v in cycles.items()}, basin, fate

def budget(step, M, nstart=30, steps=3000):
    """Mean log-contraction per expansion on long random orbits -> critical N(mu) = exp(budget)."""
    random.seed(0); tot = 0.0; nexp = 0
    for _ in range(nstart):
        z = (random.randint(-10 ** 8, 10 ** 8), random.randint(-10 ** 8, 10 ** 8))
        for _ in range(steps):
            if M.coprime(z): nexp += 1; z = step(z)
            else:
                w = step(z); tot += math.log(norm(z)) - math.log(norm(w)); z = w
    return tot / max(nexp, 1)

MODULI = [Modulus("2", (2, 0)), Modulus("3", (3, 0)), Modulus("2pi", mul((2, 0), PI)),
          Modulus("4", (4, 0)), Modulus("6", (6, 0)), Modulus("4pi", mul((4, 0), PI)),
          Modulus("9", (9, 0)), Modulus("12", (12, 0)), Modulus("8", (8, 0)), Modulus("8pi", mul((8, 0), PI))]

if __name__ == "__main__":
    results = {}
    for M in MODULI:
        # multipliers coprime to m, one per norm, log-spaced up to ~8 N(m)
        cands = {}
        B = int(math.sqrt(10 * M.N)) + 3
        for a in range(-B, B + 1):
            for b in range(-B, B + 1):
                mu = (a, b)
                if norm(mu) <= 1 or not M.coprime(mu): continue
                cands.setdefault(norm(mu), mu)
        norms = sorted(n for n in cands if n <= 10 * M.N)
        if len(norms) > 14:
            idx = sorted({int(round(i)) for i in [j * (len(norms) - 1) / 13 for j in range(14)]})
            norms = [norms[i] for i in idx]
        # budget from a clearly divergent multiplier (largest norm)
        bud = budget(make_rule(M, cands[norms[-1]]), M)
        crit = math.exp(bud)
        print("=== m = %-4s N(m) = %3d   contraction budget %.3f nats -> predicted critical N(mu) = %6.1f  (= %.2f x N(m)) ==="
              % (M.name, M.N, bud, crit, crit / M.N))
        rows = []
        for n in norms:
            mu = cands[n]; step = make_rule(M, mu)
            conv, ncyc, cycles, basin, _ = sweep(step, M, R=20)
            rows.append((n, conv, ncyc))
            flag = " <-- predicted threshold" if rows and len(rows) > 1 and rows[-2][0] < crit <= n else ""
            print("   N(mu)=%4d mu=%-8s converge %6.1f%%  cycles %3d%s" % (n, fmt(mu), 100 * conv, ncyc, flag))
        # empirical threshold: first norm where convergence < 50%
        emp = next((n for n, c, _ in rows if c < 0.5), None)
        results[M.name] = dict(N=M.N, crit=crit, rows=rows, emp=emp)
        print()

    print("=== SUMMARY ===")
    print("%5s %5s %10s %10s %8s" % ("m", "N(m)", "pred crit", "first<50%", "ratio"))
    for name, r in results.items():
        print("%5s %5d %10.1f %10s %8.2f" % (name, r["N"], r["crit"], r["emp"], r["crit"] / r["N"]))

    fig, ax = plt.subplots(1, 2, figsize=(14, 5))
    for name, r in results.items():
        ns = [x[0] / r["N"] for x in r["rows"]]; cs = [x[1] for x in r["rows"]]
        ax[0].plot(ns, cs, "o-", ms=3, label="m=%s (N=%d)" % (name, r["N"]))
    ax[0].set_xscale("log"); ax[0].set_xlabel("N(mu) / N(m)"); ax[0].set_ylabel("fraction converging"); ax[0].legend(fontsize=8)
    ax[0].set_title("convergence vs multiplier norm, scaled by N(m)")
    Ns = [r["N"] for r in results.values()]; cr = [r["crit"] for r in results.values()]
    ax[1].loglog(Ns, cr, "o");
    for name, r in results.items(): ax[1].annotate(name, (r["N"], r["crit"]), textcoords="offset points", xytext=(4, 4), fontsize=8)
    xs = [min(Ns), max(Ns)]; ax[1].loglog(xs, xs, "k--", lw=0.6, label="N(mu) = N(m)"); ax[1].loglog(xs, [3 * x for x in xs], "k:", lw=0.6, label="3 N(m)")
    ax[1].set_xlabel("N(m)"); ax[1].set_ylabel("predicted critical N(mu)"); ax[1].legend(); ax[1].set_title("critical multiplier norm vs modulus norm")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "modulus_scan.png"), dpi=130)
    print("wrote modulus_scan.png")
