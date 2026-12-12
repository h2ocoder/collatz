"""Scaling-law test with primes beyond 2 and pi.
Predicted critical N(mu) = N(m) * prod_{p | m} N(p)^{1/(N(p)-1)}.
Primes used: 2 (N=4), pi = 1-w (N=3), p7 = 3+w (N=7, split), p13 = 4+w (N=13, split), 5 (N=25, inert).
"""
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, add, norm, fmt, canonical
from modulus_scan import sub, conj, small_rep
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))

class Prime:
    def __init__(self, name, p):
        self.name, self.p, self.N, self.conj = name, p, norm(p), conj(p)
    def divides(self, z):
        q = mul(z, self.conj); return q[0] % self.N == 0 and q[1] % self.N == 0
    def div(self, z):
        q = mul(z, self.conj); return (q[0] // self.N, q[1] // self.N)

P2, PPI, P7, P13, P5 = Prime("2", (2, 0)), Prime("pi", (1, -1)), Prime("p7", (3, 1)), Prime("p13", (4, 1)), Prime("5", (5, 0))

class Modulus:
    def __init__(self, name, primes):
        self.name, self.primes = name, primes
        m = (1, 0)
        for p in primes: m = mul(m, p.p)
        self.m, self.N = m, norm(m)
        self.pred = self.N * math.prod(p.N ** (1 / (p.N - 1)) for p in set(primes))
    def coprime(self, z): return not any(p.divides(z) for p in self.primes)

def make_rule(M, mu):
    Nm, m = M.N, M.m; cache = {}; negmu = (-mu[0], -mu[1])
    def step(z):
        for p in M.primes:
            if p.divides(z): return p.div(z)
        key = (z[0] % Nm, z[1] % Nm); c = cache.get(key)
        if c is None: c = small_rep(mul(negmu, z), m, Nm); cache[key] = c
        return add(mul(mu, z), c)
    return step

def sweep(step, R, cap=10 ** 15, maxlen=20000):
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
    tot = sum(basin.values()); return 1 - basin["div"] / tot, len(cycles)

def budget(step, M, nstart=30, steps=3000):
    random.seed(0); tot = 0.0; nexp = 0
    for _ in range(nstart):
        z = (random.randint(-10 ** 8, 10 ** 8), random.randint(-10 ** 8, 10 ** 8))
        for _ in range(steps):
            if M.coprime(z): nexp += 1; z = step(z)
            else:
                w = step(z); tot += math.log(norm(z)) - math.log(norm(w)); z = w
    return tot / max(nexp, 1)

MODULI = [Modulus("p7", [P7]), Modulus("p7^2", [P7, P7]), Modulus("p13", [P13]), Modulus("5", [P5]),
          Modulus("2*p7", [P2, P7]), Modulus("pi*p7", [PPI, P7]), Modulus("2pi*p7", [P2, PPI, P7]),
          Modulus("pi*p13", [PPI, P13]), Modulus("2*5", [P2, P5])]

if __name__ == "__main__":
    print("per-prime bonus factors N(p)^(1/(N(p)-1)):  " + "  ".join("%s: %.3f" % (p.name, p.N ** (1 / (p.N - 1))) for p in [P2, PPI, P7, P13, P5]))
    print()
    results = {}
    for M in MODULI:
        cands = {}
        B = int(math.sqrt(10 * M.N)) + 3
        for a in range(-B, B + 1):
            for b in range(-B, B + 1):
                mu = (a, b)
                if norm(mu) <= 1 or not M.coprime(mu): continue
                cands.setdefault(norm(mu), mu)
        norms = sorted(n for n in cands if n <= 6 * M.N)
        if len(norms) > 12:
            idx = sorted({int(round(j * (len(norms) - 1) / 11)) for j in range(12)}); norms = [norms[i] for i in idx]
        bud = budget(make_rule(M, cands[norms[-1]]), M); crit = math.exp(bud)
        print("=== m = %-7s N(m) = %4d   measured crit %7.1f   formula %7.1f   (%.1f%% off)   crit/N(m) = %.3f ==="
              % (M.name, M.N, crit, M.pred, 100 * (crit / M.pred - 1), crit / M.N))
        rows = []
        for n in norms:
            conv, ncyc = sweep(make_rule(M, cands[n]), R=18); rows.append((n, conv, ncyc))
            flag = " <-- formula threshold" if len(rows) > 1 and rows[-2][0] < M.pred <= n else ""
            print("   N(mu)=%5d mu=%-9s converge %6.1f%%  cycles %3d%s" % (n, fmt(cands[n]), 100 * conv, ncyc, flag))
        results[M.name] = dict(N=M.N, crit=crit, pred=M.pred, rows=rows)
        print()

    print("=== SUMMARY ===")
    print("%8s %5s %9s %9s %7s" % ("m", "N(m)", "measured", "formula", "ratio"))
    for name, r in results.items():
        print("%8s %5d %9.1f %9.1f %7.3f" % (name, r["N"], r["crit"], r["pred"], r["crit"] / r["pred"]))

    fig, ax = plt.subplots(figsize=(7, 6))
    xs = [r["pred"] for r in results.values()]; ys = [r["crit"] for r in results.values()]
    ax.loglog(xs, ys, "o")
    for name, r in results.items(): ax.annotate(name, (r["pred"], r["crit"]), textcoords="offset points", xytext=(5, 3), fontsize=9)
    lo, hi = min(xs) * 0.8, max(xs) * 1.2; ax.loglog([lo, hi], [lo, hi], "k--", lw=0.7)
    ax.set_xlabel("formula  N(m) * prod N(p)^(1/(N(p)-1))"); ax.set_ylabel("measured critical N(mu)")
    ax.set_title("scaling law with primes 2, pi, p7, p13, 5"); plt.tight_layout()
    plt.savefig(os.path.join(OUT, "modulus_scan2.png"), dpi=130); print("wrote modulus_scan2.png")
