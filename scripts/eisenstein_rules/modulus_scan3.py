"""Per-prime bonus test over many primes.
For modulus m, measured crit = exp(contraction budget per expansion);
formula = N(m) * prod_{p|m} N(p)^{1/(N(p)-1)}.
For m = p alone, the measured bonus exp(budget)/N(p) should trace N(p)^{1/(N(p)-1)}.
"""
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt
from modulus_scan2 import Prime, Modulus, make_rule, sweep
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))

PRIMES = [Prime("2", (2, 0)), Prime("pi", (1, -1)), Prime("p7", (3, 1)), Prime("p13", (4, 1)),
          Prime("p19", (5, 2)), Prime("5", (5, 0)), Prime("p31", (6, 1)), Prime("p37", (7, 3)),
          Prime("p43", (7, 1)), Prime("p61", (9, 4)), Prime("p67", (9, 2)), Prime("p73", (9, 1)),
          Prime("p79", (10, 3)), Prime("p97", (11, 3)), Prime("11", (11, 0)), Prime("17", (17, 0))]
for p in PRIMES: assert p.N in (4, 3, 7, 13, 19, 25, 31, 37, 43, 61, 67, 73, 79, 97, 121, 289), (p.name, p.N)

def budget(step, M, nstart=120, steps=800, seed=0):
    """Mean log-contraction per expansion; orbits restarted when they get huge."""
    rnd = random.Random(seed); tot = 0.0; nexp = 0
    for _ in range(nstart):
        z = (rnd.randint(-10 ** 7, 10 ** 7), rnd.randint(-10 ** 7, 10 ** 7))
        for _ in range(steps):
            if M.coprime(z): nexp += 1; z = step(z)
            else:
                w = step(z); tot += math.log(norm(z)) - math.log(norm(w)); z = w
            if norm(z) > 10 ** 60: z = (rnd.randint(-10 ** 7, 10 ** 7), rnd.randint(-10 ** 7, 10 ** 7))
    return tot / max(nexp, 1)

def pick_mu(M, factor=3.0):
    """A multiplier coprime to m with norm about factor * formula threshold (clearly divergent)."""
    target = factor * M.pred; B = int(math.sqrt(target)) + 4; best = None
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            mu = (a, b)
            if norm(mu) <= 1 or not M.coprime(mu): continue
            if best is None or abs(norm(mu) - target) < abs(norm(best) - target): best = mu
    return best

if __name__ == "__main__":
    P = {p.name: p for p in PRIMES}
    moduli = [Modulus(p.name, [p]) for p in PRIMES]                                   # single primes
    moduli += [Modulus(p.name + "^2", [p, p]) for p in PRIMES if p.N <= 43]            # squares
    moduli += [Modulus("2*" + p.name, [P["2"], p]) for p in PRIMES if p.name not in ("2",)]
    moduli += [Modulus("pi*" + p.name, [P["pi"], p]) for p in PRIMES if p.name not in ("2", "pi")]
    moduli += [Modulus("2pi*p19", [P["2"], P["pi"], P["p19"]]), Modulus("p7*p13*p19", [P["p7"], P["p13"], P["p19"]]),
               Modulus("2*5*11", [P["2"], P["5"], P["11"]]), Modulus("pi*p7*p13", [P["pi"], P["p7"], P["p13"]])]

    print("%-12s %7s %10s %10s %7s" % ("m", "N(m)", "measured", "formula", "ratio"))
    rows = []
    for M in moduli:
        mu = pick_mu(M)
        b = budget(make_rule(M, mu), M); crit = math.exp(b)
        rows.append((M, crit)); print("%-12s %7d %10.1f %10.1f %7.3f" % (M.name, M.N, crit, M.pred, crit / M.pred))
    ratios = [c / M.pred for M, c in rows]
    print("\n%d moduli: ratio mean %.4f, sd %.4f, min %.3f, max %.3f" % (len(rows), sum(ratios) / len(ratios),
          (sum((r - sum(ratios) / len(ratios)) ** 2 for r in ratios) / len(ratios)) ** .5, min(ratios), max(ratios)))

    # per-prime bonus from the single-prime moduli
    print("\nper-prime bonus  exp(budget)/N(p)  vs  N(p)^(1/(N(p)-1)):")
    bon = []
    for M, c in rows:
        if len(M.primes) == 1:
            p = M.primes[0]; pred = p.N ** (1 / (p.N - 1)); bon.append((p.N, c / p.N, pred))
            print("  %-5s N=%3d  measured %.4f  predicted %.4f  (%+.2f%%)" % (p.name, p.N, c / p.N, pred, 100 * (c / p.N / pred - 1)))

    # convergence sweeps on a few new single primes to see the transition sits at the formula
    print("\nconvergence sweeps (R=16) at 0.6x, 0.9x, 1.3x, 2x the formula threshold:")
    for name in ("p19", "p31", "11", "2*p19", "pi*p37"):
        M = next(M for M in moduli if M.name == name)
        out = []
        for f in (0.6, 0.9, 1.3, 2.0):
            mu = pick_mu(M, f); conv, ncyc = sweep(make_rule(M, mu), R=16); out.append("%.1fx(N=%d): %5.1f%%/%dcyc" % (f, norm(mu), 100 * conv, ncyc))
        print("  %-8s formula %7.1f : %s" % (M.name, M.pred, "  ".join(out)))

    fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
    Ns = sorted(b[0] for b in bon); xs = [x for x in range(3, 300)]
    ax[0].plot(xs, [x ** (1 / (x - 1)) for x in xs], "k-", lw=1, label="N(p)^(1/(N(p)-1))")
    ax[0].plot([b[0] for b in bon], [b[1] for b in bon], "o", color="C3", label="measured exp(budget)/N(p)")
    ax[0].set_xscale("log"); ax[0].set_xlabel("N(p)"); ax[0].set_ylabel("bonus factor"); ax[0].legend(); ax[0].set_title("per-prime bonus, 16 primes")
    ax[1].loglog([M.pred for M, c in rows], [c for M, c in rows], "o", ms=4)
    lo = min(M.pred for M, c in rows) * .8; hi = max(M.pred for M, c in rows) * 1.2; ax[1].loglog([lo, hi], [lo, hi], "k--", lw=.7)
    ax[1].set_xlabel("formula"); ax[1].set_ylabel("measured critical N(mu)"); ax[1].set_title("%d moduli, ratio sd %.3f" % (len(rows), (sum((r - 1) ** 2 for r in ratios) / len(ratios)) ** .5))
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "modulus_scan3.png"), dpi=130); print("wrote modulus_scan3.png")
