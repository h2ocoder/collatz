"""Paired-block budget: for each expansion, sum the contractions that follow it until the
next expansion; only complete blocks count.  Removes the restart bias of modulus_scan3.
Primes up to N = 841 (inert 29), single / squared / 2*p / pi*p, plus residual analysis.
"""
import sys, os, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import norm, fmt
from modulus_scan2 import Prime, Modulus, make_rule
from modulus_scan3 import pick_mu
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))

PRIMES = [Prime("2", (2, 0)), Prime("pi", (1, -1)), Prime("p7", (3, 1)), Prime("p13", (4, 1)),
          Prime("p19", (5, 2)), Prime("5", (5, 0)), Prime("p31", (6, 1)), Prime("p37", (7, 3)),
          Prime("p43", (7, 1)), Prime("p61", (9, 4)), Prime("p67", (9, 2)), Prime("p73", (9, 1)),
          Prime("p79", (10, 3)), Prime("p97", (11, 3)), Prime("p103", (11, 2)), Prime("p109", (12, 5)),
          Prime("11", (11, 0)), Prime("p127", (13, 6)), Prime("p139", (13, 3)), Prime("p151", (14, 5)),
          Prime("p157", (13, 1)), Prime("p163", (14, 3)), Prime("p181", (15, 4)), Prime("p193", (16, 9)),
          Prime("p199", (15, 2)), Prime("17", (17, 0)), Prime("23", (23, 0)), Prime("29", (29, 0))]
expected = {"2": 4, "pi": 3, "11": 121, "17": 289, "23": 529, "29": 841, "5": 25}
for p in PRIMES:
    want = expected.get(p.name) if p.name in expected else int(p.name[1:])
    assert p.N == want, (p.name, p.N)

def paired_budget(step, M, nblocks=6000, seed=0):
    rnd = random.Random(seed); tot = 0.0; n = 0; nextra = 0
    def fresh(): return (rnd.randint(-10 ** 7, 10 ** 7), rnd.randint(-10 ** 7, 10 ** 7))
    z = fresh()
    while n < nblocks:
        # advance to an expansion input
        while not M.coprime(z): z = step(z)
        if norm(z) > 10 ** 50: z = fresh(); continue
        w = step(z); block = 0.0; k = 0
        while not M.coprime(w):
            v = step(w); block += math.log(norm(w)) - math.log(norm(v)); w = v; k += 1
        tot += block; n += 1; nextra += k; z = w
    return tot / n, nextra / n

if __name__ == "__main__":
    P = {p.name: p for p in PRIMES}
    moduli = [Modulus(p.name, [p]) for p in PRIMES]
    moduli += [Modulus(p.name + "^2", [p, p]) for p in PRIMES if p.N <= 61]
    moduli += [Modulus("2*" + p.name, [P["2"], p]) for p in PRIMES if p.name != "2"]
    moduli += [Modulus("pi*" + p.name, [P["pi"], p]) for p in PRIMES if p.name not in ("2", "pi")]
    moduli += [Modulus("2pi*p19", [P["2"], P["pi"], P["p19"]]), Modulus("p7*p13*p19", [P["p7"], P["p13"], P["p19"]]),
               Modulus("2*5*11", [P["2"], P["5"], P["11"]]), Modulus("pi*p7*p13", [P["pi"], P["p7"], P["p13"]]),
               Modulus("2pi*p7*p13", [P["2"], P["pi"], P["p7"], P["p13"]])]

    print("%-12s %7s %10s %10s %7s %9s %9s" % ("m", "N(m)", "measured", "formula", "ratio", "steps/exp", "pred s/e"))
    rows = []
    for M in moduli:
        mu = pick_mu(M); b, spe = paired_budget(make_rule(M, mu), M); crit = math.exp(b)
        # predicted contraction steps per expansion: sum over prime factors with multiplicity of 1 (forced) + extras 1/(N(p)-1)
        pred_spe = sum(1 for _ in M.primes) + sum(1 / (p.N - 1) for p in set(M.primes))
        rows.append((M, crit, spe, pred_spe))
        print("%-12s %7d %10.1f %10.1f %7.4f %9.3f %9.3f" % (M.name, M.N, crit, M.pred, crit / M.pred, spe, pred_spe))
    ratios = [c / M.pred for M, c, _, _ in rows]; mean = sum(ratios) / len(ratios)
    sd = (sum((r - mean) ** 2 for r in ratios) / len(ratios)) ** .5
    print("\n%d moduli: ratio mean %.4f, sd %.4f, min %.4f, max %.4f" % (len(rows), mean, sd, min(ratios), max(ratios)))

    print("\nper-prime bonus (single-prime moduli):")
    bon = []
    for M, c, spe, _ in rows:
        if len(M.primes) == 1:
            p = M.primes[0]; pred = p.N ** (1 / (p.N - 1)); bon.append((p, c / p.N, pred, spe))
            print("  %-5s N=%3d %s  bonus %.4f pred %.4f (%+.2f%%)   extra divisions/exp %.4f pred %.4f"
                  % (p.name, p.N, "inert" if p.name in ("2", "5", "11", "17", "23", "29") else "split", c / p.N, pred, 100 * (c / p.N / pred - 1), spe - 1, 1 / (p.N - 1)))

    # residual patterns: by prime type, by number of prime factors, vs log N(m)
    print("\nresiduals (ratio - 1) grouped:")
    groups = {"single": [], "square": [], "2*p": [], "pi*p": [], "3+ primes": []}
    for M, c, _, _ in rows:
        k = len(M.primes); s = len(set(M.primes))
        g = "single" if k == 1 else "square" if (k == 2 and s == 1) else "2*p" if M.name.startswith("2*") and k == 2 else "pi*p" if M.name.startswith("pi*") and k == 2 else "3+ primes"
        groups[g].append(c / M.pred - 1)
    for g, v in groups.items():
        if v: print("  %-10s n=%2d  mean %+.4f  sd %.4f" % (g, len(v), sum(v) / len(v), (sum((x - sum(v) / len(v)) ** 2 for x in v) / len(v)) ** .5))
    inert = [c / M.pred - 1 for M, c, _, _ in rows if len(M.primes) == 1 and M.primes[0].name in ("2", "5", "11", "17", "23", "29")]
    split = [c / M.pred - 1 for M, c, _, _ in rows if len(M.primes) == 1 and M.primes[0].name not in ("2", "5", "11", "17", "23", "29")]
    print("  inert primes mean %+.4f, split primes mean %+.4f" % (sum(inert) / len(inert), sum(split) / len(split)))
    xs = [math.log(M.N) for M, c, _, _ in rows]; ys = [c / M.pred - 1 for M, c, _, _ in rows]
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    print("  slope of residual vs log N(m): %+.5f per nat (intercept %+.4f)" % (slope, my - slope * mx))

    fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
    xx = list(range(3, 900))
    ax[0].plot(xx, [x ** (1 / (x - 1)) for x in xx], "k-", lw=1, label="N(p)^(1/(N(p)-1))")
    ax[0].plot([b[0].N for b in bon], [b[1] for b in bon], "o", color="C3", label="measured, 28 primes")
    ax[0].set_xscale("log"); ax[0].set_xlabel("N(p)"); ax[0].set_ylabel("bonus factor"); ax[0].legend(); ax[0].set_title("per-prime bonus")
    ax[1].loglog([M.pred for M, c, _, _ in rows], [c for M, c, _, _ in rows], "o", ms=4)
    lo = min(M.pred for M, c, _, _ in rows) * .8; hi = max(M.pred for M, c, _, _ in rows) * 1.2; ax[1].loglog([lo, hi], [lo, hi], "k--", lw=.7)
    ax[1].set_xlabel("formula"); ax[1].set_ylabel("measured critical N(mu)"); ax[1].set_title("%d moduli: mean ratio %.4f, sd %.4f" % (len(rows), mean, sd))
    ax[2].semilogx([M.N for M, c, _, _ in rows], [100 * (c / M.pred - 1) for M, c, _, _ in rows], "o", ms=4); ax[2].axhline(0, color="k", lw=.7)
    ax[2].set_xlabel("N(m)"); ax[2].set_ylabel("residual (%)"); ax[2].set_title("measured/formula - 1")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "modulus_scan4.png"), dpi=130); print("wrote modulus_scan4.png")
