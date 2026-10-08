"""Cycle structure of the general-modulus rules.
For each modulus and each multiplier norm across the sub/near/super-critical range:
  - number of cycles, and number of cycle classes modulo the six units
  - per cycle: length, e = #expansions, k_p = #divisions by each prime, min norm, basin
  - test: (e, k) against convergents of log N(mu) / log N(p)   (single-prime moduli)
  - test: does the cycle count peak at N(mu) = N(m) (norm-neutral multiplier)?
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, fmt, canonical, UNITS
from modulus_scan2 import Prime, Modulus, make_rule
from collections import Counter
from fractions import Fraction
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
P = {p.name: p for p in [Prime("2", (2, 0)), Prime("pi", (1, -1)), Prime("p7", (3, 1)), Prime("p13", (4, 1)),
                         Prime("p19", (5, 2)), Prime("5", (5, 0)), Prime("p31", (6, 1)), Prime("p37", (7, 3))]}

def unit_class(cyc):
    return min(canonical([mul(u, z) for z in cyc]) for u in UNITS)

def sweep_cycles(M, mu, R=40, cap=10 ** 15, maxlen=20000):
    step = make_rule(M, mu); fate = {}; cycles = {}; basin = Counter()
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
    tot = sum(basin.values()); out = []
    for cyc, cid in cycles.items():
        e = sum(1 for z in cyc if M.coprime(z))
        k = {p.name: sum(1 for z in cyc if p.divides(z) and all(not q.divides(z) for q in M.primes[:M.primes.index(p)])) for p in M.primes}
        out.append(dict(cyc=cyc, len=len(cyc), e=e, k=k, minN=norm(cyc[0]), basin=basin[cid] / tot, cls=unit_class(cyc)))
    return out, basin["div"] / tot

def convergents(x, n=8):
    f = Fraction(x).limit_denominator(10 ** 12); out = []; a = []; r = f
    for _ in range(n):
        q = math.floor(r); a.append(q)
        h = [1, a[0]]; kk = [0, 1]
        for ai in a[1:]: h.append(ai * h[-1] + h[-2]); kk.append(ai * kk[-1] + kk[-2])
        out.append((h[-1], kk[-1]))
        if r == q: break
        r = 1 / (r - q)
    return out

def mus_by_norm(M, nmax):
    cands = {}; B = int(math.sqrt(nmax)) + 2
    for a in range(-B, B + 1):
        for b in range(-B, B + 1):
            mu = (a, b)
            if 1 < norm(mu) <= nmax and M.coprime(mu): cands.setdefault(norm(mu), mu)
    return cands

if __name__ == "__main__":
    MODULI = [Modulus("3", [P["pi"], P["pi"]]), Modulus("2pi", [P["2"], P["pi"]]), Modulus("p7", [P["p7"]]),
              Modulus("p13", [P["p13"]]), Modulus("p19", [P["p19"]]), Modulus("p31", [P["p31"]]),
              Modulus("2*p7", [P["2"], P["p7"]]), Modulus("2*p19", [P["2"], P["p19"]])]
    ALL = {}
    for M in MODULI:
        cands = mus_by_norm(M, int(1.7 * M.pred) + 1)
        print("\n=== m = %s  N(m) = %d  threshold %.1f ===" % (M.name, M.N, M.pred))
        print("%6s %6s %6s %8s %7s %6s  %s" % ("N(mu)", "ratio", "#cyc", "#classes", "div%", "maxlen", "cycles (len:e/k, minN, basin%)"))
        rows = []
        for n in sorted(cands):
            cyc, dv = sweep_cycles(M, cands[n]); classes = len({c["cls"] for c in cyc})
            desc = "  ".join("%d:%d/%s n%d %.0f%%" % (c["len"], c["e"], "+".join(str(v) for v in c["k"].values()), c["minN"], 100 * c["basin"])
                             for c in sorted(cyc, key=lambda c: -c["basin"])[:4])
            flag = " <== N(mu)=N(m)" if n == M.N else ""
            print("%6d %6.2f %6d %8d %6.1f%% %6d  %s%s" % (n, n / M.pred, len(cyc), classes, 100 * dv, max([c["len"] for c in cyc] or [0]), desc, flag))
            rows.append((n, len(cyc), classes, dv, cyc))
        ALL[M.name] = (M, rows)

    # --- convergent test on single-prime moduli ---
    print("\n\n=== (e, k) of cycles vs convergents of log N(mu)/log N(p), single-prime moduli ===")
    hits = tot = 0
    for name in ("p7", "p13", "p19", "p31"):
        M, rows = ALL[name]; p = M.primes[0]
        for n, _, _, _, cyc in rows:
            if not cyc: continue
            x = math.log(n) / math.log(p.N); conv = convergents(x)
            cset = {(h, k) for h, k in conv}
            for c in cyc:
                e, k = c["e"], sum(c["k"].values()); tot += 1
                ok = (k, e) in cset or any(k * ee == e * kk for kk, ee in cset if ee)  # (k/e) equals a convergent
                hits += ok
            ex = sorted({(c["e"], sum(c["k"].values())) for c in cyc})
            print("  %-4s N(mu)=%3d  log ratio %.4f  convergents k/e: %s   cycles (e,k): %s" % (name, n, x, conv[:5], ex[:8]))
    print("  fraction of cycles whose k/e is exactly a convergent: %d/%d" % (hits, tot))

    # --- plots ---
    fig, axes = plt.subplots(2, 4, figsize=(20, 9)); axes = axes.ravel()
    for ax, (name, (M, rows)) in zip(axes, ALL.items()):
        ns = [r[0] / M.pred for r in rows]
        ax.plot(ns, [r[1] for r in rows], "o-", ms=3, label="cycles"); ax.plot(ns, [r[2] for r in rows], "s--", ms=3, label="classes mod units")
        ax.axvline(1, color="gray", ls=":"); ax.axvline(M.N / M.pred, color="C3", ls="--", lw=.8, label="N(mu)=N(m)")
        ax.set_title("m = %s" % name); ax.set_xlabel("N(mu) / threshold"); ax.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "cycles_vs_norm.png"), dpi=120); print("wrote cycles_vs_norm.png")
