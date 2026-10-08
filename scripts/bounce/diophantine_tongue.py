"""Probe 3: what makes 3x+1 different from the Eisenstein resonance rules?

(a) Diophantine proximity of theta = {log2 3} on one circle, P = max_{q<=30} 1/(q^2 ||q theta||),
    against the 59 primes' theta6 in scripts/eisenstein_rules/resonance3.jsonl (same statistic).
(b) Tongue-model transplant: count = sum_e (1 - exp(-R^2 d_e^2/(e kappa^2))) / (c e d_e^2) with
    d_e = 2 sin(pi ||e theta||)  (one circle, no 6-fold symmetry), R = 60, kappa = sqrt(1/7) = rms
    Collatz lattice kick 1/2^k; c = 6 (as in the README formula), c = 2 (units +-1) and c = 1 reported.
    The README formula itself (d_e = 2 sin(pi ||e theta6||/6), c = 6) is re-evaluated on the primes.
(c) The honest Collatz count (Lagarias 1985 / Crandall 1978 heuristic): a cycle with s odd steps
    and k halvings is a composition (k_0..k_{s-1}) of k, n_0 = Sigma / (2^k - 3^s) with
    Sigma = sum_i 3^{s-1-i} 2^{K_i}; heuristically P(integer) = 1/|2^k - 3^s|, so
        E[#cycles(s,k)] = C(k-1, s-1) / (s |2^k - 3^s|)
                        = [C(k-1,s-1)/2^k] * [1 / (s |1 - 3^s/2^k|)]
    i.e. a DRIFT PENALTY (large deviation of the parity composition from 1/2, ~2^{-(1-H(1/a))k},
    a = log2 3) times a DIOPHANTINE RESONANCE factor ~ 1/(s |k - s a| ln 2).  Both factors are
    tabulated; the sum with and without the penalty is the decisive comparison.  The heuristic is
    validated against an exact enumeration of all compositions with k <= KMAX (ground truth: the
    known cycles through 1, -1, -5, -17).
Writes diophantine_compare.png.
"""
import os, sys, json, math
from math import lgamma, log, exp, sin, pi
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
EIS = os.path.join(OUT, "..", "eisenstein_rules")
ALPHA = math.log2(3)
THETA = ALPHA % 1.0


def dist(x):
    return abs(x - round(x))


def proximity(t, qmax=30):
    return max(1 / (q * q * max(dist(q * t), 1e-15)) for q in range(1, qmax + 1))


recs = [json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8")]
print("=== (a) Diophantine proximity, same statistic as resonance3_analyse / tongue_model ===")
Ps = np.array([proximity(r["theta6"]) for r in recs])
Pc = proximity(THETA)
rank = (Ps < Pc).mean()
print("  theta = {log2 3} = %.6f, cf of theta: [0; 1, 1, 2, 2, 3, 1, 5, 2, 23, ...]" % THETA)
for qmax in (30, 1000):
    print("  P(q<=%5d): log2 3 -> %8.3f ;  59 primes: median %.3f, min %.3f, max %.1f ; fraction of primes below log2 3: %.2f"
          % (qmax, proximity(THETA, qmax), np.median([proximity(r["theta6"], qmax) for r in recs]),
             min(proximity(r["theta6"], qmax) for r in recs), max(proximity(r["theta6"], qmax) for r in recs),
             np.mean([proximity(r["theta6"], qmax) < proximity(THETA, qmax) for r in recs])))
qbest = max(range(1, 31), key=lambda q: 1 / (q * q * dist(q * THETA)))
print("  argmax q for log2 3 at q<=30: q = %d (||q theta|| = %.4f); next: q=5 -> %.3f, q=12 -> %.3f"
      % (qbest, dist(qbest * THETA), 1 / (25 * dist(5 * THETA)), 1 / (144 * dist(12 * THETA))))
print("  -> log2 3 sits at percentile %.0f of the 59 primes: on the badly-approximable side, not an outlier." % (100 * rank))
cls = np.array([r["ncls"] for r in recs])
pred = math.exp(2.95 + 0.115 * math.log(np.median([r["q"] for r in recs])) + 0.700 * math.log(Pc))
print("  README regression (log #classes = 2.95 + 0.115 log N + 0.700 log P) at median N and P(log2 3): %.0f classes" % pred)
bad = [r["ncls"] for r in recs if proximity(r["theta6"]) < 3.0]
print("  primes with P < 3 (the badly-approximable group, n=%d) have %s classes." % (len(bad), sorted(bad)))
print("  i.e. an Eisenstein-type resonance with this angle would have ~10^2 cycles, not 1.")

print("\n=== (b) tongue-model transplant to one circle: d_e = 2 sin(pi ||e theta||), R = 60, kappa = sqrt(1/7) ===")
R, kappa = 60.0, math.sqrt(1 / 7)


def tongue_terms(theta, R, kappa, E=3000, c=6.0, sym=1.0):
    out = {}
    for e in range(1, E + 1):
        d = 2 * sin(pi * dist(e * theta) / sym)
        if d < 1e-12:
            out[e] = R * R / (c * e * e * kappa * kappa); continue
        out[e] = (1 - exp(-R * R * d * d / (e * kappa * kappa))) / (c * e * d * d)
    return out


for c in (6.0, 2.0, 1.0):
    terms = tongue_terms(THETA, R, kappa, c=c)
    tot = sum(terms.values()); top = sorted(terms.items(), key=lambda t: -t[1])[:8]
    print("  c = %d: predicted 'cycle count' = %.1f ; leading periods e: %s"
          % (c, tot, ", ".join("e=%d (%.1f)" % (e, v) for e, v in top)))
prim = [sum(tongue_terms(r["theta6"], R, 0.37, sym=6.0).values()) for r in recs]
print("  the README formula itself (sym 6, c = 6, kappa 0.37) on the 59 primes: median %.0f, range %.0f-%.0f (observed classes: median %.0f)"
      % (np.median(prim), min(prim), max(prim), np.median(cls)))
print("  reality for 3x+1: 1 positive cycle.  The transplant assumes |multiplier| = 1 (zero drift) and a two-sided random-walk")
print("  kick sum (closure probability algebraic in e); 3x+1 has neither, see (c).")

print("\n=== (c) honest Collatz cycle count: E[#cycles(s,k)] = C(k-1,s-1) / (s |2^k - 3^s|) ===")
H = -(1 / ALPHA) * math.log2(1 / ALPHA) - (1 - 1 / ALPHA) * math.log2(1 - 1 / ALPHA)
print("  parity fraction needed for closure s/k = 1/log2 3 = %.4f (typical 1/2); binary entropy H = %.4f;" % (1 / ALPHA, H))
print("  drift penalty rate 1 - H = %.4f bits per T-step = %.4f bits per odd step  (= KL(Bern(1/a) || Bern(1/2)))" % (1 - H, (1 - H) * ALPHA))


def log_binom(n, r):
    return lgamma(n + 1) - lgamma(r + 1) - lgamma(n - r + 1)


def expected(s, k):
    """(E[#cycles], drift penalty C(k-1,s-1)/2^k, resonance factor 1/(s |1 - 3^s/2^k|)); the product is exact."""
    if k < s or s < 1:
        return 0.0, 0.0, 0.0
    delta = k - s * ALPHA                               # k - s log2 3
    denom = abs(math.expm1(-delta * math.log(2)))       # |1 - 3^s/2^k| = |2^k - 3^s| / 2^k
    pen = exp(log_binom(k - 1, s - 1) - k * log(2))
    res = 1 / (s * denom)
    return pen * res, pen, res


for s, k, want in ((1, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (7, 11, 210 / (7 * 139))):
    got = expected(s, k)[0]
    assert abs(got - want) < 1e-9, (s, k, got, want)
print("  check: E(1,1) = E(1,2) = E(2,3) = 1 exactly (|2^k - 3^s| = 1), E(7,11) = 210/(7*139) = %.4f" % expected(7, 11)[0])

SMAX = 3000
pos_tot = neg_tot = 0.0
pos_nodrift = neg_nodrift = 0.0
per_s = []
for s in range(1, SMAX + 1):
    kc = math.ceil(s * ALPHA); kf = kc - 1
    ps = sum(expected(s, k)[0] for k in range(kc, kc + 60))
    ns = sum(expected(s, k)[0] for k in range(max(s, kf - 60), kf + 1))
    pos_tot += ps; neg_tot += ns
    pos_nodrift += expected(s, kc)[2]; neg_nodrift += expected(s, kf)[2] if kf >= s else 0
    per_s.append((s, kc, ps, ns, expected(s, kc)[1], expected(s, kc)[2]))
print("  sum over s <= %d of E[#positive cycles] = %.4f  (of which s=1,k=2 is exact: 1.0000)" % (SMAX, pos_tot))
print("  sum over s <= %d of E[#negative cycles] = %.4f  (of which s=1,k=1 and s=2,k=3 are exact: 2.0000; reality: 3 cycles, -1, -5, -17)" % (SMAX, neg_tot))
print("  the same sums WITHOUT the drift penalty (resonance factor 1/(s|1-3^s/2^k|) only, nearest k):  positive %.1f, negative %.1f"
      % (pos_nodrift, neg_nodrift))
for S_ in (30, 100, 300, 1000, 3000):
    print("    resonance-only positive sum up to s = %4d: %6.1f" % (S_, sum(t[5] for t in per_s[:S_])))
print("  -> the resonance factor alone does not converge (log^2 growth); the drift penalty kills it exponentially (2^-0.05k).")
print("\n  %5s %5s %12s %12s %12s %12s" % ("s", "k", "E[pos]", "E[neg]", "penalty", "resonance"))
for s, kc, ps, ns, pen, res in per_s[:20]:
    print("  %5d %5d %12.4g %12.4g %12.4g %12.4g" % (s, kc, ps, ns, pen, res))
print("  largest positive contributions for s > 20:")
for s, kc, ps, ns, pen, res in sorted(per_s[20:], key=lambda t: -t[2])[:6]:
    print("    s=%d k=%d  E[pos]=%.3g  penalty=%.3g  resonance=%.3g  (k/s=%.6f)" % (s, kc, ps, pen, res, kc / s))
print("  tail: sum of E[pos] over 100 < s <= %d = %.3g ; over 1000 < s <= %d = %.3g"
      % (SMAX, sum(t[2] for t in per_s if t[0] > 100), SMAX, sum(t[2] for t in per_s if t[0] > 1000)))

# ---------------------------------------------------------------- exact enumeration for small k
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 22
print("\n=== validation: exact enumeration of compositions, k <= %d ===" % KMAX)
print("  (every composition gives a rational cycle n_0 = Sigma/(2^k - 3^s) [Lagarias 1985]; count the integer ones)")


def enumerate_cycles(s, k):
    """return dict n0 -> multiplicity over compositions (k_0..k_{s-1}) of k into s positive parts."""
    D = 2 ** k - 3 ** s
    if D == 0:
        return {}
    found = {}
    pow3 = [3 ** j for j in range(s)]

    def rec(i, K, remaining, sigma):
        sigma += pow3[s - 1 - i] * (1 << K)
        if i == s - 1:
            if remaining >= 1 and sigma % D == 0:
                n0 = sigma // D
                found[n0] = found.get(n0, 0) + 1
            return
        for ki in range(1, remaining - (s - 1 - i) + 1):
            rec(i + 1, K + ki, remaining - ki, sigma)

    rec(0, 0, k, 0)
    return found


def cycle_of(n0):
    elems, n = [n0], n0
    while True:
        m = 3 * n + 1
        while m % 2 == 0:
            m //= 2
        n = m
        if n == n0:
            return elems
        elems.append(n)


tot_pred_pos = tot_pred_neg = 0.0
pos_cycles, neg_cycles = set(), set()
print("  %4s %4s %12s %8s %8s   %s" % ("s", "k", "2^k-3^s", "E[cyc]", "prim.", "primitive cycles (min element)   [repeats of shorter cycles]"))
for k in range(1, KMAX + 1):
    for s in range(1, k + 1):
        D = 2 ** k - 3 ** s
        if D == 0:
            continue
        E, _, _ = expected(s, k)
        if D > 0:
            tot_pred_pos += E
        else:
            tot_pred_neg += E
        found = enumerate_cycles(s, k)
        cyc = {}
        for n0 in found:
            el = cycle_of(n0); cyc[min(el)] = len(el)
        prim = sorted(m_ for m_, L in cyc.items() if L == s)
        reps = sorted(m_ for m_, L in cyc.items() if L != s)
        for m_ in prim:
            (pos_cycles if m_ > 0 else neg_cycles).add(m_)
        if prim or E > 0.1:
            print("  %4d %4d %12d %8.3f %8d   %-28s %s" % (s, k, D, E, len(prim), prim if prim else "-", ("repeats %s" % reps) if reps else ""))
print("  heuristic total over k <= %d: positive %.3f, negative %.3f ; exact primitive cycles: positive %s, negative %s"
      % (KMAX, tot_pred_pos, tot_pred_neg, sorted(pos_cycles), sorted(neg_cycles)))

# ---------------------------------------------------------------- figure
fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
ax = axes[0]
ax.hist(np.log10(Ps), bins=15, alpha=.6, label="59 split primes, theta6")
ax.axvline(math.log10(Pc), color="r", lw=2, label="{log2 3}: P = %.2f (pct %.0f)" % (Pc, 100 * rank))
ax.set_xlabel("log10 proximity  max_{q<=30} 1/(q^2 ||q theta||)"); ax.set_ylabel("primes"); ax.set_title("(a) Diophantine type of the rotation number"); ax.legend(fontsize=8)
ax = axes[1]
es = np.array([t[0] for t in per_s]); pens = np.array([t[4] for t in per_s]); ress = np.array([t[5] for t in per_s]); Es = np.array([t[2] for t in per_s])
ax.semilogy(es[:300], ress[:300], ".", ms=3, label="resonance factor 1/(s|1-3^s/2^k|)  (one-circle tongue)")
ax.semilogy(es[:300], pens[:300], "-", lw=1, label="drift penalty C(k-1,s-1)/2^k ~ 2^-%.3f k" % (1 - H))
ax.semilogy(es[:300], Es[:300], "r.", ms=4, label="E[#positive cycles(s)] = product")
ax.set_xlabel("s = odd steps in the would-be cycle (k = ceil(s log2 3))"); ax.set_ylim(1e-12, 1e3); ax.set_title("(c) why 3x+1 has one cycle"); ax.legend(fontsize=7, loc="lower left")
ax = axes[2]
terms6 = tongue_terms(THETA, R, kappa, c=6.0)
ee = np.arange(1, 301)
ax.loglog(ee, [terms6[e] for e in ee], ".", ms=3, label="transplanted tongue model, c=6 (total %.0f)" % sum(terms6.values()))
ax.loglog(es[:300], Es[:300] * 1, "r.", ms=3, label="Collatz heuristic E[pos](s) (total %.2f)" % pos_tot)
ax.set_xlabel("period (e or s)"); ax.set_ylabel("predicted cycles at this period"); ax.set_title("(b) zero-drift rotation vs 3x+1"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "diophantine_compare.png"), dpi=120)
print("\nwrote", os.path.join(OUT, "diophantine_compare.png"))
