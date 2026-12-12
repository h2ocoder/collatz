"""verify_bh_calibration_framing_extra3.py -- is the 'sub-Bernoulli' scatter of prime counts along lattice lines just the sieve?

extra2 found S = mean_lines (count - BH)^2 / var_Bern = 0.24 (67 lines, P < 1/3000 under independent Bernoulli(p_t),
p_t = C/log f(t)).  But the primes are 'sieve, then coin flip', and a sieved Cramer model with the same mean has a SMALLER
variance than the plain Bernoulli model: var_L = sum_{t: f(t) L-rough} q_L (1 - q_L) with q_L = p_t / s_L.  Here S is
re-measured against the sieved model's own variance for sieve levels L = 7, 30, 100, 300 (pool: integers <= 4e6 that are odd, = 1 mod 3 (the only residues the norm form
represents), with no prime factor <= L, primes kept; q_L(n) = window ratio of split primes to pool), per line and per norm range, together
with the ratio var_L / var_Bern.  If S_L ~ 1 at a moderate L, the regularity is the sieve, not an extra arithmetic effect.
"""
import os, sys, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hex_prime_angles import load_angles

HERE = os.path.dirname(os.path.abspath(__file__))
X = 4000000
P4, T4 = load_angles(X); PSET = set(P4.tolist())
rng = np.random.default_rng(13)


def small_primes(L):
    s = bytearray([1]) * (L + 1); s[0] = s[1] = 0
    for i in range(2, int(L ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(L + 1) if s[i]]


PRIMES_L = small_primes(20000)


def rho_poly(c2, c1, c0, l):
    if l <= 50 or c2 % l == 0: return sum((c2 * t * t + c1 * t + c0) % l == 0 for t in range(l))
    D = (c1 * c1 - 4 * c2 * c0) % l
    return 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)


def bh_const(c2, c1, c0):
    C = 1.0
    for l in PRIMES_L: C *= (1 - rho_poly(c2, c1, c0, l) / l) / (1 - 1 / l)
    return C


def pi_line(k):
    t = np.arange(1, int(math.sqrt(X / 3)) + 3, dtype=np.int64); n = 3 * t * t + 3 * k * t + k * k; ok = (n <= X) & (n > 3)
    return (3, 3 * k, k * k), n[ok]


def unit_line(k):
    a = np.arange(k + 1, int(math.sqrt(X)) + 3, dtype=np.int64); n = a * a - a * k + k * k; ok = (n <= X) & (n > 3)
    return (1, -k, k * k), n[ok]


def rough_pool(L):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for l in small_primes(L): s[2 * l::l] = False
    s[::2] = False; s[::3] = False
    s[np.arange(X + 1) % 3 != 1] = False   # the norm form only represents n = 1 (mod 3) when 3 does not divide n
    R = np.nonzero(s)[0]; R = R[R > 3]
    hq = np.maximum(200.0, 0.05 * R); lo = np.maximum(R - hq, 7.0); hi = np.minimum(R + hq, float(X))
    npr = np.searchsorted(P4, hi, "right") - np.searchsorted(P4, lo, "left"); nr = np.searchsorted(R, hi, "right") - np.searchsorted(R, lo, "left")
    Q = np.minimum(1.0, npr / np.maximum(nr, 1))
    return R, Q


LINES = []
for fam_name, fam, ks in (("pi", pi_line, [k for k in range(1, 41) if k % 3]), ("unit", unit_line, list(range(1, 41)))):
    for k in ks:
        coeffs, n = fam(k); C = bh_const(*coeffs); p = np.minimum(1.0, C / np.log(n.astype(float)))
        LINES.append(dict(name="%s%d" % (fam_name, k), n=n, p=p, BH=float(p.sum()), varB=float((p * (1 - p)).sum()), primes=sum(int(v) in PSET for v in n.tolist())))
nl = len(LINES)
zB = np.array([(L["primes"] - L["BH"]) / math.sqrt(L["varB"]) for L in LINES])
print("%d lines ; S vs naive Bernoulli-BH: %.3f" % (nl, np.mean(zB ** 2)))
RANGES = ((7, X + 1), (1e4, 1e5), (1e5, 1e6), (1e6, X + 1))
OUT = dict(S_naive=float(np.mean(zB ** 2)), by_L={})
print("%4s | %10s %10s | %-28s | %-24s | S by norm range (whole, [1e4,1e5), [1e5,1e6), [1e6,4e6))" % ("L", "pool", "sum q", "mean var_L/var_Bern [min,max]", "S_L  (model mean [5,95])"))
for L in (7, 30, 100, 300):
    R, Q = rough_pool(L)
    pos = {int(v): i for i, v in enumerate(R.tolist())}
    rows = []
    for Ln in LINES:
        idx = np.array([pos.get(int(v), -1) for v in Ln["n"].tolist()]); ok = idx >= 0
        q = Q[idx[ok]]; Ln["idx_%d" % L] = idx
        rows.append((float(q.sum()), float((q * (1 - q)).sum())))
    mean_L = np.array([r[0] for r in rows]); var_L = np.array([r[1] for r in rows])
    cnt = np.array([Ln["primes"] for Ln in LINES]); varB = np.array([Ln["varB"] for Ln in LINES])
    S_L = float(np.mean((cnt - mean_L) ** 2 / var_L))
    # model check: draws from the sieved model, S computed the same way
    Rm = 200; Sm = np.empty(Rm)
    for r in range(Rm):
        draw = rng.random(len(R)) < Q
        Sm[r] = np.mean([((int(draw[Ln["idx_%d" % L][Ln["idx_%d" % L] >= 0]].sum()) - mean_L[i]) ** 2 / var_L[i]) for i, Ln in enumerate(LINES)])
    # by norm range
    Sr = []
    for lo_n, hi_n in RANGES[1:]:
        zz = []
        for i, Ln in enumerate(LINES):
            sel = (Ln["n"] >= lo_n) & (Ln["n"] < hi_n)
            if sel.sum() < 30: continue
            idx = Ln["idx_%d" % L][sel]; ok = idx >= 0; q = Q[idx[ok]]
            c = sum(int(v) in PSET for v in Ln["n"][sel].tolist())
            zz.append((c - q.sum()) / math.sqrt((q * (1 - q)).sum()))
        Sr.append(float(np.mean(np.array(zz) ** 2)))
    ratio = var_L / varB
    print("%4d | %10d %10.0f | %.3f [%.3f, %.3f]         | %.3f  (%.3f [%.3f, %.3f]) | %.3f  %.3f  %.3f  %.3f" % (
        L, len(R), Q.sum(), ratio.mean(), ratio.min(), ratio.max(), S_L, Sm.mean(), *np.percentile(Sm, [5, 95]), S_L, *Sr))
    OUT["by_L"][L] = dict(pool=int(len(R)), sum_q=float(Q.sum()), var_ratio_mean=float(ratio.mean()), S=S_L, S_model=[float(Sm.mean()), *map(float, np.percentile(Sm, [5, 95]))], S_by_range=Sr,
                          mean_minus_BH=float(np.mean(mean_L - np.array([Ln["BH"] for Ln in LINES]))))
    print("       mean over lines of (sum q_L - BH) = %+.2f  (the sieved model's mean vs Bateman-Horn)" % OUT["by_L"][L]["mean_minus_BH"])
json.dump(OUT, open(os.path.join(HERE, "verify_bh_calibration_framing_extra3.json"), "w"), indent=1)
