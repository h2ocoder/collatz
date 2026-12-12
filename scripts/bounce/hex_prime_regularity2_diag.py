"""hex_prime_regularity2_diag.py -- two checks on the Cramer-on-sieved-lattice null (CR) of hex_prime_regularity2.py.

(1) The innermost angular bin phi6 < 0.002 at norm <= 4e6: primes 483 vs CR 567 +- 21 in the main run.  Here the
    bin is decomposed by lattice line (phi6 * sqrt(p) identifies the line: 0.955k for the pi-ray lines
    3t^2 + 3kt + k^2, 1.654b for the unit-ray lines a^2 - ab + b^2), for primes, for the CR expectation
    sum q(n) over pool points, for a direct Bernoulli draw, and for Bateman-Horn.  Also the CR mean count of the
    bin from fresh replicates, to see whether the 567 is reproducible or a sampling artefact of the main run.
(2) Nearest-neighbour spacing and small-L number variance with CR de-duplicated (one point per folded angle), so
    that mirror pairs and non-primitive multiples -- which the Cramer model can include together but a prime set
    never contains -- do not create spurious zero spacings.
"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hex_prime_angles import load_angles, theta6_from_rep

HERE = os.path.dirname(os.path.abspath(__file__)); rng = np.random.default_rng(7)
P4, T4 = load_angles(4000000); N4 = len(P4); PHI4 = np.minimum(T4, 1 - T4)
P, T = load_angles(400000); N = len(P); PHI = np.minimum(T, 1 - T)

def lattice_sector(X):
    amax = math.isqrt(4 * X // 3) + 2; As = []; Bs = []
    for a in range(1, amax + 1):
        b = np.arange(0, a, dtype=np.int64); n = a * a - a * b + b * b; ok = n <= X
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A - A * B + B * B
    o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]
LA, LB, LN = lattice_sector(4000000); LT = theta6_from_rep(LA, LB); LPHI = np.minimum(LT, 1 - LT)
m = (LN % 2 == 1) & (LN % 3 != 0) & (LN > 3)
SN, SPHI, SA, SB = LN[m], LPHI[m], LA[m], LB[m]
hq = np.maximum(200.0, 0.05 * SN); lo_n = np.maximum(SN - hq, 7.0); hi_n = np.minimum(SN + hq, 4000000.0)
npr = np.searchsorted(P4, hi_n, "right") - np.searchsorted(P4, lo_n, "left"); nS = np.searchsorted(SN, hi_n, "right") - np.searchsorted(SN, lo_n, "left")
Q = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
print("pool %d S23 points; sum q = %.0f ; N4 = %d" % (len(SN), Q.sum(), N4))

# ---- (1) the bin phi6 < 0.002
EPS = 0.002
binP = PHI4 < EPS; binS = SPHI < EPS
print("\n(1) bin phi6 < %.3f: primes %d ; CR expectation sum q = %.1f over %d pool points ; pool points by norm: <2.3e5: %d" % (
    EPS, binP.sum(), Q[binS].sum(), binS.sum(), (binS & (SN < 2.3e5)).sum()))
draws = np.array([np.sum((rng.random(len(SN)) < Q) & binS) for _ in range(200)])
print("    direct Bernoulli draws of the bin count: mean %.1f, sd %.1f (200 reps)" % (draws.mean(), draws.std()))
# by line id = phi6*sqrt(n) rounded; pi-lines at 0.955k, unit lines at 1.654b
def line_id(phi, n):
    x = phi * np.sqrt(n.astype(float)); k = np.rint(x / 0.95493); b = np.rint(x / 1.65399)
    isk = np.abs(x - 0.95493 * k) < 0.03; isb = np.abs(x - 1.65399 * b) < 0.03
    out = np.where(isk, 1000 + k, np.where(isb, 2000 + b, -1)).astype(int); return out, x
lidP, xP = line_id(PHI4[binP], P4[binP]); lidS, xS = line_id(SPHI[binS], SN[binS])
print("    %-14s %7s %9s %9s %9s" % ("line", "primes", "CR sum q", "pool pts", "BH"))
def bh_constant(c2, c1, c0, lmax=5000):
    C = 1.0; sieve = bytearray([1]) * (lmax + 1); sieve[0] = sieve[1] = 0
    for i in range(2, int(lmax ** .5) + 1):
        if sieve[i]: sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    for l in range(2, lmax + 1):
        if not sieve[l]: continue
        if l <= 50: rho = sum((c2 * t * t + c1 * t + c0) % l == 0 for t in range(l))
        else:
            D = (c1 * c1 - 4 * c2 * c0) % l; rho = 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)
        C *= (1 - rho / l) / (1 - 1 / l)
    return C
tot_bh = 0.0
for lid in sorted(set(lidP.tolist()) | set(lidS.tolist())):
    sp = int(np.sum(lidP == lid)); sq = float(Q[binS][lidS == lid].sum()); npts = int(np.sum(lidS == lid))
    # BH: sum over the line's norms n (one per t) in the bin of C/log n  -- enumerate the family directly
    bh = float("nan")
    if lid >= 2000:
        b = lid - 2000; a = np.arange(b + 1, 2100); n = a * a - a * b + b * b; sel = (n <= 4000000) & (np.minimum(1.65399 * b / np.sqrt(n), 1) < EPS)
        C = bh_constant(1, -b, b * b); bh = float(np.sum(C / np.log(n[sel])))
        # (for even b the norm is even for even a: BH constant already accounts via rho(2))
    elif lid >= 1000:
        k = lid - 1000; t = np.arange(0, 1300); n = 3 * t * t + 3 * k * t + k * k; sel = (n <= 4000000) & (0.95493 * k / np.sqrt(np.maximum(n, 1)) < EPS) & (n > 3)
        C = bh_constant(3, 3 * k, k * k); bh = float(np.sum(C / np.log(n[sel])))
    if not np.isnan(bh): tot_bh += bh
    name = ("pi-line k=%d" % (lid - 1000)) if 1000 <= lid < 2000 else (("unit-line b=%d" % (lid - 2000)) if lid >= 2000 else "unidentified")
    print("    %-14s %7d %9.1f %9d %9.1f" % (name, sp, sq, npts, bh))
print("    %-14s %7d %9.1f %9d %9.1f" % ("total", binP.sum(), Q[binS].sum(), binS.sum(), tot_bh))
# where do unidentified pool points sit?
un = lidS == -1
if un.any(): print("    unidentified pool points: %d, phi6*sqrt(n) values (first 10): %s ; norms (first 5): %s ; (a,b): %s" % (un.sum(), np.round(xS[un][:10], 3).tolist(), SN[binS][un][:5].tolist(), list(zip(SA[binS][un][:5].tolist(), SB[binS][un][:5].tolist()))))
# the same decomposition for the 4e5 set with the analogous bin phi6 < 0.005
EPS5 = 0.005; bP = PHI < EPS5; bS = (SPHI < EPS5) & (SN <= 400000)
print("    [4e5 set] bin phi6 < %.3f: primes %d ; CR sum q = %.1f ; draws mean %.1f" % (EPS5, bP.sum(), Q[bS].sum(), np.mean([np.sum((rng.random(len(SN)) < Q) & bS) for _ in range(100)])))

# ---- (2) de-duplicated CR for spacing and small-L number variance (4e5 set: first N points of each replicate)
def spacings(phi): s = np.sort(phi); return np.diff(s) * len(phi) / 0.5
def number_variance(phi, L, nwin=4000):
    s = np.sort(phi); w = L / (2 * len(phi)); starts = np.linspace(0, 0.5 - w, nwin)
    return float((np.searchsorted(s, starts + w) - np.searchsorted(s, starts)).var())
fr, nv = [], {5: [], 20: [], 100: []}
dup_frac = []
for r in range(40):
    idx = np.nonzero(rng.random(len(SN)) < Q)[0][:N]; ph = SPHI[idx]
    u = np.unique(ph); dup_frac.append(1 - len(u) / len(ph))
    fr.append(np.mean(spacings(u) < 0.1))
    for L in nv: nv[L].append(number_variance(u, L))
print("\n(2) CR de-duplicated (first %d points): duplicate fraction %.3f ; frac(s < 0.1): primes %.4f, CR-dedup [%.4f, %.4f]" % (N, np.mean(dup_frac), np.mean(spacings(PHI) < 0.1), *np.percentile(fr, [5, 95])))
for L in nv: print("    number variance L=%3d: primes %.2f ; CR-dedup %.2f [%.2f, %.2f]" % (L, number_variance(PHI, L), np.mean(nv[L]), *np.percentile(nv[L], [5, 95])))
