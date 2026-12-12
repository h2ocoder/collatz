"""verify_bh_calibration_framing.py -- skeptical re-check (framing / novelty lens) of the probe claim

    'Calibration of the lattice null by Bateman-Horn: the {2,3} sieve reproduces the prime density on the
     innermost line families to a few percent, and the primes follow Bateman-Horn'
    (hex_prime_regularity2.py section G1; hex_prime_regularity2_diag.py), status claimed: established;
    novelty claimed: 'defines the right null for primes vs random placement on the hex lattice'.

Everything at norm <= 4e6 with the cached split-prime set hex_prime_angles_4000000.npz (141448 primes).

(A) Reproduce 290 / 302 / 293 (3t^2+3t+1) and 343 / 349 / 330 (a^2-a+1) from scratch by POLYNOMIAL
    enumeration instead of angle selection; split by norm range; state the Poisson resolution (sqrt of the
    count), which is the real precision of 'the primes follow Bateman-Horn' at this sample size.

(B) Structural account.  Every lattice line parallel to a unit or pi direction has discriminant -3 m^2 (m = its
    index = |a-2b| for pi-lines, b or a-b for unit lines).  Its Bateman-Horn constant factorises as
        C(f) = C_gen * F_23(f) * R_5(f),   C_gen = 3 sqrt3 / pi = 1/L(1, chi_-3) = 1.654,
    with F_23 the {2,3} local factor and R_5 = prod_{l>=5} (1 - rho_f(l)/l) / (1 - frac_gen(l)).  The CR null's
    pool is the {2,3}-sieved lattice and every pool point gets the generic density, so STRUCTURALLY
        CR / BH = 1.01 / R_5(f)             (1.01 = the fudge factor in cramer_build).
    For m with no prime factor >= 5, R_5 is the universal 'disc -3' product (~1.013), so CR/BH ~ 0.997 -- the
    calibration is an arithmetic identity, not an empirical finding.  When an inert l >= 5 divides m the line has
    rho(l) = 1 instead of 0, R_5 drops by (1-1/l)/(1) relative... (computed exactly below); when a split l >= 5
    divides m, rho(l) = 1 instead of 2.  Predicted CR/BH: 5|m +25%, 7|m -17%, 11|m +10%, 13|m -9%.

(C) Test of (B): primes vs BH vs CR on the pi-lines k and unit-lines b for k, b in {1,2,4,5,7,8,10,11,13,14};
    then the same decomposition of the folded-angle bin [0.006, 0.008) where the main run saw primes 607 vs
    CR 565 (z = +1.9); then a refined null CR_L (pool sieved by all primes <= L) to see whether the refinement
    moves the expected running mean of the resonance count c(theta6) -- the statistic the null was built for.

Outputs: printed numbers, verify_bh_calibration_framing.json, verify_bh_calibration_framing.png.
"""
import os, sys, json, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of, theta6_from_rep
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
X = 4000000
rng = np.random.default_rng(31)
t0 = time.time()
OUT = {}

P4, T4 = load_angles(X); N4 = len(P4)
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real)
C4 = c_of(T4, grid, cg)
PSET = set(P4.tolist())
print("split primes <= %d: %d ; c0 = %.2f" % (X, N4, c0))


def fold(t):
    return np.minimum(t, 1 - t)


# ------------------------------------------------------------------ lattice sector and pools
def lattice_sector(Xmax):
    amax = math.isqrt(4 * Xmax // 3) + 2; As = []; Bs = []
    for a in range(1, amax + 1):
        b = np.arange(0, a, dtype=np.int64); n = a * a - a * b + b * b; ok = n <= Xmax
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A - A * B + B * B
    o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]


LA, LB, LN = lattice_sector(X)
LT = theta6_from_rep(LA, LB); LPHI = fold(LT)
cop6 = (LN % 2 == 1) & (LN % 3 != 0) & (LN > 3)
pool_CR = cop6 & (LB > 0)
print("sector points <= 4e6: %d ; CR pool (coprime to 6, off the rays): %d" % (len(LN), pool_CR.sum()))


def small_primes(L):
    s = bytearray([1]) * (L + 1); s[0] = s[1] = 0
    for i in range(2, int(L ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(L + 1) if s[i]]


def pool_L(L):
    """CR pool additionally sieved by every prime 5 <= l <= L (a point whose norm equals l is kept: it is prime)."""
    m = pool_CR.copy()
    for l in small_primes(L):
        if l < 5: continue
        m &= ~((LN % l == 0) & (LN != l))
    return m


def make_q(mask, fudge=1.01):
    """q(n) for every norm: window-ratio of split primes to pool points, as in hex_prime_regularity2.cramer_build."""
    SN = LN[mask]
    def q_of(n):
        n = np.asarray(n, dtype=np.float64)
        hq = np.maximum(200.0, 0.05 * n); lo = np.maximum(n - hq, 7.0); hi = np.minimum(n + hq, float(X))
        npr = np.searchsorted(P4, hi, "right") - np.searchsorted(P4, lo, "left")
        nS = np.searchsorted(SN, hi, "right") - np.searchsorted(SN, lo, "left")
        return np.minimum(1.0, fudge * npr / np.maximum(nS, 1))
    return q_of


q_CR = make_q(pool_CR)
Q_CR = q_CR(LN[pool_CR])
print("CR: sum q over pool = %.0f (N4 = %d) ; q at n ~ 1e3, 1e4, 1e5, 1e6: %s   [%.0f s]" % (
    Q_CR.sum(), N4, ", ".join("%.3f" % np.median(Q_CR[(LN[pool_CR] > 0.9 * x) & (LN[pool_CR] < 1.1 * x)]) for x in (1e3, 1e4, 1e5, 1e6)), time.time() - t0))

# ------------------------------------------------------------------ Bateman-Horn machinery
PR_L = 20000
PRIMES_L = small_primes(PR_L)


def rho_poly(c2, c1, c0, l):
    if l <= 50 or c2 % l == 0:
        return sum((c2 * t * t + c1 * t + c0) % l == 0 for t in range(l))
    D = (c1 * c1 - 4 * c2 * c0) % l
    return 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)


def frac_gen(l):
    """fraction of residue pairs (a,b) mod l with l | a^2 - ab + b^2"""
    if l == 3: return 1 / 3
    return (2 * l - 1) / (l * l) if l % 3 == 1 else 1 / (l * l)


def bh_decomp(c2, c1, c0):
    """returns C(f) (truncated Euler product), the {2,3} factor relative to the generic point, R_5, and the generic
    constant truncated at the same L (so that C_gen * F23 * R5 reproduces C(f) exactly)."""
    C = 1.0; Cg = 1.0; F23 = 1.0; R5 = 1.0
    for l in PRIMES_L:
        r = rho_poly(c2, c1, c0, l); fl = frac_gen(l)
        C *= (1 - r / l) / (1 - 1 / l); Cg *= (1 - fl) / (1 - 1 / l)
        if l <= 3: F23 *= (1 - r / l) / (1 - fl)
        else: R5 *= (1 - r / l) / (1 - fl)
    return C, Cg, F23, R5


C_GEN = 3 * math.sqrt(3) / math.pi
Cf, Cg, F23, R5 = bh_decomp(3, 3, 1)
print("\n(B) Euler products truncated at l <= %d: generic constant %.4f (exact 3sqrt3/pi = %.4f) ; disc -3 'R_5' = %.4f" % (PR_L, Cg, C_GEN, R5))

# ------------------------------------------------------------------ line families
def pi_line(k):
    """points (2t+k, t+k) and (2t+k, t), t >= 1; norm 3t^2 + 3kt + k^2"""
    t = np.arange(1, int(math.sqrt(X / 3)) + 3, dtype=np.int64); n = 3 * t * t + 3 * k * t + k * k; ok = (n <= X) & (n > 3)
    t = t[ok]; n = n[ok]
    pts = [(2 * t + k, t + k), (2 * t + k, t)]
    return (3, 3 * k, k * k), t, n, pts


def unit_line(k):
    """points (a, k) and (a, a-k), a >= k+1; norm a^2 - ak + k^2"""
    a = np.arange(k + 1, int(math.sqrt(X)) + 3, dtype=np.int64); n = a * a - a * k + k * k; ok = (n <= X) & (n > 3)
    a = a[ok]; n = n[ok]
    pts = [(a, np.full_like(a, k)), (a, a - k)]
    return (1, -k, k * k), a, n, pts


def in_pool(a, b, mask_fn):
    n = a * a - a * b + b * b
    return mask_fn(n, b)


def mask_CR(n, b):
    return (n % 2 == 1) & (n % 3 != 0) & (n > 3) & (b > 0)


def mask_L(L):
    pl = [l for l in small_primes(L) if l >= 5]
    def f(n, b):
        m = mask_CR(n, b)
        for l in pl: m &= ~((n % l == 0) & (n != l))
        return m
    return f


def line_table(coeffs, tt, n, pts, q_fn, maskfn, bins=None):
    """primes = #t with f(t) a split prime; BH = sum_t C/log f(t); CR = sum over the two mirror points in the pool of q(n).
    bins: optional list of (lo, hi) norm ranges."""
    C, Cg, F23, R5 = bh_decomp(*coeffs)
    isp = np.array([int(v) in PSET for v in n.tolist()])
    bh_t = C / np.log(n.astype(float))
    cr_t = np.zeros(len(n))
    for (a, b) in pts:
        m = maskfn(a * a - a * b + b * b, b); cr_t[m] += q_fn(n[m])
    res = dict(C=C, F23=F23, R5=R5, pred_CR_over_BH=1.01 / R5, primes=int(isp.sum()), BH=float(bh_t.sum()), CR=float(cr_t.sum()),
               poisson_sd=float(math.sqrt(bh_t.sum())))
    if bins:
        res["by_norm"] = []
        for lo, hi in bins:
            s = (n >= lo) & (n < hi)
            res["by_norm"].append(dict(lo=lo, hi=hi, primes=int(isp[s].sum()), BH=float(bh_t[s].sum()), CR=float(cr_t[s].sum())))
    return res, isp, bh_t, cr_t


# ------------------------------------------------------------------ (A) the two innermost lines
print("\n(A) innermost lines, polynomial enumeration, norm <= 4e6")
BINS = [(7, 1e3), (1e3, 1e4), (1e4, 1e5), (1e5, 1e6), (1e6, X + 1)]
A_res = {}
for name, fam in (("3t^2+3t+1 (pi-line k=1)", pi_line(1)), ("a^2-a+1 (unit-line b=1)", unit_line(1))):
    coeffs, tt, n, pts = fam
    r, isp, bh_t, cr_t = line_table(coeffs, tt, n, pts, q_CR, mask_CR, BINS)
    A_res[name] = r
    print("  %-26s C = %.4f = C_gen x F23 %.4f x R5 %.4f ; primes %d ; BH %.1f (Poisson sd %.1f -> %.1f%%) ; CR %.1f ; CR/BH %.3f (structural %.3f) ; primes/BH %.3f (%+.1f sd)" % (
        name, r["C"], r["F23"], r["R5"], r["primes"], r["BH"], r["poisson_sd"], 100 * r["poisson_sd"] / r["BH"], r["CR"], r["CR"] / r["BH"], r["pred_CR_over_BH"], r["primes"] / r["BH"], (r["primes"] - r["BH"]) / r["poisson_sd"]))
    for row in r["by_norm"]:
        print("      norm [%8.0f, %8.0f): primes %4d  BH %6.1f  CR %6.1f  CR/BH %.3f" % (row["lo"], row["hi"], row["primes"], row["BH"], row["CR"], row["CR"] / max(row["BH"], 1e-9)))
    s = n >= 1e4
    print("      restricted to norm >= 1e4: primes %d, BH %.1f, CR %.1f, CR/BH %.3f, primes/BH %.3f" % (isp[s].sum(), bh_t[s].sum(), cr_t[s].sum(), cr_t[s].sum() / bh_t[s].sum(), isp[s].sum() / bh_t[s].sum()))
OUT["A_innermost"] = A_res

# ------------------------------------------------------------------ (C1) lines with index divisible by a prime >= 5
print("\n(C1) lines by index m: primes vs Bateman-Horn vs CR ({2,3}-sieve) vs CR_30 and CR_100 (sieved to 30 / 100)")
q_30 = make_q(pool_L(30)); q_100 = make_q(pool_L(100))
m30, m100 = mask_L(30), mask_L(100)
print("  pool sizes: CR %d ; CR_30 %d ; CR_100 %d ; sum q: CR %.0f, CR_30 %.0f, CR_100 %.0f" % (
    pool_CR.sum(), pool_L(30).sum(), pool_L(100).sum(), Q_CR.sum(), q_30(LN[pool_L(30)]).sum(), q_100(LN[pool_L(100)]).sum()))
print("  %-10s %4s %7s %6s %8s %8s | %7s %7s %7s | %6s %6s %6s %6s" % ("family", "m", "primes", "BH", "sd(BH)", "primes/BH", "CR", "CR_30", "CR_100", "CR/BH", "pred", "C30/BH", "C100/BH"))
C1 = []
for fam_name, fam in (("pi-line", pi_line), ("unit-line", unit_line)):
    for k in (1, 2, 4, 5, 7, 8, 10, 11, 13, 14, 25, 35):
        coeffs, tt, n, pts = fam(k)
        if len(n) == 0: continue
        r, isp, bh_t, cr_t = line_table(coeffs, tt, n, pts, q_CR, mask_CR)
        r30, _, _, cr30 = line_table(coeffs, tt, n, pts, q_30, m30)
        r100, _, _, cr100 = line_table(coeffs, tt, n, pts, q_100, m100)
        row = dict(family=fam_name, m=k, coeffs=coeffs, **{kk: r[kk] for kk in ("C", "F23", "R5", "pred_CR_over_BH", "primes", "BH", "CR", "poisson_sd")}, CR30=r30["CR"], CR100=r100["CR"])
        C1.append(row)
        print("  %-10s %4d %7d %6.1f %8.1f %8.3f | %7.1f %7.1f %7.1f | %6.3f %6.3f %6.3f %6.3f" % (
            fam_name, k, r["primes"], r["BH"], r["poisson_sd"], r["primes"] / r["BH"], r["CR"], r30["CR"], r100["CR"], r["CR"] / r["BH"], r["pred_CR_over_BH"], r30["CR"] / r["BH"], r100["CR"] / r["BH"]))
OUT["C1_lines"] = C1
# aggregate: lines whose index has a prime factor >= 5 vs the rest
def has_big(m): return any(m % l == 0 for l in (5, 7, 11, 13))
for lab, sel in (("index {2,3}-smooth", [r for r in C1 if not has_big(r["m"])]), ("index with a prime factor >= 5", [r for r in C1 if has_big(r["m"])])):
    sp = sum(r["primes"] for r in sel); sb = sum(r["BH"] for r in sel); sc = sum(r["CR"] for r in sel); s30 = sum(r["CR30"] for r in sel); s100 = sum(r["CR100"] for r in sel)
    # chi^2 of primes against each null (Poisson)
    chi = {nm: float(sum((r["primes"] - r[key]) ** 2 / max(r[key], 1) for r in sel)) for nm, key in (("BH", "BH"), ("CR", "CR"), ("CR30", "CR30"), ("CR100", "CR100"))}
    print("  %-32s (%2d lines): primes %5d ; BH %7.1f ; CR %7.1f (%.3f of BH) ; CR_30 %7.1f (%.3f) ; CR_100 %7.1f (%.3f) ; chi2(primes|null)/lines: BH %.2f CR %.2f CR30 %.2f CR100 %.2f" % (
        lab, len(sel), sp, sb, sc, sc / sb, s30, s30 / sb, s100, s100 / sb, chi["BH"] / len(sel), chi["CR"] / len(sel), chi["CR30"] / len(sel), chi["CR100"] / len(sel)))
    OUT["C1_aggregate_" + lab.replace(" ", "_")] = dict(lines=len(sel), primes=sp, BH=sb, CR=sc, CR30=s30, CR100=s100, chi2_per_line=chi)

# ------------------------------------------------------------------ (C2) the bin [0.006, 0.008) by line
print("\n(C2) folded-angle bin [0.006, 0.008) at norm <= 4e6 (main run: primes 607, CR 565 [521, 596], z = +1.9) decomposed by nearest-ray line")
def line_label(a, b):
    """nearest ray by angle: 0-15 deg -> unit line index b ; 15-45 -> pi line |a-2b| ; 45-60 -> unit line a-b"""
    ang = np.degrees(np.arctan2(b * math.sqrt(3) / 2, a - b / 2))
    typ = np.where(ang < 15, 0, np.where(ang < 45, 1, 2))
    idx = np.where(typ == 0, b, np.where(typ == 1, np.abs(a - 2 * b), a - b))
    return typ, idx
def bin_decomp(lo, hi, label):
    sel = (LPHI >= lo) & (LPHI < hi) & (LN > 3)
    a, b, n = LA[sel], LB[sel], LN[sel]
    typ, idx = line_label(a, b)
    isp = np.array([int(v) in PSET for v in n.tolist()])
    inCR = pool_CR[sel]; in30 = pool_L(30)[sel]; in100 = pool_L(100)[sel]
    qcr = np.where(inCR, q_CR(n), 0.0); q30v = np.where(in30, q_30(n), 0.0); q100v = np.where(in100, q_100(n), 0.0)
    rows = []
    keys = sorted(set(zip(typ.tolist(), idx.tolist())))
    print("  %s: points %d ; primes (points/2) %.0f ; CR sum q %.1f ; CR_30 %.1f ; CR_100 %.1f" % (label, sel.sum(), isp.sum() / 2, qcr.sum(), q30v.sum(), q100v.sum()))
    print("    %-18s %6s %7s %7s %7s %7s %7s" % ("line", "pts", "primes", "BH", "CR", "CR_30", "CR_100"))
    tot_bh = 0.0
    for (ty, m) in keys:
        s = (typ == ty) & (idx == m)
        if s.sum() < 2: continue
        # BH for these points: C_line / log n per t (one t = two mirror points, so /2 per point)
        if ty == 1: coeffs = (3, 3 * m, m * m)
        else: coeffs = (1, -m, m * m)
        Cl = bh_decomp(*coeffs)[0]
        bh = float(np.sum(Cl / np.log(n[s].astype(float))) / 2); tot_bh += bh
        nm = ("pi k=%d" % m) if ty == 1 else ("unit b=%d" % m)
        rows.append(dict(line=nm, m=int(m), pts=int(s.sum()), primes=float(isp[s].sum() / 2), BH=bh, CR=float(qcr[s].sum()), CR30=float(q30v[s].sum()), CR100=float(q100v[s].sum())))
        if s.sum() >= 20: print("    %-18s %6d %7.0f %7.1f %7.1f %7.1f %7.1f" % (nm, s.sum(), isp[s].sum() / 2, bh, qcr[s].sum(), q30v[s].sum(), q100v[s].sum()))
    print("    %-18s %6d %7.0f %7.1f %7.1f %7.1f %7.1f" % ("total", sel.sum(), isp.sum() / 2, tot_bh, qcr.sum(), q30v.sum(), q100v.sum()))
    return dict(label=label, points=int(sel.sum()), primes=float(isp.sum() / 2), BH=tot_bh, CR=float(qcr.sum()), CR30=float(q30v.sum()), CR100=float(q100v.sum()), lines=rows)
OUT["C2_bins"] = [bin_decomp(0.006, 0.008, "bin [0.006,0.008)"), bin_decomp(0.000, 0.002, "bin [0.000,0.002)"), bin_decomp(0.002, 0.004, "bin [0.002,0.004)"), bin_decomp(0.004, 0.006, "bin [0.004,0.006)")]

# ------------------------------------------------------------------ (C3) does the refinement move the expected running mean of c?
print("\n(C3) expected running mean of c - c0 under the nulls (deterministic: sum q c / sum q over pool points with norm <= x) vs primes")
def expected_running(mask, q_fn):
    n = LN[mask]; q = q_fn(n); c = c_of(LT[mask], grid, cg)
    cq = np.cumsum(q * c); sq = np.cumsum(q)
    return n, cq, sq
checkpoints = [59, 200, 500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448]
runs = {"CR": expected_running(pool_CR, q_CR), "CR_30": expected_running(pool_L(30), q_30), "CR_100": expected_running(pool_L(100), q_100)}
# Bernoulli replicates for CR_100 (band), truncated to N4 points like the main run
def replicate_means(mask, q_fn, R=40):
    n = LN[mask]; q = q_fn(n); c = c_of(LT[mask], grid, cg); outm = np.empty((R, len(checkpoints)))
    for r in range(R):
        idx = np.nonzero(rng.random(len(n)) < q)[0][:N4]; cs = np.cumsum(c[idx])
        outm[r] = [cs[k - 1] / k for k in checkpoints]
    return outm
rep100 = replicate_means(pool_L(100), q_100); repCR = replicate_means(pool_CR, q_CR)
runp = np.cumsum(C4) / np.arange(1, N4 + 1)
print("  %7s %9s | %7s | %8s %8s %8s | %-22s | %-22s" % ("N", "x", "primes", "E[CR]", "E[CR_30]", "E[CR_100]", "CR reps mean [5,95]", "CR_100 reps mean [5,95]"))
C3 = []
for j, k in enumerate(checkpoints):
    x = P4[k - 1]; row = dict(N=k, x=int(x), primes=float(runp[k - 1] - c0))
    for nm, (n, cq, sq) in runs.items():
        i = np.searchsorted(n, x, "right") - 1; row["E_" + nm] = float(cq[i] / sq[i] - c0)
    row["CR_reps"] = [float(v) for v in (repCR[:, j].mean() - c0, *np.percentile(repCR[:, j] - c0, [5, 95]))]
    row["CR100_reps"] = [float(v) for v in (rep100[:, j].mean() - c0, *np.percentile(rep100[:, j] - c0, [5, 95]))]
    C3.append(row)
    print("  %7d %9d | %+7.1f | %+8.1f %+8.1f %+8.1f | %+6.1f [%+6.1f,%+6.1f] | %+6.1f [%+6.1f,%+6.1f]" % (
        k, x, row["primes"], row["E_CR"], row["E_CR_30"], row["E_CR_100"], *row["CR_reps"], *row["CR100_reps"]))
OUT["C3_running_mean"] = C3
# static angle density near 0 for the three nulls vs primes (fine bins), N4 set
fb = np.arange(0, 0.0201, 0.002)
hp = np.histogram(fold(T4), fb)[0]
dens = {}
for nm, mask, qf in (("CR", pool_CR, q_CR), ("CR_30", pool_L(30), q_30), ("CR_100", pool_L(100), q_100)):
    ph = LPHI[mask]; q = qf(LN[mask]); dens[nm] = np.histogram(ph, fb, weights=q)[0]
print("  folded-angle density near 0 (expected counts sum q per bin) vs primes:")
print("    %-14s %7s %8s %8s %8s" % ("bin", "primes", "E[CR]", "E[CR_30]", "E[CR_100]"))
for i in range(len(fb) - 1):
    print("    [%.3f,%.3f) %7d %8.1f %8.1f %8.1f" % (fb[i], fb[i + 1], hp[i], dens["CR"][i], dens["CR_30"][i], dens["CR_100"][i]))
chi = {nm: float(np.sum((hp - d) ** 2 / d)) for nm, d in dens.items()}
print("    chi2 over the 10 bins (Poisson): " + ", ".join("%s %.1f" % kv for kv in chi.items()))
OUT["C3_density_near0"] = dict(bins=[float(v) for v in fb], primes=[int(v) for v in hp], **{nm: [float(v) for v in d] for nm, d in dens.items()}, chi2=chi)

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
rows = [r for r in C1 if r["BH"] > 20]
xs = np.arange(len(rows)); lab = ["%s%d" % ("π" if r["family"] == "pi-line" else "u", r["m"]) for r in rows]
ax[0].bar(xs - 0.3, [r["CR"] / r["BH"] for r in rows], 0.2, label="CR ({2,3} sieve) / BH", color="#eb6834")
ax[0].bar(xs - 0.1, [r["pred_CR_over_BH"] for r in rows], 0.2, label="structural 1.01/R₅", color="#eda100")
ax[0].bar(xs + 0.1, [r["CR100"] / r["BH"] for r in rows], 0.2, label="CR₁₀₀ / BH", color="#1baf7a")
ax[0].errorbar(xs + 0.3, [r["primes"] / r["BH"] for r in rows], yerr=[r["poisson_sd"] / r["BH"] for r in rows], fmt="k.", label="primes / BH ± Poisson")
ax[0].axhline(1, color="gray", lw=0.6); ax[0].set_xticks(xs); ax[0].set_xticklabels(lab, rotation=60, fontsize=7); ax[0].legend(fontsize=7); ax[0].set_title("line families: null / Bateman-Horn")
ax[1].plot(fb[:-1] + 0.001, hp, "k.-", label="primes"); ax[1].plot(fb[:-1] + 0.001, dens["CR"], "-", color="#eb6834", label="E[CR]"); ax[1].plot(fb[:-1] + 0.001, dens["CR_100"], "-", color="#1baf7a", label="E[CR₁₀₀]")
ax[1].set_xlabel("folded angle φ₆"); ax[1].set_ylabel("count per 0.002 bin"); ax[1].legend(fontsize=8); ax[1].set_title("angle density near 0, N = %d" % N4)
Ns = [r["N"] for r in C3]
ax[2].plot(Ns, [r["primes"] for r in C3], "k.-", label="primes"); ax[2].plot(Ns, [r["E_CR"] for r in C3], "-", color="#eb6834", label="E[CR]"); ax[2].plot(Ns, [r["E_CR_100"] for r in C3], "-", color="#1baf7a", label="E[CR₁₀₀]")
ax[2].fill_between(Ns, [r["CR100_reps"][1] for r in C3], [r["CR100_reps"][2] for r in C3], color="#1baf7a", alpha=0.15, label="CR₁₀₀ replicates 90%")
ax[2].set_xscale("log"); ax[2].axhline(0, color="gray", lw=0.6); ax[2].set_xlabel("N"); ax[2].set_ylabel("running mean of c − c₀"); ax[2].legend(fontsize=8); ax[2].set_title("does sieving beyond {2,3} move the null?")
plt.tight_layout(); plt.savefig(os.path.join(HERE, "verify_bh_calibration_framing.png"), dpi=120)
with open(os.path.join(HERE, "verify_bh_calibration_framing.json"), "w") as f: json.dump(OUT, f, indent=1, default=float)
print("\nwrote verify_bh_calibration_framing.png / .json   [%.0f s]" % (time.time() - t0))
