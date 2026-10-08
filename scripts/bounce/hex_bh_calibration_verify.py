"""hex_bh_calibration_verify.py -- skeptical re-check of the claim (hex_prime_regularity2.py, G1 section + diag):

    "Calibration of the lattice null by Bateman-Horn: the {2,3} sieve reproduces the prime density on the
     innermost line families to a few percent, and the primes follow Bateman-Horn."
    Evidence quoted: 3t^2+3t+1: primes <= 4e6 on the line 290, BH 302, CR 293; a^2-a+1: 343 / 349 / 330;
    S23 236/259 (-20%), CRp 320/362 (+10%); ray points +8 (N=16892) / +50 (N=500).

What is re-derived or re-measured here (all numbers printed, JSON + PNG written alongside):
  A. Bateman-Horn constants to high precision: prod_{l>=5}(1 - chi(l)/l) = 1/(1.5 L(1,chi_-3)) = 2 sqrt3/pi exactly,
     times the absolutely convergent correction R = prod_{l>=5} (1 - chi/(l-1))/(1 - chi/l).  Compare with the probe's
     truncated products (lmax = 20000).
  B. Exact row membership of every split prime <= 4e6 from its representative (a, b):
        pi-row  k  = min(|a - 2b|, |2a - b|, |a + b|)      (distance k/2 from the nearest pi-ray;   norms 3t^2 + 3kt + k^2)
        unit-row b = min(|a|, |b|, |a - b|)                (distance b sqrt3/2 from the nearest unit ray; norms a^2 - ab + b^2)
     Counts per row vs the probe's angle-tolerance identification (|phi6 sqrt p - 0.955| < 0.05 etc.) and vs the direct
     norm-form enumeration.  Note that small primes (7 = 3*1+3+1 = 3^2-3+1) lie on both innermost rows.
  C. The CR null's expected count on each row, sum_{pool points on the row} q(n), with q(n) exactly as in the probe
     (1.01 * #split primes / #pool points in +-max(200, 5%)), against BH and against the primes, rows 1..20 of both
     families.  Prediction (derived, not fitted):
        CR / BH = 1.01 * (pool fraction of the row) * 2 C_gen / C_f = (1.01 / R) * prod_{l>=5, l | k} (1 - chi(l)/(l-1))
     i.e. 0.995 for every row whose index is coprime to all primes >= 5, and off by 1.25 (k = 5,10,...), 0.833 (7,14,..),
     1.10 (11), 0.917 (13), ... when a prime >= 5 divides the row index.  The {2,3} sieve matches BH at l = 2, 3 by
     construction; the match at l >= 5 is the near-cancellation of split and inert second-order terms (R = 1.0154).
  D. The probe's measured CR line counts (293 / 330) are below sum q because the null's j-th point is tested with the
     j-th PRIME's norm (fold(T_null) * sqrt(P4)); at norm < 1e3 the mismatch exceeds the +-0.05 tolerance.  Re-measured
     with the null's own norms and with exact membership, 20 fresh CR replicates.
  E. S23 (disjoint-window) null: sum over row-1 points of 1/|pool(window)| vs sum q; pool sizes of windows that contain a
     row-1 point vs all windows (point-weighted); the pi-translate chain (a,b) -> (a-1,b-2) has norm difference 3(b-1),
     so near-ray points share windows with their chain partners and the window pool is inflated.
  F. Ray points (b = 0, norm a^2, gcd(a,6) = 1): expected number among the first N null points and the induced shift of the
     running mean of c at N = 500 and 16892, analytic and by simulation (20 replicates with / without rays, same seeds).
  G. Power of "primes follow BH": Poisson z per row and chi^2 over rows 1..20 for both families, plus the two innermost rows alone.
  H. How much the l | k miscalibration of CR moves the running mean of c (the statistic the probe's correction rests on).
  I. Z control for the sub-Poisson chi^2 of G: prime counts <= 4e6 in residue classes mod q, and in the integer quadratic
     families t^2 + t + c against their own Bateman-Horn sums -- same scatter as the lattice rows (generic long-range rigidity
     of primes; Gallagher 1976 / Montgomery-Soundararajan 2004: Cramer's model is Poisson only at scale ~log x).
"""
import os, sys, json, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of, theta6_from_rep
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(777)
OUT = {}
t0 = time.time()
X4 = 4000000

def fold(t): return np.minimum(t, 1 - t)

# ------------------------------------------------------------------ data
P4, T4 = load_angles(X4); N4 = len(P4)
d4 = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz")); A4, B4 = d4["A"], d4["B"]
assert np.all(A4 * A4 - A4 * B4 + B4 * B4 == P4)
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real); C4 = c_of(T4, grid, cg); PHI4 = fold(T4)
N5 = int(np.searchsorted(P4, 400000, "right"))
print("split primes <= 4e6: %d (<= 4e5: %d) ; c0 = %.2f ; c(0) = %.1f" % (N4, N5, c0, cg[0]))

# ------------------------------------------------------------------ A. Bateman-Horn constants
print("\n=== A. Bateman-Horn constants ===")
def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return np.nonzero(np.frombuffer(bytes(s), dtype=np.uint8))[0]
PR = primes_upto(2000000)
def chi3(l): return 0 if l % 3 == 0 else (1 if l % 3 == 1 else -1)
# R = prod_{l>=5} (1 - chi/(l-1)) / (1 - chi/l)  (absolutely convergent, terms 1 + O(1/l^2))
R = 1.0
for l in PR[PR >= 5]:
    c = chi3(int(l)); R *= (1 - c / (l - 1)) / (1 - c / l)
prod5 = 2 * math.sqrt(3) / math.pi                       # prod_{l>=5}(1 - chi(l)/l) = 1/(1.5 * L(1,chi)) ; L(1,chi_-3) = pi/(3 sqrt3)
C_gen = 3 * math.sqrt(3) / math.pi                        # all lattice points: 1/L(1,chi)
S5 = prod5 * R                                            # prod_{l>=5}(1 - chi(l)/(l-1))
def rho_bruteforce(c2, c1, c0_, l): return sum((c2 * t * t + c1 * t + c0_) % l == 0 for t in range(l))
def bh_constant_exact(c2, c1, c0_, k):
    """f = c2 t^2 + c1 t + c0 with disc = -3 k^2 ; exact handling of l | 6k by brute force, generic l >= 5 via S5."""
    C = 1.0; special = set([2, 3] + [int(l) for l in PR if l >= 5 and k % int(l) == 0])
    for l in sorted(special):
        rho = rho_bruteforce(c2, c1, c0_, l); C *= (1 - rho / l) / (1 - 1 / l)
    # generic l >= 5 not dividing k: factor (1 - chi/(l-1)); remove the special l >= 5 from S5
    corr = 1.0
    for l in special:
        if l >= 5: corr /= (1 - chi3(l) / (l - 1))
    return C * S5 * corr
def bh_constant_truncated(c2, c1, c0_, lmax=20000):
    """the probe's routine (brute force l <= 50, residuosity above), for comparison"""
    C = 1.0
    for l in PR[PR <= lmax]:
        l = int(l)
        if l <= 50: rho = rho_bruteforce(c2, c1, c0_, l)
        else:
            D = (c1 * c1 - 4 * c2 * c0_) % l; rho = 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)
        C *= (1 - rho / l) / (1 - 1 / l)
    return C
C_pi1 = bh_constant_exact(3, 3, 1, 1); C_u1 = bh_constant_exact(1, -1, 1, 1)
print("  prod_{l>=5}(1 - chi/l) = 2 sqrt3/pi = %.6f ; R = prod_{l>=5}(1-chi/(l-1))/(1-chi/l) = %.6f (l <= 2e6) ; prod_{l>=5}(1-chi/(l-1)) = %.6f" % (prod5, R, S5))
print("  C(3t^2+3t+1) = 2 * 1.5 * S5 = %.5f  (probe, truncated at 2e4: %.5f) ; x generic %.4f" % (C_pi1, bh_constant_truncated(3, 3, 1), C_pi1 / C_gen))
print("  C(a^2-a+1)   = 2 * 1   * S5 = %.5f  (probe: %.5f) ; x generic %.4f" % (C_u1, bh_constant_truncated(1, -1, 1), C_u1 / C_gen))
print("  sieved-generic prime weight of a pool point (norm coprime to 6) = 2 C_gen = 3 S5 / R = %.4f ; so C(pi-row 1)/(2 C_gen) = R = %.4f, and for the unit row (2/3 of its points in the pool) the same R" % (2 * C_gen, R))
P_prim_cop6 = 1.0
for l in PR[PR >= 5]: P_prim_cop6 *= (1 - 1.0 / (l * l))
print("  P(primitive | norm coprime to 6) = prod_{l>=5}(1 - l^-2) = %.4f ; 1/that = %.4f  (CRp / CR)" % (P_prim_cop6, 1 / P_prim_cop6))
OUT["A"] = dict(prod5=prod5, R=R, S5=S5, C_pi1=C_pi1, C_u1=C_u1, C_gen=C_gen, C_pi1_probe=bh_constant_truncated(3, 3, 1), C_u1_probe=bh_constant_truncated(1, -1, 1), P_prim_cop6=P_prim_cop6)

# ------------------------------------------------------------------ B. exact row membership of the primes
print("\n=== B. exact row membership of split primes <= 4e6 ===")
def rows_of(A, B):
    k = np.minimum(np.minimum(np.abs(A - 2 * B), np.abs(2 * A - B)), np.abs(A + B))
    bu = np.minimum(np.minimum(np.abs(A), np.abs(B)), np.abs(A - B))
    return k, bu
K4, BU4 = rows_of(A4, B4)
# sanity: the folded angle is set by the nearer family: phi6*sqrt(p) ~ min(0.955 k, 1.654 b) up to arcsin curvature
EXC_PI = 12 * 0.5 / (2 * math.pi); EXC_U = 12 * (math.sqrt(3) / 2) / (2 * math.pi)
pred = np.minimum(EXC_PI * K4, EXC_U * BU4); meas = PHI4 * np.sqrt(P4.astype(float))
big = (P4 > 1e3) & (np.minimum(K4, BU4) <= 3)
print("  check phi6*sqrt(p) vs min(0.955 k, 1.654 b) for p > 1e3 on rows <= 3: max |diff| = %.4f (arcsin curvature)" % np.max(np.abs(pred[big] - meas[big])))
line_pi_probe = np.abs(meas - EXC_PI) < 0.05; line_u_probe = np.abs(meas - EXC_U) < 0.05
print("  probe's angle-tolerance counts: pi-row 1 %d ; unit-row 1 %d" % (line_pi_probe.sum(), line_u_probe.sum()))
print("  exact row counts:               pi-row 1 %d ; unit-row 1 %d ; on BOTH innermost rows: %s" % ((K4 == 1).sum(), (BU4 == 1).sum(), P4[(K4 == 1) & (BU4 == 1)].tolist()))
# direct norm-form enumeration, independent of representatives
Pset = set(P4.tolist())
t = np.arange(0, 1200); f_pi = 3 * t * t + 3 * t + 1; n_pi_direct = int(sum(1 for v in f_pi[f_pi <= X4] if int(v) in Pset))
a = np.arange(1, 2100); f_u = a * a - a + 1; n_u_direct = int(sum(1 for v in f_u[f_u <= X4] if int(v) in Pset))
print("  direct enumeration:  #{t: 3t^2+3t+1 prime <= 4e6} = %d ; #{a: a^2-a+1 prime <= 4e6} = %d" % (n_pi_direct, n_u_direct))
print("  primes the probe's pi-row-1 tolerance band contains that are NOT exactly on pi-row 1: %s" % P4[line_pi_probe & (K4 != 1)].tolist()[:10])
print("  exact pi-row-1 primes missed by the tolerance band: %s" % P4[(K4 == 1) & ~line_pi_probe].tolist()[:10])
print("  exact unit-row-1 primes missed by the tolerance band: %s ; extra in band: %s" % (P4[(BU4 == 1) & ~line_u_probe].tolist()[:10], P4[line_u_probe & (BU4 != 1)].tolist()[:10]))
OUT["B"] = dict(probe_pi1=int(line_pi_probe.sum()), probe_u1=int(line_u_probe.sum()), exact_pi1=int((K4 == 1).sum()), exact_u1=int((BU4 == 1).sum()), direct_pi1=n_pi_direct, direct_u1=n_u_direct)

# ------------------------------------------------------------------ lattice pool and q(n), as in the probe
print("\n=== lattice pool (probe's construction) ===")
XL = int(X4 * 1.02) + 100
def lattice_sector(X):
    amax = math.isqrt(4 * X // 3) + 2; As = []; Bs = []
    for a_ in range(1, amax + 1):
        b_ = np.arange(0, a_, dtype=np.int64); n = a_ * a_ - a_ * b_ + b_ * b_; ok = n <= X
        if ok.any(): As.append(np.full(int(ok.sum()), a_, dtype=np.int64)); Bs.append(b_[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A - A * B + B * B
    o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]
LA, LB, LN = lattice_sector(XL); LT = theta6_from_rep(LA, LB)
cop6 = (LN % 2 == 1) & (LN % 3 != 0)
mask_S23 = cop6 & (LN > 3); mask_CR = mask_S23 & (LB > 0); mask_CRp = mask_S23 & (np.gcd(LA, LB) == 1)
def q_of(mask):
    idx = np.nonzero(mask & (LN <= X4))[0]; SN_ = LN[idx]
    hq = np.maximum(200.0, 0.05 * SN_); lo_n = np.maximum(SN_ - hq, 7.0); hi_n = np.minimum(SN_ + hq, float(X4))
    npr = np.searchsorted(P4, hi_n, "right") - np.searchsorted(P4, lo_n, "left"); nS = np.searchsorted(SN_, hi_n, "right") - np.searchsorted(SN_, lo_n, "left")
    return idx, np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
idx_CR, Q_CR = q_of(mask_CR); idx_S23, Q_S23 = q_of(mask_S23); idx_CRp, Q_CRp = q_of(mask_CRp)
LK, LBU = rows_of(LA, LB)
print("  pool sizes <= 4e6: S23 %d, CR %d, CRp %d ; sum q: %.0f / %.0f / %.0f (N4 = %d)   [%.0f s]" % (len(idx_S23), len(idx_CR), len(idx_CRp), Q_S23.sum(), Q_CR.sum(), Q_CRp.sum(), N4, time.time() - t0))
print("  q(n) / (1.654/log n) at n ~ 1e3, 1e4, 1e5, 1e6: %s   (the half-density Cramer weight: each prime has 2 sector points, the null wants N4 points)" % ", ".join(
    "%.3f" % float(np.median(Q_CR[(LN[idx_CR] > 0.9 * x) & (LN[idx_CR] < 1.1 * x)]) / (C_gen / math.log(x))) for x in (1e3, 1e4, 1e5, 1e6)))

# ------------------------------------------------------------------ C. per-row: primes, BH, CR sum q, prediction
print("\n=== C. rows 1..20 of both families: primes (exact), Bateman-Horn, CR expectation sum q, derived CR/BH ===")
def bh_sum_row(kind, k):
    """sum over sector points of the row with norm <= 4e6 of C_f / log n, divided by 2 (two sector points per norm, prime counted once)."""
    if kind == "pi":
        C = bh_constant_exact(3, 3 * k, k * k, k); tt = np.arange(1, 1300); n = 3 * tt * tt + 3 * k * tt + k * k
    else:
        C = bh_constant_exact(1, -k, k * k, k); aa = np.arange(2 * k + 1, 2100); n = aa * aa - aa * k + k * k
    n = n[(n <= X4) & (n > 3)]
    return C, float(np.sum(C / np.log(n))), len(n)
def pred_ratio(k):
    r = 1.01 / R
    for l in PR[(PR >= 5) & (PR <= k)]:
        l = int(l)
        if k % l == 0: r *= (1 - chi3(l) / (l - 1))      # CR carries the generic factor (1 - chi/(l-1)) at l; BH has rho(l) = 1 -> factor 1
    return r
rows = []
print("  %-6s %3s | %6s %8s %8s %8s | %8s %8s | %8s %7s" % ("family", "row", "primes", "BH", "CR sum q", "pool pts", "CR/BH", "derived", "z(prime)", "C_f"))
for kind, rowarr_p, rowarr_L in (("pi", K4, LK), ("unit", BU4, LBU)):
    for k in range(1, 21):
        C, bh, npts_line = bh_sum_row(kind, k)
        if bh == 0 and k % 3 == 0 and kind == "pi":
            rows.append(dict(family=kind, row=k, primes=int((rowarr_p == k).sum()), BH=0.0, CR=0.0, note="3 | f always")); continue
        npz = int((rowarr_p == k).sum())
        sel = rowarr_L[idx_CR] == k; crq = float(Q_CR[sel].sum()); npool = int(sel.sum())
        z = (npz - bh) / math.sqrt(bh) if bh > 0 else float("nan")
        rows.append(dict(family=kind, row=k, primes=npz, BH=bh, CR=crq, pool_pts=npool, ratio=crq / bh if bh else float("nan"), derived=pred_ratio(k), z=z, C=C))
        print("  %-6s %3d | %6d %8.1f %8.1f %8d | %8.4f %8.4f | %+8.2f %7.3f%s" % (kind, k, npz, bh, crq, npool, crq / bh, pred_ratio(k), z, C,
              ("   <- l | k: " + ",".join(str(int(l)) for l in PR[(PR >= 5) & (PR <= k)] if k % int(l) == 0)) if any(k % int(l) == 0 for l in PR[(PR >= 5) & (PR <= k)]) else ""))
OUT["C_rows"] = rows
good = [r for r in rows if r.get("BH", 0) > 0]
coprime = [r for r in good if all(r["row"] % int(l) for l in PR[(PR >= 5) & (PR <= r["row"])])]
print("  rows with index coprime to all l >= 5 (n = %d): CR/BH mean %.4f sd %.4f ; derived 1.01/R = %.4f" % (len(coprime), np.mean([r["ratio"] for r in coprime]), np.std([r["ratio"] for r in coprime]), 1.01 / R))
print("  max |CR/BH - derived| over all %d rows: %.4f" % (len(good), max(abs(r["ratio"] - r["derived"]) for r in good)))
print("  CRp expectation on pi-row 1 / unit-row 1: %.1f / %.1f (= CR x %.4f ; derived CRp/CR = 1/P(prim|cop6) = %.4f)" % (
    Q_CRp[LK[idx_CRp] == 1].sum(), Q_CRp[LBU[idx_CRp] == 1].sum(), Q_CRp[LK[idx_CRp] == 1].sum() / Q_CR[LK[idx_CR] == 1].sum(), 1 / P_prim_cop6))

# ------------------------------------------------------------------ G. power
print("\n=== G. do the primes follow BH?  Poisson z per row, chi^2 ===")
for label, sel in (("two innermost rows", [r for r in good if r["row"] == 1]), ("rows 1..20, both families", good)):
    chi2 = sum((r["primes"] - r["BH"]) ** 2 / r["BH"] for r in sel); dof = len(sel)
    tot_p = sum(r["primes"] for r in sel); tot_bh = sum(r["BH"] for r in sel)
    print("  %-28s primes %6d  BH %8.1f  ratio %.4f +- %.4f (Poisson) ; chi^2 = %.1f on %d dof" % (label, tot_p, tot_bh, tot_p / tot_bh, math.sqrt(tot_bh) / tot_bh, chi2, dof))
    OUT["G_" + label.split(",")[0].replace(" ", "_")] = dict(primes=tot_p, BH=tot_bh, chi2=chi2, dof=dof)
print("  2-sigma resolution of the two-row test on a multiplicative deviation from BH: +-%.1f%%" % (200 / math.sqrt(sum(r["BH"] for r in good if r["row"] == 1))))

# ------------------------------------------------------------------ D. the probe's measurement of CR line counts
print("\n=== D. re-measuring the CR null's line counts: probe method (prime norms) vs own norms vs exact rows (20 replicates) ===")
RREP = 20; SNc, STc, SAc, SBc = LN[idx_CR], LT[idx_CR], LA[idx_CR], LB[idx_CR]
res = {"probe_pi": [], "probe_u": [], "own_pi": [], "own_u": [], "exact_pi": [], "exact_u": [], "probe_pi_lt1e3": [], "own_pi_lt1e3": [], "exact_pi_lt1e3": []}
sqP = np.sqrt(P4.astype(float))
for r in range(RREP):
    sel = np.nonzero(rng.random(len(SNc)) < Q_CR)[0]; assert len(sel) >= N4; sel = sel[:N4]
    ph = fold(STc[sel]); own = np.sqrt(SNc[sel].astype(float)); kk, bb = rows_of(SAc[sel], SBc[sel])
    res["probe_pi"].append(int(np.sum(np.abs(ph * sqP - EXC_PI) < 0.05))); res["probe_u"].append(int(np.sum(np.abs(ph * sqP - EXC_U) < 0.05)))
    res["own_pi"].append(int(np.sum(np.abs(ph * own - EXC_PI) < 0.05))); res["own_u"].append(int(np.sum(np.abs(ph * own - EXC_U) < 0.05)))
    res["exact_pi"].append(int(np.sum(kk == 1))); res["exact_u"].append(int(np.sum(bb == 1)))
    lo = SNc[sel] < 1000
    res["probe_pi_lt1e3"].append(int(np.sum((np.abs(ph * sqP - EXC_PI) < 0.05) & (P4 < 1000)))); res["own_pi_lt1e3"].append(int(np.sum((np.abs(ph * own - EXC_PI) < 0.05) & lo))); res["exact_pi_lt1e3"].append(int(np.sum((kk == 1) & lo)))
for k_, v in res.items(): print("  %-16s mean %7.1f  sd %5.1f" % (k_, np.mean(v), np.std(v)))
print("  expectation sum q (<= 4e6, no truncation): pi-row 1 %.1f, unit-row 1 %.1f ; probe reported CR 292.7 / 330.4 ; BH %.1f / %.1f" % (
    Q_CR[LK[idx_CR] == 1].sum(), Q_CR[LBU[idx_CR] == 1].sum(), [r for r in good if r["family"] == "pi" and r["row"] == 1][0]["BH"], [r for r in good if r["family"] == "unit" and r["row"] == 1][0]["BH"]))
print("  primes on pi-row 1 with norm < 1e3: %d ; the probe's pairing of null point j with prime norm P4[j] loses most of the null's small-norm line points" % int(np.sum((K4 == 1) & (P4 < 1000))))
OUT["D"] = {k_: [float(np.mean(v)), float(np.std(v))] for k_, v in res.items()}

# ------------------------------------------------------------------ E. S23 mechanism
print("\n=== E. S23 disjoint-window null: why the innermost rows come out 20% low ===")
Ns_, Aa, Bb = LN[idx_S23], LA[idx_S23], LB[idx_S23]
mid = 0.5 * (P4[1:] + P4[:-1]); lo_b = np.concatenate([[3.5], mid]); hi_b = np.concatenate([mid, [P4[-1] + 10.0]])
lo = np.searchsorted(Ns_, lo_b, "right"); hi = np.searchsorted(Ns_, hi_b, "left"); pool_sz = hi - lo
# window index of every pool point (points beyond the last window: none, hi_b covers)
win_of_point = np.searchsorted(hi_b, Ns_, "left")  # window j has norms in (lo_b[j], hi_b[j])
ok = (win_of_point < N4) & (Ns_ > lo_b[np.minimum(win_of_point, N4 - 1)]) & (Ns_ < hi_b[np.minimum(win_of_point, N4 - 1)])
w_pool = np.where(ok, pool_sz[np.minimum(win_of_point, N4 - 1)], 0)
w_S23 = np.where(ok, 1.0 / np.maximum(w_pool, 1), 0.0)
SK, SBU = rows_of(Aa, Bb)
print("  windows: %d ; pool size median %d, mean %.2f ; sum over points of 1/pool = %.0f (should be N4 = %d) ; points outside every window: %d" % (
    N4, np.median(pool_sz), pool_sz.mean(), w_S23.sum(), N4, (~ok).sum()))
for kind, arr in (("pi-row 1", SK == 1), ("unit-row 1", SBU == 1), ("pi-row 2", SK == 2), ("unit-row 2", SBU == 2), ("phi6 < 0.01 (any row)", fold(LT[idx_S23]) < 0.01), ("ray (b=0)", Bb == 0)):
    s23 = w_S23[arr].sum(); crq = Q_S23[arr].sum()
    print("  %-22s points %6d | S23 expectation sum 1/pool = %7.1f ; Cramer sum q = %7.1f ; ratio %.3f | mean pool of their windows %.2f vs point-weighted mean over all pool points %.2f" % (
        kind, arr.sum(), s23, crq, s23 / crq, w_pool[arr & ok].mean(), w_pool[ok].mean()))
# chain mechanism: for row-1 points, how many pool points in the same window are pi-translates (displacement of norm 3) of them?
r1 = np.nonzero((SBU == 1) & ok & (Ns_ > 1e4))[0]
# the pi-translate (a+1, b+2) of (a,1) is (a+1, 3): norm n + 6 ; (a-1, -1) is the same norm (conjugate rep).  Check presence of n+6 and n+18 in the pool / window
Nset = {}
import bisect
has6 = 0; has18 = 0; same_win6 = 0
for i in r1[:20000]:
    n = int(Ns_[i]); j6 = np.searchsorted(Ns_, n + 6, "left"); j18 = np.searchsorted(Ns_, n + 18, "left")
    if j6 < len(Ns_) and Ns_[j6] == n + 6: has6 += 1; same_win6 += int(win_of_point[j6] == win_of_point[i])
    if j18 < len(Ns_) and Ns_[j18] == n + 18: has18 += 1
m = min(len(r1), 20000)
print("  unit-row-1 points (norm > 1e4, first %d): a pool point at norm n+6 (the unit-row-3 chain partner (a+1,3)) exists for %.1f%% (expected 2/3 from the mod-3 sieve), in the SAME window for %.1f%% ; at n+18 (row 5): %.1f%%" % (
    m, 100 * has6 / m, 100 * same_win6 / m, 100 * has18 / m))
# pi-row 1: chain partners are pi-rows 5 (n+6) and 7 (n+12) [3t^2+3t+7 = 3(t-2)^2+15(t-2)+25 ; 3t^2+3t+13 = 3(t-3)^2+21(t-3)+49]; rows = 0 mod 3 never in the pool
r1p = np.nonzero((SK == 1) & ok & (Ns_ > 1e4))[0]; h6 = h12 = w6 = 0
for i in r1p:
    n = int(Ns_[i]); j6 = np.searchsorted(Ns_, n + 6, "left"); j12 = np.searchsorted(Ns_, n + 12, "left")
    if j6 < len(Ns_) and Ns_[j6] == n + 6: h6 += 1; w6 += int(win_of_point[j6] == win_of_point[i])
    if j12 < len(Ns_) and Ns_[j12] == n + 12: h12 += 1
print("  pi-row-1 points (norm > 1e4, %d): pool point at n+6 (pi-row 5) %.1f%%, same window %.1f%% ; at n+12 (pi-row 7) %.1f%%" % (len(r1p), 100 * h6 / len(r1p), 100 * w6 / len(r1p), 100 * h12 / len(r1p)))
r2p = np.nonzero((SK == 2) & ok & (Ns_ > 1e4))[0]; h3 = 0
for i in r2p:
    n = int(Ns_[i]); j3 = np.searchsorted(Ns_, n + 3, "left")
    if j3 < len(Ns_) and Ns_[j3] == n + 3: h3 += 1
print("  pi-row-2 points (norm > 1e4, %d): pool point at n+3 (pi-row 4 partner 3s^2+4, even for even s) %.1f%% -> no in-pool chain partner, hence S23/CR > 1 by Jensen" % (len(r2p), 100 * h3 / len(r2p)))
# S23 angular density deficit vs CR in fine bins near 0 (expectation, no sampling)
ph_S = fold(LT[idx_S23]); fb = np.arange(0, 0.0201, 0.002)
hS = np.array([w_S23[(ph_S >= a_) & (ph_S < b_)].sum() for a_, b_ in zip(fb[:-1], fb[1:])]); hC = np.array([Q_S23[(ph_S >= a_) & (ph_S < b_)].sum() for a_, b_ in zip(fb[:-1], fb[1:])])
hCR = np.array([Q_CR[(fold(LT[idx_CR]) >= a_) & (fold(LT[idx_CR]) < b_)].sum() for a_, b_ in zip(fb[:-1], fb[1:])])
print("  expected counts per folded-angle bin of 0.002 near 0: bin | S23 (sum 1/pool) | Cramer-with-rays (sum q) | CR (no rays)")
for i in range(len(fb) - 1): print("    [%.3f,%.3f) %7.1f %7.1f %7.1f" % (fb[i], fb[i + 1], hS[i], hC[i], hCR[i]))
OUT["E"] = dict(bins=fb.tolist(), S23=hS.tolist(), S23pool_q=hC.tolist(), CR=hCR.tolist())

# ------------------------------------------------------------------ F. ray points
print("\n=== F. ray points (b = 0, norm a^2, gcd(a,6)=1) in the Cramer pool ===")
ray = (LB[idx_S23] == 0); print("  ray points <= 4e6 in S23: %d (probe: 666) ; expected number among null points with norm <= 4e5: %.1f ; <= 8089 (N=500): %.1f" % (
    ray.sum(), Q_S23[ray & (Ns_ <= 400000)].sum(), Q_S23[ray & (Ns_ <= P4[499])].sum()))
cS = c_of(LT[idx_S23], grid, cg)
for Ncheck in (500, 16892):
    x = P4[Ncheck - 1]; w = Q_S23[Ns_ <= x]; cc = cS[Ns_ <= x]; rr = ray[Ns_ <= x]
    mean_with = np.sum(w * cc) / np.sum(w); mean_without = np.sum((w * cc)[~rr]) / np.sum(w[~rr])
    print("  N = %5d (norm <= %d): expected running mean of c, Cramer with rays %.1f, without rays %.1f, shift %+.1f  (c(0) - c0 = %.0f)" % (Ncheck, x, mean_with - c0, mean_without - c0, mean_with - mean_without, cg[0] - c0))
    OUT["F_N%d" % Ncheck] = dict(with_rays=float(mean_with - c0), without=float(mean_without - c0), shift=float(mean_with - mean_without))
# simulation check at N = 16892 and 500 with the same seeds
sh = {500: [], 16892: []}
for r in range(20):
    u = rng.random(len(idx_S23)); inc = u < Q_S23
    for Ncheck in sh:
        s_with = np.nonzero(inc)[0][:Ncheck]; s_wo = np.nonzero(inc & ~ray)[0][:Ncheck]
        sh[Ncheck].append(cS[s_with].mean() - cS[s_wo].mean())
for Ncheck in sh: print("  simulated shift at N = %d: %+.1f +- %.1f (20 reps, same uniforms with and without rays)" % (Ncheck, np.mean(sh[Ncheck]), np.std(sh[Ncheck])))

# ------------------------------------------------------------------ H. does the l | k miscalibration of CR matter for the running mean of c?
print("\n=== H. CR null's running mean of c: shift if each row's weight is corrected to Bateman-Horn (rows k <= 60, both families) ===")
cCR = c_of(LT[idx_CR], grid, cg); nCR = LN[idx_CR]; KC, BC = LK[idx_CR], LBU[idx_CR]
def bh_over_cr(k):
    r = R / 1.01
    for l in PR[(PR >= 5) & (PR <= k)]:
        l = int(l)
        if k % l == 0: r /= (1 - chi3(l) / (l - 1))
    return r
H = []
for Ncheck in (500, 2000, 16892, 141448):
    x = P4[Ncheck - 1]; inx = nCR <= x
    base = float(np.sum((Q_CR * (cCR - c0))[inx]) / Ncheck)
    shift_tot = 0.0; parts = []
    for fam, arr in (("pi", KC), ("unit", BC)):
        for k in range(1, 61):
            sel = inx & (arr == k)
            if not sel.any(): continue
            contrib = float(np.sum((Q_CR * (cCR - c0))[sel]) / Ncheck); d = contrib * (bh_over_cr(k) - 1)
            shift_tot += d
            if abs(d) > 0.02: parts.append("%s%d %+.2f" % (fam, k, d))
    H.append(dict(N=Ncheck, CR_mean_minus_c0=base, BH_corrected_shift=shift_tot))
    print("  N = %6d: CR expected (mean c - c0) = %+6.1f ; shift if rows carried their BH weight: %+.2f   [largest: %s]" % (Ncheck, base, shift_tot, ", ".join(parts[:8])))
print("  (compare: primes - CR mean = +1.0 at N = 16892 and +0.7 at N = 141448 in the probe's E5' table, CR 90% half-widths ~4.3 and ~1.9)")
OUT["H"] = H

# ------------------------------------------------------------------ I. Z control for the sub-Poisson row counts
print("\n=== I. Z control: scatter of prime counts (<= 4e6) across residue classes mod q and across t^2+t+c families, relative to Poisson ===")
PZ = primes_upto(X4)
for q in (7, 31, 101, 211, 503):
    cls = [a_ for a_ in range(q) if math.gcd(a_, q) == 1]
    cnt = np.array([np.sum(PZ[PZ > q] % q == a_) for a_ in cls]); ex = cnt.sum() / len(cls); z = (cnt - ex) / math.sqrt(ex)
    print("  residue classes mod %3d: %3d classes, mean count %7.1f, sd(z) = %.3f (Poisson 1.0)" % (q, len(cls), ex, z.std(ddof=1)))
def chi_d(l, D):
    D %= l; return 0 if D == 0 else (1 if pow(D, (l - 1) // 2, l) == 1 else -1)
prZ = PR[PR <= 300000]
def bh_const_Z(c2, c1, c0_):
    C = 1.0
    for l in prZ:
        l = int(l)
        rho = rho_bruteforce(c2, c1, c0_, l) if l <= 60 else (1 if c2 % l == 0 else 1 + chi_d(l, c1 * c1 - 4 * c2 * c0_))
        C *= (1 - rho / l) / (1 - 1 / l)
    return C
PZset = set(PZ.tolist()); zsZ = []; tt = np.arange(0, 2100)
for cc in range(1, 60, 2):
    f = tt * tt + tt + cc; f = f[(f <= X4) & (f > 1)]; Cz = bh_const_Z(1, 1, cc)
    if Cz == 0: continue
    bh = float(np.sum(Cz / np.log(f))); nn = sum(1 for v in f if int(v) in PZset); zsZ.append((nn - bh) / math.sqrt(bh))
zsZ = np.array(zsZ)
print("  Z quadratic families t^2+t+c (c odd < 60, n = %d): sd(z vs own BH) = %.3f, chi^2/dof = %.2f   [lattice rows: sd(z) = %.3f, chi^2/dof = %.2f]" % (
    len(zsZ), zsZ.std(ddof=1), np.mean(zsZ ** 2), np.std([r["z"] for r in good], ddof=1), np.mean([r["z"] ** 2 for r in good])))
OUT["I"] = dict(Z_quadratic_sd_z=float(zsZ.std(ddof=1)), lattice_rows_sd_z=float(np.std([r["z"] for r in good], ddof=1)))

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
for a_, kind in zip(ax, ("pi", "unit")):
    rr_ = [r for r in good if r["family"] == kind]; ks = [r["row"] for r in rr_]
    a_.plot(ks, [r["primes"] / r["BH"] for r in rr_], "ko", label="primes / Bateman-Horn")
    a_.errorbar(ks, [r["primes"] / r["BH"] for r in rr_], yerr=[1 / math.sqrt(r["BH"]) for r in rr_], fmt="none", ecolor="k", lw=.8, capsize=2)
    a_.plot(ks, [r["ratio"] for r in rr_], "s", color="#eb6834", label="CR null expectation / BH (sum q)")
    a_.plot(ks, [r["derived"] for r in rr_], "_", color="#2a78d6", ms=14, mew=2, label="derived: 1.01/R x prod_{l|k} (1 - chi(l)/(l-1))")
    a_.axhline(1, color="gray", lw=.8, ls=":"); a_.set_xlabel("row index k (%s-ray family; norms %s)" % (kind, "3t²+3kt+k²" if kind == "pi" else "a²−ak+k²")); a_.set_ylabel("ratio to Bateman-Horn")
    a_.set_ylim(0.6, 1.4); a_.grid(True, color="#e6e6e6"); a_.legend(fontsize=8, loc="upper left"); a_.set_xticks(range(1, 21))
    a_.set_title("%s-ray rows: primes agree with BH; CR/BH is an identity of the {2,3} sieve\n(off exactly where a prime >= 5 divides the row index)" % kind, fontsize=10)
plt.tight_layout(); fig.savefig(os.path.join(HERE, "hex_bh_calibration_verify.png"), dpi=125)
json.dump(OUT, open(os.path.join(HERE, "hex_bh_calibration_verify.json"), "w"), indent=1, default=float)
print("\nwrote hex_bh_calibration_verify.png / .json   [%.0f s]" % (time.time() - t0))
