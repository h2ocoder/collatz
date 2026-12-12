"""hex_prime_regularity2.py -- continuation of hex_prime_regularity.py: separate LATTICE GEOMETRY from
PRIMALITY in the regularity statistics of the prime-indexed resonance family, fix E3, and explain the
anomalies the first pass left unexplained.

The first pass (hex_prime_regularity.py / .log / .json, same directory) compared the sequence
c_i = model_count(theta6(p_i)) over split Eisenstein primes in norm order with (a) iid uniform angles and
(b) the same angles permuted.  Four of its 'significant' results cannot be read as statements about primes
until a different null is tried:
  * nearest-neighbour spacing of the sorted angles shows strong level repulsion
    (frac(s < 0.1) = 0.005 vs 0.095 for Poisson, p = 0.00);
  * model counts of primes with norm gap 6 are correlated at 0.19 (z = +11) although their angles are not;
  * lag-1 autocorrelation of c is +0.05 (z = 7) at norm <= 4e5, and the block-mean variance at B = 25 is
    1.31x iid at norm <= 4e6 but 0.79x iid at norm <= 4e5;
  * the running mean of c converges to c0 from below and the block-variance ratio vs iid rises from 0.1
    (N = 500) towards 1 with N.
All four have candidate explanations in the geometry of the lattice itself:
  (G1) no lattice point lies within distance 1/2 of a pi-ray (30 deg + 60k deg) or within sqrt3/2 of a unit
       ray, so theta6 = {6 arg(pbar/p)/2pi} obeys |theta6| >= 0.955/sqrt(p): an exclusion zone around
       theta6 = 0 -- exactly where the model count is largest (~4300) -- that shrinks with the norm.  The
       nearest lines are the polynomial families 3t^2 + 3t + 1 (pi-ray, theta6 = 0.955/sqrt p) and
       a^2 - a + 1 (unit ray, theta6 = 1.654/sqrt p), whose prime density is a Bateman-Horn constant.
  (G2) two non-parallel lattice points have angular separation >= (sqrt3/2)/(|z||z'|), i.e.
       |Delta theta6| >= 1.65/x for norms <= x, which is 0.14 of the mean spacing of the N ~ x/(2 log x)
       prime angles at x = 4e5 -- a hard floor on spacings that has nothing to do with primes;
  (G3) N(z + w) - N(z) = Tr(z wbar) + N(w) is LINEAR in z, so lattice points on a line perpendicular (trace
       form) to a small w come in pairs with a fixed norm difference: (a, 1) and (a+1, 3) always differ by 6.
       Prime pairs (p, p+6) therefore contain pairs lying on lines parallel to lattice rays, where both angles
       are near theta6 = 0 and both model counts are huge.
The right null for 'primes vs random placement' is a random LATTICE POINT of (nearly) the same norm, not a
random angle.  Two constructions are used, both drawn from the sieved pool S23 = lattice points whose norm is
coprime to 6 (the prime candidates left after sieving by 2 and 3):
    CR  (primary): Cramer model on the sieved lattice -- every pool point of norm n is included independently
        with probability q(n) = (split primes in [n-h, n+h]) / (pool points in [n-h, n+h]), h = max(200, 0.05n),
        so the null has the primes' local density everywhere, carries all lattice geometry (exclusion zones,
        line families with their {2,3}-sieve weights, tangent rows, aligned pairs), and has Poisson-type
        primality fluctuations.  Pool = S23 minus the points ON the rays (b = 0, norm a^2: a reducible family
        with no primes at all, sitting at theta6 = 0 exactly where c is maximal -- hex_prime_regularity2_diag.py
        shows that leaving them in adds +8 to the null's running mean at N = 16892 and +50 at N = 500).
        Calibration: CR reproduces the Bateman-Horn counts on the innermost line families (3t^2+3t+1 and
        a^2-a+1) to a few percent, as the primes do.
    CRp (variant): the same with the pool restricted to primitive points (gcd(a,b) = 1); this over-weights the
        near-ray lines by 1/P(primitive | coprime to 6) = 1.10 relative to Bateman-Horn.
    S23 (secondary): for each split prime p_j one uniformly random S23 point whose norm lies strictly between
        the midpoints to the neighbouring primes (disjoint windows).  Kept for comparison; its pools are tiny
        (median 6 points) and a point's selection probability is 1/pool, which under-weights the innermost
        lines by ~20% (see the G1 calibration) and makes its angle set lumpier than the lattice warrants.
Everything is redone against both, alongside the iid and permutation nulls of the first pass.

Sections (all numbers printed; results also in hex_prime_regularity2.json):
  G1  exclusion zone: min folded angle vs 0.955/sqrt(p) per norm decade; the two innermost line families
      (3t^2+3t+1 and a^2-a+1) -- fraction of primes on them vs the sieve nulls and vs Bateman-Horn; static
      angle density near 0 for primes vs CR vs uniform; the maximum attainable model count vs norm.
  E5' running mean of c vs N: primes vs iid and the three lattice nulls (does lattice geometry reproduce the
      'convergence from below'?); Weyl sums sqrt(N)|W_m| for primes vs CR (the GRH-scale object).
  E1' block-mean variance ratios vs B for norm <= 4e5 and <= 4e6: primes / iid, / permuted, / CR, / S23; marginal
      variance ratios; the B = 25 ratio and lag-1 acf per chunk of 17681 primes.
  G3  aligned pairs: for norm gaps g = 6 .. 60, the minimal lattice displacement N(w) between the two
      primes' representatives (over units and conjugation); fraction of close pairs by norm range vs the chance
      rate for the lattice nulls; corr(log c) with and without them (several cutoffs); lag-1 autocorrelation of c with and
      without close consecutive pairs.
  E2' spacing floor, number variance and KS vs Poisson for primes vs CR and S23.
  E3' out-of-place primes, redefined scale-free: local z-score of the count of EARLIER (symmetrised) angles
      within +-0.02 of the prime's own angle, OOP if z < -2 (iid rate 2.3%); model count, tongue fraction and
      angular location of OOP vs in-place primes, against iid / permuted / CR nulls.
Figure: hex_prime_regularity2.png.

Conventions: theta6 flips to 1 - theta6 under p -> pbar; c is symmetric under the flip; angle statistics
use the folded phi6 = min(theta6, 1 - theta6).  Window R = 60 and kappa = 0.372 as in hecke_bias.model_count.
"""
import os, sys, json, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of, theta6_from_rep
from hecke_bias import model_count
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261003 + 2)
OUT = {}
t0 = time.time()
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]


def band(x, q=(5, 95)):
    return [float(v) for v in np.percentile(x, q)]


def pct(x, v):
    """two-sided percentile p-value of v in null sample x"""
    x = np.asarray(x); return float(min(1.0, 2 * min(np.mean(x <= v), np.mean(x >= v))))


def block_var(x, B):
    n = len(x) // B; return float(x[:n * B].reshape(n, B).mean(axis=1).var(ddof=1))


def block_var_rows(X, B):
    n = X.shape[1] // B; return X[:, :n * B].reshape(X.shape[0], n, B).mean(axis=2).var(axis=1, ddof=1)


def acf1(x):
    y = x - x.mean(); return float(np.sum(y[:-1] * y[1:]) / np.sum(y * y))


def acf1_nodup(x, t, tol=1e-8):
    """lag-1 acf dropping pair terms whose folded angles coincide (Cramer null: mirror pairs / multiples of one point)"""
    y = x - x.mean(); ph = np.minimum(t, 1 - t); keep = np.abs(np.diff(ph)) > tol
    return float(np.sum((y[:-1] * y[1:])[keep]) / np.sum(y * y))


def fold(t):
    return np.minimum(t, 1 - t)


# ------------------------------------------------------------------ data
P, T = load_angles(400000); N = len(P)
P4, T4 = load_angles(4000000); N4 = len(P4)
d4 = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz")); A4, B4 = d4["A"], d4["B"]
assert np.array_equal(P4[:N], P)
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real)
C = c_of(T, grid, cg); C4 = c_of(T4, grid, cg)
PHI, PHI4 = fold(T), fold(T4)
print("split primes: N(<=4e5) = %d, N(<=4e6) = %d ; c0 = %.2f ; mean c: %.2f (4e5), %.2f (4e6)" % (N, N4, c0, C.mean(), C4.mean()))
OUT["setup"] = dict(N=N, N4=N4, c0=c0, mean_c_4e5=float(C.mean()), mean_c_4e6=float(C4.mean()))

# ------------------------------------------------------------------ lattice pools and nulls
print("\n=== lattice nulls: all lattice points in the sector 0 <= arg < 60 deg with norm <= 4.1e6 ===")
XL = int(4000000 * 1.02) + 100
def lattice_sector(X):
    amax = math.isqrt(4 * X // 3) + 2; As = []; Bs = []
    for a in range(1, amax + 1):
        b = np.arange(0, a, dtype=np.int64); n = a * a - a * b + b * b; ok = n <= X
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A - A * B + B * B
    o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]
LA, LB, LN = lattice_sector(XL)
LT = theta6_from_rep(LA, LB)
prim = np.gcd(LA, LB) == 1
cop6 = (LN % 2 == 1) & (LN % 3 != 0)
pools = {"S23": cop6 & (LN > 3), "CR": cop6 & (LN > 3) & (LB > 0), "CRp": cop6 & prim & (LN > 3)}
print("  %d lattice points (expected (pi/(3 sqrt3)) X = %.0f); pool fractions: %s" % (len(LN), math.pi / (3 * math.sqrt(3)) * XL, ", ".join("%s %.3f" % (k, v.mean()) for k, v in pools.items())))
cnt_at_primes = np.searchsorted(LN, P4, "right") - np.searchsorted(LN, P4, "left"); assert np.all(cnt_at_primes == 2)
i0 = np.searchsorted(LN, P4[:2000], "left"); assert np.allclose(fold(LT[i0]), PHI4[:2000], atol=1e-9)
print("  sanity: each split prime norm <= 4e6 is represented by exactly 2 sector points; folded angles agree with hex_prime_angles")

def make_sampler(mask, Pr):
    """random pool point with norm strictly between the midpoints to the neighbouring primes (disjoint windows)"""
    Ns, Ts, Aa, Bb = LN[mask], LT[mask], LA[mask], LB[mask]
    mid = 0.5 * (Pr[1:] + Pr[:-1]); lo_b = np.concatenate([[3.5], mid]); hi_b = np.concatenate([mid, [Pr[-1] + 10.0]])
    lo = np.searchsorted(Ns, lo_b, "right"); hi = np.searchsorted(Ns, hi_b, "left"); assert (hi > lo).all()
    def sample(R, reps=False):
        u = rng.random((R, len(Pr))); idx = lo + np.floor(u * (hi - lo)).astype(np.int64)
        return (Ts[idx], Aa[idx], Bb[idx]) if reps else Ts[idx]
    return sample, (hi - lo)
R4, R5 = 60, 200
NULL4, POOLSZ = {}, {}
s4, sz = make_sampler(pools["S23"], P4); NULL4["S23"] = s4(R4); POOLSZ["S23"] = sz
print("  disjoint-window pool sizes (S23): median %d, min %d ; at norm ~1e4: %d, ~1e6: %d" % (np.median(POOLSZ["S23"]), POOLSZ["S23"].min(), np.median(POOLSZ["S23"][(P4 > 9e3) & (P4 < 1.1e4)]), np.median(POOLSZ["S23"][(P4 > 9e5) & (P4 < 1.1e6)])))
# Cramer nulls on the sieved lattice
def cramer_build(mask, R, label):
    idx0 = np.nonzero(mask & (LN <= 4000000))[0]; SN_, ST_, SA_, SB_ = LN[idx0], LT[idx0], LA[idx0], LB[idx0]
    hq = np.maximum(200.0, 0.05 * SN_); lo_n = np.maximum(SN_ - hq, 7.0); hi_n = np.minimum(SN_ + hq, 4000000.0)
    npr = np.searchsorted(P4, hi_n, "right") - np.searchsorted(P4, lo_n, "left"); nS = np.searchsorted(SN_, hi_n, "right") - np.searchsorted(SN_, lo_n, "left")
    Q_ = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
    print("  Cramer null %s: pool %d points <= 4e6 ; q(n): %.3f at n~1e3, %.3f at 1e4, %.3f at 1e5, %.3f at 1e6, %.3f at 4e6 ; sum q = %.0f (N4 = %d)" % (
        label, len(SN_), *[float(np.median(Q_[(SN_ > 0.9 * x) & (SN_ < 1.1 * x)])) for x in (1e3, 1e4, 1e5, 1e6, 3.9e6)], Q_.sum(), N4))
    T_, A_, B_ = np.empty((R, N4)), np.empty((R, N4), dtype=np.int64), np.empty((R, N4), dtype=np.int64); lens = []; lastn = []
    for r in range(R):
        idx = np.nonzero(rng.random(len(SN_)) < Q_)[0]; lens.append(len(idx)); assert len(idx) >= N4, len(idx)
        idx = idx[:N4]; T_[r] = ST_[idx]; A_[r] = SA_[idx]; B_[r] = SB_[idx]; lastn.append(int(SN_[idx[-1]]))
    print("    replicates %d, lengths %d .. %d, truncated to N4 (norm of the N4-th point %d .. %d vs prime %d)" % (R, min(lens), max(lens), min(lastn), max(lastn), P4[-1]))
    return T_, A_, B_, (SN_, ST_, SA_, SB_, Q_)
NULL4["CR"], CRA, CRB, (SN, ST, SA_, SB_, Q) = cramer_build(pools["CR"], R4, "CR (no ray points)")
NULL4["CRp"], _, _, _ = cramer_build(pools["CRp"], R4, "CRp (primitive)")
print("  points on the unit ray (b = 0, norm a^2 coprime to 6) up to 4e6: %d ; these are in S23 but not in CR" % int(np.sum(cop6 & (LN > 3) & (LB == 0) & (LN <= 4000000))))
CN4 = {k: c_of(v.ravel(), grid, cg).reshape(R4, N4) for k, v in NULL4.items()}
NULL5 = {k: v[:, :N] for k, v in NULL4.items()}; CN5 = {k: v[:, :N] for k, v in CN4.items()}
U_iid = rng.random((R5, N)); C_iid = c_of(U_iid.ravel(), grid, cg).reshape(R5, N)
U4 = rng.random((R4, N4)); C4_iid = c_of(U4.ravel(), grid, cg).reshape(R4, N4)
perm_idx = np.array([rng.permutation(N) for _ in range(R5)]); C_perm = C[perm_idx]
C4_perm = np.array([C4[rng.permutation(N4)] for _ in range(R4)])
TS, CS = NULL4["CR"], CN4["CR"]; TS5, CS5 = NULL5["CR"], CN5["CR"]        # primary lattice null (Cramer)
TD, CD = NULL4["S23"], CN4["S23"]; TD5, CD5 = NULL5["S23"], CN5["S23"]    # disjoint-window null
TP, CP = NULL4["CRp"], CN4["CRp"]
print("  nulls built: iid (R=%d / %d), permuted, lattice CR, CRp and S23 (R=%d)   [%.0f s]" % (R5, R4, R4, time.time() - t0))

# ------------------------------------------------------------------ G1 exclusion zone and the innermost lines
print("\n=== G1: exclusion zone around theta6 = 0 and the innermost line families ===")
EXC_PI = 12 * 0.5 / (2 * math.pi)                  # 0.9549/sqrt p : line 3t^2+3t+1 (distance 1/2 from a pi-ray)
EXC_UNIT = 12 * (math.sqrt(3) / 2) / (2 * math.pi)  # 1.654/sqrt p : line a^2-a+1 (distance sqrt3/2 from a unit ray)
# Bateman-Horn constants of the two line families relative to the generic lattice point (prime fraction 1.654/log x):
def bh_constant(coeffs, lmax=20000):
    """prod_l (1 - rho(l)/l)/(1 - 1/l) for f(t) = c2 t^2 + c1 t + c0 (number of roots mod l by brute force for small l,
    by quadratic residuosity above 50)"""
    c2, c1, c0 = coeffs; C = 1.0
    sieve = bytearray([1]) * (lmax + 1); sieve[0] = sieve[1] = 0
    for i in range(2, int(lmax ** .5) + 1):
        if sieve[i]: sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    for l in range(2, lmax + 1):
        if not sieve[l]: continue
        if l <= 50: rho = sum((c2 * t * t + c1 * t + c0) % l == 0 for t in range(l))
        else:
            D = (c1 * c1 - 4 * c2 * c0) % l
            rho = 1 if D == 0 else (2 if pow(D, (l - 1) // 2, l) == 1 else 0)
        C *= (1 - rho / l) / (1 - 1 / l)
    return C
C_gen = 3 * math.sqrt(3) / math.pi                                   # 1.654 = 1/L(1, chi_-3): generic prime fraction x log x
C_pi1 = bh_constant((3, 3, 1)); C_u1 = bh_constant((1, -1, 1))
print("  Bateman-Horn constants: 3t^2+3t+1 : %.3f (x%.2f generic) ; a^2-a+1 : %.3f (x%.2f generic) ; generic lattice point %.3f" % (C_pi1, C_pi1 / C_gen, C_u1, C_u1 / C_gen, C_gen))
# density of pool points on the two lines relative to the pool average (per unit norm): line points 1/sqrt(3n) and 1/sqrt(n)
# (two lines each, in the sector); pool points 0.6046 * frac
line_pi = np.abs(PHI4 * np.sqrt(P4) - EXC_PI) < 0.05; line_u = np.abs(PHI4 * np.sqrt(P4) - EXC_UNIT) < 0.05
G1 = {"decades": []}
print("  norm decade        n   min phi6*sqrt(p) | on 3t^2+3t+1: primes   CR    CRp    S23    BH  | on a^2-a+1: primes   CR    CRp    S23    BH")
edges = [7, 100, 1000, 10000, 100000, 1000000, 4000001]
for a, b in zip(edges[:-1], edges[1:]):
    s = (P4 >= a) & (P4 < b); sp = np.sqrt(P4[s].astype(float)); m = float(np.min(PHI4[s] * sp))
    row = dict(lo=a, hi=b, n=int(s.sum()), min_phi_sqrtp=m)
    for nm, line, exc, Cline, dens in (("pi1", line_pi, EXC_PI, C_pi1, 1 / math.sqrt(3)), ("u1", line_u, EXC_UNIT, C_u1, 1.0)):
        row[nm + "_primes"] = float(line[s].mean())
        for k in NULL4: row[nm + "_" + k] = float(np.mean(np.abs(fold(NULL4[k][:, s]) * sp - exc) < 0.05))
        # BH prediction for the fraction of split primes on the line: (C_line/C_gen) * (line points per unit norm)/(all points per unit norm)
        row[nm + "_BH"] = float(np.mean((Cline / C_gen) * (dens / np.sqrt(P4[s])) / (math.pi / (3 * math.sqrt(3)))))
    G1["decades"].append(row)
    print("  [%7d, %7d) %6d   %6.3f          |  %.4f %.4f %.4f %.4f %.4f |  %.4f %.4f %.4f %.4f %.4f" % (
        a, b, s.sum(), m, row["pi1_primes"], row["pi1_CR"], row["pi1_CRp"], row["pi1_S23"], row["pi1_BH"], row["u1_primes"], row["u1_CR"], row["u1_CRp"], row["u1_S23"], row["u1_BH"]))
tot = dict(n_pi1=int(line_pi.sum()), n_u1=int(line_u.sum()))
for nm, line, exc, Cline, dens in (("pi1", line_pi, EXC_PI, C_pi1, 1 / math.sqrt(3)), ("u1", line_u, EXC_UNIT, C_u1, 1.0)):
    bh = float(np.sum((Cline / C_gen) * (dens / np.sqrt(P4)) / (math.pi / (3 * math.sqrt(3)))))
    nulls = {k: float(np.mean(np.sum(np.abs(fold(NULL4[k]) * np.sqrt(P4) - exc) < 0.05, axis=1))) for k in NULL4}
    tot[nm] = dict(primes=int(line.sum()), BH=bh, **nulls)
    print("  total primes <= 4e6 on the %s line: %d ; Bateman-Horn %.0f ; nulls: %s" % ("3t^2+3t+1" if nm == "pi1" else "a^2-a+1", line.sum(), bh, ", ".join("%s %.0f" % kv for kv in nulls.items())))
G1["totals"] = tot
cmax = {int(x): float(model_count(EXC_PI / math.sqrt(x))) for x in (1e3, 1e4, 1e5, 1e6, 4e6)}
print("  model count at the exclusion boundary c(0.955/sqrt p): " + ", ".join("p=%g: %.0f" % (k, v) for k, v in cmax.items()) + "  (c(0) = %.0f)" % model_count(1e-6))
G1["cmax"] = cmax
# mean-count weight of the two innermost lines (primes): sum over line primes of (c - c0) / N, at N = 16892 and 141448
for n in (N, N4):
    w1 = float(np.sum((C4[:n] - c0)[line_pi[:n] | line_u[:n]]) / n); G1["bias_weight_lines_N%d" % n] = w1
    print("  the two innermost lines alone contribute %+.1f to (mean c - c0) at N = %d (%d primes)" % (w1, n, (line_pi[:n] | line_u[:n]).sum()))
# static density near 0 (folded), fine bins, N = 4e6 set: primes vs S23 vs uniform
fb = np.arange(0, 0.0601, 0.002); hp = np.histogram(PHI4, fb)[0]
hl = np.array([np.histogram(fold(TS[k]), fb)[0] for k in range(R4)]); hu = N4 * 2 * 0.002
hd = np.array([np.histogram(fold(TD[k]), fb)[0] for k in range(R4)])
print("  folded-angle density near 0, N = %d (uniform expectation %.0f per bin of 0.002):  bin: primes | CR mean [5,95] | z | S23 mean" % (N4, hu))
G1d = []
for k in range(len(fb) - 1):
    z = (hp[k] - hl[:, k].mean()) / max(hl[:, k].std(), 1.0)
    G1d.append(dict(lo=float(fb[k]), hi=float(fb[k + 1]), primes=int(hp[k]), CR_mean=float(hl[:, k].mean()), CR_band=band(hl[:, k]), z=float(z), S23_mean=float(hd[:, k].mean())))
    if k < 6 or k % 5 == 0: print("    [%.3f,%.3f) %5d | %6.0f [%5.0f,%5.0f] | %+5.1f | %6.0f" % (fb[k], fb[k + 1], hp[k], hl[:, k].mean(), *band(hl[:, k]), z, hd[:, k].mean()))
G1["density_near0"] = dict(uniform_per_bin=float(hu), bins=G1d)
OUT["G1"] = G1

# ------------------------------------------------------------------ E5' running mean vs N against lattice nulls
print("\n=== E5': running mean of c vs N: primes vs iid and the lattice nulls ===")
Ns4 = np.arange(1, N4 + 1)
run_p = np.cumsum(C4) / Ns4; run_iid = np.cumsum(C4_iid, axis=1) / Ns4
run_null = {k: np.cumsum(v, axis=1) / Ns4 for k, v in CN4.items()}
checkpoints = [59, 200, 500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448]
print("  %7s %9s | %7s | %-23s | %-28s | %-23s | %-23s" % ("N", "x", "primes", "iid mean [5,95]", "CR mean [5,95]  p", "CRp mean [5,95]", "S23 mean [5,95]"))
E5 = []
for n in checkpoints:
    i = n - 1; row = dict(N=n, x=int(P4[i]), primes=float(run_p[i] - c0), iid=float(run_iid[:, i].mean() - c0), iid_band=[v - c0 for v in band(run_iid[:, i])], p_iid=pct(run_iid[:, i], run_p[i]))
    for k in NULL4: row[k] = float(run_null[k][:, i].mean() - c0); row[k + "_band"] = [v - c0 for v in band(run_null[k][:, i])]; row["p_" + k] = pct(run_null[k][:, i], run_p[i])
    E5.append(row)
    print("  %7d %9d | %+7.1f | %+6.1f [%+6.1f,%+6.1f] | %+6.1f [%+6.1f,%+6.1f] %.2f | %+6.1f [%+6.1f,%+6.1f] | %+6.1f [%+6.1f,%+6.1f]" % (
        n, row["x"], row["primes"], row["iid"], *row["iid_band"], row["CR"], *row["CR_band"], row["p_CR"], row["CRp"], *row["CRp_band"], row["S23"], *row["S23_band"]))
OUT["E5_running_mean"] = E5
lo_i, hi_i = np.percentile(run_iid, [5, 95], axis=0); lo_l, hi_l = np.percentile(run_null["CR"], [5, 95], axis=0)
out_iid = float(np.mean(((run_p < lo_i) | (run_p > hi_i))[29:])); out_l = float(np.mean(((run_p < lo_l) | (run_p > hi_l))[29:]))
res = run_p - run_null["CR"].mean(axis=0); sdn = run_null["CR"].std(axis=0)
print("  fraction of N >= 30 where the prime running mean is outside the 90%% band: iid null %.3f ; CR null %.3f  (expected 0.10)" % (out_iid, out_l))
print("  residual (primes - CR mean)/sd(CR) averaged over N in [1e3,1e4]: %+.2f ; [1e4,1e5]: %+.2f ; [1e5,N4]: %+.2f" % (np.mean((res / sdn)[999:10000]), np.mean((res / sdn)[9999:100000]), np.mean((res / sdn)[99999:])))
OUT["E5_outside_band"] = dict(iid=out_iid, CR=out_l, resid_z_1e3_1e4=float(np.mean((res / sdn)[999:10000])), resid_z_1e4_1e5=float(np.mean((res / sdn)[9999:100000])), resid_z_1e5_up=float(np.mean((res / sdn)[99999:])))
print("  sqrt(N)|W_m(N)|: primes vs CR null [5,95] and S23 mean (iid expectation sqrt(pi)/2 = 0.886)")
Wm = {}
for n in (16892, 141448):
    row = {}
    for m in (1, 2, 3, 4, 6, 12):
        wp = abs(np.exp(2j * np.pi * m * T4[:n]).sum()) / math.sqrt(n); wl = np.abs(np.exp(2j * np.pi * m * TS[:, :n]).sum(axis=1)) / math.sqrt(n)
        wd = np.abs(np.exp(2j * np.pi * m * TD[:, :n]).sum(axis=1)) / math.sqrt(n)
        row[m] = dict(primes=float(wp), CR_band=band(wl), CR_mean=float(wl.mean()), p=pct(wl, wp), S23_mean=float(wd.mean()))
    Wm[n] = row
    print("    N=%6d: " % n + " ; ".join("m=%d %.2f (CR %.2f [%.2f,%.2f]; S23 %.2f)" % (m, row[m]["primes"], row[m]["CR_mean"], *row[m]["CR_band"], row[m]["S23_mean"]) for m in row))
OUT["E5_weyl"] = {str(k): {str(m): v for m, v in d.items()} for k, d in Wm.items()}

# ------------------------------------------------------------------ E1' block variance vs B against all nulls
print("\n=== E1': variance across blocks of the block-mean count: primes / iid, / permuted, / CR, / CRp ===")
E1 = {}
for label, Cx, Ciid, Cperm, Cl, Cd in (("4e5", C, C_iid, C_perm, CS5, CP[:, :N]), ("4e6", C4, C4_iid, C4_perm, CS, CP)):
    print("  --- norm <= %s (N = %d): marginal var(c) primes / CR = %.3f [%.3f, %.3f] ; / CRp = %.3f ; / iid = %.3f ---" % (label, len(Cx), Cx.var() / Cl.var(axis=1).mean(), *[Cx.var() / v for v in band(Cl.var(axis=1))[::-1]], Cx.var() / Cd.var(axis=1).mean(), Cx.var() / Ciid.var(axis=1).mean()))
    print("  %5s %6s | %-25s | %-25s | %-25s | %-14s" % ("B", "blocks", "ratio iid [null 5,95] p", "ratio perm [null 5,95] p", "ratio CR [null 5,95] p", "ratio CRp  p"))
    E1[label] = {"marginal_var_ratio_CR": float(Cx.var() / Cl.var(axis=1).mean()), "marginal_var_ratio_CRp": float(Cx.var() / Cd.var(axis=1).mean()), "marginal_var_ratio_iid": float(Cx.var() / Ciid.var(axis=1).mean())}
    for B in (25, 50, 100, 200, 500, 1000, 2000, 5000):
        if len(Cx) // B < 6: continue
        v = block_var(Cx, B); vi = block_var_rows(Ciid, B); vp = block_var_rows(Cperm, B); vl = block_var_rows(Cl, B); vd = block_var_rows(Cd, B)
        e = dict(blocks=len(Cx) // B, V=v)
        for nm, vn in (("iid", vi), ("perm", vp), ("CR", vl), ("CRp", vd)):
            e["ratio_" + nm] = float(v / vn.mean()); e["band_" + nm] = [float(b / vn.mean()) for b in band(vn)]; e["p_" + nm] = pct(vn, v)
        E1[label][B] = e
        print("  %5d %6d | %6.3f [%5.3f,%5.3f] %.2f | %6.3f [%5.3f,%5.3f] %.2f | %6.3f [%5.3f,%5.3f] %.2f | %6.3f %.2f" % (
            B, e["blocks"], e["ratio_iid"], *e["band_iid"], e["p_iid"], e["ratio_perm"], *e["band_perm"], e["p_perm"], e["ratio_CR"], *e["band_CR"], e["p_CR"], e["ratio_CRp"], e["p_CRp"]))
OUT["E1"] = {k: {str(B): v for B, v in d.items()} for k, d in E1.items()}
print("  per chunk of 17681 primes (4e6 set): B=25 ratio vs CR ; lag-1 acf of c (primes) vs CR band (CR with duplicate-angle pair terms dropped) and S23 band")
CH = 17681; chunks = []
for k in range(8):
    s = slice(k * CH, (k + 1) * CH); v = block_var(C4[s], 25); vl = block_var_rows(CS[:, s], 25)
    a1 = acf1(C4[s]); al = np.array([acf1_nodup(CS[r, s], TS[r, s]) for r in range(R4)]); ad = np.array([acf1(CD[r, s]) for r in range(R4)])
    chunks.append(dict(chunk=k, norm_lo=int(P4[s.start]), norm_hi=int(P4[s.stop - 1]), ratio25_CR=float(v / vl.mean()), band25=[float(b / vl.mean()) for b in band(vl)], acf1=a1, acf1_CR_band=band(al), acf1_S23_band=band(ad)))
    print("    chunk %d norms [%7d, %7d]: B=25 ratio %.3f [%.3f, %.3f] ; acf1 %+.4f (CR [%+.4f, %+.4f] ; S23 [%+.4f, %+.4f])" % (k, chunks[-1]["norm_lo"], chunks[-1]["norm_hi"], chunks[-1]["ratio25_CR"], *chunks[-1]["band25"], a1, *chunks[-1]["acf1_CR_band"], *chunks[-1]["acf1_S23_band"]))
OUT["E1_chunks"] = chunks

# ------------------------------------------------------------------ G3 aligned pairs
print("\n=== G3: aligned pairs -- minimal lattice displacement between primes of small norm gap ===")
UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
def min_disp_norm(ai, bi, aj, bj):
    best = None
    for conj in (False, True):
        a0, b0 = (ai, bi) if not conj else (ai - bi, -bi)
        for c, d in UNITS:
            ua, ub = a0 * c - b0 * d, a0 * d + b0 * c - b0 * d
            wa, wb = aj - ua, bj - ub; nw = wa * wa - wa * wb + wb * wb
            best = nw if best is None else np.minimum(best, nw)
    return best
pi_, pj_ = [], []
for lag in range(1, 40):
    d = P4[lag:] - P4[:-lag]; sel = d <= 60
    if not sel.any(): break
    ii = np.nonzero(sel)[0]; pi_.append(ii); pj_.append(ii + lag)
pi_ = np.concatenate(pi_); pj_ = np.concatenate(pj_); gap = P4[pj_] - P4[pi_]
NW = min_disp_norm(A4[pi_], B4[pi_], A4[pj_], B4[pj_])
# chance rate: S23 pool points drawn in the two primes' own disjoint windows (independent)
sampS23, _ = make_sampler(pools["S23"], P4)
_, RA, RB = sampS23(1, reps=True); RA, RB = RA[0], RB[0]
_, SA, SB = sampS23(1, reps=True); SA, SB = SA[0], SB[0]
NW_null = min_disp_norm(RA[pi_], RB[pi_], SA[pj_], SB[pj_])
logC4 = np.log(C4)
G3 = {}
print("  %4s %6s | frac N(w)<=4g: primes / chance  | by norm: p>=1e5 primes/chance   p>=1e6 primes/chance | corr(log c): all  w/o(<=12)  w/o(<=g)  w/o(<=4g)  perm sd | corr c: all -> w/o(<=4g)")
for g in (6, 12, 18, 24, 30, 36, 42, 48, 54, 60):
    s = gap == g
    if s.sum() < 100: continue
    nw = NW[s]; nwn = NW_null[s]; i, j = pi_[s], pj_[s]; pp = P4[i]
    def fr(mask_p, K): return float(np.mean(nw[mask_p] <= K)), float(np.mean(nwn[mask_p] <= K))
    row = dict(pairs=int(s.sum()))
    for K, nm in ((12, "12"), (g, "g"), (4 * g, "4g")):
        row["frac_close_" + nm], row["chance_close_" + nm] = fr(np.ones(len(nw), bool), K)
    row["frac_close_4g_p1e5"], row["chance_close_4g_p1e5"] = fr(pp >= 1e5, 4 * g); row["frac_close_4g_p1e6"], row["chance_close_4g_p1e6"] = fr(pp >= 1e6, 4 * g)
    row["n_p1e5"] = int((pp >= 1e5).sum()); row["n_p1e6"] = int((pp >= 1e6).sum())
    row["corr_logc_all"] = float(np.corrcoef(logC4[i], logC4[j])[0, 1])
    for K, nm in ((12, "12"), (g, "g"), (4 * g, "4g")):
        m = nw > K; row["corr_logc_wo_" + nm] = float(np.corrcoef(logC4[i][m], logC4[j][m])[0, 1])
    rp = np.array([np.corrcoef(logC4[rng.permutation(N4)[i]], logC4[rng.permutation(N4)[j]])[0, 1] for _ in range(60)]); row["perm_sd"] = float(rp.std())
    row["corr_c_all"] = float(np.corrcoef(C4[i], C4[j])[0, 1]); row["corr_c_wo_4g"] = float(np.corrcoef(C4[i][nw > 4 * g], C4[j][nw > 4 * g])[0, 1])
    cl = nw <= 4 * g; row["mean_phi6_close"] = float(PHI4[i][cl].mean()); row["frac_close_phi6_lt_0_05"] = float(np.mean(PHI4[i][cl] < 0.05))
    row["Nw_hist_le_4g"] = {int(k): int(np.sum(nw == k)) for k in np.unique(nw[cl])}
    G3[g] = row
    print("  %4d %6d |   %.4f / %.4f              |   %.4f/%.4f (n=%5d)   %.4f/%.4f (n=%5d) | %+.4f  %+.4f  %+.4f  %+.4f  %.4f | %+.3f -> %+.3f   [close pairs: mean phi6 %.3f, %.0f%% < .05]" % (
        g, row["pairs"], row["frac_close_4g"], row["chance_close_4g"], row["frac_close_4g_p1e5"], row["chance_close_4g_p1e5"], row["n_p1e5"], row["frac_close_4g_p1e6"], row["chance_close_4g_p1e6"], row["n_p1e6"],
        row["corr_logc_all"], row["corr_logc_wo_12"], row["corr_logc_wo_g"], row["corr_logc_wo_4g"], row["perm_sd"], row["corr_c_all"], row["corr_c_wo_4g"], row["mean_phi6_close"], 100 * row["frac_close_phi6_lt_0_05"]))
print("  N(w) histogram of close pairs at gap 6 (<= 24): %s ; gap 36: %s" % (G3[6]["Nw_hist_le_4g"], G3[36]["Nw_hist_le_4g"]))
OUT["G3_gaps"] = {str(k): v for k, v in G3.items()}
# consecutive pairs
nw1 = min_disp_norm(A4[:-1], B4[:-1], A4[1:], B4[1:]); g1 = P4[1:] - P4[:-1]
nw1n = min_disp_norm(RA[:-1], RB[:-1], SA[1:], SB[1:])
nw1c = min_disp_norm(CRA[0, :-1], CRB[0, :-1], CRA[0, 1:], CRB[0, 1:])
y = C4 - C4.mean(); den = np.sum(y * y); prod = y[:-1] * y[1:]
cons = {}
for K, nm in ((12, "12"), (None, "4g")):
    cl = (nw1 <= 12) if K == 12 else (nw1 <= 4 * g1); cln = (nw1n <= 12) if K == 12 else (nw1n <= 4 * g1)
    cons[nm] = dict(n_close=int(cl.sum()), frac_close=float(cl.mean()), chance_S23=float(cln.mean()), chance_CR_1to12=float(np.mean((nw1c >= 1) & (nw1c <= 12))), CR_dup_frac=float(np.mean(nw1c == 0)), acf1_all=float(prod.sum() / den), acf1_wo=float(prod[~cl].sum() / den), share=float(prod[cl].sum() / prod.sum()))
    print("  consecutive split primes <= 4e6 (%d pairs): close (N(w) <= %s): %d (%.4f ; chance S23 %.4f%s) ; lag-1 acf of c: all %+.4f -> %+.4f without close-pair terms (they carry %.0f%%) ; CR null (dup pairs dropped) [%+.4f, %+.4f] ; S23 null [%+.4f, %+.4f]" % (
        len(nw1), nm if K else "4*gap", cl.sum(), cl.mean(), cln.mean(), (", CR %.4f with 1 <= N(w) <= 12 (plus %.4f exact duplicates, N(w) = 0)" % (cons[nm]["chance_CR_1to12"], cons[nm]["CR_dup_frac"])) if K == 12 else "", cons[nm]["acf1_all"], cons[nm]["acf1_wo"], 100 * cons[nm]["share"], *band([acf1_nodup(CS[r], TS[r]) for r in range(R4)]), *band([acf1(CD[r]) for r in range(R4)])))
OUT["G3_consecutive"] = cons
cl4 = nw1 <= 4 * g1; per_chunk = []
for k in range(8):
    s = slice(k * CH, (k + 1) * CH - 1); yy = C4[k * CH:(k + 1) * CH] - C4[k * CH:(k + 1) * CH].mean(); dd = np.sum(yy * yy); pr_ = yy[:-1] * yy[1:]; cl = cl4[s]
    per_chunk.append(dict(chunk=k, acf1=float(pr_.sum() / dd), acf1_wo=float(pr_[~cl].sum() / dd), n_close=int(cl.sum()), frac_close=float(cl.mean()), chance=float((nw1n[s] <= 4 * g1[s]).mean())))
    print("    chunk %d: acf1 %+.4f -> %+.4f without the %d close pairs (frac %.4f, chance %.4f)" % (k, per_chunk[-1]["acf1"], per_chunk[-1]["acf1_wo"], cl.sum(), cl.mean(), per_chunk[-1]["chance"]))
OUT["G3_consecutive_chunks"] = per_chunk
yc = CS[0] - CS[0].mean(); dc_ = np.sum(yc * yc); prc = yc[:-1] * yc[1:]; clc12 = (nw1c >= 1) & (nw1c <= 12); dup0 = nw1c == 0
print("  the CR null (rep 0) behaves the same way: lag-1 acf %+.4f ; %+.4f after dropping its exact-duplicate pairs (%d) ; %+.4f after also dropping its close pairs (1 <= N(w) <= 12: %d pairs, %.4f)" % (
    prc.sum() / dc_, prc[~dup0].sum() / dc_, dup0.sum(), prc[~(dup0 | clc12)].sum() / dc_, clc12.sum(), clc12.mean()))
OUT["G3_CR_check"] = dict(acf1=float(prc.sum() / dc_), acf1_wo=float(prc[~clc12].sum() / dc_), n_close=int(clc12.sum()))
big = np.nonzero(cl4)[0]; big = big[np.argsort(-(C4[big] * C4[big + 1]))][:6]
print("  examples (largest c*c'): " + " ; ".join("(%d,%d) reps (%d,%d),(%d,%d) phi6*sqrt(p) %.2f,%.2f c %.0f,%.0f N(w)=%d" % (
    P4[i], P4[i + 1], A4[i], B4[i], A4[i + 1], B4[i + 1], PHI4[i] * math.sqrt(P4[i]), PHI4[i + 1] * math.sqrt(P4[i + 1]), C4[i], C4[i + 1], nw1[i]) for i in big))

# ------------------------------------------------------------------ E2' spacing / number variance vs S23
print("\n=== E2': spacing floor and number variance, primes vs CR and S23 (norm <= 4e5, N = %d) ===" % N)
def spacings(phi):
    s = np.sort(phi); return np.diff(s) * len(phi) / 0.5
def ks_exp(s):
    s = np.sort(s); n = len(s); F = 1 - np.exp(-s); return float(max(np.max(np.arange(1, n + 1) / n - F), np.max(F - np.arange(n) / n)))
def number_variance(phi, L, nwin=4000):
    s = np.sort(phi); w = L / (2 * len(phi)); starts = np.linspace(0, 0.5 - w, nwin)
    return float((np.searchsorted(s, starts + w) - np.searchsorted(s, starts)).var())
sp = spacings(PHI); floor = 12 * (math.sqrt(3) / 2) / (2 * math.pi * 400000) * 2 * N
ts = np.sort(T); dmin_unfolded = float(min(np.diff(ts).min(), 1 - ts[-1] + ts[0]) * 2 * N)
def dedup(phi, tol=1e-8):
    s = np.sort(phi); keep = np.concatenate([[True], np.diff(s) > tol]); return s[keep]
dupfrac = float(np.mean([1 - len(dedup(fold(TS5[k]))) / N for k in range(R4)]))
print("  CR points are de-duplicated for the spacing statistics (mirror pairs / multiples at one folded angle: %.3f of the points)" % dupfrac)
spl = [spacings(dedup(fold(TS5[k]))) for k in range(R4)]; spd = [spacings(fold(TD5[k])) for k in range(R4)]; spi = [spacings(fold(U_iid[k])) for k in range(100)]
E2 = dict(floor_in_mean_units=float(floor), min_spacing_folded=float(sp.min()), min_spacing_unfolded=dmin_unfolded, frac_lt_0_1=float(np.mean(sp < 0.1)), frac_lt_0_1_CR=band([np.mean(s < 0.1) for s in spl]),
          frac_lt_0_1_S23=band([np.mean(s < 0.1) for s in spd]), frac_lt_0_1_iid=band([np.mean(s < 0.1) for s in spi]), ks=ks_exp(sp), ks_CR=band([ks_exp(s) for s in spl]), ks_S23=band([ks_exp(s) for s in spd]), ks_iid=band([ks_exp(s) for s in spi]))
print("  lattice floor on |Delta theta6| at norms <= 4e5 in units of the mean spacing 1/(2N): %.3f ; observed min: unfolded %.3f, folded %.3f (folding at 0 and 1/2 can halve it)" % (floor, dmin_unfolded, sp.min()))
print("  frac(s < 0.1): primes %.4f ; CR [%.4f, %.4f] ; S23 [%.4f, %.4f] ; iid [%.4f, %.4f]" % (E2["frac_lt_0_1"], *E2["frac_lt_0_1_CR"], *E2["frac_lt_0_1_S23"], *E2["frac_lt_0_1_iid"]))
print("  KS vs exp(-s): primes %.4f ; CR [%.4f, %.4f] ; S23 [%.4f, %.4f] ; iid [%.4f, %.4f]" % (E2["ks"], *E2["ks_CR"], *E2["ks_S23"], *E2["ks_iid"]))
E2["number_variance"] = {}
for L in (5, 20, 100, 500, 2000):
    v = number_variance(PHI, L); vl = np.array([number_variance(dedup(fold(TS5[k])), L) for k in range(R4)]); vd = np.array([number_variance(fold(TD5[k]), L) for k in range(R4)]); vi = np.array([number_variance(fold(U_iid[k]), L) for k in range(100)])
    E2["number_variance"][str(L)] = dict(primes=v, CR_band=band(vl), CR_mean=float(vl.mean()), S23_mean=float(vd.mean()), iid_band=band(vi), p_CR=pct(vl, v))
    print("  number variance, L=%4d points per window: primes %7.2f ; CR %7.2f [%7.2f, %7.2f] p=%.2f ; S23 %7.2f ; iid %7.2f [%7.2f, %7.2f]" % (L, v, vl.mean(), *band(vl), pct(vl, v), vd.mean(), vi.mean(), *band(vi)))
E2["number_variance_4e6"] = {}
for L in (100, 1000, 10000):
    v = number_variance(PHI4, L); vl = np.array([number_variance(dedup(fold(TS[k])), L) for k in range(R4)]); vd = np.array([number_variance(fold(TD[k]), L) for k in range(R4)])
    E2["number_variance_4e6"][str(L)] = dict(primes=v, CR_band=band(vl), CR_mean=float(vl.mean()), p_CR=pct(vl, v), S23_mean=float(vd.mean()))
    print("  (4e6) number variance, L=%5d: primes %8.1f ; CR %8.1f [%8.1f, %8.1f] p=%.2f ; ratio %.3f ; S23 %8.1f" % (L, v, vl.mean(), *band(vl), pct(vl, v), v / vl.mean(), vd.mean()))
OUT["E2"] = E2

# ------------------------------------------------------------------ E3' out-of-place primes, scale-free
print("\n=== E3': out-of-place primes = local z-score of earlier (symmetrised) angles within +-0.02 below -2 ===")
Wd = 0.02; NB = 500; I0 = 300; ZT = -2.0
def running_z(Tx):
    n = len(Tx); b = np.floor(Tx * NB).astype(int) % NB; b2 = np.floor((1 - Tx) * NB).astype(int) % NB
    H = np.zeros((n, NB), dtype=np.int32); H[np.arange(n), b] += 1; H[np.arange(n), b2] += 1
    Hc = np.cumsum(H, axis=0, dtype=np.int32); k = int(round(Wd * NB)); prev = Hc[I0 - 1:n - 1]
    idx = np.arange(I0, n); offs = np.arange(-k, k + 1); cols = (b[idx][:, None] + offs[None, :]) % NB
    cnt = prev[np.arange(len(idx))[:, None], cols].sum(axis=1); expect = 2.0 * idx * (2 * k + 1) / NB
    return (cnt - expect) / np.sqrt(expect)
def proximity(t, qmax=30):
    t = np.asarray(t, float); best = np.zeros_like(t)
    for q in range(1, qmax + 1): best = np.maximum(best, 1.0 / (q * q * np.maximum(np.abs(q * t - np.round(q * t)), 1e-12)))
    return best
def tongue_mask(t):
    m = np.zeros(len(t), bool)
    for q in range(1, 6):
        for h in range(0, q + 1):
            if math.gcd(h, q) == 1 or q == 1: m |= np.abs(t - h / q) < 0.01
    return m
IDX = np.arange(I0, N)
def e3_stats(Tx):
    z = running_z(Tx); o = z < ZT; cx = c_of(Tx, grid, cg)[IDX]; tx = Tx[IDX]; ph = fold(tx); tg = tongue_mask(tx)
    far = ph >= 0.03
    return dict(frac_oop=float(o.mean()), frac_oop_away_from_0=float(o[far].mean()), mean_c_oop=float(cx[o].mean()), mean_c_in=float(cx[~o].mean()),
                tongue_oop=float(tg[o].mean()), tongue_in=float(tg[~o].mean()), near0_oop=float(np.mean(ph[o] < 0.03)), median_c_oop=float(np.median(cx[o])), median_c_in=float(np.median(cx[~o])))
obs = e3_stats(T); zp = running_z(T); oop = zp < ZT
print("  primes i >= %d (n = %d): OOP %d (%.3f%%) ; OOP among primes with phi6 >= 0.03: %d of %d" % (I0, len(IDX), oop.sum(), 100 * oop.mean(), (oop & (PHI[IDX] >= 0.03)).sum(), (PHI[IDX] >= 0.03).sum()))
RE3 = 60
null_iid = [e3_stats(U_iid[k]) for k in range(RE3)]; null_perm = [e3_stats(T[perm_idx[k]]) for k in range(RE3)]; null_l = [e3_stats(TS5[k]) for k in range(RE3)]
print("  %-20s %9s | %-24s | %-24s | %-24s" % ("statistic", "primes", "iid [5,95]  p", "permuted [5,95]  p", "CR [5,95]  p"))
E3 = dict(obs=obs, I0=I0, W=Wd, zthresh=ZT)
for k in obs:
    bi, bp, bl = band([n[k] for n in null_iid]), band([n[k] for n in null_perm]), band([n[k] for n in null_l])
    E3[k] = dict(iid_band=bi, iid_p=pct([n[k] for n in null_iid], obs[k]), perm_band=bp, perm_p=pct([n[k] for n in null_perm], obs[k]), CR_band=bl, CR_p=pct([n[k] for n in null_l], obs[k]))
    print("  %-20s %9.4f | [%8.4f,%8.4f] %.2f | [%8.4f,%8.4f] %.2f | [%8.4f,%8.4f] %.2f" % (k, obs[k], *bi, E3[k]["iid_p"], *bp, E3[k]["perm_p"], *bl, E3[k]["CR_p"]))
pr = np.log(proximity(T[IDX])); Ci = C[IDX]; qs = np.quantile(pr, [0, .2, .4, .6, .8, 1.0]); qs[-1] += 1e-9
print("  by proximity quintile (log P):   n_oop   mean c oop   mean c in")
E3q = []
for a, b in zip(qs[:-1], qs[1:]):
    s = (pr >= a) & (pr < b); no = int((s & oop).sum()); co = float(Ci[s & oop].mean()) if no else float("nan"); ci = float(Ci[s & ~oop].mean())
    E3q.append(dict(lo=float(a), hi=float(b), n_oop=no, c_oop=co, c_in=ci)); print("    [%.2f, %.2f) %6d %11.1f %11.1f" % (a, b, no, co, ci))
E3["quintiles"] = E3q
ab = np.linspace(0, 0.5, 11); h_oop = np.histogram(PHI[IDX][oop], ab)[0]; h_all = np.histogram(PHI[IDX], ab)[0]
E3["oop_by_angle"] = dict(edges=ab.tolist(), oop=h_oop.tolist(), all=h_all.tolist())
print("  OOP rate by folded-angle decile: " + " ".join("[%.2f,%.2f) %.3f" % (ab[k], ab[k + 1], h_oop[k] / max(h_all[k], 1)) for k in range(10)))
# the first prime to arrive in each newly-unlocked angular bin near 0 is OOP by construction: check the OOP primes' phi6*sqrt(p)
print("  OOP primes: phi6*sqrt(p) quantiles [5,25,50,75,95]: %s  (0.955 = exclusion boundary; 1.654, 1.91, 2.86 = next lines)" % np.round(np.percentile(PHI[IDX][oop] * np.sqrt(P[IDX][oop]), [5, 25, 50, 75, 95]), 2).tolist())
OUT["E3"] = E3

print("\n=== E4: unchanged from hex_prime_regularity.py -- 59 observed counts: block-variance ratios 0.69-0.93 vs permutation, p = 0.6-0.9; lag-1 acf -0.07 (p = 0.73): nothing at n = 59 ===")

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(2, 3, figsize=(19, 10.5))
for a_ in ax.ravel(): a_.grid(True, color="#e6e6e6", lw=0.6); a_.set_axisbelow(True)
a_ = ax[0, 0]; sel = Ns4 >= 30
a_.fill_between(Ns4[sel], (lo_i - c0)[sel], (hi_i - c0)[sel], color=PAL[0], alpha=.15, label="iid uniform angles, 90% band")
a_.fill_between(Ns4[sel], (lo_l - c0)[sel], (hi_l - c0)[sel], color=PAL[1], alpha=.25, label="Cramér model on the sieved lattice (CR), 90% band")
a_.plot(Ns4[sel], (run_null["CR"].mean(axis=0) - c0)[sel], color=PAL[1], lw=1.2, label="CR mean")
a_.plot(Ns4[sel], (run_p - c0)[sel], "k-", lw=1.1, label="split primes")
a_.axhline(0, color="gray", lw=.8, ls=":"); a_.set_xscale("log"); a_.set_ylim(-120, 60); a_.set_xlim(30, N4)
a_.set_xlabel("N (split primes in norm order)"); a_.set_ylabel("running mean of model count  −  c₀"); a_.legend(fontsize=8, loc="lower right")
a_.set_title("E5': the 'convergence from below' is reproduced by random lattice points\n(prime curve outside iid band %.0f%% of N; outside lattice band %.0f%%)" % (100 * out_iid, 100 * out_l), fontsize=10)
a_ = ax[0, 1]; Bl = sorted(k for k in E1["4e6"] if isinstance(k, int))
for nm, col, lab in (("iid", PAL[0], "primes / iid"), ("perm", PAL[2], "primes / permuted primes"), ("CR", PAL[1], "primes / lattice Cramér null CR")):
    a_.fill_between(Bl, [E1["4e6"][b]["band_" + nm][0] for b in Bl], [E1["4e6"][b]["band_" + nm][1] for b in Bl], color=col, alpha=.12)
    a_.plot(Bl, [E1["4e6"][b]["ratio_" + nm] for b in Bl], "o-", color=col, lw=1.5, ms=5, label=lab)
a_.axhline(1, color="k", lw=.6); a_.set_xscale("log"); a_.set_xlabel("block length B (primes)"); a_.set_ylabel("variance of block means, ratio to null mean")
a_.legend(fontsize=8); a_.set_title("E1': block-mean variance of c over the %d primes ≤ 4·10⁶\n(bands: 90%% range of the null's own ratio)" % N4, fontsize=10)
a_ = ax[0, 2]; mid = 0.5 * (fb[1:] + fb[:-1])
a_.fill_between(mid, hl.min(axis=0), hl.max(axis=0), color=PAL[1], alpha=.25, label="CR lattice null (range of 60 reps)")
a_.plot(mid, hl.mean(axis=0), color=PAL[1], lw=1.5, label="CR mean")
a_.plot(mid, hp, "k-", lw=1.5, label="split primes ≤ 4·10⁶")
a_.axhline(hu, color=PAL[0], lw=1.2, ls="--", label="uniform")
for x_, lab in ((1e4, "10⁴"), (1e5, "10⁵"), (1e6, "10⁶")): a_.axvline(EXC_PI / math.sqrt(x_), color="gray", lw=.7, ls=":"); a_.text(EXC_PI / math.sqrt(x_), hu * 0.15, "p=%s" % lab, rotation=90, fontsize=7, color="gray", ha="right")
a_.set_xlabel("folded angle φ₆ = min(θ₆, 1−θ₆)"); a_.set_ylabel("primes per bin of 0.002"); a_.legend(fontsize=8, loc="lower right"); a_.set_ylim(0, hu * 1.25)
a_.set_title("G1: exclusion zone |θ₆| ≥ 0.955/√p — primes vs lattice null near θ₆ = 0", fontsize=10)
a_ = ax[1, 0]; gs = sorted(G3); xs = np.arange(len(gs))
a_.bar(xs - 0.2, [G3[g]["corr_logc_all"] for g in gs], width=0.38, color=PAL[0], label="all prime pairs with this norm gap")
a_.bar(xs + 0.2, [G3[g]["corr_logc_wo_4g"] for g in gs], width=0.38, color=PAL[1], label="excluding pairs with lattice displacement N(w) ≤ 4·gap")
a_.errorbar(xs - 0.2, [G3[g]["corr_logc_all"] for g in gs], yerr=[2 * G3[g]["perm_sd"] for g in gs], fmt="none", ecolor="k", lw=.8, capsize=2)
a_.axhline(0, color="k", lw=.6); a_.set_xticks(xs); a_.set_xticklabels(["%d\n%.1f%%" % (g, 100 * G3[g]["frac_close_4g"]) for g in gs], fontsize=8)
a_.set_xlabel("norm gap N(p′) − N(p)   (second line: share of pairs that are lattice-close)"); a_.set_ylabel("corr(log c(p), log c(p′))"); a_.legend(fontsize=8)
a_.set_title("G3: the small-gap count correlation is carried by prime pairs on lattice lines\n(error bars: ±2 sd of the permutation null)", fontsize=10)
a_ = ax[1, 1]; xs = np.arange(8)
a_.fill_between(xs, [chunks[k]["acf1_CR_band"][0] for k in range(8)], [chunks[k]["acf1_CR_band"][1] for k in range(8)], color=PAL[1], alpha=.2, label="CR lattice null (duplicate-angle pairs dropped), 90% band")
a_.plot(xs, [per_chunk[k]["acf1"] for k in range(8)], "o-", color=PAL[0], label="lag-1 autocorrelation of c (primes)")
a_.plot(xs, [per_chunk[k]["acf1_wo"] for k in range(8)], "s--", color=PAL[2], label="same, dropping lattice-close consecutive pairs")
a_.axhline(0, color="k", lw=.6); a_.set_xticks(xs); a_.set_xticklabels(["%.0e–\n%.0e" % (chunks[k]["norm_lo"], chunks[k]["norm_hi"]) for k in range(8)], fontsize=7)
a_.set_xlabel("norm range (chunks of 17681 split primes)"); a_.set_ylabel("lag-1 autocorrelation"); a_.legend(fontsize=8)
a_.set_title("G3: short-range correlation of consecutive counts grows with norm\nand is removed by dropping lattice-aligned pairs", fontsize=10)
a_ = ax[1, 2]
Ls = sorted(int(k) for k in E2["number_variance"]); nvp = [E2["number_variance"][str(L)]["primes"] for L in Ls]; nvl = [E2["number_variance"][str(L)]["CR_mean"] for L in Ls]
a_.fill_between(Ls, [E2["number_variance"][str(L)]["CR_band"][0] for L in Ls], [E2["number_variance"][str(L)]["CR_band"][1] for L in Ls], color=PAL[1], alpha=.2, label="CR lattice null, 90% band")
a_.plot(Ls, nvl, "-", color=PAL[1], lw=1.2, label="CR mean")
a_.plot(Ls, Ls, ":", color=PAL[0], lw=1.2, label="Poisson (variance = L)")
a_.plot(Ls, nvp, "ko-", lw=1.5, label="split primes ≤ 4·10⁵")
a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlabel("L = mean number of prime angles per window"); a_.set_ylabel("variance of the window count"); a_.legend(fontsize=8)
a_.set_title("E2': number variance of prime angles — sub-Poisson and below the lattice null\n(this part survives; cf. Rudnick–Waxman 2019 for Gaussian primes)", fontsize=10)
plt.tight_layout(); fig.savefig(os.path.join(HERE, "hex_prime_regularity2.png"), dpi=125)
json.dump(OUT, open(os.path.join(HERE, "hex_prime_regularity2.json"), "w"), indent=1, default=float)
print("\nwrote hex_prime_regularity2.png, hex_prime_regularity2.json  (%.0f s)" % (time.time() - t0))
