"""verify_prime-angles-null_0.py -- skeptical re-check of claim (a) of prime_angles_null.py (Z[i] workflow, 2026-10-03).

Claim (a): theta4 of the 141,502 split Gaussian primes <= 4e6 is equidistributed with sub-random large-scale
fluctuations (KS sqrt(N) D_N = 0.387 vs lattice-Cramer null 0.80 and iid 0.835; Weyl sums sqrt(N)|S_m|, m = 1..12,
all below the null mean), Hecke bookkeeping e^{2 pi i m theta4} = conj chi_{2m}(p), chi_1 <-> LMFDB 4.5.b.a.

What this script does INDEPENDENTLY of the build script (nothing imported from prime_angles_null.py):
  1. conventions: theta4 = 1 - 4 arg p / pi on the cached representatives, theta4(pbar) = 1 - theta4(p),
     e^{2 pi i theta4} = conj (p/|p|)^8, chi_m((alpha)) = (alpha/|alpha|)^{4m} unit-invariant, |A - B| odd.
  2. KS sqrt(N) D_N at several N with the asymptotic Kolmogorov p-value (iid).
  3. Weyl sums of theta4 and the full prime-ideal character sums, m = 1..12, recomputed.
  4. Own lattice Cramer null: pool (a, b), a > b > 0, a + b odd, a^2 + b^2 <= 4e6; inclusion probability
     q(n) = #primes[n-h, n+h] / #pool[n-h, n+h] with h = max(300, 0.1 n) (build used 0.05 n, 200, and a 1.01 factor
     plus truncation to N4 -- deliberately different); R = 300 replicas, each kept at its own size.  Variants CRp
     (primitive points) and CR3 (3 does not divide both coordinates), R = 100.  Also iid uniform, R = 300.
     Joint statistics over m = 1..12 (pre-registered here, not chosen after looking):
        J_mean = mean_m sqrt(N)|S_m|,  J_sq = sum_m N|S_m|^2 (iid: Gamma(12,1)),  J_below = #{m: sqrt(N)|S_m| < 0.886}
     and the same for the ideal sums (I_sq iid: chi^2_12).  Monte-Carlo p-values = fraction of null replicas at or
     below the observed value (one-sided, 'sub-random' direction).  Correlation of |S_m| across m under the null.
  5. explicit-formula cross-check of chi_1 <-> 4.5.b.a: the full ideal sum S_1(x) (split primes, both conjugates,
     + inert primes p = 3 mod 4 with p^2 <= x (chi = +1) + the ramified prime (chi = -1)) against
     -sum_rho x^rho / (rho log x) over the first 10 LMFDB zeros (both signs), on a log grid of x in [1e5, 4e6].
  6. the same Weyl statistics on the Eisenstein cache (theta6 = {-6 arg p / pi}), to test the sentence
     'Z[i] sub-randomness is spread over all m instead of concentrated at m = 1'.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_prime-angles-null_0.py
Outputs: verify_prime-angles-null_0.log / .json
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles  # noqa: E402

X = 4000000
R_CR, R_VAR, R_IID = 300, 100, 300
rng = np.random.default_rng(777001)
OUT = {}; LOG = []; t0 = time.time()
LOGF = os.path.join(HERE, "verify_prime-angles-null_0.log")


def say(s=""):
    print(s, flush=True); LOG.append(s)
    with open(LOGF, "w", encoding="utf-8") as f: f.write("\n".join(LOG) + "\n")


def ks_stat(x):
    xs = np.sort(x); n = len(xs)
    return float(math.sqrt(n) * max(np.max(np.arange(1, n + 1) / n - xs), np.max(xs - np.arange(n) / n)))


def kolmogorov_cdf(x):
    """P(K <= x), asymptotic Kolmogorov distribution."""
    if x < 0.05: return 0.0
    return float(1 - 2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * x * x) for k in range(1, 60)))


def gamma_cdf_int(s, k):
    """P(Gamma(k, 1) <= s) for integer shape k."""
    return float(1 - math.exp(-s) * sum(s ** j / math.factorial(j) for j in range(k)))


def weyl_vec(t, ms):
    n = len(t); return np.array([abs(np.exp(2j * np.pi * m * t).sum()) / math.sqrt(n) for m in ms])


def ideal_signed(u, ms):
    """2 sum_p cos(2 pi m u_p) / sqrt(2n): the chi_m sum over the SPLIT prime ideals (both conjugates), signed."""
    n = len(u); return np.array([2 * np.cos(2 * np.pi * m * u).sum() / math.sqrt(2 * n) for m in ms])


def ideal_vec(u, ms): return np.abs(ideal_signed(u, ms))


def joint(v, thr):
    return dict(mean=float(v.mean()), sq=float((v ** 2).sum()), below=int((v < thr).sum()))


def mc_p(null, obs):
    null = np.asarray(null); return float(np.mean(null <= obs))


MS = list(range(1, 13))
RAYLEIGH_MEAN = math.sqrt(math.pi) / 2; HALFNORMAL_MEAN = math.sqrt(2 / math.pi)

# ------------------------------------------------------------------ 1. conventions
P, T, A, B = load_angles(X); N = len(P)
say("verify_prime-angles-null_0.py  (Z[i], 2026-10-03)  N = %d split primes <= %d" % (N, X))
arg = np.arctan2(B.astype(float), A.astype(float))
c1 = float(np.max(np.abs(T - (1 - 4 * arg / math.pi))))
Tbar = (-4.0 * np.arctan2(-B.astype(float), A.astype(float)) / math.pi) % 1.0
c2 = float(np.max(np.abs(Tbar - (1 - T))))
z = (A + 1j * B) / np.sqrt(P.astype(float))
c3 = float(np.max(np.abs(np.exp(2j * np.pi * T) - np.conj(z ** 8))))
c4 = float(np.max(np.abs((1j * z) ** 4 - z ** 4)))
odd = bool(np.all((A - B) % 2 == 1)); wedge = bool(np.all((A > B) & (B > 0))); inrange = bool(np.all((T > 0) & (T < 1)))
say("1. conventions: max|theta4 - (1 - 4 arg p/pi)| = %.1e ; max|theta4(pbar) - (1 - theta4(p))| = %.1e ; max|e^{2 pi i theta4} - conj (p/|p|)^8| = %.1e ; chi_1 unit-invariance max|(i z)^4 - z^4| = %.1e ; |A-B| odd %s ; A > B > 0 %s ; theta4 in (0,1) %s" % (c1, c2, c3, c4, odd, wedge, inrange))
say("   -> e^{2 pi i m theta4} = conj chi_{2m}(p) with chi_m((alpha)) = (alpha/|alpha|)^{4m}: theta4 carries only the EVEN characters; the theta4 'm = 1' Weyl sum is the chi_2 sum (weight-9 form 4.9.b.a), not chi_1 (4.5.b.a)")
OUT["conventions"] = dict(err_theta4=c1, err_conj=c2, err_hecke=c3, err_unit=c4, AB_odd=odd, wedge=wedge, inrange=inrange)

# ------------------------------------------------------------------ 2. KS
say("\n2. KS sqrt(N) D_N of theta4 (one representative per prime) with the asymptotic Kolmogorov p-value under iid uniform:")
OUT["KS"] = {}
for n in (1000, 4783, 16900, 50000, 100000, N):
    k = ks_stat(T[:n]); p = kolmogorov_cdf(k); OUT["KS"][n] = dict(ks=k, p_iid=p, x=int(P[n - 1]))
    say("   N = %6d (x = %7d): sqrt(N) D_N = %.3f ; P_iid(K <= obs) = %.4f" % (n, P[n - 1], k, p))
U = 2.0 * arg / math.pi  # u = 2 theta_p / pi in (0, 1/2); ideals: u and 1 - u
k_full = ks_stat(np.concatenate([U, 1 - U])); say("   full prime-ideal set (both conjugates, u = 2 theta_p/pi, 2N = %d): sqrt(2N) D = %.3f (p_iid %.4f)" % (2 * N, k_full, kolmogorov_cdf(k_full)))
OUT["KS"]["full_ideal"] = k_full

# ------------------------------------------------------------------ 3. Weyl sums and ideal sums
W = weyl_vec(T, MS); Iv = ideal_vec(U, MS)
say("\n3. sqrt(N)|S_m| of theta4, m = 1..12: %s" % " ".join("%.2f" % v for v in W))
say("   claimed (build log): 0.32 0.40 0.42 0.24 0.41 0.20 0.57 0.44 0.64 0.73 0.71 0.83")
say("   full ideal sums |sum chi_m| / sqrt(2N), m = 1..12: %s" % " ".join("%.2f" % v for v in Iv))
say("   claimed odd m = 1,3,5,7,9,11: 0.18 0.28 0.92 0.08 0.21 0.46 ; even m: ideal sum = sqrt2 |Re S_{m/2}| -> check m=2: %.3f vs %.3f" % (Iv[1], math.sqrt(2) * abs(np.exp(2j * np.pi * T).sum().real) / math.sqrt(N)))
JW = joint(W, RAYLEIGH_MEAN); JI = joint(Iv, HALFNORMAL_MEAN)
say("   joint theta4: mean %.3f, sum of squares %.3f (iid Gamma(12,1): P(<=) = %.2e), #below Rayleigh mean 0.886: %d/12 (iid independent: 0.544^12 = %.1e)" % (JW["mean"], JW["sq"], gamma_cdf_int(JW["sq"], 12), JW["below"], (1 - math.exp(-RAYLEIGH_MEAN ** 2)) ** 12))
say("   joint ideal : mean %.3f, sum of squares %.3f (iid chi^2_12: P(<=) = %.2e), #below half-normal mean 0.798: %d/12" % (JI["mean"], JI["sq"], gamma_cdf_int(JI["sq"] / 2, 6), JI["below"]))
OUT["weyl_theta4"] = W.tolist(); OUT["ideal_sums"] = Iv.tolist(); OUT["joint_theta4"] = JW; OUT["joint_ideal"] = JI
OUT["joint_theta4"]["p_iid_sq"] = gamma_cdf_int(JW["sq"], 12); OUT["joint_ideal"]["p_iid_sq"] = gamma_cdf_int(JI["sq"] / 2, 6)

# ------------------------------------------------------------------ 4. own lattice null
say("\n4. own lattice Cramer null (pool a > b > 0, a + b odd, a^2 + b^2 <= 4e6; q(n) = local prime/pool density ratio, h = max(300, 0.1 n); no 1.01 factor, no truncation)")
As, Bs = [], []
for a in range(2, math.isqrt(X) + 1):
    b = np.arange(1, a, dtype=np.int64); n = a * a + b * b; ok = (n <= X) & ((a + b) % 2 == 1)
    if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
LA = np.concatenate(As); LB = np.concatenate(Bs); LN = LA * LA + LB * LB; o = np.argsort(LN, kind="stable"); LA, LB, LN = LA[o], LB[o], LN[o]
LT = (1 - 4 * np.arctan2(LB.astype(float), LA.astype(float)) / math.pi); LU = 2 * np.arctan2(LB.astype(float), LA.astype(float)) / math.pi
i0 = np.searchsorted(LN, P); assert np.all(LN[i0] == P) and np.all(LA[i0] == A) and np.all(LB[i0] == B)
say("   pool: %d points ; every cached prime is a pool point with the cached (A, B): True" % len(LN))
prim = np.gcd(LA, LB) == 1; not3 = ~((LA % 3 == 0) & (LB % 3 == 0))


def inclusion_prob(mask):
    SN = LN[mask]; h = np.maximum(300.0, 0.1 * SN); lo = SN - h; hi = np.minimum(SN + h, float(X))
    npr = np.searchsorted(P, hi, "right") - np.searchsorted(P, lo, "left"); nS = np.searchsorted(SN, hi, "right") - np.searchsorted(SN, lo, "left")
    return np.minimum(1.0, npr / np.maximum(nS, 1))


def run_null(mask, R, label):
    idx_all = np.nonzero(mask)[0]; Q = inclusion_prob(mask); SN = LN[idx_all]
    say("   %s: pool %d, sum q = %.0f (N = %d), median q at n ~ 1e4 / 1e6: %.3f / %.3f" % (
        label, len(idx_all), Q.sum(), N, float(np.median(Q[(SN > 9e3) & (SN < 1.1e4)])), float(np.median(Q[(SN > 9e5) & (SN < 1.1e6)]))))
    ks = np.empty(R); Wn = np.empty((R, 12)); In = np.empty((R, 12)); sizes = np.empty(R, int)
    for r in range(R):
        sel = idx_all[rng.random(len(idx_all)) < Q]; sizes[r] = len(sel)
        t = LT[sel]; u = LU[sel]; ks[r] = ks_stat(t); Wn[r] = weyl_vec(t, MS); In[r] = ideal_signed(u, MS)
    return dict(ks=ks, W=Wn, I=np.abs(In), Isigned=In, sizes=sizes)


NULLS = {"CR": run_null(np.ones(len(LN), bool), R_CR, "CR"), "CRp": run_null(prim, R_VAR, "CRp (primitive)"), "CR3": run_null(not3, R_VAR, "CR3 (3-sieved)")}
ks_iid = np.empty(R_IID); W_iid = np.empty((R_IID, 12))
for r in range(R_IID):
    t = rng.random(N); ks_iid[r] = ks_stat(t); W_iid[r] = weyl_vec(t, MS)
say("   replica sizes: CR %d .. %d (N = %d)   [%.0f s]" % (NULLS["CR"]["sizes"].min(), NULLS["CR"]["sizes"].max(), N, time.time() - t0))
obs_ks = OUT["KS"][N]["ks"]
say("   KS sqrt(N) D_N: primes %.3f | CR mean %.3f [5%% %.3f, 95%% %.3f], #replicas <= obs: %d/%d | CRp mean %.3f, %d/%d | CR3 mean %.3f, %d/%d | iid mean %.3f, %d/%d" % (
    obs_ks, NULLS["CR"]["ks"].mean(), *np.percentile(NULLS["CR"]["ks"], [5, 95]), int((NULLS["CR"]["ks"] <= obs_ks).sum()), R_CR,
    NULLS["CRp"]["ks"].mean(), int((NULLS["CRp"]["ks"] <= obs_ks).sum()), R_VAR, NULLS["CR3"]["ks"].mean(), int((NULLS["CR3"]["ks"] <= obs_ks).sum()), R_VAR, ks_iid.mean(), int((ks_iid <= obs_ks).sum()), R_IID))
OUT["null_KS"] = {k: dict(mean=float(v["ks"].mean()), band=np.percentile(v["ks"], [5, 95]).tolist(), n_le=int((v["ks"] <= obs_ks).sum()), R=len(v["ks"]), min=float(v["ks"].min())) for k, v in NULLS.items()}
OUT["null_KS"]["iid"] = dict(mean=float(ks_iid.mean()), n_le=int((ks_iid <= obs_ks).sum()), R=R_IID, min=float(ks_iid.min()))
say("   per-m sqrt(N)|S_m|: m | primes | CR mean [5,95] frac<=obs | CRp mean | CR3 mean | iid mean")
OUT["null_weyl"] = []
for j, m in enumerate(MS):
    row = dict(m=m, primes=float(W[j]), CR_mean=float(NULLS["CR"]["W"][:, j].mean()), CR_band=np.percentile(NULLS["CR"]["W"][:, j], [5, 95]).tolist(), p_CR=mc_p(NULLS["CR"]["W"][:, j], W[j]),
               CRp_mean=float(NULLS["CRp"]["W"][:, j].mean()), CR3_mean=float(NULLS["CR3"]["W"][:, j].mean()), iid_mean=float(W_iid[:, j].mean()))
    OUT["null_weyl"].append(row)
    say("   %2d | %.2f | %.2f [%.2f, %.2f] %.3f | %.2f | %.2f | %.2f" % (m, row["primes"], row["CR_mean"], *row["CR_band"], row["p_CR"], row["CRp_mean"], row["CR3_mean"], row["iid_mean"]))
below_CRmean = int(np.sum(W < NULLS["CR"]["W"].mean(axis=0)))
say("   #m with primes below the CR null mean: %d/12 ; below Rayleigh 0.886: %d/12" % (below_CRmean, JW["below"]))
say("   joint statistics (one-sided MC p = fraction of null replicas at or below the primes):")
OUT["joint_null"] = {}
for key, obs, col, thr, lab in (("theta4", JW, "W", RAYLEIGH_MEAN, "theta4 Weyl m=1..12"), ("ideal", JI, "I", HALFNORMAL_MEAN, "ideal chi_m m=1..12")):
    row = {}
    for nm, d in NULLS.items():
        V = d[col]; jm = V.mean(axis=1); jsq = (V ** 2).sum(axis=1); jb = (V < thr).sum(axis=1)
        row[nm] = dict(mean_null=float(jm.mean()), p_mean=mc_p(jm, obs["mean"]), sq_null=float(jsq.mean()), p_sq=mc_p(jsq, obs["sq"]), below_null=float(jb.mean()), p_below=float(np.mean(jb >= obs["below"])), R=len(jm))
        say("   %-22s vs %-4s: mean %.3f (null %.3f, p %.4f) ; sum sq %.2f (null %.2f, p %.4f) ; #below %d (null mean %.1f, P(null >= obs) %.4f) [R = %d]" % (
            lab, nm, obs["mean"], row[nm]["mean_null"], row[nm]["p_mean"], obs["sq"], row[nm]["sq_null"], row[nm]["p_sq"], obs["below"], row[nm]["below_null"], row[nm]["p_below"], len(jm)))
    if col == "W":
        jm = W_iid.mean(axis=1); jsq = (W_iid ** 2).sum(axis=1); jb = (W_iid < thr).sum(axis=1)
        row["iid"] = dict(mean_null=float(jm.mean()), p_mean=mc_p(jm, obs["mean"]), sq_null=float(jsq.mean()), p_sq=mc_p(jsq, obs["sq"]), p_below=float(np.mean(jb >= obs["below"])), R=R_IID)
        say("   %-22s vs iid : mean %.3f (null %.3f, p %.4f) ; sum sq %.2f (null %.2f, p %.4f) ; P(null #below >= %d) %.4f [R = %d]" % (lab, obs["mean"], jm.mean(), row["iid"]["p_mean"], obs["sq"], jsq.mean(), row["iid"]["p_sq"], obs["below"], row["iid"]["p_below"], R_IID))
    OUT["joint_null"][key] = row
C = np.corrcoef(NULLS["CR"]["W"].T); offd = C[~np.eye(12, dtype=bool)]
say("   correlation of sqrt(N)|S_m| across m under CR (R = %d): max |off-diagonal| = %.3f, mean = %.3f (independence assumption of the 0.544^12 arithmetic)" % (R_CR, np.abs(offd).max(), offd.mean()))
OUT["null_corr_max"] = float(np.abs(offd).max())

# ------------------------------------------------------------------ 5. explicit-formula cross-check of chi_1 <-> 4.5.b.a
say("\n5. explicit-formula cross-check: full ideal sum S_1(x) = sum_{N(P) <= x} chi_1(P) vs -sum_rho x^rho/(rho log x) with the first 10 LMFDB zeros of 4.5.b.a")
zf = os.path.join(HERE, "lmfdb_zeros_square.json"); zeros = json.load(open(zf))["m1"] if os.path.exists(zf) else [7.5351560760, 9.9484195813, 12.1028359084, 15.1945574261, 16.7627308402]
say("   zeros used (%d): %s" % (len(zeros), " ".join("%.4f" % g for g in zeros)))
# inert primes p = 3 mod 4 with p^2 <= x: chi_1((p)) = (p/|p|)^4 = +1 ; ramified (1+i): chi_1 = e^{i pi} = -1
s = np.ones(2001, bool); s[:2] = False
for i in range(2, 45):
    if s[i]: s[i * i::i] = False
inert = np.nonzero(s)[0]; inert = inert[inert % 4 == 3]
xs = np.exp(np.linspace(math.log(1e5), math.log(4e6), 400)); cos4 = np.cos(4 * arg); csum = np.cumsum(2 * cos4)
S_meas = np.array([csum[np.searchsorted(P, x, "right") - 1] + np.sum(inert * inert <= x) - 1 for x in xs])
rho = np.array([0.5 + 1j * g for g in zeros]); rho = np.concatenate([rho, np.conj(rho)])
S_pred = np.array([-(np.sum(x ** rho / rho) / math.log(x)).real for x in xs])
S_meas_split = np.array([csum[np.searchsorted(P, x, "right") - 1] for x in xs])
corr = float(np.corrcoef(S_meas, S_pred)[0, 1]); corr_split = float(np.corrcoef(S_meas_split, S_pred)[0, 1])
scale = np.sqrt(xs) / np.log(xs)
say("   over 400 log-spaced x in [1e5, 4e6]: corr(S_1 measured, 10-zero prediction) = %.3f (split primes only, without inert/ramified terms: %.3f)" % (corr, corr_split))
say("   rms of S_1 / (sqrt x / log x): measured %.2f, predicted (10 zeros) %.2f, residual %.2f ; random-model scale sqrt(N) at x = 4e6 would be sqrt(2N)/(sqrt x/log x) = %.2f in these units" % (
    float(np.sqrt(np.mean((S_meas / scale) ** 2))), float(np.sqrt(np.mean((S_pred / scale) ** 2))), float(np.sqrt(np.mean(((S_meas - S_pred) / scale) ** 2))), math.sqrt(2 * N) / (math.sqrt(4e6) / math.log(4e6))))
say("   at x = 4e6: S_1 measured %.1f (split part %.1f, inert %d, ramified -1), predicted %.1f ; measured/sqrt(2N) = %.3f" % (S_meas[-1], S_meas_split[-1], int(np.sum(inert * inert <= 4e6)), S_pred[-1], S_meas[-1] / math.sqrt(2 * N)))
OUT["explicit"] = dict(corr=corr, corr_split_only=corr_split, rms_meas=float(np.sqrt(np.mean((S_meas / scale) ** 2))), rms_pred=float(np.sqrt(np.mean((S_pred / scale) ** 2))), rms_resid=float(np.sqrt(np.mean(((S_meas - S_pred) / scale) ** 2))), S_4e6=float(S_meas[-1]), S_pred_4e6=float(S_pred[-1]))
# same for chi_2 (theta4 m = 1) with the 4.9.b.a zeros if cached
if os.path.exists(zf) and "m2" in json.load(open(zf)):
    z2 = json.load(open(zf))["m2"]; rho2 = np.array([0.5 + 1j * g for g in z2]); rho2 = np.concatenate([rho2, np.conj(rho2)])
    csum2 = np.cumsum(2 * np.cos(8 * arg)); S2 = np.array([csum2[np.searchsorted(P, x, "right") - 1] + np.sum(inert * inert <= x) + 1 for x in xs])  # chi_2(lam) = e^{2 i pi} = +1
    S2p = np.array([-(np.sum(x ** rho2 / rho2) / math.log(x)).real for x in xs]); c2_ = float(np.corrcoef(S2, S2p)[0, 1])
    say("   chi_2 (= theta4 Weyl m = 1) vs the first %d LMFDB zeros of 4.9.b.a: corr = %.3f ; rms measured %.2f, predicted %.2f, residual %.2f (units sqrt x/log x)" % (
        len(z2), c2_, float(np.sqrt(np.mean((S2 / scale) ** 2))), float(np.sqrt(np.mean((S2p / scale) ** 2))), float(np.sqrt(np.mean(((S2 - S2p) / scale) ** 2)))))
    OUT["explicit_chi2"] = dict(corr=c2_)
# all twelve ideal sums at the explicit-formula scale
say("   |S_m(x)| log x / sqrt x at x = 4e6 for m = 1..12 (bounded-zero-sum scale is O(1); random scale is sqrt(log x) = %.2f): %s" % (
    math.sqrt(math.log(4e6)), " ".join("%.2f" % (Iv[j] * math.sqrt(2 * N) * math.log(4e6) / math.sqrt(4e6)) for j in range(12))))

# ------------------------------------------------------------------ 6. hex comparison
HEXF = os.path.join(HERE, "..", "bounce", "hex_prime_angles_4000000.npz")
if os.path.exists(HEXF):
    dh = np.load(HEXF); PH, AH, BH = dh["P"], dh["A"], dh["B"]; NH = len(PH)
    argh = np.arctan2(BH * math.sqrt(3) / 2.0, AH - BH / 2.0)      # z = A + B w, w = e^{2 pi i/3}
    T6 = (-6.0 * argh / math.pi) % 1.0
    W6 = weyl_vec(T6, MS); J6 = joint(W6, RAYLEIGH_MEAN); k6 = ks_stat(T6)
    say("\n6. hex (Eisenstein) cache, N = %d, theta6 = {-6 arg p/pi}: sqrt(N)|W_m| m = 1..12: %s" % (NH, " ".join("%.2f" % v for v in W6)))
    say("   hex joint: mean %.3f, sum sq %.2f (iid Gamma(12,1) P(<=) %.2e), #below 0.886: %d/12 ; KS sqrt(N) D_N = %.3f (p_iid %.4f)  [README: m = 1 0.09]" % (J6["mean"], J6["sq"], gamma_cdf_int(J6["sq"], 12), J6["below"], k6, kolmogorov_cdf(k6)))
    say("   Z[i] joint: mean %.3f, sum sq %.2f, #below %d/12 ; KS %.3f" % (JW["mean"], JW["sq"], JW["below"], obs_ks))
    say("   excluding m = 1: hex mean %.3f vs Z[i] mean %.3f ; hex sum sq %.2f vs Z[i] %.2f (iid Gamma(11,1) P(<=): hex %.2e, Z[i] %.2e)" % (
        W6[1:].mean(), W[1:].mean(), (W6[1:] ** 2).sum(), (W[1:] ** 2).sum(), gamma_cdf_int((W6[1:] ** 2).sum(), 11), gamma_cdf_int((W[1:] ** 2).sum(), 11)))
    OUT["hex"] = dict(N=int(NH), weyl=W6.tolist(), joint=J6, ks=k6, p_iid_sq=gamma_cdf_int(J6["sq"], 12))
else:
    say("\n6. hex cache not found; comparison skipped")

# ------------------------------------------------------------------ 7. inert primes: the build's 'full prime-ideal set' is split-only
n_inert = int(np.sum(inert * inert <= X)); sq2N = math.sqrt(2 * N)
Isg = ideal_signed(U, MS); full = Isg * sq2N + n_inert + np.array([(-1) ** m for m in MS])
say("\n7. the build's 'full prime-ideal' chi_m sums use the split primes only; the %d inert primes p = 3 mod 4 with p^2 <= 4e6 contribute chi_m((p)) = +1 for EVERY m (and (1+i) contributes (-1)^m)" % n_inert)
say("   signed split sums / sqrt(2N), m = 1..12: %s" % " ".join("%+.2f" % v for v in Isg))
say("   mean over m of the signed split sums = %+.3f ; explicit-formula expectation if the zero sums are O(1): about -#inert/sqrt(2N) = %+.3f (the inert term has no counterpart in the lattice null, which is centred at 0: null mean of the signed sums %+.3f, sd %.3f)" % (
    Isg.mean(), -n_inert / sq2N, NULLS["CR"]["Isigned"].mean(), NULLS["CR"]["Isigned"].std()))
say("   full Hecke sums (split + inert + ramified) / sqrt(2N), m = 1..12: %s ; mean |.| = %.3f, sum sq = %.2f" % (" ".join("%+.2f" % (v / sq2N) for v in full), np.mean(np.abs(full)) / sq2N, float(np.sum(full ** 2)) / (2 * N)))
fulln = NULLS["CR"]["Isigned"] * sq2N + n_inert + np.array([(-1) ** m for m in MS])[None, :]
jsq_f = (fulln ** 2).sum(axis=1) / (2 * N); jm_f = np.abs(fulln).mean(axis=1) / sq2N
say("   same statistic on the CR null with the identical deterministic inert/ramified offset added: mean |.| %.3f (P(null <= primes) %.4f), sum sq %.2f (P %.4f) [R = %d]" % (
    jm_f.mean(), mc_p(jm_f, np.mean(np.abs(full)) / sq2N), jsq_f.mean(), mc_p(jsq_f, float(np.sum(full ** 2)) / (2 * N)), R_CR))
neg = int(np.sum(Isg < 0)); negn = (NULLS["CR"]["Isigned"] < 0).sum(axis=1)
say("   sign test: %d/12 split sums negative (null mean %.1f, P(null >= %d) = %.4f) -- a Chebyshev-type bias of the split-prime character sums, forced by the inert primes through the explicit formula" % (neg, negn.mean(), neg, float(np.mean(negn >= neg))))
OUT["inert"] = dict(n_inert=n_inert, split_signed=Isg.tolist(), full_over_sqrt2N=(full / sq2N).tolist(), neg_count=neg, p_neg=float(np.mean(negn >= neg)), p_full_sq=mc_p(jsq_f, float(np.sum(full ** 2)) / (2 * N)))

with open(os.path.join(HERE, "verify_prime-angles-null_0.json"), "w", encoding="utf-8") as f: json.dump(OUT, f, indent=1)
say("\nsaved verify_prime-angles-null_0.json / .log  [%.0f s]" % (time.time() - t0))
