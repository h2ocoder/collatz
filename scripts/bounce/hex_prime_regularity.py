"""hex_prime_regularity.py -- is the prime-indexed family of resonance rules MORE REGULAR than it
would be if primes were randomly placed?

SUPERSEDED IN INTERPRETATION by hex_prime_regularity2.py (2026-10-03): the iid-angle and permutation nulls used
here do not contain the lattice geometry (exclusion zone |theta6| >= 0.955/sqrt p, spacing floor, aligned pairs on
lattice lines).  Against a Cramer model on the {2,3}-sieved lattice, the running-mean bias, the spacing repulsion,
the gap-6 count correlation and the small-B variance excess all disappear; the sub-Poisson number variance and the
large-B block-variance deficit survive.  The numbers below are correct as computed.

Setting (scripts/eisenstein_rules/README.md): for each split Eisenstein prime p the resonance rule
mu = pbar has a cycle-class count which is, to ~1.3x, a function c(theta6(p)) of the Hecke angle
theta6 = {6 arg(pbar/p)/2pi} (tongue model, hecke_bias.model_count).  theta6 is equidistributed over
primes (Hecke 1920) with SUB-random cumulative fluctuations.  The hex form of "Collatz behaves because
primes are well distributed" is then the testable claim: the sequence of counts c_i over primes in
norm order is smoother / less anomalous than for iid uniform angles.

Experiments (all split primes with norm <= 400000, N = 16892; extension to 4e6, N = 141448 for E5):
  E1  block-mean variance of c_i for B in {25,...,2000}, vs (a) iid uniform angles, (b) the same
      prime angles randomly permuted; 300 replicates each; also log c; plus overlapping-window
      variance up to B = N/4 and the periodogram of c_i (multiscale version of the same question).
  E2  nearest-neighbour spacing of the folded angles phi6 = min(theta6, 1 - theta6) vs Poisson;
      lag autocorrelation of phi6, cos(2 pi m theta6), c_i in norm order; 2-point statistics of
      pairs of primes with small norm gap |N(p) - N(p')|.
  E3  'out-of-place' primes: angle lands where the running empirical density of EARLIER primes
      (within +-0.02, symmetrised over p <-> pbar) is < 60% of uniform.  Compare model counts of
      out-of-place vs in-place primes at matched Diophantine proximity; tongue fraction of each.
  E4  the 59 primes with actually computed counts (resonance3.jsonl): block variance of observed
      counts vs permutations (small n -> suggestive at most).
  E5  dependence of the regularity on N: block-variance ratio and cumulative-sum suppression vs N,
      against the 1/sqrt(log x) that GRH-scale prime sums predict for the CUMULATIVE sums.

Convention note: theta6 flips to 1 - theta6 under p -> pbar, and hecke_bias.rep picks one of the two
by scan order.  c(theta6) is symmetric under the flip, so every count statistic is convention-free;
angle statistics use the folded phi6 or cos(2 pi m theta6), which are also convention-free.

Output: hex_prime_regularity.png, hex_prime_regularity.json (this directory); all numbers printed.
"""
import os, sys, json, math, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hex_prime_angles import load_angles, load_model_grid, c_of
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RES3 = "C:/repos/collatz/scripts/eisenstein_rules/resonance3.jsonl"
rng = np.random.default_rng(20261003)
NREP = 300
OUT = {}

def pct(x, v):
    """two-sided percentile position of v in null sample x, as a p-value"""
    x = np.asarray(x); lo = np.mean(x <= v); hi = np.mean(x >= v); return float(min(1.0, 2 * min(lo, hi)))

def band(x, q=(5, 95)):
    return [float(v) for v in np.percentile(x, q)]

def dist(x): return np.abs(x - np.round(x))

def proximity(t, qmax=30):
    t = np.asarray(t, dtype=float); best = np.zeros_like(t)
    for q in range(1, qmax + 1):
        best = np.maximum(best, 1.0 / (q * q * np.maximum(dist(q * t), 1e-12)))
    return best

# ------------------------------------------------------------------ data
t0 = time.time()
P, T = load_angles(400000); N = len(P)
P4, T4 = load_angles(4000000); N4 = len(P4)
assert np.array_equal(P4[:N], P) and np.allclose(T4[:N], T)
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real)
C = c_of(T, grid, cg); C4 = c_of(T4, grid, cg)
PHI = np.minimum(T, 1 - T)
logC = np.log(C)
print("split primes <= 4e5: N = %d ; <= 4e6: N = %d ; c0 = %.2f ; prime mean c = %.2f (bias %+.2f) ; sd c = %.1f" % (N, N4, c0, C.mean(), C.mean() - c0, C.std()))
print("Fourier weight of c: sum_{m>=1}|c_m|^2 = %.1f ; share m<=6: %.3f, m<=12: %.3f, m<=30: %.3f" % (
    2 * np.sum(np.abs(chat[1:2048]) ** 2), np.sum(np.abs(chat[1:7]) ** 2) / np.sum(np.abs(chat[1:2048]) ** 2),
    np.sum(np.abs(chat[1:13]) ** 2) / np.sum(np.abs(chat[1:2048]) ** 2), np.sum(np.abs(chat[1:31]) ** 2) / np.sum(np.abs(chat[1:2048]) ** 2)))
OUT["setup"] = dict(N=N, N4=N4, c0=c0, prime_mean_c=float(C.mean()), sd_c=float(C.std()))

# cross-check theta6 against resonance3.jsonl
recs = [json.loads(l) for l in open(RES3, encoding="utf-8")]; recs.sort(key=lambda r: r["q"])
idx = {int(p): i for i, p in enumerate(P)}
direct = sum(abs(T[idx[r["q"]]] - r["theta6"]) < 1e-9 for r in recs); flipped = sum(abs(T[idx[r["q"]]] - (1 - r["theta6"])) < 1e-9 for r in recs)
maxdev = max(abs(min(T[idx[r["q"]]], 1 - T[idx[r["q"]]]) - min(r["theta6"], 1 - r["theta6"])) for r in recs)
print("theta6 cross-check vs resonance3.jsonl (59 primes): %d agree, %d are the p<->pbar flip 1-theta6 (resonance3.py picks the representative differently); folded angle max |dev| = %.1e" % (direct, flipped, maxdev)); assert maxdev < 1e-9
OUT["setup"]["theta6_convention_flips_in_resonance3"] = int(flipped)

# ------------------------------------------------------------------ E1 block variance
print("\n=== E1: variance across blocks of the block-mean count (primes in norm order) ===")
def block_var(x, B):
    n = len(x) // B; return x[:n * B].reshape(n, B).mean(axis=1).var(ddof=1)

Bs = [25, 50, 100, 200, 500, 1000, 2000]
U_iid = rng.random((NREP, N)); C_iid = c_of(U_iid.ravel(), grid, cg).reshape(NREP, N)
perm_idx = np.array([rng.permutation(N) for _ in range(NREP)])
C_perm = C[perm_idx]
E1 = {}
for label, X, Xiid, Xperm in (("count", C, C_iid, C_perm), ("log count", logC, np.log(C_iid), np.log(C_perm))):
    print("  --- %s ---" % label)
    print("  %5s %6s %12s %22s %8s %8s | %12s %22s %8s %8s" % ("B", "blocks", "V_prime", "V_iid mean [5,95]", "ratio", "p", "V_perm mean [5,95]", "", "ratio", "p"))
    E1[label] = {}
    for B in Bs:
        v = block_var(X, B); vi = np.array([block_var(r, B) for r in Xiid]); vp = np.array([block_var(r, B) for r in Xperm])
        E1[label][B] = dict(blocks=N // B, V=float(v), iid_mean=float(vi.mean()), iid_band=band(vi), ratio_iid=float(v / vi.mean()), ratio_iid_nullband=[float(b / vi.mean()) for b in band(vi)], p_iid=pct(vi, v),
                             perm_mean=float(vp.mean()), perm_band=band(vp), ratio_perm=float(v / vp.mean()), ratio_perm_nullband=[float(b / vp.mean()) for b in band(vp)], p_perm=pct(vp, v))
        e = E1[label][B]
        print("  %5d %6d %12.4g %10.4g [%8.3g,%8.3g] %8.3f %8.3f | %10.4g [%8.3g,%8.3g] %8.3f %8.3f" % (B, N // B, v, vi.mean(), *e["iid_band"], e["ratio_iid"], e["p_iid"], vp.mean(), *e["perm_band"], e["ratio_perm"], e["p_perm"]))
OUT["E1"] = {k: {str(B): v for B, v in d.items()} for k, d in E1.items()}

# multiscale: overlapping-window variance ratio (Bartlett-type) up to N/4, permutation null
print("\n  overlapping-window variance of block SUMS / (B * var):  (1 = uncorrelated; <1 = anti-correlated at scale B)")
def ow_ratio(x, B):
    y = x - x.mean(); cs = np.concatenate([[0.0], np.cumsum(y)]); s = cs[B:] - cs[:-B]
    return np.mean(s * s) / (B * y.var())
Bow = [10, 30, 100, 300, 1000, 3000, N // 4]
ow = {}
for B in Bow:
    r = ow_ratio(C, B); rp = np.array([ow_ratio(C_perm[k], B) for k in range(100)]); ri = np.array([ow_ratio(C_iid[k], B) for k in range(100)])
    ow[B] = dict(ratio=float(r), perm_band=band(rp), perm_p=pct(rp, r), iid_mean=float(ri.mean()), iid_band=band(ri))
    print("  B=%5d: primes %.3f ; permuted [%.3f, %.3f] p=%.2f ; iid mean %.3f [%.3f, %.3f]" % (B, r, *ow[B]["perm_band"], ow[B]["perm_p"], ri.mean(), *ow[B]["iid_band"]))
OUT["E1_overlap"] = {str(k): v for k, v in ow.items()}

# periodogram of c_i in binned frequency, normalised by var (flat = 1)
def binned_spectrum(x, nb=12):
    y = x - x.mean(); F = np.abs(np.fft.rfft(y)) ** 2 / (len(y) * y.var()); f = np.fft.rfftfreq(len(y))
    edges = np.logspace(np.log10(f[1]), np.log10(0.5), nb + 1); out = []
    for a, b in zip(edges[:-1], edges[1:]):
        sel = (f >= a) & (f < b); out.append(F[sel].mean() if sel.any() else np.nan)
    return edges, np.array(out)
edges, S_prime = binned_spectrum(C)
S_perm = np.array([binned_spectrum(C_perm[k])[1] for k in range(100)])
print("\n  binned periodogram of c_i / var  (scale 1/f in primes):")
for k in range(len(S_prime)):
    print("    scale %7.0f .. %7.0f primes : primes %.3f ; permuted [%.3f, %.3f]" % (1 / edges[k + 1], 1 / edges[k], S_prime[k], *np.percentile(S_perm[:, k], [5, 95])))
OUT["E1_spectrum"] = dict(scale_lo=(1 / edges[1:]).tolist(), scale_hi=(1 / edges[:-1]).tolist(), prime=S_prime.tolist(), perm_lo=np.percentile(S_perm, 5, axis=0).tolist(), perm_hi=np.percentile(S_perm, 95, axis=0).tolist())

# ------------------------------------------------------------------ E2 pair statistics
print("\n=== E2: spacing / autocorrelation / norm-neighbour statistics ===")
def spacings(phi):
    s = np.sort(phi); d = np.diff(s); return d * len(phi) / 0.5     # mean 1 on [0, 1/2]
def ks_exp(s):
    s = np.sort(s); n = len(s); F = 1 - np.exp(-s); return max(np.max(np.arange(1, n + 1) / n - F), np.max(F - np.arange(n) / n))
sp = spacings(PHI)
sp_iid = [spacings(np.minimum(U_iid[k], 1 - U_iid[k])) for k in range(NREP)]
ks_p = ks_exp(sp); ks_i = np.array([ks_exp(s) for s in sp_iid])
var_p = sp.var(); var_i = np.array([s.var() for s in sp_iid])
small_p = np.mean(sp < 0.1); small_i = np.array([np.mean(s < 0.1) for s in sp_iid])
print("  folded angles phi6 on [0,1/2]: spacing KS vs exp(-s): primes %.4f, iid [%.4f, %.4f] (p=%.2f)" % (ks_p, *band(ks_i), pct(ks_i, ks_p)))
print("  spacing variance: primes %.3f, iid [%.3f, %.3f] (p=%.2f) ; frac(s<0.1): primes %.4f, iid [%.4f, %.4f] (p=%.2f)" % (var_p, *band(var_i), pct(var_i, var_p), small_p, *band(small_i), pct(small_i, small_p)))
OUT["E2_spacing"] = dict(ks=float(ks_p), ks_iid_band=band(ks_i), ks_p=pct(ks_i, ks_p), var=float(var_p), var_iid_band=band(var_i), var_p=pct(var_i, var_p), small=float(small_p), small_iid_band=band(small_i), small_p=pct(small_i, small_p))
# number variance on [0,1/2] at scale L (points expected): var of counts in windows of length L/(2N), many random windows
def number_variance(phi, L, nwin=4000):
    s = np.sort(phi); w = L / (2 * len(phi)); starts = np.linspace(0, 0.5 - w, nwin)
    cnt = np.searchsorted(s, starts + w) - np.searchsorted(s, starts); return cnt.var()
nv = {}
for L in (5, 20, 100, 500):
    v = number_variance(PHI, L); vi = np.array([number_variance(np.minimum(U_iid[k], 1 - U_iid[k]), L) for k in range(100)])
    nv[L] = dict(prime=float(v), iid_mean=float(vi.mean()), iid_band=band(vi), p=pct(vi, v))
    print("  number variance, windows holding L=%3d points on average: primes %.2f ; iid %.2f [%.2f, %.2f] (Poisson L) p=%.2f" % (L, v, vi.mean(), *band(vi), pct(vi, v)))
OUT["E2_number_variance"] = {str(k): v for k, v in nv.items()}

def acf(x, lags):
    y = x - x.mean(); d = np.sum(y * y); return [float(np.sum(y[:-k] * y[k:]) / d) for k in lags]
lags = [1, 2, 3, 5, 10]
print("  autocorrelation in norm order (null sd = 1/sqrt(N) = %.4f ; |r| > %.4f is 2 sigma):" % (1 / math.sqrt(N), 2 / math.sqrt(N)))
ac = {}
series = {"phi6": PHI, "cos(2pi theta6)": np.cos(2 * np.pi * T), "cos(4pi theta6)": np.cos(4 * np.pi * T), "cos(6pi theta6)": np.cos(6 * np.pi * T), "cos(12pi theta6)": np.cos(12 * np.pi * T), "c": C, "log c": logC}
for name, x in series.items():
    r = acf(x, lags); rp = np.array([acf(x[perm_idx[k]], lags) for k in range(200)])
    ac[name] = dict(r=r, z=[float(v * math.sqrt(N)) for v in r], perm_sd=[float(s) for s in rp.std(axis=0)])
    print("    %-16s " % name + " ".join("lag%-2d %+.4f (z %+.1f)" % (k, v, v * math.sqrt(N)) for k, v in zip(lags, r)))
OUT["E2_acf"] = dict(lags=lags, series=ac)

# 2-point statistics by norm gap
print("  pairs of primes by norm gap d = N(p') - N(p):")
gap_bins = [(6, 6), (12, 12), (18, 30), (36, 60), (66, 120), (126, 300), (306, 600), (606, 1200)]
pairs_i = []; pairs_j = []
for lag in range(1, 200):
    d = P[lag:] - P[:-lag]
    sel = d <= 1200
    if not sel.any(): break
    pairs_i.append(np.nonzero(sel)[0]); pairs_j.append(np.nonzero(sel)[0] + lag)
pi_ = np.concatenate(pairs_i); pj_ = np.concatenate(pairs_j); gap = P[pj_] - P[pi_]
def pair_stats(Tx, Cx, sel):
    i, j = pi_[sel], pj_[sel]
    out = dict(n=int(sel.sum()))
    out["corr_c"] = float(np.corrcoef(Cx[i], Cx[j])[0, 1])
    out["corr_logc"] = float(np.corrcoef(np.log(Cx[i]), np.log(Cx[j]))[0, 1])
    ph = np.minimum(Tx, 1 - Tx)
    out["mean_absdphi"] = float(np.mean(np.abs(ph[i] - ph[j])))          # uniform on [0,1/2]: 1/6
    out["frac_close"] = float(np.mean(np.abs(ph[i] - ph[j]) < 0.02))      # uniform: 0.02*2*2 - 0.02^2*... ~ 0.0784
    for m in (1, 2, 3, 6):
        out["cc%d" % m] = float(2 * np.mean(np.cos(2 * np.pi * m * Tx[i]) * np.cos(2 * np.pi * m * Tx[j])))   # independent: 0
    return out
PS = {}
print("    %-10s %7s %9s %9s %10s %9s %8s %8s %8s %8s" % ("gap", "pairs", "corr c", "corr logc", "mean|dphi|", "frac<.02", "cc1", "cc2", "cc3", "cc6"))
for a, b in gap_bins:
    sel = (gap >= a) & (gap <= b)
    if sel.sum() < 50: continue
    ps = pair_stats(T, C, sel)
    nulls = [pair_stats(T[perm_idx[k]], C[perm_idx[k]], sel) for k in range(100)]
    ps["null_sd"] = {k: float(np.std([n[k] for n in nulls])) for k in ps if k != "n"}
    ps["null_mean"] = {k: float(np.mean([n[k] for n in nulls])) for k in ps if k not in ("n", "null_sd")}
    PS["%d-%d" % (a, b)] = ps
    z = lambda k: (ps[k] - ps["null_mean"][k]) / ps["null_sd"][k]
    print("    %-10s %7d %+9.4f %+9.4f %10.4f %9.4f %+8.4f %+8.4f %+8.4f %+8.4f" % ("%d-%d" % (a, b), ps["n"], ps["corr_c"], ps["corr_logc"], ps["mean_absdphi"], ps["frac_close"], ps["cc1"], ps["cc2"], ps["cc3"], ps["cc6"]))
    print("    %-10s %7s %+9.1f %+9.1f %10.1f %9.1f %+8.1f %+8.1f %+8.1f %+8.1f   (z vs permutation null)" % ("", "", z("corr_c"), z("corr_logc"), z("mean_absdphi"), z("frac_close"), z("cc1"), z("cc2"), z("cc3"), z("cc6")))
OUT["E2_pairs"] = PS

# ------------------------------------------------------------------ E3 out-of-place primes
print("\n=== E3: out-of-place primes (running local density of earlier prime angles) ===")
W = 0.02; NB = 1000; I0 = 300; THRESH = 0.6
def running_density_ratio(Tx):
    """ratio_i = #(earlier symmetrised angles within +-W of theta_i) / expectation 2(i-1)*2W, i >= I0"""
    n = len(Tx); b = np.floor(Tx * NB).astype(int) % NB; b2 = np.floor((1 - Tx) * NB).astype(int) % NB
    H = np.zeros((n, NB), dtype=np.int32); H[np.arange(n), b] += 1; H[np.arange(n), b2] += 1
    Hc = np.cumsum(H, axis=0)                      # Hc[i] = counts from indices 0..i
    k = int(round(W * NB)); prev = Hc[I0 - 1:n - 1]   # earlier points for i = I0..n-1
    idx = np.arange(I0, n); centre = b[idx]
    offs = np.arange(-k, k + 1); cols = (centre[:, None] + offs[None, :]) % NB
    cnt = prev[np.arange(len(idx))[:, None], cols].sum(axis=1)
    expect = 2 * idx * (2 * k + 1) / NB
    return cnt / expect
rho = running_density_ratio(T); IDX = np.arange(I0, N)
oop = rho < THRESH
prox = proximity(T); logprox = np.log(prox)
tongue = np.zeros(N, bool)
for q in range(1, 6):
    for h in range(0, q + 1):
        if math.gcd(h, q) == 1 or q == 1: tongue |= np.abs(T - h / q) < 0.01
print("  i >= %d: %d primes, out-of-place (density < %.0f%% of uniform in +-%.2f): %d (%.2f%%)" % (I0, len(IDX), THRESH * 100, W, oop.sum(), 100 * oop.mean()))
Ci, Ti, pr, tg = C[IDX], T[IDX], logprox[IDX], tongue[IDX]
print("  mean model count: out-of-place %.1f (n=%d) vs in-place %.1f (n=%d)" % (Ci[oop].mean(), oop.sum(), Ci[~oop].mean(), (~oop).sum()))
print("  tongue (|theta6 - h/q| < 0.01, q <= 5) fraction: out-of-place %.4f vs in-place %.4f" % (tg[oop].mean(), tg[~oop].mean()))
# matched by proximity: quintiles of log proximity
qs = np.quantile(pr, [0, .2, .4, .6, .8, 1.0]); qs[-1] += 1e-9
print("  by proximity quintile (log P):  n_oop  mean c oop   mean c in   diff")
E3q = []
for a, b in zip(qs[:-1], qs[1:]):
    s = (pr >= a) & (pr < b); d = Ci[s & oop].mean() - Ci[s & ~oop].mean()
    E3q.append(dict(lo=float(a), hi=float(b), n_oop=int((s & oop).sum()), c_oop=float(Ci[s & oop].mean()), c_in=float(Ci[s & ~oop].mean()), diff=float(d)))
    print("    [%.2f, %.2f) %5d %10.1f %10.1f %+8.1f" % (a, b, (s & oop).sum(), Ci[s & oop].mean(), Ci[s & ~oop].mean(), d))
# nulls: iid and permuted (100 each) for the same statistics
def e3_stats(Tx):
    r = running_density_ratio(Tx); o = r < THRESH; cx = c_of(Tx, grid, cg)[IDX]; tx = Tx[IDX]
    tgx = np.zeros(len(tx), bool)
    for q in range(1, 6):
        for h in range(0, q + 1):
            if math.gcd(h, q) == 1 or q == 1: tgx |= np.abs(tx - h / q) < 0.01
    return dict(frac_oop=o.mean(), dc=cx[o].mean() - cx[~o].mean(), tongue_oop=tgx[o].mean(), tongue_in=tgx[~o].mean(), dt=tgx[o].mean() - tgx[~o].mean())
null_iid = [e3_stats(U_iid[k]) for k in range(100)]; null_perm = [e3_stats(T[perm_idx[k]]) for k in range(100)]
obs = dict(frac_oop=oop.mean(), dc=Ci[oop].mean() - Ci[~oop].mean(), tongue_oop=tg[oop].mean(), tongue_in=tg[~oop].mean(), dt=tg[oop].mean() - tg[~oop].mean())
print("  statistic            primes      iid null [5,95]            permuted null [5,95]")
E3 = dict(obs={k: float(v) for k, v in obs.items()}, quintiles=E3q)
for k in obs:
    bi = band([n[k] for n in null_iid]); bp = band([n[k] for n in null_perm])
    E3[k] = dict(iid_band=bi, iid_p=pct([n[k] for n in null_iid], obs[k]), perm_band=bp, perm_p=pct([n[k] for n in null_perm], obs[k]))
    print("  %-18s %+9.4f   [%+8.4f, %+8.4f] p=%.2f   [%+8.4f, %+8.4f] p=%.2f" % (k, obs[k], *bi, E3[k]["iid_p"], *bp, E3[k]["perm_p"]))
# where are the primes deficient? mean density ratio by angle bin (static picture of the set), symmetric in theta6 -> 1 - theta6
ab = np.linspace(0, 0.5, 26); dens_by_angle = []
for a, b in zip(ab[:-1], ab[1:]):
    s = (PHI[IDX] >= a) & (PHI[IDX] < b); dens_by_angle.append(float(rho[s].mean()))
print("  mean running-density ratio by folded angle bin (1 = uniform): min %.3f at phi6 in [%.2f,%.2f), max %.3f" % (min(dens_by_angle), ab[int(np.argmin(dens_by_angle))], ab[int(np.argmin(dens_by_angle)) + 1], max(dens_by_angle)))
E3["density_by_angle"] = dict(edges=ab.tolist(), ratio=dens_by_angle)
OUT["E3"] = E3

# ------------------------------------------------------------------ E4 the 59 real counts
print("\n=== E4: 59 primes with computed cycle-class counts (resonance3.jsonl) ===")
obsN = np.array([r["ncls"] for r in recs], float); q59 = np.array([r["q"] for r in recs]); t59 = np.array([r["theta6"] for r in recs])
m59 = c_of(t59, grid, cg)
print("  corr(log observed, log model) = %.3f (README: 0.884)" % np.corrcoef(np.log(obsN), np.log(m59))[0, 1])
E4 = {}
NP4 = 20000
for label, x in (("count", obsN), ("log count", np.log(obsN))):
    E4[label] = {}
    for B in (6, 8, 10, 12):
        v = block_var(x, B); vp = np.array([block_var(rng.permutation(x), B) for _ in range(NP4)])
        E4[label][B] = dict(blocks=len(x) // B, V=float(v), perm_mean=float(vp.mean()), perm_band=band(vp), ratio=float(v / vp.mean()), p=pct(vp, v))
        print("  %-9s B=%2d (%d blocks): V_obs %9.1f ; permuted mean %9.1f [%8.1f, %8.1f] ; ratio %.2f ; p = %.3f" % (label, B, len(x) // B, v, vp.mean(), *band(vp), v / vp.mean(), pct(vp, v)))
    r1 = acf(x, [1, 2]); rp = np.array([acf(rng.permutation(x), [1, 2]) for _ in range(NP4)])
    print("  %-9s lag-1 acf %+.3f (perm p=%.2f) ; lag-2 %+.3f (p=%.2f)" % (label, r1[0], pct(rp[:, 0], r1[0]), r1[1], pct(rp[:, 1], r1[1])))
    E4[label]["acf"] = dict(r=r1, p=[pct(rp[:, 0], r1[0]), pct(rp[:, 1], r1[1])])
# same with model counts for these 59 (does the model sequence look the same?)
for B in (10,):
    v = block_var(m59, B); vp = np.array([block_var(rng.permutation(m59), B) for _ in range(NP4)])
    print("  model counts of the same 59: B=10 ratio %.2f, p = %.3f" % (v / vp.mean(), pct(vp, v)))
OUT["E4"] = {k: {str(B): v for B, v in d.items()} for k, d in E4.items()}

# ------------------------------------------------------------------ E5 dependence on N
print("\n=== E5: does the regularity grow with N?  (block ratio vs iid; cumulative-sum suppression) ===")
Ns = [500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448]
E5 = []
U4 = rng.random((60, N4)); C4_iid = c_of(U4.ravel(), grid, cg).reshape(60, N4)
y4 = C4 - c0; cs4 = np.cumsum(y4); sdc = math.sqrt(np.mean(cg ** 2) - c0 ** 2)     # population sd of c under uniform
ys4 = C4_iid - c0; css4 = np.cumsum(ys4, axis=1)
print("  %7s %9s | %-26s | %-26s | %-30s %8s" % ("N", "x=N(p_N)", "block ratio B=50 [null 5,95]", "block ratio B=100 [null 5,95]", "cum |S|/(sd sqrt N): prime, iid mean", "1/sqrt(log x)"))
for n in Ns:
    row = dict(N=n, x=int(P4[n - 1]))
    for B in (50, 100):
        v = block_var(C4[:n], B); vi = np.array([block_var(C4_iid[k, :n], B) for k in range(60)])
        row["ratio%d" % B] = float(v / vi.mean()); row["band%d" % B] = [float(b / vi.mean()) for b in band(vi)]
    # cumulative-sum suppression averaged over N' in [n/2, n]
    sel = slice(n // 2 - 1, n); nn = np.arange(1, N4 + 1)[sel]
    row["cum_prime"] = float(np.mean(np.abs(cs4[sel]) / (sdc * np.sqrt(nn)))); row["cum_iid"] = float(np.mean(np.abs(css4[:, sel]) / (sdc * np.sqrt(nn))))
    row["cum_iid_band"] = band(np.mean(np.abs(css4[:, sel]) / (sdc * np.sqrt(nn)), axis=1)); row["inv_sqrt_logx"] = float(1 / math.sqrt(math.log(P4[n - 1])))
    E5.append(row)
    print("  %7d %9d | %6.3f [%5.3f, %5.3f]       | %6.3f [%5.3f, %5.3f]       | %6.3f  vs  %6.3f [%5.3f, %5.3f]  %8.3f" % (n, row["x"], row["ratio50"], *row["band50"], row["ratio100"], *row["band100"], row["cum_prime"], row["cum_iid"], *row["cum_iid_band"], row["inv_sqrt_logx"]))
# Weyl sums at the same checkpoints, for reference (the GRH-scale object)
print("  sqrt(N)|W_m(N)| at the checkpoints (iid: 0.886):")
for n in Ns:
    print("    N=%6d: " % n + " ".join("m=%d %.3f" % (m, abs(np.exp(2j * np.pi * m * T4[:n]).sum()) / math.sqrt(n)) for m in (1, 2, 3, 6, 12)))
OUT["E5"] = E5
# block ratios using the full 4e6 set (more blocks): the sharpest small-B test available
print("  full 4e6 set (N=%d): block variance ratio vs iid (60 reps) and vs permuted (60 reps)" % N4)
C4_perm = np.array([C4[rng.permutation(N4)] for _ in range(60)])
E5b = {}
for B in (25, 50, 100, 200, 500, 1000, 2000, 5000):
    v = block_var(C4, B); vi = np.array([block_var(C4_iid[k], B) for k in range(60)]); vp = np.array([block_var(C4_perm[k], B) for k in range(60)])
    E5b[B] = dict(blocks=N4 // B, ratio_iid=float(v / vi.mean()), iid_nullband=[float(b / vi.mean()) for b in band(vi)], p_iid=pct(vi, v), ratio_perm=float(v / vp.mean()), perm_nullband=[float(b / vp.mean()) for b in band(vp)], p_perm=pct(vp, v))
    e = E5b[B]
    print("    B=%5d (%6d blocks): vs iid %.3f [%.3f, %.3f] p=%.2f ; vs permuted %.3f [%.3f, %.3f] p=%.2f" % (B, N4 // B, e["ratio_iid"], *e["iid_nullband"], e["p_iid"], e["ratio_perm"], *e["perm_nullband"], e["p_perm"]))
OUT["E5_full4e6"] = {str(k): v for k, v in E5b.items()}
ow4 = {}
for B in (1000, 3000, 10000, 30000):
    r = ow_ratio(C4, B); rp = np.array([ow_ratio(C4_perm[k], B) for k in range(60)])
    ow4[B] = dict(ratio=float(r), perm_band=band(rp), p=pct(rp, r))
    print("    overlapping-window ratio at B=%6d: primes %.3f ; permuted [%.3f, %.3f] p=%.2f" % (B, r, *band(rp), pct(rp, r)))
OUT["E5_overlap4e6"] = {str(k): v for k, v in ow4.items()}

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(2, 3, figsize=(19, 10.5))
# (a) block means B=100 over primes in norm order vs iid band
B = 100; nb = N // B; bm = C[:nb * B].reshape(nb, B).mean(axis=1)
bm_iid = C_iid[:, :nb * B].reshape(NREP, nb, B).mean(axis=2); lo, hi = np.percentile(bm_iid, [5, 95], axis=0)
xb = P[np.arange(nb) * B + B // 2]
ax[0, 0].fill_between(xb, lo, hi, color="C0", alpha=.18, label="iid uniform angles, 90% band")
ax[0, 0].plot(xb, bm, "k-", lw=0.9, label="prime angles θ₆ (model count)")
ax[0, 0].axhline(c0, color="gray", ls=":", lw=0.8); ax[0, 0].set_xscale("log")
ax[0, 0].set_xlabel("norm N(p) (blocks of %d consecutive split primes)" % B); ax[0, 0].set_ylabel("block-mean tongue-model count"); ax[0, 0].legend(fontsize=8)
ax[0, 0].set_title("E1: block means over primes vs iid band (outside band: %.1f%%, iid 10%%)" % (100 * np.mean((bm < lo) | (bm > hi))))
# (b) variance ratios vs B
Bl = Bs
ri = [E1["count"][b]["ratio_iid"] for b in Bl]; rp = [E1["count"][b]["ratio_perm"] for b in Bl]
bi_lo = [E1["count"][b]["ratio_iid_nullband"][0] for b in Bl]; bi_hi = [E1["count"][b]["ratio_iid_nullband"][1] for b in Bl]
ax[0, 1].fill_between(Bl, bi_lo, bi_hi, color="C0", alpha=.18, label="iid null 90% range")
ax[0, 1].plot(Bl, ri, "o-", color="C0", label="primes / iid (N=16892)")
ax[0, 1].plot(Bl, rp, "s--", color="C3", label="primes / permuted primes")
B4 = sorted(E5b); ax[0, 1].plot(B4, [E5b[b]["ratio_iid"] for b in B4], "^-", color="C2", label="primes / iid (N=141448)")
ax[0, 1].fill_between(B4, [E5b[b]["iid_nullband"][0] for b in B4], [E5b[b]["iid_nullband"][1] for b in B4], color="C2", alpha=.12)
ax[0, 1].axhline(1, color="k", lw=0.6); ax[0, 1].set_xscale("log"); ax[0, 1].set_xlabel("block length B (primes)"); ax[0, 1].set_ylabel("block-mean variance ratio"); ax[0, 1].legend(fontsize=8)
ax[0, 1].set_title("E1: variance of block means, primes vs nulls")
# (c) spacing histogram
s_edges = np.linspace(0, 6, 61); hist = np.histogram(sp, bins=s_edges, density=True)[0]; mid = 0.5 * (s_edges[1:] + s_edges[:-1])
ax[0, 2].bar(mid, hist, width=0.1, alpha=.6, label="folded prime angles φ₆")
ax[0, 2].plot(mid, np.exp(-mid), "r-", lw=1.2, label="Poisson e^{-s}")
ax[0, 2].set_yscale("log"); ax[0, 2].set_xlabel("nearest-neighbour spacing s (mean 1)"); ax[0, 2].set_ylabel("density"); ax[0, 2].legend(fontsize=8)
ax[0, 2].set_title("E2: spacing of sorted angles (KS %.4f, iid 90%% [%.4f, %.4f])" % (ks_p, *band(ks_i)))
# (d) pair statistics vs norm gap
keys = list(PS); xs = np.arange(len(keys))
for k, (stat, col) in enumerate((("corr_c", "C0"), ("cc1", "C1"), ("cc2", "C2"), ("cc3", "C3"))):
    z = [(PS[g][stat] - PS[g]["null_mean"][stat]) / PS[g]["null_sd"][stat] for g in keys]
    ax[1, 0].plot(xs + 0.08 * k, z, "o", color=col, label=stat)
ax[1, 0].axhspan(-2, 2, color="gray", alpha=.15); ax[1, 0].axhline(0, color="k", lw=.6)
ax[1, 0].set_xticks(xs); ax[1, 0].set_xticklabels(keys, rotation=45, fontsize=8); ax[1, 0].set_xlabel("norm gap N(p') − N(p)"); ax[1, 0].set_ylabel("z-score vs permutation null"); ax[1, 0].legend(fontsize=8)
ax[1, 0].set_title("E2: correlations between primes of nearby norm")
# (e) E3: density ratio by angle + oop/tongue
ax[1, 1].bar(0.5 * (ab[1:] + ab[:-1]), dens_by_angle, width=0.02, alpha=.6, label="mean running-density ratio of earlier primes")
ax[1, 1].axhline(1, color="k", lw=.6)
for q in range(1, 6):
    for h in range(0, q // 2 + 1):
        if math.gcd(h, q) == 1 or q == 1: ax[1, 1].axvline(h / q, color="r", lw=.5, alpha=.5)
ax[1, 1].set_ylim(0.9, 1.1); ax[1, 1].set_xlabel("folded angle φ₆ = min(θ₆, 1−θ₆)"); ax[1, 1].set_ylabel("density ratio")
ax[1, 1].set_title("E3: where primes are locally deficient (red: tongues h/q, q ≤ 5)\nOOP frac %.3f (iid [%.3f,%.3f]); tongue frac OOP %.3f vs in %.3f" % (obs["frac_oop"], *E3["frac_oop"]["iid_band"], obs["tongue_oop"], obs["tongue_in"]), fontsize=9)
# (f) E5
nsE = [r["N"] for r in E5]
ax[1, 2].plot(nsE, [r["ratio100"] for r in E5], "o-", color="C0", label="block-variance ratio B=100 (primes/iid)")
ax[1, 2].fill_between(nsE, [r["band100"][0] for r in E5], [r["band100"][1] for r in E5], color="C0", alpha=.15)
ax[1, 2].plot(nsE, [r["cum_prime"] / r["cum_iid"] for r in E5], "s-", color="C3", label="cumulative |S_N|/√N, primes/iid")
ax[1, 2].fill_between(nsE, [r["cum_iid_band"][0] / r["cum_iid"] for r in E5], [r["cum_iid_band"][1] / r["cum_iid"] for r in E5], color="C3", alpha=.15)
ax[1, 2].plot(nsE, [r["inv_sqrt_logx"] / E5[0]["inv_sqrt_logx"] * (E5[0]["cum_prime"] / E5[0]["cum_iid"]) for r in E5], "k:", label="∝ 1/√log x (GRH-scale prime sums)")
ax[1, 2].axhline(1, color="k", lw=.6); ax[1, 2].set_xscale("log"); ax[1, 2].set_xlabel("N (split primes in norm order)"); ax[1, 2].set_ylabel("ratio to iid"); ax[1, 2].legend(fontsize=8)
ax[1, 2].set_title("E5: short-range (blocks) vs long-range (cumulative) regularity vs N")
plt.tight_layout(); fig.savefig(os.path.join(HERE, "hex_prime_regularity.png"), dpi=125)
json.dump(OUT, open(os.path.join(HERE, "hex_prime_regularity.json"), "w"), indent=1, default=float)
print("\nwrote hex_prime_regularity.png, hex_prime_regularity.json  (%.0f s)" % (time.time() - t0))
