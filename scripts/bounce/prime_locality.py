"""
prime_locality.py — does Collatz behave anomalously near 'out-of-place' primes?

Probe of the hypothesis that local irregularities in the distribution of primes
(windows with too many / too few primes, or a Chebyshev-psi excess) show up as
anomalous Collatz behaviour in the same window of integers.

What it does (all n <= N = 10^7, fully vectorised numpy, ~1 min):
  0. For every n: stopping time st(n) (f-steps to first value < n), stopping
     destination, peak of the stopping segment; then total stopping time tot(n)
     and global orbit maximum gmax(n) by pointer-jumping over destinations.
     Sieve: primes, von Mangoldt Lambda(n), omega(n), Omega(n).
  1. Windows [x, x+W), W = 10^4 (999 windows) and W = 10^5 (99 windows):
     Collatz stats  : mean tot, mean st, max gmax/n, mean log10(gmax/n),
                      frac(tot > global 95th pct), and the size-detrended
                      versions (tot residual after a + b ln n fit).
     Prime stats    : pi(x+W)-pi(x) - W/ln x ;  pi(x+W)-pi(x) - sum 1/ln n (li) ;
                      psi(x+W)-psi(x) - W.
     Pearson + Spearman with bootstrap 95% CIs (B = 1000), raw and detrended,
     lags -2..+2 (prime deviation of neighbouring windows).
  2. Controls:
     (a1) window-level 2-adic/3-adic quantities on consecutive windows — these
          are (nearly) constant by construction, which is the whole point;
     (a2) random-subset 'windows' (999 random samples of 10^4 odd n in
          [10^6,10^7]) where 2-adic composition genuinely varies: correlate
          mean st with frac(n = 3 mod 4), mean v2(3n+1), ..., and with the
          number of primes in the sample;
     (a3) variance decomposition (eta^2) of st and tot-residual by n mod 2^k,
          n mod 3, primality, omega(n), Omega(n);
     (b)  shuffled prime-deviation series (null band from 1000 shuffles);
     (c)  permuted stopping times (same distribution, random assignment to n)
          aggregated per window, correlated with the real prime deviation.
  3. Primes vs composites, n in [10^6, 10^7]: KS distance and mean difference
     (Welch CI and stratified-by-10^5-window CI) for st, tot, tot-residual,
     log10(gmax/n), against three baselines (all odd n; odd n coprime to 3;
     odd composites coprime to 3).  Also p = 1 mod 3 vs p = 2 mod 3, and the
     same split for composites coprime to 3.  Bonus: corr(st, omega), corr(st, Omega)
     among odd n coprime to 3.

Outputs: prime_locality.png, prime_locality_results.json (same directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/prime_locality.py
"""
import json
import os
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
N = 10_000_000
RNG = np.random.default_rng(20261003)
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# 0. Collatz arrays
# --------------------------------------------------------------------------
def collatz_arrays(N):
    n = np.arange(N + 1, dtype=np.int64)
    cur = n.copy()
    st = np.zeros(N + 1, np.int64)
    peak = n.copy()
    dest = n.copy()
    active = np.arange(2, N + 1)
    while active.size:
        c = cur[active]
        c = np.where(c & 1, 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        peak[active] = np.maximum(peak[active], c)
        done = c < n[active]
        dest[active[done]] = c[done]
        active = active[~done]
    assert peak.max() < 2 ** 62, "int64 overflow guard"
    # pointer jumping: tot(n) = st(n) + tot(dest(n)), gmax(n) = max(peak(n), gmax(dest(n)))
    tot = st.copy()
    tot[:2] = 0
    gmax = peak.copy()
    ptr = dest.copy()
    ptr[:2] = 1
    depth = 0
    while True:
        tot = tot + tot[ptr]
        gmax = np.maximum(gmax, gmax[ptr])
        ptr = ptr[ptr]
        depth += 1
        if np.all(ptr[2:] == 1):
            break
    return st, dest, tot, gmax, depth


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    primes = np.flatnonzero(isp)
    # von Mangoldt
    Lam = np.zeros(N + 1)
    Lam[primes] = np.log(primes)
    for p in primes[primes <= int(N ** 0.5)]:
        pk = p * p
        while pk <= N:
            Lam[pk] = np.log(p)
            pk *= p
    # omega (distinct prime factors) and Omega (with multiplicity)
    omega = np.zeros(N + 1, np.int8)
    Omega = np.zeros(N + 1, np.int8)
    for p in primes:
        omega[p::p] += 1
        pk = p
        while pk <= N:
            Omega[pk::pk] += 1
            pk *= p
    return isp, primes, Lam, omega, Omega


log("computing Collatz arrays")
st, dest, tot, gmax, depth = collatz_arrays(N)
log(f"done: mean st {st[2:].mean():.4f}, max st {st.max()}, mean tot {tot[2:].mean():.2f}, "
    f"max tot {tot.max()} (n={tot.argmax()}), pointer-jump depth {depth}")
# sanity against known values
assert tot[27] == 111 and st[27] == 96 and gmax[27] == 9232, "n=27 check failed"
assert tot[97] == 118 and tot[871] == 178 and tot[6171] == 261, "known record check failed"

log("sieving")
isp, primes, Lam, omega, Omega = sieve(N)
log(f"done: pi(10^7) = {isp.sum()} (expect 664579), pi(10^6) = {isp[:10**6+1].sum()} (expect 78498)")
assert isp.sum() == 664579 and isp[:10 ** 6 + 1].sum() == 78498

nn = np.arange(N + 1, dtype=np.float64)
lnn = np.zeros(N + 1)
lnn[2:] = np.log(nn[2:])
# size-detrended total stopping time: fit tot = a + b ln n over [10^4, 10^7)
sel = slice(10 ** 4, N)
b_tot, a_tot = np.polyfit(lnn[sel], tot[sel].astype(float), 1)
tot_res = tot - (a_tot + b_tot * lnn)
tot_res[:2] = 0
log(f"tot ~ {a_tot:.2f} + {b_tot:.3f} ln n   (detrending fit over [1e4, 1e7))")
log10_exc = np.zeros(N + 1)
log10_exc[1:] = np.log10(gmax[1:] / nn[1:])

RESULTS = {"N": N, "tot_fit": {"a": a_tot, "b": b_tot}}


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def boot_corr(x, y, B=1000):
    """Pearson & Spearman with percentile bootstrap 95% CIs."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    r = stats.pearsonr(x, y)[0]
    rho = stats.spearmanr(x, y)[0]
    idx = RNG.integers(0, n, size=(B, n))
    xb = x[idx]
    yb = y[idx]
    xb = xb - xb.mean(1, keepdims=True)
    yb = yb - yb.mean(1, keepdims=True)
    rb = (xb * yb).sum(1) / np.sqrt((xb ** 2).sum(1) * (yb ** 2).sum(1))
    rhob = np.empty(B)
    for i in range(B):
        rhob[i] = stats.spearmanr(x[idx[i]], y[idx[i]])[0]
    return dict(pearson=r, pearson_ci=list(np.percentile(rb, [2.5, 97.5])),
                spearman=rho, spearman_ci=list(np.percentile(rhob, [2.5, 97.5])), n=n)


def big_corr(x, y):
    """Pearson & Spearman with Fisher-z 95% CIs (for samples of millions; bootstrap is wasteful there)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    r = stats.pearsonr(x, y)[0]
    rho = stats.spearmanr(x, y)[0]
    h = 1.96 / np.sqrt(n - 3)
    def ci(v):
        z = np.arctanh(v)
        return [float(np.tanh(z - h)), float(np.tanh(z + h))]
    return dict(pearson=float(r), pearson_ci=ci(r), spearman=float(rho), spearman_ci=ci(rho), n=int(n))


def fmt(c):
    return (f"r={c['pearson']:+.3f} [{c['pearson_ci'][0]:+.3f},{c['pearson_ci'][1]:+.3f}]  "
            f"rho={c['spearman']:+.3f} [{c['spearman_ci'][0]:+.3f},{c['spearman_ci'][1]:+.3f}]")


def window_stats(W):
    """Per-window Collatz and prime statistics for x = W, 2W, ..., N-W."""
    K = N // W
    xs = np.arange(1, K) * W            # window starts
    def agg(a):
        return a[W:K * W].reshape(K - 1, W)
    tot_w = agg(tot.astype(float))
    st_w = agg(st.astype(float))
    exc_w = agg(log10_exc)
    tres_w = agg(tot_res)
    p95 = np.percentile(tot[W:K * W], 95)
    p95_res = np.percentile(tot_res[W:K * W], 95)
    C = {
        "mean_tot": tot_w.mean(1),
        "mean_st": st_w.mean(1),
        "max_exc_ratio": exc_w.max(1),           # log10 of max over window of gmax/n
        "mean_log_exc": exc_w.mean(1),
        "frac_tot_gt_p95": (tot_w > p95).mean(1),
        # size-detrended versions
        "mean_tot_res": tres_w.mean(1),
        "frac_totres_gt_p95": (tres_w > p95_res).mean(1),
    }
    cnt = agg(isp.astype(float)).sum(1)
    inv_ln = np.zeros(N + 1)
    inv_ln[2:] = 1.0 / lnn[2:]
    li = agg(inv_ln).sum(1)
    P = {
        "dpi_ln": cnt - W / np.log(xs),
        "dpi_li": cnt - li,
        "dpsi": agg(Lam).sum(1) - W,
    }
    # polynomial detrending in u = ln(x + W/2) (deg 3) for the as-asked stats
    u = np.log(xs + W / 2)
    def detrend(v, deg=3):
        return v - np.polyval(np.polyfit(u, v, deg), u)
    Cd = {k: detrend(v) for k, v in C.items()}
    Pd = {k: detrend(v) for k, v in P.items()}
    return xs, C, Cd, P, Pd, dict(p95=p95, p95_res=p95_res, prime_count=cnt)


# --------------------------------------------------------------------------
# 1. window correlations
# --------------------------------------------------------------------------
WIN = {}
for W in (10 ** 4, 10 ** 5):
    log(f"=== window analysis W = {W} ===")
    xs, C, Cd, P, Pd, meta = window_stats(W)
    out = {"n_windows": len(xs), "p95_tot": meta["p95"], "p95_tot_res": meta["p95_res"],
           "prime_count_mean": meta["prime_count"].mean(), "prime_count_sd": meta["prime_count"].std(),
           "collatz_sd": {k: float(v.std()) for k, v in C.items()},
           "collatz_sd_detrended": {k: float(v.std()) for k, v in Cd.items()},
           "prime_sd": {k: float(v.std()) for k, v in P.items()},
           "prime_mean": {k: float(v.mean()) for k, v in P.items()},
           "raw": {}, "detrended": {}, "lags": {}}
    print(f"  windows: {len(xs)}; primes per window {meta['prime_count'].mean():.1f} +- {meta['prime_count'].std():.1f}"
          f" (Poisson sd would be {np.sqrt(meta['prime_count'].mean()):.1f})")
    print(f"  prime stat means (should be ~0): " + ", ".join(f"{k}={v.mean():+.2f}" for k, v in P.items()))
    print(f"  Collatz stat sd raw / detrended:")
    for k in C:
        print(f"    {k:20s} {C[k].std():10.4f} {Cd[k].std():10.4f}")
    for ck in C:
        for pk in P:
            out["raw"][f"{ck}~{pk}"] = boot_corr(C[ck], P[pk])
            out["detrended"][f"{ck}~{pk}"] = boot_corr(Cd[ck], Pd[pk])
    print("  --- RAW (trend not removed; size trend in tot can leak) ---")
    for key, c in out["raw"].items():
        print(f"    {key:36s} {fmt(c)}")
    print("  --- DETRENDED (cubic in ln x removed from both series) ---")
    for key, c in out["detrended"].items():
        print(f"    {key:36s} {fmt(c)}")
    # lags: prime deviation of window k+lag vs Collatz stat of window k
    band = 1.96 / np.sqrt(len(xs))
    print(f"  --- lags (detrended Pearson; +-{band:.3f} is the 95% null band) ---")
    for ck in ("mean_tot_res", "mean_st", "max_exc_ratio", "frac_totres_gt_p95"):
        for pk in ("dpi_li", "dpsi"):
            row = {}
            for lag in range(-2, 3):
                if lag >= 0:
                    a, b = Cd[ck][:len(xs) - lag], Pd[pk][lag:]
                else:
                    a, b = Cd[ck][-lag:], Pd[pk][:len(xs) + lag]
                row[lag] = float(stats.pearsonr(a, b)[0])
            out["lags"][f"{ck}~{pk}"] = row
            print(f"    {ck:20s}~{pk:7s} " + "  ".join(f"lag{l:+d}:{r:+.3f}" for l, r in row.items()))
    WIN[W] = (xs, C, Cd, P, Pd, meta)
    RESULTS[f"W{W}"] = out


# --------------------------------------------------------------------------
# 2. controls
# --------------------------------------------------------------------------
log("=== controls ===")
W = 10 ** 4
xs, C, Cd, P, Pd, meta = WIN[W]
K = N // W
def agg(a):
    return a[W:K * W].reshape(K - 1, W)

nint = np.arange(N + 1, dtype=np.int64)
v2np1 = np.zeros(N + 1, np.int8)
m = nint + 1
k = 0
while True:
    even = (m & 1) == 0
    if not even.any():
        break
    v2np1[even] += 1
    m = np.where(even, m >> 1, m)
    k += 1
    if k > 40:
        break
ctrl_a1 = {
    "mean_v2(n+1)": agg(v2np1.astype(float)).mean(1),
    "frac_n=3mod4": agg(((nint & 3) == 3).astype(float)).mean(1),
    "frac_n=7mod8": agg(((nint & 7) == 7).astype(float)).mean(1),
    "frac_n=0mod3": agg((nint % 3 == 0).astype(float)).mean(1),
    "frac_n=2mod3": agg((nint % 3 == 2).astype(float)).mean(1),
}
RESULTS["control_a1_consecutive_windows"] = {}
print("  (a1) 2-adic/3-adic quantities over CONSECUTIVE windows of W=1e4 (sd across windows; "
      "corr with detrended mean_tot_res where defined):")
for kk, v in ctrl_a1.items():
    sd = v.std()
    if sd < 1e-12:
        r = float("nan")
        note = "constant (exactly equidistributed in every window)"
    else:
        r = float(stats.pearsonr(v, Cd["mean_tot_res"])[0])
        note = ""
    RESULTS["control_a1_consecutive_windows"][kk] = dict(sd=float(sd), corr_mean_tot_res=r)
    print(f"    {kk:14s} sd={sd:.2e}  r={r:+.3f}  {note}")

# (a2) random-subset windows among odd n in [1e6, 1e7]
log("  (a2) random-subset windows")
lo, hi = 10 ** 6, 10 ** 7
odd = np.arange(lo + 1, hi, 2, dtype=np.int64)
M = 999
samp = RNG.choice(odd, size=(M, W), replace=True)  # rows are random samples of odd n
v2_3n1 = np.zeros(N + 1, np.int8)
m = 3 * nint + 1
k = 0
while True:
    even = (m & 1) == 0
    if not even.any():
        break
    v2_3n1[even] += 1
    m = np.where(even, m >> 1, m)
    k += 1
    if k > 40:
        break
preds = {
    "frac_n=3mod4": ((samp & 3) == 3).mean(1),
    "frac_n=7mod8": ((samp & 7) == 7).mean(1),
    "mean_v2(3n+1)": v2_3n1[samp].mean(1),
    "frac_n=2mod3": (samp % 3 == 2).mean(1),
    "n_primes": isp[samp].sum(1).astype(float),
    "mean_omega": omega[samp].mean(1),
}
targets = {"mean_st": st[samp].mean(1), "mean_tot_res": tot_res[samp].mean(1),
           "mean_log_exc": log10_exc[samp].mean(1)}
RESULTS["control_a2_random_subsets"] = {}
print(f"    {M} random samples of {W} odd n in [1e6,1e7]; primes per sample {preds['n_primes'].mean():.0f}+-{preds['n_primes'].std():.0f}")
for tk, tv in targets.items():
    for pk, pv in preds.items():
        c = boot_corr(tv, pv, B=400)
        RESULTS["control_a2_random_subsets"][f"{tk}~{pk}"] = c
        print(f"    {tk:13s} ~ {pk:14s} {fmt(c)}")

# (a3) eta^2 decomposition on all n in [1e6, 1e7]
log("  (a3) eta^2 decomposition")
rng_all = np.arange(lo, hi, dtype=np.int64)
def eta2(y, g):
    g = np.asarray(g)
    cnt = np.bincount(g)
    s = np.bincount(g, weights=y)
    mask = cnt > 0
    gm = s[mask] / cnt[mask]
    between = (cnt[mask] * (gm - y.mean()) ** 2).sum()
    total = ((y - y.mean()) ** 2).sum()
    return float(between / total)
y_st = st[rng_all].astype(float)
y_tr = tot_res[rng_all]
RESULTS["control_a3_eta2"] = {}
rows = []
for kk in (1, 2, 3, 4, 6, 8, 10, 12):
    g = (rng_all & ((1 << kk) - 1)).astype(np.int64)
    rows.append((f"n mod 2^{kk}", eta2(y_st, g), eta2(y_tr, g)))
rows.append(("n mod 3", eta2(y_st, rng_all % 3), eta2(y_tr, rng_all % 3)))
rows.append(("n mod 9", eta2(y_st, rng_all % 9), eta2(y_tr, rng_all % 9)))
rows.append(("is prime", eta2(y_st, isp[rng_all].astype(int)), eta2(y_tr, isp[rng_all].astype(int))))
rows.append(("omega(n)", eta2(y_st, omega[rng_all].astype(int)), eta2(y_tr, omega[rng_all].astype(int))))
rows.append(("Omega(n)", eta2(y_st, Omega[rng_all].astype(int)), eta2(y_tr, Omega[rng_all].astype(int))))
# odd-only versions for primality/omega (removes the parity confound)
odd_all = rng_all[rng_all & 1 == 1]
odd_all = odd_all[odd_all % 3 != 0]
ys_o = st[odd_all].astype(float)
yt_o = tot_res[odd_all]
rows.append(("is prime | odd, 3-coprime", eta2(ys_o, isp[odd_all].astype(int)), eta2(yt_o, isp[odd_all].astype(int))))
rows.append(("omega(n) | odd, 3-coprime", eta2(ys_o, omega[odd_all].astype(int)), eta2(yt_o, omega[odd_all].astype(int))))
rows.append(("Omega(n) | odd, 3-coprime", eta2(ys_o, Omega[odd_all].astype(int)), eta2(yt_o, Omega[odd_all].astype(int))))
rows.append(("n mod 2^8 | odd, 3-coprime", eta2(ys_o, (odd_all & 255).astype(int)), eta2(yt_o, (odd_all & 255).astype(int))))
print("    grouping                    eta2(st)   eta2(tot_res)")
for name, e1, e2 in rows:
    RESULTS["control_a3_eta2"][name] = dict(st=e1, tot_res=e2)
    print(f"    {name:28s} {e1:9.5f} {e2:12.5f}")

# (b) shuffled prime deviation
log("  (b) shuffled prime deviation null band")
RESULTS["control_b_shuffle"] = {}
for ck in ("mean_tot_res", "mean_st", "max_exc_ratio", "frac_totres_gt_p95"):
    rs = np.array([stats.pearsonr(Cd[ck], RNG.permutation(Pd["dpi_li"]))[0] for _ in range(1000)])
    obs = float(stats.pearsonr(Cd[ck], Pd["dpi_li"])[0])
    pval = float((np.abs(rs) >= abs(obs)).mean())
    RESULTS["control_b_shuffle"][ck] = dict(observed=obs, null_2p5=float(np.percentile(rs, 2.5)),
                                          null_97p5=float(np.percentile(rs, 97.5)), p_perm=pval)
    print(f"    {ck:20s} observed r={obs:+.3f}; shuffle null 95% band [{np.percentile(rs, 2.5):+.3f}, "
          f"{np.percentile(rs, 97.5):+.3f}]; permutation p={pval:.3f}")
shuffled_dpi = RNG.permutation(Pd["dpi_li"])  # one shuffle kept for the figure

# (c) permuted stopping times aggregated per window
log("  (c) permuted stopping-time series")
RESULTS["control_c_permuted_tot"] = {}
seg = tot_res[W:K * W]
rs_c = []
for _ in range(200):
    perm_w = RNG.permutation(seg).reshape(K - 1, W).mean(1)
    rs_c.append(stats.pearsonr(perm_w, Pd["dpi_li"])[0])
rs_c = np.array(rs_c)
RESULTS["control_c_permuted_tot"] = dict(mean=float(rs_c.mean()), sd=float(rs_c.std()),
                                         band=[float(np.percentile(rs_c, 2.5)), float(np.percentile(rs_c, 97.5))])
print(f"    permuted tot_res window means vs real dpi_li: r = {rs_c.mean():+.3f} +- {rs_c.std():.3f} over 200 permutations")


# --------------------------------------------------------------------------
# 3. primes vs composites in [1e6, 1e7]
# --------------------------------------------------------------------------
log("=== primes vs composites in [1e6, 1e7] ===")
pr = primes[(primes >= lo) & (primes < hi)]
odd_n = np.arange(lo + 1, hi, 2, dtype=np.int64)
odd_c3 = odd_n[odd_n % 3 != 0]
comp_c3 = odd_c3[~isp[odd_c3]]
bases = {"all odd n": odd_n, "odd n coprime to 3": odd_c3, "odd composites coprime to 3": comp_c3}
measures = {"st": st.astype(float), "tot": tot.astype(float), "tot_res": tot_res, "log10_exc": log10_exc}
print(f"  primes: {len(pr)}; odd: {len(odd_n)}; odd coprime 3: {len(odd_c3)}; odd composite coprime 3: {len(comp_c3)}")
print(f"  mean ln n: primes {lnn[pr].mean():.4f}, odd composites coprime 3 {lnn[comp_c3].mean():.4f}; "
      f"predicted size effect on tot = b*dln = {b_tot * (lnn[pr].mean() - lnn[comp_c3].mean()):+.3f} steps")
RESULTS["primes_vs_composites"] = {"n_primes": int(len(pr)),
                                    "mean_lnn_primes": float(lnn[pr].mean()),
                                    "mean_lnn_odd_comp_c3": float(lnn[comp_c3].mean()),
                                    "predicted_size_effect_tot": float(b_tot * (lnn[pr].mean() - lnn[comp_c3].mean())),
                                    "comparisons": {}}
edges = np.arange(lo, hi + 1, 10 ** 5)


def compare(A, B, y, label):
    ya, yb = y[A], y[B]
    D, pks = stats.ks_2samp(ya, yb, method="asymp")
    diff = ya.mean() - yb.mean()
    se = np.sqrt(ya.var(ddof=1) / len(ya) + yb.var(ddof=1) / len(yb))
    # stratified by 1e5 sub-windows
    ia = np.searchsorted(edges, A, side="right") - 1
    ib = np.searchsorted(edges, B, side="right") - 1
    ma = np.bincount(ia, weights=ya, minlength=len(edges) - 1) / np.maximum(np.bincount(ia, minlength=len(edges) - 1), 1)
    mb = np.bincount(ib, weights=yb, minlength=len(edges) - 1) / np.maximum(np.bincount(ib, minlength=len(edges) - 1), 1)
    d_k = (ma - mb)[:len(edges) - 1]
    sdiff = d_k.mean()
    sse = d_k.std(ddof=1) / np.sqrt(len(d_k))
    pooled_sd = np.sqrt((ya.var() + yb.var()) / 2)
    res = dict(KS_D=float(D), KS_p=float(pks), mean_diff=float(diff), welch_ci=[float(diff - 1.96 * se), float(diff + 1.96 * se)],
               strat_mean_diff=float(sdiff), strat_ci=[float(sdiff - 1.96 * sse), float(sdiff + 1.96 * sse)],
               cohen_d=float(diff / pooled_sd), nA=int(len(ya)), nB=int(len(yb)),
               mean_A=float(ya.mean()), mean_B=float(yb.mean()))
    print(f"    {label:58s} KS D={D:.5f} (p={pks:.2g})  diff={diff:+.4f} [{diff-1.96*se:+.4f},{diff+1.96*se:+.4f}]"
          f"  strat={sdiff:+.4f} [{sdiff-1.96*sse:+.4f},{sdiff+1.96*sse:+.4f}]  d={diff/pooled_sd:+.4f}")
    return res


for mk, y in measures.items():
    print(f"  --- measure: {mk} (sd over odd n = {y[odd_n].std():.3f}) ---")
    for bk, B in bases.items():
        RESULTS["primes_vs_composites"]["comparisons"][f"{mk}: primes vs {bk}"] = compare(pr, B, y, f"{mk}: primes vs {bk}")
    p1, p2 = pr[pr % 3 == 1], pr[pr % 3 == 2]
    RESULTS["primes_vs_composites"]["comparisons"][f"{mk}: p=1mod3 vs p=2mod3"] = compare(p1, p2, y, f"{mk}: primes 1 mod 3 vs primes 2 mod 3")
    c1, c2 = comp_c3[comp_c3 % 3 == 1], comp_c3[comp_c3 % 3 == 2]
    RESULTS["primes_vs_composites"]["comparisons"][f"{mk}: comp=1mod3 vs comp=2mod3"] = compare(c1, c2, y, f"{mk}: odd composites 1 mod 3 vs 2 mod 3")
    o1, o2 = odd_c3[odd_c3 % 3 == 1], odd_c3[odd_c3 % 3 == 2]
    RESULTS["primes_vs_composites"]["comparisons"][f"{mk}: odd=1mod3 vs odd=2mod3"] = compare(o1, o2, y, f"{mk}: all odd 1 mod 3 vs 2 mod 3")

# KS null scale for reference
nA, nB = len(pr), len(comp_c3)
RESULTS["primes_vs_composites"]["KS_null_scale_1p36"] = float(1.36 * np.sqrt((nA + nB) / (nA * nB)))
print(f"  KS null scale (1.36*sqrt((n1+n2)/(n1 n2))) for primes vs odd composites = "
      f"{RESULTS['primes_vs_composites']['KS_null_scale_1p36']:.5f}")

# residue-class equidistribution check: primes mod 2^k vs odd composites mod 2^k (TV distance)
for kk in (4, 8):
    mod = 1 << kk
    hp = np.bincount(pr & (mod - 1), minlength=mod) / len(pr)
    hc = np.bincount(comp_c3 & (mod - 1), minlength=mod) / len(comp_c3)
    tv = 0.5 * np.abs(hp - hc).sum()
    RESULTS["primes_vs_composites"][f"TV_mod2^{kk}_primes_vs_comp"] = float(tv)
    print(f"  total-variation distance of residue distributions mod 2^{kk}, primes vs odd composites: {tv:.5f}")

# bonus: factorisation structure vs stopping time among odd n coprime to 3
c_om = big_corr(st[odd_c3], omega[odd_c3])
c_Om = big_corr(st[odd_c3], Omega[odd_c3])
c_om_t = big_corr(tot_res[odd_c3], omega[odd_c3])
c_Om_t = big_corr(tot_res[odd_c3], Omega[odd_c3])
RESULTS["factorisation_vs_collatz_odd_c3"] = {"st~omega": c_om, "st~Omega": c_Om, "tot_res~omega": c_om_t, "tot_res~Omega": c_Om_t}
print(f"  odd n coprime to 3, n={len(odd_c3)}:  st~omega {fmt(c_om)}")
print(f"                                   st~Omega {fmt(c_Om)}")
print(f"                                   tot_res~omega {fmt(c_om_t)}")
print(f"                                   tot_res~Omega {fmt(c_Om_t)}")
# mean st by omega
print("  mean st / mean tot_res by omega(n), odd n coprime to 3:")
for w in range(1, 8):
    sel_w = odd_c3[omega[odd_c3] == w]
    if len(sel_w) > 1000:
        print(f"    omega={w}: n={len(sel_w):8d}  mean st={st[sel_w].mean():.4f}  mean tot_res={tot_res[sel_w].mean():+.4f}")
        RESULTS["factorisation_vs_collatz_odd_c3"][f"omega={w}"] = dict(n=int(len(sel_w)), mean_st=float(st[sel_w].mean()),
                                                                          mean_tot_res=float(tot_res[sel_w].mean()))


# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
log("figure")
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})
fig, axs = plt.subplots(2, 3, figsize=(13.5, 8.2), facecolor="#fcfcfb")
xs, C, Cd, P, Pd, meta = WIN[10 ** 4]

ax = axs[0, 0]
c = RESULTS["W10000"]["detrended"]["mean_tot_res~dpi_li"]
ax.scatter(Pd["dpi_li"], Cd["mean_tot_res"], s=7, color=BLUE, alpha=0.55, linewidths=0)
ax.set_xlabel("prime-count deviation in window  pi(x+W)-pi(x) - li")
ax.set_ylabel("mean total stopping time, size-detrended (steps)")
ax.set_title(f"A. Collatz vs local prime density, W=1e4 (999 windows)\nPearson r={c['pearson']:+.3f} "
             f"[{c['pearson_ci'][0]:+.3f},{c['pearson_ci'][1]:+.3f}], Spearman {c['spearman']:+.3f}", fontsize=9)

ax = axs[0, 1]
r_sh = stats.pearsonr(shuffled_dpi, Cd["mean_tot_res"])[0]
ax.scatter(shuffled_dpi, Cd["mean_tot_res"], s=7, color=ORANGE, alpha=0.55, linewidths=0)
ax.set_xlabel("SHUFFLED prime-count deviation (control b)")
ax.set_ylabel("mean total stopping time, size-detrended (steps)")
ax.set_title(f"B. Control: same y, prime deviation shuffled across windows\nPearson r={r_sh:+.3f}", fontsize=9)

ax = axs[0, 2]
c2 = RESULTS["W10000"]["detrended"]["mean_tot_res~dpsi"]
ax.scatter(Pd["dpsi"], Cd["mean_tot_res"], s=7, color=AQUA, alpha=0.55, linewidths=0)
ax.set_xlabel("Chebyshev deviation  psi(x+W)-psi(x) - W")
ax.set_ylabel("mean total stopping time, size-detrended (steps)")
ax.set_title(f"C. Collatz vs Chebyshev psi deviation, W=1e4\nPearson r={c2['pearson']:+.3f} "
             f"[{c2['pearson_ci'][0]:+.3f},{c2['pearson_ci'][1]:+.3f}]", fontsize=9)

ax = axs[1, 0]
ca = RESULTS["control_a2_random_subsets"]["mean_st~frac_n=3mod4"]
cb = RESULTS["control_a2_random_subsets"]["mean_st~n_primes"]
pv = preds["frac_n=3mod4"]
ax.scatter((pv - pv.mean()) / pv.std(), targets["mean_st"], s=7, color=BLUE, alpha=0.55, linewidths=0,
           label=f"frac(n=3 mod 4), r={ca['pearson']:+.3f}")
pv = preds["n_primes"]
ax.scatter((pv - pv.mean()) / pv.std(), targets["mean_st"], s=7, color=ORANGE, alpha=0.55, linewidths=0,
           label=f"number of primes, r={cb['pearson']:+.3f}")
ax.set_xlabel("predictor (standardised) over 999 random samples of 1e4 odd n in [1e6,1e7]")
ax.set_ylabel("mean stopping time of the sample (steps)")
ax.set_title("D. Control (a2): a 2-adic predictor vs a primality predictor,\nsame sampling design", fontsize=9)
ax.legend(frameon=False, fontsize=8, loc="upper left")

ax = axs[1, 1]
ya = st[pr]
yb = st[comp_c3]
vals = np.arange(1, 60)
Fa = np.searchsorted(np.sort(ya), vals, side="right") / len(ya)
Fb = np.searchsorted(np.sort(yb), vals, side="right") / len(yb)
D = RESULTS["primes_vs_composites"]["comparisons"]["st: primes vs odd composites coprime to 3"]["KS_D"]
ax.step(vals, Fa - Fb, where="post", color=BLUE, lw=1.5, label="primes minus odd composites (3-coprime)")
ya2 = st[pr[pr % 3 == 1]]
yb2 = st[pr[pr % 3 == 2]]
Fa2 = np.searchsorted(np.sort(ya2), vals, side="right") / len(ya2)
Fb2 = np.searchsorted(np.sort(yb2), vals, side="right") / len(yb2)
ax.step(vals, Fa2 - Fb2, where="post", color=ORANGE, lw=1.5, label="primes 1 mod 3 minus primes 2 mod 3")
ns = RESULTS["primes_vs_composites"]["KS_null_scale_1p36"]
ax.axhline(ns, color=INK2, lw=0.8, ls="--")
ax.axhline(-ns, color=INK2, lw=0.8, ls="--", label="KS 5% null scale")
ax.set_xlabel("stopping time s (f-steps to first value < n)")
ax.set_ylabel("ECDF difference  F_primes(s) - F_baseline(s)")
ax.set_title(f"E. Stopping-time distribution, primes vs composites in [1e6,1e7]\nKS D = {D:.5f}", fontsize=9)
ax.legend(frameon=False, fontsize=8, loc="lower right")

ax = axs[1, 2]
# lag profile for the main pair at both scales
lags = list(range(-2, 3))
for W_, col, lab in ((10 ** 4, BLUE, "W=1e4 (999 windows)"), (10 ** 5, ORANGE, "W=1e5 (99 windows)")):
    row = RESULTS[f"W{W_}"]["lags"]["mean_tot_res~dpi_li"]
    ax.plot(lags, [row[l] for l in lags], "o-", color=col, lw=1.5, ms=5, label=lab)
    band = 1.96 / np.sqrt(RESULTS[f"W{W_}"]["n_windows"])
    ax.axhspan(-band, band, color=col, alpha=0.08, lw=0)
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xticks(lags)
ax.set_xlabel("lag (prime deviation of window k+lag vs Collatz stat of window k)")
ax.set_ylabel("Pearson r (detrended)")
ax.set_title("F. Lag profile, mean tot (detrended) vs prime deviation\nshaded: 95% null bands", fontsize=9)
ax.legend(frameon=False, fontsize=8)

fig.suptitle("Does Collatz behave anomalously where primes are out of place?  (n <= 1e7)", fontsize=11, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out_png = os.path.join(HERE, "prime_locality.png")
fig.savefig(out_png, dpi=160, facecolor=fig.get_facecolor())
log(f"saved {out_png}")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(str(type(o)))


with open(os.path.join(HERE, "prime_locality_results.json"), "w") as f:
    json.dump(RESULTS, f, indent=1, default=_default)
log("saved prime_locality_results.json")
