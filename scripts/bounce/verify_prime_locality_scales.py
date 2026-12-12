"""
verify_prime_locality_scales.py — follow-up to verify_prime_locality.py.

verify_prime_locality.py found, on [1e7, 1e8), one new marginal correlation at W = 1e6 (90 windows):
mean_tot_res ~ prime deviation r = -0.235, shift-null p ~ 0.04.  This script asks whether that is a
real large-scale effect or the usual one-in-twenty at small n:
  (A) scale scan on [1e7, 1e8): W in {1e5, 2e5, 5e5, 1e6, 2e6, 3e6} — a real effect should persist
      across neighbouring scales, a chance hit should not;
  (B) genuinely out-of-sample: Collatz arrays extended to 2e8, same statistics on [1e8, 2e8) at
      W in {1e4, 1e5, 1e6} (10000 / 1000 / 100 windows), plus the pooled W = 1e6 series over
      [1e7, 2e8) (190 windows, each half detrended within its own range).
Statistics: mean_tot_res, mean_st, frac_tot_gt_p95, frac_totres_gt_p95 (per window) vs
dpi_li = pi(x+W) - pi(x) - sum_{n in window} 1/ln n; cubic detrend in ln(x + W/2) of both series;
Pearson r with Fisher CI, Spearman, and a circular-shift null (4000 shifts) that preserves autocorrelation.

Outputs: verify_prime_locality_scales_results.json, verify_prime_locality_scales.png
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_scales.py
(~5 min, ~10 GB peak)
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
N = 200_000_000
RNG = np.random.default_rng(11)
T0 = time.time()
R = {"N": N}


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


def collatz_st_tot(N):
    cur = np.arange(N + 1, dtype=np.int64)
    st = np.zeros(N + 1, np.int16)
    dest = np.arange(N + 1, dtype=np.int32)
    active = np.arange(2, N + 1, dtype=np.int64)
    while active.size:
        c = cur[active]
        c = np.where((c & 1).astype(bool), 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        done = c < active
        dest[active[done]] = c[done].astype(np.int32)
        active = active[~done]
    del cur, active, c, done
    tot = st.astype(np.int32)
    tot[:2] = 0
    ptr = dest.astype(np.int64)
    del dest
    ptr[:2] = 1
    while True:
        tot = tot + tot[ptr]
        ptr = ptr[ptr]
        if np.all(ptr[2:] == 1):
            break
    del ptr
    return st, tot


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    return isp


log("Collatz st/tot to 2e8")
st, tot = collatz_st_tot(N)
assert tot[27] == 111 and st[27] == 96 and tot[6171] == 261
assert tot[63728127] == 949
log(f"done; max tot below 2e8: {tot.max()} at {tot.argmax()}")
R["max_tot"] = dict(value=int(tot.max()), n=int(tot.argmax()))
log("sieve to 2e8")
isp = sieve(N)
assert isp[:10 ** 8 + 1].sum() == 5761455
log(f"pi(2e8) = {isp.sum()}")
R["pi_2e8"] = int(isp.sum())
lnn = np.zeros(N + 1)
lnn[2:] = np.log(np.arange(2, N + 1, dtype=np.float64))
inv_ln = np.zeros(N + 1)
inv_ln[2:] = 1.0 / lnn[2:]


def tot_res_fit(lo, hi):
    sel = slice(lo, hi)
    b, a = np.polyfit(lnn[sel], tot[sel].astype(float), 1)
    return a, b


def window_series(lo, hi, W, a, b):
    K = (hi - lo) // W
    xs = lo + np.arange(K) * W
    sl = slice(lo, lo + K * W)
    def agg(arr):
        return arr[sl].reshape(K, W)
    tot_w = agg(tot).astype(float)
    tres_w = tot_w - (a + b * agg(lnn))
    st_w = agg(st).astype(float)
    p95 = np.percentile(tot[sl], 95)
    p95_res = np.percentile(tres_w, 95)
    C = {
        "mean_tot_res": tres_w.mean(1),
        "mean_st": st_w.mean(1),
        "frac_tot_gt_p95": (tot_w > p95).mean(1),
        "frac_totres_gt_p95": (tres_w > p95_res).mean(1),
    }
    cnt = agg(isp).sum(1).astype(float)
    dpi = cnt - agg(inv_ln).sum(1)
    u = np.log(xs + W / 2)
    def detrend(v):
        return v - np.polyval(np.polyfit(u, v, 3), u)
    Cd = {k: detrend(v) for k, v in C.items()}
    Pd = detrend(dpi)
    return xs, Cd, Pd


def fisher_ci(r, n):
    h = 1.96 / np.sqrt(max(n - 3, 1))
    z = np.arctanh(r)
    return [float(np.tanh(z - h)), float(np.tanh(z + h))]


def shift_null(a, b, nshift=4000):
    n = len(a)
    a0 = (a - a.mean()) / a.std()
    b0 = (b - b.mean()) / b.std()
    obs = float((a0 * b0).mean())
    ms = max(2, n // 30)
    offs = RNG.integers(ms, n - ms, size=nshift)
    rs = np.array([(a0 * np.roll(b0, int(s))).mean() for s in offs])
    return obs, float(rs.std()), float((np.abs(rs) >= abs(obs)).mean())


def report(Cd, Pd, n, tag):
    out = {}
    band = 1.96 / np.sqrt(n)
    print(f"  {tag}: {n} windows; iid band +-{band:.3f}")
    for k, v in Cd.items():
        r = float(stats.pearsonr(v, Pd)[0])
        rho = float(stats.spearmanr(v, Pd)[0])
        obs, sd_sh, p_sh = shift_null(v, Pd)
        ci = fisher_ci(r, n)
        out[k] = dict(pearson=r, fisher_ci=ci, spearman=rho, shift_sd=sd_sh, shift_p=p_sh, n=int(n))
        flag = " *" if (ci[0] > 0 or ci[1] < 0) else ""
        flag += " (shift p<.05)" if p_sh < 0.05 else ""
        print(f"    {k:20s} r={r:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}]  rho={rho:+.3f}  shift sd {sd_sh:.3f}  shift p={p_sh:.3f}{flag}")
    return out


# (A) scale scan on [1e7, 1e8)
lo, hi = 10 ** 7, 10 ** 8
aA, bA = tot_res_fit(lo, hi)
log(f"=== (A) scale scan on [1e7,1e8); tot ~ {aA:.2f} + {bA:.3f} ln n ===")
R["A_scale_scan"] = {}
keepA = {}
for W in (10 ** 5, 2 * 10 ** 5, 5 * 10 ** 5, 10 ** 6, 2 * 10 ** 6, 3 * 10 ** 6):
    xs, Cd, Pd = window_series(lo, hi, W, aA, bA)
    R["A_scale_scan"][f"W{W}"] = report(Cd, Pd, len(xs), f"W={W:.0e}")
    keepA[W] = (xs, Cd, Pd)

# (B) out-of-sample [1e8, 2e8)
lo2, hi2 = 10 ** 8, 2 * 10 ** 8
aB, bB = tot_res_fit(lo2, hi2)
log(f"=== (B) out-of-sample [1e8,2e8); tot ~ {aB:.2f} + {bB:.3f} ln n ===")
R["B_out_of_sample"] = {}
keepB = {}
for W in (10 ** 4, 10 ** 5, 10 ** 6):
    xs, Cd, Pd = window_series(lo2, hi2, W, aB, bB)
    R["B_out_of_sample"][f"W{W}"] = report(Cd, Pd, len(xs), f"W={W:.0e}")
    keepB[W] = (xs, Cd, Pd)

# pooled W = 1e6 over [1e7, 2e8): 190 windows
log("=== pooled W=1e6 over [1e7,2e8) (each half detrended within its range) ===")
xsA, CdA, PdA = keepA[10 ** 6]
xsB, CdB, PdB = keepB[10 ** 6]
Cd_pool = {k: np.concatenate([CdA[k], CdB[k]]) for k in CdA}
Pd_pool = np.concatenate([PdA, PdB])
R["pooled_W1e6"] = report(Cd_pool, Pd_pool, len(Pd_pool), "pooled W=1e6")

# how many of the (A) scale-scan tests came out p<0.05?  (4 stats x 6 scales, strongly dependent)
hits = [(W, k, v["shift_p"]) for W, d in R["A_scale_scan"].items() for k, v in d.items() if v["shift_p"] < 0.05]
R["A_hits_p_lt_0.05"] = hits
print(f"  (A) tests with shift p < 0.05: {len(hits)} of {sum(len(d) for d in R['A_scale_scan'].values())}: {hits}")
hitsB = [(W, k, v["shift_p"]) for W, d in R["B_out_of_sample"].items() for k, v in d.items() if v["shift_p"] < 0.05]
R["B_hits_p_lt_0.05"] = hitsB
print(f"  (B) tests with shift p < 0.05: {len(hitsB)} of {sum(len(d) for d in R['B_out_of_sample'].values())}: {hitsB}")

# figure
BLUE, ORANGE, AQUA, INK2, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6})
fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.3), facecolor="#fcfcfb")
ax = axs[0]
Ws = sorted(int(k[1:]) for k in R["A_scale_scan"])
for k, col in (("mean_tot_res", BLUE), ("mean_st", AQUA), ("frac_totres_gt_p95", ORANGE)):
    rs = [R["A_scale_scan"][f"W{W}"][k]["pearson"] for W in Ws]
    lo_ci = [R["A_scale_scan"][f"W{W}"][k]["fisher_ci"][0] for W in Ws]
    hi_ci = [R["A_scale_scan"][f"W{W}"][k]["fisher_ci"][1] for W in Ws]
    ax.errorbar(Ws, rs, yerr=[np.array(rs) - lo_ci, np.array(hi_ci) - rs], fmt="o-", color=col, ms=4, lw=1.2, capsize=2, label=k)
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xscale("log")
ax.set_xlabel("window width W")
ax.set_ylabel("Pearson r vs prime deviation (detrended)")
ax.set_title("(A) scale scan on [1e7,1e8)", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
ax = axs[1]
Ws2 = sorted(int(k[1:]) for k in R["B_out_of_sample"])
for k, col in (("mean_tot_res", BLUE), ("mean_st", AQUA), ("frac_totres_gt_p95", ORANGE)):
    rs = [R["B_out_of_sample"][f"W{W}"][k]["pearson"] for W in Ws2]
    lo_ci = [R["B_out_of_sample"][f"W{W}"][k]["fisher_ci"][0] for W in Ws2]
    hi_ci = [R["B_out_of_sample"][f"W{W}"][k]["fisher_ci"][1] for W in Ws2]
    ax.errorbar(Ws2, rs, yerr=[np.array(rs) - lo_ci, np.array(hi_ci) - rs], fmt="s-", color=col, ms=4, lw=1.2, capsize=2, label=k)
ax.axhline(0, color=INK2, lw=0.8)
ax.set_xscale("log")
ax.set_xlabel("window width W")
ax.set_title("(B) out-of-sample [1e8,2e8)", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
ax = axs[2]
ax.scatter(PdA, CdA["mean_tot_res"], s=14, color=BLUE, alpha=0.7, linewidths=0,
           label=f"[1e7,1e8) r={R['A_scale_scan']['W1000000']['mean_tot_res']['pearson']:+.3f}")
ax.scatter(PdB, CdB["mean_tot_res"], s=14, color=ORANGE, alpha=0.7, linewidths=0,
           label=f"[1e8,2e8) r={R['B_out_of_sample']['W1000000']['mean_tot_res']['pearson']:+.3f}")
ax.set_xlabel("prime deviation per W=1e6 window (detrended)")
ax.set_ylabel("mean tot_res per window (detrended)")
ax.set_title(f"W=1e6: the marginal hit and its replication\npooled r={R['pooled_W1e6']['mean_tot_res']['pearson']:+.3f}, shift p={R['pooled_W1e6']['mean_tot_res']['shift_p']:.3f}", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
fig.suptitle("prime_locality verification: scale scan and second out-of-sample range", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.94))
png = os.path.join(HERE, "verify_prime_locality_scales.png")
fig.savefig(png, dpi=150, facecolor=fig.get_facecolor())
log(f"saved {png}")
with open(os.path.join(HERE, "verify_prime_locality_scales_results.json"), "w") as f:
    json.dump(R, f, indent=1)
log("saved verify_prime_locality_scales_results.json")
