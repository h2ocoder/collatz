"""
verify_prime_locality.py — skeptical re-check of the 'prime-locality' probe (prime_locality.py).

CLAIM under test: window-level Collatz statistics are uncorrelated with local prime-density
deviations at W = 1e4 (999 windows, x <= 1e7) and W = 1e5 (99 windows); the two CIs that
exclude 0 (frac(tot > p95) ~ dpi, negative at both scales) are chance hits.

What this script does (n <= 1e8, numpy, ~2-3 min, ~6 GB):
  1. Recomputes st, tot, gmax to 1e8 and the prime sieve + von Mangoldt; re-derives the probe's
     W = 1e4 and W = 1e5 window correlations on [W, 1e7) with the SAME pipeline (li deviation,
     cubic detrend in ln(x + W/2)) and checks they match the probe's log to 3 decimals.
  2. Validates the prime side: sd of the per-window pi and psi deviations vs the
     Montgomery-Soundararajan (2004) short-interval variance  H (log(x/H) - gamma - log 2pi + 1)
     (local form of their H(log(X/H) - gamma - log 2pi), which is the average over x in [0, X]).
  3. Autocorrelation (lags 1..5) of every detrended series, and a circular-shift null
     (prime series shifted against the Collatz series by >= 5 windows, 4000 shifts) that
     preserves BOTH series' autocorrelation — the probe's iid bootstrap / shuffle nulls do not.
  4. Effective number of independent tests: eigenvalue-based n_eff of the 7 detrended Collatz
     stats and of the 3 prime stats.
  5. OUT-OF-SAMPLE replication on [1e7, 1e8): W = 1e4 (9000 windows), W = 1e5 (900), W = 1e6 (90).
     All 7 x 3 pairs, Pearson with Fisher CI and shift-null p; sign check of the two 'chance hits'.
     Also the gaps-script tail test (|dpi| top-10% windows vs all, mean_tot_res) on the new range.

Outputs: verify_prime_locality_results.json, verify_prime_locality.png (same directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality.py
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
N = 100_000_000
RNG = np.random.default_rng(7)
T0 = time.time()
R = {"N": N}
EULER_GAMMA = 0.5772156649015329


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# Collatz arrays (same algorithm as the probe; dest stored as int32 to save memory)
# --------------------------------------------------------------------------
def collatz_arrays(N):
    cur = np.arange(N + 1, dtype=np.int64)
    st = np.zeros(N + 1, np.int16)
    peak = np.arange(N + 1, dtype=np.int64)
    dest = np.arange(N + 1, dtype=np.int32)
    active = np.arange(2, N + 1, dtype=np.int64)
    while active.size:
        c = cur[active]
        c = np.where((c & 1).astype(bool), 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        peak[active] = np.maximum(peak[active], c)
        done = c < active
        dest[active[done]] = c[done].astype(np.int32)
        active = active[~done]
    assert peak.max() < 2 ** 62
    del cur
    tot = st.astype(np.int32)
    tot[:2] = 0
    gmax = peak
    ptr = dest.astype(np.int64)
    ptr[:2] = 1
    depth = 0
    while True:
        tot = tot + tot[ptr]
        gmax = np.maximum(gmax, gmax[ptr])
        ptr = ptr[ptr]
        depth += 1
        if np.all(ptr[2:] == 1):
            break
    del ptr, dest
    return st, tot, gmax, depth


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    primes = np.flatnonzero(isp)
    Lam = np.zeros(N + 1)
    Lam[primes] = np.log(primes)
    for p in primes[primes <= int(N ** 0.5)]:
        pk = p * p
        while pk <= N:
            Lam[pk] = np.log(p)
            pk *= p
    return isp, Lam


log("Collatz arrays to 1e8")
st, tot, gmax, depth = collatz_arrays(N)
assert tot[27] == 111 and st[27] == 96 and gmax[27] == 9232
assert tot[97] == 118 and tot[871] == 178 and tot[6171] == 261
log(f"done (pointer depth {depth}); max tot {tot.max()} at {tot.argmax()} (expect 949 at 63728127)")
assert tot.max() == 949 and tot.argmax() == 63728127
log("sieve + von Mangoldt")
isp, Lam = sieve(N)
assert isp.sum() == 5761455 and isp[:10 ** 7 + 1].sum() == 664579
nn = np.arange(N + 1, dtype=np.float64)
lnn = np.zeros(N + 1)
lnn[2:] = np.log(nn[2:])
inv_ln = np.zeros(N + 1)
inv_ln[2:] = 1.0 / lnn[2:]
log10_exc = np.zeros(N + 1)
log10_exc[1:] = np.log10(gmax[1:] / nn[1:])
del gmax


def tot_res_fit(lo, hi):
    """size-detrended tot: tot - (a + b ln n), fitted on [lo, hi) exactly as the probe did."""
    sel = slice(lo, hi)
    b, a = np.polyfit(lnn[sel], tot[sel].astype(float), 1)
    tr = tot - (a + b * lnn)
    tr[:2] = 0
    return tr, a, b


# --------------------------------------------------------------------------
# window machinery (mirrors prime_locality.window_stats, parametrised by range)
# --------------------------------------------------------------------------
def window_stats(lo, hi, W, tot_res):
    K = (hi - lo) // W
    xs = lo + np.arange(K) * W
    def agg(a):
        return a[lo:lo + K * W].reshape(K, W)
    tot_w = agg(tot.astype(float))
    st_w = agg(st.astype(float))
    exc_w = agg(log10_exc)
    tres_w = agg(tot_res)
    p95 = np.percentile(tot[lo:lo + K * W], 95)
    p95_res = np.percentile(tot_res[lo:lo + K * W], 95)
    C = {
        "mean_tot": tot_w.mean(1),
        "mean_st": st_w.mean(1),
        "max_exc_ratio": exc_w.max(1),
        "mean_log_exc": exc_w.mean(1),
        "frac_tot_gt_p95": (tot_w > p95).mean(1),
        "mean_tot_res": tres_w.mean(1),
        "frac_totres_gt_p95": (tres_w > p95_res).mean(1),
    }
    cnt = agg(isp.astype(float)).sum(1)
    li = agg(inv_ln).sum(1)
    P = {
        "dpi_ln": cnt - W / np.log(xs),
        "dpi_li": cnt - li,
        "dpsi": agg(Lam).sum(1) - W,
    }
    u = np.log(xs + W / 2)
    def detrend(v, deg=3):
        return v - np.polyval(np.polyfit(u, v, deg), u)
    Cd = {k: detrend(v) for k, v in C.items()}
    Pd = {k: detrend(v) for k, v in P.items()}
    return xs, C, Cd, P, Pd, dict(p95=float(p95), p95_res=float(p95_res), cnt=cnt, li=li)


def fisher_ci(r, n):
    h = 1.96 / np.sqrt(n - 3)
    z = np.arctanh(r)
    return [float(np.tanh(z - h)), float(np.tanh(z + h))]


def acf(v, maxlag=5):
    v = v - v.mean()
    d = (v * v).sum()
    return [float((v[:-k] * v[k:]).sum() / d) for k in range(1, maxlag + 1)]


def shift_null(a, b, nshift=4000, minshift=5):
    """circular-shift null for Pearson r(a, b): shift b by a random offset in [minshift, n-minshift]."""
    n = len(a)
    a0 = (a - a.mean()) / a.std()
    b0 = (b - b.mean()) / b.std()
    obs = float((a0 * b0).mean())
    offs = RNG.integers(minshift, n - minshift, size=nshift)
    rs = np.array([(a0 * np.roll(b0, int(s))).mean() for s in offs])
    return obs, float(rs.std()), float((np.abs(rs) >= abs(obs)).mean()), [float(np.percentile(rs, 2.5)), float(np.percentile(rs, 97.5))]


def n_eff_tests(M):
    """Cheverud/Nyholt-style effective number of independent variables from a correlation matrix."""
    lam = np.linalg.eigvalsh(np.corrcoef(M))
    lam = np.clip(lam, 0, None)
    k = len(lam)
    # Nyholt 2004: M_eff = 1 + (k - 1)(1 - Var(lam)/k)
    nyholt = 1 + (k - 1) * (1 - lam.var() / k)
    # participation ratio
    pr = lam.sum() ** 2 / (lam ** 2).sum()
    return float(nyholt), float(pr)


def ms_predicted_sd(xs, W):
    """Montgomery-Soundararajan local variance of psi(x+H)-psi(x)-H:  H (log(x/H) - (gamma + log 2pi - 1));
    for pi: divide by log^2 x.  Returns (sd_dpsi, sd_dpi) predicted for the window set."""
    # MS: (1/X) int_0^X (psi(x+H)-psi(x)-H)^2 dx ~ H (log(X/H) - gamma - log 2pi); since the mean of log(x/H)
    # over x uniform on [0, X] is log(X/H) - 1, the local variance at x is H (log(x/H) - (gamma + log 2pi - 1)).
    B = EULER_GAMMA + np.log(2 * np.pi) - 1
    xm = xs + W / 2
    var_psi = W * (np.log(xm / W) - B)
    var_psi = np.clip(var_psi, 0, None)
    return float(np.sqrt(var_psi.mean())), float(np.sqrt((var_psi / np.log(xm) ** 2).mean()))


def analyse_range(lo, hi, W, tot_res, label, probe_ref=None):
    xs, C, Cd, P, Pd, meta = window_stats(lo, hi, W, tot_res)
    n = len(xs)
    out = {"lo": lo, "hi": hi, "W": W, "n_windows": int(n), "pairs": {}, "acf": {}, "prime_sd": {}, "ms_pred": {}}
    log(f"=== {label}: W={W:.0e}, [{lo:.0e},{hi:.0e}) -> {n} windows ===")
    sd_psi_pred, sd_pi_pred = ms_predicted_sd(xs, W)
    out["prime_sd"] = {k: float(v.std()) for k, v in P.items()}
    out["prime_sd_detrended"] = {k: float(v.std()) for k, v in Pd.items()}
    out["ms_pred"] = dict(sd_dpsi=sd_psi_pred, sd_dpi=sd_pi_pred, poisson_sd_pi=float(np.sqrt(meta["cnt"].mean())))
    print(f"  prime deviations: sd(dpi_li) = {P['dpi_li'].std():.2f} (detr {Pd['dpi_li'].std():.2f}), "
          f"sd(dpsi) = {P['dpsi'].std():.1f} (detr {Pd['dpsi'].std():.1f});  Montgomery-Soundararajan prediction: "
          f"sd(dpi) = {sd_pi_pred:.2f}, sd(dpsi) = {sd_psi_pred:.1f};  Poisson sd(pi) = {np.sqrt(meta['cnt'].mean()):.2f}")
    print(f"  mean dpi_li = {P['dpi_li'].mean():+.3f}, mean dpsi = {P['dpsi'].mean():+.2f}  (trend-free: li-pi grows ~sqrt(x)/ln x)")
    # autocorrelation
    print("  lag-1..5 autocorrelation of detrended series:")
    for k, v in list(Cd.items()) + list(Pd.items()):
        a = acf(v)
        out["acf"][k] = a
        flag = "  <-- autocorrelated" if abs(a[0]) > 3 / np.sqrt(n) else ""
        print(f"    {k:20s} " + " ".join(f"{x:+.3f}" for x in a) + flag)
    band = 1.96 / np.sqrt(n)
    print(f"  pairs (detrended Pearson; iid band +-{band:.3f}; shift-null preserves autocorrelation):")
    print(f"    {'pair':36s} {'r':>7s} {'Fisher 95% CI':>18s} {'rho':>7s} {'shift sd':>8s} {'shift p':>7s}")
    for ck in C:
        for pk in P:
            r = float(stats.pearsonr(Cd[ck], Pd[pk])[0])
            rho = float(stats.spearmanr(Cd[ck], Pd[pk])[0])
            obs, sd_sh, p_sh, band_sh = shift_null(Cd[ck], Pd[pk], nshift=2000 if n > 5000 else 4000)
            ci = fisher_ci(r, n)
            rec = dict(pearson=r, fisher_ci=ci, spearman=rho, shift_sd=sd_sh, shift_p=p_sh, shift_band=band_sh)
            if probe_ref is not None and f"{ck}~{pk}" in probe_ref:
                rec["probe_pearson"] = probe_ref[f"{ck}~{pk}"]["pearson"]
                rec["match_probe"] = bool(abs(rec["probe_pearson"] - r) < 5e-4)
            out["pairs"][f"{ck}~{pk}"] = rec
            star = " *" if ci[0] > 0 or ci[1] < 0 else ""
            star2 = " (shift p<.05)" if p_sh < 0.05 else ""
            pm = ""
            if "probe_pearson" in rec:
                pm = f"  probe {rec['probe_pearson']:+.3f} {'OK' if rec['match_probe'] else 'MISMATCH'}"
            print(f"    {ck + '~' + pk:36s} {r:+7.3f} [{ci[0]:+.3f},{ci[1]:+.3f}] {rho:+7.3f} {sd_sh:8.3f} {p_sh:7.3f}{star}{star2}{pm}")
    # effective number of tests
    Cm = np.vstack([Cd[k] for k in C])
    Pm = np.vstack([Pd[k] for k in P])
    nyC, prC = n_eff_tests(Cm)
    nyP, prP = n_eff_tests(Pm)
    out["n_eff"] = dict(collatz_nyholt=nyC, collatz_participation=prC, prime_nyholt=nyP, prime_participation=prP,
                        product_nyholt=nyC * nyP)
    print(f"  effective # independent tests: Collatz stats {nyC:.2f} (Nyholt) / {prC:.2f} (participation); "
          f"prime stats {nyP:.2f} / {prP:.2f}; product (Nyholt) {nyC * nyP:.1f} of 21 nominal")
    # tail test (gaps script, section C): |dpi| top 10% windows vs all, mean_tot_res and the frac stats
    q = np.quantile(np.abs(Pd["dpi_li"]), 0.90)
    mask = np.abs(Pd["dpi_li"]) >= q
    out["tail_anom10"] = {}
    for ck in ("mean_tot_res", "mean_st", "frac_totres_gt_p95", "frac_tot_gt_p95"):
        v = Cd[ck]
        obs = float(v[mask].mean() - v.mean())
        # shift null: roll the mask
        idx = np.flatnonzero(mask)
        offs = RNG.integers(5, n - 5, size=4000)
        nulls = np.array([v[(idx + int(s)) % n].mean() for s in offs]) - v.mean()
        p = float((np.abs(nulls) >= abs(obs)).mean())
        out["tail_anom10"][ck] = dict(diff=obs, in_sd=float(obs / v.std()), shift_p=p, n_mask=int(mask.sum()))
        print(f"  tail |dpi| top-10% ({mask.sum()} windows) minus all, {ck:20s}: {obs:+.4f} ({obs / v.std():+.2f} sd), shift p = {p:.3f}")
    return out, (xs, C, Cd, P, Pd)


# --------------------------------------------------------------------------
# 1. reproduce the probe on [W, 1e7)
# --------------------------------------------------------------------------
probe = json.load(open(os.path.join(HERE, "prime_locality_results.json")))
tr_probe, a_p, b_p = tot_res_fit(10 ** 4, 10 ** 7)
log(f"probe-style tot_res fit on [1e4,1e7): tot ~ {a_p:.2f} + {b_p:.3f} ln n  (probe: {probe['tot_fit']['a']:.2f} + {probe['tot_fit']['b']:.3f})")
R["tot_fit_1e4_1e7"] = dict(a=float(a_p), b=float(b_p))
R["reproduce"] = {}
keep = {}
for W in (10 ** 4, 10 ** 5):
    out, arrs = analyse_range(W, 10 ** 7, W, tr_probe, f"REPRODUCE probe", probe_ref=probe[f"W{W}"]["detrended"])
    R["reproduce"][f"W{W}"] = out
    keep[("rep", W)] = arrs
    mism = [k for k, v in out["pairs"].items() if not v.get("match_probe", True)]
    print(f"  probe-match: {len(out['pairs']) - len(mism)}/{len(out['pairs'])} detrended Pearson values agree to 5e-4; mismatches: {mism}")

# --------------------------------------------------------------------------
# 2. out-of-sample replication on [1e7, 1e8)
# --------------------------------------------------------------------------
tr_rep, a_r, b_r = tot_res_fit(10 ** 7, 10 ** 8)
log(f"replication tot_res fit on [1e7,1e8): tot ~ {a_r:.2f} + {b_r:.3f} ln n")
R["tot_fit_1e7_1e8"] = dict(a=float(a_r), b=float(b_r))
R["replicate"] = {}
for W in (10 ** 4, 10 ** 5, 10 ** 6):
    out, arrs = analyse_range(10 ** 7, 10 ** 8, W, tr_rep, "REPLICATE out-of-sample")
    R["replicate"][f"W{W}"] = out
    keep[("new", W)] = arrs

# --------------------------------------------------------------------------
# 3. the two 'chance hits': sign and size in-sample vs out-of-sample
# --------------------------------------------------------------------------
log("=== the two CI-excluding-0 hits, in-sample vs out-of-sample ===")
R["hits"] = {}
for name, W, key in (("W1e4 frac_tot_gt_p95~dpi_li", 10 ** 4, "frac_tot_gt_p95~dpi_li"),
                     ("W1e4 frac_totres_gt_p95~dpi_li", 10 ** 4, "frac_totres_gt_p95~dpi_li"),
                     ("W1e5 frac_totres_gt_p95~dpi_li", 10 ** 5, "frac_totres_gt_p95~dpi_li"),
                     ("W1e5 mean_tot_res~dpi_li", 10 ** 5, "mean_tot_res~dpi_li"),
                     ("W1e4 mean_tot_res~dpi_li", 10 ** 4, "mean_tot_res~dpi_li"),
                     ("W1e4 mean_st~dpi_li", 10 ** 4, "mean_st~dpi_li")):
    a = R["reproduce"][f"W{W}"]["pairs"][key]
    b = R["replicate"][f"W{W}"]["pairs"][key]
    R["hits"][name] = dict(in_sample=a, out_of_sample=b)
    print(f"  {name:34s} in-sample r={a['pearson']:+.3f} [{a['fisher_ci'][0]:+.3f},{a['fisher_ci'][1]:+.3f}] shift p={a['shift_p']:.3f}"
          f"   ->   out-of-sample r={b['pearson']:+.3f} [{b['fisher_ci'][0]:+.3f},{b['fisher_ci'][1]:+.3f}] shift p={b['shift_p']:.3f}"
          f"  (n={R['replicate'][f'W{W}']['n_windows']})")

# pooled: how big an |r| is excluded out-of-sample for the headline pair
n9000 = R["replicate"]["W10000"]["n_windows"]
hb = R["replicate"]["W10000"]["pairs"]["mean_tot_res~dpi_li"]
print(f"  headline out-of-sample (W=1e4, n={n9000}): mean_tot_res~dpi_li r={hb['pearson']:+.4f}, Fisher CI [{hb['fisher_ci'][0]:+.4f},{hb['fisher_ci'][1]:+.4f}]"
      f" => |r| >= {max(abs(hb['fisher_ci'][0]), abs(hb['fisher_ci'][1])):.3f} excluded at 95%")

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
log("figure")
BLUE, ORANGE, AQUA, INK2, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6})
fig, axs = plt.subplots(2, 3, figsize=(13.5, 8), facecolor="#fcfcfb")
for j, (W, lab) in enumerate(((10 ** 4, "W=1e4"), (10 ** 5, "W=1e5"))):
    xs, C, Cd, P, Pd = keep[("rep", W)]
    xs2, C2, Cd2, P2, Pd2 = keep[("new", W)]
    for i, ck in enumerate(("mean_tot_res", "frac_totres_gt_p95")):
        ax = axs[i, j]
        ra = R["reproduce"][f"W{W}"]["pairs"][f"{ck}~dpi_li"]
        rb = R["replicate"][f"W{W}"]["pairs"][f"{ck}~dpi_li"]
        ax.scatter(Pd2["dpi_li"], Cd2[ck], s=4, color=ORANGE, alpha=0.35, linewidths=0, label=f"[1e7,1e8) n={len(xs2)} r={rb['pearson']:+.3f}")
        ax.scatter(Pd["dpi_li"], Cd[ck], s=7, color=BLUE, alpha=0.6, linewidths=0, label=f"[{W:.0e},1e7) n={len(xs)} r={ra['pearson']:+.3f}")
        ax.set_xlabel("prime-count deviation in window (li), detrended")
        ax.set_ylabel(ck + " (detrended)")
        ax.set_title(f"{lab}: {ck} vs prime deviation", fontsize=9)
        ax.legend(frameon=False, fontsize=7.5, loc="upper left")
# panel: all 21 pairs, in-sample vs out-of-sample r at W=1e4 and W=1e5
ax = axs[0, 2]
for W, col, mk in ((10 ** 4, BLUE, "o"), (10 ** 5, ORANGE, "s")):
    a = R["reproduce"][f"W{W}"]["pairs"]
    b = R["replicate"][f"W{W}"]["pairs"]
    ks = list(a.keys())
    ax.scatter([a[k]["pearson"] for k in ks], [b[k]["pearson"] for k in ks], color=col, marker=mk, s=22, alpha=0.8,
               label=f"W={W:.0e}: in-sample (x) vs [1e7,1e8) (y)")
    ba = 1.96 / np.sqrt(R["reproduce"][f"W{W}"]["n_windows"])
    bb = 1.96 / np.sqrt(R["replicate"][f"W{W}"]["n_windows"])
    ax.axvline(-ba, color=col, lw=0.6, ls="--")
    ax.axvline(ba, color=col, lw=0.6, ls="--")
    ax.axhline(-bb, color=col, lw=0.6, ls=":")
    ax.axhline(bb, color=col, lw=0.6, ls=":")
ax.axhline(0, color=INK2, lw=0.8)
ax.axvline(0, color=INK2, lw=0.8)
ax.set_xlabel("Pearson r, probe range (x <= 1e7)")
ax.set_ylabel("Pearson r, replication range [1e7, 1e8)")
ax.set_title("All 21 stat pairs: do in-sample r's replicate?\n(dashed/dotted: 95% iid bands)", fontsize=9)
ax.legend(frameon=False, fontsize=7.5, loc="upper left")
# panel: Montgomery-Soundararajan check
ax = axs[1, 2]
rows = []
for key, d in list(R["reproduce"].items()) + list(R["replicate"].items()):
    pass
labels, obs_pi, pred_pi, pois = [], [], [], []
for tag, dd in (("probe", R["reproduce"]), ("repl", R["replicate"])):
    for key, d in dd.items():
        labels.append(f"{tag} {key}")
        obs_pi.append(d["prime_sd_detrended"]["dpi_li"])
        pred_pi.append(d["ms_pred"]["sd_dpi"])
        pois.append(d["ms_pred"]["poisson_sd_pi"])
xpos = np.arange(len(labels))
ax.bar(xpos - 0.25, obs_pi, 0.25, color=BLUE, label="observed sd(dpi_li), detrended")
ax.bar(xpos, pred_pi, 0.25, color=AQUA, label="Montgomery-Soundararajan")
ax.bar(xpos + 0.25, pois, 0.25, color=ORANGE, alpha=0.6, label="Poisson sqrt(mean count)")
ax.set_xticks(xpos)
ax.set_xticklabels(labels, rotation=20, fontsize=7.5)
ax.set_ylabel("sd of prime-count deviation per window")
ax.set_title("Prime side sanity: sub-Poisson variance as predicted", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
fig.suptitle("Verification of prime_locality: in-sample reproduction + out-of-sample replication on [1e7, 1e8)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
png = os.path.join(HERE, "verify_prime_locality.png")
fig.savefig(png, dpi=150, facecolor=fig.get_facecolor())
log(f"saved {png}")

with open(os.path.join(HERE, "verify_prime_locality_results.json"), "w") as f:
    json.dump(R, f, indent=1)
log("saved verify_prime_locality_results.json")
