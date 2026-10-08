"""
verify_prime_locality_controls.py — independent check of the prime_locality.py control claims.

Claim under test (prime_locality probe): "positive and null controls behave as they should:
2-adic composition predicts window Collatz statistics strongly, primality does not; n mod 3
predicts nothing", with the numerical side-claim eta^2(tot_res | n mod 2^k) = 0.0101 k on [1e6,1e7].

This script recomputes everything with its OWN code (no imports from prime_locality.py):
  0. Collatz arrays st(n), tot(n) (f-steps) for n <= 1e7, cross-checked against collatz.core on
     300 random n and the known records (27, 97, 871, 6171, 8400511).
  1. eta^2(tot_res | n mod 2^k), k = 1..16, on THREE ranges ([1e5,1e6), [1e6,1e7), [1e4,1e7)):
     is the per-bit slope 0.0101 a universal constant or specific to the decade?  Also the
     per-bit between-class variance in absolute units (steps^2), which the random-walk heuristic
     predicts to be Delta^2/4 with Delta = 1 + b ln 3, b = slope of tot vs ln n.
  2. Mechanism: regress the 2^k class means of tot_res on the k Terras parity bits (additive
     model).  R^2 ~ 1 and equal coefficients would mean the linearity is just Terras
     equidistribution + one constant cost per parity bit.
  3. Null bands for the 'eta^2 = 0.00000' entries: 200 random relabellings with the same group
     sizes for is_prime | odd 3-coprime, n mod 3, n mod 9; convert eta^2 to the implied bound on
     the between-class mean difference.
  4. Random-subset control (999 samples of 1e4 odd n in [1e6,1e7]) with a DIFFERENT seed and
     sampling WITHOUT replacement; Fisher-z CIs.  Then the power question: what prime-minus-
     composite mean-st difference delta could this design detect, versus the direct comparison?
  5. Sample-level r should equal individual-level r in expectation (iid sampling); check.

Outputs: verify_prime_locality_controls.png, verify_prime_locality_controls.json (same dir).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_controls.py
"""
import json
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/c/repos/collatz")
from collatz import core  # reference implementation for the cross-check

HERE = os.path.dirname(os.path.abspath(__file__))
N = 10_000_000
RNG = np.random.default_rng(777)   # different seed from the probe (20261003)
T0 = time.time()
OUT = {}


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# 0. Collatz arrays — own implementation (per-n loop over 'alive' set, int64)
# --------------------------------------------------------------------------
def collatz_st_tot(N):
    n = np.arange(N + 1, dtype=np.int64)
    val = n.copy()
    st = np.zeros(N + 1, dtype=np.int32)
    first_below = n.copy()
    alive = np.arange(2, N + 1, dtype=np.int64)
    while alive.size:
        v = val[alive]
        odd = (v & 1) == 1
        v = np.where(odd, 3 * v + 1, v // 2)
        val[alive] = v
        st[alive] += 1
        dropped = v < alive
        first_below[alive[dropped]] = v[dropped]
        alive = alive[~dropped]
    # total stopping time by repeated composition through first_below (all < n, so it terminates at 1)
    tot = st.astype(np.int64)
    tot[:2] = 0
    link = first_below.copy()
    link[:2] = 1
    while not np.all(link[2:] == 1):
        tot += tot[link]
        link = link[link]
    return st, tot


log("Collatz arrays (own code)")
st, tot = collatz_st_tot(N)
# cross-check vs collatz.core
chk = RNG.integers(2, N + 1, size=300)
bad = [(int(n), int(st[n]), core.stopping_time(int(n)), int(tot[n]), core.total_stopping_time(int(n)))
       for n in chk if st[n] != core.stopping_time(int(n)) or tot[n] != core.total_stopping_time(int(n))]
assert not bad, bad[:5]
assert st[27] == 96 and tot[27] == 111 and tot[97] == 118 and tot[871] == 178 and tot[6171] == 261
assert tot.max() == 685 and tot.argmax() == 8400511
log(f"cross-check vs collatz.core on 300 random n: OK; max tot {tot.max()} at {tot.argmax()}")
OUT["crosscheck"] = dict(n_random=300, mismatches=0, max_tot=int(tot.max()), argmax=int(tot.argmax()))


def sieve(N):
    s = np.ones(N + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return s


isp = sieve(N)
assert isp.sum() == 664579
lnn = np.zeros(N + 1)
lnn[1:] = np.log(np.arange(1, N + 1, dtype=np.float64))


def eta2(y, g):
    cnt = np.bincount(g)
    s = np.bincount(g, weights=y)
    m = cnt > 0
    gm = s[m] / cnt[m]
    between = float((cnt[m] * (gm - y.mean()) ** 2).sum())
    total = float(((y - y.mean()) ** 2).sum())
    return between / total, between / len(y)   # (eta^2, between-class variance in units of y^2)


# --------------------------------------------------------------------------
# 1. eta^2(tot_res | n mod 2^k) on three ranges
# --------------------------------------------------------------------------
log("1. eta^2 vs k on three ranges")
OUT["eta2_vs_k"] = {}
ranges = {"[1e5,1e6)": (10 ** 5, 10 ** 6), "[1e6,1e7)": (10 ** 6, 10 ** 7), "[1e4,1e7)": (10 ** 4, 10 ** 7)}
for label, (lo, hi) in ranges.items():
    idx = np.arange(lo, hi, dtype=np.int64)
    # detrend with a linear fit in ln n ON THIS RANGE (the probe fitted on [1e4,1e7); we also report that)
    b, a = np.polyfit(lnn[idx], tot[idx].astype(float), 1)
    y = tot[idx] - (a + b * lnn[idx])
    var_y = float(y.var())
    rows = []
    for k in range(1, 17):
        e, bv = eta2(y, (idx & ((1 << k) - 1)).astype(np.int64))
        rows.append(dict(k=k, eta2=e, between_var=bv))
    ks = np.array([r["k"] for r in rows])
    es = np.array([r["eta2"] for r in rows])
    bvs = np.array([r["between_var"] for r in rows])
    slope_e = float(np.polyfit(ks[:12], es[:12], 1)[0])
    slope_bv = float(np.polyfit(ks[:12], bvs[:12], 1)[0])
    incr = np.diff(np.concatenate([[0], bvs]))
    delta_pred = 1 + b * np.log(3)
    OUT["eta2_vs_k"][label] = dict(b_lnn=float(b), a=float(a), var_tot_res=var_y, rows=rows,
                                   slope_eta2_k1to12=slope_e, slope_between_var_k1to12=slope_bv,
                                   per_bit_increments_between_var=[float(v) for v in incr],
                                   heuristic_delta=float(delta_pred), heuristic_per_bit_var=float(delta_pred ** 2 / 4),
                                   heuristic_slope_eta2=float(delta_pred ** 2 / 4 / var_y),
                                   max_rel_dev_from_linear_k1to12=float(np.max(np.abs(es[:12] - slope_e * ks[:12]) / (slope_e * ks[:12]))))
    print(f"  {label}: tot ~ {a:.2f} + {b:.3f} ln n;  var(tot_res) = {var_y:.1f} (sd {np.sqrt(var_y):.2f})")
    print(f"     eta2 slope (k=1..12) = {slope_e:.5f} per bit;  between-class var slope = {slope_bv:.2f} steps^2 per bit")
    print(f"     heuristic: Delta = 1 + b ln3 = {delta_pred:.3f} -> Delta^2/4 = {delta_pred**2/4:.2f} steps^2/bit -> eta2 slope {delta_pred**2/4/var_y:.5f}")
    print(f"     per-bit increments of between var: " + " ".join(f"{v:.1f}" for v in incr))
    print(f"     eta2 at k = 1, 4, 8, 12, 16: " + ", ".join(f"{es[k-1]:.5f}" for k in (1, 4, 8, 12, 16))
          + f";  max rel. deviation from k*slope over k<=12: {OUT['eta2_vs_k'][label]['max_rel_dev_from_linear_k1to12']*100:.2f}%")

# --------------------------------------------------------------------------
# 2. additive parity-bit model for the class means, [1e6,1e7), k = 10 and 12
# --------------------------------------------------------------------------
log("2. additive parity-bit model")
lo, hi = 10 ** 6, 10 ** 7
idx = np.arange(lo, hi, dtype=np.int64)
b, a = np.polyfit(lnn[idx], tot[idx].astype(float), 1)
y = tot[idx] - (a + b * lnn[idx])
OUT["additive_model"] = {}


def parity_bits(k):
    """Terras parity vector (first k T-steps) for each residue class r mod 2^k; bit j depends on r mod 2^(j+1)."""
    r = np.arange(1 << k, dtype=np.int64)
    bits = np.zeros((1 << k, k), dtype=np.int8)
    x = r.copy()
    for j in range(k):
        odd = (x & 1) == 1
        bits[:, j] = odd
        x = np.where(odd, (3 * x + 1) // 2, x // 2)
    return bits


for k in (10, 12):
    g = (idx & ((1 << k) - 1)).astype(np.int64)
    cnt = np.bincount(g, minlength=1 << k)
    cm = np.bincount(g, weights=y, minlength=1 << k) / cnt
    B = parity_bits(k).astype(float)
    # check Terras equidistribution: each bit has exactly half the classes odd
    assert np.all(B.sum(0) == (1 << k) / 2)
    X = np.column_stack([np.ones(1 << k), B])
    coef, *_ = np.linalg.lstsq(X, cm, rcond=None)
    fit = X @ coef
    r2 = 1 - ((cm - fit) ** 2).sum() / ((cm - cm.mean()) ** 2).sum()
    # between-class variance decomposition: additive part sum_j coef_j^2/4 (bits are orthogonal, balanced)
    add_var = float((coef[1:] ** 2).sum() / 4)
    bv = float(((cm - cm.mean()) ** 2).mean())   # classes equal-sized to within 1
    OUT["additive_model"][f"k={k}"] = dict(R2=float(r2), coefs=[float(c) for c in coef[1:]], intercept=float(coef[0]),
                                           coef_mean=float(coef[1:].mean()), coef_sd=float(coef[1:].std()),
                                           additive_between_var=add_var, total_between_var=bv,
                                           heuristic_delta=float(1 + b * np.log(3)))
    print(f"  k={k}: additive model on {1<<k} class means: R^2 = {r2:.4f};  coefficients per parity bit: "
          + " ".join(f"{c:.2f}" for c in coef[1:]))
    print(f"        coef mean {coef[1:].mean():.3f} (sd {coef[1:].std():.3f}); heuristic Delta = 1 + b ln 3 = {1 + b*np.log(3):.3f}")
    print(f"        between-class var: additive part {add_var:.2f}, total {bv:.2f} steps^2  (ratio {add_var/bv:.4f})")

# --------------------------------------------------------------------------
# 3. null bands for the 'zero' eta^2 entries
# --------------------------------------------------------------------------
log("3. null bands for eta^2 = 0 entries (200 relabellings)")
odd3 = idx[(idx & 1 == 1) & (idx % 3 != 0)]
y_o = tot[odd3] - (a + b * lnn[odd3])
s_o = st[odd3].astype(float)
y_all = y
s_all = st[idx].astype(float)
OUT["null_eta2"] = {}
tests = [
    ("is_prime | odd 3-coprime", isp[odd3].astype(np.int64), s_o, y_o),
    ("n mod 3 (all n)", (idx % 3).astype(np.int64), s_all, y_all),
    ("n mod 9 (all n)", (idx % 9).astype(np.int64), s_all, y_all),
]
NPERM = 200
for name, g, ys, yt in tests:
    obs_s, _ = eta2(ys, g)
    obs_t, _ = eta2(yt, g)
    nulls_s = np.empty(NPERM)
    nulls_t = np.empty(NPERM)
    for i in range(NPERM):
        gp = RNG.permutation(g)
        nulls_s[i] = eta2(ys, gp)[0]
        nulls_t[i] = eta2(yt, gp)[0]
    ngroups = int(g.max() + 1)
    L = len(g)
    # implied mean-difference bound for the 2-group case: eta2 = p(1-p) d^2 / var
    extra = {}
    if ngroups == 2:
        p = float(g.mean())
        d_obs_s = np.sqrt(obs_s * ys.var() / (p * (1 - p)))
        d95_s = np.sqrt(np.percentile(nulls_s, 95) * ys.var() / (p * (1 - p)))
        d_obs_t = np.sqrt(obs_t * yt.var() / (p * (1 - p)))
        d95_t = np.sqrt(np.percentile(nulls_t, 95) * yt.var() / (p * (1 - p)))
        extra = dict(implied_abs_mean_diff_st=float(d_obs_s), null95_abs_mean_diff_st=float(d95_s),
                     implied_abs_mean_diff_tot_res=float(d_obs_t), null95_abs_mean_diff_tot_res=float(d95_t))
    OUT["null_eta2"][name] = dict(n=L, groups=ngroups, eta2_st=obs_s, eta2_tot_res=obs_t,
                                  null_st_mean=float(nulls_s.mean()), null_st_95=float(np.percentile(nulls_s, 95)),
                                  null_tot_mean=float(nulls_t.mean()), null_tot_95=float(np.percentile(nulls_t, 95)),
                                  iid_expectation=(ngroups - 1) / (L - 1),
                                  p_st=float((nulls_s >= obs_s).mean()), p_tot=float((nulls_t >= obs_t).mean()), **extra)
    print(f"  {name:26s} n={L}: eta2(st) = {obs_s:.2e} [null mean {nulls_s.mean():.2e}, 95% {np.percentile(nulls_s, 95):.2e}, p = {(nulls_s >= obs_s).mean():.2f}]"
          f"   eta2(tot_res) = {obs_t:.2e} [null mean {nulls_t.mean():.2e}, 95% {np.percentile(nulls_t, 95):.2e}, p = {(nulls_t >= obs_t).mean():.2f}]"
          f"   iid (k-1)/(n-1) = {(ngroups-1)/(L-1):.2e}")
    if extra:
        print(f"      implied |mean diff|: st {extra['implied_abs_mean_diff_st']:.4f} (null-95 {extra['null95_abs_mean_diff_st']:.4f});"
              f" tot_res {extra['implied_abs_mean_diff_tot_res']:.4f} (null-95 {extra['null95_abs_mean_diff_tot_res']:.4f})")

# --------------------------------------------------------------------------
# 4. random-subset control, new seed, without replacement; power vs direct comparison
# --------------------------------------------------------------------------
log("4. random-subset control (seed 777, without replacement)")
odd = np.arange(lo + 1, hi, 2, dtype=np.int64)
M, W = 999, 10 ** 4
# sample without replacement per row via random keys (argpartition) — memory-light alternative: permutation per row
samp = np.empty((M, W), dtype=np.int64)
for i in range(M):
    samp[i] = odd[RNG.choice(len(odd), size=W, replace=False)]
v2 = np.zeros(N + 1, dtype=np.int8)
m3 = 3 * np.arange(N + 1, dtype=np.int64) + 1
for _ in range(40):
    e = (m3 & 1) == 0
    if not e.any():
        break
    v2[e] += 1
    m3 = np.where(e, m3 >> 1, m3)
preds = {
    "frac 3 mod 4": ((samp & 3) == 3).mean(1),
    "frac 7 mod 8": ((samp & 7) == 7).mean(1),
    "mean v2(3n+1)": v2[samp].mean(1),
    "frac 2 mod 3": (samp % 3 == 2).mean(1),
    "n_primes": isp[samp].sum(1).astype(float),
}
mean_st = st[samp].mean(1)
tres_all = tot - (a + b * lnn)
mean_tres = tres_all[samp].mean(1)


def fisher(x, y):
    r = float(np.corrcoef(x, y)[0, 1])
    h = 1.96 / np.sqrt(len(x) - 3)
    z = np.arctanh(r)
    return r, [float(np.tanh(z - h)), float(np.tanh(z + h))]


OUT["random_subsets"] = {"M": M, "W": W, "sd_mean_st": float(mean_st.std()), "sd_n_primes": float(preds["n_primes"].std())}
for tname, tv in (("mean_st", mean_st), ("mean_tot_res", mean_tres)):
    for pname, pv in preds.items():
        r, ci = fisher(pv, tv)
        OUT["random_subsets"][f"{tname}~{pname}"] = dict(r=r, ci=ci)
        print(f"  {tname:12s} ~ {pname:14s} r = {r:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}]")
# individual-level correlations on the same population (should equal the sample-level r in expectation)
ind = {}
for pname, pv_fn in (("frac 3 mod 4", lambda n: ((n & 3) == 3).astype(float)), ("frac 7 mod 8", lambda n: ((n & 7) == 7).astype(float)),
                     ("mean v2(3n+1)", lambda n: v2[n].astype(float)), ("frac 2 mod 3", lambda n: (n % 3 == 2).astype(float)),
                     ("n_primes", lambda n: isp[n].astype(float))):
    ind[pname] = float(np.corrcoef(pv_fn(odd), st[odd].astype(float))[0, 1])
OUT["random_subsets"]["individual_level_r_with_st"] = ind
print("  individual-level r(predictor, st) over all odd n in [1e6,1e7): " + ", ".join(f"{k}: {v:+.4f}" for k, v in ind.items()))
# power: the sample-level r implied by a prime-minus-nonprime mean-st difference delta is  r = delta * sd(n_primes) / (W * sd(mean_st))
k_r = float(preds["n_primes"].std() / (W * mean_st.std()))
ci_np = OUT["random_subsets"]["mean_st~n_primes"]["ci"]
delta_band = [ci_np[0] / k_r, ci_np[1] / k_r]
# direct comparison: primes vs odd 3-coprime composites, stratified by 1e5 sub-windows
pr = odd3[isp[odd3]]
comp = odd3[~isp[odd3]]
edges = np.arange(lo, hi + 1, 10 ** 5)
def strat_diff(yv):
    ia = np.searchsorted(edges, pr, side="right") - 1
    ib = np.searchsorted(edges, comp, side="right") - 1
    ma = np.bincount(ia, weights=yv[pr], minlength=len(edges) - 1) / np.bincount(ia, minlength=len(edges) - 1)
    mb = np.bincount(ib, weights=yv[comp], minlength=len(edges) - 1) / np.bincount(ib, minlength=len(edges) - 1)
    d = ma - mb
    return float(d.mean()), float(1.96 * d.std(ddof=1) / np.sqrt(len(d)))
d_st, h_st = strat_diff(st.astype(float))
d_tr, h_tr = strat_diff(tres_all)
OUT["power"] = dict(r_per_unit_delta=k_r, delta_band_from_subset_ci_st=delta_band,
                    direct_primes_minus_composites_st=dict(diff=d_st, ci_halfwidth=h_st),
                    direct_primes_minus_composites_tot_res=dict(diff=d_tr, ci_halfwidth=h_tr),
                    ratio_of_ci_widths_st=float((delta_band[1] - delta_band[0]) / (2 * h_st)))
print(f"  power: r = {k_r:.4f} * delta  ->  subset-design CI on r [{ci_np[0]:+.3f},{ci_np[1]:+.3f}] bounds delta(st) to [{delta_band[0]:+.2f},{delta_band[1]:+.2f}] steps")
print(f"         direct comparison (primes minus odd 3-coprime composites, stratified by 1e5): st {d_st:+.4f} +- {h_st:.4f}; tot_res {d_tr:+.4f} +- {h_tr:.4f}")
print(f"         the subset design's delta-resolution is {OUT['power']['ratio_of_ci_widths_st']:.0f}x wider than the direct test")

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
log("figure")
BLUE, ORANGE, AQUA, INK2, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#52514e", "#e6e5e1"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6})
fig, axs = plt.subplots(1, 3, figsize=(14, 4.4), facecolor="#fcfcfb")
ax = axs[0]
for (label, d), col in zip(OUT["eta2_vs_k"].items(), (ORANGE, BLUE, AQUA)):
    ks = [r["k"] for r in d["rows"]]
    es = [r["eta2"] for r in d["rows"]]
    ax.plot(ks, es, "o-", color=col, ms=4, lw=1.3, label=f"{label}: slope {d['slope_eta2_k1to12']:.4f}/bit (heuristic {d['heuristic_slope_eta2']:.4f})")
ax.set_xlabel("k  (grouping n mod 2^k)")
ax.set_ylabel("eta^2 (tot_res | n mod 2^k)")
ax.set_title("A. eta^2 grows linearly in k, but the slope depends on the range\n(var(tot_res) grows with ln n; per-bit variance does not)", fontsize=9)
ax.legend(frameon=False, fontsize=7.5)
ax = axs[1]
for k, col in ((10, BLUE), (12, ORANGE)):
    c = OUT["additive_model"][f"k={k}"]["coefs"]
    ax.plot(range(len(c)), c, "o-", color=col, ms=4, lw=1.3, label=f"k={k}: R^2 = {OUT['additive_model'][f'k={k}']['R2']:.3f}")
ax.axhline(OUT["additive_model"]["k=12"]["heuristic_delta"], color=INK2, ls="--", lw=0.9, label="1 + b ln 3 (heuristic)")
ax.set_xlabel("Terras parity bit j (T-step j odd)")
ax.set_ylabel("additive effect on tot_res (f-steps)")
ax.set_title("B. Class means of tot_res are additive in the parity bits,\nwith one constant cost per bit", fontsize=9)
ax.legend(frameon=False, fontsize=8)
ax = axs[2]
names = list(OUT["null_eta2"].keys())
for i, nm in enumerate(names):
    d = OUT["null_eta2"][nm]
    ax.plot([i - 0.15, i - 0.15], [0, d["null_st_95"]], color=BLUE, lw=6, alpha=0.3)
    ax.plot(i - 0.15, d["eta2_st"], "o", color=BLUE, ms=6)
    ax.plot([i + 0.15, i + 0.15], [0, d["null_tot_95"]], color=ORANGE, lw=6, alpha=0.3)
    ax.plot(i + 0.15, d["eta2_tot_res"], "o", color=ORANGE, ms=6)
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, fontsize=8)
ax.set_ylabel("eta^2 (observed dot; bar = 95% of 200 relabellings)")
ax.set_title("C. The 'eta^2 = 0.00000' entries sit inside their relabelling null\n(blue st, orange tot_res)", fontsize=9)
fig.suptitle("Verification of prime_locality.py controls (independent code, n <= 1e7)", fontsize=10)
fig.tight_layout(rect=(0, 0, 1, 0.94))
png = os.path.join(HERE, "verify_prime_locality_controls.png")
fig.savefig(png, dpi=150, facecolor=fig.get_facecolor())
with open(os.path.join(HERE, "verify_prime_locality_controls.json"), "w") as f:
    json.dump(OUT, f, indent=1)
log(f"saved {png} and verify_prime_locality_controls.json")
