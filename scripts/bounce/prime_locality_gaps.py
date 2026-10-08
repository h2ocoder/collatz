"""
prime_locality_gaps.py — supplementary probe to prime_locality.py: Collatz behaviour at
'out-of-place' primes, at the finest local scale, in the most prime-anomalous windows,
plus two artifact / bound checks.  Companion to prime_locality.py (same Collatz arrays,
recomputed here in ~5 s).  Everything n <= N = 1e7.

A. Prime gaps (the literal 'out-of-place prime').  For every prime p in [1e5, 1e7):
   g(p) = p - prevprime(p), normalised gap u = g / ln p  (Cramer model: ~Exp(1), mean 1).
   Collatz stats of p: st(p), tot_res(p) (size-detrended total stopping time), log10(gmax/p).
   corr(u, .) with Fisher-z CIs; mean tot_res(p), mean st(p) by decile of u; 'isolated'
   primes (u > 3) vs typical (0.5 <= u <= 1.5), Welch CI.
   Composites INSIDE the gaps: for odd 3-coprime composite n in [1e5,1e7), u(n) = (length of
   the prime gap containing n)/ln n; corr with tot_res(n), st(n).
B. Finest-scale local prime density.  For n in [1e6, 1e7-5001], odd and coprime to 3:
   D_h(n) = #{primes in (n-h, n+h], excluding n itself} - 2h/ln n,  h = 50, 500, 5000.
   corr(D_h(n), tot_res(n)), corr(D_h(n), st(n)) with Fisher-z CIs (n ~ 2.7e6, half-width
   ~0.0012).  Positive control on the same n: corr(st, [n = 3 mod 4]), corr(st, v2(3n+1)).
   Null control: D_500 vs permuted tot_res.
C. Tail test on W = 1e4 windows (same construction as prime_locality.py, cubic detrend in
   ln(x+W/2)): the 50 most prime-poor and 50 most prime-rich windows (detrended dpi_li) vs
   the middle 899; difference of mean Collatz stat, 10^4-permutation p-value.  Split-half
   replication (windows 1-499 vs 500-999) of the one marginal correlation seen in
   prime_locality.py (frac(tot_res > p95) ~ dpi_li, r = -0.05).
D. Artifact check on the KS result for log10(gmax/n) (prime_locality.py: D = 0.006,
   p ~ 1e-15, mean difference null).  gmax/n = 3^a/2^b (1 + O(1/n)) is monotone in n inside
   each 'atom', and primes are size-distributed differently from composites in [1e6,1e7]
   (density 1/ln n), so KS can see size alone.  Tests: KS of ln n (primes vs odd composites);
   KS of log10_exc rounded to 1e-4 (kills the O(1/n) part, keeps the atoms); weighted KS with
   composites reweighted to the prime size density (w = 1/ln n).
E. 2-adic bound.  min(st(n), K) is a function of n mod 2^K for n >= 1e6, K <= 16 (Terras 1976;
   verified here directly: zero within-class variance over 65536 classes), so for ANY two sets
   of integers KS(min(st,K)) <= TV(residue distributions mod 2^K).  Report TV(primes, odd
   3-coprime composites) mod 2^K for K = 4, 8, 12, 16, against the pure-sampling expectation
   (random relabelling of the same integers), and the observed KS of min(st,16).

Outputs: prime_locality_gaps.png, prime_locality_gaps_results.json (same directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/prime_locality_gaps.py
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
R = {}


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


# --------------------------------------------------------------------------
# arrays (identical to prime_locality.py)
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
    assert peak.max() < 2 ** 62
    tot = st.copy()
    tot[:2] = 0
    gmax = peak.copy()
    ptr = dest.copy()
    ptr[:2] = 1
    while True:
        tot = tot + tot[ptr]
        gmax = np.maximum(gmax, gmax[ptr])
        ptr = ptr[ptr]
        if np.all(ptr[2:] == 1):
            break
    return st, tot, gmax


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    return isp, np.flatnonzero(isp)


log("Collatz arrays")
st, tot, gmax = collatz_arrays(N)
assert tot[27] == 111 and st[27] == 96 and gmax[27] == 9232
log("sieve")
isp, primes = sieve(N)
assert isp.sum() == 664579
nn = np.arange(N + 1, dtype=np.float64)
lnn = np.zeros(N + 1)
lnn[2:] = np.log(nn[2:])
b_tot, a_tot = np.polyfit(lnn[10 ** 4:N], tot[10 ** 4:N].astype(float), 1)
tot_res = tot - (a_tot + b_tot * lnn)
tot_res[:2] = 0
log10_exc = np.zeros(N + 1)
log10_exc[1:] = np.log10(gmax[1:] / nn[1:])
log(f"tot ~ {a_tot:.2f} + {b_tot:.3f} ln n")


def big_corr(x, y, spearman=True):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    r = float(stats.pearsonr(x, y)[0])
    h = 1.96 / np.sqrt(n - 3)
    ci = lambda v: [float(np.tanh(np.arctanh(v) - h)), float(np.tanh(np.arctanh(v) + h))]
    out = dict(pearson=r, pearson_ci=ci(r), n=int(n))
    if spearman:
        rho = float(stats.spearmanr(x, y)[0])
        out.update(spearman=rho, spearman_ci=ci(rho))
    return out


def fmt(c):
    s = f"r={c['pearson']:+.4f} [{c['pearson_ci'][0]:+.4f},{c['pearson_ci'][1]:+.4f}]"
    if "spearman" in c:
        s += f"  rho={c['spearman']:+.4f} [{c['spearman_ci'][0]:+.4f},{c['spearman_ci'][1]:+.4f}]"
    return s + f"  (n={c['n']})"


def welch(ya, yb):
    d = ya.mean() - yb.mean()
    se = np.sqrt(ya.var(ddof=1) / len(ya) + yb.var(ddof=1) / len(yb))
    return dict(diff=float(d), ci=[float(d - 1.96 * se), float(d + 1.96 * se)], nA=int(len(ya)), nB=int(len(yb)),
                cohen_d=float(d / np.sqrt((ya.var() + yb.var()) / 2)))


# --------------------------------------------------------------------------
# A. prime gaps
# --------------------------------------------------------------------------
log("=== A. prime gaps ===")
i0 = np.searchsorted(primes, 10 ** 5)
pr = primes[i0:]
gap = pr - primes[i0 - 1:-1]
u = gap / lnn[pr]
R["A_gaps"] = {"n_primes": int(len(pr)), "mean_u": float(u.mean()), "sd_u": float(u.std()),
               "frac_u_gt_3": float((u > 3).mean()), "max_gap": int(gap.max()), "max_u": float(u.max())}
print(f"  primes in [1e5,1e7): {len(pr)}; normalised gap u: mean {u.mean():.4f}, sd {u.std():.4f}, "
      f"P(u>3) = {(u > 3).mean():.4f} (Exp(1): e^-3 = {np.exp(-3):.4f}); max gap {gap.max()} (u = {u.max():.2f})")
for name, y in (("tot_res(p)", tot_res[pr]), ("st(p)", st[pr].astype(float)), ("log10_exc(p)", log10_exc[pr])):
    c = big_corr(u, y)
    R["A_gaps"][f"u~{name}"] = c
    print(f"  u ~ {name:13s} {fmt(c)}")
# deciles
edges = np.quantile(u, np.linspace(0, 1, 11))
dec = np.clip(np.searchsorted(edges, u, side="right") - 1, 0, 9)
dec_rows = []
for d in range(10):
    sel = dec == d
    y = tot_res[pr[sel]]
    ys = st[pr[sel]].astype(float)
    dec_rows.append(dict(decile=d, u_lo=float(edges[d]), u_hi=float(edges[d + 1]), n=int(sel.sum()),
                         mean_tot_res=float(y.mean()), se_tot_res=float(y.std(ddof=1) / np.sqrt(len(y))),
                         mean_st=float(ys.mean()), se_st=float(ys.std(ddof=1) / np.sqrt(len(ys)))))
R["A_gaps"]["deciles"] = dec_rows
print("  decile of u     range          n    mean tot_res (se)    mean st (se)")
for r_ in dec_rows:
    print(f"    {r_['decile']}  [{r_['u_lo']:.2f},{r_['u_hi']:.2f}]  {r_['n']:7d}   {r_['mean_tot_res']:+.3f} ({r_['se_tot_res']:.3f})"
          f"   {r_['mean_st']:.3f} ({r_['se_st']:.3f})")
iso = pr[u > 3]
typ = pr[(u >= 0.5) & (u <= 1.5)]
for name, y in (("tot_res", tot_res), ("st", st.astype(float))):
    w = welch(y[iso], y[typ])
    R["A_gaps"][f"isolated_vs_typical_{name}"] = w
    print(f"  isolated (u>3, n={len(iso)}) minus typical (0.5<=u<=1.5, n={len(typ)}) {name}: "
          f"{w['diff']:+.4f} [{w['ci'][0]:+.4f},{w['ci'][1]:+.4f}]  d={w['cohen_d']:+.4f}")
# composites inside gaps
lo5 = 10 ** 5
cand = np.arange(lo5 + 1, N, 2, dtype=np.int64)
cand = cand[(cand % 3 != 0) & ~isp[cand] & (cand < primes[-1])]   # need a next prime inside the sieve
j = np.searchsorted(primes, cand)            # first prime > n (n composite)
gap_n = primes[j] - primes[j - 1]
u_n = gap_n / lnn[cand]
R["A_gaps"]["composites_in_gaps"] = {"n": int(len(cand))}
for name, y in (("tot_res(n)", tot_res[cand]), ("st(n)", st[cand].astype(float))):
    c = big_corr(u_n, y)
    R["A_gaps"]["composites_in_gaps"][f"u~{name}"] = c
    print(f"  composites in gaps (odd, 3-coprime, n={len(cand)}): u ~ {name:11s} {fmt(c)}")
big = cand[u_n > 3]
small = cand[(u_n >= 0.5) & (u_n <= 1.5)]
w = welch(tot_res[big], tot_res[small])
R["A_gaps"]["composites_in_gaps"]["big_gap_vs_typical_tot_res"] = w
print(f"  composites in big gaps (u>3, n={len(big)}) minus typical: tot_res {w['diff']:+.4f} [{w['ci'][0]:+.4f},{w['ci'][1]:+.4f}]")

# --------------------------------------------------------------------------
# B. finest-scale local density
# --------------------------------------------------------------------------
log("=== B. local density D_h(n) ===")
cs = np.concatenate([[0], np.cumsum(isp.astype(np.int64))])   # cs[k] = #primes < k
lo, hi = 10 ** 6, 10 ** 7 - 5001
nb = np.arange(lo + 1, hi, 2, dtype=np.int64)
nb = nb[nb % 3 != 0]
R["B_local_density"] = {"n": int(len(nb)), "hs": {}}
y_tr = tot_res[nb]
y_st = st[nb].astype(float)
Dkeep = None
for h in (50, 500, 5000):
    cnt = cs[nb + h + 1] - cs[nb - h + 1] - isp[nb]     # primes in (n-h, n+h] excluding n
    D = cnt - 2 * h / lnn[nb]
    if h == 500:
        Dkeep = D
    c1 = big_corr(D, y_tr)
    c2 = big_corr(D, y_st)
    # Block-aware null.  D_h(n) is nearly constant over ~2h consecutive n, so the iid Fisher CI is far too
    # narrow (effective sample ~ N/2h windows, not 3e6 points).  Circularly shift tot_res relative to D by
    # random offsets >= 1e5 positions: preserves both autocorrelation structures, destroys any alignment.
    shifts = RNG.integers(10 ** 5, len(nb) - 10 ** 5, size=200)
    rs_blk = np.array([np.corrcoef(D, np.roll(y_tr, int(s)))[0, 1] for s in shifts])
    p_blk = float((np.abs(rs_blk) >= abs(c1["pearson"])).mean())
    blk = dict(band_2p5=float(np.percentile(rs_blk, 2.5)), band_97p5=float(np.percentile(rs_blk, 97.5)),
               sd=float(rs_blk.std()), p_shift=p_blk, n_shifts=200)
    R["B_local_density"]["hs"][str(h)] = {"sd_D": float(D.std()), "poisson_sd": float(np.sqrt((2 * h / lnn[nb]).mean())),
                                           "D~tot_res": c1, "D~st": c2, "block_shift_null_tot_res": blk}
    print(f"  h={h:5d}: sd(D)={D.std():.3f} (Poisson {np.sqrt((2*h/lnn[nb]).mean()):.3f});  D~tot_res {fmt(c1)}")
    print(f"           D~st      {fmt(c2)}")
    print(f"           block-shift null for D~tot_res: 95% band [{blk['band_2p5']:+.4f},{blk['band_97p5']:+.4f}] "
          f"(sd {blk['sd']:.4f}, {int(blk['sd']/ (1/np.sqrt(len(nb)))):d}x the iid sd);  p_shift = {p_blk:.3f}")
pos1 = big_corr((nb & 3) == 3, y_st)
m = 3 * nb + 1
v2 = np.zeros(len(nb), np.int64)
mm = m.copy()
while True:
    e = (mm & 1) == 0
    if not e.any():
        break
    v2[e] += 1
    mm = np.where(e, mm >> 1, mm)
pos2 = big_corr(v2, y_st)
pos3 = big_corr((nb & 3) == 3, y_tr)
nul = big_corr(Dkeep, RNG.permutation(y_tr))
R["B_local_density"]["positive_control_st~[n=3mod4]"] = pos1
R["B_local_density"]["positive_control_st~v2(3n+1)"] = pos2
R["B_local_density"]["positive_control_tot_res~[n=3mod4]"] = pos3
R["B_local_density"]["null_D500~permuted_tot_res"] = nul
print(f"  positive control  st ~ [n=3 mod 4]   {fmt(pos1)}")
print(f"  positive control  st ~ v2(3n+1)      {fmt(pos2)}")
print(f"  positive control  tot_res ~ [n=3mod4]{fmt(pos3)}")
print(f"  null control      D_500 ~ permuted tot_res {fmt(nul)}")
# Binned means for the figure.  Two artifact guards: (i) D_500 is heteroscedastic in n (Poisson sd grows as
# ln n shrinks), so its extreme quantile bins are dominated by small n and inherit any residual size trend of
# tot_res -> use the Poisson-standardised Z = D / sqrt(2h/ln n) and record mean ln n per bin; (ii) points in a
# bin are clustered in a few stretches of n, so iid SEs are far too small -> block bootstrap over 1e4-blocks.
Zkeep = Dkeep / np.sqrt(1000.0 / lnn[nb])
blk_id = nb // 10 ** 4


def block_boot_ci(mask, B=300):
    ids = blk_id[mask]
    yv = y_tr[mask]
    u_, inv = np.unique(ids, return_inverse=True)
    sums = np.bincount(inv, weights=yv)
    cnts = np.bincount(inv).astype(float)
    idx = RNG.integers(0, len(u_), size=(B, len(u_)))
    means = sums[idx].sum(1) / cnts[idx].sum(1)
    return [float(v) for v in np.percentile(means, [2.5, 97.5])], int(len(u_))


R["B_local_density"]["bins"] = {}
for label, pred in (("D500", Dkeep), ("Z500", Zkeep)):
    qb = np.quantile(pred, np.linspace(0, 1, 21))
    bidx = np.clip(np.searchsorted(qb, pred, side="right") - 1, 0, 19)
    rows = []
    for b_ in range(20):
        s_ = bidx == b_
        ci, nblk = block_boot_ci(s_)
        rows.append(dict(pred_mean=float(pred[s_].mean()), tot_res_mean=float(y_tr[s_].mean()),
                         se_iid=float(y_tr[s_].std(ddof=1) / np.sqrt(s_.sum())), block_ci=ci, n_blocks=nblk,
                         mean_lnn=float(lnn[nb[s_]].mean()), n=int(s_.sum())))
    R["B_local_density"]["bins"][label] = rows
    print(f"  20 quantile bins of {label}: mean ln n in bins 1, 10, 20 = {rows[0]['mean_lnn']:.3f}, {rows[9]['mean_lnn']:.3f}, "
          f"{rows[-1]['mean_lnn']:.3f} (overall {lnn[nb].mean():.3f}); tot_res in extreme bins "
          f"{rows[0]['tot_res_mean']:+.3f} {rows[0]['block_ci']} / {rows[-1]['tot_res_mean']:+.3f} {rows[-1]['block_ci']}; "
          f"iid se {rows[0]['se_iid']:.3f} vs block half-width {(rows[0]['block_ci'][1]-rows[0]['block_ci'][0])/2/1.96:.3f}")
bin_rows = R["B_local_density"]["bins"]["Z500"]

# Tail test at the +-500 scale with the shift null: mean tot_res (and st) over the 5% most prime-poor / prime-rich n
# versus the same mask applied to circularly shifted series (preserves the mask's clustering and the series'
# autocorrelation; destroys alignment).
R["B_local_density"]["tails_Z500"] = {}
qlo, qhi = np.quantile(Zkeep, [0.05, 0.95])
qabs = np.quantile(np.abs(Zkeep), 0.90)
for tname, mask in (("poor5pct", Zkeep <= qlo), ("rich5pct", Zkeep >= qhi), ("anom10pct", np.abs(Zkeep) >= qabs)):
    for yname, yv in (("tot_res", y_tr), ("st", y_st)):
        obs = float(yv[mask].mean() - yv.mean())
        shifts = RNG.integers(10 ** 5, len(nb) - 10 ** 5, size=300)
        nulls = np.array([np.roll(yv, int(s))[mask].mean() for s in shifts]) - yv.mean()
        p = float((np.abs(nulls) >= abs(obs)).mean())
        R["B_local_density"]["tails_Z500"][f"{tname}_{yname}"] = dict(diff_vs_all=obs, null_sd=float(nulls.std()),
                                                                      p_shift=p, n=int(mask.sum()))
        print(f"  tail Z_500 {tname:9s} {yname:7s}: mean minus overall = {obs:+.4f} (shift-null sd {nulls.std():.4f}, "
              f"z = {obs/nulls.std():+.2f}, p_shift = {p:.3f}, n = {mask.sum()})")

# --------------------------------------------------------------------------
# C. tail test on windows
# --------------------------------------------------------------------------
log("=== C. window tails / split-half ===")
W = 10 ** 4
K = N // W
xs = np.arange(1, K) * W
agg = lambda a: a[W:K * W].reshape(K - 1, W)
p95_res = np.percentile(tot_res[W:K * W], 95)
Cst = {
    "mean_tot_res": agg(tot_res).mean(1),
    "mean_st": agg(st.astype(float)).mean(1),
    "max_exc_ratio": agg(log10_exc).max(1),
    "frac_totres_gt_p95": (agg(tot_res) > p95_res).mean(1),
}
inv_ln = np.zeros(N + 1)
inv_ln[2:] = 1.0 / lnn[2:]
dpi_li = agg(isp.astype(float)).sum(1) - agg(inv_ln).sum(1)
uu = np.log(xs + W / 2)
detr = lambda v: v - np.polyval(np.polyfit(uu, v, 3), uu)
Pd = detr(dpi_li)
Cd = {k: detr(v) for k, v in Cst.items()}
order = np.argsort(Pd)
poor, rich = order[:50], order[-50:]
mid = order[50:-50]
R["C_tails"] = {"n_poor": 50, "n_rich": 50, "n_mid": int(len(mid)),
                "Pd_poor_max": float(Pd[poor].max()), "Pd_rich_min": float(Pd[rich].min()), "stats": {}}
print(f"  prime-poor windows: detrended dpi_li <= {Pd[poor].max():+.1f}; prime-rich: >= {Pd[rich].min():+.1f}; sd(Pd) = {Pd.std():.1f}")
NPERM = 10_000
for k, v in Cd.items():
    row = {}
    for gname, g in (("poor", poor), ("rich", rich)):
        obs = v[g].mean() - v[mid].mean()
        perms = np.array([v[RNG.permutation(len(v))[:50]].mean() for _ in range(NPERM)]) - v.mean()
        # perms are 'extreme group mean - overall mean'; use the same definition for obs for a fair p
        obs_c = v[g].mean() - v.mean()
        p = float((np.abs(perms) >= abs(obs_c)).mean())
        row[gname] = dict(diff_vs_mid=float(obs), diff_vs_all=float(obs_c), diff_in_sd=float(obs_c / v.std()), p_perm=p)
    # most anomalous 10% by |Pd|
    an = np.argsort(np.abs(Pd))[-100:]
    rest = np.argsort(np.abs(Pd))[:-100]
    obs_c = v[an].mean() - v.mean()
    perms = np.array([v[RNG.permutation(len(v))[:100]].mean() for _ in range(NPERM)]) - v.mean()
    row["anomalous10pct"] = dict(diff_vs_all=float(obs_c), diff_in_sd=float(obs_c / v.std()),
                                 p_perm=float((np.abs(perms) >= abs(obs_c)).mean()))
    R["C_tails"]["stats"][k] = row
    print(f"  {k:20s} poor-mid {row['poor']['diff_vs_mid']:+.4f} ({row['poor']['diff_in_sd']:+.2f} sd, p={row['poor']['p_perm']:.3f})"
          f"   rich-mid {row['rich']['diff_vs_mid']:+.4f} ({row['rich']['diff_in_sd']:+.2f} sd, p={row['rich']['p_perm']:.3f})"
          f"   |anom|10%-all {row['anomalous10pct']['diff_vs_all']:+.4f} ({row['anomalous10pct']['diff_in_sd']:+.2f} sd, p={row['anomalous10pct']['p_perm']:.3f})")
# split-half replication
R["C_tails"]["split_half"] = {}
half = len(xs) // 2
for k in ("frac_totres_gt_p95", "mean_st", "mean_tot_res"):
    r1 = float(stats.pearsonr(Cd[k][:half], Pd[:half])[0])
    r2 = float(stats.pearsonr(Cd[k][half:], Pd[half:])[0])
    rall = float(stats.pearsonr(Cd[k], Pd)[0])
    R["C_tails"]["split_half"][k] = dict(first_half=r1, second_half=r2, all=rall, null_band_half=float(1.96 / np.sqrt(half)))
    print(f"  split-half {k:20s}: windows 1-{half} r={r1:+.3f}; windows {half+1}-{len(xs)} r={r2:+.3f}; all r={rall:+.3f}; "
          f"null band per half +-{1.96/np.sqrt(half):.3f}")

# --------------------------------------------------------------------------
# D. KS artifact check on log10_exc
# --------------------------------------------------------------------------
log("=== D. log10_exc KS artifact check ===")
lo, hi = 10 ** 6, 10 ** 7
pp = primes[(primes >= lo) & (primes < hi)]
odd = np.arange(lo + 1, hi, 2, dtype=np.int64)
odd_c3 = odd[odd % 3 != 0]
comp = odd_c3[~isp[odd_c3]]
ks_null = 1.36 * np.sqrt((len(pp) + len(comp)) / (len(pp) * len(comp)))


def wks(xa, xb, wa=None, wb=None):
    """Two-sample KS distance with optional weights (sup of |weighted ECDF difference|)."""
    wa = np.ones(len(xa)) if wa is None else wa / wa.sum() * len(xa)
    wb = np.ones(len(xb)) if wb is None else wb / wb.sum() * len(xb)
    x = np.concatenate([xa, xb])
    w = np.concatenate([wa / wa.sum(), -wb / wb.sum()])
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    cum = np.cumsum(w)
    # evaluate only at the last occurrence of each distinct value (ties)
    last = np.concatenate([x[1:] != x[:-1], [True]])
    return float(np.abs(cum[last]).max())


D_size = wks(lnn[pp], lnn[comp])
D_raw = wks(log10_exc[pp], log10_exc[comp])
D_round = wks(np.round(log10_exc[pp], 4), np.round(log10_exc[comp], 4))
D_rew = wks(log10_exc[pp], log10_exc[comp], None, 1.0 / lnn[comp])
D_rew_size = wks(lnn[pp], lnn[comp], None, 1.0 / lnn[comp])
D_st = wks(st[pp].astype(float), st[comp].astype(float))
D_tot = wks(tot_res[pp], tot_res[comp])
# atom structure: fraction of odd 3-coprime n whose gmax is exactly 3n+1 (orbit max right after the first step)
atom1 = float((gmax[odd_c3] == 3 * odd_c3 + 1).mean())
R["D_ks_artifact"] = dict(KS_null_scale=float(ks_null), KS_lnn_primes_vs_comp=D_size, KS_log10exc_raw=D_raw,
                          KS_log10exc_rounded_1e4=D_round, KS_log10exc_comp_reweighted_1_over_lnn=D_rew,
                          KS_lnn_after_reweighting=D_rew_size, KS_st=D_st, KS_tot_res=D_tot, frac_gmax_eq_3n1=atom1,
                          n_primes=int(len(pp)), n_comp=int(len(comp)))
print(f"  KS null scale 0.05: {ks_null:.5f}")
print(f"  KS of ln n, primes vs odd 3-coprime composites: {D_size:.5f}  (size distributions differ)")
print(f"  KS of log10(gmax/n): raw {D_raw:.5f};  rounded to 1e-4: {D_round:.5f};  composites reweighted by 1/ln n: {D_rew:.5f}"
      f" (KS of ln n after reweighting: {D_rew_size:.5f})")
print(f"  KS of st: {D_st:.5f};  KS of tot_res: {D_tot:.5f}")
print(f"  fraction of odd 3-coprime n with gmax = 3n+1 exactly (the largest 'atom' of gmax/n): {atom1:.4f}")

# --------------------------------------------------------------------------
# E. 2-adic bound
# --------------------------------------------------------------------------
log("=== E. 2-adic (Terras) bound ===")
rng_all = np.arange(lo, hi, dtype=np.int64)
m16 = np.minimum(st[rng_all], 16)
cls = rng_all & 0xFFFF
o = np.argsort(cls, kind="stable")
cls_s, m_s = cls[o], m16[o]
viol = int(((m_s[1:] != m_s[:-1]) & (cls_s[1:] == cls_s[:-1])).sum())
print(f"  min(st,16) constant on residue classes mod 2^16 over [1e6,1e7): violations = {viol} (65536 classes)")
R["E_2adic_bound"] = {"terras_violations_K16": viol, "TV": {}}
for Kb in (4, 8, 12, 16):
    mod = 1 << Kb
    hp = np.bincount(pp & (mod - 1), minlength=mod) / len(pp)
    hc = np.bincount(comp & (mod - 1), minlength=mod) / len(comp)
    tv = 0.5 * np.abs(hp - hc).sum()
    tvs = []
    for _ in range(8):
        perm = RNG.permutation(odd_c3)
        a_, b_ = perm[:len(pp)], perm[len(pp):]
        ha = np.bincount(a_ & (mod - 1), minlength=mod) / len(a_)
        hb = np.bincount(b_ & (mod - 1), minlength=mod) / len(b_)
        tvs.append(0.5 * np.abs(ha - hb).sum())
    ks_minst = wks(np.minimum(st[pp], Kb).astype(float), np.minimum(st[comp], Kb).astype(float))
    R["E_2adic_bound"]["TV"][str(Kb)] = dict(TV_observed=float(tv), TV_random_relabel_mean=float(np.mean(tvs)),
                                              TV_random_relabel_sd=float(np.std(tvs)), KS_min_st_K=ks_minst)
    print(f"  K={Kb:2d}: TV(primes, composites) mod 2^K = {tv:.5f};  random relabelling of the same integers: "
          f"{np.mean(tvs):.5f} +- {np.std(tvs):.5f};  KS(min(st,K)) = {ks_minst:.5f}  (bound: KS <= TV)")

# --------------------------------------------------------------------------
# figure
# --------------------------------------------------------------------------
log("figure")
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2, GRID, SURF = "#0b0b0b", "#52514e", "#e6e5e1", "#fcfcfb"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6})
fig, axs = plt.subplots(2, 3, figsize=(15, 8.6), facecolor=SURF)

ax = axs[0, 0]
xc = [(r_["u_lo"] + r_["u_hi"]) / 2 for r_ in dec_rows]
xc[-1] = dec_rows[-1]["u_lo"] + 0.5
ym = np.array([r_["mean_tot_res"] for r_ in dec_rows])
ys = np.array([r_["se_tot_res"] for r_ in dec_rows])
ax.axhline(tot_res[pr].mean(), color=INK2, lw=0.8, ls="--")
ax.errorbar(xc, ym, yerr=1.96 * ys, fmt="o", color=BLUE, ms=5, lw=1.5, capsize=2)
c = R["A_gaps"]["u~tot_res(p)"]
ax.set_xlabel("normalised gap u = (p - prevprime) / ln p  (decile midpoints)")
ax.set_ylabel("mean size-detrended total stopping time of p (steps)")
ax.set_title(f"A. Primes after large gaps: {len(pr)} primes in [1e5,1e7)\n"
             f"r(u, tot_res) = {c['pearson']:+.4f} [{c['pearson_ci'][0]:+.4f},{c['pearson_ci'][1]:+.4f}]; bars 95% CI", fontsize=9)

ax = axs[0, 1]
bx = np.array([r_["pred_mean"] for r_ in bin_rows])
by = np.array([r_["tot_res_mean"] for r_ in bin_rows])
blo = by - np.array([r_["block_ci"][0] for r_ in bin_rows])
bhi = np.array([r_["block_ci"][1] for r_ in bin_rows]) - by
ax.axhline(y_tr.mean(), color=INK2, lw=0.8, ls="--")
ax.errorbar(bx, by, yerr=np.vstack([blo, bhi]), fmt="o", color=AQUA, ms=5, lw=1.5, capsize=2)
c = R["B_local_density"]["hs"]["500"]["D~tot_res"]
pb = R["B_local_density"]["hs"]["500"]["block_shift_null_tot_res"]["p_shift"]
ax.set_xlabel("standardised local prime excess Z_500(n) = D_500 / sqrt(1000/ln n)  (20 quantile bins)")
ax.set_ylabel("mean size-detrended total stopping time (steps)")
ax.set_title(f"B. Fine-scale prime density vs Collatz, {len(nb)/1e6:.1f}e6 odd 3-coprime n in [1e6,1e7]\n"
             f"r(D_500, tot_res) = {c['pearson']:+.4f}, block-shift p = {pb:.2f}; bars = block-bootstrap 95% CI", fontsize=9)

ax = axs[0, 2]
k = "mean_tot_res"
v = Cd[k]
groups = [("prime-poor 5%", poor, ORANGE), ("middle 90%", mid, INK2), ("prime-rich 5%", rich, BLUE)]
for i, (gl, g, col) in enumerate(groups):
    jit = RNG.uniform(-0.18, 0.18, len(g))
    ax.scatter(i + jit, v[g], s=6, color=col, alpha=0.45, linewidths=0)
    mu_, se_ = v[g].mean(), v[g].std(ddof=1) / np.sqrt(len(g))
    ax.errorbar([i], [mu_], yerr=[1.96 * se_], fmt="D", color=col, ms=6, lw=2, capsize=4, zorder=5,
                markeredgecolor=SURF)
ax.set_xticks(range(3))
ax.set_xticklabels([g[0] for g in groups])
ax.set_ylabel("window mean of detrended total stopping time (steps)")
rp = R["C_tails"]["stats"][k]
ax.set_title(f"C. Most prime-anomalous W=1e4 windows (detrended dpi_li)\n"
             f"poor-mid {rp['poor']['diff_vs_mid']:+.2f} steps (p={rp['poor']['p_perm']:.2f}); "
             f"rich-mid {rp['rich']['diff_vs_mid']:+.2f} (p={rp['rich']['p_perm']:.2f})", fontsize=9)

ax = axs[1, 0]
ym = np.array([r_["mean_st"] for r_ in dec_rows])
ys = np.array([r_["se_st"] for r_ in dec_rows])
ax.axhline(st[pr].mean(), color=INK2, lw=0.8, ls="--")
ax.errorbar(xc, ym, yerr=1.96 * ys, fmt="o", color=BLUE, ms=5, lw=1.5, capsize=2)
c = R["A_gaps"]["u~st(p)"]
ax.set_xlabel("normalised prime gap u   (decile midpoints)")
ax.set_ylabel("mean stopping time of p (steps to first value < p)")
ax.set_title(f"D. Stopping time of primes after large gaps\nr(u, st) = {c['pearson']:+.4f} "
             f"[{c['pearson_ci'][0]:+.4f},{c['pearson_ci'][1]:+.4f}]", fontsize=9)

ax = axs[1, 1]


def ecdf_diff_curve(xa, xb, wb=None, nbins=3000, xmax=3.5):
    """ECDF difference F_a - F_b evaluated at every pooled data point (where the KS sup lives), then reduced
    to the most extreme value per x-bin so that spikes inside ~1e-7-wide atoms survive plotting."""
    wa = np.full(len(xa), 1.0 / len(xa))
    wb = np.full(len(xb), 1.0 / len(xb)) if wb is None else -wb / wb.sum()
    if wb[0] > 0:
        wb = -wb
    x = np.concatenate([xa, xb])
    w = np.concatenate([wa, wb])
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    d = np.cumsum(w)
    edges_ = np.linspace(0, xmax, nbins + 1)
    bi = np.clip(np.searchsorted(edges_, x, side="right") - 1, 0, nbins - 1)
    hi_ = np.full(nbins, -np.inf)
    lo_ = np.full(nbins, np.inf)
    np.maximum.at(hi_, bi, d)
    np.minimum.at(lo_, bi, d)
    ext = np.where(np.abs(hi_) >= np.abs(lo_), hi_, lo_)
    ok = np.isfinite(ext)
    return 0.5 * (edges_[:-1] + edges_[1:])[ok], ext[ok]


cx, cy = ecdf_diff_curve(log10_exc[pp], log10_exc[comp])
cxw, cyw = ecdf_diff_curve(log10_exc[pp], log10_exc[comp], 1.0 / lnn[comp])
ax.plot(cx, cy, color=ORANGE, lw=1.2, label=f"raw: primes - composites, KS D={D_raw:.4f}")
ax.plot(cxw, cyw, color=BLUE, lw=1.2, label=f"composites reweighted to prime size density 1/ln n, D={D_rew:.4f}")
ax.axhline(ks_null, color=INK2, lw=0.8, ls="--")
ax.axhline(-ks_null, color=INK2, lw=0.8, ls="--", label="KS 5% null scale")
ax.set_xlabel("log10(orbit maximum / n)   (spikes = inside single 3^a/2^b atoms)")
ax.set_ylabel("ECDF difference at pooled data points")
ax.set_title("E. The one 'significant' KS in prime_locality.py is a size artifact\n"
             "(inside each atom gmax/n is monotone in n; primes sit at smaller n)", fontsize=9)
ax.legend(frameon=False, fontsize=7.5, loc="lower right")

ax = axs[1, 2]
Ks = [4, 8, 12, 16]
tv_o = [R["E_2adic_bound"]["TV"][str(k_)]["TV_observed"] for k_ in Ks]
tv_r = [R["E_2adic_bound"]["TV"][str(k_)]["TV_random_relabel_mean"] for k_ in Ks]
ks_m = [R["E_2adic_bound"]["TV"][str(k_)]["KS_min_st_K"] for k_ in Ks]
xk = np.arange(len(Ks))
wd = 0.26
ax.bar(xk - wd, tv_r, wd, color=INK2, alpha=0.5, label="TV mod 2^K, random relabelling (sampling floor)")
ax.bar(xk, tv_o, wd, color=BLUE, label="TV mod 2^K, primes vs odd 3-coprime composites (the bound)")
ax.bar(xk + wd, ks_m, wd, color=ORANGE, label="observed KS of min(st, K), primes vs composites")
ax.set_yscale("log")
ax.set_xticks(xk)
ax.set_xticklabels([f"K={k_}" for k_ in Ks])
ax.set_ylabel("distance (log scale)")
ax.set_title(f"F. 2-adic bound: KS(min(st,K)) <= TV(residues mod 2^K)\n"
             f"min(st,16) constant on classes mod 2^16 in [1e6,1e7): {viol} violations", fontsize=9)
ax.legend(frameon=False, fontsize=7.5, loc="upper left")

fig.suptitle("Out-of-place primes and Collatz: gaps, fine-scale density, window tails, and why it must be null (n <= 1e7)",
             fontsize=11, color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out_png = os.path.join(HERE, "prime_locality_gaps.png")
fig.savefig(out_png, dpi=160, facecolor=fig.get_facecolor())
log(f"saved {out_png}")


def _default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(str(type(o)))


with open(os.path.join(HERE, "prime_locality_gaps_results.json"), "w") as f:
    json.dump(R, f, indent=1, default=_default)
log("saved prime_locality_gaps_results.json")
