"""hex_factorisation_fate_verify.py -- independent re-check (correctness lens) of the within-rule claim of
hex_factorisation_fate.py:

    "Eisenstein primes and composites coprime to the rule's prime have the same T distribution at matched norm"
    (Family A, pi | z -> z/pi, else z -> 2z + u; T = steps to the universal 18-cycle; window |a|,|b| <= R).

Everything below is re-derived with code that shares as little as possible with the probe: an independent step
function and primality test (cross-checked against the probe's on every point), and a different inferential
design.  One representative per symmetry class (12 images: units x conjugation), as in the probe.

 1. Cross-checks: T from the independent step on 5000 random points == the probe's sweep; independent isprime ==
    probe's isprime on every class.
 2. Nearest-norm PAIRING (no bins): each prime class is paired greedily, in random order and without replacement,
    with the composite class coprime to pi of nearest log N (within 1%); variant: same z mod 9 class as well.
    Paired mean difference with bootstrap CI over pairs, Wilcoxon signed-rank and sign test.  This removes the
    within-bin density-slope bias of quantile-bin stratification (primes are rarer at the top of a bin).
 3. Integer-T histogram chi-square within 24 norm bins (cells pooled to expected >= 5), summed; permutation null
    (isprime shuffled within bins, 400 permutations).  More sensitive to shape differences than KS on integer T.
 4. The residue channel.  T is a residue-class function (hex_terras_check.py), so primality can reach T only through
    the distribution of primes over classes mod 3^k.  Measured: (a) R^2 of T on (z mod 3^k) dummies + poly3(log N),
    k = 1..5; (b) chi-square of the prime vs composite distribution over classes mod 27 and mod 81 within norm bins;
    (c) the T difference this imbalance INDUCES: sum_c (f_prime(c) - f_comp(c)) * mean T(c | bin), bin-weighted.
    If (c) is tiny, the null is not an accident of power: the only open channel is closed to this precision.
 5. Power: a synthetic shift (T + 1 on a random fraction f of primes, f = 0.05, 0.10, 0.20) is injected and the
    pairing test re-run, to show what size of effect the design would have caught.
 6. Replication at a NEW window R = 600 (not seen by the probe) when run with argument 600.

Usage:  python -X utf8 hex_factorisation_fate_verify.py [R]      (default 400; ~1-2 min at 400, ~4 min at 600)
Outputs: hex_factorisation_fate_verify_R<R>.json, hex_factorisation_fate_verify_R<R>.png (this directory).
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, mul, UNITS
from modulus_scan import conj
import hex_factorisation_fate as H
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__))
R = int(sys.argv[1]) if len(sys.argv) > 1 else 400
SEED = 7
RES = dict(R=R)
def log(*a): print(*a, flush=True)

# ---------------------------------------------------------------------------------------------
# 1. independent step / primality
# ---------------------------------------------------------------------------------------------
UNITS_AB = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]       # 1, w, w^2 = -1-w, -1, -w, -w^2
def my_step(z):
    a, b = z
    if (a + b) % 3 == 0:                                              # pi | z ; z/pi = z(2+w)/3
        return ((2 * a - b) // 3, (a + b) // 3)
    for (ua, ub) in UNITS_AB:
        if (a - ua) % 3 == 0 and (b - ub) % 3 == 0:
            return (2 * a + ua, 2 * b + ub)
    raise RuntimeError

def my_T(z, cycset):
    t = 0
    while z not in cycset:
        z = my_step(z); t += 1
        if t > 10 ** 6: raise RuntimeError
    return t

t0 = time.time()
step = make_rule((2, 0), (1, 0))
z = (1, 0); cyc = [z]
while True:
    z = step(z)
    if z == (1, 0): break
    cyc.append(z)
cycset = set(cyc); assert len(cyc) == 18
T, PK = H.sweep_T(step, cyc, R)
log("sweep R=%d: %d points, %.1fs" % (R, len(T), time.time() - t0))

maxN = 3 * R * R + 10
sieve = np.ones(maxN + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(maxN ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False
def my_isprime(z):
    a, b = z; N = a * a - a * b + b * b
    if N < 2: return False
    if sieve[N]: return True
    q = math.isqrt(N)
    return q * q == N and sieve[q] and q % 3 == 2 and a % q == 0 and b % q == 0

def my_rep(z):
    imgs = [mul(u, z) for u in UNITS]; zc = conj(z); imgs += [mul(u, zc) for u in UNITS]
    return min(imgs)

rows = {}
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        z = (a, b)
        if z == (0, 0): continue
        zr = my_rep(z)
        if zr in rows: continue
        rows[zr] = dict(z=z, N=norm(z), T=T[z], isprime=int(my_isprime(z)), cop3=(a + b) % 3 != 0,
                        c9=((zr[0] % 9) * 9 + zr[1] % 9), c27=((zr[0] % 27) * 27 + zr[1] % 27),
                        c81=((zr[0] % 81) * 81 + zr[1] % 81), c243=((zr[0] % 243) * 243 + zr[1] % 243))
rows = list(rows.values()); n = len(rows)
rng = np.random.default_rng(SEED)
# cross-check T on 5000 random points with the independent step
idx = rng.choice(n, 5000, replace=False)
badT = sum(my_T(rows[i]["z"], cycset) != rows[i]["T"] for i in idx)
# cross-check primality against the probe's EisArith on every class
ar = H.EisArith(maxN)
badP = sum(int(ar.is_prime(r["z"], r["N"])) != r["isprime"] for r in rows)
RES["crosscheck"] = dict(n_classes=n, n_points=len(T), T_mismatches_of_5000=int(badT), isprime_mismatches=int(badP))
log("classes %d; independent-step T mismatches %d / 5000; isprime mismatches vs probe %d / %d" % (n, badT, badP, n))
assert badT == 0 and badP == 0

y = np.array([r["T"] for r in rows], float); Nz = np.array([r["N"] for r in rows], float); logN = np.log(Nz)
isp = np.array([r["isprime"] for r in rows]); cop3 = np.array([r["cop3"] for r in rows])
c9 = H.relabel(np.array([r["c9"] for r in rows])); c27 = H.relabel(np.array([r["c27"] for r in rows]))
c81 = H.relabel(np.array([r["c81"] for r in rows])); c243 = H.relabel(np.array([r["c243"] for r in rows]))
RES["T_summary"] = dict(mean=float(y.mean()), sd=float(y.std()), mean_primes=float(y[isp == 1].mean()), n_primes=int(isp.sum()),
                        n_comp_cop3=int(((isp == 0) & cop3).sum()), mean_logN_primes=float(logN[isp == 1].mean()),
                        mean_logN_comp_cop3=float(logN[(isp == 0) & cop3].mean()))
log("T mean %.2f sd %.2f; primes %d (mean T %.2f, mean logN %.2f); composites coprime to pi %d (mean logN %.2f)"
    % (y.mean(), y.std(), isp.sum(), y[isp == 1].mean(), logN[isp == 1].mean(), ((isp == 0) & cop3).sum(), logN[(isp == 0) & cop3].mean()))

# ---------------------------------------------------------------------------------------------
# 2. nearest-norm pairing
# ---------------------------------------------------------------------------------------------
def pair_test(yv, pr_idx, co_idx, key_pr, key_co, tol=0.01, B=2000, seed=SEED, label=""):
    """greedy nearest-logN pairing without replacement inside matching key groups."""
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(pr_idx)); pairs = []
    by_key = {}
    for j in co_idx: by_key.setdefault(key_co[j], []).append(j)
    for k in by_key:
        arr = np.array(sorted(by_key[k], key=lambda j: logN[j])); by_key[k] = (arr, logN[arr])     # sorted once per key
    used = set()
    for o in order:
        i = pr_idx[o]
        if key_pr[i] not in by_key: continue
        cand, cl = by_key[key_pr[i]]
        lo = int(np.searchsorted(cl, logN[i]))
        best = None; bd = tol + 1
        for j in cand[max(0, lo - 20): lo + 20]:
            j = int(j)
            if j in used: continue
            d = abs(logN[j] - logN[i])
            if d < bd: bd = d; best = j
        if best is not None and bd <= tol: used.add(best); pairs.append((i, best))
    pairs = np.array(pairs); d = yv[pairs[:, 0]] - yv[pairs[:, 1]]
    m = float(d.mean()); boots = []
    for _ in range(B):
        ii = rng.integers(0, len(d), len(d)); boots.append(d[ii].mean())
    ci = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))]
    nz = d != 0
    w = stats.wilcoxon(d[nz]) if nz.sum() > 20 else None
    sgn = stats.binomtest(int((d > 0).sum()), int(nz.sum()), 0.5) if nz.sum() > 20 else None
    rec = dict(label=label, n_pairs=int(len(d)), n_primes_offered=int(len(pr_idx)), mean_diff=m, ci=ci, sd_diff=float(d.std()),
               se=float(d.std() / math.sqrt(len(d))), mean_abs_logN_gap=float(np.abs(logN[pairs[:, 0]] - logN[pairs[:, 1]]).mean()),
               mean_logN_gap_signed=float((logN[pairs[:, 0]] - logN[pairs[:, 1]]).mean()),
               wilcoxon_p=float(w.pvalue) if w else None, sign_test_p=float(sgn.pvalue) if sgn else None,
               frac_prime_slower=float((d > 0).mean()), frac_equal=float((d == 0).mean()))
    log("  pairing [%s]: %d pairs (of %d primes); mean T(prime) - T(comp) = %+.4f  CI [%+.4f, %+.4f]  (se %.4f; sd of diff %.2f); Wilcoxon p %s; sign p %s; |dlogN| %.4f"
        % (label, len(d), len(pr_idx), m, ci[0], ci[1], rec["se"], d.std(), "%.3f" % w.pvalue if w else "-", "%.3f" % sgn.pvalue if sgn else "-", rec["mean_abs_logN_gap"]))
    return rec, pairs

pr_idx = np.where(isp == 1)[0]; co_idx = np.where((isp == 0) & cop3)[0]
RES["pairing"] = []
rec_all, pairs_all = pair_test(y, pr_idx, co_idx, np.zeros(n, int), np.zeros(n, int), label="nearest log N, any class")
RES["pairing"].append(rec_all)
rec_9, _ = pair_test(y, pr_idx, co_idx, c9, c9, label="nearest log N within same z mod 9", seed=SEED + 1)
RES["pairing"].append(rec_9)
rec_27, _ = pair_test(y, pr_idx, co_idx, c27, c27, tol=0.03, label="nearest log N within same z mod 27 (tol 3%)", seed=SEED + 2)
RES["pairing"].append(rec_27)
# norm-range split of the plain pairing
d_all = y[pairs_all[:, 0]] - y[pairs_all[:, 1]]; lNp = logN[pairs_all[:, 0]]
RES["pairing_by_norm"] = []
for lo, hi in ((0, 7), (7, 9), (9, 10.5), (10.5, 11.5), (11.5, 14)):
    m = (lNp >= lo) & (lNp < hi)
    if m.sum() > 50:
        RES["pairing_by_norm"].append(dict(logN_lo=lo, logN_hi=hi, n=int(m.sum()), mean_diff=float(d_all[m].mean()), se=float(d_all[m].std() / math.sqrt(m.sum()))))
        log("     log N in [%4.1f, %4.1f): n %6d  mean diff %+.4f ± %.4f" % (lo, hi, m.sum(), d_all[m].mean(), d_all[m].std() / math.sqrt(m.sum())))

# ---------------------------------------------------------------------------------------------
# 3. integer-T histogram chi-square within norm bins, permutation null
# ---------------------------------------------------------------------------------------------
sel = (isp == 1) | ((isp == 0) & cop3)
ys = y[sel].astype(int); gs = isp[sel]; nb = H.norm_bins(logN[sel], 24)
def chi2_hist(ys, gs, nb):
    tot = 0.0; df = 0
    for k in range(nb.max() + 1):
        m = nb == k; yy = ys[m]; gg = gs[m]
        vals, inv = np.unique(yy, return_inverse=True)
        tab = np.zeros((len(vals), 2)); np.add.at(tab, (inv, gg), 1)
        # pool rare T values (expected count < 5 in the prime column) into neighbours
        exp_p = tab.sum(1) * gg.mean()
        pooled = []; cur = np.zeros(2); cur_e = 0.0
        for i in range(len(vals)):
            cur += tab[i]; cur_e += exp_p[i]
            if cur_e >= 5: pooled.append(cur.copy()); cur = np.zeros(2); cur_e = 0.0
        if cur.sum() > 0:
            if pooled: pooled[-1] += cur
            else: pooled.append(cur)
        t = np.array(pooled)
        if len(t) < 2: continue
        E = t.sum(1, keepdims=True) * t.sum(0, keepdims=True) / t.sum()
        tot += float(((t - E) ** 2 / E).sum()); df += len(t) - 1
    return tot, df
chi_obs, df_obs = chi2_hist(ys, gs, nb)
rng = np.random.default_rng(SEED + 3); null = []
for _ in range(400):
    gp = gs.copy()
    for k in range(nb.max() + 1):
        ii = np.where(nb == k)[0]; gp[ii] = gs[rng.permutation(ii)]
    null.append(chi2_hist(ys, gp, nb)[0])
null = np.array(null)
RES["hist_chi2"] = dict(chi2=chi_obs, df=int(df_obs), null_mean=float(null.mean()), null_sd=float(null.std()), null_95=float(np.percentile(null, 95)),
                        perm_p=float((null >= chi_obs).mean()), n_bins=24, n_prime=int(gs.sum()), n_comp=int((gs == 0).sum()))
log("integer-T histogram chi2 within 24 norm bins: %.1f (df %d) vs permutation null %.1f ± %.1f (95%% %.1f) -> p = %.3f"
    % (chi_obs, df_obs, null.mean(), null.std(), np.percentile(null, 95), RES["hist_chi2"]["perm_p"]))

# ---------------------------------------------------------------------------------------------
# 4. the residue channel
# ---------------------------------------------------------------------------------------------
X0 = H.poly3(logN)
r0 = H.ols_resid(y, X0); RES["R2_residue"] = dict(norm_only=H.r2(y, r0))
for k, lab in ((1, H.relabel(np.array([(r["z"][0] % 3) * 3 + r["z"][1] % 3 for r in rows]))), (2, c9), (3, c27), (4, c81), (5, c243)):
    # representative-based labels (c9.. computed on zr) are class invariants only up to the group action; use zr consistently
    rr = H.fwl_resid(y, X0, lab); RES["R2_residue"]["mod3^%d" % k] = dict(R2=H.r2(y, rr), n_classes=int(lab.max() + 1), resid_sd=float(rr.std()))
log("R2 of T: norm only %.3f; " % RES["R2_residue"]["norm_only"] + "; ".join("+mod 3^%d (%d cls) %.3f, resid sd %.2f" % (k, RES["R2_residue"]["mod3^%d" % k]["n_classes"], RES["R2_residue"]["mod3^%d" % k]["R2"], RES["R2_residue"]["mod3^%d" % k]["resid_sd"]) for k in range(1, 6)))

# adjusted R2 (the mod-3^k dummies are many); and within-cell sd for (mod 27 x 30 bins), (mod 81 x 6 bins)
for k in range(1, 6):
    rec = RES["R2_residue"]["mod3^%d" % k]; kk = 3 + rec["n_classes"]
    rec["adj_R2"] = 1 - (1 - rec["R2"]) * (n - 1) / max(n - kk - 1, 1)
log("adjusted R2: " + ", ".join("mod 3^%d %.3f" % (k, RES["R2_residue"]["mod3^%d" % k]["adj_R2"]) for k in range(1, 6)))
for name, lab, nbins in (("mod27_x_30bins", c27, 30), ("mod81_x_6bins", c81, 6)):
    cell = H.relabel(lab * 64 + H.norm_bins(logN, nbins)); cnt = np.bincount(cell); yd = H.group_demean(y, cell); multi = cnt[cell] >= 2
    RES["R2_residue"]["within_" + name] = dict(n_cells=int(cell.max() + 1), frac_classes_in_multi_cells=float(multi.mean()),
                                               within_cell_sd=float(yd[multi].std() * math.sqrt(multi.sum() / max(multi.sum() - (cnt >= 2).sum(), 1))), total_sd=float(y.std()))
    log("within (%s) cells: %d cells; %.1f%% of classes share a cell; within-cell sd of T %.2f (total sd %.2f)"
        % (name, cell.max() + 1, 100 * multi.mean(), RES["R2_residue"]["within_" + name]["within_cell_sd"], y.std()))

# the residue channel: decompose the observed prime - composite T difference (within norm bins) into
#   between-class  = sum_c (f_p(c) - f_c(c)) * meanT_comp(c)     [what the primes' residue distribution alone would induce]
#   within-class   = sum_c f_p(c) * (meanT_prime(c) - meanT_comp(c))
# with a permutation null (isprime shuffled within norm bins) for the between-class part and a chi-square on the
# residue distribution where expected counts allow it (mod 27 with 3 norm bins).
def decompose(lab, nbins, isp_v, seed=None):
    nbk = H.norm_bins(logN, nbins); between = 0.0; within = 0.0; w = 0.0
    for k in range(nbins):
        m = cop3 & (nbk == k); mp = m & (isp_v == 1); mc = m & (isp_v == 0)
        if mp.sum() == 0 or mc.sum() == 0: continue
        cls = np.unique(lab[m]); Lm = lab[m]
        fp = np.bincount(H.relabel(Lm)[isp_v[m] == 1], minlength=len(cls)).astype(float)
        fc = np.bincount(H.relabel(Lm)[isp_v[m] == 0], minlength=len(cls)).astype(float)
        Tc = np.bincount(H.relabel(Lm)[isp_v[m] == 0], weights=y[mc], minlength=len(cls)); Tp = np.bincount(H.relabel(Lm)[isp_v[m] == 1], weights=y[mp], minlength=len(cls))
        mTc = np.where(fc > 0, Tc / np.maximum(fc, 1), np.nan); mTp = np.where(fp > 0, Tp / np.maximum(fp, 1), np.nan)
        ok = (fc > 0) & (fp > 0)
        pp = fp / fp.sum(); pc = fc / fc.sum()
        between += fp.sum() * float(np.nansum((pp - pc)[fc > 0] * mTc[fc > 0]))
        within += fp.sum() * float(np.nansum(pp[ok] * (mTp[ok] - mTc[ok]))); w += fp.sum()
    return between / w, within / w
RES["residue_channel"] = {}
for name, lab, nbins in (("mod 27", c27, 6), ("mod 81", c81, 6)):
    b_obs, w_obs = decompose(lab, nbins, isp)
    rng = np.random.default_rng(SEED + 5); nbk = H.norm_bins(logN, nbins); nullb = []
    for _ in range(300):
        ip = isp.copy()
        for k in range(nbins):
            ii = np.where(cop3 & (nbk == k))[0]; ip[ii] = isp[rng.permutation(ii)]
        nullb.append(decompose(lab, nbins, ip)[0])
    nullb = np.array(nullb)
    RES["residue_channel"][name] = dict(between_class=b_obs, within_class=w_obs, total=b_obs + w_obs, null_between_sd=float(nullb.std()),
                                        null_between_2p5=float(np.percentile(nullb, 2.5)), null_between_97p5=float(np.percentile(nullb, 97.5)),
                                        perm_p_two_sided=float((np.abs(nullb) >= abs(b_obs)).mean()), n_norm_bins=nbins)
    log("residue channel %s (6 norm bins): observed prime - composite = %+.4f = between-class %+.4f (perm null sd %.4f, 95%% [%+.4f, %+.4f], p %.2f) + within-class %+.4f"
        % (name, b_obs + w_obs, b_obs, nullb.std(), np.percentile(nullb, 2.5), np.percentile(nullb, 97.5), RES["residue_channel"][name]["perm_p_two_sided"], w_obs))
# chi-square of the prime vs composite residue distribution mod 27 with 3 norm bins (expected prime counts ~5 per class)
nb3 = H.norm_bins(logN, 3); chi = 0.0; df = 0
for k in range(3):
    m = cop3 & (nb3 == k); Lm = H.relabel(c27[m]); gm = isp[m]
    tab = np.zeros((Lm.max() + 1, 2)); np.add.at(tab, (Lm, gm), 1)
    E = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum(); good = (E[:, 1] >= 5) & (E[:, 0] >= 5)
    chi += float(((tab[good] - E[good]) ** 2 / E[good]).sum()); df += int(good.sum()) - 1
RES["residue_channel"]["chi2_mod27_3bins"] = dict(chi2=chi, df=df, p=float(stats.chi2.sf(chi, df)))
log("prime vs composite distribution over classes mod 27 within 3 norm bins: chi2 %.1f on %d df, p %.3f" % (chi, df, stats.chi2.sf(chi, df)))

# ---------------------------------------------------------------------------------------------
# 5. power: injected shift
# ---------------------------------------------------------------------------------------------
RES["power"] = []
for f in (0.05, 0.10, 0.20):
    rng = np.random.default_rng(100 + int(f * 100)); y2 = y.copy()
    hit = pr_idx[rng.random(len(pr_idx)) < f]; y2[hit] += 1
    rec, _ = pair_test(y2, pr_idx, co_idx, np.zeros(n, int), np.zeros(n, int), B=500, label="INJECTED +1 on %.0f%% of primes" % (100 * f))
    RES["power"].append(dict(frac=f, true_shift=float(len(hit) / len(pr_idx)), mean_diff=rec["mean_diff"], ci=rec["ci"], detected=bool(rec["ci"][0] > 0)))

# ---------------------------------------------------------------------------------------------
# figure
# ---------------------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
# (a) paired differences vs log N
ax[0].scatter(lNp, d_all + np.random.default_rng(1).uniform(-0.2, 0.2, len(d_all)), s=2, c="0.6", alpha=0.3)
bins = np.linspace(lNp.min(), lNp.max(), 25); cent = 0.5 * (bins[1:] + bins[:-1]); bm = []; bse = []
for i in range(24):
    m = (lNp >= bins[i]) & (lNp < bins[i + 1]); bm.append(d_all[m].mean() if m.sum() > 5 else np.nan); bse.append(d_all[m].std() / math.sqrt(max(m.sum(), 1)) if m.sum() > 5 else np.nan)
ax[0].errorbar(cent, bm, yerr=bse, fmt="o-", color="C3", label="bin mean ± se")
ax[0].axhline(0, color="k", lw=0.7); ax[0].set_xlabel("log N(prime)"); ax[0].set_ylabel("T(prime) − T(nearest-norm composite)")
ax[0].set_title("R=%d: %d pairs, mean %+.3f [%+.3f, %+.3f]" % (R, rec_all["n_pairs"], rec_all["mean_diff"], *rec_all["ci"])); ax[0].legend(fontsize=8)
# (b) T distributions, primes vs matched composites (pooled)
vals = np.arange(y.min(), y.max() + 1)
hp = np.array([(y[pairs_all[:, 0]] == v).mean() for v in vals]); hc = np.array([(y[pairs_all[:, 1]] == v).mean() for v in vals])
ax[1].bar(vals - 0.2, hp, width=0.4, color="C3", label="primes"); ax[1].bar(vals + 0.2, hc, width=0.4, color="0.5", label="matched composites")
ax[1].set_xlabel("T"); ax[1].set_ylabel("fraction"); ax[1].legend(fontsize=8); ax[1].set_title("histogram chi2 perm p = %.2f" % RES["hist_chi2"]["perm_p"])
# (c) power
ax[2].errorbar([0] + [p["true_shift"] for p in RES["power"]], [rec_all["mean_diff"]] + [p["mean_diff"] for p in RES["power"]],
               yerr=[[rec_all["mean_diff"] - rec_all["ci"][0]] + [p["mean_diff"] - p["ci"][0] for p in RES["power"]], [rec_all["ci"][1] - rec_all["mean_diff"]] + [p["ci"][1] - p["mean_diff"] for p in RES["power"]]], fmt="o", color="C0")
ax[2].plot([0, 0.21], [0, 0.21], "k--", lw=0.7, label="truth"); ax[2].set_xlabel("injected mean shift on primes (steps)"); ax[2].set_ylabel("recovered paired mean difference"); ax[2].legend(fontsize=8); ax[2].set_title("power of the pairing test")
plt.tight_layout(); fn = os.path.join(OUT, "hex_factorisation_fate_verify_R%d.png" % R); plt.savefig(fn, dpi=120); plt.close(fig)
RES["seconds"] = time.time() - t0
json.dump(RES, open(os.path.join(OUT, "hex_factorisation_fate_verify_R%d.json" % R), "w"), indent=1, default=float)
log("wrote", fn, "and json; %.0fs" % RES["seconds"])
