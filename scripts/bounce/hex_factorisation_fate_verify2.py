"""hex_factorisation_fate_verify2.py -- follow-up to hex_factorisation_fate_verify.py (correctness lens on the
"primes and composites have the same T distribution at matched norm" claim, Family A rule mu = 2, rho = 1).

verify.py found the primes UNDER-dispersed relative to a random subset of lattice points: chi-square of the prime vs
composite distribution over classes mod 27 (3 norm bins) 979.5 on 1455 df, and the integer-T histogram chi-square
111.6 against a permutation null 142 +- 17.  Here:
 1. index of dispersion of prime counts over the coprime residue classes mod 9 / 27 within norm bins, against the
    permutation null (isprime shuffled within norm bins among points coprime to pi): observed / null mean, z-score.
    A Bernoulli subset has index 1; primes in arithmetic progressions are known to have variance below the Poisson
    level for small moduli (Hooley 1975; Friedlander-Goldston 1996; Montgomery-Soundararajan 2004), so a value
    below 1 is the Z[w] analogue of a known phenomenon, not a property of the Collatz rule.
 2. the same for the T histogram within norm bins (T is a residue-class function, so 1 propagates to T).
 3. within-bin density-slope bias of the probe's 12-quantile-bin stratified estimator: per bin, mean log N of primes
    minus composites times the local slope dT/dlog N; the summed bias in steps.
 4. the mean T difference primes - composites estimated by a regression on poly3(log N) + z mod 27 dummies using ALL
    composites coprime to pi (the probe's resid_diff) and by the stratified estimator, side by side with their CIs,
    at R = 400 (one representative per symmetry class).
Output: stdout and hex_factorisation_fate_verify2_R<R>.json.
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, mul, UNITS
from modulus_scan import conj
import hex_factorisation_fate as H

OUT = os.path.dirname(os.path.abspath(__file__))
R = int(sys.argv[1]) if len(sys.argv) > 1 else 400
SEED = 11; RES = dict(R=R)
def log(*a): print(*a, flush=True)

t0 = time.time()
step = make_rule((2, 0), (1, 0))
z = (1, 0); cyc = [z]
while True:
    z = step(z)
    if z == (1, 0): break
    cyc.append(z)
T, PK = H.sweep_T(step, cyc, R)
maxN = 3 * R * R + 10
ar = H.EisArith(maxN)
rows = {}
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        z = (a, b)
        if z == (0, 0): continue
        zr = H.sym_rep(z, True)
        if zr in rows: continue
        Nz = norm(z)
        rows[zr] = dict(z=z, N=Nz, T=T[z], isprime=int(ar.is_prime(z, Nz)), cop3=(a + b) % 3 != 0,
                        c9=((zr[0] % 9) * 9 + zr[1] % 9), c27=((zr[0] % 27) * 27 + zr[1] % 27))
rows = list(rows.values()); n = len(rows)
y = np.array([r["T"] for r in rows], float); logN = np.log(np.array([r["N"] for r in rows], float))
isp = np.array([r["isprime"] for r in rows]); cop3 = np.array([r["cop3"] for r in rows])
c9 = H.relabel(np.array([r["c9"] for r in rows])); c27 = H.relabel(np.array([r["c27"] for r in rows]))
log("R=%d: %d classes, %d primes, %d composites coprime to pi (%.0fs)" % (R, n, isp.sum(), ((isp == 0) & cop3).sum(), time.time() - t0))

sel = cop3 | (isp == 1)
rng = np.random.default_rng(SEED)

def dispersion(lab, nbins, isp_v):
    """sum over norm bins of  sum_c (n_p(c) - E_c)^2 / (E_c (1 - n_p/n_bin)),  E_c = n_c * n_p / n_bin  -- the Pearson chi-square of the
    class x isprime table divided by its df, i.e. an index of dispersion (1 for a Bernoulli subset)."""
    nbk = H.norm_bins(logN[sel], nbins); L = lab[sel]; g = isp_v[sel]; chi = 0.0; df = 0
    for k in range(nbins):
        m = nbk == k; Lm = H.relabel(L[m]); gm = g[m]
        tab = np.zeros((Lm.max() + 1, 2)); np.add.at(tab, (Lm, gm), 1)
        E = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum(); good = E.min(1) > 0
        chi += float(((tab[good] - E[good]) ** 2 / E[good]).sum()); df += int(good.sum()) - 1
    return chi / df, chi, df

def perm_isp():
    ip = isp.copy(); nbk = H.norm_bins(logN, 12)
    for k in range(12):
        ii = np.where(sel & (nbk == k))[0]; ip[ii] = isp[rng.permutation(ii)]
    return ip

RES["dispersion"] = {}
for name, lab, nbins in (("mod 9, 6 bins", c9, 6), ("mod 27, 3 bins", c27, 3), ("mod 27, 6 bins", c27, 6), ("mod 27, 12 bins", c27, 12)):
    d_obs, chi, df = dispersion(lab, nbins, isp)
    null = np.array([dispersion(lab, nbins, perm_isp())[0] for _ in range(200)])
    RES["dispersion"][name] = dict(index=d_obs, chi2=chi, df=df, null_mean=float(null.mean()), null_sd=float(null.std()), z=float((d_obs - null.mean()) / null.std()),
                                   perm_p_low=float((null <= d_obs).mean()))
    log("  prime counts over residue classes %-16s: index of dispersion %.3f (chi2 %.0f / df %d); permutation null %.3f ± %.3f -> z = %+.1f, p(low) = %.3f"
        % (name, d_obs, chi, df, null.mean(), null.std(), RES["dispersion"][name]["z"], RES["dispersion"][name]["perm_p_low"]))

# 2. T histogram dispersion within norm bins (T as the "class")
yl = H.relabel(y.astype(int))
for nbins in (12, 24):
    d_obs, chi, df = dispersion(yl, nbins, isp)
    null = np.array([dispersion(yl, nbins, perm_isp())[0] for _ in range(200)])
    RES["dispersion"]["T histogram, %d bins" % nbins] = dict(index=d_obs, chi2=chi, df=df, null_mean=float(null.mean()), null_sd=float(null.std()),
                                                            z=float((d_obs - null.mean()) / null.std()), perm_p_low=float((null <= d_obs).mean()))
    log("  prime counts over T values, %2d norm bins      : index of dispersion %.3f (chi2 %.0f / df %d); permutation null %.3f ± %.3f -> z = %+.1f, p(low) = %.3f"
        % (nbins, d_obs, chi, df, null.mean(), null.std(), RES["dispersion"]["T histogram, %d bins" % nbins]["z"], RES["dispersion"]["T histogram, %d bins" % nbins]["perm_p_low"]))
# control: a Bernoulli subset of composites of the same size must give index ~1 (sanity of the statistic)
fake = isp.copy(); fake[:] = 0; ii = np.where(sel)[0]; fake[rng.choice(ii, int(isp.sum()), replace=False)] = 1
d_fake = dispersion(c27, 3, fake)[0]; RES["dispersion"]["control_random_subset_mod27_3bins"] = d_fake
log("  control: random subset of the same size, mod 27, 3 bins: index %.3f" % d_fake)
# control 2: points z with N(z) == 1 mod 4 ... a non-prime arithmetic subset: the classes coprime to 2 (z not divisible by 2) -- should be ~1 vs mod 27
odd = ((~np.array([(r["z"][0] % 2 == 0 and r["z"][1] % 2 == 0) for r in rows])) & sel).astype(int)
d_odd, chi_o, df_o = dispersion(c27, 3, odd); RES["dispersion"]["control_not_div_by_2_mod27_3bins"] = d_odd
log("  control: subset 'z not divisible by 2' (an arithmetic set unrelated to 3-adic classes), mod 27, 3 bins: index %.3f" % d_odd)

# 3. within-bin density-slope bias of the stratified estimator
m0 = sel & (isp == 0); nb12 = H.norm_bins(logN[sel], 12)
Xs = H.poly3(logN[sel]); beta = np.linalg.lstsq(np.column_stack([np.ones(sel.sum()), Xs]), y[sel], rcond=None)[0]
bias = 0.0; w = 0.0; per = []
for k in range(12):
    m = nb12 == k; mp = m & (isp[sel] == 1); mc = m & (isp[sel] == 0)
    x = logN[sel][m].mean(); slope = beta[1] + 2 * beta[2] * x + 3 * beta[3] * x ** 2
    dl = logN[sel][mp].mean() - logN[sel][mc].mean()
    per.append(dict(bin=k, mean_logN=float(x), slope=float(slope), dlogN_prime_minus_comp=float(dl), bias_steps=float(slope * dl), n_prime=int(mp.sum())))
    bias += mp.sum() * slope * dl; w += mp.sum()
RES["stratified_bias"] = dict(total_bias_steps=bias / w, per_bin=per)
log("  within-bin density-slope bias of the 12-bin stratified estimator: %+.4f steps (primes sit %+.4f nats from composites on average within a bin; slope dT/dlogN ~ %.2f)"
    % (bias / w, np.mean([p["dlogN_prime_minus_comp"] for p in per]), np.mean([p["slope"] for p in per])))

# 4. estimators side by side
X0 = H.poly3(logN)
r1 = H.fwl_resid(y, X0, c27)
d_reg = lambda idx: r1[idx][isp[idx] == 1].mean() - r1[idx][(isp[idx] == 0) & cop3[idx]].mean()
ci_reg = H.boot_ci(d_reg, n, B=400, seed=SEED)
yy = y[sel]; gg = isp[sel]; ss = nb12
d_str = H.strat_mean_diff(yy, gg, ss); ci_str = H.boot_ci(lambda idx: H.strat_mean_diff(yy[idx], gg[idx], ss[idx]), len(yy), B=400, seed=SEED + 1)
# finer: 48 norm bins
ss48 = H.norm_bins(logN[sel], 48); d48 = H.strat_mean_diff(yy, gg, ss48); ci48 = H.boot_ci(lambda idx: H.strat_mean_diff(yy[idx], gg[idx], ss48[idx]), len(yy), B=400, seed=SEED + 2)
# regression with mod 27 + fine norm bins (no polynomial)
lab2 = H.relabel(c27[sel] * 64 + ss48); r2_ = H.group_demean(yy, lab2); d2 = lambda idx: r2_[idx][gg[idx] == 1].mean() - r2_[idx][gg[idx] == 0].mean()
ci2 = H.boot_ci(d2, len(yy), B=400, seed=SEED + 3)
RES["estimators"] = dict(regression_poly3_mod27=dict(value=float(d_reg(np.arange(n))), ci=ci_reg), stratified_12bins=dict(value=float(d_str), ci=ci_str),
                         stratified_48bins=dict(value=float(d48), ci=ci48), within_mod27_x_48bins=dict(value=float(d2(np.arange(len(yy)))), ci=ci2),
                         mean_T=float(y.mean()), sd_T=float(y.std()), resid_sd_poly3_mod27=float(r1.std()))
log("  prime - composite mean T: regression(poly3 logN + mod27) %+.4f [%+.4f, %+.4f]; stratified 12 bins %+.4f [%+.4f, %+.4f]; stratified 48 bins %+.4f [%+.4f, %+.4f]; within (mod27 x 48 bins) %+.4f [%+.4f, %+.4f]"
    % (d_reg(np.arange(n)), *ci_reg, d_str, *ci_str, d48, *ci48, d2(np.arange(len(yy))), *ci2))
RES["seconds"] = time.time() - t0
json.dump(RES, open(os.path.join(OUT, "hex_factorisation_fate_verify2_R%d.json" % R), "w"), indent=1, default=float)
log("wrote json; %.0fs" % RES["seconds"])
