"""hex_fate_verify_framing.py -- independent check of the within-rule probe's null result and of the mechanism
it rests on (skeptical-verifier pass, framing/novelty lens).

The probe (hex_factorisation_fate.py, hex_factorisation_fate_followup.py part A) reports that, for the Family-A
mod-3 rule (pi | z -> z/pi, else z -> 2z + u with z = u mod 3), factorisation variables add nothing to
T = steps to the universal 18-cycle beyond poly3(log N) + z mod 27 + v_pi (R = 400, 80,600 symmetry classes).
The mathematical prior is: (i) the decision word of the orbit is a function of z mod 3^k (hex Terras, checked in
hex_terras_check.py), and (ii) Eisenstein primes equidistribute over the coprime residue classes mod 3^k
(prime ideal theorem in ray classes: Landau 1918, Hecke 1918/1920).  (ii) is what makes primes look like random
coprime points to the rule; it has not been checked directly in the window.  Here, without any regression:

 1. Equidistribution of primes over the 486 coprime classes mod 27 (and 54 mod 9, 6 mod 3) inside the window,
    one representative per symmetry class (fundamental 30-degree sector, conjugation x units), compared with
    the distribution of all coprime-to-3 points in the same sector: chi-square of the 2 x K table, and the
    maximum class-wise relative deviation.  Full sector and N >= 2000.
 2. Stratified prime - composite difference of T with strata = (z mod 27) x v_pi x 40 quantile bins of log N
    (inner disc: z mod 9 x v_pi x 10 bins, it has only 3440 coprime points), weighted by the number of primes per
    stratum, with an analytic standard error from the pooled within-stratum variance; reported in steps and in
    units of sd(T).  Full sector, N >= 2000, inner disc N <= 16875, outer annulus.  Done for the original rule
    A1 (mu = 2, rho = 1) and for the independent rule A2 (mu = 2 - w, rho = -w^2; same 18-cycle, README section 3).
 3. Descriptives for the bound: sd(T), T range, mean T.

Output: stdout and hex_fate_verify_framing.json in this directory.  Run time ~ 2-3 minutes (R = 400 sweep).
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, pi_divides, div_pi
import hex_factorisation_fate as H
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__))
R = 400
t0 = time.time()
step = make_rule((2, 0), (1, 0))
z = (1, 0); cyc = [z]
while True:
    z = step(z)
    if z == (1, 0): break
    cyc.append(z)
assert len(cyc) == 18
T, PK = H.sweep_T(step, cyc, R)
print("sweep %.0fs" % (time.time() - t0), flush=True)

# arrays over the fundamental sector 0 <= arg < 30 deg (one representative per class of the order-12 group, up to
# boundary rays which are measure zero), excluding the origin
A, B = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
Nz = (A * A - A * B + B * B).astype(np.int64)
ang = np.degrees(np.arctan2(B * math.sqrt(3) / 2, A - B / 2)) % 360
sel = (Nz > 0) & (ang >= 0) & (ang < 30) & (Nz <= 3 * R * R // 4)      # inscribed disc so norm bins are symmetric
a = A[sel]; b = B[sel]; N = Nz[sel]
Tv = np.array([T[(int(x), int(y))] for x, y in zip(a, b)], dtype=float)
maxN = int(N.max()) + 1
ar = H.EisArith(maxN)
isp = np.array([ar.is_prime((int(x), int(y)), int(n)) for x, y, n in zip(a, b, N)], dtype=int)
cop3 = (a + b) % 3 != 0
def valuation(z):
    v = 0
    while z != (0, 0) and pi_divides(z): z = div_pi(z); v += 1
    return v
vp = np.array([valuation((int(x), int(y))) for x, y in zip(a, b)], dtype=int)
c27 = (a % 27) * 27 + b % 27; c9 = (a % 9) * 9 + b % 9; c3 = (a % 3) * 3 + b % 3
print("sector points %d, primes %d (%.2f%%), coprime-to-3 %d; T mean %.2f sd %.2f range %d..%d; %.0fs"
      % (len(Tv), isp.sum(), 100 * isp.mean(), cop3.sum(), Tv.mean(), Tv.std(), Tv.min(), Tv.max(), time.time() - t0), flush=True)
res = dict(R=R, n_sector=int(len(Tv)), n_primes=int(isp.sum()), T_mean=float(Tv.mean()), T_sd=float(Tv.std()), T_min=int(Tv.min()), T_max=int(Tv.max()))

# 1. equidistribution of primes over coprime residue classes
def equi(mask, label):
    out = {}
    for nm, lab in (("mod3", c3), ("mod9", c9), ("mod27", c27)):
        m = mask & cop3
        classes, inv = np.unique(lab[m], return_inverse=True)
        K = len(classes)
        n_all = np.bincount(inv, minlength=K).astype(float); n_p = np.bincount(inv, weights=isp[m], minlength=K)
        n_c = n_all - n_p
        tab = np.vstack([n_p, n_c])
        chi2, p, dof, _ = stats.chi2_contingency(tab, correction=False)
        # prime share per class relative to the overall prime share among coprime points
        share = n_p / n_all; overall = n_p.sum() / n_all.sum()
        rel = share / overall
        out[nm] = dict(K=int(K), n_coprime=int(n_all.sum()), n_primes=int(n_p.sum()), chi2=float(chi2), dof=int(dof), p=float(p),
                       chi2_over_dof=float(chi2 / dof), max_rel_dev=float(np.abs(rel - 1).max()), rel_dev_sd=float(rel.std()),
                       expected_rel_dev_sd=float(math.sqrt((1 - overall) / (overall * n_all.mean()))))
        print("  [%s] primes over coprime classes %s (K=%d): chi2/dof = %.3f (p = %.3f); class prime-share rel. dev.: sd %.3f (iid expectation %.3f), max |dev| %.3f"
              % (label, nm, K, chi2 / dof, p, rel.std(), out[nm]["expected_rel_dev_sd"], np.abs(rel - 1).max()), flush=True)
    return out
res["equidistribution"] = dict(full=equi(np.ones(len(Tv), bool), "full"), N_ge_2000=equi(N >= 2000, "N>=2000"), inner_N_le_16875=equi(N <= 16875, "N<=16875"))

# 2. stratified prime - composite difference of T
def strat_diff(mask, label, nbins=40, Tarr=None, lab=None):
    Tarr = Tv if Tarr is None else Tarr; lab = c27 if lab is None else lab
    m = mask & cop3                                   # primes are coprime to 3 (pi itself has a + b = 0 and is excluded)
    lN = np.log(N[m].astype(float)); nb = H.norm_bins(lN, nbins)
    strata = H.relabel(np.array(["%d_%d_%d" % (x, y, w) for x, y, w in zip(lab[m], np.minimum(vp[m], 6), nb)]))
    y = Tarr[m]; g = isp[m]
    S = strata.max() + 1
    n1 = np.bincount(strata, weights=g, minlength=S); n0 = np.bincount(strata, minlength=S) - n1
    s1 = np.bincount(strata, weights=y * g, minlength=S); s0 = np.bincount(strata, weights=y * (1 - g), minlength=S)
    q1 = np.bincount(strata, weights=y * y * g, minlength=S); q0 = np.bincount(strata, weights=y * y * (1 - g), minlength=S)
    ok = (n1 >= 1) & (n0 >= 1)
    m1 = s1[ok] / n1[ok]; m0 = s0[ok] / n0[ok]
    v1 = np.maximum(q1[ok] / n1[ok] - m1 ** 2, 0); v0 = np.maximum(q0[ok] / n0[ok] - m0 ** 2, 0)
    w = n1[ok]; d = float((w * (m1 - m0)).sum() / w.sum())
    # analytic SE: within-stratum variance of the difference, using pooled residual variance for strata with n = 1
    ss_within = float(((q1[ok] - n1[ok] * m1 ** 2) + (q0[ok] - n0[ok] * m0 ** 2)).sum())
    df_within = float((n1[ok] + n0[ok]).sum() - 2 * ok.sum())
    pooled = ss_within / max(df_within, 1.0)
    var_d = (w ** 2 * (pooled / n1[ok] + pooled / n0[ok])).sum() / w.sum() ** 2
    se = math.sqrt(var_d)
    # pooled within-stratum KS of demeaned T
    yd = y - (np.bincount(strata, weights=y, minlength=S) / np.bincount(strata, minlength=S))[strata]
    ks = stats.ks_2samp(yd[g == 1], yd[g == 0])
    out = dict(n_primes=int(g.sum()), n_composites=int((1 - g).sum()), n_strata_used=int(ok.sum()), n_strata=int(S), diff_steps=d, se_steps=se,
               ci95_steps=[d - 1.96 * se, d + 1.96 * se], diff_in_sd_units=d / float(Tv.std()), ci95_sd_units=[(d - 1.96 * se) / float(Tv.std()), (d + 1.96 * se) / float(Tv.std())],
               pooled_within_sd=math.sqrt(pooled), KS_D=float(ks.statistic), KS_p=float(ks.pvalue))
    out["diff_in_sd_units"] = d / float(Tarr.std()); out["ci95_sd_units"] = [(d - 1.96 * se) / float(Tarr.std()), (d + 1.96 * se) / float(Tarr.std())]
    print("  [%s] strata (residue x v_pi x %d norm bins): %d used; primes %d vs composites %d; prime - composite T = %+.3f steps (se %.3f, 95%% [%+.3f, %+.3f]) = %+.4f sd; within-stratum KS D %.4f p %.3f"
          % (label, nbins, ok.sum(), g.sum(), (1 - g).sum(), d, se, out["ci95_steps"][0], out["ci95_steps"][1], out["diff_in_sd_units"], ks.statistic, ks.pvalue), flush=True)
    return out
def all_strata(Tarr, tag):
    print(" rule %s: T mean %.2f sd %.2f range %d..%d" % (tag, Tarr.mean(), Tarr.std(), Tarr.min(), Tarr.max()))
    return dict(T_mean=float(Tarr.mean()), T_sd=float(Tarr.std()), T_max=int(Tarr.max()),
                full=strat_diff(np.ones(len(Tarr), bool), tag + " full", Tarr=Tarr), N_ge_2000=strat_diff(N >= 2000, tag + " N>=2000", Tarr=Tarr),
                inner_N_le_16875=strat_diff(N <= 16875, tag + " N<=16875 (mod 9)", nbins=10, Tarr=Tarr, lab=c9),
                outer_N_gt_16875=strat_diff(N > 16875, tag + " N>16875", Tarr=Tarr))
res["stratified_prime_minus_composite"] = dict(A1=all_strata(Tv, "A1 mu=2 rho=1"))
# independent rule A2: mu = 2 - w = (2, -1), rho = -w^2 = (1, 1)   [w^2 = -1 - w, so -w^2 = 1 + w]
step2 = make_rule((2, -1), (1, 1))
z = (1, 0); cyc2 = [z]
while True:
    z = step2(z)
    if z == (1, 0): break
    cyc2.append(z)
T2, _ = H.sweep_T(step2, cyc2, R)
Tv2 = np.array([T2[(int(x), int(y))] for x, y in zip(a, b)], dtype=float)
res["A2_cycle_len"] = len(cyc2)
res["stratified_prime_minus_composite"]["A2"] = all_strata(Tv2, "A2 mu=2-w rho=-w^2")
res["seconds"] = time.time() - t0
json.dump(res, open(os.path.join(OUT, "hex_fate_verify_framing.json"), "w"), indent=1)
print("wrote hex_fate_verify_framing.json  (%.0fs)" % res["seconds"])
