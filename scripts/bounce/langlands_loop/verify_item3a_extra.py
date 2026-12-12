"""Extra skeptical checks for the item 3(a) spike claim (verifier, 2026-10-03).

A. Convergence: are the 65536-grid coefficients c_m (m <= 2000) converged?  Compare with a G = 262144 grid.
B. Sign structure: a sum over divisors of positive tongue profiles gives c_m > 0 for all m; count negative
   c_m in the band for the saturated model (used) and the unsaturated sum.
C. Significance: label-permutation tests for the within-range 7-smooth/non-smooth and 2p/prime mean ratios,
   and for the band-wide running-median-detrended 7-smooth excess.
D. Where does the divisor-sum (unsaturated) prediction track the saturated c_m?  Pearson and Spearman
   correlations of |c_m| vs |c0_m| on sub-ranges; overlap of top-25 lists.
E. The agent's band statistics with the small-m end removed (m in [256,2000] and [512,2000]).
Reads item3_grid_65536.npz; writes verify_item3a_extra.json; prints a log.
"""
import os, sys, json, time, math
import numpy as np
import sympy
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from item3a_fourier import model_count_vec, fourier, KAPPA, R, E
from verify_item3a_spikes import detrend_running_median


def model_unsat(theta, kappa=KAPPA, R=R, E=E):
    theta = np.asarray(theta, dtype=float); tot = np.zeros_like(theta)
    for e in range(1, E + 1):
        x = e * theta; dd = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 6.0)
        small = dd < 1e-12; d2 = np.where(small, 1.0, dd)
        tot += np.where(small, R * R / (6.0 * e * e * kappa * kappa), (1.0 - np.exp(-R * R * d2 * d2 / (e * kappa * kappa))) / (6.0 * e * d2 * d2))
    return tot


def perm_test_ratio(vals, lab, nperm, rng):
    """observed mean(vals[lab])/mean(vals[~lab]) and two-sided permutation p-value (labels shuffled)."""
    obs = vals[lab].mean() / vals[~lab].mean()
    k = int(lab.sum()); cnt = 0
    for _ in range(nperm):
        idx = rng.permutation(len(vals)); s = np.zeros(len(vals), bool); s[idx[:k]] = True
        r = vals[s].mean() / vals[~s].mean()
        if abs(math.log(r)) >= abs(math.log(obs)): cnt += 1
    return float(obs), float((cnt + 1) / (nperm + 1))


def perm_test_diff(vals, lab, nperm, rng):
    obs = vals[lab].mean() - vals[~lab].mean()
    k = int(lab.sum()); cnt = 0
    for _ in range(nperm):
        idx = rng.permutation(len(vals)); s = np.zeros(len(vals), bool); s[idx[:k]] = True
        if abs(vals[s].mean() - vals[~s].mean()) >= abs(obs): cnt += 1
    return float(obs), float((cnt + 1) / (nperm + 1))


def main():
    out = {}
    rng = np.random.default_rng(11)
    g6 = np.load(os.path.join(HERE, "item3_grid_65536.npz")); a6 = g6["cm"].real; grid6 = g6["grid"]; cg6 = g6["cg"]
    band = np.arange(100, 2001)
    absc = np.abs(a6)

    # ---------------- A. convergence
    print("== A. convergence of c_m (65536 grid) against G = 262144 ==")
    G8 = 262144; grid8 = (np.arange(G8) + 0.5) / G8
    t0 = time.time(); cg8 = model_count_vec(grid8); cm8 = fourier(grid8, cg8).real
    print("  262144 grid computed in %.1f s; c_0 = %.6f (65536: %.6f); grid max %.3f (65536: %.3f)" % (time.time() - t0, cm8[0], a6[0], cg8.max(), cg6.max()))
    out["c0_262144"] = float(cm8[0]); out["c0_65536"] = float(a6[0])
    rel = np.abs(a6[1:2001] - cm8[1:2001]) / np.abs(cm8[1:2001])
    out["conv_m<=2000"] = dict(max_abs=float(np.max(np.abs(a6[1:2001] - cm8[1:2001]))), max_rel=float(rel.max()), median_rel=float(np.median(rel)), argmax_rel_m=int(np.argmax(rel) + 1))
    print("  m<=2000: max |c6-c8| = %.2e ; median rel %.2e ; max rel %.2e at m=%d (|c8|=%.2e)" % (out["conv_m<=2000"]["max_abs"], out["conv_m<=2000"]["median_rel"], out["conv_m<=2000"]["max_rel"], out["conv_m<=2000"]["argmax_rel_m"], abs(cm8[out["conv_m<=2000"]["argmax_rel_m"]])))
    for lo, hi in ((1, 99), (100, 255), (256, 511), (512, 1023), (1024, 2000)):
        seg = np.arange(lo, hi + 1); r = np.abs(a6[seg] - cm8[seg]) / np.abs(cm8[seg])
        print("    m in [%4d,%4d]: median rel %.2e, max rel %.2e ; frac rel > 1%%: %.3f" % (lo, hi, np.median(r), r.max(), (r > 0.01).mean()))
        out["conv_%d_%d" % (lo, hi)] = dict(median_rel=float(np.median(r)), max_rel=float(r.max()), frac_gt_1pct=float((r > 0.01).mean()))
    absc8 = np.abs(cm8)
    smooth = np.array([max(sympy.factorint(int(m))) <= 7 for m in band])
    isprime = np.array([sympy.isprime(int(m)) for m in band])
    is2p = np.array([(m % 2 == 0) and sympy.isprime(int(m // 2)) for m in band])
    d = np.array([int(sympy.divisor_count(int(m))) for m in band], dtype=float)
    print("  band stats on 262144 grid: all %.4f prime %.4f 2p %.4f 7-smooth %.4f ; 2|m ratio %.3f ; top-6 %s" % (
        absc8[band].mean(), absc8[band[isprime]].mean(), absc8[band[is2p]].mean(), absc8[band[smooth]].mean(),
        absc8[band[band % 2 == 0]].mean() / absc8[band[band % 2 != 0]].mean(), [int(x) for x in band[np.argsort(-absc8[band])[:6]]]))

    # ---------------- B. signs
    print("== B. sign structure in the band ==")
    t0 = time.time(); cg0 = model_unsat(grid6); cm0 = fourier(grid6, cg0).real
    out["frac_negative_saturated_band"] = float((a6[band] < 0).mean()); out["frac_negative_unsat_band"] = float((cm0[band] < 0).mean())
    out["frac_negative_saturated_1_99"] = float((a6[1:100] < 0).mean()); out["frac_negative_unsat_1_99"] = float((cm0[1:100] < 0).mean())
    print("  fraction of negative c_m: saturated model m in [100,2000] %.3f, m in [1,99] %.3f ; unsaturated sum %.3f / %.3f" % (
        out["frac_negative_saturated_band"], out["frac_negative_saturated_1_99"], out["frac_negative_unsat_band"], out["frac_negative_unsat_1_99"]))
    print("  min unsaturated c0_m over m<=2000: %.3e at m=%d" % (cm0[1:2001].min(), np.argmin(cm0[1:2001]) + 1))
    twop = [m for m in range(100, 171) if m % 2 == 0 and sympy.isprime(m // 2)]
    print("  saturated c_m at m = 2p in [100,170]: " + " ".join("%d:%+.2f" % (m, a6[m]) for m in twop))
    print("  unsaturated c0_m at the same m:      " + " ".join("%d:%+.2f" % (m, cm0[m]) for m in twop))
    out["c_2p_100_170"] = {int(m): [float(a6[m]), float(cm0[m])] for m in twop}
    top6 = [120, 105, 108, 100, 112, 126]
    print("  saturated / unsaturated at the headline spikes: " + " ".join("%d:%+.2f/%+.2f" % (m, a6[m], cm0[m]) for m in top6))
    corr_fun = cg6 - cg0; ccm = fourier(grid6, corr_fun).real
    print("  saturation correction c - c0: grid min %.1f (at theta6=%.4f), mean %.2f ; |corr_m| m=1..12: %s" % (corr_fun.min(), grid6[np.argmin(corr_fun)], corr_fun.mean(), " ".join("%.1f" % abs(ccm[m]) for m in range(1, 13))))
    print("  |correction_m| / |c_m| (65536) dyadic means: " + " ".join("[%d,%d]:%.2f" % (lo, min(2 * lo - 1, 2000), np.abs(ccm[lo:min(2 * lo, 2001)]).mean() / absc[lo:min(2 * lo, 2001)].mean()) for lo in (64, 128, 256, 512, 1024)))

    # ---------------- C. permutation tests
    print("== C. permutation tests (20000 label shuffles) ==")
    NP = 20000
    out["perm"] = {}
    for lo, hi in ((100, 127), (128, 255), (100, 255), (256, 511), (512, 2000)):
        seg = (band >= lo) & (band <= hi); v = absc[band[seg]]
        r_s, p_s = perm_test_ratio(v, smooth[seg], NP, rng)
        pr = isprime[seg] | is2p[seg]; v2 = absc[band[seg]][pr]; lab2 = is2p[seg][pr]
        r_2, p_2 = perm_test_ratio(v2, lab2, NP, rng)
        ev = (band[seg] % 2 == 0)
        r_e, p_e = perm_test_ratio(v, ev, NP, rng)
        out["perm"]["%d-%d" % (lo, hi)] = dict(smooth_ratio=r_s, smooth_p=p_s, n_smooth=int(smooth[seg].sum()), p2_over_prime=r_2, p2_p=p_2, n_2p=int(lab2.sum()), n_prime=int((~lab2).sum()), even_ratio=r_e, even_p=p_e)
        print("  [%4d,%4d] 7-smooth/non mean ratio %.2f (p=%.4f, n=%d) ; 2p/prime %.2f (p=%.4f, n=%d/%d) ; even/odd %.2f (p=%.4f)" % (lo, hi, r_s, p_s, smooth[seg].sum(), r_2, p_2, lab2.sum(), (~lab2).sum(), r_e, p_e))
    logy = np.log(absc[band]); rr = detrend_running_median(logy, band, half=50)
    dsm, psm = perm_test_diff(rr, smooth, NP, rng)
    out["perm"]["band_detrended_smooth_excess"] = dict(diff=dsm, factor=float(math.exp(dsm)), p=psm)
    print("  band-wide running-median residual: 7-smooth - rest = %+.3f (factor %.2f), p = %.4f" % (dsm, math.exp(dsm), psm))
    for q in (2, 3, 4, 6, 12):
        dq, pq = perm_test_diff(rr, band % q == 0, NP, rng)
        out["perm"]["band_detrended_q%d" % q] = dict(diff=dq, p=pq)
        print("  band-wide residual: %2d|m - rest = %+.3f (factor %.2f), p = %.4f" % (q, dq, math.exp(dq), pq))
    hi_seg = band >= 256; rr_hi = rr[hi_seg]
    dsm2, psm2 = perm_test_diff(rr_hi, smooth[hi_seg], NP, rng)
    sel = isprime[hi_seg] | is2p[hi_seg]
    d2p, p2p = perm_test_diff(rr_hi[sel], is2p[hi_seg][sel], NP, rng)
    de, pe = perm_test_diff(rr_hi, band[hi_seg] % 2 == 0, NP, rng)
    out["perm"]["m>=256_detrended"] = dict(smooth_diff=dsm2, smooth_p=psm2, p2_minus_prime=d2p, p2_p=p2p, even_diff=de, even_p=pe)
    print("  m >= 256 residual: 7-smooth - rest %+.3f (p=%.3f) ; 2p - prime %+.3f (p=%.3f) ; even - odd %+.3f (p=%.3f)" % (dsm2, psm2, d2p, p2p, de, pe))

    # ---------------- D. divisor-sum prediction vs saturated, by range
    print("== D. |c_m| (saturated) vs |c0_m| (unsaturated divisor sum) ==")
    out["sat_vs_unsat"] = {}
    for lo, hi in ((1, 30), (31, 99), (100, 130), (100, 255), (256, 511), (512, 2000)):
        seg = np.arange(lo, hi + 1)
        pe_ = float(np.corrcoef(a6[seg], cm0[seg])[0, 1]); sp = float(spearmanr(np.abs(a6[seg]), np.abs(cm0[seg])).correlation)
        lpe = float(np.corrcoef(np.log(np.abs(a6[seg])), np.log(np.abs(cm0[seg])))[0, 1])
        out["sat_vs_unsat"]["%d-%d" % (lo, hi)] = dict(pearson_signed=pe_, spearman_abs=sp, pearson_log_abs=lpe, mean_ratio=float(np.abs(a6[seg]).mean() / np.abs(cm0[seg]).mean()))
        print("  m in [%4d,%4d]: Pearson(c, c0) %.3f ; Spearman(|c|,|c0|) %.3f ; corr(log|c|, log|c0|) %.3f ; mean|c|/mean|c0| %.3f" % (lo, hi, pe_, sp, lpe, out["sat_vs_unsat"]["%d-%d" % (lo, hi)]["mean_ratio"]))
    top_sat = set(int(x) for x in band[np.argsort(-absc[band])[:25]]); top_un = set(int(x) for x in band[np.argsort(-np.abs(cm0[band]))[:25]])
    out["top25_overlap"] = len(top_sat & top_un)
    print("  overlap of top-25 |c_m| (saturated) and top-25 |c0_m| (unsaturated) in the band: %d / 25 ; saturated-only: %s" % (len(top_sat & top_un), sorted(top_sat - top_un)))
    r0 = detrend_running_median(np.log(np.abs(cm0[band])), band, half=50)
    print("  corr of running-median residuals (saturated vs unsaturated): band %.3f ; m<256 %.3f ; m>=256 %.3f" % (np.corrcoef(rr, r0)[0, 1], np.corrcoef(rr[band < 256], r0[band < 256])[0, 1], np.corrcoef(rr[band >= 256], r0[band >= 256])[0, 1]))
    out["resid_corr_sat_unsat"] = [float(np.corrcoef(rr, r0)[0, 1]), float(np.corrcoef(rr[band < 256], r0[band < 256])[0, 1]), float(np.corrcoef(rr[band >= 256], r0[band >= 256])[0, 1])]

    # ---------------- E. agent's statistics without the small-m end
    print("== E. agent's band statistics restricted to m >= 256 and m >= 512 (65536 saturated) ==")
    out["restricted"] = {}
    for lo in (100, 256, 512):
        seg = band >= lo; b = band[seg]
        sm = smooth[seg]; pr = isprime[seg]; tp = is2p[seg]
        row = dict(all=float(absc[b].mean()), prime=float(absc[b[pr]].mean()), p2=float(absc[b[tp]].mean()), smooth7=float(absc[b[sm]].mean()), n_smooth=int(sm.sum()))
        for q in (2, 3, 4, 5, 6, 12): row["ratio_q%d" % q] = float(absc[b[b % q == 0]].mean() / absc[b[b % q != 0]].mean())
        row["corr_logabsc_logd"] = float(np.corrcoef(np.log(d[seg]), np.log(absc[b]))[0, 1])
        A = np.vstack([np.log(b.astype(float)), np.ones(len(b))]).T
        res = np.log(absc[b]) - A @ np.linalg.lstsq(A, np.log(absc[b]), rcond=None)[0]
        resd = np.log(d[seg]) - A @ np.linalg.lstsq(A, np.log(d[seg]), rcond=None)[0]
        row["partial_corr_logd_given_logm"] = float(np.corrcoef(res, resd)[0, 1])
        out["restricted"]["m>=%d" % lo] = row
        print("  m >= %4d: all %.4f prime %.4f 2p %.4f 7-smooth %.4f (n=%d) ; smooth/all %.2f ; 2p/prime %.2f ; ratios 2:%.2f 3:%.2f 4:%.2f 5:%.2f 6:%.2f 12:%.2f ; corr(log|c|,log d) %+.3f ; partial|log m %+.3f" % (
            lo, row["all"], row["prime"], row["p2"], row["smooth7"], row["n_smooth"], row["smooth7"] / row["all"], row["p2"] / row["prime"], row["ratio_q2"], row["ratio_q3"], row["ratio_q4"], row["ratio_q5"], row["ratio_q6"], row["ratio_q12"], row["corr_logabsc_logd"], row["partial_corr_logd_given_logm"]))

    with open(os.path.join(HERE, "verify_item3a_extra.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote verify_item3a_extra.json")


if __name__ == "__main__":
    main()
