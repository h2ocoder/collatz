"""Skeptical re-check of the item 3(a) claim on the spike structure of |c_m|.

Claim under test (build agent 'dirichlet-series'):
  spikes of |c_m| sit at multiples of small tongue denominators (smooth m), consistent with
  c_m = sum_{e|m} fhat_e(m/e); divisor count per se is not the driver
  (evidence on m in [100,2000] from the 4096-grid coefficients: 7-smooth mean 0.134 vs all 0.033,
   prime 0.025, 2p 0.061; q|m ratios; top spikes 120,105,108,100,112,126; corr(log|c_m|,log d(m)) = -0.07).

Checks here:
  1. aliasing: redo every band statistic with the 65536-grid coefficients (alias partner 65536-m);
  2. decay confound: the 7-smooth numbers and the 'top spikes' sit at the small-m end of the band where
     |c_m| ~ m^-2 is largest anyway; redo with (a) a running-median detrend of log|c_m|, (b) a global
     power-law detrend, (c) within-dyad comparisons, (d) partial correlations given log m;
  3. divisor-sum structure: build the UNSATURATED model c0(theta) = sum_e g_e(e theta) (used = 0), compute
     ghat_e(k) by 1-D FFTs, and check c0_m == sum_{e|m} ghat_e(m/e) to roundoff; then measure how much the
     saturation factor (which couples the e-terms) changes c_m, i.e. how exact 'consistent with the
     structure' is for the model actually used;
  4. what predicts the detrended |c_m|: log d(m), number of small divisors D_K(m), the incoherent divisor
     sum A_m = sum_{e|m} |ghat_e(m/e)|, and the unsaturated prediction itself.
Reads item3_grid_4096.npz / item3_grid_65536.npz written by item3a_fourier.py; writes nothing but a log
(stdout) and verify_item3a_spikes.json.
"""
import os, sys, json, math, time
import numpy as np
import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from item3a_fourier import model_count_vec, fourier, KAPPA, R, E

G6 = 65536


def detrend_running_median(logy, m, half=50):
    out = np.empty_like(logy)
    for i in range(len(m)):
        lo = max(0, i - half); hi = min(len(m), i + half + 1)
        out[i] = logy[i] - np.median(logy[lo:hi])
    return out


def partial_corr(x, y, z):
    """corr(x, y | z) with z a single control variable (all 1-D)."""
    A = np.vstack([z, np.ones_like(z)]).T
    rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
    ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    return float(np.corrcoef(rx, ry)[0, 1])


def band_stats(absc, band, label, out):
    """Reproduce the build agent's statistics for one coefficient set."""
    isprime = np.array([sympy.isprime(int(m)) for m in band])
    is2p = np.array([(m % 2 == 0) and sympy.isprime(int(m // 2)) for m in band])
    smooth = np.array([max(sympy.factorint(int(m))) <= 7 for m in band])
    d = np.array([int(sympy.divisor_count(int(m))) for m in band], dtype=float)
    r = dict(all=float(absc[band].mean()), prime=float(absc[band[isprime]].mean()), p2=float(absc[band[is2p]].mean()),
             smooth7=float(absc[band[smooth]].mean()), n_smooth=int(smooth.sum()),
             corr_logabsc_logd=float(np.corrcoef(np.log(d), np.log(absc[band]))[0, 1]))
    for q in (2, 3, 4, 5, 6, 12):
        sel = band[band % q == 0]; nsel = band[band % q != 0]
        r["ratio_q%d" % q] = float(absc[sel].mean() / absc[nsel].mean())
    top = band[np.argsort(-absc[band])[:12]]
    r["top12"] = [int(x) for x in top]
    out[label] = r
    print("  [%s] mean|c_m|: all %.4f  prime %.4f  2p %.4f  7-smooth %.4f (n=%d) ; corr(log|c|,log d) %.3f" % (
        label, r["all"], r["prime"], r["p2"], r["smooth7"], r["n_smooth"], r["corr_logabsc_logd"]))
    print("  [%s] ratios q|m vs not: " % label + "  ".join("%d:%.2f" % (q, r["ratio_q%d" % q]) for q in (2, 3, 4, 5, 6, 12)))
    print("  [%s] top-12 |c_m|: %s" % (label, r["top12"]))
    return isprime, is2p, smooth, d


def main():
    out = {}
    g4 = np.load(os.path.join(HERE, "item3_grid_4096.npz")); g6 = np.load(os.path.join(HERE, "item3_grid_65536.npz"))
    a4 = g4["cm"].real; a6 = g6["cm"].real; grid6 = g6["grid"]; cg6 = g6["cg"]
    band = np.arange(100, 2001)

    # ------------------------------------------------------------------ 1. aliasing
    print("== 1. aliasing: alias partner of m on the 4096 grid is 4096-m (and 4096+m, ...) ==")
    alias = np.abs(a6[4096 - band]) + np.abs(a6[4096 + band])
    print("  mean |c_{4096-m}|+|c_{4096+m}| over the band = %.2e vs mean |c_m| %.2e (ratio %.3f)" % (alias.mean(), np.abs(a6[band]).mean(), alias.mean() / np.abs(a6[band]).mean()))
    for lo, hi in ((100, 255), (256, 511), (512, 1023), (1024, 2000)):
        seg = np.arange(lo, hi + 1)
        rel = np.abs(a4[seg] - a6[seg]) / np.abs(a6[seg])
        print("  m in [%4d,%4d]: median rel |c4-c6|/|c6| = %.3f ; mean |c6| %.2e ; mean |c4| %.2e" % (lo, hi, np.median(rel), np.abs(a6[seg]).mean(), np.abs(a4[seg]).mean()))
    out["alias_partner_mean_over_mean_abs"] = float(alias.mean() / np.abs(a6[band]).mean())
    print("  reproduce the agent's band statistics with both coefficient sets:")
    band_stats(np.abs(a4), band, "4096 (agent)", out)
    isprime, is2p, smooth, d = band_stats(np.abs(a6), band, "65536", out)
    absc = np.abs(a6)

    # ------------------------------------------------------------------ 2. decay confound
    print("== 2. decay confound ==")
    print("  mean m: all band %.0f ; 7-smooth %.0f ; prime %.0f ; 2p %.0f ; 2|m %.0f" % (band.mean(), band[smooth].mean(), band[isprime].mean(), band[is2p].mean(), band[band % 2 == 0].mean()))
    frac_lo = smooth[band <= 255].mean(); frac_hi = smooth[band >= 1024].mean()
    print("  7-smooth density: m<=255 %.3f ; m>=1024 %.3f" % (frac_lo, frac_hi))
    out["smooth_density_lo_hi"] = [float(frac_lo), float(frac_hi)]
    logy = np.log(absc[band]); logm = np.log(band.astype(float))
    # (a) running-median detrend; (b) power-law detrend
    r_run = detrend_running_median(logy, band, half=50)
    A = np.vstack([logm, np.ones_like(logm)]).T; coef = np.linalg.lstsq(A, logy, rcond=None)[0]
    r_pow = logy - A @ coef
    print("  global fit log|c_m| = %.2f %+.3f log m over the band" % (coef[1], coef[0]))
    out["powerlaw_fit"] = dict(slope=float(coef[0]), intercept=float(coef[1]))
    for tag, rr in (("running-median", r_run), ("power-law", r_pow)):
        res = {}
        res["smooth7_minus_rest_median"] = float(np.median(rr[smooth]) - np.median(rr[~smooth]))
        res["smooth7_minus_rest_mean"] = float(rr[smooth].mean() - rr[~smooth].mean())
        res["prime_minus_rest_mean"] = float(rr[isprime].mean() - rr[~isprime].mean())
        res["p2_minus_prime_mean"] = float(rr[is2p].mean() - rr[isprime].mean())
        res["corr_r_logd"] = float(np.corrcoef(rr, np.log(d))[0, 1])
        for q in (2, 3, 4, 5, 6, 12):
            res["diff_q%d" % q] = float(rr[band % q == 0].mean() - rr[band % q != 0].mean())
        top = band[np.argsort(-rr)[:25]]
        res["top25_detrended"] = [(int(m), str(sympy.factorint(int(m))), float(math.exp(rr[m - 100]))) for m in top]
        # fraction of top-decile that is 7-smooth vs base rate
        thr = np.quantile(rr, 0.9); res["frac_smooth_in_top_decile"] = float(smooth[rr >= thr].mean()); res["base_rate_smooth"] = float(smooth.mean())
        thr5 = np.quantile(rr, 0.95); res["frac_smooth_in_top5pct"] = float(smooth[rr >= thr5].mean())
        out["detrended_" + tag] = res
        print("  [%s detrend] 7-smooth - rest: mean %+.3f (factor %.2f), median %+.3f ; prime - rest %+.3f ; 2p - prime %+.3f (factor %.2f)" % (
            tag, res["smooth7_minus_rest_mean"], math.exp(res["smooth7_minus_rest_mean"]), res["smooth7_minus_rest_median"], res["prime_minus_rest_mean"], res["p2_minus_prime_mean"], math.exp(res["p2_minus_prime_mean"])))
        print("  [%s detrend] corr(residual, log d(m)) = %+.3f ; q|m mean log-excess: %s" % (tag, res["corr_r_logd"], "  ".join("%d:%+.2f" % (q, res["diff_q%d" % q]) for q in (2, 3, 4, 5, 6, 12))))
        print("  [%s detrend] 7-smooth share: top decile %.2f, top 5%% %.2f, base rate %.3f" % (tag, res["frac_smooth_in_top_decile"], res["frac_smooth_in_top5pct"], res["base_rate_smooth"]))
        print("  [%s detrend] top-25 m by detrended |c_m| (factor above local trend):" % tag)
        for m, f, fac in res["top25_detrended"]: print("      m=%5d  x%6.1f  %s" % (m, fac, f))
    # (c) within-dyad comparisons of raw |c_m|
    print("  within-dyad: 7-smooth vs non-smooth (raw |c_m| from 65536 grid)")
    out["within_dyad"] = []
    for lo, hi in ((100, 127), (128, 255), (256, 511), (512, 1023), (1024, 2000)):
        seg = (band >= lo) & (band <= hi)
        s = smooth & seg; ns = (~smooth) & seg
        row = (lo, hi, int(s.sum()), float(absc[band[s]].mean() / absc[band[ns]].mean()), float(np.median(absc[band[s]]) / np.median(absc[band[ns]])),
               float(absc[band[isprime & seg]].mean()), float(absc[band[is2p & seg]].mean()) if (is2p & seg).any() else float("nan"))
        out["within_dyad"].append(row)
        print("    [%4d,%4d] n_smooth=%2d  mean ratio smooth/non %.2f  median ratio %.2f ; mean prime %.2e  mean 2p %.2e (2p/prime %.2f)" % (row[0], row[1], row[2], row[3], row[4], row[5], row[6], row[6] / row[5]))
    # (d) partial correlation with log d(m) given log m
    pc = partial_corr(logy, np.log(d), logm)
    out["partial_corr_logabsc_logd_given_logm"] = pc
    print("  partial corr(log|c_m|, log d(m) | log m) = %+.3f  (agent's raw corr %+.3f)" % (pc, out["65536"]["corr_logabsc_logd"]))

    # ------------------------------------------------------------------ 3. divisor-sum structure
    print("== 3. divisor-sum structure: unsaturated model c0(theta) = sum_e g_e(e theta) ==")
    # unsaturated model on the 65536 grid
    def model_unsat(theta, kappa=KAPPA, R=R, E=E):
        theta = np.asarray(theta, dtype=float); tot = np.zeros_like(theta)
        for e in range(1, E + 1):
            x = e * theta; dd = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 6.0)
            small = dd < 1e-12; d2 = np.where(small, 1.0, dd)
            tot += np.where(small, R * R / (6.0 * e * e * kappa * kappa), (1.0 - np.exp(-R * R * d2 * d2 / (e * kappa * kappa))) / (6.0 * e * d2 * d2))
        return tot
    t0 = time.time(); cg0 = model_unsat(grid6); cm0 = fourier(grid6, cg0).real
    print("  unsaturated grid in %.1f s: c0 range [%.1f, %.1f], c0_0 = %.3f (saturated c_0 = %.3f) ; max|Im| %.1e" % (time.time() - t0, cg0.min(), cg0.max(), cm0[0], a6[0], np.max(np.abs(fourier(grid6, cg0).imag))))
    # ghat_e(k) by 1-D FFT in x = e theta mod 1 on the same half-offset grid
    MM = 2000
    xg = (np.arange(G6) + 0.5) / G6
    dx = 2.0 * np.sin(np.pi * np.abs(xg - np.round(xg)) / 6.0)
    ghat = np.zeros((MM + 1, MM + 1))      # ghat[e, k] for e, k <= MM
    t0 = time.time()
    for e in range(1, MM + 1):
        ge = (1.0 - np.exp(-R * R * dx * dx / (e * KAPPA * KAPPA))) / (6.0 * e * dx * dx)
        F = fourier(xg, ge).real
        ghat[e, :MM + 1] = F[:MM + 1]
    print("  ghat_e(k) for e,k <= %d in %.1f s" % (MM, time.time() - t0))
    pred0 = np.zeros(MM + 1)
    for m in range(1, MM + 1):
        for e in sympy.divisors(m):
            pred0[m] += ghat[e, m // e]
    err = pred0[1:] - cm0[1:MM + 1]
    out["divisor_sum_identity_unsat"] = dict(max_abs_err=float(np.max(np.abs(err))), max_rel_err=float(np.max(np.abs(err) / np.abs(cm0[1:MM + 1]))), rms_err=float(np.sqrt(np.mean(err ** 2))))
    print("  identity c0_m = sum_{e|m} ghat_e(m/e), m<=%d: max |err| %.2e, rms %.2e, max rel %.2e  (established for the UNSATURATED model)" % (MM, out["divisor_sum_identity_unsat"]["max_abs_err"], out["divisor_sum_identity_unsat"]["rms_err"], out["divisor_sum_identity_unsat"]["max_rel_err"]))
    # how much does saturation change c_m?
    sat_minus_unsat = a6[:MM + 1] - cm0[:MM + 1]
    print("  saturated vs unsaturated: c_0 %.2f vs %.2f ; grid sup |c - c0| = %.1f at theta6 = %.4f ; mean |c - c0| %.2f" % (a6[0], cm0[0], np.max(np.abs(cg6 - cg0)), grid6[np.argmax(np.abs(cg6 - cg0))], np.mean(np.abs(cg6 - cg0))))
    out["saturation_effect"] = {}
    for lo, hi in ((1, 12), (13, 63), (64, 127), (128, 255), (256, 511), (512, 1023), (1024, 2000)):
        seg = np.arange(lo, hi + 1)
        rel = np.abs(sat_minus_unsat[seg]) / np.abs(cm0[seg])
        corr = float(np.corrcoef(a6[seg], cm0[seg])[0, 1]) if len(seg) > 2 else float("nan")
        ratio = float(np.abs(a6[seg]).mean() / np.abs(cm0[seg]).mean())
        out["saturation_effect"]["%d-%d" % (lo, hi)] = dict(median_rel_diff=float(np.median(rel)), corr_signed=corr, mean_abs_ratio=ratio)
        print("    m in [%4d,%4d]: median |c_m - c0_m|/|c0_m| = %.3f ; corr(c_m, c0_m) = %.3f ; mean|c_m|/mean|c0_m| = %.3f" % (lo, hi, np.median(rel), corr, ratio))
    # redo the headline statistics for the unsaturated model: same spike structure?
    print("  unsaturated-model band statistics (same code path as the agent's):")
    band_stats(np.abs(cm0), band, "unsat 65536", out)
    logy0 = np.log(np.abs(cm0[band])); r0 = detrend_running_median(logy0, band, half=50)
    print("  [unsat, running-median detrend] 7-smooth - rest %+.3f ; 2p - prime %+.3f ; corr(res, log d) %+.3f ; top-12: %s" % (
        r0[smooth].mean() - r0[~smooth].mean(), r0[is2p].mean() - r0[isprime].mean(), np.corrcoef(r0, np.log(d))[0, 1], [int(x) for x in band[np.argsort(-r0)[:12]]]))
    # how concentrated is ghat_e(k) in k?  effective k-cutoff per e (first k where |ghat_e(k)| < 1% of |ghat_e(1)|)
    kc = []
    for e in (1, 2, 3, 4, 6, 10, 20, 50, 100, 200, 500, 1000):
        row = np.abs(ghat[e, 1:]); thr = 0.01 * row[0]; idx = np.where(row < thr)[0]
        kc.append((e, int(idx[0] + 1) if len(idx) else None, float(ghat[e, 0]), float(ghat[e, 1])))
    out["ghat_k_cutoff"] = kc
    print("  ghat_e: (e, first k with |ghat_e(k)| < 1%% of |ghat_e(1)|, ghat_e(0), ghat_e(1)): " + " ".join("(%d,%s,%.2f,%.3f)" % t for t in kc))

    # ------------------------------------------------------------------ 4. what predicts the detrended |c_m|
    print("== 4. predictors of |c_m| on the band (65536 saturated coefficients) ==")
    A_m = np.array([sum(abs(ghat[e, m // e]) for e in sympy.divisors(m)) for m in band])
    preds = {"log d(m)": np.log(d), "log A_m (incoherent divisor sum)": np.log(A_m), "log |c0_m| (unsaturated prediction)": np.log(np.abs(cm0[band]))}
    for K in (3, 6, 12, 30):
        DK = np.array([sum(1 for k in sympy.divisors(int(m)) if k <= K) for m in band], dtype=float)
        preds["log D_%d(m) = #divisors <= %d" % (K, K)] = np.log(DK)
    out["predictors"] = {}
    for name, x in preds.items():
        raw = float(np.corrcoef(x, logy)[0, 1]); pc = partial_corr(logy, x, logm); rr = float(np.corrcoef(x, r_run)[0, 1])
        out["predictors"][name] = dict(raw=raw, partial_given_logm=pc, vs_running_median_residual=rr)
        print("  %-42s raw corr %+.3f ; partial | log m %+.3f ; vs running-median residual %+.3f" % (name, raw, pc, rr))
    # within the band, how many divisor terms actually matter?  share of |c0_m| explained by the largest single term
    share = []
    for m in band:
        terms = np.array([ghat[e, m // e] for e in sympy.divisors(int(m))])
        share.append(np.max(np.abs(terms)) / (np.sum(np.abs(terms)) + 1e-300))
    share = np.array(share)
    out["largest_term_share"] = dict(median=float(np.median(share)), prime=float(np.median(share[isprime])), smooth=float(np.median(share[smooth])))
    print("  share of sum_{e|m}|ghat_e(m/e)| carried by the largest term: median %.2f (prime m %.2f, 7-smooth %.2f)" % (out["largest_term_share"]["median"], out["largest_term_share"]["prime"], out["largest_term_share"]["smooth"]))
    # which (e, k) pairs dominate for the headline spikes
    for m in (120, 105, 108, 100, 112, 126, 125, 127, 106):
        terms = sorted(((abs(ghat[e, m // e]), e, m // e, ghat[e, m // e]) for e in sympy.divisors(m)), reverse=True)[:4]
        print("    m=%4d: c_m %+.3f  c0_m %+.3f  d(m)=%2d  top terms (e,k,ghat): %s" % (m, a6[m], cm0[m], sympy.divisor_count(m), "  ".join("(%d,%d,%+.3f)" % (e, k, v) for _, e, k, v in terms)))

    with open(os.path.join(HERE, "verify_item3a_spikes.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote verify_item3a_spikes.json")


if __name__ == "__main__":
    main()
