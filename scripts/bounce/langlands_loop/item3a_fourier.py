"""Item 3(a): Fourier coefficients of the tongue-model cycle count c(theta6).

c(theta6) = hecke_bias.model_count (kappa = 0.372, R = 60, E = 3000, with exclusion/saturation),
reproduced here in vectorised form and checked against the scalar original and against the
cached grid scripts/bounce/hex_model_grid.npz.

Grid G = 4096 at theta_k = (k + 1/2)/G (the task's grid) and a control grid G = 65536.
Fourier coefficients  c_m = (1/G) sum_k c(theta_k) e^{-2 pi i m theta_k}  (with the half-cell
phase included, so c_m is real for the even function c).

Measured: |c_m| for m <= 2000 (and to 32767 on the control grid), dyadic-bin means and
upper envelope, log-log slopes, spike structure (which m carry large |c_m|), partial sums
S(M) = sum_{m<=M} |c_m| and their increments per dyad, total variation / Lipschitz constant of
the grid function, and the pointwise error of the truncated Fourier series at the 141,448
cached prime angles.

Writes item3_grid_4096.npz, item3_grid_65536.npz, item3_prime_counts.npz, item3a_results.json.
"""
import os, sys, json, math, time
import numpy as np
import sympy

HERE = os.path.dirname(os.path.abspath(__file__))
BOUNCE = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(os.path.dirname(BOUNCE), "eisenstein_rules"))
import hecke_bias  # scalar model_count, KAPPA = 0.372, R = 60

KAPPA, R, E = 0.372, 60, 3000


def model_count_vec(theta, kappa=KAPPA, R=R, E=E):
    """Vectorised copy of hecke_bias.model_count (same order of operations)."""
    theta = np.asarray(theta, dtype=float)
    tot = np.zeros_like(theta)
    used = np.zeros_like(theta)
    NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * theta
        d = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 6.0)
        small = d < 1e-12
        dd = np.where(small, 1.0, d)
        raw = np.where(small, R * R / (6.0 * e * e * kappa * kappa),
                       (1.0 - np.exp(-R * R * dd * dd / (e * kappa * kappa))) / (6.0 * e * dd * dd))
        raw = raw * np.maximum(0.0, 1.0 - used)
        used = np.minimum(1.0, used + 6.0 * e * raw / NWIN)
        tot += raw
    return tot


def fourier(grid, cg):
    """c_m = (1/G) sum_k c(theta_k) e^{-2 pi i m theta_k}, m = 0..G-1 (m >= G/2 alias to negative)."""
    G = len(grid)
    F = np.fft.fft(cg) / G                      # (1/G) sum_k c_k e^{-2 pi i m k/G}
    m = np.arange(G)
    phase = np.exp(-2j * np.pi * m * grid[0])   # grid_k = k/G + grid_0
    return F * phase


def grid_and_coeffs(G, cache):
    if os.path.exists(cache):
        d = np.load(cache)
        return d["grid"], d["cg"], d["cm"]
    grid = (np.arange(G) + 0.5) / G
    t0 = time.time()
    cg = model_count_vec(grid)
    cm = fourier(grid, cg)
    np.savez(cache, grid=grid, cg=cg, cm=cm)
    print("  computed grid G=%d in %.1f s" % (G, time.time() - t0))
    return grid, cg, cm


def dyadic_stats(absc, mmax):
    rows = []
    lo = 1
    while lo <= mmax:
        hi = min(2 * lo - 1, mmax)
        seg = absc[lo:hi + 1]
        rows.append((lo, hi, float(seg.mean()), float(np.median(seg)), float(seg.max()), float(seg.min())))
        lo *= 2
    return rows


def loglog_slope(m, y):
    x = np.log(m); z = np.log(y)
    A = np.vstack([x, np.ones_like(x)]).T
    sl, ic = np.linalg.lstsq(A, z, rcond=None)[0]
    return float(sl), float(ic)


def main():
    out = {}
    print("== model check ==")
    # 1. vectorised model vs scalar original on random angles
    rng = np.random.default_rng(3)
    test = np.concatenate([rng.random(200), [0.0, 0.5, 1 / 3, 2 / 3, 0.25, 0.2, 0.4902, 0.6678, 1e-4, 0.01]])
    vec = model_count_vec(test)
    sca = np.array([hecke_bias.model_count(float(t)) for t in test])
    out["vec_vs_scalar_max_abs_diff"] = float(np.max(np.abs(vec - sca)))
    print("  vectorised vs scalar model_count: max |diff| = %.3e over %d angles" % (out["vec_vs_scalar_max_abs_diff"], len(test)))

    # 2. grids
    print("== grids ==")
    grid4, cg4, cm4 = grid_and_coeffs(4096, os.path.join(HERE, "item3_grid_4096.npz"))
    grid6, cg6, cm6 = grid_and_coeffs(65536, os.path.join(HERE, "item3_grid_65536.npz"))
    old = np.load(os.path.join(BOUNCE, "hex_model_grid.npz"))
    out["grid4096_vs_hex_model_grid_max_abs_diff"] = float(np.max(np.abs(cg4 - old["cg"])))
    out["old_chat_phase_note"] = ("old cache chat = fft/G without the half-cell phase; |chat| identical, "
                                  "max | |chat|-|c_m| | = %.3e" % float(np.max(np.abs(np.abs(old["chat"]) - np.abs(cm4)))))
    print("  G=4096 grid vs scripts/bounce/hex_model_grid.npz: max |diff| = %.3e" % out["grid4096_vs_hex_model_grid_max_abs_diff"])
    print("  " + out["old_chat_phase_note"])
    out["c_max"] = float(cg4.max()); out["c_min"] = float(cg4.min()); out["c_argmax"] = float(grid4[np.argmax(cg4)])
    out["c0"] = float(cm4[0].real)
    out["c0_65536"] = float(cm6[0].real)
    print("  c range on grid: [%.2f, %.2f], max at theta6 = %.5f ; c_0 = %.4f (4096) %.4f (65536)" % (cg4.min(), cg4.max(), out["c_argmax"], out["c0"], out["c0_65536"]))
    # evenness => c_m real; Nyquist coefficient vanishes on the half-offset grid
    out["max_imag_cm_4096"] = float(np.max(np.abs(cm4.imag)))
    out["max_imag_cm_65536"] = float(np.max(np.abs(cm6.imag)))
    out["nyquist_c2048"] = float(abs(cm4[2048]))
    print("  max |Im c_m|: %.2e (4096), %.2e (65536); |c_{2048}| = %.2e (Nyquist, should vanish for an even function on the half-offset grid)" % (out["max_imag_cm_4096"], out["max_imag_cm_65536"], out["nyquist_c2048"]))
    # interpolant reproduces the grid exactly?
    a4 = cm4.real
    # evaluate S_{2047} c on a few grid points directly
    idx = np.array([0, 1, 7, 100, 2047, 2048, 4095])
    mm = np.arange(1, 2048)
    S = a4[0] + 2 * (a4[1:2048][None, :] * np.cos(2 * np.pi * mm[None, :] * grid4[idx][:, None])).sum(1)
    out["interpolant_reproduces_grid_max_abs_err"] = float(np.max(np.abs(S - cg4[idx])))
    print("  trig interpolant (|m|<=2047) at grid points: max |err| = %.2e" % out["interpolant_reproduces_grid_max_abs_err"])
    # agreement of c_m between the two grids for m <= 2000 (aliasing check)
    diff = np.abs(cm4.real[:2001] - cm6.real[:2001])
    out["cm_4096_vs_65536_max_abs_diff_m<=2000"] = float(diff.max())
    out["cm_4096_vs_65536_max_rel_diff_m<=2000"] = float(np.max(diff[1:] / np.abs(cm6.real[1:2001])))
    print("  c_m (4096) vs c_m (65536), m<=2000: max |diff| = %.3e, max rel diff = %.3e" % (out["cm_4096_vs_65536_max_abs_diff_m<=2000"], out["cm_4096_vs_65536_max_rel_diff_m<=2000"]))

    # regularity of the grid function
    for G, grid, cg, tag in ((4096, grid4, cg4, "4096"), (65536, grid6, cg6, "65536")):
        dif = np.diff(np.concatenate([cg, cg[:1]]))
        TV = float(np.abs(dif).sum()); Lip = float(np.abs(dif).max() * G)
        out["total_variation_" + tag] = TV; out["max_slope_" + tag] = Lip
        print("  grid %s: total variation = %.1f, max |slope| = %.3e (c_max - c_min = %.1f)" % (tag, TV, Lip, cg.max() - cg.min()))

    # 3. |c_m| decay
    print("== |c_m| decay ==")
    absc4 = np.abs(cm4.real); absc6 = np.abs(cm6.real)
    out["abs_cm_first_12"] = [float(x) for x in absc4[:13]]
    print("  |c_m| m=0..12: " + " ".join("%.2f" % x for x in absc4[:13]))
    rows = dyadic_stats(absc4, 2000)
    out["dyadic_4096"] = rows
    print("  dyadic bins (G=4096): [lo,hi] mean median max min")
    for r in rows: print("    [%4d,%4d] %8.3f %8.3f %8.3f %8.4f" % r)
    rows6 = dyadic_stats(absc6, 32767)
    out["dyadic_65536"] = rows6
    print("  dyadic bins (G=65536): [lo,hi] mean median max min")
    for r in rows6: print("    [%5d,%5d] %8.4f %8.4f %8.4f %8.5f" % r)
    # slopes
    fits = {}
    for (lo, hi, src, absc) in ((20, 2000, "4096", absc4), (20, 2000, "65536", absc6), (200, 2000, "65536", absc6), (2000, 32767, "65536", absc6), (8000, 32767, "65536", absc6)):
        m = np.arange(lo, hi + 1); y = absc[lo:hi + 1]
        sl_all, _ = loglog_slope(m, y)
        # dyadic means / medians / max
        rr = [r for r in dyadic_stats(absc, hi) if r[0] >= lo]
        mid = np.array([math.sqrt(r[0] * r[1]) for r in rr])
        sl_mean, _ = loglog_slope(mid, np.array([r[2] for r in rr]))
        sl_med, _ = loglog_slope(mid, np.array([r[3] for r in rr]))
        sl_max, _ = loglog_slope(mid, np.array([r[4] for r in rr]))
        fits["%s_m%d-%d" % (src, lo, hi)] = dict(all=sl_all, dyadic_mean=sl_mean, dyadic_median=sl_med, dyadic_max=sl_max)
        print("  log-log slope of |c_m|, grid %s, m in [%d,%d]: pointwise %.3f ; dyadic mean %.3f ; dyadic median %.3f ; dyadic max %.3f" % (src, lo, hi, sl_all, sl_mean, sl_med, sl_max))
    out["slopes"] = fits

    # spikes: which m carry large |c_m|
    print("== spike structure ==")
    band = np.arange(100, 2001)
    top = band[np.argsort(-absc4[band])[:25]]
    out["top25_m_in_100_2000"] = [(int(m), float(absc4[m]), str(sympy.factorint(int(m)))) for m in top]
    print("  top 25 |c_m| for m in [100,2000]:")
    for m, v, f in out["top25_m_in_100_2000"]: print("    m=%5d |c_m|=%8.3f  %s" % (m, v, f))
    # local-maximum test: is |c_m| at the top m a local max vs neighbours?
    d = np.array([int(sympy.divisor_count(int(m))) for m in band], dtype=float)
    r_dc = float(np.corrcoef(np.log(d), np.log(absc4[band]))[0, 1])
    out["corr_log_absc_log_divisorcount_m100_2000"] = r_dc
    print("  corr(log |c_m|, log d(m)) over m in [100,2000] = %.3f" % r_dc)
    for q in (2, 3, 4, 5, 6, 12):
        sel = band[band % q == 0]; nsel = band[band % q != 0]
        ratio = float(absc4[sel].mean() / absc4[nsel].mean())
        out["mean_ratio_q|m_vs_not_q=%d" % q] = ratio
        print("  mean |c_m| (q=%2d | m) / mean |c_m| (q not | m), m in [100,2000]: %.3f" % (q, ratio))
    # m coprime to 6 vs m divisible by 6
    cop = band[np.gcd(band, 6) == 1]; six = band[band % 6 == 0]
    out["mean_absc_coprime6"] = float(absc4[cop].mean()); out["mean_absc_div6"] = float(absc4[six].mean())
    print("  mean |c_m|: gcd(m,6)=1 -> %.3f ; 6|m -> %.3f" % (out["mean_absc_coprime6"], out["mean_absc_div6"]))
    isprime = np.array([sympy.isprime(int(m)) for m in band])
    is2p = np.array([(m % 2 == 0) and sympy.isprime(int(m // 2)) for m in band])
    smooth = np.array([max(sympy.factorint(int(m))) <= 7 for m in band])
    out["mean_absc_prime_m"] = float(absc4[band[isprime]].mean()); out["mean_absc_2p"] = float(absc4[band[is2p]].mean()); out["mean_absc_7smooth"] = float(absc4[band[smooth]].mean()); out["mean_absc_all_band"] = float(absc4[band].mean())
    print("  mean |c_m| over m in [100,2000]: prime m %.4f (n=%d) ; m=2p %.4f (n=%d) ; 7-smooth m %.4f (n=%d) ; all %.4f" % (out["mean_absc_prime_m"], isprime.sum(), out["mean_absc_2p"], is2p.sum(), out["mean_absc_7smooth"], smooth.sum(), out["mean_absc_all_band"]))
    # dependence on the e-cutoff E of the model (exclusion saturates 'used', so large e should not matter)
    for Etest in (100, 300, 1000):
        cgE = model_count_vec(grid4, E=Etest)
        out["max_abs_diff_E%d_vs_E3000" % Etest] = float(np.max(np.abs(cgE - cg4)))
        print("  model with E=%4d vs E=3000 on the 4096 grid: max |diff| = %.3e (rms %.3e)" % (Etest, out["max_abs_diff_E%d_vs_E3000" % Etest], float(np.sqrt(np.mean((cgE - cg4) ** 2)))))
    # where does the 4096 grid stop resolving c_m? first m with relative aliasing error > 10%
    rel = np.abs(cm4.real[1:2001] - cm6.real[1:2001]) / np.abs(cm6.real[1:2001])
    bad = np.where(rel > 0.1)[0]
    out["first_m_rel_alias_err_gt_10pct"] = int(bad[0] + 1) if len(bad) else None
    out["frac_m_le_2000_rel_alias_err_gt_10pct"] = float(len(bad) / 2000)
    print("  4096-grid c_m aliasing: first m with rel err > 10%% vs 65536 grid: %s ; fraction of m<=2000 with rel err > 10%%: %.3f ; rel err <= 1%% for all m <= %d" % (out["first_m_rel_alias_err_gt_10pct"], out["frac_m_le_2000_rel_alias_err_gt_10pct"], int(np.where(rel > 0.01)[0][0]) if np.any(rel > 0.01) else 2000))

    # 4. partial sums S(M) = sum_{m<=M} |c_m| and dyadic increments
    print("== partial sums of |c_m| ==")
    S4 = np.cumsum(absc4[1:2048]); S6 = np.cumsum(absc6[1:32768])
    chk = [10, 50, 200, 1000, 2000]
    out["S_abs_4096"] = {M: float(S4[M - 1]) for M in chk}
    out["S_abs_65536"] = {M: float(S6[M - 1]) for M in chk + [4000, 8000, 16000, 32767]}
    for M in chk: print("  S(%5d) = sum_{1<=m<=M}|c_m| = %9.2f (4096)  %9.2f (65536)" % (M, S4[M - 1], S6[M - 1]))
    for M in (4000, 8000, 16000, 32767): print("  S(%5d) = %9.2f (65536)" % (M, S6[M - 1]))
    inc = []
    lo = 16
    while 2 * lo <= 32767:
        inc.append((lo, 2 * lo, float(S6[2 * lo - 1] - S6[lo - 1])))
        lo *= 2
    out["dyadic_increments_65536"] = inc
    print("  dyadic increments S(2M)-S(M) (65536):")
    for a, b, v in inc: print("    M %5d -> %5d : %8.3f" % (a, b, v))
    # fit S(M) = a + b log M + c M^(-1)? report log-fit over [200, 32767]
    Ms = np.arange(200, 32768); A = np.vstack([np.log(Ms), np.ones_like(Ms, dtype=float)]).T
    b, a = np.linalg.lstsq(A, S6[Ms - 1], rcond=None)[0]
    out["S_logfit_200_32767"] = dict(a=float(a), b=float(b))
    print("  fit S(M) = a + b log M on [200,32767]: a=%.2f b=%.3f (b>0 constant increments per e-fold would mean 1/m decay)" % (a, b))
    # L2 check: Parseval
    out["parseval_4096"] = dict(lhs=float(np.mean(cg4 ** 2)), rhs=float(np.sum(np.abs(cm4) ** 2)))

    # 5. pointwise expansion at the prime angles
    print("== pointwise error at the 141,448 cached prime angles ==")
    d = np.load(os.path.join(BOUNCE, "hex_prime_angles_4000000.npz"))
    P, T, A, B = d["P"], d["T"], d["A"], d["B"]
    # verify T from (A,B): z = A + B w, w = exp(2 pi i/3)
    z = A + B * np.exp(2j * np.pi / 3)
    T_chk = (6 * np.angle(np.conj(z) / z) / (2 * np.pi)) % 1.0
    out["T_vs_recomputed_max_abs_diff"] = float(np.max(np.minimum(np.abs(T - T_chk), 1 - np.abs(T - T_chk))))
    out["norm_check_max_abs"] = int(np.max(np.abs(A * A - A * B + B * B - P)))
    out["n_primes"] = int(len(P)); out["p_max"] = int(P.max())
    print("  cached T vs recomputed from (A,B): max |diff| = %.2e ; norm check max |A^2-AB+B^2-P| = %d ; %d primes, max %d" % (out["T_vs_recomputed_max_abs_diff"], out["norm_check_max_abs"], len(P), P.max()))
    print("  min theta6 = %.5f at p = %d ; min theta6*sqrt(p) = %.4f" % (T.min(), P[np.argmin(T)], float(np.min(np.minimum(T, 1 - T) * np.sqrt(P)))))
    pc = os.path.join(HERE, "item3_prime_counts.npz")
    if os.path.exists(pc):
        c_exact = np.load(pc)["c_exact"]
    else:
        t0 = time.time(); c_exact = model_count_vec(T); np.savez(pc, P=P, T=T, c_exact=c_exact); print("  model_count at prime angles: %.1f s" % (time.time() - t0))
    out["c_exact_stats"] = dict(mean=float(c_exact.mean()), max=float(c_exact.max()), min=float(c_exact.min()), argmax_p=int(P[np.argmax(c_exact)]))
    print("  c(theta6(p)) over primes: mean %.3f (c_0 = %.3f), max %.1f at p=%d, min %.2f" % (c_exact.mean(), out["c0"], c_exact.max(), P[np.argmax(c_exact)], c_exact.min()))
    # truncated Fourier series at primes, several M (G=4096 coefficients) and the full interpolant; also linear interp (what hecke_bias.py used)
    Mlist = [10, 50, 200, 1000, 2047]
    acc = {M: np.full(len(T), a4[0]) for M in Mlist}
    cur = np.full(len(T), a4[0]); prev = 0
    for M in Mlist:
        for lo in range(prev + 1, M + 1, 256):
            hi = min(M, lo + 255); mm = np.arange(lo, hi + 1)
            cur = cur + 2 * (np.cos(2 * np.pi * np.outer(T, mm)) * a4[mm][None, :]).sum(1)
        acc[M] = cur.copy(); prev = M
    lin = np.interp(T, grid4, cg4, period=1.0)
    out["pointwise_err_at_primes"] = {}
    for M in Mlist:
        err = acc[M] - c_exact
        out["pointwise_err_at_primes"][M] = dict(rms=float(np.sqrt(np.mean(err ** 2))), max=float(np.max(np.abs(err))), argmax_p=int(P[np.argmax(np.abs(err))]), mean=float(err.mean()))
        print("  S_%4d c(theta6(p)) - c(theta6(p)): rms %8.3f  max %8.3f (p=%d)  mean %+.4f" % (M, out["pointwise_err_at_primes"][M]["rms"], out["pointwise_err_at_primes"][M]["max"], out["pointwise_err_at_primes"][M]["argmax_p"], err.mean()))
    err = lin - c_exact
    out["linear_interp_err_at_primes"] = dict(rms=float(np.sqrt(np.mean(err ** 2))), max=float(np.max(np.abs(err))), mean=float(err.mean()))
    print("  linear interpolation on the 4096 grid (hecke_bias.py's c_of): rms %.3f max %.3f mean %+.4f" % (out["linear_interp_err_at_primes"]["rms"], out["linear_interp_err_at_primes"]["max"], err.mean()))
    # sup norm of truncation on the fine grid (uniform convergence check): S_M c vs c on 65536 grid, using the 65536 coefficients
    a6 = cm6.real
    out["sup_err_fine_grid"] = {}
    idx = np.arange(0, 65536, 8)  # 8192 sample points
    cur = np.full(len(idx), a6[0]); prev = 0
    for M in (50, 200, 1000, 2000, 8000, 32767):
        for lo in range(prev + 1, M + 1, 512):
            hi = min(M, lo + 511); mm = np.arange(lo, hi + 1)
            cur = cur + 2 * (np.cos(2 * np.pi * np.outer(grid6[idx], mm)) * a6[mm][None, :]).sum(1)
        prev = M
        e2 = cur - cg6[idx]
        out["sup_err_fine_grid"][M] = dict(sup=float(np.max(np.abs(e2))), rms=float(np.sqrt(np.mean(e2 ** 2))), at_theta=float(grid6[idx][np.argmax(np.abs(e2))]))
        print("  on the 65536 grid (8192 sample points): sup |S_%5d c - c| = %8.3f (at theta6=%.4f), rms %.3f" % (M, out["sup_err_fine_grid"][M]["sup"], out["sup_err_fine_grid"][M]["at_theta"], out["sup_err_fine_grid"][M]["rms"]))

    np.savez(os.path.join(HERE, "item3_prime_partial_sums.npz"), P=P, T=T, c_exact=c_exact, **{"S%d" % M: acc[M] for M in Mlist}, lin=lin)
    with open(os.path.join(HERE, "item3a_results.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote item3a_results.json")


if __name__ == "__main__":
    main()
