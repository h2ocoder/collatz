"""Skeptic check of item 3(a) (claim: |c_m| ~ m^-2.2 +/- 0.3 after a plateau; sum |c_m| -> 2146.7).

Uses the 262144-point grid written by item3_verify.py (item3_grid_262144.npz) and the 65536 grid.
Questions answered here, each from code run in this file:
  A. Does the signed Fourier series sum to c(0) = R^2/(6 kappa^2) (trivial check that 'sum over Z >= sup c'
     is only the triangle inequality)?
  B. Where are the slope discontinuities (kinks) of c?  Second differences scaled by G are G-independent at a
     kink and ~1/G in smooth regions; compare the 65536 and 262144 grids at the same theta.
  C. The exclusion ('used') saturates at theta* where the e = 1 term equals NWIN/6 = (2R+1)^2/6; c has a
     kink there with slope jump J*.  Prediction for the tail: c_m ~ -2 J* cos(2 pi m theta*) / (4 pi^2 m^2).
     Fit the amplitude and the oscillation period on m in [4000, 32767] (aliasing < 2.1% on the 262144 grid).
  D. Does the cutoff E = 3000 leave a mark at m = E (own-tongue term e = m)?  Recompute the 65536 grid with
     E = 1500 and compare c_m on both sides of 1500.
  E. Tail of sum |c_m| from the fitted amplitude; limit of sum_{m>=1} |c_m|.
Writes verify_item3a_decay.json and verify_item3a_decay.png (second differences + tail fit).
"""
import os, sys, json, math, time
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from item3_verify import model_vec, coeffs, KAPPA, R, E

NWIN = (2 * R + 1) ** 2
A_E1 = R * R / (KAPPA * KAPPA)


def g1(theta):
    """e = 1 term of the model (no saturation acts on it)."""
    d2 = 2.0 * (1.0 - np.cos(np.pi * theta / 3.0))
    return (1.0 - np.exp(-A_E1 * d2)) / (6.0 * d2)


def main():
    out = {}
    d8 = np.load(os.path.join(HERE, "item3_grid_262144.npz")); g8, cg8 = d8["grid"], d8["cg"]
    d6 = np.load(os.path.join(HERE, "item3_grid_65536.npz")); g6, cg6 = d6["grid"], d6["cg"]
    G8, G6 = len(g8), len(g6)
    a8 = coeffs(G8, cg8); a6 = coeffs(G6, cg6)
    c0_exact = R * R / (6 * KAPPA * KAPPA)

    print("== A. signed sums vs c(0) ==")
    for M in (1000, 32767, 131071):
        s = a8[0] + 2 * a8[1:M + 1].sum()
        out["signed_sum_M%d" % M] = float(s)
        print("  sum_{|m|<=%6d} c_m = %.4f   (c(0) = %.4f, diff %+.3e)" % (M, s, c0_exact, s - c0_exact))
    S8 = np.cumsum(np.abs(a8[1:G8 // 2]))
    print("  sum_{1<=|m|<=131071} |c_m| = %.4f ; c_0 + 2*that = %.3f ; so sum|c_m| >= c(0) is the triangle inequality, gap %.1f = sum of 2|c_m| over the negative c_m"
          % (S8[131070], a8[0] + 2 * S8[131070], a8[0] + 2 * S8[131070] - c0_exact))
    neg = a8[1:131072] < 0
    out["frac_negative_cm_1_131071"] = float(neg.mean()); out["sum_2abs_negative"] = float(2 * np.abs(a8[1:131072][neg]).sum())
    print("  fraction of c_m < 0 (1<=m<=131071): %.3f ; 2*sum|negative c_m| = %.2f" % (neg.mean(), out["sum_2abs_negative"]))

    print("== B. kinks: second differences x G (G-independent at a kink) ==")
    s2_8 = (cg8[2:] - 2 * cg8[1:-1] + cg8[:-2]) * G8      # at g8[1:-1]
    s2_6 = (cg6[2:] - 2 * cg6[1:-1] + cg6[:-2]) * G6
    th8 = g8[1:-1]; th6 = g6[1:-1]
    idx = np.argsort(-np.abs(s2_8))[:40]
    # cluster: keep the largest within 3 cells
    picked = []
    for i in idx:
        if all(abs(i - j) > 3 for j in picked): picked.append(i)
    picked = picked[:12]
    rows = []
    print("  top |second difference| spikes on the 262144 grid, with the 65536-grid value at the nearest theta:")
    for i in picked:
        t = th8[i]; j = int(np.argmin(np.abs(th6 - t)))
        v6 = s2_6[max(0, j - 2):j + 3]; v6 = v6[np.argmax(np.abs(v6))]
        # smallest e <= E with e*t within 1.5 cells of a half-integer
        e_half = None
        for e in range(1, E + 1):
            x = e * t; fr = x - np.floor(x)
            if abs(fr - 0.5) < 1.5 * e / G8: e_half = e; break
        rows.append((float(t), float(s2_8[i]), float(v6), e_half))
        print("    theta = %.6f : G*D2 = %+10.1f (262144)  %+10.1f (65536)  ratio %.2f ; half-integer multiple: e = %s ; c = %.1f" % (t, s2_8[i], v6, s2_8[i] / v6 if v6 else float('nan'), e_half, cg8[i + 1]))
    out["top_kinks"] = rows
    # smooth-region baseline
    mask = (th8 > 0.2) & (th8 < 0.3)
    print("  baseline |G*D2| on theta in (0.2,0.3): median %.3e (262144) vs %.3e (65536) -> ratio %.2f (smooth: ~1/G => 0.25)" % (
        np.median(np.abs(s2_8[mask])), np.median(np.abs(s2_6[(th6 > 0.2) & (th6 < 0.3)])), np.median(np.abs(s2_8[mask])) / np.median(np.abs(s2_6[(th6 > 0.2) & (th6 < 0.3)]))))

    print("== C. the saturation kink theta*: g_1(theta*) = NWIN/6 ==")
    lo, hi = 1e-4, 0.05
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g1(mid) > NWIN / 6.0: lo = mid
        else: hi = mid
    tstar = 0.5 * (lo + hi)
    out["theta_star"] = tstar; out["g1_at_theta_star"] = float(g1(tstar)); out["NWIN_over_6"] = NWIN / 6.0
    print("  theta* = %.8f  (g_1 = %.3f = NWIN/6 = %.3f) ; 1/theta* = %.2f (expected oscillation period of c_m in m)" % (tstar, g1(tstar), NWIN / 6.0, 1 / tstar))
    # one-sided slopes around theta* on both grids
    def slopes(grid, cg, t, ncell=3):
        k = int(np.searchsorted(grid, t))
        G = len(grid)
        # left: cells k-1-ncell .. k-1 ; right: k .. k+ncell (theta* lies between grid[k-1] and grid[k])
        sl = (cg[k - 1] - cg[k - 1 - ncell]) / (ncell / G); sr = (cg[k + ncell] - cg[k]) / (ncell / G)
        return float(sl), float(sr)
    for G, grid, cg in ((G6, g6, cg6), (G8, g8, cg8)):
        for n in (2, 4):
            sl, sr = slopes(grid, cg, tstar, n)
            print("  G=%6d, %d cells each side: slope left %+.1f right %+.1f  jump J* = %+.1f" % (G, n, sl, sr, sr - sl))
    sl, sr = slopes(g8, cg8, tstar, 2); Jstar = sr - sl
    out["J_star_262144_2cells"] = Jstar
    # the kink should be the e>=2 terms switching on: slope of (1-used_1) * sum_{e>=2} g_e at theta*+
    # (1 - used_1) = 1 - 6 g_1 / NWIN  => slope = -6 g_1'(theta*) / NWIN ; times the e>=2 sum at theta*
    h = 1e-7; g1p = (g1(tstar + h) - g1(tstar - h)) / (2 * h)
    rest = float(model_vec(np.array([tstar + 1e-6]))[0] - g1(tstar + 1e-6))      # e>=2 contribution just outside
    one_minus_used = 1 - 6 * g1(tstar + 1e-6) / NWIN
    rest_unsat = rest / one_minus_used if one_minus_used > 0 else float("nan")
    pred_J = -6 * g1p / NWIN * rest_unsat
    out["J_star_predicted"] = float(pred_J)
    print("  g_1'(theta*) = %.1f ; e>=2 sum at theta*+ (before the (1-used_1) factor) = %.1f ; predicted J* = -6 g_1' /NWIN * that = %+.1f" % (g1p, rest_unsat, pred_J))
    print("  prediction for the tail: c_m ~ -2 J* cos(2 pi m theta*)/(4 pi^2 m^2) => amplitude of m^2 c_m = 2J*/(4pi^2) = %.1f ; mean |.| = %.1f ; median %.1f" % (2 * Jstar / (4 * np.pi ** 2), 2 * Jstar / (4 * np.pi ** 2) * 2 / np.pi, 2 * Jstar / (4 * np.pi ** 2) / math.sqrt(2)))
    m = np.arange(4000, 32768); y = m ** 2 * a8[m]
    x = np.cos(2 * np.pi * m * tstar)
    coef = float(np.dot(x, y) / np.dot(x, x)); r = float(np.corrcoef(x, y)[0, 1]); resid = y - coef * x
    out["tail_fit"] = dict(band=[4000, 32767], coef_on_cos=coef, corr=r, rms_y=float(np.sqrt(np.mean(y ** 2))), rms_resid=float(np.sqrt(np.mean(resid ** 2))), mean_abs_y=float(np.mean(np.abs(y))), median_abs_y=float(np.median(np.abs(y))), max_abs_y=float(np.max(np.abs(y))))
    print("  fit m^2 c_m = A cos(2 pi m theta*) on m in [4000,32767]: A = %.1f (predicted -2J*/(4pi^2) = %.1f) ; corr %.4f ; rms resid / rms = %.3f ; mean|m^2 c_m| %.1f median %.1f max %.1f" % (
        coef, -2 * Jstar / (4 * np.pi ** 2), r, out["tail_fit"]["rms_resid"] / out["tail_fit"]["rms_y"], out["tail_fit"]["mean_abs_y"], out["tail_fit"]["median_abs_y"], out["tail_fit"]["max_abs_y"]))
    # free fit of the period: scan theta around theta*
    ts = np.linspace(0.8 * tstar, 1.2 * tstar, 4001)
    cc = np.array([abs(np.corrcoef(np.cos(2 * np.pi * m * t), y)[0, 1]) for t in ts])
    out["theta_fit_from_oscillation"] = float(ts[np.argmax(cc)]); out["corr_at_theta_fit"] = float(cc.max())
    print("  best period over theta in [0.8,1.2] theta*: theta_fit = %.8f (theta* = %.8f, rel diff %.1e), |corr| = %.4f" % (ts[np.argmax(cc)], tstar, abs(ts[np.argmax(cc)] / tstar - 1), cc.max()))
    # same fit on lower bands: does the kink term already dominate for m in [512, 4000]?
    for lo, hi in ((256, 511), (512, 1023), (1024, 2047), (2048, 2999), (3001, 4095)):
        mm = np.arange(lo, hi + 1); yy = mm ** 2 * a8[mm]; xx = np.cos(2 * np.pi * mm * tstar)
        cf = float(np.dot(xx, yy) / np.dot(xx, xx)); rr = float(np.corrcoef(xx, yy)[0, 1])
        out["fit_band_%d_%d" % (lo, hi)] = dict(coef=cf, corr=rr, rms_resid_over_rms=float(np.sqrt(np.mean((yy - cf * xx) ** 2) / np.mean(yy ** 2))))
        print("    band [%4d,%4d]: A = %.1f corr %.3f rms resid/rms %.3f" % (lo, hi, cf, rr, out["fit_band_%d_%d" % (lo, hi)]["rms_resid_over_rms"]))

    print("== D. mark of the cutoff E = 3000? recompute the 65536 grid with E = 1500 ==")
    t0 = time.time(); cgE = model_vec(g6, E=1500); aE = coeffs(G6, cgE)
    print("  E=1500 grid in %.1f s ; max |c_E1500 - c_E3000| on the grid = %.3f ; c_0 diff %.3e" % (time.time() - t0, np.max(np.abs(cgE - cg6)), aE[0] - a6[0]))
    for lo, hi in ((500, 999), (1000, 1499), (1501, 2000), (2001, 2999), (3001, 4000)):
        mm = np.arange(lo, hi + 1)
        rel = np.sqrt(np.mean((aE[mm] - a6[mm]) ** 2) / np.mean(a6[mm] ** 2))
        out["E1500_vs_E3000_rel_rms_%d_%d" % (lo, hi)] = float(rel)
        print("    m in [%4d,%4d]: rms(c_m^{E=1500} - c_m^{E=3000}) / rms(c_m^{E=3000}) = %.4f ; mean m^2|c_m|: %.1f (E=1500) %.1f (E=3000)" % (lo, hi, rel, np.mean(mm ** 2 * np.abs(aE[mm])), np.mean(mm ** 2 * np.abs(a6[mm]))))
    # location of the E = 1500 saturation kink vs E = 3000: same theta*? (theta* depends only on the e=1 term)
    s2E = (cgE[2:] - 2 * cgE[1:-1] + cgE[:-2]) * G6
    kE = int(np.argmax(np.abs(s2E[th6 < 0.1]))); k3 = int(np.argmax(np.abs(s2_6[th6 < 0.1])))
    print("  largest kink for theta<0.1: theta = %.6f (E=1500, G*D2 = %+.1f) vs %.6f (E=3000, G*D2 = %+.1f) ; theta* = %.6f" % (th6[kE], s2E[kE], th6[k3], s2_6[k3], tstar))

    print("== E. limit of sum |c_m| ==")
    Aamp = abs(coef)
    tail = Aamp * (2 / np.pi) / 131072.0
    out["S_131071"] = float(S8[131070]); out["tail_beyond_131071"] = float(tail); out["sum_abs_limit"] = float(S8[131070] + tail)
    print("  S(131071) = %.4f (262144 grid; last dyad aliased by ~%.0f%%) ; tail ~ A (2/pi)/131072 = %.4f  => sum_{m>=1}|c_m| ~ %.3f ; sum over Z ~ %.2f" % (
        S8[131070], 100 * (1 - np.mean(np.abs(a8[65536:131072])) / (Aamp * 2 / np.pi)) if Aamp else 0, tail, S8[131070] + tail, a8[0] + 2 * (S8[131070] + tail)))
    S32 = float(S8[32766]); tail32 = Aamp * (2 / np.pi) / 32768.0
    print("  cross-check from M = 32767: S = %.4f + tail %.4f = %.4f" % (S32, tail32, S32 + tail32))
    out["sum_abs_from_32767"] = S32 + tail32
    # ratio of dyadic increments (exponent 2 => 2.0, exponent 2.2 => 2.30)
    inc = [float(S8[2 * M - 1] - S8[M - 1]) for M in (512, 1024, 2048, 4096, 8192, 16384, 32768)]
    print("  dyadic increments from M=512: " + ", ".join("%.4f" % v for v in inc) + " ; ratios " + ", ".join("%.3f" % (inc[i] / inc[i + 1]) for i in range(len(inc) - 1)) + "  (m^-2 => 2.000 ; m^-2.2 => 2.297)")
    out["dyadic_increment_ratios"] = [inc[i] / inc[i + 1] for i in range(len(inc) - 1)]

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    sel = th8 < 0.02
    ax[0].plot(th8[sel], s2_8[sel], lw=0.6, color="C0"); ax[0].axvline(tstar, color="C3", ls="--", lw=0.8, label="θ* (g₁ = NWIN/6)")
    ax[0].set_xlabel("θ₆"); ax[0].set_ylabel("G · Δ²c (slope jump)"); ax[0].set_title("second differences of c on the 262144 grid, θ₆ < 0.02"); ax[0].legend()
    mm = np.arange(4000, 6000)
    ax[1].plot(mm, mm ** 2 * a8[mm], lw=0.7, color="0.3", label="m² c_m (262144 grid)")
    ax[1].plot(mm, coef * np.cos(2 * np.pi * mm * tstar), lw=0.7, color="C3", alpha=0.8, label="A cos(2π m θ*), A = %.0f" % coef)
    ax[1].set_xlabel("m"); ax[1].set_title("tail: m² c_m vs the saturation-kink prediction"); ax[1].legend(fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "verify_item3a_decay.png"), dpi=120)
    with open(os.path.join(HERE, "verify_item3a_decay.json"), "w") as f: json.dump(out, f, indent=1, default=str)
    print("wrote verify_item3a_decay.json / .png")


if __name__ == "__main__":
    main()
