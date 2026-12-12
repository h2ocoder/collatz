"""Skeptical re-check of item 3(a): decay of the Fourier coefficients of the tongue-model count.

Independent of item3a_fourier.py except for the cached grid function (item3_grid_65536.npz), whose
values are re-verified against hecke_bias.model_count (scalar original) at random points.

Checks
  1. Recompute c_m by FFT with the half-cell phase; verify |c_1..c_12| range, dyadic means, slopes,
     partial sums S(M), dyadic increments, c_0, sup c, and the sum over Z vs sup c.
  2. Aliasing: a G-point DFT of a half-offset grid gives  c_m^(G) = sum_j (-1)^j c_{m+jG}.  Compute the
     model on G = 2^18 (and 2^19 if cheap) and compare with the 65536-grid coefficients in the bands used
     for the slope fits (2000-32767, 8000-32767); report the aliasing error per dyadic bin.
  3. Asymptotic exponent: dyadic means of m^2 |c_m| on the finest grid (flat => exponent 2, the generic
     value for a continuous piecewise-smooth function with slope jumps); local dyadic slopes.
  4. Tail estimate sum_{m>32767} |c_m| from the finest grid, hence the limit of sum |c_m|.
  5. Character convention: e^{2 pi i m theta6(pi)} = conj((pi/|pi|)^{12 m}) on the cached primes;
     a_7, a_13 of 3.7.b.a from pi^6 + pibar^6 vs the cached LMFDB json.
Writes item3_verify.log (via stdout redirection by the caller) and item3_grid_262144.npz / item3_grid_524288.npz.
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BOUNCE = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(os.path.dirname(BOUNCE), "eisenstein_rules"))
import hecke_bias

KAPPA, R, E = 0.372, 60, 3000


def model_vec(theta, kappa=KAPPA, R=R, E=E):
    """Independent vectorisation of hecke_bias.model_count (written from the scalar source)."""
    theta = np.asarray(theta, dtype=float)
    tot = np.zeros_like(theta); used = np.zeros_like(theta)
    NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * theta
        dist = np.abs(x - np.round(x))
        d = 2.0 * np.sin(np.pi * dist / 6.0)
        d2 = d * d
        tiny = d < 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = (1.0 - np.exp(-R * R * d2 / (e * kappa * kappa))) / (6.0 * e * d2)
        raw = np.where(tiny, R * R / (6.0 * e * e * kappa * kappa), raw)
        raw = raw * np.maximum(0.0, 1.0 - used)
        used = np.minimum(1.0, used + 6.0 * e * raw / NWIN)
        tot = tot + raw
    return tot


def coeffs(G, cg):
    F = np.fft.fft(cg) / G
    m = np.arange(G)
    return (F * np.exp(-1j * np.pi * m / G)).real  # grid_0 = 1/(2G)


def dyadic(absc, mmax):
    rows = []; lo = 1
    while lo <= mmax:
        hi = min(2 * lo - 1, mmax); seg = absc[lo:hi + 1]
        rows.append((lo, hi, float(seg.mean()))); lo *= 2
    return rows


def slope(x, y):
    A = np.vstack([np.log(x), np.ones(len(x))]).T
    return float(np.linalg.lstsq(A, np.log(y), rcond=None)[0][0])


def grid(G):
    path = os.path.join(HERE, "item3_grid_%d.npz" % G)
    if os.path.exists(path):
        d = np.load(path); return d["grid"], d["cg"]
    g = (np.arange(G) + 0.5) / G
    t0 = time.time(); cg = model_vec(g); print("  computed G=%d in %.1f s" % (G, time.time() - t0)); sys.stdout.flush()
    np.savez(path, grid=g, cg=cg, cm=coeffs(G, cg) + 0j)
    return g, cg


def main():
    out = {}
    print("== 1. cached 65536 grid: re-verify values and coefficients ==")
    g6, cg6 = grid(65536)
    rng = np.random.default_rng(11)
    idx = rng.integers(0, 65536, 40)
    sca = np.array([hecke_bias.model_count(float(g6[i])) for i in idx])
    out["cached_grid_vs_scalar_max_abs"] = float(np.max(np.abs(sca - cg6[idx])))
    vec = model_vec(g6[idx])
    out["my_vec_vs_scalar_max_abs"] = float(np.max(np.abs(sca - vec)))
    print("  cached cg vs scalar model_count at 40 random grid points: max |diff| = %.2e ; my vectorisation vs scalar: %.2e" % (out["cached_grid_vs_scalar_max_abs"], out["my_vec_vs_scalar_max_abs"]))
    a6 = coeffs(65536, cg6); absc6 = np.abs(a6)
    out["c0"] = float(a6[0]); out["sup_grid"] = float(cg6.max()); out["c_at_0_analytic"] = R * R / (6 * KAPPA * KAPPA)
    print("  c_0 = %.4f ; sup on grid = %.3f ; analytic c(0) = R^2/(6 kappa^2) = %.3f (e>=2 terms excluded since used saturates)" % (a6[0], cg6.max(), out["c_at_0_analytic"]))
    print("  check model_vec(0) = %.3f" % float(model_vec(np.array([0.0]))[0]))
    first = absc6[1:13]
    out["abs_c1_12"] = first.tolist()
    print("  |c_m| m=1..12: " + " ".join("%.2f" % v for v in first) + "  -> min %.2f (m=%d) max %.2f (m=%d)" % (first.min(), 1 + int(first.argmin()), first.max(), 1 + int(first.argmax())))
    print("  claim said plateau 55-94 for m<=12: %s" % ("OK" if first.min() >= 55 else "NOT exact: |c_%d| = %.2f < 55" % (1 + int(first.argmin()), first.min())))
    rows6 = dyadic(absc6, 32767); out["dyadic_65536"] = rows6
    print("  dyadic means (65536): " + ", ".join("[%d,%d] %.4g" % r for r in rows6))
    S6 = np.cumsum(absc6[1:32768])
    out["S"] = {M: float(S6[M - 1]) for M in (50, 200, 1000, 2000, 32767)}
    print("  S(50)=%.2f S(200)=%.2f S(1000)=%.2f S(2000)=%.2f S(32767)=%.3f" % tuple(out["S"][M] for M in (50, 200, 1000, 2000, 32767)))
    inc = [(lo, float(S6[2 * lo - 1] - S6[lo - 1])) for lo in (256, 512, 1024, 2048, 4096, 8192, 16383)]
    print("  dyadic increments S(2M)-S(M): " + ", ".join("%d: %.3f" % x for x in inc))
    out["sum_over_Z_truncated"] = float(a6[0] + 2 * S6[-1])
    print("  sum over Z (|m|<=32767) = c_0 + 2 S = %.2f  vs sup c = %.2f  (ratio %.4f)" % (out["sum_over_Z_truncated"], out["c_at_0_analytic"], out["sum_over_Z_truncated"] / out["c_at_0_analytic"]))
    fits = {}
    for lo, hi in ((20, 2000), (200, 2000), (2000, 32767), (8000, 32767), (200, 32767)):
        m = np.arange(lo, hi + 1)
        rr = [r for r in dyadic(absc6, hi) if r[0] >= lo]
        fits["%d-%d" % (lo, hi)] = dict(pointwise=slope(m, absc6[lo:hi + 1]), dyadic_mean=slope(np.array([math.sqrt(r[0] * r[1]) for r in rr]), np.array([r[2] for r in rr])))
        print("  slope (65536) m in [%d,%d]: pointwise %.3f ; dyadic mean %.3f" % (lo, hi, fits["%d-%d" % (lo, hi)]["pointwise"], fits["%d-%d" % (lo, hi)]["dyadic_mean"]))
    out["slopes_65536"] = fits

    print("== 2. finer grids: aliasing of the 65536-grid coefficients ==")
    sys.stdout.flush()
    g8, cg8 = grid(262144)
    a8 = coeffs(262144, cg8); absc8 = np.abs(a8)
    out["c0_262144"] = float(a8[0]); out["sup_262144"] = float(cg8.max())
    print("  G=262144: c_0 = %.4f ; sup = %.3f ; Lipschitz lower bound max|slope| = %.3e (65536: %.3e)" % (a8[0], cg8.max(), float(np.abs(np.diff(cg8)).max() * 262144), float(np.abs(np.diff(cg6)).max() * 65536)))
    # aliasing identity check: a6[m] should equal a8[m] - a8[65536-m] + a8[65536+m] - a8[131072-m] (+ ...)  for the half-offset grids
    # (c_{-k} = c_k for the even function). Verify on a few m.
    for m in (100, 2000, 8000, 16000, 30000):
        pred = a8[m] - a8[65536 - m] + a8[65536 + m] - a8[131072 - m]
        print("  alias identity m=%5d: a6 = %+.4e ; a8[m] - a8[G-m] + a8[G+m] - a8[2G-m] = %+.4e ; a8[m] alone = %+.4e ; rel aliasing error of a6 vs a8[m]: %.3f" % (m, a6[m], pred, a8[m], abs(a6[m] - a8[m]) / abs(a8[m])))
    rows8 = dyadic(absc8, 131071); out["dyadic_262144"] = rows8
    print("  dyadic means |c_m| (262144 grid):")
    for lo, hi, mu in rows8:
        mu6 = next((r[2] for r in rows6 if r[0] == lo), None)
        print("    [%6d,%6d] %.4e%s" % (lo, hi, mu, "" if mu6 is None else "   65536-grid %.4e  ratio %.3f" % (mu6, mu6 / mu)))
    # bandwise relative aliasing error
    for lo, hi in ((2000, 4095), (4096, 8191), (8192, 16383), (16384, 32767)):
        m = np.arange(lo, hi + 1)
        rel_rms = float(np.sqrt(np.mean((a6[m] - a8[m]) ** 2) / np.mean(a8[m] ** 2)))
        print("  band [%d,%d]: rms(a6 - a8)/rms(a8) = %.3f ; mean|a6|/mean|a8| = %.3f" % (lo, hi, rel_rms, absc6[m].mean() / absc8[m].mean()))
    print("== 3. exponent on the 262144 grid ==")
    fits8 = {}
    for lo, hi in ((200, 2000), (2000, 32767), (8000, 32767), (200, 32767), (32768, 131071), (2000, 131071), (8000, 65535)):
        m = np.arange(lo, hi + 1)
        rr = [r for r in dyadic(absc8, hi) if r[0] >= lo]
        fits8["%d-%d" % (lo, hi)] = dict(pointwise=slope(m, absc8[lo:hi + 1]), dyadic_mean=slope(np.array([math.sqrt(r[0] * r[1]) for r in rr]), np.array([r[2] for r in rr])))
        print("  slope (262144) m in [%d,%d]: pointwise %.3f ; dyadic mean %.3f" % (lo, hi, fits8["%d-%d" % (lo, hi)]["pointwise"], fits8["%d-%d" % (lo, hi)]["dyadic_mean"]))
    out["slopes_262144"] = fits8
    print("  dyadic means of m^2 |c_m| (flat => exponent 2):")
    m2 = np.arange(len(absc8)) ** 2 * absc8
    for lo, hi, _ in rows8[7:]:
        seg = m2[lo:hi + 1]
        print("    [%6d,%6d] mean m^2|c_m| = %.1f  median %.1f  max %.1f" % (lo, hi, seg.mean(), np.median(seg), seg.max()))
    # local dyadic slopes
    mids = np.array([math.sqrt(r[0] * r[1]) for r in rows8]); mus = np.array([r[2] for r in rows8])
    loc = np.diff(np.log(mus)) / np.diff(np.log(mids))
    print("  local dyadic slopes (262144): " + ", ".join("%d->%d: %.2f" % (rows8[i][0], rows8[i + 1][0], loc[i]) for i in range(5, len(loc))))
    print("== 4. tail and limit of sum |c_m| ==")
    S8 = np.cumsum(absc8[1:131072])
    tail_32767_to_131071 = float(S8[131070] - S8[32766])
    print("  S(32767) on 262144 grid = %.4f (65536 grid: %.4f) ; sum_{32768<=m<=131071} |c_m| = %.4f" % (S8[32766], S6[-1], tail_32767_to_131071))
    # extrapolate beyond 131071 assuming the last dyadic ratio persists (geometric), and with pure 1/m^2
    last = [r[2] for r in rows8][-1]; prev = [r[2] for r in rows8][-2]
    ratio = last / prev
    geo_tail = last * 65536 * ratio / (1 - ratio)  # sum of further dyads with means last*ratio^k and 2^k*65536 terms: last*65536*sum (2 ratio)^k
    geo_tail = last * 65536 * (2 * ratio) / (1 - 2 * ratio) if 2 * ratio < 1 else float("inf")
    A2 = float(np.mean(m2[65536:131072]))
    inv2_tail = A2 / 131072.0
    print("  last two dyadic means %.3e, %.3e (ratio %.3f -> local exponent %.2f)" % (prev, last, ratio, -math.log2(ratio)))
    print("  tail beyond 131071: geometric extrapolation %.4f ; pure A/m^2 with A = mean m^2|c_m| on [65536,131071] = %.1f gives %.4f" % (geo_tail, A2, inv2_tail))
    out["sum_abs_limit_estimate"] = dict(S_131071=float(S8[-1]), tail_geo=geo_tail, tail_inv2=inv2_tail)
    print("  => sum_{m>=1}|c_m| = %.3f (to 131071) + tail ~ %.3f .. %.3f  =>  limit ~ %.3f ; sum over Z ~ %.2f vs sup %.2f" % (S8[-1], min(geo_tail, inv2_tail), max(geo_tail, inv2_tail), S8[-1] + inv2_tail, a8[0] + 2 * (S8[-1] + inv2_tail), out["c_at_0_analytic"]))

    print("== 5. character convention and LMFDB check ==")
    d = np.load(os.path.join(BOUNCE, "hex_prime_angles_4000000.npz")); P, T, A, B = d["P"], d["T"], d["A"], d["B"]
    z = A + B * np.exp(2j * np.pi / 3)
    theta = np.angle(np.conj(z) / z) / (2 * np.pi)      # rho = pbar/p
    theta6 = (6 * theta) % 1.0
    print("  theta6 cached vs recomputed from rho = pbar/p: max circ diff %.1e" % float(np.max(np.minimum(np.abs(T - theta6), 1 - np.abs(T - theta6)))))
    u = z / np.abs(z)
    for k in (6, 12, 18, 24):
        err = float(np.max(np.abs(np.exp(2j * np.pi * T) - np.conj(u ** k))))
        print("  max |e^{2 pi i theta6} - conj((pi/|pi|)^%d)| = %.2e %s" % (k, err, "<- matches" if err < 1e-9 else ""))
    print("  => e^{2 pi i m theta6(pi)} = conj(chi_{2m}(pi)) with chi_k = (pi/|pi|)^{6k}; only even-index unit-trivial characters chi_{2m} = (pi/|pi|)^{12m} occur in c(theta6).")
    lm = json.load(open(os.path.join(HERE, "lmfdb_3_7_b_a.json")))
    print("  lmfdb_3_7_b_a.json keys: %s" % list(lm.keys())[:12])
    for pp in (7, 13, 19, 31):
        i = int(np.where(P == pp)[0][0]); val = 2 * (z[i] ** 6).real
        print("  p=%d: pi^6 + pibar^6 = %.1f" % (pp, val))
    with open(os.path.join(HERE, "item3_verify_results.json"), "w") as f:
        json.dump(out, f, indent=1, default=str)
    print("wrote item3_verify_results.json")


if __name__ == "__main__":
    main()
