"""Item 2b: the cycle-count Dirichlet series on Z[i] -- square-lattice twin of
scripts/bounce/langlands_loop/item3a_fourier.py + item3b_dirichlet.py (hex README part 2, "item 3").

    D(s) = sum_{p split prime ideal of Z[i]} c(theta4(p)) N(p)^-s        (c = tongue-model count, item 2)
         = c_0 P_0(s) + 2 sum_{m>=1} c_m P_m(s),    P_m(s) = sum_p cos(2 pi m theta4(p)) N(p)^-s.

Character bookkeeping (verified numerically): with chi_k((alpha)) = (alpha/|alpha|)^{4k} (well defined on ideals
because the units are the 4th roots of unity; trivial conductor), theta4(p) = (-4 arg p / pi) mod 1 gives
    e^{2 pi i m theta4(p)} = e^{-8 i m arg p} = conj(chi_{2m}(p)) = chi_{2m}(pbar),
so only the EVEN characters chi_{2m} = (p/|p|)^{8m} occur (rho = pbar/p doubles the angle; the odd chi_{2m+1} never
appear), and summing a prime with its conjugate makes every P_m real:  P_m(s) = sum_{q = 1 mod 4} 2 cos(8 m arg p_q) q^-s.
The m = 1 term is the Satake parameter of the weight-9 level-4 CM newform 4.9.b.a = (1/4) sum z^8 q^{N(z)}:
    a_p(4.9.b.a) = 2 p^4 cos(2 pi theta4(p)),  and  a_p(4.5.b.a)^2 = 2 p^4 (1 + cos 2 pi theta4(p)),
so c(theta4) (even in theta4) is a function of the normalised Hecke eigenvalue a_p/(2p^4) of 4.9.b.a.

Computed on the 141,502 cached split primes q = 1 mod 4, q <= 4e6 (gauss_prime_angles_4000000.npz; both conjugates =
283,004 prime ideals):
 (a) Fourier coefficients c_m of c on the cached 4096 grid (gauss_model_grid.npz, disc window, exclusion, kappa^2 = 1/6,
     R = 60, E = 3000) and the 262144 grid (gauss_model_grid_262144.npz; aliasing (m/(G-m))^2 < 2.1% at m = 32767):
     c_0, plateau, dyadic means, log-log slopes for m <= 2000, sum |c_m|, the kink law m^2 c_m -> -A cos(2 pi m theta*).
 (b) D_exact(s) with c evaluated at each prime angle; P_m(s) for m <= 32767 at s = 1.2, 1.5, 2; the finite identity
     sum_p w_p S_M c(theta4(p)) = c_0 P_0 + 2 sum_{m<=M} c_m P_m to roundoff; truncation error vs M (M = 50, 200, 1000, ...)
     against the trivial bound 2 P_0(sigma) sum_{m>M} |c_m|; sizes of P_m relative to P_0 and to the iid-angle scale;
     tail beyond 4e6 by the PNT in the progression; small-prime dominance of the N^-s weights.
 (c) log L(s, chi_{2m}) = P_m(s) + (prime-power terms) + sum_{q = 3 mod 4} [-log(1 - q^{-2s})] - log(1 - 2^-s)
     (inert q: N = q^2, chi = 1; ramified (1+i): N = 2, chi_{2m}((1+i)) = e^{2 pi i m} = +1), checked at s = 2 for m = 0, 1, 2
     three ways: Euler product over all prime ideals of norm <= 4e6; lattice Dirichlet series (1/4) sum_z (z/|z|)^{8m} N(z)^-2
     over N(z) <= 4e6 (= the Dirichlet series of the CM form (1/4) sum z^{8m} q^{N(z)} at s + 4m, i.e. L_mod(6) for m = 1);
     and the completed-function smoothed sum (hecke_L_square.ModularL, level 4, eps = +1, 30 digits), with
     zeta_K(2) = zeta(2) L(2, chi_-4) = (pi^2/6) Catalan for m = 0.
 (d) Statements about convergence / branch point / non-meromorphy are in the log and in the orchestrator report.
Figure dirichlet_square.png: |c_m| decay (left), truncation error vs M (right).
Writes dirichlet_square.log, dirichlet_square.json, dirichlet_square_Pm.npz (cache), dirichlet_square_prime_counts.npz.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/dirichlet_square.py
"""
import os, sys, json, math, time
import numpy as np
import mpmath as mp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.special import exp1

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles                      # noqa: E402
from hecke_L_square import gauss_coeffs, ModularL               # noqa: E402

R = 60; NWIN = (2 * R + 1) ** 2; KAPPA = math.sqrt(1 / 6); E = 3000
S_LIST = (1.2, 1.5, 2.0)
M_REPORT = (50, 200, 1000, 2000, 2047, 32767)
MMAX = 32767
LOG = os.path.join(HERE, "dirichlet_square.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

# hex reference numbers (scripts/bounce/langlands_loop/item3b.log, item3a; README part 2) for side-by-side comparison
HEX = dict(c0=181.7560, sum_abs_cm=2147.0, A_kink=4190.0, theta_star=0.00671, n_prime_ideals=282896,
           D_exact={"1.2": 67.348805, "1.5": 19.883070, "2": 4.790645}, P0={"1.2": 0.711431, "1.5": 0.249022, "2": 0.066431},
           trunc_rel={"1.2": {"50": -6.62e-2, "200": 1.22e-3, "1000": 8.12e-6}, "1.5": {"50": -1.18e-1, "200": 1.29e-3, "1000": 1.39e-5},
                      "2": {"50": -1.71e-1, "200": 2.71e-4, "1000": 2.21e-5}},
           L2={"chi_2": 1.15793535, "chi_4": 1.19702547, "zeta_K": 1.28519096}, weighted_mean_c={"1.2": 94.67, "1.5": 79.84, "2": 72.11})


def model_vec(theta, kappa=KAPPA):
    """Square-lattice tongue model (copy of fourier_tail.model_vec = item-2 resonance_analyse model; disc window, exclusion):
    delta_e = 2 sin(pi ||e theta|| / 4), n_e = (1 - exp(-R^2 d^2/(e kappa^2))) / (4 e d^2), 4e points per class, saturation."""
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta); k2 = kappa * kappa
    for e in range(1, E + 1):
        x = e * theta; d = 2.0 * np.sin(np.pi * np.abs(x - np.round(x)) / 4.0); d2 = d * d; tiny = d < 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = (1.0 - np.exp(-R * R * d2 / (e * k2))) / (4.0 * e * d2)
        raw = np.where(tiny, R * R / (4.0 * e * e * k2), raw)
        raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + 4.0 * e * raw / NWIN); tot = tot + raw
    return tot


def coeffs(cg):
    """c_m = (1/G) sum_k c(theta_k) e^{-2 pi i m theta_k} on theta_k = (k + 1/2)/G; real for the even c."""
    G = len(cg); F = np.fft.fft(cg) / G; m = np.arange(G); return (F * np.exp(-1j * np.pi * m / G)).real


def fitslope(m, y):
    return float(np.polyfit(np.log(m), np.log(y), 1)[0])


def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def main():
    out = dict(hex_reference=HEX)
    t_all = time.time()
    # ------------------------------------------------------------------ (a) Fourier coefficients
    log("== (a) Fourier coefficients of the square-lattice tongue model c(theta4) ==")
    d4 = np.load(os.path.join(HERE, "gauss_model_grid.npz")); grid4, cg4 = d4["grid"], d4["cg"]
    assert float(d4["kappa"]) == KAPPA and int(d4["R"]) == R and str(d4["window"]) == "disc" and bool(d4["exclusion"])
    chk = model_vec(grid4[:512]); log("  model_vec reproduces the cached 4096 grid: max |diff| = %.2e (first 512 points)" % np.abs(chk - cg4[:512]).max())
    gbig = os.path.join(HERE, "gauss_model_grid_262144.npz")
    if os.path.exists(gbig): dB = np.load(gbig); gridB, cgB = dB["grid"], dB["cg"]
    else:
        GB = 262144; gridB = (np.arange(GB) + 0.5) / GB; t0 = time.time(); cgB = model_vec(gridB); np.savez(gbig, grid=gridB, cg=cgB); log("  built 262144 grid in %.0f s" % (time.time() - t0))
    a4 = coeffs(cg4); aB = coeffs(cgB); GB = len(cgB)
    out["c0"] = dict(grid4096=float(a4[0]), grid262144=float(aB[0]), c_at_0=float(cgB[0]), c0_formula_R2_over_4kappa2=R * R / (4 * KAPPA ** 2))
    log("  c_0 = %.5f (4096) / %.5f (262144) [hex 181.756]; c(0) = %.3f = R^2/(4 kappa^2) = %.1f; signed sum c_0 + 2 sum_{m<G/2} c_m = %.3f"
        % (a4[0], aB[0], cgB[0], R * R / (4 * KAPPA ** 2), aB[0] + 2 * aB[1:GB // 2].sum()))
    log("  max |c_m(4096) - c_m(262144)| for m <= 2000: %.2e ; c_1..c_12 (262144): %s" % (np.abs(a4[1:2001] - aB[1:2001]).max(), " ".join("%.1f" % v for v in aB[1:13])))
    absB = np.abs(aB[1:GB // 2]); abs4 = np.abs(a4[1:2048])
    dy = []; lo = 1
    while lo <= 1024:
        hi = min(2 * lo - 1, 2047); dy.append(dict(lo=lo, hi=hi, mean=float(np.mean(abs4[lo - 1:hi])), max=float(np.max(abs4[lo - 1:hi])))); lo *= 2
    out["dyadic_4096"] = dy
    log("  dyadic-bin mean |c_m| (4096 grid): " + " ; ".join("[%d,%d] %.3g" % (d["lo"], d["hi"], d["mean"]) for d in dy))
    slopes = {}
    for a_, b_ in ((16, 2000), (64, 2000), (256, 2000), (512, 2000), (2000, 32767), (8000, 32767)):
        src = abs4 if b_ <= 2047 else absB
        slopes["%d-%d" % (a_, b_)] = fitslope(np.arange(a_, b_ + 1), src[a_ - 1:b_])
    # dyadic-mean slope (robust to the cos modulation) on the 4096 grid
    dm = np.array([d["mean"] for d in dy[4:]]); dx = np.array([math.sqrt(d["lo"] * d["hi"]) for d in dy[4:]])
    slopes["dyadic_means_16-2047"] = fitslope(dx, dm)
    out["slopes"] = slopes
    log("  log-log slopes of |c_m|: " + " ; ".join("[%s] %.3f" % (k, v) for k, v in slopes.items()) + "   [hex: exactly m^-2 asymptotically]")
    S_B = float(absB.sum()); S_2000 = float(abs4[:2000].sum()); S_32767 = float(absB[:32767].sum())
    out["sum_abs_cm"] = dict(m_le_2000=S_2000, m_le_32767=S_32767, m_le_131071=S_B, hex_m_le_131071=HEX["sum_abs_cm"])
    log("  sum_{m<=2000} |c_m| = %.2f ; <=32767: %.2f ; <=131071: %.2f   [hex 2147]" % (S_2000, S_32767, S_B))
    # kink law (as in fourier_tail.py): theta* from 4 n_1(theta*) = (2R+1)^2
    def n1(t): d = 2 * math.sin(math.pi * abs(t - round(t)) / 4); return (1 - math.exp(-R * R * d * d / KAPPA ** 2)) / (4 * d * d)
    lo_, hi_ = 1e-4, 0.05
    for _ in range(100):
        mid = (lo_ + hi_) / 2
        if 4 * n1(mid) > NWIN: lo_ = mid
        else: hi_ = mid
    ts = (lo_ + hi_) / 2
    kink = {}
    for a_, b_ in ((512, 2000), (4000, 32767)):
        m = np.arange(a_, b_ + 1); y = m * m * aB[a_:b_ + 1]; x = -np.cos(2 * np.pi * m * ts)
        kink["%d-%d" % (a_, b_)] = dict(A=float((x * y).sum() / (x * x).sum()), corr=float(np.corrcoef(x, y)[0, 1]))
    out["kink"] = dict(theta_star=ts, fits=kink, hex_A=HEX["A_kink"], hex_theta_star=HEX["theta_star"])
    log("  kink law m^2 c_m -> -A cos(2 pi m theta*): theta* = %.6f [hex 0.00671]; " % ts + " ; ".join("[%s] A = %.0f corr %.4f" % (k, v["A"], v["corr"]) for k, v in kink.items()) + "   [hex A = 4190]")
    top = np.argsort(-abs4[12:2000])[:12] + 13
    out["largest_cm_13_2000"] = [(int(m), float(a4[m])) for m in top]
    log("  largest |c_m| for 13 <= m <= 2000: " + ", ".join("m=%d (%.1f)" % (m, a4[m]) for m in top))

    # ------------------------------------------------------------------ primes, character bookkeeping
    P, T, A, B = load_angles(4000000); n = len(P)
    out["n_rational_primes"] = int(n); out["n_prime_ideals"] = int(2 * n); out["x_max"] = int(P.max())
    pc = os.path.join(HERE, "dirichlet_square_prime_counts.npz")
    if os.path.exists(pc): c_exact = np.load(pc)["c_exact"]
    else:
        t0 = time.time(); c_exact = model_vec(T); np.savez(pc, P=P, T=T, c_exact=c_exact); log("  c(theta4) at the %d prime angles: %.0f s" % (n, time.time() - t0))
    log("== character bookkeeping (%d split primes, %d prime ideals) ==" % (n, 2 * n))
    z = A + 1j * B; u = z / np.abs(z); argp = np.angle(z)
    bk = {}
    for m in (1, 2, 3):
        bk["m%d" % m] = float(np.max(np.abs(np.exp(2j * np.pi * m * T) - np.conj(u ** (8 * m)))))
        log("  m=%d: max |e^{2 pi i m theta4(p)} - conj((p/|p|)^{8m})| = %.2e" % (m, bk["m%d" % m]))
    bk["odd_contrast_chi1"] = float(np.max(np.abs(np.exp(2j * np.pi * T) - np.conj(u ** 4))))
    log("  contrast: max |e^{2 pi i theta4} - conj((p/|p|)^4)| = %.2f  (chi_1 = the weight-5 form 4.5.b.a is NOT in the expansion; only chi_{2m})" % bk["odd_contrast_chi1"])
    cbar = model_vec((1 - T[:3000]) % 1.0); bk["evenness_max_dev"] = float(np.max(np.abs(cbar - c_exact[:3000])))
    log("  evenness: max |c(theta4(pbar)) - c(theta4(p))| over 3000 primes = %.2e  -> each conjugate pair contributes 2 c(theta4) q^-s" % bk["evenness_max_dev"])
    # Satake: a_p(4.9.b.a) = 2 p^4 cos(2 pi theta4); a_p(4.5.b.a)^2 = 2 p^4 (1 + cos 2 pi theta4)
    a8 = gauss_coeffs(2, 120); a4c = gauss_coeffs(1, 120); sat = {}
    for pp in (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101):
        i = int(np.where(P == pp)[0][0]); pred = 2 * pp ** 4 * math.cos(2 * math.pi * T[i]); pred5 = 2 * pp ** 4 * (1 + math.cos(2 * math.pi * T[i]))
        sat[pp] = dict(a_p_49ba=a8[pp], pred=pred, a_p_45ba_sq=a4c[pp] ** 2, pred_sq=pred5)
    bk["satake_49ba_max_rel_dev"] = max(abs(v["a_p_49ba"] - v["pred"]) / abs(v["a_p_49ba"]) for v in sat.values())
    bk["satake_45ba_sq_max_rel_dev"] = max(abs(v["a_p_45ba_sq"] - v["pred_sq"]) / max(1, v["a_p_45ba_sq"]) for v in sat.values())
    log("  Satake: a_p(4.9.b.a) = 2 p^4 cos(2 pi theta4) for p = 5..101: max rel dev %.1e (a_5 = %d, a_13 = %d) ; a_p(4.5.b.a)^2 = 2 p^4 (1 + cos 2 pi theta4): %.1e"
        % (bk["satake_49ba_max_rel_dev"], a8[5], a8[13], bk["satake_45ba_sq_max_rel_dev"]))
    out["bookkeeping"] = bk

    # ------------------------------------------------------------------ (b) D(s), P_m(s), identity, truncation
    log("== (b) D(s) and P_m(s) on the cached primes (both conjugates) ==")
    W = {s: 2.0 * P.astype(float) ** (-s) for s in S_LIST}
    D_exact = {s: float(np.dot(W[s], c_exact)) for s in S_LIST}
    pm_path = os.path.join(HERE, "dirichlet_square_Pm.npz")
    marks = sorted(set(M_REPORT) | {10, 100, 500, 4000, 8000, 16000})
    if os.path.exists(pm_path):
        dd = np.load(pm_path); Pm = {s: dd["Pm_%g" % s] for s in S_LIST}; interp = dd["interp"]; S_at = {int(k[1:]): dd[k] for k in dd.files if k.startswith("S")}
    else:
        t0 = time.time(); Pm = {s: np.zeros(MMAX + 1) for s in S_LIST}
        for s in S_LIST: Pm[s][0] = W[s].sum()
        interp = np.full(n, aB[0]); S_at = {}; CH = 256
        for lo in range(1, MMAX + 1, CH):
            hi = min(MMAX, lo + CH - 1); mm = np.arange(lo, hi + 1)
            C = np.cos(2 * np.pi * np.outer(T, mm))
            for s in S_LIST: Pm[s][lo:hi + 1] = W[s] @ C
            interp += 2 * (C @ aB[mm])
            for M in marks:
                if lo <= M <= hi: S_at[M] = interp - 2 * (C[:, M - lo + 1:] @ aB[M + 1:hi + 1])
        log("  P_m(s) for m <= %d (3 values of s) and S_M c at the primes: %.0f s" % (MMAX, time.time() - t0))
        np.savez(pm_path, interp=interp, **{"Pm_%g" % s: Pm[s] for s in S_LIST}, **{"S%d" % M: v for M, v in S_at.items()})
    out["D_exact"] = {str(s): D_exact[s] for s in S_LIST}; out["P0"] = {str(s): float(Pm[s][0]) for s in S_LIST}
    for s in S_LIST:
        log("  s=%.1f: D_exact = %.6f [hex %.6f] ; P_0 = %.6f [hex %.6f] ; D/P_0 = %.4f (c_0 = %.4f) ; D - c_0 P_0 = %.5f"
            % (s, D_exact[s], HEX["D_exact"]["%g" % s], Pm[s][0], HEX["P0"]["%g" % s], D_exact[s] / Pm[s][0], aB[0], D_exact[s] - aB[0] * Pm[s][0]))
    out["D_minus_c0P0"] = {str(s): float(D_exact[s] - aB[0] * Pm[s][0]) for s in S_LIST}
    err = interp - c_exact
    out["interp32767_err_at_primes"] = dict(rms=float(np.sqrt(np.mean(err ** 2))), max=float(np.max(np.abs(err))))
    log("  degree-32767 trig polynomial (262144-grid coefficients) at the prime angles: rms err %.2e, max err %.2e" % (out["interp32767_err_at_primes"]["rms"], out["interp32767_err_at_primes"]["max"]))
    log("  identity sum_p w_p S_M c(theta4(p)) = c_0 P_0 + 2 sum_{m<=M} c_m P_m (finite sums, same data):")
    out["identity_check"] = {}
    for s in S_LIST:
        for M in (50, 1000, 32767):
            lhs = float(np.dot(W[s], S_at[M] if M in S_at else interp)); rhs = float(aB[0] * Pm[s][0] + 2 * np.dot(aB[1:M + 1], Pm[s][1:M + 1]))
            out["identity_check"]["s%g_M%d" % (s, M)] = dict(lhs=lhs, rhs=rhs, diff=lhs - rhs)
            log("    s=%.1f M=%5d: lhs %.12f rhs %.12f diff %.1e" % (s, M, lhs, rhs, lhs - rhs))
    log("  truncation error |c_0 P_0 + 2 sum_{m<=M} c_m P_m - D_exact| (262144-grid coefficients; 4096-grid in brackets for M <= 2047):")
    tailabs = np.cumsum(np.abs(aB[1:MMAX + 1])[::-1])[::-1]   # tailabs[k] = sum_{k+1 <= m <= 32767} |c_m|
    tail_beyond = float(absB[MMAX:].sum())                    # sum_{m > 32767} |c_m| (to 131071)
    out["truncation"] = {}; DM = {}
    for s in S_LIST:
        partial = aB[0] * Pm[s][0] + 2 * np.concatenate([[0.0], np.cumsum(aB[1:MMAX + 1] * Pm[s][1:MMAX + 1])]); DM[s] = partial
        partial4 = a4[0] * Pm[s][0] + 2 * np.concatenate([[0.0], np.cumsum(a4[1:2048] * Pm[s][1:2048])])
        errs = partial - D_exact[s]; out["truncation"]["s%g" % s] = {}
        for M in M_REPORT:
            bound = 2 * Pm[s][0] * ((tailabs[M] if M < MMAX else 0.0) + tail_beyond)
            e4 = float(partial4[M] - D_exact[s]) if M <= 2047 else None
            out["truncation"]["s%g" % s][str(M)] = dict(partial=float(partial[M]), err=float(errs[M]), rel=float(errs[M] / D_exact[s]), trivial_bound=float(bound),
                                                       cancellation=float(bound / abs(errs[M])) if errs[M] != 0 else None, err_4096grid=e4, hex_rel=HEX["trunc_rel"]["%g" % s].get(str(M)))
            log("    s=%.1f M=%5d: partial %.6f  err %+.3e (rel %.2e [hex %s])  trivial bound %.3e (cancellation %.0fx)%s"
                % (s, M, partial[M], errs[M], errs[M] / D_exact[s], ("%.2e" % HEX["trunc_rel"]["%g" % s][str(M)]) if str(M) in HEX["trunc_rel"]["%g" % s] else "-", bound,
                   bound / abs(errs[M]) if errs[M] else float("nan"), "" if e4 is None else "  [4096: %+.3e]" % e4))
        rel = np.abs(errs / D_exact[s])
        for tol in (1e-2, 1e-3, 1e-4, 1e-5):
            ok = np.where(rel < tol)[0]; firstM = int(ok[0]) if len(ok) else None; stay = None
            for M0 in ok:
                if np.all(rel[M0:] < tol): stay = int(M0); break
            out["truncation"]["s%g" % s]["M_rel_below_%g" % tol] = dict(first=firstM, stays=stay)
            log("      rel err < %g first at M = %s, stays below from M = %s" % (tol, firstM, stay))
    log("  P_m(s), m >= 1: sizes (descriptive; the iid-angle sd is a scale, not the lattice null):")
    out["Pm_sizes"] = {}
    for s in S_LIST:
        sd_iid = math.sqrt(0.5 * np.sum(W[s] ** 2)); band = Pm[s][1:7]
        rms_lo = float(np.sqrt(np.mean(Pm[s][1:51] ** 2))); rms_hi = float(np.sqrt(np.mean(Pm[s][1001:2001] ** 2)))
        out["Pm_sizes"]["s%g" % s] = dict(P1_6=[float(x) for x in band], ratio_to_P0=[float(x / Pm[s][0]) for x in band], sd_iid=sd_iid, rms_m1_50=rms_lo, rms_m1001_2000=rms_hi,
                                         max_abs=float(np.max(np.abs(Pm[s][1:]))), argmax=int(np.argmax(np.abs(Pm[s][1:])) + 1))
        log("    s=%.1f: P_1..P_6 = %s ; |P_m|/P_0 = %s ; rms [1,50] %.4f [1001,2000] %.4f ; iid sd %.4f ; max |P_m| %.4f at m=%d"
            % (s, " ".join("%+.4f" % x for x in band), " ".join("%.3f" % abs(x / Pm[s][0]) for x in band), rms_lo, rms_hi, sd_iid, out["Pm_sizes"]["s%g" % s]["max_abs"], out["Pm_sizes"]["s%g" % s]["argmax"]))
    log("  completeness: tail sum_{q > 4e6} 2 c q^-s ~ c_0 E_1((s-1) log x) (PNT in the progression q = 1 mod 4, c -> c_0 by equidistribution):")
    out["tail"] = {}; x = float(P.max())
    for s in S_LIST:
        val = float(aB[0] * exp1((s - 1) * math.log(x))); out["tail"]["s%g" % s] = dict(estimate=val, rel=val / D_exact[s])
        log("    s=%.1f: tail ~ %.4e (relative %.2e of D_exact)" % (s, val, val / D_exact[s]))
    sel = P > 1000; est = float(exp1(0.5 * math.log(1000)) - exp1(0.5 * math.log(x)))
    out["pnt_check"] = dict(actual=float(np.sum(2.0 * P[sel] ** -1.5)), pnt=est)
    log("    PNT check: sum_{1000 < q <= x, q = 1 (4)} 2 q^-1.5 = %.5f vs E_1 difference %.5f" % (out["pnt_check"]["actual"], est))
    out["small_primes"] = dict(first=[int(q) for q in P[:8]], theta4=[float(t) for t in T[:8]], c=[float(v) for v in c_exact[:8]])
    log("  small-prime dominance: first primes q, theta4, c: " + " ; ".join("%d: %.4f -> %.1f" % (q, t, v) for q, t, v in zip(P[:8], T[:8], c_exact[:8])))
    for s in S_LIST:
        sh = [float(np.sum(W[s][P <= cut]) / Pm[s][0]) for cut in (100, 1000, 10000)]
        out["small_primes"]["share_s%g" % s] = sh; out["small_primes"]["weighted_mean_c_s%g" % s] = D_exact[s] / Pm[s][0]
        log("    s=%.1f: share of P_0 from q <= 100/1000/10000: %.3f/%.3f/%.3f ; q^-s-weighted mean of c = %.2f [hex %.2f] vs unweighted %.2f vs c_0 %.2f"
            % (s, sh[0], sh[1], sh[2], D_exact[s] / Pm[s][0], HEX["weighted_mean_c"]["%g" % s], c_exact.mean(), aB[0]))

    # ------------------------------------------------------------------ (c) L(2, chi_{2m}) three ways
    log("== (c) L(s, chi_{2m}) at s = 2: Euler product over prime ideals <= 4e6, lattice sum over Z[i], completed-function sum ==")
    s0 = 2.0; X = 4_000_000
    allp = primes_upto(X); inert = allp[allp % 4 == 3].astype(float)
    Rr = math.isqrt(X) + 1; ax = np.arange(-Rr, Rr + 1, dtype=np.int32)   # norms <= 2 Rr^2 = 8e6 < 2^31
    aa, bb = np.meshgrid(ax, ax, indexing="ij"); Nz = aa * aa + bb * bb; keep = (Nz > 0) & (Nz <= X)
    aa = aa[keep]; bb = bb[keep]; Nz = Nz[keep].astype(float); ang = np.arctan2(bb, aa); w2 = Nz ** (-s0); del keep
    log("  lattice points 0 < N(z) <= %d: %d (pi X = %.0f) ; inert primes q = 3 mod 4 <= X: %d" % (X, len(Nz), math.pi * X, len(inert)))
    out["L_check_s2"] = {}
    mp.mp.dps = 30
    ref = {0: float(mp.zeta(2) * mp.catalan)}
    for mm in (1, 2):
        acoef = gauss_coeffs(2 * mm, 4000); k = 8 * mm + 1
        # confirm (level, eps) = (4, +1) for this weight by A-independence of the completed function at s = k/2 + 1.3 i
        best = None
        for N_ in (4, 8, 16):
            for eps_ in (1, -1):
                Lf = ModularL(acoef, k, N_, eps_); s_ = mp.mpf(k) / 2 + 1.3j
                dev = abs(Lf.Lambda(s_, 1) - Lf.Lambda(s_, 1.4)) / abs(Lf.Lambda(s_, 1))
                if best is None or dev < best[0]: best = (float(dev), N_, eps_)
        Lf = ModularL(acoef, k, 4, +1); val = Lf.L(s0 + 4 * mm)
        direct = Lf.dirichlet_direct(s0 + 4 * mm)   # truncated at n <= 4000: absolutely convergent (Re s = 4m + 2 > (k+1)/2 = 4m + 1), tail ~ 1/4000
        ref[mm] = float(mp.re(val))
        out["L_check_s2"]["m%d_completed" % mm] = dict(weight=k, level_eps_best=best[1:], A_dependence=best[0], L=ref[mm], L_imag=float(mp.im(val)), dirichlet_direct_n_le_4000=float(direct))
        log("  chi_%d <-> weight %d level 4 CM form (1/4) sum z^%d q^N: A-independence best at (N, eps) = (%d, %+d) [%.1e]; L_mod(%d) smoothed = %.15f (Im %.1e); direct sum n <= 4000: %.10f"
            % (2 * mm, k, 8 * mm, best[1], best[2], best[0], int(s0 + 4 * mm), ref[mm], float(mp.im(val)), float(direct)))
    for mm in (0, 1, 2):
        lat = float(np.sum(np.cos(8 * mm * ang) * w2) / 4.0)
        chi = u ** (8 * mm); ps = P.astype(float) ** (-s0)
        logL = float(np.sum(-np.log(1 - chi * ps) - np.log(1 - np.conj(chi) * ps)).real)
        logL += float(np.sum(-np.log1p(-inert ** (-2 * s0)))) - math.log(1 - 2.0 ** (-s0))
        Pm2 = float(np.sum(2 * np.cos(8 * mm * argp) * ps))
        pp_terms = float(sum(np.sum((chi ** j * ps ** j).real * 2 / j) for j in range(2, 40)))
        inert_terms = float(np.sum(inert ** (-2 * s0))) + float(sum(np.sum(inert ** (-2 * j * s0)) / j for j in range(2, 40)))
        ram_terms = float(sum(2.0 ** (-j * s0) / j for j in range(1, 80)))
        recon = Pm2 + pp_terms + inert_terms + ram_terms
        out["L_check_s2"]["m%d" % mm] = dict(lattice_L=lat, euler_L=math.exp(logL), logL_euler=logL, Pm=Pm2, prime_power_terms=pp_terms, inert_terms=inert_terms, ramified_terms=ram_terms,
                                             recon_logL=recon, reference=ref[mm], reference_source=("zeta(2)*Catalan" if mm == 0 else "completed-function sum, weight %d level 4" % (8 * mm + 1)),
                                             dev_lattice=lat - ref[mm], dev_euler=math.exp(logL) - ref[mm], Pm_check=float(Pm[s0][mm] if mm else Pm[s0][0]))
        log("  m=%d (chi_%d, weight %d): L lattice = %.9f ; L Euler = %.9f ; reference %.9f (dev %.1e / %.1e) ; log L = %.9f = P_m(2) %.9f + prime powers %.9f + inert %.9f + ramified %.9f = %.9f"
            % (mm, 2 * mm, 8 * mm + 1, lat, math.exp(logL), ref[mm], lat - ref[mm], math.exp(logL) - ref[mm], logL, Pm2, pp_terms, inert_terms, ram_terms, recon))
    log("  [hex at s = 2: L(2, chi_2) = 1.15793535, L(2, chi_4) = 1.19702547, zeta_K(2) = 1.28519096 ; here zeta_K(2) = zeta(2) G = %.9f]" % ref[0])
    log("  chi_{2m}((1+i)) = ((1+i)/sqrt2)^{8m} = +1 (ramified factor (1 - 2^-s)^-1 for every m); chi_m((1+i)) = (-1)^m, so the odd characters would carry (1 + 2^-s)^-1")

    # ------------------------------------------------------------------ (d) statements (data-side facts only)
    out["statements"] = dict(
        convergence="D(s) converges absolutely for Re s > 1: |c| <= c(0) = 5400 and sum_p N(p)^-sigma < inf; the double series c_0 P_0 + 2 sum c_m P_m converges absolutely there because sum |c_m| = %.1f < inf and |P_m(s)| <= P_0(sigma)." % S_B,
        branch_point="P_0(s) = sum_{split} N(p)^-s = log(1/(s-1)) + O(1) as s -> 1+ (degree-1 primes of Q(i)), while each P_m, m >= 1, is log L(s, chi_{2m}) + (terms analytic for Re s > 1/2) and L(1, chi_{2m}) != 0 (no pole, no zero at s = 1 for a non-trivial unitary Hecke character); since c_0 = %.3f != 0, D(s) - c_0 log(1/(s-1)) would be bounded near s = 1 only given bounds on log L(s, chi_{2m}) uniform in m (not proved here); either way D has a logarithmic singularity at s = 1 and is not meromorphic there." % aB[0],
        meromorphy="D is not a finite combination of L-functions: it is an infinite superposition with coefficients c_m ~ -A cos(2 pi m theta*)/m^2, so continuation to 1/2 < Re s <= 1 would need GRH-type zero-free regions for every chi_{2m} uniformly in m, and Re s = 0 is the expected natural boundary (Landau-Walfisz mechanism; not proved).",
        meaning="'The Z[i]-resonance cycle statistics over primes are a superposition of GL(2) L-functions' is true exactly as the convergent half-plane identity above, for the CM (automorphically induced from GL(1)/Q(i)) forms of weight 8m+1, level 4, nebentypus chi_-4 (4.9.b.a for m = 1), and holds for ANY function of theta4 with summable Fourier coefficients. It says nothing about zeros of D, nothing about any single rule's dynamics, nothing beyond the ~1.0x model fit of item 2, nothing about RH or about Collatz convergence. Classification: instantiates (Hecke 1920 / Serre 1968 equidistribution via L-functions; Kubilius 1955 for Gaussian-prime sectors).")
    for k, v in out["statements"].items(): log("  (d) %s: %s" % (k, v))

    # ------------------------------------------------------------------ figure
    fig, ax_ = plt.subplots(1, 2, figsize=(14, 5.5))
    mB = np.arange(1, MMAX + 1); m4 = np.arange(1, 2001)
    ax_[0].loglog(mB, absB[:MMAX], ".", ms=1.5, color="0.6", label="|c_m|, grid 262144 (m <= 32767)")
    ax_[0].loglog(m4, abs4[:2000], ".", ms=2, color="C0", label="|c_m|, grid 4096 (m <= 2000)")
    xs = [math.sqrt(d["lo"] * d["hi"]) for d in dy]; ys = [d["mean"] for d in dy]
    ax_[0].loglog(xs, ys, "k-o", ms=4, lw=1.2, label="dyadic-bin mean (4096)")
    rr = np.array([30, 30000.0]); ax_[0].loglog(rr, 60 * (rr / 30.0) ** -2, "r--", lw=1, label="m^-2"); ax_[0].loglog(rr, 60 * (rr / 30.0) ** -1, "g:", lw=1, label="m^-1")
    ax_[0].set_xlabel("m"); ax_[0].set_ylabel("|c_m|"); ax_[0].set_title("Fourier coefficients of the square-lattice tongue count c(theta4)\nc_0 = %.2f, sum|c_m| = %.0f (hex 181.76, 2147)" % (aB[0], S_B)); ax_[0].legend(fontsize=8); ax_[0].set_ylim(1e-7, 200)
    Ms = np.arange(1, MMAX + 1)
    for s, col in zip(S_LIST, ("C3", "C1", "C2")):
        e = np.abs(DM[s][1:] - D_exact[s]) / D_exact[s]
        ax_[1].loglog(Ms, e, color=col, lw=0.9, label="s = %.1f : |c_0 P_0 + 2 sum_{m<=M} c_m P_m - D| / D" % s)
        ax_[1].loglog(Ms, 2 * Pm[s][0] * (np.concatenate([tailabs[1:], [0.0]]) + tail_beyond) / D_exact[s], color=col, ls="--", lw=0.7, label="s = %.1f : trivial bound 2 P_0 sum_{m>M} |c_m| / D" % s)
    for M in (50, 200, 1000): ax_[1].axvline(M, color="0.8", lw=0.6)
    ax_[1].set_xlabel("M (truncation of the character expansion)"); ax_[1].set_ylabel("relative error"); ax_[1].set_title("D(s) = c_0 P_0 + 2 sum c_m P_m on %d prime ideals of Z[i], N <= 4e6" % (2 * n)); ax_[1].legend(fontsize=7); ax_[1].set_ylim(1e-13, 10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "dirichlet_square.png"), dpi=130)
    with open(os.path.join(HERE, "dirichlet_square.json"), "w") as f: json.dump(out, f, indent=1, default=str)
    log("wrote dirichlet_square.png, dirichlet_square.json (%.0f s total)" % (time.time() - t_all))


if __name__ == "__main__":
    main()
