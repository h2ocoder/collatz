"""Explicit-formula test: the chi_m-weighted prime staircase of Q(i) against the zeros of L(s, chi_m).
Square-lattice port of scripts/bounce/hecke_explicit_formula.py (Q(sqrt-3)); same conventions, 4 <-> 6, 2m <-> 3m.

Staircase (full von Mangoldt function of L(s, chi_m), prime-ideal powers included; chi_m((alpha)) = (alpha/|alpha|)^{4m}):
    psi_m(x) = sum_{N(P)^j <= x} chi_m(P)^j log N(P)
  = sum_{split p = 1 mod 4, p^j <= x} 2 cos(4 m j arg pi_p) log p     (pi_p, pibar_p the two primes above p; chi(pibar) = conj chi(pi))
  + sum_{inert q = 3 mod 4, q^{2j} <= x} 2 log q                        (chi_m((q)) = (q/|q|)^{4m} = 1, N = q^2)
  + sum_{2^j <= x} (-1)^{m j} log 2                                     (ramified (1+i), chi_m = ((1+i)/sqrt2)^{4m} = (-1)^m)
Explicit formula (L entire, no pole; trivial zeros at s = -2m, -2m-1, ... from Gamma(s + 2m)):
    psi_m(x) = - sum_rho x^rho / rho - (L'/L)(0, chi_m) + sum_{j>=0} x^{-2m-j}/(2m+j)
Zeros rho = 1/2 +- i gamma from hecke_L_square_m<m>.json (self-dual: a(n) real).
Gaussian-smoothed version (sharp test of the zeros, converges with ~20 zeros):
    sum_a chi_m(a) Lambda(a) K_sigma(log x - log N(a)) = - sum_rho e^{sigma^2 rho^2 / 2} x^rho - sum_j e^{sigma^2 (2m+j)^2/2} x^{-2m-j}
    => psi_m^sigma(x)/sqrt x = -2 e^{sigma^2/8} sum_{gamma>0} e^{-sigma^2 gamma^2/2} cos(gamma log x + sigma^2 gamma/2) + trivial.
Also: periodogram of psi_m(x)/sqrt x in u = log x against the gamma_j; fraction of the sharp-staircase variance explained
by the first k zeros vs the GRH-plus-independence budget sum 2/|rho|^2; and (m = 2) the explicit-formula prediction of
the theta4 Weyl sum Re W_1 = sum_p cos(8 arg pi_p) (e^{2 pi i theta4} = conj chi_2(p), so the project's "m = 1" Weyl sum
of theta4 is the Hecke character chi_2 of this file; Im W_1 is a kinked function of arg and mixes all chi_m).

Conventions checked numerically on the cache gauss_prime_angles_4000000.npz (P, T = theta4, A, B; p = A + Bi, A > B > 0):
    theta4 = 1 - 4 arg(p)/pi ;  e^{2 pi i theta4} = conj chi_2(p) = e^{-8 i arg p} ;
    normalised Hecke eigenvalues  a_{4.5.b.a}(p)/(2 p^2) = cos(4 arg p) = -cos(pi theta4),  a_{4.9.b.a}(p)/(2 p^4) = cos(8 arg p) = cos(2 pi theta4),
so theta4 is (minus) the Satake angle of 4.9.b.a in turns and (1 - theta4) is twice... i.e. the Satake angle of 4.5.b.a is pi (1 - theta4).

Usage: python -X utf8 explicit_formula_square.py [m]
Outputs: explicit_formula_square_m<m>.json/.log/.png/_periodogram.png (+ _weyl.png for m = 2)
"""
import sys, os, json, math, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles  # noqa: E402
from gauss import gauss_rep  # noqa: E402

X = 4_000_000
_LOG = None


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s)
    if _LOG is not None:
        _LOG.write(s + "\n"); _LOG.flush()


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def gpow_re(a, b, e):
    """Re (a + bi)^e exactly (Python ints)."""
    r = (1, 0); z = (a, b)
    while e:
        if e & 1: r = (r[0] * z[0] - r[1] * z[1], r[0] * z[1] + r[1] * z[0])
        z = (z[0] * z[0] - z[1] * z[1], 2 * z[0] * z[1]); e >>= 1
    return r[0]


def build_staircase(m):
    P, T, A, B = load_angles(X)
    P = P.astype(np.int64); Af = A.astype(np.float64); Bf = B.astype(np.float64)
    assert np.all(A * A + B * B == P) and np.all(A > B) and np.all(B > 0)
    arg = np.arctan2(Bf, Af)                       # in (0, pi/4)
    small = primes_upto(int(math.isqrt(X)) + 1)
    q_inert = small[small % 4 == 3]
    norms, w, kind = [], [], []
    logp = np.log(P.astype(np.float64))
    j = 1
    while True:
        pj = P.astype(np.float64) ** j
        sel = pj <= X
        if not sel.any(): break
        norms.append(pj[sel]); w.append(2 * np.cos(4 * m * j * arg[sel]) * logp[sel]); kind.append(np.full(sel.sum(), 1 if j == 1 else 2))
        j += 1
    for q in q_inert:
        j = 1
        while q ** (2 * j) <= X:
            norms.append([float(q) ** (2 * j)]); w.append([2 * math.log(q)]); kind.append([3]); j += 1
    j = 1
    while 2 ** j <= X:
        norms.append([2.0 ** j]); w.append([(-1) ** (m * j) * math.log(2)]); kind.append([4]); j += 1
    norms = np.concatenate([np.asarray(v, float) for v in norms]); w = np.concatenate([np.asarray(v, float) for v in w])
    kind = np.concatenate([np.asarray(v, int) for v in kind])
    o = np.argsort(norms, kind="stable")
    return norms[o], w[o], kind[o], P, T, A, B, arg, len(q_inert)


def staircase_at(norms, cw, x):
    idx = np.searchsorted(norms, x, side="right")
    return np.where(idx > 0, cw[np.maximum(idx - 1, 0)], 0.0)


def periodogram(gg, u, yc, win):
    """|sum yc win e^{-i g u}|^2 / (sum win)^2 on the frequency grid gg, chunked to bound memory."""
    out = np.empty(len(gg)); yw = yc * win
    for i in range(0, len(gg), 400):
        F = np.exp(-1j * np.outer(gg[i:i + 400], u))
        out[i:i + 400] = np.abs(F @ yw) ** 2
    return out / win.sum() ** 2


def main():
    global _LOG
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    _LOG = open(os.path.join(HERE, "explicit_formula_square_m%d.log" % m), "w", encoding="utf-8")
    t0 = time.time()
    Z = json.load(open(os.path.join(HERE, "hecke_L_square_m%d.json" % m)))
    gam = np.array([z["gamma"] for z in Z["zeros"]]); eps = Z["eps"]; C0 = Z["LprimeL_at_0_chi"]; N_level = Z["N"]
    assert all(z["bracket_verified"] for z in Z["zeros"])
    say("m=%d: %d zeros of L(s, chi_%d) of Q(i) (weight %d, level %d, eps=%+d), (L'/L)(0,chi)=%.10f" % (m, len(gam), m, 4 * m + 1, N_level, eps, C0))
    norms, w, kind, P, T, A, B, arg, n_inert = build_staircase(m)
    cw = np.cumsum(w)
    out = dict(m=m, field="Q(i)", n_zeros=len(gam), gammas=gam.tolist(), eps=eps, LprimeL0=C0, level=N_level,
               n_split_primes=int(len(P)), n_prime_ideal_powers=int(len(norms)), n_split=int((kind == 1).sum()), n_split_powers=int((kind == 2).sum()),
               n_inert_primes=int(n_inert), n_inert_powers=int((kind == 3).sum()), n_ramified_powers=int((kind == 4).sum()))
    say("  prime-ideal powers of norm <= %d: %d  (split first powers %d = 2 x %d ideals, split higher powers %d, inert %d primes / %d powers, ramified %d powers)" % (
        X, len(norms), out["n_split"], len(P), out["n_split_powers"], n_inert, out["n_inert_powers"], out["n_ramified_powers"]))

    # ---------------- conventions: theta4 vs Hecke eigenvalues ----------------
    say("== conventions on the cache ==")
    assert np.allclose(T, (1 - 4 * arg / math.pi), atol=1e-12)
    e4 = np.exp(2j * math.pi * T); chi2 = np.exp(8j * arg)
    d_sat = float(np.abs(e4 - np.conj(chi2)).max())
    say("  theta4 = 1 - 4 arg(p)/pi: exact ; max |e^{2 pi i theta4} - conj chi_2(p)| = %.1e over %d primes" % (d_sat, len(P)))
    d1 = float(np.abs(np.cos(4 * arg) + np.cos(math.pi * T)).max()); d2 = float(np.abs(np.cos(8 * arg) - np.cos(2 * math.pi * T)).max())
    say("  a_{4.5.b.a}(p)/(2p^2) = cos(4 arg p) = -cos(pi theta4): max dev %.1e ; a_{4.9.b.a}(p)/(2p^4) = cos(8 arg p) = cos(2 pi theta4): max dev %.1e" % (d1, d2))
    # exact integer traces at the first split primes vs the coefficient list from hecke_L_square (q-expansion of 4.(4m+1).b.a)
    coeffs = Z["coeffs_first_30"]; tr = {}
    for p in (5, 13, 17, 29):
        a_exact = 2 * gpow_re(int(A[np.searchsorted(P, p)]), int(B[np.searchsorted(P, p)]), 4 * m)
        tr[p] = dict(trace_from_cache=a_exact, a_from_lattice=coeffs[p - 1], ok=(a_exact == coeffs[p - 1]))
    say("  traces pi^{4m} + pibar^{4m} from the cache vs a(p) of the newform: %s" % ", ".join("a(%d)=%d %s" % (p, v["trace_from_cache"], "ok" if v["ok"] else "MISMATCH") for p, v in tr.items()))
    out["conventions"] = dict(max_dev_e2pitheta4_vs_conj_chi2=d_sat, max_dev_cos4arg_vs_minus_cos_pi_theta4=d1, max_dev_cos8arg_vs_cos_2pi_theta4=d2, traces=tr)
    # Weyl sums of theta4 = Hecke sums of chi_{2k}
    Nn = len(P)
    S = {k: complex(np.sum(np.exp(2j * math.pi * k * T))) for k in (1, 2, 3, 4, 5, 6)}
    say("  sqrt(N)|W_k(theta4)| = |sum_p chi_{2k}(p)|/sqrt N, k=1..6: %s  (iid 0.886)" % " ".join("%.3f" % (abs(S[k]) / math.sqrt(Nn)) for k in S))
    # odd characters chi_1, chi_3, ... are NOT theta4 Weyl sums: sum_ideals chi_m = 2 sum_p cos(4 m arg)
    Wm = {mm: float(2 * np.sum(np.cos(4 * mm * arg))) for mm in range(1, 9)}
    say("  Hecke sums over ideals W_m = 2 sum_p cos(4 m arg p), m=1..8, / sqrt(2N): %s  (symmetric iid: N(0,1))" % " ".join("%+.3f" % (Wm[mm] / math.sqrt(2 * Nn)) for mm in Wm))
    out["weyl_theta4_sqrtN"] = {str(k): abs(S[k]) / math.sqrt(Nn) for k in S}; out["hecke_W_m_over_sqrt2N"] = {str(mm): Wm[mm] / math.sqrt(2 * Nn) for mm in Wm}

    # ---------------- decomposition at x = X ----------------
    for kk, name in ((1, "split_first_power"), (2, "split_powers"), (3, "inert"), (4, "ramified")):
        out["psi_part_at_X_" + name] = float(w[kind == kk].sum())
    out["psi_at_X_over_sqrtX"] = float(cw[-1] / math.sqrt(X))
    say("  psi_%d(X)/sqrt X = %.4f ; parts/sqrtX: split %.4f, split powers %.4f, inert %.4f, ramified %.4f" % (
        m, out["psi_at_X_over_sqrtX"], out["psi_part_at_X_split_first_power"] / math.sqrt(X), out["psi_part_at_X_split_powers"] / math.sqrt(X),
        out["psi_part_at_X_inert"] / math.sqrt(X), out["psi_part_at_X_ramified"] / math.sqrt(X)))

    # ---------------- sharp staircase on a log grid ----------------
    def analysis(u_lo, u_hi, J, tag):
        u = np.linspace(u_lo, u_hi, J); x = np.exp(u)
        y = staircase_at(norms, cw, x) / np.sqrt(x)
        rho = 0.5 + 1j * gam
        terms = -2 * np.real(np.exp(1j * np.outer(u, gam)) / rho)
        central = -2.0 if eps == -1 else 0.0
        triv = sum(np.exp(-(2 * m + j + 0.5) * u) / (2 * m + j) for j in range(0, 8))
        base = central - C0 * np.exp(-u / 2) + triv
        res = dict(tag=tag, u_lo=u_lo, u_hi=u_hi, J=J, var_y=float(np.var(y)), mean_y=float(np.mean(y)))
        ks = [k for k in (1, 2, 5, 10, len(gam)) if k <= len(gam)]
        res["by_k"] = []
        for k in ks:
            R = base + terms[:, :k].sum(axis=1)
            corr = float(np.corrcoef(y, R)[0, 1]); fve = float(1 - np.var(y - R) / np.var(y))
            fve_meanfree = float(1 - np.mean((y - R) ** 2) / np.mean((y - np.mean(y)) ** 2))
            res["by_k"].append(dict(k=k, corr=corr, frac_var_explained=fve, frac_var_explained_incl_mean=fve_meanfree, rms_resid=float(np.sqrt(np.mean((y - R) ** 2)))))
            say("  [%s] k=%2d: corr %.4f  FVE %.4f  (incl. mean %.4f)  rms resid %.4f" % (tag, k, corr, fve, fve_meanfree, res["by_k"][-1]["rms_resid"]))
        Tmax = gam.max() + 0.5
        tail = 2 * (1 / math.pi) * ((math.log(math.sqrt(N_level) * Tmax / (2 * math.pi)) + 1) / Tmax)   # int_T^inf (1/pi) log(sqrt(N) t/2pi) 2/t^2 dt
        budget = (2 / np.abs(rho) ** 2)
        res["variance_budget"] = dict(found=float(budget.sum()), tail_beyond_Tmax=float(tail),
                                      predicted_FVE_by_k=[dict(k=k, pred=float(budget[:k].sum() / (budget.sum() + tail))) for k in ks])
        say("  [%s] var(y) = %.4f ; GRH budget: found %.4f + tail %.4f ; predicted FVE by k: %s" % (
            tag, res["var_y"], budget.sum(), tail, ["%d:%.3f" % (d["k"], d["pred"]) for d in res["variance_budget"]["predicted_FVE_by_k"]]))
        gg = np.arange(0.2, 45.0, 0.01)
        yc = y - y.mean(); win = np.hanning(J)
        Pw = periodogram(gg, u, yc, win)
        pk = np.nonzero((Pw[1:-1] > Pw[:-2]) & (Pw[1:-1] > Pw[2:]))[0] + 1
        pk = pk[np.argsort(Pw[pk])[::-1]]
        peaks = []
        for i in pk[:12]:
            g = gg[i]; near = gam[np.argmin(np.abs(gam - g))]
            peaks.append(dict(gamma_peak=float(g), power=float(Pw[i]), nearest_zero=float(near), offset=float(g - near)))
        res["periodogram_peaks_hann"] = peaks; res["rayleigh_resolution"] = float(2 * math.pi / (u_hi - u_lo))
        say("  [%s] Rayleigh resolution dgamma = %.3f ; top periodogram peaks (Hann): %s" % (
            tag, res["rayleigh_resolution"], ["%.2f->%.2f(%+.2f)" % (p["gamma_peak"], p["nearest_zero"], p["offset"]) for p in peaks[:8]]))
        half = res["rayleigh_resolution"] / 2
        hits = sum(1 for p in peaks[:8] if abs(p["offset"]) < half)
        covered = np.zeros_like(gg, dtype=bool)
        for g in gam: covered |= np.abs(gg - g) < half
        res["peak_hits_top8"] = hits; res["chance_coverage"] = float(covered.mean())
        say("  [%s] top-8 peaks within +-%.3f of a zero: %d/8 (chance coverage of the axis %.2f)" % (tag, half, hits, covered.mean()))
        return u, y, terms, base, gg, Pw, res

    say("== sharp staircase psi_%d(x)/sqrt x vs -sum_rho x^rho/rho ==" % m)
    u1, y1, terms1, base1, gg, Pw1, res_main = analysis(math.log(1e3), math.log(X), 4000, "1e3..4e6")
    u2, y2, terms2, base2, gg2, Pw2, res_ext = analysis(math.log(10.0), math.log(X), 6000, "10..4e6")
    out["sharp_main"] = res_main; out["sharp_extended"] = res_ext

    # ---------------- Gaussian-smoothed test ----------------
    say("== Gaussian-smoothed staircase vs the zeros ==")
    logn = np.log(norms)
    smooth = []
    for sigma in (0.1, 0.2):
        u_hi = math.log(X) - 8 * sigma; u_lo = math.log(50.0)
        us = np.linspace(u_lo, u_hi, 700)
        lhs = np.empty_like(us)
        for i, uu in enumerate(us):
            lo, hi = np.searchsorted(logn, uu - 8 * sigma), np.searchsorted(logn, uu + 8 * sigma)
            dd = uu - logn[lo:hi]
            lhs[i] = np.sum(w[lo:hi] * np.exp(-dd * dd / (2 * sigma * sigma))) / (math.sqrt(2 * math.pi) * sigma)
        lhs /= np.exp(us / 2)
        damp = np.exp(-sigma ** 2 * gam ** 2 / 2)
        rhs = -2 * math.exp(sigma ** 2 / 8) * (np.cos(np.outer(us, gam) + sigma ** 2 * gam / 2) * damp).sum(axis=1)
        if eps == -1: rhs += -2 * math.exp(sigma ** 2 / 8)
        triv = -sum(math.exp(sigma ** 2 * (2 * m + j) ** 2 / 2) * np.exp(-(2 * m + j + 0.5) * us) for j in range(0, 6))
        rhs = rhs + triv
        err = lhs - rhs
        d = dict(sigma=sigma, u_lo=u_lo, u_hi=u_hi, n=len(us), rms_lhs=float(np.sqrt(np.mean(lhs ** 2))), rms_err=float(np.sqrt(np.mean(err ** 2))),
                 max_abs_err=float(np.abs(err).max()), corr=float(np.corrcoef(lhs, rhs)[0, 1]), damping_last_zero=float(damp[-1]),
                 rms_err_x_gt_1e3=float(np.sqrt(np.mean(err[us > math.log(1e3)] ** 2))), max_abs_err_x_gt_1e3=float(np.abs(err[us > math.log(1e3)]).max()),
                 argmax_err_x=float(math.exp(us[np.argmax(np.abs(err))])), max_abs_trivial_term=float(np.abs(triv).max()))
        smooth.append(dict(d=d, us=us, lhs=lhs, rhs=rhs))
        say("  smoothed sigma=%.2f: rms(lhs) %.4f, rms err %.2e, max |err| %.2e (at x=%.0f); x>1e3: rms %.2e max %.2e ; corr %.6f ; e^{-s^2 g_max^2/2} = %.1e ; max trivial-zero term %.1e" % (
            sigma, d["rms_lhs"], d["rms_err"], d["max_abs_err"], d["argmax_err_x"], d["rms_err_x_gt_1e3"], d["max_abs_err_x_gt_1e3"], d["corr"], d["damping_last_zero"], d["max_abs_trivial_term"]))
    out["smoothed"] = [s["d"] for s in smooth]

    # ---------------- m = 2: the theta4 Weyl sum W_1 (real part) from the explicit formula ----------------
    if m == 2:
        say("== theta4 Weyl sum W_1 = sum_p e^{2 pi i theta4} = sum_p conj chi_2(p) vs the explicit formula for chi_2 ==")
        e = np.exp(2j * np.pi * T)
        assert np.allclose(e.real, np.cos(8 * arg), atol=1e-9)
        Wre_obs = np.cumsum(e.real); Wim_obs = np.cumsum(e.imag); Nn_ = np.arange(1, len(P) + 1)
        ug = np.linspace(math.log(5.0), math.log(X), 20000); xg = np.exp(ug)
        rho = 0.5 + 1j * gam
        S_model = np.sqrt(xg) * (-2 * np.real(np.exp(1j * np.outer(ug, gam)) / rho).sum(axis=1)) - C0
        other = np.cumsum(np.where(kind != 1, w, 0.0))
        S_model -= staircase_at(norms, other, xg)
        S_obs = staircase_at(norms, np.cumsum(np.where(kind == 1, w, 0.0)), xg)

        def unit_weight(Sv):
            integ = np.concatenate([[0], np.cumsum(0.5 * (Sv[1:] / ug[1:] ** 2 + Sv[:-1] / ug[:-1] ** 2) * np.diff(ug))])
            return Sv / ug + integ
        twice_cos_model = unit_weight(S_model); twice_cos_obs_check = unit_weight(S_obs)
        rows = []
        for xe in (1e4, 1e5, 1e6, X):
            i = np.searchsorted(P, xe, side="right"); j = np.argmin(np.abs(xg - xe)); N_ = i
            rows.append(dict(x=xe, N=int(N_), ReW_obs_sum=float(Wre_obs[i - 1]), ImW_obs_sum=float(Wim_obs[i - 1]),
                             ReW_pred_sum=float(twice_cos_model[j] / 2), ReW_partialsum_check=float(twice_cos_obs_check[j] / 2),
                             sqrtN_absW_obs=float(abs(Wre_obs[i - 1] + 1j * Wim_obs[i - 1]) / math.sqrt(N_)),
                             sqrtN_ReW_obs=float(Wre_obs[i - 1] / math.sqrt(N_)), sqrtN_ReW_pred=float(twice_cos_model[j] / 2 / math.sqrt(N_)),
                             sqrtN_ImW_obs=float(Wim_obs[i - 1] / math.sqrt(N_))))
            say("  W_1(theta4) at x=%.0e (N=%d): sum cos obs %.1f, explicit-formula pred %.1f (partial-summation check on data %.1f); sqrtN|W| obs %.3f, Re obs %.3f pred %.3f, Im obs %.3f" % (
                xe, N_, rows[-1]["ReW_obs_sum"], rows[-1]["ReW_pred_sum"], rows[-1]["ReW_partialsum_check"], rows[-1]["sqrtN_absW_obs"], rows[-1]["sqrtN_ReW_obs"], rows[-1]["sqrtN_ReW_pred"], rows[-1]["sqrtN_ImW_obs"]))
        out["theta4_W1"] = rows
        fig, ax = plt.subplots(figsize=(9, 4))
        xx = P.astype(float)
        ax.plot(np.log(xx), Wre_obs / np.sqrt(Nn_), lw=0.8, label=r"observed $\mathrm{Re}\,\sum_p e^{2\pi i\theta_4}/\sqrt{N}$")
        ax.plot(ug, twice_cos_model / 2 / np.sqrt(np.maximum(1, np.interp(xg, xx, Nn_))), lw=0.8, label="explicit formula, %d zeros of $L(s,\\chi_2)$" % len(gam))
        ax.plot(np.log(xx), Wim_obs / np.sqrt(Nn_), lw=0.6, alpha=0.6, label=r"observed Im part (kinked, not a Hecke sum)")
        ax.axhline(0, color="k", lw=0.5); ax.set_xlim(math.log(1e3), math.log(X)); ax.set_ylim(-1.2, 1.2)
        ax.set_xlabel("log x"); ax.set_ylabel(r"$\sqrt{N}\,W_1$ components"); ax.legend(fontsize=8); ax.set_title(r"$\theta_4$ Weyl sum $W_1$ vs explicit formula for $\chi_2$ of $\mathbb{Q}(i)$ (4.9.b.a)")
        fig.tight_layout(); fig.savefig(os.path.join(HERE, "explicit_formula_square_m2_weyl.png"), dpi=130); plt.close(fig)

    # ---------------- figures ----------------
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    ax = axes[0]
    ax.plot(u1, y1, color="0.25", lw=0.7, label=r"$\psi_%d(x)/\sqrt{x}$ (prime-ideal powers, split+inert+ramified)" % m)
    ax.plot(u1, base1 + terms1[:, :10].sum(axis=1), color="C3", lw=1.0, label="explicit formula, first 10 zeros")
    ax.plot(u1, base1 + terms1.sum(axis=1), color="C0", lw=0.8, alpha=0.8, label="explicit formula, all %d zeros ($\\gamma<%.0f$)" % (len(gam), gam.max() + 0.5))
    ax.axhline(0, color="k", lw=0.5); ax.set_ylabel(r"$\psi_%d(x)/\sqrt{x}$" % m); ax.legend(fontsize=8, loc="upper right")
    ax.set_title(r"Hecke staircase of $\mathbb{Q}(i)$, $\chi_%d(\alpha)=(\alpha/|\alpha|)^{%d}$, vs $-\sum_\rho x^\rho/\rho$ (level %d, weight %d, $\varepsilon=%+d$)" % (m, 4 * m, N_level, 4 * m + 1, eps))
    ax = axes[1]
    s = smooth[0]
    ax.plot(s["us"], s["lhs"], color="0.25", lw=1.2, label=r"Gaussian-smoothed staircase, $\sigma=%.2f$ in $\log x$" % s["d"]["sigma"])
    ax.plot(s["us"], s["rhs"], color="C1", lw=0.8, ls="--", label=r"$-2e^{\sigma^2/8}\sum_\gamma e^{-\sigma^2\gamma^2/2}\cos(\gamma\log x+\sigma^2\gamma/2)$")
    ax.plot(s["us"], 20 * (s["lhs"] - s["rhs"]), color="C2", lw=0.6, label=r"residual $\times 20$ (rms %.1e)" % s["d"]["rms_err"])
    ax.axhline(0, color="k", lw=0.5); ax.set_xlabel(r"$\log x$"); ax.set_ylabel("smoothed"); ax.legend(fontsize=8, loc="upper right")
    ax.set_xlim(math.log(1e3), math.log(X))
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "explicit_formula_square_m%d.png" % m), dpi=130); plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
    for ax, (ggx, Pw, res, lab) in zip(axes, ((gg, Pw1, res_main, "x in [1e3, 4e6]  (Rayleigh %.2f)" % res_main["rayleigh_resolution"]), (gg2, Pw2, res_ext, "x in [10, 4e6]  (Rayleigh %.2f)" % res_ext["rayleigh_resolution"]))):
        ax.plot(ggx, Pw / Pw.max(), color="0.2", lw=0.9, label="Hann periodogram of $\\psi_%d(x)/\\sqrt{x}$ in $\\log x$, " % m + lab)
        for i, g in enumerate(gam):
            ax.axvline(g, color="C3", lw=0.8, alpha=0.7, label="zeros $\\gamma_j$ of $L(s,\\chi_%d)$" % m if i == 0 else None)
        ax.set_ylabel("normalised power"); ax.legend(fontsize=8, loc="upper right"); ax.set_xlim(0, 45)
    axes[1].set_xlabel(r"frequency $\gamma$ (radians per unit $\log x$)")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "explicit_formula_square_m%d_periodogram.png" % m), dpi=130); plt.close(fig)

    out["runtime_s"] = time.time() - t0
    with open(os.path.join(HERE, "explicit_formula_square_m%d.json" % m), "w") as f:
        json.dump(out, f, indent=1)
    say("saved explicit_formula_square_m%d.{json,log,png,_periodogram.png}  (%.0fs)" % (m, out["runtime_s"]))


if __name__ == "__main__":
    main()
