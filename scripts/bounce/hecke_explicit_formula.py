"""Explicit-formula test: the chi_m-weighted prime staircase of Q(sqrt-3) against the zeros of L(s, chi_m).

Staircase (full von Mangoldt function of L(s, chi_m), prime-ideal powers included):
    psi_m(x) = sum_{N(P)^j <= x} chi_m(P)^j log N(P)
  = sum_{split p, p^j <= x} 2 cos(6 m j arg pi_p) log p           (pi_p, pibar_p the two primes above p)
  + sum_{inert q = 2 mod 3, q^{2j} <= x} 2 log q                    (chi_m((q)) = 1, N = q^2)
  + sum_{3^j <= x} (-1)^{m j} log 3                                 (ramified (1-w), chi_m = (-1)^m)
Explicit formula (L entire, no pole, trivial zeros at s = -3m, -3m-1, ...):
    psi_m(x) = - sum_rho x^rho / rho - (L'/L)(0, chi_m) + sum_{j>=0} x^{-3m-j}/(3m+j)
Zeros rho = 1/2 +- i gamma from hecke_L_zeros_m<m>.json (self-dual: chibar_m = chi_m o conj has the same L).
Gaussian-smoothed version (sharp test of the zeros, converges with ~20 zeros):
    sum_n chi Lambda(n) K_sigma(log x - log n) = - sum_rho e^{sigma^2 rho^2 / 2} x^rho + O(x^{-3m})
    => psi_m^sigma(x)/sqrt x = -2 e^{sigma^2/8} sum_{gamma>0} e^{-sigma^2 gamma^2/2} cos(gamma log x + sigma^2 gamma/2).
Also: periodogram of psi_m(x)/sqrt x in u = log x against the gamma_j, and (m = 2 only) the explicit-formula
prediction of the README's m = 1 Weyl sum Re W_1 = (1/N) sum_p cos(12 arg pi_p) (theta6 = {-12 arg(rep)/2pi}
makes README-m=1 the character chi_2 of this file; Im W_1 = sum_p sin(12 phi_p), phi_p the folded angle, is a
kinked function of arg pi and mixes all chi_m).

Usage: python -X utf8 hecke_explicit_formula.py [m]
Outputs: hecke_explicit_formula_m<m>.json/.png/_periodogram.png/_smoothed.png
"""
import sys, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = "C:/repos/collatz/scripts/bounce"
X = 4_000_000


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def build_staircase(m):
    d = np.load("%s/hex_prime_angles_4000000.npz" % HERE)
    P = d["P"].astype(np.int64); A = d["A"].astype(np.float64); B = d["B"].astype(np.float64)
    assert np.all(d["A"] * d["A"] - d["A"] * d["B"] + d["B"] * d["B"] == d["P"])
    arg = np.arctan2(B * math.sqrt(3) / 2, A - B / 2)
    small = primes_upto(int(math.isqrt(X)) + 1)
    q_inert = small[small % 3 == 2]
    norms, w, kind = [], [], []
    # split primes and their powers
    logp = np.log(P.astype(np.float64))
    j = 1
    while True:
        pj = P.astype(np.float64) ** j
        sel = pj <= X
        if not sel.any(): break
        norms.append(pj[sel]); w.append(2 * np.cos(6 * m * j * arg[sel]) * logp[sel]); kind.append(np.full(sel.sum(), 1 if j == 1 else 2))
        j += 1
    # inert primes: N = q^2, powers q^{2j}
    for q in q_inert:
        j = 1
        while q ** (2 * j) <= X:
            norms.append([float(q) ** (2 * j)]); w.append([2 * math.log(q)]); kind.append([3]); j += 1
    # ramified
    j = 1
    while 3 ** j <= X:
        norms.append([3.0 ** j]); w.append([(-1) ** (m * j) * math.log(3)]); kind.append([4]); j += 1
    norms = np.concatenate([np.asarray(v, float) for v in norms]); w = np.concatenate([np.asarray(v, float) for v in w])
    kind = np.concatenate([np.asarray(v, int) for v in kind])
    o = np.argsort(norms, kind="stable")
    return norms[o], w[o], kind[o], P, arg


def staircase_at(norms, cw, x):
    idx = np.searchsorted(norms, x, side="right")
    return np.where(idx > 0, cw[np.maximum(idx - 1, 0)], 0.0)


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    Z = json.load(open("%s/hecke_L_zeros_m%d.json" % (HERE, m)))
    gam = np.array([z["gamma"] for z in Z["zeros"]]); eps = Z["eps"]; C0 = Z["LprimeL_at_0_chi"]
    assert all(z["bracket_verified"] for z in Z["zeros"])
    print("m=%d: %d zeros, eps=%+d, (L'/L)(0,chi)=%.6f" % (m, len(gam), eps, C0))
    norms, w, kind, P, arg = build_staircase(m)
    cw = np.cumsum(w)
    out = dict(m=m, n_zeros=len(gam), gammas=gam.tolist(), eps=eps, LprimeL0=C0,
               n_prime_ideal_powers=int(len(norms)), n_split=int((kind == 1).sum()), n_split_powers=int((kind == 2).sum()),
               n_inert_powers=int((kind == 3).sum()), n_ramified_powers=int((kind == 4).sum()))
    # decomposition at x = X
    for kk, name in ((1, "split_first_power"), (2, "split_powers"), (3, "inert"), (4, "ramified")):
        out["psi_part_at_X_" + name] = float(w[kind == kk].sum())
    out["psi_at_X_over_sqrtX"] = float(cw[-1] / math.sqrt(X))
    print("  psi_%d(X)/sqrt X = %.4f ; parts/sqrtX: split %.4f, split powers %.4f, inert %.4f, ramified %.4f" % (
        m, out["psi_at_X_over_sqrtX"], out["psi_part_at_X_split_first_power"] / math.sqrt(X), out["psi_part_at_X_split_powers"] / math.sqrt(X),
        out["psi_part_at_X_inert"] / math.sqrt(X), out["psi_part_at_X_ramified"] / math.sqrt(X)))

    # ---------------- sharp staircase on a log grid ----------------
    def analysis(u_lo, u_hi, J, tag):
        u = np.linspace(u_lo, u_hi, J); x = np.exp(u)
        y = staircase_at(norms, cw, x) / np.sqrt(x)
        rho = 0.5 + 1j * gam
        terms = -2 * np.real(np.exp(1j * np.outer(u, gam)) / rho)        # J x nz : -2 Re x^{i gamma}/rho
        central = -2.0 if eps == -1 else 0.0                               # central zero rho = 1/2 if eps = -1
        base = central - C0 * np.exp(-u / 2)
        res = dict(tag=tag, u_lo=u_lo, u_hi=u_hi, J=J, var_y=float(np.var(y)), mean_y=float(np.mean(y)))
        ks = [k for k in (1, 2, 5, 10, len(gam)) if k <= len(gam)]
        res["by_k"] = []
        for k in ks:
            R = base + terms[:, :k].sum(axis=1)
            corr = float(np.corrcoef(y, R)[0, 1]); fve = float(1 - np.var(y - R) / np.var(y))
            fve_meanfree = float(1 - np.mean((y - R) ** 2) / np.mean((y - np.mean(y)) ** 2))
            res["by_k"].append(dict(k=k, corr=corr, frac_var_explained=fve, frac_var_explained_incl_mean=fve_meanfree, rms_resid=float(np.sqrt(np.mean((y - R) ** 2)))))
            print("  [%s] k=%2d: corr %.4f  FVE %.4f  (incl. mean %.4f)  rms resid %.4f" % (tag, k, corr, fve, fve_meanfree, res["by_k"][-1]["rms_resid"]))
        # GRH/independence prediction of the variance budget: sum 2/|rho|^2 over found zeros + density tail beyond Tmax
        Tmax = gam.max() + 0.5
        tail = 2 * (1 / math.pi) * ((math.log(math.sqrt(3) * Tmax / (2 * math.pi)) + 1) / Tmax)   # int_T^inf (1/pi) log(sqrt3 t/2pi) 2/t^2 dt
        budget = (2 / np.abs(rho) ** 2)
        res["variance_budget"] = dict(found=float(budget.sum()), tail_beyond_Tmax=float(tail),
                                      predicted_FVE_by_k=[dict(k=k, pred=float(budget[:k].sum() / (budget.sum() + tail))) for k in ks])
        print("  [%s] var(y) = %.4f ; GRH budget: found %.4f + tail %.4f ; predicted FVE by k: %s" % (
            tag, res["var_y"], budget.sum(), tail, ["%d:%.3f" % (d["k"], d["pred"]) for d in res["variance_budget"]["predicted_FVE_by_k"]]))
        # periodogram in u (mean removed, Hann window), direct DFT on a fine gamma grid
        gg = np.arange(0.2, 45.0, 0.01)
        yc = y - y.mean(); win = np.hanning(J)
        F = np.exp(-1j * np.outer(gg, u))
        Pw = np.abs(F @ (yc * win)) ** 2 / (win.sum() ** 2)
        Pr = np.abs(F @ yc) ** 2 / J ** 2
        # local maxima
        pk = np.nonzero((Pw[1:-1] > Pw[:-2]) & (Pw[1:-1] > Pw[2:]))[0] + 1
        pk = pk[np.argsort(Pw[pk])[::-1]]
        peaks = []
        for i in pk[:12]:
            g = gg[i]; near = gam[np.argmin(np.abs(gam - g))]
            peaks.append(dict(gamma_peak=float(g), power=float(Pw[i]), nearest_zero=float(near), offset=float(g - near)))
        res["periodogram_peaks_hann"] = peaks; res["rayleigh_resolution"] = float(2 * math.pi / (u_hi - u_lo))
        print("  [%s] Rayleigh resolution dgamma = %.3f ; top periodogram peaks (Hann): %s" % (
            tag, res["rayleigh_resolution"], ["%.2f->%.2f(%+.2f)" % (p["gamma_peak"], p["nearest_zero"], p["offset"]) for p in peaks[:8]]))
        # fraction of top-8 peaks within half the Rayleigh resolution of a computed zero (and a chance baseline)
        half = res["rayleigh_resolution"] / 2
        hits = sum(1 for p in peaks[:8] if abs(p["offset"]) < half)
        # chance: fraction of the gamma axis within +-half of some zero
        covered = np.zeros_like(gg, dtype=bool)
        for g in gam: covered |= np.abs(gg - g) < half
        res["peak_hits_top8"] = hits; res["chance_coverage"] = float(covered.mean())
        print("  [%s] top-8 peaks within +-%.3f of a zero: %d/8 (chance coverage of the axis %.2f)" % (tag, half, hits, covered.mean()))
        return u, y, terms, base, gg, Pw, Pr, res

    u1, y1, terms1, base1, gg, Pw1, Pr1, res_main = analysis(math.log(1e3), math.log(X), 4000, "1e3..4e6")
    u2, y2, terms2, base2, gg2, Pw2, Pr2, res_ext = analysis(math.log(10.0), math.log(X), 6000, "10..4e6")
    out["sharp_main"] = res_main; out["sharp_extended"] = res_ext

    # ---------------- Gaussian-smoothed test ----------------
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
        # trivial zeros (negligible): - sum_j e^{sigma^2 (3m+j)^2/2} x^{-3m-j} / sqrt x
        triv = -sum(math.exp(sigma ** 2 * (3 * m + j) ** 2 / 2) * np.exp(-(3 * m + j + 0.5) * us) for j in range(0, 6))
        rhs = rhs + triv
        err = lhs - rhs
        d = dict(sigma=sigma, u_lo=u_lo, u_hi=u_hi, n=len(us), rms_lhs=float(np.sqrt(np.mean(lhs ** 2))), rms_err=float(np.sqrt(np.mean(err ** 2))),
                 max_abs_err=float(np.abs(err).max()), corr=float(np.corrcoef(lhs, rhs)[0, 1]), damping_last_zero=float(damp[-1]),
                 rms_err_x_gt_1e3=float(np.sqrt(np.mean(err[us > math.log(1e3)] ** 2))), max_abs_err_x_gt_1e3=float(np.abs(err[us > math.log(1e3)]).max()),
                 argmax_err_x=float(math.exp(us[np.argmax(np.abs(err))])))
        smooth.append(dict(d=d, us=us, lhs=lhs, rhs=rhs))
        print("  smoothed sigma=%.2f: rms(lhs) %.4f, rms err %.2e, max |err| %.2e (at x=%.0f); x>1e3: rms %.2e max %.2e ; corr %.6f ; e^{-s^2 g_max^2/2} = %.1e" % (
            sigma, d["rms_lhs"], d["rms_err"], d["max_abs_err"], d["argmax_err_x"], d["rms_err_x_gt_1e3"], d["max_abs_err_x_gt_1e3"], d["corr"], d["damping_last_zero"]))
    out["smoothed"] = [s["d"] for s in smooth]

    # ---------------- m = 2: README's m=1 Weyl sum (real part) ----------------
    if m == 2:
        d = np.load("%s/hex_prime_angles_4000000.npz" % HERE); T6 = d["T"]
        e = np.exp(2j * np.pi * T6)
        assert np.allclose(e.real, np.cos(12 * arg), atol=1e-9)
        Wre_obs = np.cumsum(e.real); Wim_obs = np.cumsum(e.imag); Nn = np.arange(1, len(P) + 1)
        # explicit-formula prediction of S(x) = sum_{split p<=x} 2cos(12 arg) log p = psi_2(x) - inert - ramified - split powers,
        # then sum_{p<=x} 2 cos(12 arg) = int dS/log t  (partial summation on the model S)
        ug = np.linspace(math.log(7.0), math.log(X), 20000); xg = np.exp(ug)
        rho = 0.5 + 1j * gam
        S_model = np.sqrt(xg) * (-2 * np.real(np.exp(1j * np.outer(ug, gam)) / rho) .sum(axis=1)) - C0
        other = np.cumsum(np.where(kind != 1, w, 0.0))
        S_model -= staircase_at(norms, other, xg)                       # subtract inert + ramified + split-power parts (exact)
        S_obs = staircase_at(norms, np.cumsum(np.where(kind == 1, w, 0.0)), xg)
        # partial summation: sum_{p<=x} f(p) = S(x)/log x + int_2^x S(t)/(t log^2 t) dt   (in u: int S(u)/u^2 du)
        def unit_weight(S):
            integ = np.concatenate([[0], np.cumsum(0.5 * (S[1:] / ug[1:] ** 2 + S[:-1] / ug[:-1] ** 2) * np.diff(ug))])
            return S / ug + integ
        twice_cos_model = unit_weight(S_model); twice_cos_obs_check = unit_weight(S_obs)
        xs_eval = [1e4, 1e5, 1e6, X]
        rows = []
        for xe in xs_eval:
            i = np.searchsorted(P, xe, side="right"); j = np.argmin(np.abs(xg - xe))
            N_ = i
            rows.append(dict(x=xe, N=int(N_), ReW_obs_sum=float(Wre_obs[i - 1]), ImW_obs_sum=float(Wim_obs[i - 1]),
                             ReW_pred_sum=float(twice_cos_model[j] / 2), ReW_partialsum_check=float(twice_cos_obs_check[j] / 2),
                             sqrtN_absW_obs=float(abs(Wre_obs[i - 1] + 1j * Wim_obs[i - 1]) / math.sqrt(N_)),
                             sqrtN_ReW_obs=float(Wre_obs[i - 1] / math.sqrt(N_)), sqrtN_ReW_pred=float(twice_cos_model[j] / 2 / math.sqrt(N_)),
                             sqrtN_ImW_obs=float(Wim_obs[i - 1] / math.sqrt(N_))))
            print("  README W_1 at x=%.0e (N=%d): sum cos obs %.1f, explicit-formula pred %.1f (partial-summation check on data %.1f); sqrtN|W| obs %.3f, Re part obs %.3f pred %.3f, Im part obs %.3f" % (
                xe, N_, rows[-1]["ReW_obs_sum"], rows[-1]["ReW_pred_sum"], rows[-1]["ReW_partialsum_check"], rows[-1]["sqrtN_absW_obs"], rows[-1]["sqrtN_ReW_obs"], rows[-1]["sqrtN_ReW_pred"], rows[-1]["sqrtN_ImW_obs"]))
        out["readme_W1"] = rows
        # running comparison figure
        fig, ax = plt.subplots(figsize=(9, 4))
        xx = P.astype(float)
        ax.plot(np.log(xx), Wre_obs / np.sqrt(Nn), lw=0.8, label=r"observed $\mathrm{Re}\,\sum_p e^{2\pi i\theta_6}/\sqrt{N}$")
        ax.plot(ug, twice_cos_model / 2 / np.sqrt(np.maximum(1, np.interp(xg, xx, Nn))), lw=0.8, label="explicit formula, %d zeros of $L(s,\\chi_2)$" % len(gam))
        ax.plot(np.log(xx), Wim_obs / np.sqrt(Nn), lw=0.6, alpha=0.6, label=r"observed Im part (kinked, not a Hecke sum)")
        ax.axhline(0, color="k", lw=0.5); ax.set_xlim(math.log(1e3), math.log(X)); ax.set_ylim(-1.2, 1.2)
        ax.set_xlabel("log x"); ax.set_ylabel(r"$\sqrt{N}\,W_1$ components"); ax.legend(fontsize=8); ax.set_title("README m=1 Weyl sum vs explicit formula for $\\chi_2$")
        fig.tight_layout(); fig.savefig("%s/hecke_explicit_formula_m2_weyl.png" % HERE, dpi=130); plt.close(fig)

    # ---------------- figures ----------------
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    ax = axes[0]
    ax.plot(u1, y1, color="0.25", lw=0.7, label=r"$\psi_%d(x)/\sqrt{x}$ (prime-ideal powers, split+inert+ramified)" % m)
    ax.plot(u1, base1 + terms1[:, :10].sum(axis=1), color="C3", lw=1.0, label="explicit formula, first 10 zeros")
    ax.plot(u1, base1 + terms1.sum(axis=1), color="C0", lw=0.8, alpha=0.8, label="explicit formula, all %d zeros ($\\gamma<%.0f$)" % (len(gam), gam.max() + 0.5))
    ax.axhline(0, color="k", lw=0.5); ax.set_ylabel(r"$\psi_%d(x)/\sqrt{x}$" % m); ax.legend(fontsize=8, loc="upper right")
    ax.set_title(r"Hecke staircase of $\mathbb{Q}(\sqrt{-3})$, $\chi_%d(\alpha)=(\alpha/|\alpha|)^{%d}$, vs $-\sum_\rho x^\rho/\rho$ (level 3, weight %d, $\varepsilon=%+d$)" % (m, 6 * m, 6 * m + 1, eps))
    ax = axes[1]
    s = smooth[0]
    ax.plot(s["us"], s["lhs"], color="0.25", lw=1.2, label=r"Gaussian-smoothed staircase, $\sigma=%.2f$ in $\log x$" % s["d"]["sigma"])
    ax.plot(s["us"], s["rhs"], color="C1", lw=0.8, ls="--", label=r"$-2e^{\sigma^2/8}\sum_\gamma e^{-\sigma^2\gamma^2/2}\cos(\gamma\log x+\sigma^2\gamma/2)$")
    ax.plot(s["us"], 20 * (s["lhs"] - s["rhs"]), color="C2", lw=0.6, label=r"residual $\times 20$ (rms %.1e)" % s["d"]["rms_err"])
    ax.axhline(0, color="k", lw=0.5); ax.set_xlabel(r"$\log x$"); ax.set_ylabel("smoothed"); ax.legend(fontsize=8, loc="upper right")
    ax.set_xlim(math.log(1e3), math.log(X))
    fig.tight_layout(); fig.savefig("%s/hecke_explicit_formula_m%d.png" % (HERE, m), dpi=130); plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
    for ax, (ggx, Pw, res, lab) in zip(axes, ((gg, Pw1, res_main, "x in [1e3, 4e6]  (Rayleigh %.2f)" % res_main["rayleigh_resolution"]), (gg2, Pw2, res_ext, "x in [10, 4e6]  (Rayleigh %.2f)" % res_ext["rayleigh_resolution"]))):
        ax.plot(ggx, Pw / Pw.max(), color="0.2", lw=0.9, label="Hann periodogram of $\\psi_%d(x)/\\sqrt{x}$ in $\\log x$, " % m + lab)
        for i, g in enumerate(gam):
            ax.axvline(g, color="C3", lw=0.8, alpha=0.7, label="zeros $\\gamma_j$ of $L(s,\\chi_%d)$" % m if i == 0 else None)
        ax.set_ylabel("normalised power"); ax.legend(fontsize=8, loc="upper right"); ax.set_xlim(0, 45)
    axes[1].set_xlabel(r"frequency $\gamma$ (radians per unit $\log x$)")
    fig.tight_layout(); fig.savefig("%s/hecke_explicit_formula_m%d_periodogram.png" % (HERE, m), dpi=130); plt.close(fig)

    with open("%s/hecke_explicit_formula_m%d.json" % (HERE, m), "w") as f:
        json.dump(out, f, indent=1)
    print("saved hecke_explicit_formula_m%d.{json,png,_periodogram.png}" % m)


if __name__ == "__main__":
    main()
