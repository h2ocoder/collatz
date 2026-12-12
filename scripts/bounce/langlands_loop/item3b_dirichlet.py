"""Item 3(b,c): the cycle-count Dirichlet series over split Eisenstein primes.

D(s) = sum_{p split, both conjugates} c(theta6(p)) N(p)^-s      (c = tongue-model count, item3a)
     = sum_m c_m P_m(s),   P_m(s) = sum_p e^{2 pi i m theta6(p)} N(p)^-s.

Character bookkeeping (verified numerically below): with chi_k(pi) = (pi/|pi|)^{6k},
  e^{2 pi i m theta6(pi)} = conj(chi_{2m}(pi)) = chi_{2m}(pi-bar),
so only the EVEN unit-trivial Hecke characters chi_{2m} = (pi/|pi|)^{12 m} occur, and summing a
prime with its conjugate makes every P_m(s) real:  P_m(s) = sum_{q = 1 mod 3} 2 cos(12 m arg pi_q) q^-s.

Computed on the 141,448 cached split primes <= 4e6 (scripts/bounce/hex_prime_angles_4000000.npz):
  * D_exact(s) with c evaluated exactly at each prime angle;
  * P_m(s) for m <= 32767 (65536-grid coefficients) and the trig-interpolant identity
    sum_p w_p S_M c(theta6(p)) = sum_{m<=M} c_m P_m(s) to roundoff;
  * truncation error |sum_{m<=M} c_m P_m(s) - D_exact(s)| vs M at s = 1.2, 1.5, 2.0, with the trivial
    bound 2 P_0(sigma) sum_{m>M} |c_m| for comparison;
  * size of P_m(s), m >= 1, relative to P_0(s) and to an iid-angle scale (descriptive only);
  * tail of D(s) beyond 4e6 (completeness of the cached set) by the PNT in the progression;
  * log L(s, chi_{2m}) from the Euler product over all prime ideals of Z[w] (split, inert, ramified)
    vs the lattice Dirichlet series (1/6) sum_z (z/|z|)^{12m} N(z)^-s at s = 2: checks the Euler
    factors chi((q)) = 1 (inert), chi((1-w)) = 1 (ramified, even index), and
    P_m(s) = log L(s, chi_{2m}) - 3^-s - sum_{q=2 mod 3} q^-2s - (prime-power terms).
Figure item3_fig.png: |c_m| decay (left) and truncation error vs M (right).
Writes item3b_results.json, item3_Pm.npz.
"""
import os, sys, json, math, time
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); BOUNCE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from item3a_fourier import model_count_vec, grid_and_coeffs

S_LIST = (1.2, 1.5, 2.0)
M_REPORT = (50, 200, 1000, 2000, 2047, 32767)


def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def main():
    out = {}
    grid4, cg4, cm4 = grid_and_coeffs(4096, os.path.join(HERE, "item3_grid_4096.npz"))
    grid6, cg6, cm6 = grid_and_coeffs(65536, os.path.join(HERE, "item3_grid_65536.npz"))
    a4 = cm4.real; a6 = cm6.real
    d = np.load(os.path.join(BOUNCE, "hex_prime_angles_4000000.npz")); P, T, A, B = d["P"], d["T"], d["A"], d["B"]
    pc = os.path.join(HERE, "item3_prime_counts.npz")
    if os.path.exists(pc): c_exact = np.load(pc)["c_exact"]
    else: c_exact = model_count_vec(T); np.savez(pc, P=P, T=T, c_exact=c_exact)
    n = len(P); out["n_rational_primes"] = int(n); out["n_prime_ideals"] = int(2 * n); out["x_max"] = int(P.max())

    # ---- character bookkeeping ----
    print("== character bookkeeping ==")
    z = A + B * np.exp(2j * np.pi / 3); u = z / np.abs(z)
    for m in (1, 2, 3):
        lhs = np.exp(2j * np.pi * m * T); rhs = np.conj(u ** (12 * m))
        out["max|e^{2pi i m theta6} - conj(chi_{2m})|_m%d" % m] = float(np.max(np.abs(lhs - rhs)))
        print("  m=%d: max |e^{2 pi i m theta6(p)} - conj((p/|p|)^{12m})| = %.2e" % (m, out["max|e^{2pi i m theta6} - conj(chi_{2m})|_m%d" % m]))
    # the odd characters chi_{2m+1} do NOT occur: e^{2 pi i m theta6} is never (p/|p|)^{6(2m+1)}
    out["max|e^{2pi i theta6} - conj(chi_1)|"] = float(np.max(np.abs(np.exp(2j * np.pi * T) - np.conj(u ** 6))))
    print("  for contrast, max |e^{2 pi i theta6} - conj((p/|p|)^6)| = %.2f (chi_1 is not in the expansion)" % out["max|e^{2pi i theta6} - conj(chi_1)|"])
    # evenness: c(theta6(p-bar)) = c(1 - theta6(p)) = c(theta6(p))
    cbar = model_count_vec((1 - T[:2000]) % 1.0)
    out["max|c(theta6(pbar)) - c(theta6(p))|_first2000"] = float(np.max(np.abs(cbar - c_exact[:2000])))
    print("  max |c(theta6(p-bar)) - c(theta6(p))| over 2000 primes = %.2e  (c is even, so each conjugate pair contributes 2 c(theta6) N(p)^-s)" % out["max|c(theta6(pbar)) - c(theta6(p))|_first2000"])
    # CM-form check: a_p(3.7.b.a) = pi^6 + pibar^6 for p = 7, 13 (LMFDB: a_7 = -286, a_13 = 506)
    for pp, want in ((7, -286), (13, 506)):
        i = int(np.where(P == pp)[0][0]); val = 2 * (z[i] ** 6).real
        out["a_%d_from_pi^6+pibar^6" % pp] = float(val)
        print("  p=%d: pi^6 + pibar^6 = %.6f (LMFDB 3.7.b.a a_p = %d) ; pi^12 + pibar^12 = %.3f" % (pp, val, want, 2 * (z[i] ** 12).real))

    # ---- D_exact and P_m(s) for m <= 32767 ----
    print("== D(s) and P_m(s) on the cached primes (both conjugates) ==")
    W = {s: 2.0 * P.astype(float) ** (-s) for s in S_LIST}
    D_exact = {s: float(np.dot(W[s], c_exact)) for s in S_LIST}
    MMAX = 32767
    pm_path = os.path.join(HERE, "item3_Pm.npz")
    if os.path.exists(pm_path):
        dd = np.load(pm_path); Pm = {s: dd["Pm_%g" % s] for s in S_LIST}; interp6 = dd["interp6"]; S_at_primes = {int(k[1:]): dd[k] for k in dd.files if k.startswith("S")}
    else:
        t0 = time.time()
        Pm = {s: np.zeros(MMAX + 1) for s in S_LIST}
        for s in S_LIST: Pm[s][0] = W[s].sum()
        interp6 = np.full(n, a6[0]); S_at_primes = {}
        marks = sorted(set(M_REPORT) | {10, 100, 500, 4000, 8000, 16000})
        CH = 256
        for lo in range(1, MMAX + 1, CH):
            hi = min(MMAX, lo + CH - 1); mm = np.arange(lo, hi + 1)
            C = np.cos(2 * np.pi * np.outer(T, mm))                # n x CH
            for s in S_LIST: Pm[s][lo:hi + 1] = W[s] @ C
            interp6 += 2 * (C @ a6[mm])
            for M in marks:
                if lo <= M <= hi:
                    S_at_primes[M] = interp6 - 2 * (C[:, M - lo + 1:] @ a6[M + 1:hi + 1])
        print("  P_m(s), m<=%d, 3 values of s, and S_M c at the primes: %.1f s" % (MMAX, time.time() - t0))
        np.savez(pm_path, interp6=interp6, **{"Pm_%g" % s: Pm[s] for s in S_LIST}, **{"S%d" % M: v for M, v in S_at_primes.items()})
    out["D_exact"] = D_exact
    out["P0"] = {s: float(Pm[s][0]) for s in S_LIST}
    for s in S_LIST:
        print("  s=%.1f: D_exact = %.6f ; P_0 = %.6f ; D_exact/P_0 = %.4f (c_0 = %.4f) ; D_exact - c_0 P_0 = %.5f" % (s, D_exact[s], Pm[s][0], D_exact[s] / Pm[s][0], a6[0], D_exact[s] - a6[0] * Pm[s][0]))
    out["D_minus_c0P0"] = {s: float(D_exact[s] - a6[0] * Pm[s][0]) for s in S_LIST}

    # interpolation error of the full 65536 interpolant at the primes
    err6 = interp6 - c_exact
    out["interp65536_err_at_primes"] = dict(rms=float(np.sqrt(np.mean(err6 ** 2))), max=float(np.max(np.abs(err6))))
    print("  full 65536-grid trig interpolant at the prime angles: rms err %.2e, max err %.2e" % (out["interp65536_err_at_primes"]["rms"], out["interp65536_err_at_primes"]["max"]))

    # ---- exact identity (finite sums): sum_p w_p S_M c(theta_p) == c_0 P_0 + 2 sum_{m=1}^M c_m P_m ----
    print("== identity sum_p w_p S_M c(theta6(p)) = sum_{|m|<=M} c_m P_m(s) (finite sums, both sides from the same data) ==")
    out["identity_check"] = {}
    for s in S_LIST:
        for M in (50, 1000, 32767):
            lhs = float(np.dot(W[s], S_at_primes[M] if M in S_at_primes else interp6))
            rhs = float(a6[0] * Pm[s][0] + 2 * np.dot(a6[1:M + 1], Pm[s][1:M + 1]))
            out["identity_check"]["s%g_M%d" % (s, M)] = dict(lhs=lhs, rhs=rhs, diff=lhs - rhs)
            print("  s=%.1f M=%5d: lhs %.10f rhs %.10f diff %.1e" % (s, M, lhs, rhs, lhs - rhs))

    # ---- truncation error vs M ----
    print("== truncation error |sum_{|m|<=M} c_m P_m(s) - D_exact(s)| ==")
    tailabs6 = np.cumsum(np.abs(a6[1:MMAX + 1])[::-1])[::-1]       # tailabs6[k] = sum_{m>=k+1} |c_m|
    out["truncation"] = {}
    DM = {}
    for s in S_LIST:
        partial = a6[0] * Pm[s][0] + 2 * np.concatenate([[0.0], np.cumsum(a6[1:MMAX + 1] * Pm[s][1:MMAX + 1])])  # index M
        DM[s] = partial
        errs = partial - D_exact[s]
        # 4096-grid version for M <= 2047 (the task's grid), using its own aliased coefficients
        partial4 = a4[0] * Pm[s][0] + 2 * np.concatenate([[0.0], np.cumsum(a4[1:2048] * Pm[s][1:2048])])
        out["truncation"]["s%g" % s] = {}
        for M in M_REPORT:
            bound = 2 * Pm[s][0] * (tailabs6[M] if M < MMAX else 0.0)
            e4 = float(partial4[M] - D_exact[s]) if M <= 2047 else None
            out["truncation"]["s%g" % s][M] = dict(partial=float(partial[M]), err=float(errs[M]), rel=float(errs[M] / D_exact[s]), trivial_bound=float(bound), err_4096grid=e4)
            print("  s=%.1f M=%5d: partial %.6f  err %+.3e (rel %.2e)  trivial bound 2P_0 sum_{m>M}|c_m| = %.3e%s" % (s, M, partial[M], errs[M], errs[M] / D_exact[s], bound, "" if e4 is None else "  [4096-grid coeffs: err %+.3e]" % e4))
        # first M with |rel err| < 1e-2, 1e-3, 1e-4
        rel = np.abs(errs / D_exact[s])
        for tol in (1e-2, 1e-3, 1e-4, 1e-5):
            ok = np.where(rel < tol)[0]; firstM = int(ok[0]) if len(ok) else None
            # require it to stay below from then on
            stay = None
            for M0 in ok:
                if np.all(rel[M0:] < tol): stay = int(M0); break
            out["truncation"]["s%g" % s]["M_rel_below_%g" % tol] = dict(first=firstM, stays=stay)
            print("    rel err < %g first at M = %s, and stays below from M = %s" % (tol, firstM, stay))

    # ---- size of P_m(s), m >= 1 ----
    print("== P_m(s), m>=1, relative sizes (descriptive; iid scale is NOT the lattice null) ==")
    out["Pm_sizes"] = {}
    for s in S_LIST:
        sd_iid = math.sqrt(0.5 * np.sum(W[s] ** 2))
        band1 = Pm[s][1:7]; rms_lo = float(np.sqrt(np.mean(Pm[s][1:51] ** 2))); rms_hi = float(np.sqrt(np.mean(Pm[s][1001:2001] ** 2)))
        out["Pm_sizes"]["s%g" % s] = dict(P1_6=[float(x) for x in band1], ratio_to_P0_1_6=[float(x / Pm[s][0]) for x in band1], sd_iid=sd_iid, rms_m1_50=rms_lo, rms_m1001_2000=rms_hi, max_abs_m_ge1=float(np.max(np.abs(Pm[s][1:]))), argmax=int(np.argmax(np.abs(Pm[s][1:])) + 1))
        print("  s=%.1f: P_1..P_6 = %s ; |P_m|/P_0 (m=1..6) = %s" % (s, " ".join("%+.4f" % x for x in band1), " ".join("%.4f" % abs(x / Pm[s][0]) for x in band1)))
        print("         rms|P_m| m in [1,50] %.4f ; [1001,2000] %.4f ; iid-angle sd sqrt(sum w^2/2) = %.4f ; max |P_m| (m>=1) %.4f at m=%d" % (rms_lo, rms_hi, sd_iid, out["Pm_sizes"]["s%g" % s]["max_abs_m_ge1"], out["Pm_sizes"]["s%g" % s]["argmax"]))

    # ---- tail of D(s) beyond x = 4e6 ----
    print("== completeness of the cached set: tail sum_{N(p) > 4e6} c N(p)^-s (PNT in the progression, c -> c_0 by equidistribution) ==")
    from scipy.special import exp1
    out["tail"] = {}
    x = float(P.max())
    for s in S_LIST:
        # sum over rational primes q = 1 mod 3, q > x, of 2 c_0 q^-s  ~ 2 c_0 (1/2) int_x^inf t^-s/log t dt = c_0 E_1((s-1) log x)
        val = float(a6[0] * exp1((s - 1) * math.log(x)))
        out["tail"]["s%g" % s] = dict(tail_estimate=val, rel=float(val / D_exact[s]))
        print("  s=%.1f: tail ~ c_0 E_1((s-1) log x) = %.4e (relative %.2e of D_exact)" % (s, val, val / D_exact[s]))
    # sanity: same PNT estimate for the cached range vs actual P_0 over (1000, x]
    sel = P > 1000
    est = float(exp1(0.5 * math.log(1000)) - exp1(0.5 * math.log(x)))
    out["pnt_check_s1.5_P0_over_1000_to_x"] = dict(actual=float(np.sum(2.0 * P[sel] ** -1.5)), pnt=est)
    print("  PNT check: sum_{1000<p<=x, p=1(3)} 2 p^-1.5 = %.5f vs E_1 difference %.5f" % (out["pnt_check_s1.5_P0_over_1000_to_x"]["actual"], est))
    # why D/P_0 is far below c_0 at these s: the weights are dominated by the smallest primes, which sit in the exclusion zone
    print("== small-prime dominance of the N(p)^-s weights ==")
    out["small_primes"] = dict(first_primes=[int(q) for q in P[:8]], theta6=[float(t) for t in T[:8]], c=[float(v) for v in c_exact[:8]])
    print("  first primes p, theta6, c: " + " ; ".join("%d: %.4f -> %.1f" % (q, t, v) for q, t, v in zip(P[:8], T[:8], c_exact[:8])))
    for s in S_LIST:
        for cut in (100, 1000, 10000):
            share = float(np.sum(W[s][P <= cut]) / Pm[s][0])
            out["small_primes"]["share_P0_p<=%d_s%g" % (cut, s)] = share
        print("  s=%.1f: share of P_0 carried by p <= 100 / 1000 / 10000: %.3f / %.3f / %.3f ; p^-s-weighted mean of c = %.2f vs unweighted %.2f vs c_0 %.2f" % (s, out["small_primes"]["share_P0_p<=100_s%g" % s], out["small_primes"]["share_P0_p<=1000_s%g" % s], out["small_primes"]["share_P0_p<=10000_s%g" % s], D_exact[s] / Pm[s][0], c_exact.mean(), a6[0]))

    # ---- log L(s, chi_{2m}) from the Euler product vs lattice Dirichlet series at s = 2 ----
    print("== L(s, chi_{2m}) at s=2: Euler product over all prime ideals (<= 4e6) vs lattice sum over Z[w] ==")
    s0 = 2.0
    allp = primes_upto(int(x)); inert = allp[allp % 3 == 2]
    # lattice sum: z = a + b w, N = a^2 - ab + b^2 <= X
    X = 4_000_000
    Rr = int(math.sqrt(X) * 2 / math.sqrt(3)) + 2
    a = np.arange(-Rr, Rr + 1, dtype=np.int32)
    aa, bb = np.meshgrid(a, a, indexing="ij"); Nz = aa * aa - aa * bb + bb * bb
    keep = (Nz > 0) & (Nz <= X); aa = aa[keep]; bb = bb[keep]; Nz = Nz[keep].astype(float)
    zz = aa + bb * np.exp(2j * np.pi / 3); uu = zz / np.abs(zz)
    out["L_check_s2"] = {}
    for m in (0, 1, 2):
        lat = np.sum(uu ** (12 * m) * Nz ** (-s0)).real / 6.0
        # Euler product: split (both conjugates), inert (N = q^2, chi = 1), ramified (N = 3, chi_{2m}((1-w)) = (-1)^{2m} = 1)
        chi_split = u ** (12 * m)
        logL = np.sum(-np.log(1 - chi_split * P ** (-s0)) - np.log(1 - np.conj(chi_split) * P ** (-s0))).real
        logL += np.sum(-np.log(1 - inert.astype(float) ** (-2 * s0)))
        logL += -math.log(1 - 3.0 ** (-s0))
        # prime-only sum and the exact decomposition
        Pm_s2 = float(np.sum(2 * np.cos(12 * m * np.angle(z)) * P ** (-s0)))
        pp_terms = sum(np.sum((chi_split ** j * P ** (-j * s0)).real * 2 / j) for j in range(2, 40))
        inert_terms = float(np.sum(inert.astype(float) ** (-2 * s0))) + sum(np.sum(inert.astype(float) ** (-2 * j * s0)) / j for j in range(2, 40))
        ram_terms = sum(3.0 ** (-j * s0) / j for j in range(1, 60))
        recon = Pm_s2 + pp_terms + inert_terms + ram_terms
        out["L_check_s2"]["m%d" % m] = dict(lattice_L=float(lat), euler_L=float(math.exp(logL)), logL_euler=float(logL), Pm=Pm_s2, prime_power_terms=float(pp_terms), inert_terms=inert_terms, ramified_terms=ram_terms, recon_logL=float(recon))
        print("  m=%d (chi_%d, weight %d): L lattice = %.8f ; L Euler = %.8f ; log L = %.8f = P_m(2) %.8f + prime powers %.8f + inert %.8f + ramified %.8f = %.8f" % (m, 2 * m, 12 * m + 1, lat, math.exp(logL), logL, Pm_s2, pp_terms, inert_terms, ram_terms, recon))
    zk2 = (math.pi ** 2 / 6) * 0.7813024128964862  # zeta(2) * L(2, chi_-3)
    out["zetaK2_reference"] = zk2
    print("  reference zeta_K(2) = zeta(2) L(2,chi_-3) = %.8f (lattice sum tail ~1/X)" % zk2)

    # ---- figure ----
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
    m4 = np.arange(1, 2001); m6 = np.arange(1, MMAX + 1)
    ax[0].loglog(m6, np.abs(a6[1:MMAX + 1]), ".", ms=1.5, color="0.6", label="|c_m|, grid 65536 (m ≤ 32767)")
    ax[0].loglog(m4, np.abs(a4[1:2001]), ".", ms=2, color="C0", label="|c_m|, grid 4096 (m ≤ 2000)")
    # dyadic means
    lo = 1; xs = []; ys = []
    while lo <= MMAX:
        hi = min(2 * lo - 1, MMAX); xs.append(math.sqrt(lo * hi)); ys.append(np.mean(np.abs(a6[lo:hi + 1]))); lo *= 2
    ax[0].loglog(xs, ys, "k-o", ms=4, lw=1.2, label="dyadic-bin mean (65536)")
    ref = np.array([30, 30000.0]); ax[0].loglog(ref, 60 * (ref / 30.0) ** -2, "r--", lw=1, label="∝ m⁻²")
    ax[0].loglog(ref, 60 * (ref / 30.0) ** -1, "g:", lw=1, label="∝ m⁻¹")
    ax[0].set_xlabel("m"); ax[0].set_ylabel("|c_m|"); ax[0].set_title("Fourier coefficients of the tongue-model count c(θ₆)"); ax[0].legend(fontsize=8); ax[0].set_ylim(1e-7, 200)
    Ms = np.arange(1, MMAX + 1)
    for s, col in zip(S_LIST, ("C3", "C1", "C2")):
        e = np.abs(DM[s][1:] - D_exact[s]) / D_exact[s]
        ax[1].loglog(Ms, e, color=col, lw=0.9, label="s = %.1f : |Σ_{|m|≤M} c_m P_m − D| / D" % s)
        ax[1].loglog(Ms, 2 * Pm[s][0] * np.concatenate([tailabs6[1:], [tailabs6[-1]]]) / D_exact[s], color=col, ls="--", lw=0.7, label="s = %.1f : trivial bound 2P₀Σ_{m>M}|c_m| / D" % s)
    for M in (50, 200, 1000): ax[1].axvline(M, color="0.8", lw=0.6)
    ax[1].set_xlabel("M (truncation of the character sum)"); ax[1].set_ylabel("relative error"); ax[1].set_title("D(s) = Σ_m c_m P_m(s): truncation error on 282,896 prime ideals ≤ 4·10⁶"); ax[1].legend(fontsize=7); ax[1].set_ylim(1e-13, 10)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "item3_fig.png"), dpi=130)
    print("wrote item3_fig.png")
    with open(os.path.join(HERE, "item3b_results.json"), "w") as f: json.dump(out, f, indent=1, default=str)
    print("wrote item3b_results.json")


if __name__ == "__main__":
    main()
