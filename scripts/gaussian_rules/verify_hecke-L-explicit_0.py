"""Skeptical verification of the "hecke-L-explicit" claim (scripts/gaussian_rules/hecke_L_square.py):
    L(s, chi_m) of Q(i), chi_m((alpha)) = (alpha/|alpha|)^{4m}, equals L(s + 2m, f_m) with f_m the weight-(4m+1),
    level-4, nebentypus chi_{-4} CM newform (LMFDB 4.5.b.a for m = 1, 4.9.b.a for m = 2), root number +1.

Independent checks (nothing below reuses the smoothed incomplete-gamma sum of the build agent):
  1. a(n) = (1/4) sum_{N(z)=n} z^{4m} recomputed by a fresh lattice enumeration, and compared with the
     Euler-product reconstruction from the prime-ideal description of chi_m (a(2^e) = (-4)^{me}; inert q:
     a(q^{2j}) = q^{4mj}, a(q^{odd}) = 0; split p: Hecke recursion from a(p) = pi^{4m} + pibar^{4m}).
  2. Level and sign by the theta transformation itself: f(i/(N y)) = eps (sqrt N y)^k f(i y) is tested
     pointwise on the imaginary axis for N in {4, 8, 16} and the y-independence of the ratio decides (N, eps).
     Theory: f_m = Theta_{A,P} with Gram matrix A = 2 I (even lattice Z[i], N(z) = (1/2) z^T A z), P = z^{4m}
     harmonic of degree 4m, so (Schoeneberg 1939) weight n/2 + deg P = 4m + 1, level of A = 4, character
     ((-1)^{n/2} det A / .) = (-4 / .) = chi_{-4}.
  3. Completed L-function by direct quadrature of the Mellin integral of the theta series (mp.quad), using
     the transformation from step 2 for the y < 1/sqrt N part: Lambda(s) = N^{s/2} [I(s) + eps N^{k/2 - s} I(k - s)],
     I(s) = int_{1/sqrt N}^inf f(iy) y^s dy/y.  Gives L_mod(k/2) (central value, vs LMFDB) and Z(t) at the first
     LMFDB zero gamma_1 (should vanish) and at gamma_1 +- 0.1 (should not).
  4. Conventions on the prime-angle cache: theta4 = 1 - 4 arg(p)/pi, e^{2 pi i theta4} = conj chi_2(p),
     a(p)/(2 p^{2m}) = cos(4 m arg p), on the first 2000 cached primes.
  5. dim S_5(Gamma_1(4)) = 1 from the Riemann-Roch dimension formula for Gamma_1(4) (g = 0, cusps 0, inf regular,
     1/2 irregular), to check the sentence "S_5(Gamma_1(4)) is one-dimensional and CM".
Output: verify_hecke-L-explicit_0.log / .json next to this file.
"""
import os, sys, json, math, time
from math import isqrt
import numpy as np
import mpmath as mp

mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss import gauss_rep  # noqa: E402
from gauss_prime_angles import load_angles  # noqa: E402

LOG = open(os.path.join(HERE, "verify_hecke-L-explicit_0.log"), "w", encoding="utf-8")


def say(*a):
    s = " ".join(str(v) for v in a); print(s); LOG.write(s + "\n"); LOG.flush()


# ---------- 1. coefficients two ways ----------
def lattice_coeffs(m, NMAX):
    """Fresh enumeration with Python complex-integer powers (independent of gpow in hecke_L_square.py)."""
    acc = [0] * (NMAX + 1); acc_im = [0] * (NMAX + 1)
    R = isqrt(NMAX)
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            n = x * x + y * y
            if 0 < n <= NMAX:
                re, im = 1, 0
                for _ in range(4 * m):
                    re, im = re * x - im * y, re * y + im * x
                acc[n] += re; acc_im[n] += im
    assert all(v == 0 for v in acc_im[1:])
    assert all(v % 4 == 0 for v in acc[1:])
    return [v // 4 for v in acc]


def factor(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f


def euler_coeffs(m, NMAX):
    """a(n) from the prime-ideal description of chi_m (multiplicative), no lattice sums."""
    k1 = 4 * m          # k - 1
    ap_cache = {}

    def a_pe(p, e):
        if p == 2: return (-4) ** (m * e)
        if p % 4 == 3: return 0 if e % 2 else p ** (k1 * (e // 2))
        if p not in ap_cache:
            A, B = gauss_rep(p); re, im = 1, 0
            for _ in range(k1): re, im = re * A - im * B, re * B + im * A
            ap_cache[p] = 2 * re
        ap = ap_cache[p]; a0, a1 = 1, ap
        for _ in range(e - 1): a0, a1 = a1, ap * a1 - p ** k1 * a0
        return a1 if e >= 1 else 1
    out = [0] * (NMAX + 1); out[1] = 1
    for n in range(2, NMAX + 1):
        v = 1
        for p, e in factor(n).items(): v *= a_pe(p, e)
        out[n] = v
    return out


# ---------- 2/3. theta series on the imaginary axis ----------
def f_iy(a, y, k):
    y = mp.mpf(y); tot = mp.mpf(0)
    for n in range(1, len(a)):
        if a[n]:
            t = a[n] * mp.exp(-2 * mp.pi * n * y)
            tot += t
            if n > 20 and abs(t) < mp.mpf(10) ** (-45) * max(1, abs(tot)): break
    return tot


def fricke_test(a, k, N, ys):
    """ratio f(i/(N y)) / ((sqrt N y)^k f(i y)) at several y; constant +-1 iff the FE holds with (N, eps)."""
    r = []
    for y in ys:
        lhs = f_iy(a, mp.mpf(1) / (N * mp.mpf(y)), k); rhs = (mp.sqrt(N) * mp.mpf(y)) ** k * f_iy(a, y, k)
        r.append(lhs / rhs)
    return r


def lambda_quad(a, k, N, eps, s):
    s = mp.mpc(s); y0 = 1 / mp.sqrt(N)
    I = lambda u: mp.quad(lambda y: f_iy(a, y, k) * y ** (u - 1), [y0, 1, 3, mp.inf])
    return N ** (s / 2) * (I(s) + eps * N ** (mp.mpf(k) / 2 - s) * I(k - s))


def gamma_factor(k, N, s):
    return (mp.sqrt(N) / (2 * mp.pi)) ** s * mp.gamma(s)


# ---------- 5. dimension formula for Gamma_1(4) ----------
def dim_S_gamma1_4(k):
    """Gamma_1(4): genus 0, no elliptic points, cusps 0 and inf regular, 1/2 irregular (Diamond-Shurman Thm 3.6.1 / 3.5.1)."""
    g, c_reg, c_irr = 0, 2, 1
    if k == 2: return g
    if k % 2 == 0:
        return (k - 1) * (g - 1) + (k // 2 - 1) * (c_reg + c_irr)
    if k == 1: return 0
    return (k - 1) * (g - 1) + (k // 2) * c_reg + ((k - 1) // 2) * c_irr - c_reg + c_reg - c_reg  # dim M - c_reg


def dim_M_gamma1_4(k):
    g, c_reg, c_irr = 0, 2, 1
    if k % 2 == 0:
        return (k - 1) * (g - 1) + (k // 2) * (c_reg + c_irr) if k >= 2 else 1
    if k == 1: return 1   # M_1(Gamma_1(4)) is spanned by theta^2 -- not from Riemann-Roch; included for the table only
    return (k - 1) * (g - 1) + (k * c_reg) // 2 + ((k - 1) // 2) * c_irr   # Diamond-Shurman Thm 3.6.1 (k >= 3 odd): (k/2) eps_reg + ((k-1)/2) eps_irr


def main():
    t0 = time.time(); res = {}
    NMAX = 3000
    for m in (1, 2):
        k = 4 * m + 1
        say("=" * 30, "m = %d, weight %d" % (m, k), "=" * 30)
        a = lattice_coeffs(m, NMAX); b = euler_coeffs(m, NMAX)
        same = all(a[n] == b[n] for n in range(1, NMAX + 1))
        res["m%d_lattice_vs_euler_NMAX%d" % (m, NMAX)] = bool(same)
        say("1. lattice-sum a(n) == Euler-product a(n) for n <= %d: %s ; a(1..20) = %s" % (NMAX, same, a[1:21]))
        # cross-check with the build agent's stored coefficients
        stored = json.load(open(os.path.join(HERE, "hecke_L_square_m%d.json" % m)))["coeffs_first_30"]
        res["m%d_matches_build_agent_first30" % m] = bool(stored == a[1:31])
        say("   build agent's coeffs_first_30 identical: %s" % (stored == a[1:31]))

        # 2. Fricke / theta-transformation test
        ys = [mp.mpf('0.3'), mp.mpf('0.45'), mp.mpf('0.6'), mp.mpf('0.9'), mp.mpf('1.3')]
        say("2. theta transformation f(i/(N y)) / ((sqrt N y)^k f(i y)) at y = %s" % [float(y) for y in ys])
        fr = {}
        for N in (4, 8, 16):
            r = fricke_test(a, k, N, ys)
            spread = float(max(abs(ri - r[0]) for ri in r))
            fr[N] = dict(ratios=[str(mp.nstr(ri, 12)) for ri in r], spread=spread)
            say("   N=%2d : ratios %s   spread %.1e" % (N, ", ".join(mp.nstr(ri, 10) for ri in r), spread))
        eps_from_theta = int(round(float(fr[4]["ratios"][0])))
        res["m%d_fricke" % m] = fr; res["m%d_eps_from_theta_N4" % m] = eps_from_theta
        say("   -> level 4 ratio constant = %+d (this IS the root number eps, since Lambda(s) = N^{s/2} int f(iy) y^s dy/y)" % eps_from_theta)

        # 3. quadrature Lambda: central value and first zero
        N, eps = 4, eps_from_theta
        sc = mp.mpf(k) / 2
        Lc = lambda_quad(a, k, N, eps, sc) / gamma_factor(k, N, sc)
        ref = json.load(open(os.path.join(HERE, "lmfdb_zeros_square.json")))
        g1 = mp.mpf(ref["m%d" % m][0]); cv = ref["m%d_central_value" % m]
        Zs = {}
        for t in (g1 - mp.mpf('0.1'), g1, g1 + mp.mpf('0.1')):
            s = sc + 1j * t
            Zs[str(mp.nstr(t, 12))] = mp.re(lambda_quad(a, k, N, eps, s) / abs(gamma_factor(k, N, s)))
        res["m%d_central_quadrature" % m] = str(mp.nstr(Lc, 15)); res["m%d_central_lmfdb" % m] = cv
        res["m%d_Z_near_gamma1_quadrature" % m] = {kk: float(v) for kk, v in Zs.items()}
        say("3. quadrature L_mod(k/2) = %s  (LMFDB %s, |diff| %.1e)" % (mp.nstr(Lc, 13), cv, abs(mp.re(Lc) - mp.mpf(cv))))
        say("   Z(t) by quadrature at gamma_1 - 0.1, gamma_1, gamma_1 + 0.1 (LMFDB gamma_1 = %s): %s" % (
            mp.nstr(g1, 12), ", ".join("%.3e" % float(v) for v in Zs.values())))
        # also: with the WRONG sign the quadrature Lambda must not vanish at gamma_1
        s = sc + 1j * g1
        Zw = mp.im(lambda_quad(a, k, N, -eps, s) / abs(gamma_factor(k, N, s)))
        res["m%d_Z_wrong_sign_at_gamma1" % m] = float(Zw)
        say("   with eps = %+d instead: Im-part Z at gamma_1 = %.3e (should be far from 0)" % (-eps, float(Zw)))

    # 4. cache conventions
    P, T, A, B = load_angles(4_000_000)
    n = 2000
    Pf = P[:n].astype(np.float64); Af = A[:n].astype(np.float64); Bf = B[:n].astype(np.float64); Tf = T[:n].astype(np.float64)
    arg = np.arctan2(Bf, Af)
    d1 = np.max(np.abs(Tf - (1 - 4 * arg / np.pi)))
    chi2 = (np.exp(1j * arg)) ** 8
    d2 = np.max(np.abs(np.exp(2j * np.pi * Tf) - np.conj(chi2)))
    # a(p)/(2p^{2m}) = cos(4 m arg p)
    devs = {}
    for m in (1, 2):
        aps = []
        for i in range(200):
            Ai, Bi = int(A[i]), int(B[i]); re, im = 1, 0
            for _ in range(4 * m): re, im = re * Ai - im * Bi, re * Bi + im * Ai
            aps.append(2 * re)
        aps = np.array(aps, dtype=np.float64)
        devs[m] = float(np.max(np.abs(aps / (2 * Pf[:200] ** (2 * m)) - np.cos(4 * m * arg[:200]))))
    res["cache_theta4_eq_1_minus_4arg_over_pi_maxdev"] = float(d1); res["cache_e2pi_theta4_eq_conj_chi2_maxdev"] = float(d2)
    res["cache_ap_over_2p2m_eq_cos4marg_maxdev"] = devs
    say("4. cache: max|theta4 - (1 - 4 arg p/pi)| = %.1e ; max|e^{2 pi i theta4} - conj chi_2(p)| = %.1e ; a(p)/(2p^{2m}) vs cos(4 m arg p): m=1 %.1e, m=2 %.1e  (first %d / 200 primes)" % (
        d1, d2, devs[1], devs[2], n))
    say("   NOTE: e^{2 pi i theta4} = conj chi_2(p), i.e. the project's theta4 'm = 1' Weyl sum is the Hecke sum of chi_2 (weight 9 form), not chi_1.")

    # 5. dimensions
    dims = {k: dict(M=dim_M_gamma1_4(k), S=dim_M_gamma1_4(k) - (2 if k % 2 else 3)) for k in range(2, 10)}
    res["dim_Gamma1_4"] = dims
    say("5. Gamma_1(4): dim M_k / S_k for k = 2..9: " + ", ".join("k=%d: %d/%d" % (k, v["M"], max(v["S"], 0)) for k, v in dims.items()))
    say("   -> S_5(Gamma_1(4)) is 1-dimensional and weights 1-4 have no cusp forms (S_1 = 0 since M_1 = C theta^2 is not cuspidal).")

    res["runtime_s"] = time.time() - t0
    json.dump(res, open(os.path.join(HERE, "verify_hecke-L-explicit_0.json"), "w"), indent=1)
    say("saved verify_hecke-L-explicit_0.{log,json}  (%.1fs)" % res["runtime_s"])


if __name__ == "__main__":
    main()
