"""Zeros of the Hecke L-functions L(s, chi_m) of K = Q(sqrt-3), chi_m((alpha)) = (alpha/|alpha|)^{6m}.

chi_m is well defined on ideals (units are 6th roots of unity) and has trivial conductor, so
L(s, chi_m) = L_mod(s + 3m) where L_mod is the L-function of the CM newform
    f_m(tau) = sum_a alpha^{6m} q^{N(a)} = (1/6) sum_{z in Z[w], z != 0} z^{6m} q^{N(z)}
of weight k = 6m + 1 and nebentypus chi_{-3}.  The level is |D_K| * N(conductor) = 3 (NOT 27: the task
brief guessed 27; the functional-equation test below decides it numerically).  Coefficients are real
(a(n) = sum over a conjugate-closed shell), so f_m is self-dual and Lambda(s) = eps Lambda(k - s), eps = +-1.

Completed function via the standard smoothed sum (split the Mellin integral at y = A):
    Lambda(s) = N^{s/2} (2 pi)^{-s} Gamma(s) L_mod(s)
              = sum_n a(n) [ (c n)^{-s} Gamma(s, c n A) + eps (c n)^{-(k-s)} Gamma(k - s, c n / A) ],  c = 2 pi / sqrt(N).
Independence of A (and agreement with the absolutely convergent Dirichlet series at Re s = k - 1) is the
test of (N, eps).  Z(t) = Lambda(k/2 + i t) / |gamma(k/2 + i t)| is real (eps = +1) or imaginary (eps = -1);
zeros are bracketed by sign changes on a grid, refined by bisection, and re-verified with a different A.
Zero count is checked against N(T) = theta(T)/pi + S(T) - m_0/2, theta(T) = T log(sqrt N / 2 pi) + Im lnGamma(k/2 + iT).

Sanity check of the machinery: L(s, chi_{-3}) (odd Dirichlet character mod 3), whose completed function
Lambda(s) = (3/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi_{-3}) is computed the same way and compared with
mpmath.dirichlet (Hurwitz-zeta based, independent).  Dedekind zeta_K = zeta * L(., chi_{-3}); first zeros
14.1347... (zeta) and 8.0397... (L(., chi_{-3})).

Usage:  python -X utf8 hecke_L_zeros.py [m] [Tmax]      (defaults m = 1, Tmax = 40)
Output: hecke_L_zeros_m<m>.json  (zero list, FE test, count check), log to stdout.
"""
import sys, json, math, time
from math import isqrt
import mpmath as mp

mp.mp.dps = 30
HERE = "C:/repos/collatz/scripts/bounce"


# ----------------------------------------------------------------------------------------------
# exact Dirichlet coefficients a(n) = (1/6) sum_{N(z) = n} z^{6m}   (Eisenstein-integer arithmetic)
# ----------------------------------------------------------------------------------------------
def emul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)        # (a + b w)(c + d w), w^2 = -1 - w


def epow(z, e):
    r = (1, 0)
    while e:
        if e & 1: r = emul(r, z)
        z = emul(z, z); e >>= 1
    return r


def eis_coeffs(m, NMAX):
    """a[n] for 0 <= n <= NMAX, exact integers.  a[n] = (1/12) sum_{N(z)=n} (2 Re-part): Re(c + d w) = c - d/2."""
    acc = [0] * (NMAX + 1)
    R = isqrt(4 * NMAX // 3) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            n = x * x - x * y + y * y
            if 0 < n <= NMAX:
                c, d = epow((x, y), 6 * m)
                acc[n] += 2 * c - d
    a = [0] * (NMAX + 1)
    for n in range(1, NMAX + 1):
        assert acc[n] % 12 == 0, (n, acc[n])
        a[n] = acc[n] // 12
    return a


# ----------------------------------------------------------------------------------------------
# completed L-function of the weight-k form by the smoothed sum
# ----------------------------------------------------------------------------------------------
class ModularL:
    def __init__(self, a, k, N, eps):
        self.a, self.k, self.N, self.eps = a, k, N, eps
        self.c = 2 * mp.pi / mp.sqrt(N)

    def nterms(self, s, A):
        t = abs(mp.im(s))
        return int(math.ceil((t + 75) * max(A, 1 / A) / float(self.c))) + 2

    def Lambda(self, s, A=1):
        s = mp.mpc(s); k = self.k; c = self.c; a = self.a; eps = self.eps
        A = mp.mpf(A)
        M = min(self.nterms(s, A), len(a) - 1)
        tot = mp.mpc(0)
        for n in range(1, M + 1):
            if a[n] == 0: continue
            x = c * n
            tot += a[n] * (x ** (-s) * mp.gammainc(s, x * A) + eps * x ** (-(k - s)) * mp.gammainc(k - s, x / A))
        return tot

    def gamma_factor(self, s):
        return (mp.sqrt(self.N) / (2 * mp.pi)) ** s * mp.gamma(s)

    def L(self, s, A=1):
        return self.Lambda(s, A) / self.gamma_factor(s)

    def Z(self, t, A=1):
        """Real-valued Hardy function on the critical line Re s = k/2."""
        s = mp.mpf(self.k) / 2 + 1j * mp.mpf(t)
        v = self.Lambda(s, A) / abs(self.gamma_factor(s))
        return mp.re(v) if self.eps == 1 else mp.im(v)

    def theta(self, t):
        s = mp.mpf(self.k) / 2 + 1j * mp.mpf(t)
        return t * mp.log(mp.sqrt(self.N) / (2 * mp.pi)) + mp.im(mp.loggamma(s))

    def dirichlet_direct(self, s):
        """Absolutely convergent only for Re s > (k+1)/2; truncated at len(a)-1."""
        return mp.fsum(self.a[n] * mp.mpf(n) ** (-s) for n in range(1, len(self.a)) if self.a[n])


def find_zeros(Lf, Tmax, step=0.1, tol=1e-12, verifyA=1.3):
    """Sign changes of Z on a grid, bisection, independent re-evaluation with A = verifyA."""
    ts = [i * step for i in range(1, int(Tmax / step) + 1)]
    zs = [Lf.Z(t) for t in ts]
    zeros = []
    for i in range(len(ts) - 1):
        if zs[i] == 0:
            continue
        if (zs[i] > 0) != (zs[i + 1] > 0):
            lo, hi = mp.mpf(ts[i]), mp.mpf(ts[i + 1]); flo = zs[i]
            while hi - lo > tol:
                mid = (lo + hi) / 2; fm = Lf.Z(mid)
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            g = (lo + hi) / 2
            # independent verification: root of Z computed with another splitting point A
            lo2, hi2 = g - 1e-4, g + 1e-4
            f2lo, f2hi = Lf.Z(lo2, verifyA), Lf.Z(hi2, verifyA)
            ok = (f2lo > 0) != (f2hi > 0)
            g2 = None
            if ok:
                a_, b_ = lo2, hi2; fa = f2lo
                while b_ - a_ > tol:
                    mid = (a_ + b_) / 2; fm = Lf.Z(mid, verifyA)
                    if (fm > 0) == (fa > 0): a_, fa = mid, fm
                    else: b_ = mid
                g2 = (a_ + b_) / 2
            zeros.append(dict(gamma=float(g), gamma_A2=(float(g2) if g2 is not None else None),
                              bracket_verified=bool(ok), Z_at_zero=float(Lf.Z(g)),
                              Zslope=float((Lf.Z(g + 1e-6) - Lf.Z(g - 1e-6)) / 2e-6)))
    return ts, [float(z) for z in zs], zeros


# ----------------------------------------------------------------------------------------------
# sanity case: L(s, chi_{-3}),  Lambda(s) = (3/pi)^{(s+1)/2} Gamma((s+1)/2) L(s) = Lambda(1 - s)
# ----------------------------------------------------------------------------------------------
def chi3(n):
    r = n % 3
    return 0 if r == 0 else (1 if r == 1 else -1)


def Lambda_chi3(s, A=1):
    s = mp.mpc(s); A = mp.mpf(A)
    M = int(math.sqrt(3 * (abs(mp.im(s)) / 2 + 75) * max(A, 1 / A) / math.pi)) + 3
    tot = mp.mpc(0)
    for n in range(1, M + 1):
        ch = chi3(n)
        if ch == 0: continue
        x = mp.pi * n * n / 3
        tot += ch * n * (x ** (-(s + 1) / 2) * mp.gammainc((s + 1) / 2, x * A)
                         + x ** (-(2 - s) / 2) * mp.gammainc((2 - s) / 2, x / A))
    return tot


def gamma_chi3(s):
    return (3 / mp.pi) ** ((s + 1) / 2) * mp.gamma((s + 1) / 2)


def sanity_check():
    out = {}
    # 1. compare with mpmath.dirichlet at random points (independent evaluation via Hurwitz zeta)
    pts = [mp.mpc('0.7', '3.0'), mp.mpc('0.5', '8.0'), mp.mpc('0.3', '12.5'), mp.mpc('2.0', '0.0')]
    cmp = []
    for s in pts:
        mine = Lambda_chi3(s) / gamma_chi3(s)
        ref = mp.dirichlet(s, [0, 1, -1])
        cmp.append(dict(s=str(s), mine=str(mp.nstr(mine, 15)), mpmath=str(mp.nstr(ref, 15)), absdiff=float(abs(mine - ref))))
    out["L_chi3_vs_mpmath"] = cmp
    # independence of the splitting point A
    s = mp.mpc('0.5', '5.0')
    out["L_chi3_A_independence"] = float(abs(Lambda_chi3(s, 1) - Lambda_chi3(s, 1.4)))
    # 2. zeros of L(s, chi_{-3}) on the critical line up to 32
    def Zc(t): return mp.re(Lambda_chi3(mp.mpf('0.5') + 1j * mp.mpf(t)) / abs(gamma_chi3(mp.mpf('0.5') + 1j * mp.mpf(t))))
    ts = [0.1 * i for i in range(1, 321)]; zs = [Zc(t) for t in ts]
    zeros = []
    for i in range(len(ts) - 1):
        if (zs[i] > 0) != (zs[i + 1] > 0):
            lo, hi = mp.mpf(ts[i]), mp.mpf(ts[i + 1]); flo = zs[i]
            while hi - lo > 1e-12:
                mid = (lo + hi) / 2; fm = Zc(mid)
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            g = (lo + hi) / 2
            ref = mp.findroot(lambda t: mp.dirichlet(mp.mpf('0.5') + 1j * t, [0, 1, -1]), g)  # complex root in t; expect real
            zeros.append(dict(gamma=float(g), mpmath_refine_t=str(mp.nstr(ref, 15)), absL=float(abs(mp.dirichlet(mp.mpf('0.5') + 1j * g, [0, 1, -1])))))
    out["L_chi3_zeros"] = zeros
    out["zeta_zero_1"] = str(mp.nstr(mp.zetazero(1), 15))
    # Riemann-von Mangoldt style count for chi_{-3}: theta/pi with theta = T/2 log(3/pi) + Im lnGamma(3/4 + iT/2)... (1/2)*? use direct
    def theta_c(T):
        s = mp.mpf('0.5') + 1j * mp.mpf(T)
        return mp.im(mp.log((3 / mp.pi) ** ((s + 1) / 2)) + mp.loggamma((s + 1) / 2))
    out["L_chi3_count_check"] = [dict(T=T, found=sum(1 for z in zeros if z["gamma"] < T), theta_over_pi=float(theta_c(T) / mp.pi)) for T in (10, 20, 30)]
    return out


# ----------------------------------------------------------------------------------------------
def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    Tmax = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
    k = 6 * m + 1
    t0 = time.time()
    res = dict(m=m, k=k, dps=mp.mp.dps)

    print("== sanity check: L(s, chi_{-3}) and zeta ==")
    san = sanity_check(); res["sanity"] = san
    for c in san["L_chi3_vs_mpmath"]: print("  s=%s  mine=%s  mpmath=%s  |diff|=%.2e" % (c["s"], c["mine"], c["mpmath"], c["absdiff"]))
    print("  A-independence |Lambda(A=1)-Lambda(A=1.4)| = %.2e" % san["L_chi3_A_independence"])
    print("  zeros of L(s,chi_-3):", ", ".join("%.6f" % z["gamma"] for z in san["L_chi3_zeros"]))
    print("  |L(1/2+i gamma)| at them:", ", ".join("%.1e" % z["absL"] for z in san["L_chi3_zeros"]))
    print("  zeta zero 1 (mpmath):", san["zeta_zero_1"])
    print("  count check:", san["L_chi3_count_check"])

    print("== coefficients a(n) = (1/6) sum_{N(z)=n} z^%d ==" % (6 * m))
    NMAX = 20000 if m == 1 else 3000
    a = eis_coeffs(m, NMAX)
    res["coeffs_first_30"] = a[1:31]
    print("  a(1..20):", a[1:21])

    print("== functional-equation test: which (N, eps)? ==")
    s_test = mp.mpc(k - 1, 0) + mp.mpc(0, '0.7')     # inside the absolutely convergent region Re s = k-1 > (k+1)/2
    direct = None
    if m == 1:
        direct = ModularL(a, k, 3, 1).dirichlet_direct(mp.mpc(k - 1, 0))   # real s = 6: tail ~ 1/(2 NMAX^2) ~ 1e-9 relative
    fe = []
    for N in (3, 27):
        for eps in (1, -1):
            Lf = ModularL(a, k, N, eps)
            s4 = mp.mpc(4, '0.7') if m == 1 else mp.mpc(k / 2 + 0.5, '0.7')
            d_A = abs(Lf.Lambda(s4, 1) - Lf.Lambda(s4, 1.35)) / abs(Lf.Lambda(s4, 1))
            row = dict(N=N, eps=eps, relative_A_dependence_at_s=float(d_A), s=str(s4))
            if m == 1:
                Lv = Lf.L(mp.mpc(k - 1, 0))
                row["L_at_k_minus_1_smoothed"] = str(mp.nstr(Lv, 15)); row["L_at_k_minus_1_direct"] = str(mp.nstr(direct, 15))
                row["rel_diff_direct"] = float(abs(Lv - direct) / abs(direct))
            fe.append(row)
            print("  N=%2d eps=%+d : rel A-dependence %.2e" % (N, eps, d_A) + ("  L(6) smoothed %s vs direct %s (rel %.1e)" % (row.get("L_at_k_minus_1_smoothed"), row.get("L_at_k_minus_1_direct"), row.get("rel_diff_direct", float('nan'))) if m == 1 else ""))
    res["fe_test"] = fe
    best = min(fe, key=lambda r: r["relative_A_dependence_at_s"])
    N, eps = best["N"], best["eps"]
    res["N"], res["eps"] = N, eps
    print("  -> level N = %d, root number eps = %+d" % (N, eps))
    Lf = ModularL(a, k, N, eps)

    # central value and L(0, chi_m) = L_mod(3m), L'/L(0, chi_m)
    s_c = mp.mpf(k) / 2
    res["L_central_mod"] = str(mp.nstr(Lf.L(s_c), 15))
    s0 = mp.mpf(3 * m)
    Lam0 = Lf.Lambda(s0); dLam0 = mp.diff(lambda s: Lf.Lambda(s), s0)
    LpL0 = dLam0 / Lam0 - (mp.log(mp.sqrt(N) / (2 * mp.pi)) + mp.digamma(s0))
    res["L_at_0_chi"] = str(mp.nstr(Lf.L(s0), 15)); res["LprimeL_at_0_chi"] = float(mp.re(LpL0))
    print("  L_mod(k/2) = %s ; L(0,chi_m) = L_mod(%d) = %s ; (L'/L)(0,chi_m) = %.10f" % (res["L_central_mod"], 3 * m, res["L_at_0_chi"], res["LprimeL_at_0_chi"]))

    print("== zeros on the critical line, 0 < t <= %.1f ==" % Tmax)
    t1 = time.time()
    ts, zs, zeros = find_zeros(Lf, Tmax, step=0.1)
    print("  %d zeros in %.1fs" % (len(zeros), time.time() - t1))
    for i, z in enumerate(zeros):
        print("  gamma_%02d = %.10f   (A=1.3 recomputation %s; |diff| %s; Z'=%.3g)" % (
            i + 1, z["gamma"], ("%.10f" % z["gamma_A2"]) if z["gamma_A2"] is not None else "FAILED",
            ("%.1e" % abs(z["gamma"] - z["gamma_A2"])) if z["gamma_A2"] is not None else "-", z["Zslope"]))
    res["zeros"] = zeros; res["Zgrid_t"] = ts; res["Zgrid_Z"] = zs

    # count check: N(T) = theta(T)/pi + S(T) - m0/2
    m0 = 0 if eps == 1 else 1
    cnt = []
    for T in [5, 10, 15, 20, 25, 30, 35, 40]:
        if T > Tmax: break
        th = float(Lf.theta(T) / mp.pi)
        asym = (T / math.pi) * math.log(math.sqrt(N) * T / (2 * math.pi * math.e)) + (k - 1) / 4
        found = sum(1 for z in zeros if z["gamma"] < T)
        cnt.append(dict(T=T, found=found, theta_over_pi_minus_m0half=th - m0 / 2, asymptotic=asym - m0 / 2, S=found - (th - m0 / 2)))
        print("  T=%4.1f  found %2d   theta/pi - m0/2 = %.3f   asymptotic %.3f   S(T) = %+.3f" % (T, found, th - m0 / 2, asym - m0 / 2, found - (th - m0 / 2)))
    res["count_check"] = cnt
    res["runtime_s"] = time.time() - t0
    with open("%s/hecke_L_zeros_m%d.json" % (HERE, m), "w") as f:
        json.dump(res, f, indent=1)
    print("saved hecke_L_zeros_m%d.json  (%.1fs)" % (m, res["runtime_s"]))


if __name__ == "__main__":
    main()
