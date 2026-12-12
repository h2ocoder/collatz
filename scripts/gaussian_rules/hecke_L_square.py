"""Zeros of the Hecke L-functions L(s, chi_m) of K = Q(i), chi_m((alpha)) = (alpha/|alpha|)^{4m}.
Square-lattice port of scripts/bounce/hecke_L_zeros.py (Q(sqrt-3), chi_m = (alpha/|alpha|)^{6m}).

chi_m is well defined on ideals (the units of Z[i] are the 4th roots of unity) and has trivial conductor, so
    L(s, chi_m) = sum_a chi_m(a) N(a)^{-s} = (1/4) sum_{z != 0} z^{4m} N(z)^{-s-2m} = L_mod(s + 2m),
where L_mod is the L-function of the CM newform
    f_m(tau) = (1/4) sum_{z in Z[i], z != 0} z^{4m} q^{N(z)} = sum_n a(n) q^n,   a(n) = (1/4) sum_{N(z) = n} z^{4m}  (real),
of weight k = 4m + 1 and nebentypus chi_{-4}.  Expected level |D_K| N(conductor) = 4 (LMFDB 4.5.b.a for m = 1,
4.9.b.a for m = 2); the functional-equation test below decides the level numerically among 4, 8, 16, 32 and
the root number eps among +-1.  Coefficients: a(p) = 2 p^{2m} cos(4m arg pi) for split p = 1 mod 4 (pi pibar = p),
a(q) = 0 for inert q = 3 mod 4 (a(q^2) = q^{4m}), a(2) = (-4)^m from z = (1+i) and associates ((1+i)^4 = -4).

Completed function via the standard smoothed sum (Mellin integral split at y = A):
    Lambda(s) = N^{s/2} (2 pi)^{-s} Gamma(s) L_mod(s)
              = sum_n a(n) [ (c n)^{-s} Gamma(s, c n A) + eps (c n)^{-(k-s)} Gamma(k - s, c n / A) ],  c = 2 pi / sqrt(N).
Independence of A (and agreement with the absolutely convergent Dirichlet series at Re s > (k+1)/2) is the
test of (N, eps).  Z(t) = Lambda(k/2 + i t) / |gamma(k/2 + i t)| is real (eps = +1) or imaginary (eps = -1);
zeros are bracketed by sign changes on a grid, refined by bisection to 1e-12, and re-verified with another A.
Zero count is checked against N(T) = theta(T)/pi + S(T) - m_0/2, theta(T) = T log(sqrt N / 2 pi) + Im lnGamma(k/2 + iT).

Sanity check of the machinery: L(s, chi_{-4}) (odd Dirichlet character mod 4), completed function
Lambda(s) = (4/pi)^{(s+1)/2} Gamma((s+1)/2) L(s, chi_{-4}) = Lambda(1 - s), computed the same way and compared with
mpmath.dirichlet (Hurwitz-zeta based, independent).  Dedekind zeta_K = zeta(s) L(s, chi_{-4}); first zeros
14.1347... (zeta) and 6.0209... (L(., chi_{-4})).

If lmfdb_zeros_square.json exists next to this file (written by hand from the LMFDB pages, keys "m1", "m2",
"chi_minus4", each a list of gamma values as shown on LMFDB), the computed zeros are compared with it.

Usage:  python -X utf8 hecke_L_square.py [m] [Tmax]      (defaults m = 1, Tmax = 40)
Output: hecke_L_square_m<m>.json  (zero list, FE test, count check, LMFDB comparison), hecke_L_square_m<m>.log,
        hecke_L_square_m<m>.png (Z(t) on the critical line with the zeros marked).
"""
import sys, os, json, math, time
from math import isqrt
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

mp.mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
_LOG = None


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s)
    if _LOG is not None:
        _LOG.write(s + "\n"); _LOG.flush()


# ----------------------------------------------------------------------------------------------
# exact Dirichlet coefficients a(n) = (1/4) sum_{N(z) = n} z^{4m}   (Gaussian-integer arithmetic)
# ----------------------------------------------------------------------------------------------
def gmul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c)


def gpow(z, e):
    r = (1, 0)
    while e:
        if e & 1: r = gmul(r, z)
        z = gmul(z, z); e >>= 1
    return r


def gauss_coeffs(m, NMAX):
    """a[n] for 0 <= n <= NMAX, exact integers.  The imaginary parts cancel over each conjugate-closed shell
    (asserted); the real parts sum to 4 a(n) because the four associates u z have (u z)^{4m} = z^{4m}."""
    acc_re = [0] * (NMAX + 1); acc_im = [0] * (NMAX + 1)
    R = isqrt(NMAX) + 1
    for x in range(-R, R + 1):
        x2 = x * x
        if x2 > NMAX: continue
        for y in range(-R, R + 1):
            n = x2 + y * y
            if 0 < n <= NMAX:
                c, d = gpow((x, y), 4 * m)
                acc_re[n] += c; acc_im[n] += d
    a = [0] * (NMAX + 1)
    for n in range(1, NMAX + 1):
        assert acc_im[n] == 0, (n, acc_im[n])
        assert acc_re[n] % 4 == 0, (n, acc_re[n])
        a[n] = acc_re[n] // 4
    return a


def coeff_checks(a, m):
    """Multiplicativity / Euler-factor checks of the exact coefficients against the prime-ideal description."""
    out = {}
    k = 4 * m + 1
    # a(2) = (-4)^m ; a(2^j) = (-4)^{m j}  (ramified: single ideal (1+i) of norm 2, chi((1+i)) = ((1+i)/sqrt2)^4 = -1)
    out["a2"] = a[2]; out["a2_expected"] = (-4) ** m
    out["a4_eq_a2sq"] = (a[4] == a[2] ** 2) if len(a) > 4 else None
    # inert q = 3 mod 4: a(q) = 0, a(q^2) = q^{4m}
    inert_ok = all(a[q] == 0 and (q * q > len(a) - 1 or a[q * q] == q ** (4 * m)) for q in (3, 7, 11, 19, 23, 31, 43) if q < len(a))
    out["inert_ok"] = bool(inert_ok)
    # split p = 1 mod 4: a(p) = pi^{4m} + pibar^{4m} = 2 Re pi^{4m}, from gauss.gauss_rep
    sys.path.insert(0, HERE)
    from gauss import gauss_rep  # noqa: E402
    split = {}
    for p in (5, 13, 17, 29, 37, 41, 53, 61, 73, 89, 97, 101):
        if p >= len(a): break
        A, B = gauss_rep(p); c, d = gpow((A, B), 4 * m)
        split[p] = dict(a=a[p], trace=2 * c, ok=(a[p] == 2 * c))
    out["split"] = split; out["split_ok"] = all(v["ok"] for v in split.values())
    # Hecke recursion a(p^2) = a(p)^2 - chi_{-4}(p) p^{k-1} at split p
    rec = all(a[p * p] == a[p] ** 2 - p ** (k - 1) for p in (5, 13, 17) if p * p < len(a))
    out["recursion_ok"] = bool(rec)
    # multiplicativity a(mn) = a(m) a(n) for coprime m, n
    out["mult_ok"] = bool(all(a[u * v] == a[u] * a[v] for u, v in ((2, 5), (5, 13), (2, 13), (9, 5), (4, 25), (3, 5)) if u * v < len(a)))
    return out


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
# sanity case: L(s, chi_{-4}),  Lambda(s) = (4/pi)^{(s+1)/2} Gamma((s+1)/2) L(s) = Lambda(1 - s)
# ----------------------------------------------------------------------------------------------
def chi4(n):
    r = n % 4
    return 0 if r % 2 == 0 else (1 if r == 1 else -1)


def Lambda_chi4(s, A=1):
    s = mp.mpc(s); A = mp.mpf(A)
    M = int(math.sqrt(4 * (abs(mp.im(s)) / 2 + 75) * max(A, 1 / A) / math.pi)) + 3
    tot = mp.mpc(0)
    for n in range(1, M + 1):
        ch = chi4(n)
        if ch == 0: continue
        x = mp.pi * n * n / 4
        tot += ch * n * (x ** (-(s + 1) / 2) * mp.gammainc((s + 1) / 2, x * A)
                         + x ** (-(2 - s) / 2) * mp.gammainc((2 - s) / 2, x / A))
    return tot


def gamma_chi4(s):
    return (4 / mp.pi) ** ((s + 1) / 2) * mp.gamma((s + 1) / 2)


def sanity_check(Tmax_chi=32.0):
    out = {}
    pts = [mp.mpc('0.7', '3.0'), mp.mpc('0.5', '8.0'), mp.mpc('0.3', '12.5'), mp.mpc('2.0', '0.0'), mp.mpc('1.0', '0.0')]
    cmp = []
    for s in pts:
        mine = Lambda_chi4(s) / gamma_chi4(s)
        ref = mp.dirichlet(s, [0, 1, 0, -1])
        cmp.append(dict(s=str(s), mine=str(mp.nstr(mine, 15)), mpmath=str(mp.nstr(ref, 15)), absdiff=float(abs(mine - ref))))
    out["L_chi4_vs_mpmath"] = cmp
    out["L_chi4_at_1_minus_pi_over_4"] = float(abs(Lambda_chi4(mp.mpf(1)) / gamma_chi4(mp.mpf(1)) - mp.pi / 4))   # Leibniz: L(1, chi_{-4}) = pi/4
    s = mp.mpc('0.5', '5.0')
    out["L_chi4_A_independence"] = float(abs(Lambda_chi4(s, 1) - Lambda_chi4(s, 1.4)))

    def Zc(t): return mp.re(Lambda_chi4(mp.mpf('0.5') + 1j * mp.mpf(t)) / abs(gamma_chi4(mp.mpf('0.5') + 1j * mp.mpf(t))))
    ts = [0.1 * i for i in range(1, int(Tmax_chi / 0.1) + 1)]; zs = [Zc(t) for t in ts]
    zeros = []
    for i in range(len(ts) - 1):
        if (zs[i] > 0) != (zs[i + 1] > 0):
            lo, hi = mp.mpf(ts[i]), mp.mpf(ts[i + 1]); flo = zs[i]
            while hi - lo > 1e-12:
                mid = (lo + hi) / 2; fm = Zc(mid)
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            g = (lo + hi) / 2
            ref = mp.findroot(lambda t: mp.dirichlet(mp.mpf('0.5') + 1j * t, [0, 1, 0, -1]), g)
            zeros.append(dict(gamma=float(g), mpmath_refine_t=str(mp.nstr(ref, 15)), absL=float(abs(mp.dirichlet(mp.mpf('0.5') + 1j * g, [0, 1, 0, -1])))))
    out["L_chi4_zeros"] = zeros
    out["zeta_zero_1"] = str(mp.nstr(mp.zetazero(1), 15))

    def theta_c(T):
        s = mp.mpf('0.5') + 1j * mp.mpf(T)
        return mp.im(mp.log((4 / mp.pi) ** ((s + 1) / 2)) + mp.loggamma((s + 1) / 2))
    out["L_chi4_count_check"] = [dict(T=T, found=sum(1 for z in zeros if z["gamma"] < T), theta_over_pi=float(theta_c(T) / mp.pi)) for T in (10, 20, 30)]
    return out


# ----------------------------------------------------------------------------------------------
def compare_with_lmfdb(m):
    """Append the LMFDB comparison to an existing hecke_L_square_m<m>.json (no recomputation).
    Usage: python hecke_L_square.py compare <m>."""
    global _LOG
    _LOG = open(os.path.join(HERE, "hecke_L_square_m%d.log" % m), "a", encoding="utf-8")
    res = json.load(open(os.path.join(HERE, "hecke_L_square_m%d.json" % m)))
    ref = json.load(open(os.path.join(HERE, "lmfdb_zeros_square.json")))
    key = "m%d" % m; zeros = res["zeros"]
    say("== LMFDB comparison (reference zeros copied from the LMFDB L-function pages, %s) ==" % ref.get("fetched"))
    if key in ref:
        rz = ref[key]; comp = []
        for i, g in enumerate(rz):
            if i < len(zeros):
                comp.append(dict(i=i + 1, lmfdb=g, computed=zeros[i]["gamma"], absdiff=abs(g - zeros[i]["gamma"])))
        res["lmfdb_comparison"] = dict(label=ref.get(key + "_label"), newform=ref.get(key + "_newform"), rows=comp,
                                       max_absdiff=max(c["absdiff"] for c in comp) if comp else None,
                                       central_value_lmfdb=ref.get(key + "_central_value"), central_value_computed=res.get("L_central_mod"),
                                       lmfdb_sign=ref.get(key + "_sign"), computed_eps=res.get("eps"))
        say("  LMFDB %s (= newform %s): %d reference zeros compared with the first %d computed, max |diff| = %.1e ; central value LMFDB %s vs computed %s" % (
            ref.get(key + "_label"), ref.get(key + "_newform"), len(comp), len(comp), res["lmfdb_comparison"]["max_absdiff"], ref.get(key + "_central_value"), res.get("L_central_mod")))
        for c in comp: say("    #%2d  LMFDB %-33s  computed %.10f  |diff| %.1e" % (c["i"], c["lmfdb"], c["computed"], c["absdiff"]))
    if m == 1 and ref.get("m1_eta_quotient"):
        # independent check of the coefficients: 4.5.b.a = eta(z)^4 eta(2z)^2 eta(4z)^4 = q prod (1-q^n)^4 (1-q^{2n})^2 (1-q^{4n})^4
        M = 30; poly = [0] * (M + 1); poly[0] = 1
        def mul_factor(poly, d, e):
            for _ in range(e):
                new = poly[:]
                for i in range(d, M + 1): new[i] -= poly[i - d]
                poly = new
            return poly
        for n in range(1, M + 1):
            poly = mul_factor(poly, n, 4); poly = mul_factor(poly, 2 * n, 2) if 2 * n <= M else poly; poly = mul_factor(poly, 4 * n, 4) if 4 * n <= M else poly
        eta = [0] + poly[:M]                      # shift by q^1
        ok = all(eta[n] == res["coeffs_first_30"][n - 1] for n in range(1, M + 1))
        res["eta_quotient_check"] = dict(product=ref["m1_eta_quotient"], first_30_match=bool(ok), eta_coeffs=eta[1:M + 1])
        say("  eta-quotient check (4.5.b.a = %s): first %d coefficients match the lattice sum (1/4) sum z^4 q^{N(z)}: %s" % (ref["m1_eta_quotient"].split(" (")[0], M, ok))
    if "chi_minus4" in ref and ref["chi_minus4"]:
        rz = ref["chi_minus4"]; cz = res["sanity"]["L_chi4_zeros"]
        comp = [dict(i=i + 1, lmfdb=g, computed=cz[i]["gamma"], absdiff=abs(g - cz[i]["gamma"])) for i, g in enumerate(rz) if i < len(cz)]
        res["lmfdb_comparison_chi4"] = dict(rows=comp, max_absdiff=max(c["absdiff"] for c in comp) if comp else None)
        say("  LMFDB L(s, chi_-4): %d zeros compared, max |diff| = %.1e" % (len(comp), res["lmfdb_comparison_chi4"]["max_absdiff"]))
    else:
        # independent check already in the json: mpmath.findroot on mp.dirichlet at each computed zero
        cz = res["sanity"]["L_chi4_zeros"]
        dev = max(abs(float(z["mpmath_refine_t"].strip("()").split()[0]) - z["gamma"]) for z in cz)
        res["chi4_zero_check"] = dict(n=len(cz), max_abs_dev_vs_mpmath_findroot=dev, first_zero=cz[0]["gamma"])
        say("  L(s, chi_-4): LMFDB page not retrievable (reCAPTCHA); independent check = mpmath.dirichlet + findroot at each of the %d zeros, max |dev| %.1e; first zero %.10f (expected 6.0209...)" % (len(cz), dev, cz[0]["gamma"]))
    with open(os.path.join(HERE, "hecke_L_square_m%d.json" % m), "w") as f:
        json.dump(res, f, indent=1)
    say("updated hecke_L_square_m%d.json with the LMFDB comparison" % m)


def main():
    global _LOG
    if len(sys.argv) > 1 and sys.argv[1] == "compare":
        compare_with_lmfdb(int(sys.argv[2]) if len(sys.argv) > 2 else 1); return
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    Tmax = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
    k = 4 * m + 1
    _LOG = open(os.path.join(HERE, "hecke_L_square_m%d.log" % m), "w", encoding="utf-8")
    t0 = time.time()
    res = dict(m=m, k=k, dps=mp.mp.dps, field="Q(i)", character="chi_m((alpha)) = (alpha/|alpha|)^{4m}", weight=k, nebentypus="chi_{-4}")

    say("== sanity check: L(s, chi_{-4}) and zeta ==")
    san = sanity_check(); res["sanity"] = san
    for c in san["L_chi4_vs_mpmath"]: say("  s=%s  mine=%s  mpmath=%s  |diff|=%.2e" % (c["s"], c["mine"], c["mpmath"], c["absdiff"]))
    say("  |L(1, chi_-4) - pi/4| = %.2e (Leibniz)" % san["L_chi4_at_1_minus_pi_over_4"])
    say("  A-independence |Lambda(A=1)-Lambda(A=1.4)| = %.2e" % san["L_chi4_A_independence"])
    say("  zeros of L(s,chi_-4):", ", ".join("%.10f" % z["gamma"] for z in san["L_chi4_zeros"]))
    say("  |L(1/2+i gamma)| at them:", ", ".join("%.1e" % z["absL"] for z in san["L_chi4_zeros"]))
    say("  zeta zero 1 (mpmath):", san["zeta_zero_1"])
    say("  count check:", san["L_chi4_count_check"])

    say("== coefficients a(n) = (1/4) sum_{N(z)=n} z^%d ==" % (4 * m))
    NMAX = 60000 if m == 1 else 12000
    t1 = time.time(); a = gauss_coeffs(m, NMAX)
    res["NMAX"] = NMAX; res["coeffs_first_30"] = a[1:31]
    cc = coeff_checks(a, m); res["coeff_checks"] = cc
    say("  a(1..24): %s   [%.1fs]" % (a[1:25], time.time() - t1))
    say("  a(2) = %d (expected (-4)^m = %d); inert a(q)=0, a(q^2)=q^{4m}: %s; split a(p) = pi^{4m}+pibar^{4m}: %s; Hecke recursion: %s; multiplicativity: %s" % (
        cc["a2"], cc["a2_expected"], cc["inert_ok"], cc["split_ok"], cc["recursion_ok"], cc["mult_ok"]))
    say("  split traces: " + ", ".join("a(%d)=%d" % (p, v["a"]) for p, v in cc["split"].items()))

    say("== functional-equation test: which (N, eps)? ==")
    # absolutely convergent Dirichlet series for Re s > (k+1)/2: use real s = k (tail ~ log(NMAX)/NMAX^2) and s = k - 1
    direct = {}
    for sv in (k, k - 0.5):
        direct[sv] = ModularL(a, k, 4, 1).dirichlet_direct(mp.mpf(sv))
    fe = []
    s_test = mp.mpc(k / 2 + 0.5, '0.7')
    for N in (4, 8, 16, 32):
        for eps in (1, -1):
            Lf = ModularL(a, k, N, eps)
            d_A = abs(Lf.Lambda(s_test, 1) - Lf.Lambda(s_test, 1.35)) / abs(Lf.Lambda(s_test, 1))
            row = dict(N=N, eps=eps, relative_A_dependence_at_s=float(d_A), s=str(s_test))
            for sv in direct:
                Lv = Lf.L(mp.mpf(sv))
                row["L_at_%g_smoothed" % sv] = str(mp.nstr(Lv, 15)); row["L_at_%g_direct" % sv] = str(mp.nstr(direct[sv], 15))
                row["rel_diff_direct_at_%g" % sv] = float(abs(Lv - direct[sv]) / abs(direct[sv]))
            fe.append(row)
            say("  N=%2d eps=%+d : rel A-dependence %.2e ; L(%g) smoothed vs direct rel %.1e ; L(%g) rel %.1e" % (
                N, eps, d_A, k, row["rel_diff_direct_at_%g" % k], k - 0.5, row["rel_diff_direct_at_%g" % (k - 0.5)]))
    res["fe_test"] = fe
    best = min(fe, key=lambda r: r["relative_A_dependence_at_s"])
    N, eps = best["N"], best["eps"]
    second = sorted(fe, key=lambda r: r["relative_A_dependence_at_s"])[1]
    res["N"], res["eps"] = N, eps
    res["fe_margin"] = dict(best=best["relative_A_dependence_at_s"], second=second["relative_A_dependence_at_s"], second_N=second["N"], second_eps=second["eps"])
    say("  -> level N = %d, root number eps = %+d  (best %.1e, runner-up N=%d eps=%+d at %.1e)" % (N, eps, best["relative_A_dependence_at_s"], second["N"], second["eps"], second["relative_A_dependence_at_s"]))
    Lf = ModularL(a, k, N, eps)

    s_c = mp.mpf(k) / 2
    res["L_central_mod"] = str(mp.nstr(Lf.L(s_c), 15))
    s0 = mp.mpf(2 * m)
    Lam0 = Lf.Lambda(s0); dLam0 = mp.diff(lambda s: Lf.Lambda(s), s0)
    LpL0 = dLam0 / Lam0 - (mp.log(mp.sqrt(N) / (2 * mp.pi)) + mp.digamma(s0))
    res["L_at_0_chi"] = str(mp.nstr(Lf.L(s0), 15)); res["LprimeL_at_0_chi"] = float(mp.re(LpL0))
    res["L_at_1_chi"] = str(mp.nstr(Lf.L(mp.mpf(2 * m + 1)), 15))
    say("  L_mod(k/2) = %s ; L(0,chi_m) = L_mod(%d) = %s ; (L'/L)(0,chi_m) = %.10f ; L(1,chi_m) = L_mod(%d) = %s" % (
        res["L_central_mod"], 2 * m, res["L_at_0_chi"], res["LprimeL_at_0_chi"], 2 * m + 1, res["L_at_1_chi"]))

    say("== zeros on the critical line, 0 < t <= %.1f ==" % Tmax)
    t1 = time.time()
    ts, zs, zeros = find_zeros(Lf, Tmax, step=0.1)
    say("  %d zeros in %.1fs" % (len(zeros), time.time() - t1))
    for i, z in enumerate(zeros):
        say("  gamma_%02d = %.10f   (A=1.3 recomputation %s; |diff| %s; Z'=%.3g)" % (
            i + 1, z["gamma"], ("%.10f" % z["gamma_A2"]) if z["gamma_A2"] is not None else "FAILED",
            ("%.1e" % abs(z["gamma"] - z["gamma_A2"])) if z["gamma_A2"] is not None else "-", z["Zslope"]))
    res["zeros"] = zeros; res["Zgrid_t"] = ts; res["Zgrid_Z"] = zs

    m0 = 0 if eps == 1 else 1
    cnt = []
    for T in [5, 10, 15, 20, 25, 30, 35, 40]:
        if T > Tmax: break
        th = float(Lf.theta(T) / mp.pi)
        asym = (T / math.pi) * math.log(math.sqrt(N) * T / (2 * math.pi * math.e)) + (k - 1) / 4
        found = sum(1 for z in zeros if z["gamma"] < T)
        cnt.append(dict(T=T, found=found, theta_over_pi_minus_m0half=th - m0 / 2, asymptotic=asym - m0 / 2, S=found - (th - m0 / 2)))
        say("  T=%4.1f  found %2d   theta/pi - m0/2 = %.3f   asymptotic %.3f   S(T) = %+.3f" % (T, found, th - m0 / 2, asym - m0 / 2, found - (th - m0 / 2)))
    res["count_check"] = cnt
    res["max_abs_S"] = max(abs(c["S"]) for c in cnt)

    # LMFDB comparison (reference zeros copied by hand from the LMFDB L-function pages)
    ref_file = os.path.join(HERE, "lmfdb_zeros_square.json")
    if os.path.exists(ref_file):
        ref = json.load(open(ref_file))
        key = "m%d" % m
        if key in ref:
            rz = ref[key]; comp = []
            for i, g in enumerate(rz):
                if i < len(zeros):
                    comp.append(dict(i=i + 1, lmfdb=g, computed=zeros[i]["gamma"], absdiff=abs(g - zeros[i]["gamma"])))
            res["lmfdb_comparison"] = dict(label=ref.get(key + "_label"), rows=comp, max_absdiff=max(c["absdiff"] for c in comp) if comp else None)
            say("  LMFDB %s: %d reference zeros compared, max |diff| = %.1e" % (ref.get(key + "_label"), len(comp), res["lmfdb_comparison"]["max_absdiff"]))
            for c in comp: say("    #%d  LMFDB %s  computed %.10f  diff %.1e" % (c["i"], c["lmfdb"], c["computed"], c["absdiff"]))
        if "chi_minus4" in ref:
            rz = ref["chi_minus4"]; cz = san["L_chi4_zeros"]
            comp = [dict(i=i + 1, lmfdb=g, computed=cz[i]["gamma"], absdiff=abs(g - cz[i]["gamma"])) for i, g in enumerate(rz) if i < len(cz)]
            res["lmfdb_comparison_chi4"] = dict(rows=comp, max_absdiff=max(c["absdiff"] for c in comp) if comp else None)
            say("  LMFDB L(s, chi_-4): %d zeros compared, max |diff| = %.1e" % (len(comp), res["lmfdb_comparison_chi4"]["max_absdiff"]))

    # figure: Z(t) with zeros
    fig, ax = plt.subplots(figsize=(11, 3.6))
    ax.plot(ts, zs, color="0.25", lw=0.9, label=r"$Z(t)=\Lambda(k/2+it)/|\gamma(k/2+it)|$, $L(s,\chi_%d)$ of $\mathbb{Q}(i)$ (weight %d, level %d, $\varepsilon=%+d$)" % (m, k, N, eps))
    for i, z in enumerate(zeros):
        ax.axvline(z["gamma"], color="C3", lw=0.7, alpha=0.7, label="zeros (%d below %.0f)" % (len(zeros), Tmax) if i == 0 else None)
    ax.axhline(0, color="k", lw=0.5); ax.set_xlabel("t"); ax.set_ylabel("Z(t)"); ax.legend(fontsize=8, loc="upper right")
    ax.set_title(r"Hecke $L$-function of $\mathbb{Q}(i)$, $\chi_%d((\alpha))=(\alpha/|\alpha|)^{%d}$ = LMFDB newform 4.%d.b.a shifted by %d" % (m, 4 * m, k, 2 * m))
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "hecke_L_square_m%d.png" % m), dpi=130); plt.close(fig)

    res["runtime_s"] = time.time() - t0
    with open(os.path.join(HERE, "hecke_L_square_m%d.json" % m), "w") as f:
        json.dump(res, f, indent=1)
    say("saved hecke_L_square_m%d.{json,log,png}  (%.1fs)" % (m, res["runtime_s"]))


if __name__ == "__main__":
    main()
