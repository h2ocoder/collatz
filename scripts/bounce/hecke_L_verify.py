"""Independent verification of hecke_L_zeros.py (skeptic re-run, 2026-10-03).

Claim under test: L(s, chi_m) of K = Q(sqrt-3), chi_m((alpha)) = (alpha/|alpha|)^{6m}, equals L_mod(s + 3m) for the
CM newform of weight k = 6m + 1, level 3, nebentypus chi_{-3}, root number +1 (m = 1: LMFDB 3.7.b.a; m = 2: 3.13.b.a).

Independent routes used here (none shares code with hecke_L_zeros.py):
  A. Coefficients by the EULER PRODUCT over rational primes (split: (1 - pi^{6m} X)(1 - pibar^{6m} X); inert: 1 - q^{6m} X^2;
     ramified: 1 - (-1)^m 3^{3m} X), multiplicatively extended, vs the lattice-sum coefficients of hecke_L_zeros.py.
     a_p for split p also cross-checked in floating point as 2 p^{3m} cos(6 m arg pi).
  B. Fricke / theta-series test, no Mellin transform at all:  g(y) = sum a(n) e^{-2 pi n y / sqrt N};  the claim
     (N, eps) is exactly  g(1/y) = eps y^k g(y) for all y > 0.  Ratio g(1/y) / (y^k g(y)) tabulated for the four
     candidates (N, eps) in {3, 27} x {+1, -1} at several y.
  C. Completed L-function by NUMERICAL QUADRATURE of the theta integral (mpmath.quad, no incomplete gamma):
     Lambda(s) = int_1^inf g(y) (y^s + eps y^{k-s}) dy/y.  Central value L_mod(k/2), L_mod(k-1) vs the direct Dirichlet
     series, and the Hardy function Z(t) at and around the first claimed zeros (sign change + magnitude).
  D. Zero-count formula N(T) = theta(T)/pi + S(T) re-derived (argument principle, self-dual, m0 = 0) and theta(T)
     recomputed with Stirling cross-check.
  E. Theoretical root number from Poisson summation with the harmonic polynomial z^{6m} on Z[w]
     (Hecke identity FT[P e^{-pi|x|^2}] = (-i)^d P e^{-pi|xi|^2}, dual lattice (2/sqrt-3) Z[w], covolume sqrt3/2):
     f(-1/(3 tau)) = -i (-1)^m 3^{k/2} tau^k f(tau)  =>  g(1/y) = i^{k-1} (-1)^m y^k g(y) = (+1) y^k g(y) for every m.
     (Printed as a statement; the numerics in B are the check.)

Usage: python -X utf8 hecke_L_verify.py [m]      -> hecke_L_verify_m<m>.json
"""
import sys, json, math, cmath
import mpmath as mp

mp.mp.dps = 30
HERE = "C:/repos/collatz/scripts/bounce"
W = complex(-0.5, math.sqrt(3) / 2)


def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


def split_rep(p):
    """a + b w with a^2 - a b + b^2 = p (p = 1 mod 3). Brute force over b."""
    for b in range(0, int(2 * math.sqrt(p / 3)) + 2):
        # a^2 - a b + (b^2 - p) = 0  ->  a = (b +- sqrt(4p - 3b^2)) / 2
        D = 4 * p - 3 * b * b
        if D < 0: break
        r = math.isqrt(D)
        if r * r == D and (b + r) % 2 == 0:
            return ((b + r) // 2, b)
    raise ValueError(p)


def emul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def epow(z, e):
    r = (1, 0)
    for _ in range(e): r = emul(r, z)
    return r


def euler_coeffs(m, NMAX):
    """a(n) by the Euler product, exact integers. Local factors as in the docstring (nebentypus chi_{-3})."""
    k = 6 * m + 1
    a = [0] * (NMAX + 1); a[1] = 1
    ap = {}; chi = {}
    for p in primes_upto(NMAX):
        if p == 3:
            # (1 - w)^{6m}: |1-w|^2 = 3, arg = -30 deg  -> 3^{3m} e^{-i pi m} = (-1)^m 3^{3m}
            ap[p] = (-1) ** m * 3 ** (3 * m); chi[p] = 0
        elif p % 3 == 1:
            c, d = epow(split_rep(p), 6 * m)
            ap[p] = 2 * c - d                       # pi^{6m} + conj = 2 Re, Re(c + d w) = c - d/2
            chi[p] = 1
        else:
            ap[p] = 0; chi[p] = -1
    # multiplicative extension: a(p^{e+1}) = a_p a(p^e) - chi(p) p^{k-1} a(p^{e-1}); build a(n) via factorisation
    spf = list(range(NMAX + 1))
    for p in primes_upto(NMAX):
        for q in range(p * p, NMAX + 1, p):
            if spf[q] == q: spf[q] = p
    cache = {}
    def ppow_coeff(p, e):
        key = (p, e)
        if key in cache: return cache[key]
        if e == 0: return 1
        if e == 1: v = ap[p]
        else: v = ap[p] * ppow_coeff(p, e - 1) - chi[p] * p ** (k - 1) * ppow_coeff(p, e - 2)
        cache[key] = v; return v
    for n in range(2, NMAX + 1):
        r = n; v = 1
        while r > 1:
            p = spf[r]; e = 0
            while r % p == 0: r //= p; e += 1
            v *= ppow_coeff(p, e)
        a[n] = v
    return a, ap


def lattice_coeffs(m, NMAX):
    """Re-implementation of the lattice sum (1/6) sum_{N(z)=n} z^{6m} in exact Z[w] arithmetic.
    (A first version used complex doubles: for m = 2, |z|^12 ~ 3000^6 ~ 7e20 exceeds the double mantissa and 616 of the
    a(n), n >= 300, came out wrong by up to 1.5e6 -- a rounding artifact of the float route, not of the build agent's code.)"""
    acc = [0] * (NMAX + 1)
    R = int(math.sqrt(4 * NMAX / 3)) + 2
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            n = x * x - x * y + y * y
            if 0 < n <= NMAX:
                c, d = epow((x, y), 6 * m)
                acc[n] += 2 * c - d                 # 2 Re(c + d w)
    out = [0]
    for n in range(1, NMAX + 1):
        assert acc[n] % 12 == 0
        out.append(acc[n] // 12)
    return out


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    k = 6 * m + 1
    out = dict(m=m, k=k)
    NMAX = 3000
    print("== A. Euler-product coefficients vs lattice sum, n <= %d ==" % NMAX)
    a_eu, ap = euler_coeffs(m, NMAX)
    a_lat = lattice_coeffs(m, NMAX)
    mism = [n for n in range(1, NMAX + 1) if a_eu[n] != a_lat[n]]
    print("  a(1..21) Euler :", a_eu[1:22]); print("  a(1..21) lattice:", a_lat[1:22]); print("  mismatches:", mism[:10], "count", len(mism))
    ref = json.load(open("%s/hecke_L_zeros_m%d.json" % (HERE, m)))["coeffs_first_30"]
    print("  vs hecke_L_zeros.py first 30:", "identical" if ref == a_eu[1:31] else ("DIFFER", ref, a_eu[1:31]))
    out["coeffs_euler_first30"] = a_eu[1:31]; out["euler_vs_lattice_mismatches"] = len(mism); out["matches_build_agent_first30"] = (ref == a_eu[1:31])
    # float cross-check of a_p for split p
    worst = 0.0
    for p in primes_upto(500):
        if p % 3 == 1:
            a_, b_ = split_rep(p); z = a_ + b_ * W
            fl = 2 * p ** (3 * m) * math.cos(6 * m * cmath.phase(z))
            worst = max(worst, abs(fl - ap[p]) / abs(ap[p]) if ap[p] else abs(fl))
    print("  split a_p vs 2 p^{3m} cos(6 m arg pi), p<500: worst rel diff %.1e" % worst); out["ap_float_check_worst_rel"] = worst
    # Ramanujan bound |a_p| <= 2 p^{(k-1)/2} and a sign/zero census
    viol = [p for p in primes_upto(NMAX) if abs(ap[p]) > 2 * p ** ((k - 1) / 2) + 1e-9]
    print("  Ramanujan |a_p| <= 2 p^{(k-1)/2} violations:", viol); out["ramanujan_violations"] = viol

    # ---------------- B. Fricke / theta test ----------------
    print("== B. theta-series Fricke test g(1/y) / (y^k g(y)) ==")
    a = a_eu
    def g(y, N):
        c = 2 * mp.pi / mp.sqrt(N); tot = mp.mpf(0)
        for n in range(1, NMAX + 1):
            if a[n]:
                t = a[n] * mp.e ** (-c * n * y)
                tot += t
                if abs(t) < mp.mpf(10) ** (-40) and c * n * y > 60: break
        return tot
    fr = {}
    for N in (3, 27):
        rows = []
        for y in (0.45, 0.6, 0.8, 1.25, 1.7, 2.5):
            y = mp.mpf(y)
            r = g(1 / y, N) / (y ** k * g(y, N))
            rows.append((float(y), str(mp.nstr(r, 20))))
        fr[N] = rows
        print("  N=%2d:" % N, "  ".join("y=%.2f: %s" % (y, s) for y, s in rows))
    out["fricke_ratios"] = {str(N): v for N, v in fr.items()}
    # Does the ratio equal +1 to high precision for N = 3?
    dev3 = max(abs(mp.mpf(s) - 1) for _, s in fr[3]); print("  N=3: max |ratio - 1| = %s" % mp.nstr(dev3, 5)); out["N3_eps_plus1_max_dev"] = float(dev3)
    dev27 = min(min(abs(mp.mpf(s) - 1), abs(mp.mpf(s) + 1)) for _, s in fr[27]); print("  N=27: min over y of min(|r-1|,|r+1|) = %s" % mp.nstr(dev27, 5)); out["N27_best_dev"] = float(dev27)

    # ---------------- C. quadrature Lambda ----------------
    print("== C. Lambda by numerical quadrature of the theta integral (N=3, eps=+1) ==")
    N, eps = 3, 1
    gq = lambda y: g(y, N)
    def Lambda(s):
        s = mp.mpc(s)
        return mp.quad(lambda y: gq(y) * (y ** s + eps * y ** (k - s)) / y, [1, 2, 4, 8, 20])
    def gam(s): return (mp.sqrt(N) / (2 * mp.pi)) ** s * mp.gamma(s)
    Lc = Lambda(mp.mpf(k) / 2) / gam(mp.mpf(k) / 2)
    print("  L_mod(k/2) quadrature = %s   (build agent: %s)" % (mp.nstr(Lc, 15), json.load(open("%s/hecke_L_zeros_m%d.json" % (HERE, m)))["L_central_mod"]))
    out["L_central_quadrature"] = str(mp.nstr(Lc, 15))
    # L_mod(k-1): direct Dirichlet series (tail ~ sum_{n>NMAX} d(n) n^{(k-1)/2 - (k-1)} ~ NMAX^{-(k-3)/2}) vs quadrature
    Ld = mp.fsum(a[n] * mp.mpf(n) ** (-(k - 1)) for n in range(1, NMAX + 1) if a[n])
    Lq = Lambda(mp.mpf(k - 1)) / gam(mp.mpf(k - 1))
    print("  L_mod(k-1): direct(NMAX=%d) %s   quadrature %s   rel %.1e" % (NMAX, mp.nstr(Ld, 15), mp.nstr(Lq, 15), abs(Ld - Lq) / abs(Lq)))
    out["L_k_minus_1_direct"] = str(mp.nstr(Ld, 15)); out["L_k_minus_1_quadrature"] = str(mp.nstr(Lq, 15)); out["L_k_minus_1_rel"] = float(abs(Ld - Lq) / abs(Lq))
    # Hardy Z at the first three claimed zeros
    zs = [z["gamma"] for z in json.load(open("%s/hecke_L_zeros_m%d.json" % (HERE, m)))["zeros"]][:3]
    def Z(t):
        s = mp.mpf(k) / 2 + 1j * mp.mpf(t)
        return mp.re(Lambda(s) / abs(gam(s)))
    zrows = []
    for gz in zs:
        zm, z0, zp = Z(gz - 1e-3), Z(gz), Z(gz + 1e-3)
        # Newton-polish the root with quadrature Z
        root = mp.findroot(Z, mp.mpf(gz), tol=1e-20)
        zrows.append(dict(gamma_claimed=gz, Z_minus=float(zm), Z_at=float(z0), Z_plus=float(zp), sign_change=bool((zm > 0) != (zp > 0)), gamma_quadrature=str(mp.nstr(root, 15)), diff=float(abs(root - gz))))
        print("  gamma=%.10f : Z(g-1e-3)=%+.3e Z(g)=%+.3e Z(g+1e-3)=%+.3e sign change %s ; quadrature root %s (|diff| %.1e)" % (gz, zm, z0, zp, zrows[-1]["sign_change"], zrows[-1]["gamma_quadrature"], zrows[-1]["diff"]))
    out["zeros_quadrature"] = zrows
    # is there a zero below the first claimed one?  Z on a coarse grid 0.05..gamma_1
    grid = [0.05 + 0.25 * i for i in range(int((zs[0] - 0.05) / 0.25) + 1)]
    sg = [float(Z(t)) for t in grid]
    nchg = sum(1 for i in range(len(sg) - 1) if (sg[i] > 0) != (sg[i + 1] > 0))
    print("  sign changes of Z on (0, gamma_1) grid step 0.25: %d ; Z(0+) = %.6f" % (nchg, sg[0])); out["sign_changes_below_gamma1"] = nchg

    # ---------------- D. theta(T)/pi count check ----------------
    print("== D. zero count theta(T)/pi (N=3) ==")
    def theta(T):
        s = mp.mpf(k) / 2 + 1j * mp.mpf(T)
        return T * mp.log(mp.sqrt(N) / (2 * mp.pi)) + mp.im(mp.loggamma(s))
    rows = []
    for T in (20, 40):
        th = theta(T) / mp.pi
        stirling = (T / mp.pi) * mp.log(mp.sqrt(N) * T / (2 * mp.pi * mp.e)) + mp.mpf(k - 1) / 4
        rows.append(dict(T=T, theta_over_pi=float(th), stirling=float(stirling)))
        print("  T=%d: theta/pi = %.4f ; Stirling (T/pi)log(sqrtN T/2pi e)+(k-1)/4 = %.4f" % (T, th, stirling))
    out["count"] = rows
    print("== E. theoretical root number: g(1/y) = i^{k-1}(-1)^m y^k g(y); i^{6m}(-1)^m = (-1)^m(-1)^m = +1 for all m ==")
    out["theory_eps"] = 1
    json.dump(out, open("%s/hecke_L_verify_m%d.json" % (HERE, m), "w"), indent=1)
    print("saved hecke_L_verify_m%d.json" % m)


if __name__ == "__main__":
    main()
