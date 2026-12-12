"""Skeptical re-verification of hecke_L_zeros.py: zeros of L(s, chi_m), K = Q(sqrt-3), chi_m((z)) = (z/|z|)^{6m}.

Independent checks (the only thing read from the build agent's output is the JSON list of claimed zeros):
 1. Dirichlet coefficients a(n) of the weight-(6m+1) CM form rebuilt by Hecke multiplicativity from the
    split-prime representatives in hex_prime_angles_4000000.npz
        a(p) = 2 Re pi_p^{6m},  a(p^{j+1}) = a(p) a(p^j) - p^{6m} a(p^{j-1})      (split p = 1 mod 3)
        a(q^{2j}) = q^{6mj}, a(q^{odd}) = 0                                      (inert q = 2 mod 3)
        a(3^j) = (-27)^{mj}                                                      (ramified, (1-w)^6 = -27)
    and compared exactly (Python ints) with the lattice sum eis_coeffs() of hecke_L_zeros.py.
 2. Own implementation of Lambda(s) = N^{s/2} (2pi)^{-s} Gamma(s) L(s) by the smoothed sum at 40 digits,
    truncation (t + 90)/c instead of (t + 75)/c, splitting points A = 1 and A = 0.8; Hardy function Z(t)
    re-evaluated at every claimed zero (|Z|, |Im| part as a check of eps), secant refinement -> |delta gamma|.
 3. Argument-principle (Backlund) count of ALL zeros of Lambda in the strip with 0 < t < T along the path
    k/2 -> k/2+3 -> k/2+3+iT -> k/2+iT: vertical leg by the absolutely convergent Dirichlet series (numpy,
    n <= 20000) plus continuous Im lnGamma, horizontal leg by the smoothed sum on a 0.05 grid.  N(T) must be
    an integer; compared with the number of claimed zeros below T.  Catches missed AND off-line zeros.
 4. Sign changes of Z on a grid of step 0.025 over (0, Tmax] (four times finer than the build agent's).
Usage: python -X utf8 hecke_L_zeros_verify.py [m] [Tmax]
Output: hecke_L_zeros_verify_m<m>.json and log to stdout.
"""
import sys, json, math, time
import numpy as np
import mpmath as mp

HERE = "C:/repos/collatz/scripts/bounce"
sys.path.insert(0, HERE)
import hecke_L_zeros as HZ          # only eis_coeffs() is used, for the coefficient cross-check

mp.mp.dps = 40


# ------------------------------------------------------------------ Eisenstein integers
def emul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)          # w^2 = -1 - w


def epow(z, e):
    r = (1, 0)
    while e:
        if e & 1: r = emul(r, z)
        z = emul(z, z); e >>= 1
    return r


def spf_sieve(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j: spf[j] = i
    return spf


def coeffs_multiplicative(m, NMAX, reps):
    spf = spf_sieve(NMAX)
    a = [0] * (NMAX + 1); a[1] = 1
    for n in range(2, NMAX + 1):
        p = spf[n]; q = n; e = 0
        while q % p == 0: q //= p; e += 1
        if q == 1:                                           # n = p^e
            if p == 3:
                a[n] = ((-27) ** m) ** e
            elif p % 3 == 2:
                a[n] = p ** (3 * m * e) if e % 2 == 0 else 0
            else:
                A, B = reps[p]; c, d = epow((int(A), int(B)), 6 * m); ap = 2 * c - d
                a[n] = ap if e == 1 else ap * a[n // p] - p ** (6 * m) * a[n // (p * p)]
        else:
            a[n] = a[p ** e] * a[q]
    return a


# ------------------------------------------------------------------ completed L-function (own code)
class LambdaOwn:
    def __init__(self, a, k, N, eps):
        self.a, self.k, self.N, self.eps = a, k, N, eps
        self.c = 2 * mp.pi / mp.sqrt(N)

    def Lambda(self, s, A=1):
        s = mp.mpc(s); A = mp.mpf(A); k = self.k; c = self.c
        M = min(int(mp.ceil((abs(mp.im(s)) + 90) * max(A, 1 / A) / c)) + 2, len(self.a) - 1)
        tot = mp.mpc(0)
        for n in range(1, M + 1):
            an = self.a[n]
            if an == 0: continue
            x = c * n
            tot += an * (mp.power(x, -s) * mp.gammainc(s, x * A) + self.eps * mp.power(x, -(k - s)) * mp.gammainc(k - s, x / A))
        return tot

    def gam(self, s):
        return mp.power(mp.sqrt(self.N) / (2 * mp.pi), s) * mp.gamma(s)

    def Zc(self, t, A=1):
        s = mp.mpf(self.k) / 2 + 1j * mp.mpf(t)
        return self.Lambda(s, A) / abs(self.gam(s))

    def Z(self, t, A=1):
        return mp.re(self.Zc(t, A))


def argument_count(Lf, T, a_float, dsig=0.05, dt=0.05):
    """Backlund: change of arg Lambda along k/2 -> sR -> sR + iT -> k/2 + iT, divided by pi."""
    k, N = Lf.k, Lf.N
    sR = k / 2 + 3.0
    # leg 0: real axis, Lambda must stay positive
    sig0 = np.linspace(k / 2, sR, 31)
    vals0 = [float(mp.re(Lf.Lambda(mp.mpf(x)))) for x in sig0]
    leg0_ok = all(v > 0 for v in vals0)
    # leg 1: vertical, sigma = sR.  arg gamma continuous via loggamma; arg L via Dirichlet series (abs. conv.)
    ts = np.arange(0.0, T + dt / 2, dt)
    n = np.arange(1, len(a_float))
    an = a_float[1:]
    nz = an != 0
    n = n[nz]; an = an[nz]
    logn = np.log(n.astype(float))
    Lvals = np.array([np.sum(an * np.exp(-(sR + 1j * t) * logn)) for t in ts])
    argL = np.unwrap(np.angle(Lvals))
    argL -= argL[0]                                           # L(sR) > 0 real
    arg_gamma_corner = float(mp.im(mp.mpc(sR, T) * mp.log(mp.sqrt(N) / (2 * mp.pi)) + mp.loggamma(mp.mpc(sR, T))))
    arg_corner = arg_gamma_corner + argL[-1]
    # leg 2: horizontal at height T from sR to k/2 via smoothed Lambda
    sigs = np.arange(sR, k / 2 - dsig / 2, -dsig)
    lam = [Lf.Lambda(mp.mpc(x, T)) for x in sigs]
    ph = np.unwrap(np.array([float(mp.arg(v)) for v in lam]))
    ph += 2 * math.pi * round((arg_corner - ph[0]) / (2 * math.pi))
    mismatch_corner = float(ph[0] - arg_corner)              # should be ~0 (same point, two evaluations)
    end = ph[-1] + (arg_corner - ph[0])                      # anchor to the continuous value at the corner
    maxstep = float(np.max(np.abs(np.diff(ph)))) if len(ph) > 1 else 0.0
    return dict(T=T, N_T=end / math.pi, N_T_int=int(round(end / math.pi)), leg0_positive=leg0_ok,
                argL_corner=float(argL[-1]), max_argL_step=float(np.max(np.abs(np.diff(argL)))),
                corner_mismatch=mismatch_corner, max_phase_step_horizontal=maxstep,
                Lambda_end_im_over_abs=float(abs(mp.im(lam[-1])) / abs(lam[-1])))


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    Tmax = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
    k = 6 * m + 1
    t0 = time.time()
    res = dict(m=m, k=k, dps=mp.mp.dps)
    Zj = json.load(open("%s/hecke_L_zeros_m%d.json" % (HERE, m)))
    claimed = [z["gamma"] for z in Zj["zeros"]]
    N, eps = Zj["N"], Zj["eps"]
    print("== m=%d, k=%d: %d claimed zeros, claimed (N, eps) = (%d, %+d) ==" % (m, k, len(claimed), N, eps))

    # 1. coefficients
    d = np.load("%s/hex_prime_angles_4000000.npz" % HERE)
    reps = {int(p): (int(A), int(B)) for p, A, B in zip(d["P"], d["A"], d["B"]) if p <= 20000}
    NMAX = 20000
    a_mult = coeffs_multiplicative(m, NMAX, reps)
    a_latt = HZ.eis_coeffs(m, NMAX)
    mp.mp.dps = 40                                          # the import resets dps to 30
    ndiff = sum(1 for n in range(1, NMAX + 1) if a_mult[n] != a_latt[n])
    print("  coefficients: multiplicative vs lattice sum, n <= %d: %d mismatches; a(1..13) = %s" % (NMAX, ndiff, a_mult[1:14]))
    res["coeff_mismatches"] = ndiff; res["coeffs_first_13"] = a_mult[1:14]
    a_float = np.array([float(x) for x in a_mult])

    # FE sign / level sanity with own code: A-independence for (3, +1) vs alternatives at one point
    s_t = mp.mpc(k / 2 + 0.3, 2.1)
    fe = {}
    for NN in (3, 27):
        for ee in (1, -1):
            L_ = LambdaOwn(a_mult, k, NN, ee)
            v1, v2 = L_.Lambda(s_t, 1), L_.Lambda(s_t, 0.8)
            fe["N%d_eps%+d" % (NN, ee)] = float(abs(v1 - v2) / abs(v1))
    print("  own FE test (relative A-dependence at s=%s): %s" % (s_t, {kk: "%.1e" % v for kk, v in fe.items()}))
    res["fe_test_own"] = fe
    Lf = LambdaOwn(a_mult, k, N, eps)

    # 2. re-evaluate claimed zeros, refine
    rows = []
    for g in claimed:
        zc1 = Lf.Zc(g, 1); zc2 = Lf.Zc(g, 0.8)
        slope = (Lf.Z(g + 1e-5) - Lf.Z(g - 1e-5)) / 2e-5
        try:
            gref = mp.findroot(lambda t: Lf.Z(t), (mp.mpf(g), mp.mpf(g) + mp.mpf('1e-7')), solver='secant', tol=mp.mpf('1e-30'), maxsteps=40)
            gref = float(gref)
        except Exception as ex:
            gref = float('nan')
        rows.append(dict(gamma_claimed=g, Z_A1=float(mp.re(zc1)), Z_A08=float(mp.re(zc2)), Im_over_abs_A1=float(abs(mp.im(zc1)) / (abs(zc1) + 1e-300)),
                         imag_part_A1=float(mp.im(zc1)), Zslope=float(slope), gamma_refined=gref, delta=(gref - g) if gref == gref else None))
    for r in rows:
        print("  gamma=%.10f  Z(A=1)=%+.2e  Z(A=.8)=%+.2e  Im=%+.1e  Z'=%+.2f  refined=%.13f  delta=%s" % (
            r["gamma_claimed"], r["Z_A1"], r["Z_A08"], r["imag_part_A1"], r["Zslope"], r["gamma_refined"],
            ("%.1e" % r["delta"]) if r["delta"] is not None else "nan"))
    res["zero_checks"] = rows
    deltas = [abs(r["delta"]) for r in rows if r["delta"] is not None]
    print("  max |Z| at claimed zeros %.1e ; max |delta gamma| after refinement %.1e ; max |Im part| %.1e" % (
        max(abs(r["Z_A1"]) for r in rows), max(deltas) if deltas else float('nan'), max(abs(r["imag_part_A1"]) for r in rows)))

    # 3. argument-principle counts
    cnts = []
    for T in sorted(set([20.0, Tmax])):
        c = argument_count(Lf, T, a_float)
        c["claimed_below_T"] = sum(1 for g in claimed if g < T)
        cnts.append(c)
        print("  Backlund N(%.1f) = %.6f -> %d ; claimed below T: %d ; leg0 positive %s ; corner mismatch %.1e ; max horizontal phase step %.3f ; |Im Lambda|/|Lambda| at end %.1e" % (
            T, c["N_T"], c["N_T_int"], c["claimed_below_T"], c["leg0_positive"], c["corner_mismatch"], c["max_phase_step_horizontal"], c["Lambda_end_im_over_abs"]))
    res["argument_counts"] = cnts

    # 4. finer sign-change grid
    step = 0.025
    ts = [step * i for i in range(1, int(Tmax / step) + 1)]
    t1 = time.time()
    zs = [Lf.Z(t) for t in ts]
    sc = [(ts[i], ts[i + 1]) for i in range(len(ts) - 1) if (zs[i] > 0) != (zs[i + 1] > 0)]
    print("  fine grid step %.3f: %d sign changes in %.0fs" % (step, len(sc), time.time() - t1))
    matched = []
    for lo, hi in sc:
        inside = [g for g in claimed if lo <= g <= hi]
        matched.append(dict(lo=lo, hi=hi, claimed_inside=inside))
    unmatched = [x for x in matched if not x["claimed_inside"]]
    print("  sign-change cells without a claimed zero: %d ; claimed zeros not in a cell: %d" % (
        len(unmatched), sum(1 for g in claimed if not any(lo <= g <= hi for lo, hi in sc))))
    res["fine_grid"] = dict(step=step, n_sign_changes=len(sc), cells=matched, unmatched=unmatched)
    res["runtime_s"] = time.time() - t0
    with open("%s/hecke_L_zeros_verify_m%d.json" % (HERE, m), "w") as f:
        json.dump(res, f, indent=1)
    print("saved hecke_L_zeros_verify_m%d.json (%.0fs)" % (m, res["runtime_s"]))


if __name__ == "__main__":
    main()
