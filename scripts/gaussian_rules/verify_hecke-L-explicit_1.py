"""Skeptical re-verification of hecke_L_square.py (build agent "hecke-L-explicit"): zeros of L(s, chi_1),
K = Q(i), chi_1((alpha)) = (alpha/|alpha|)^4  <->  LMFDB newform 4.5.b.a (weight 5, level 4, nebentypus chi_{-4}),
L-function label 2-2e2-4.3-c4-0-0.   Square-lattice port of scripts/bounce/hecke_L_zeros_verify.py.

The only thing read from the build agent's output is the JSON list of claimed zeros (and its (N, eps)).
Independent checks:
 1. Dirichlet coefficients a(n) of the weight-5 CM form rebuilt THREE ways and compared exactly (Python ints):
      (a) Hecke multiplicativity from the split-prime representatives in gauss_prime_angles_4000000.npz
            a(p) = 2 Re pi_p^4,  a(p^{j+1}) = a(p) a(p^j) - p^4 a(p^{j-1})        (split p = 1 mod 4)
            a(q^{2j}) = q^{4j}, a(q^{odd}) = 0                                     (inert q = 3 mod 4)
            a(2^j) = (-4)^j                                                        (ramified, (1+i)^4 = -4)
      (b) the eta quotient eta(z)^4 eta(2z)^2 eta(4z)^4 stated on the LMFDB page of 4.5.b.a, n <= 400
          (the build agent checked 30 coefficients; the smoothed sums below use n <= ~55 at T = 40)
      (c) the lattice sum gauss_coeffs() of hecke_L_square.py, n <= 20000.
 2. Own implementation of Lambda(s) = N^{s/2} (2pi)^{-s} Gamma(s) L(s) by the smoothed sum at 40 digits,
    truncation (t + 90)/c instead of (t + 75)/c, splitting points A = 1 and A = 0.8; Hardy function Z(t)
    re-evaluated at every claimed zero (|Z|, imaginary part as a check of eps), secant refinement at
    40 digits -> |delta gamma| and comparison with the 34-digit LMFDB zeros (fetched independently from the
    LMFDB API by this verifier, 2026-10-03, and hard-coded below).
 3. Argument-principle (Backlund) count of ALL zeros of Lambda in the strip with 0 < t < T along the path
    k/2 -> k/2+3 -> k/2+3+iT -> k/2+iT: vertical leg by the absolutely convergent Dirichlet series (numpy,
    n <= 20000) plus continuous Im lnGamma, horizontal leg by the smoothed sum on a 0.05 grid.  N(T) must be
    an integer; compared with the number of claimed zeros below T.  Catches missed AND off-line zeros.
 4. Sign changes of Z on a grid of step 0.025 over (0, Tmax] (four times finer than the build agent's 0.1).
 5. Precision budget: |Gamma(5/2 + iT)| ~ e^{-pi T/2}; the smoothed sum cancels to that size from O(1) terms,
    so at dps = 30 (build agent) only ~30 - 0.68 T digits survive -> ~3e-3 relative at T = 40; reported.
Usage: python -X utf8 verify_hecke-L-explicit_1.py [Tmax]
Output: verify_hecke-L-explicit_1.json, verify_hecke-L-explicit_1.log
"""
import sys, os, json, math, time
import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hecke_L_square as HS          # only gauss_coeffs() is used, for the coefficient cross-check
from gauss_prime_angles import load_angles

mp.mp.dps = 40
_LOG = open(os.path.join(HERE, "verify_hecke-L-explicit_1.log"), "w", encoding="utf-8")


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s, flush=True); _LOG.write(s + "\n"); _LOG.flush()


# LMFDB API /api/lfunc_lfunctions/?label=2-2e2-4.3-c4-0-0&_format=json, fetched by this verifier (WebFetch) 2026-10-03:
# origin ModularForm/GL2/Q/holomorphic/4/5/b/a, root_number 1, conductor 4, motivic_weight 4, 10 positive_zeros.
LMFDB_M1 = ["7.53515607601781601214992579900828", "9.948419581278415768829474923694070",
            "12.10283590839698097617567125443675", "15.19455742605285905728438816593894",
            "16.76273084018153415905874995988617", "18.55479937229342170131233720500377",
            "19.80599419980979259865604728242034", "21.52319990358057348244285814726605",
            "23.79530901106330221372802435825402", "25.10576492074504075178503912425720"]


# ------------------------------------------------------------------ Gaussian integers
def gmul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c)


def gpow(z, e):
    r = (1, 0)
    while e:
        if e & 1: r = gmul(r, z)
        z = gmul(z, z); e >>= 1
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
            if p == 2:
                a[n] = ((-4) ** m) ** e
            elif p % 4 == 3:
                a[n] = p ** (2 * m * e) if e % 2 == 0 else 0
            else:
                A, B = reps[p]; c, d = gpow((int(A), int(B)), 4 * m); ap = 2 * c
                a[n] = ap if e == 1 else ap * a[n // p] - p ** (4 * m) * a[n // (p * p)]
        else:
            a[n] = a[p ** e] * a[q]
    return a


def coeffs_eta_quotient(M):
    """q prod_{n>=1} (1-q^n)^4 (1-q^{2n})^2 (1-q^{4n})^4, coefficients of q^1..q^M (exact ints)."""
    poly = [0] * (M + 1); poly[0] = 1

    def mul_factor(poly, d, e):
        for _ in range(e):
            new = poly[:]
            for i in range(d, M + 1): new[i] -= poly[i - d]
            poly = new
        return poly
    for n in range(1, M + 1):
        poly = mul_factor(poly, n, 4)
        if 2 * n <= M: poly = mul_factor(poly, 2 * n, 2)
        if 4 * n <= M: poly = mul_factor(poly, 4 * n, 4)
    return [0] + poly[:M]                                    # shift by q^1 -> index n = coefficient of q^n


# ------------------------------------------------------------------ completed L-function (own code)
class LambdaOwn:
    def __init__(self, a, k, N, eps):
        self.a, self.k, self.N, self.eps = a, k, N, eps
        self.c = 2 * mp.pi / mp.sqrt(N)

    def nterms(self, s, A):
        return min(int(mp.ceil((abs(mp.im(s)) + 90) * max(A, 1 / A) / self.c)) + 2, len(self.a) - 1)

    def Lambda(self, s, A=1):
        s = mp.mpc(s); A = mp.mpf(A); k = self.k; c = self.c
        M = self.nterms(s, A)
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

    def theta(self, t):
        s = mp.mpf(self.k) / 2 + 1j * mp.mpf(t)
        return t * mp.log(mp.sqrt(self.N) / (2 * mp.pi)) + mp.im(mp.loggamma(s))


def argument_count(Lf, T, a_float, dsig=0.05, dt=0.05):
    """Backlund: change of arg Lambda along k/2 -> sR -> sR + iT -> k/2 + iT, divided by pi."""
    k, N = Lf.k, Lf.N
    sR = k / 2 + 3.0
    sig0 = np.linspace(k / 2, sR, 31)
    vals0 = [float(mp.re(Lf.Lambda(mp.mpf(x)))) for x in sig0]
    leg0_ok = all(v > 0 for v in vals0)
    ts = np.arange(0.0, T + dt / 2, dt)
    n = np.arange(1, len(a_float)); an = a_float[1:]
    nz = an != 0; n = n[nz]; an = an[nz]
    logn = np.log(n.astype(float))
    Lvals = np.array([np.sum(an * np.exp(-(sR + 1j * t) * logn)) for t in ts])
    argL = np.unwrap(np.angle(Lvals)); argL -= argL[0]
    arg_gamma_corner = float(mp.im(mp.mpc(sR, T) * mp.log(mp.sqrt(N) / (2 * mp.pi)) + mp.loggamma(mp.mpc(sR, T))))
    arg_corner = arg_gamma_corner + argL[-1]
    sigs = np.arange(sR, k / 2 - dsig / 2, -dsig)
    lam = [Lf.Lambda(mp.mpc(x, T)) for x in sigs]
    ph = np.unwrap(np.array([float(mp.arg(v)) for v in lam]))
    ph += 2 * math.pi * round((arg_corner - ph[0]) / (2 * math.pi))
    mismatch_corner = float(ph[0] - arg_corner)
    end = ph[-1] + (arg_corner - ph[0])
    maxstep = float(np.max(np.abs(np.diff(ph)))) if len(ph) > 1 else 0.0
    return dict(T=T, N_T=end / math.pi, N_T_int=int(round(end / math.pi)), leg0_positive=leg0_ok,
                argL_corner=float(argL[-1]), max_argL_step=float(np.max(np.abs(np.diff(argL)))),
                corner_mismatch=mismatch_corner, max_phase_step_horizontal=maxstep,
                Lambda_end_im_over_abs=float(abs(mp.im(lam[-1])) / abs(lam[-1])),
                theta_over_pi=float(Lf.theta(T) / mp.pi), S_T=float(end / math.pi - Lf.theta(T) / mp.pi))


def main():
    m = 1
    Tmax = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
    k = 4 * m + 1
    t0 = time.time()
    res = dict(m=m, k=k, dps=mp.mp.dps, Tmax=Tmax)
    Zj = json.load(open(os.path.join(HERE, "hecke_L_square_m%d.json" % m)))
    claimed = [z["gamma"] for z in Zj["zeros"]]
    N, eps = Zj["N"], Zj["eps"]
    say("== m=%d, k=%d: %d claimed zeros below %.0f, claimed (N, eps) = (%d, %+d) ==" % (m, k, len(claimed), Tmax, N, eps))

    # 1. coefficients, three ways
    P, T, A, B = load_angles(4000000)
    reps = {int(p): (int(a_), int(b_)) for p, a_, b_ in zip(P, A, B) if p <= 20000}
    NMAX = 20000
    a_mult = coeffs_multiplicative(m, NMAX, reps)
    a_latt = HS.gauss_coeffs(m, NMAX)
    a_eta = coeffs_eta_quotient(400)
    mp.mp.dps = 40                                          # the import resets dps to 30
    ndiff = sum(1 for n in range(1, NMAX + 1) if a_mult[n] != a_latt[n])
    ndiff_eta = sum(1 for n in range(1, 401) if a_mult[n] != a_eta[n])
    say("  coefficients: multiplicative vs lattice sum, n <= %d: %d mismatches; eta quotient vs multiplicative, n <= 400: %d mismatches; a(1..13) = %s" % (
        NMAX, ndiff, ndiff_eta, a_mult[1:14]))
    res["coeff_mismatches_lattice"] = ndiff; res["coeff_mismatches_eta400"] = ndiff_eta; res["coeffs_first_13"] = a_mult[1:14]
    a_float = np.array([float(x) for x in a_mult])
    # Deligne bound |a(p)| <= 2 p^2 on split primes as a sanity check of the representatives
    viol = [p for p in reps if p < NMAX and abs(a_mult[p]) > 2 * p ** 2]
    res["deligne_violations"] = viol
    say("  Deligne |a(p)| <= 2p^2 violations among split p <= %d: %d" % (NMAX, len(viol)))

    # FE sign / level sanity with own code
    s_t = mp.mpc(k / 2 + 0.3, 2.1)
    fe = {}
    for NN in (4, 8, 16):
        for ee in (1, -1):
            L_ = LambdaOwn(a_mult, k, NN, ee)
            v1, v2 = L_.Lambda(s_t, 1), L_.Lambda(s_t, 0.8)
            fe["N%d_eps%+d" % (NN, ee)] = float(abs(v1 - v2) / abs(v1))
    say("  own FE test (relative A-dependence at s=%s): %s" % (s_t, {kk: "%.1e" % v for kk, v in fe.items()}))
    res["fe_test_own"] = fe
    Lf = LambdaOwn(a_mult, k, N, eps)
    # central value and L(1, chi) = L_mod(3) with own code
    res["L_central_own"] = str(mp.nstr(Lf.Lambda(mp.mpf(k) / 2) / Lf.gam(mp.mpf(k) / 2), 20))
    say("  own L_mod(5/2) = %s  (LMFDB 0.5200744676; build agent 0.52007446769493)" % res["L_central_own"])

    # precision budget of the build agent (dps 30)
    budget = {T_: 30 - (math.pi * T_ / 2) / math.log(10) for T_ in (10, 20, 30, 40)}
    res["dps30_digits_surviving"] = budget
    say("  precision budget at dps 30: digits surviving ~ 30 - 0.682 T: %s" % {T_: "%.1f" % v for T_, v in budget.items()})

    # 2. re-evaluate claimed zeros, refine, compare with LMFDB
    rows = []
    for i, g in enumerate(claimed):
        zc1 = Lf.Zc(g, 1); zc2 = Lf.Zc(g, 0.8)
        slope = (Lf.Z(g + 1e-5) - Lf.Z(g - 1e-5)) / 2e-5
        try:
            gref = mp.findroot(lambda t: Lf.Z(t), (mp.mpf(g), mp.mpf(g) + mp.mpf('1e-7')), solver='secant', tol=mp.mpf('1e-30'), maxsteps=40)
        except Exception:
            gref = mp.mpf('nan')
        lm = mp.mpf(LMFDB_M1[i]) if i < len(LMFDB_M1) else None
        rows.append(dict(i=i + 1, gamma_claimed=g, Z_A1=float(mp.re(zc1)), Z_A08=float(mp.re(zc2)),
                         imag_part_A1=float(mp.im(zc1)), Zslope=float(slope), gamma_refined=str(mp.nstr(gref, 25)),
                         delta_vs_claimed=float(gref - g) if mp.isfinite(gref) else None,
                         lmfdb=LMFDB_M1[i] if lm is not None else None,
                         refined_minus_lmfdb=float(gref - lm) if (lm is not None and mp.isfinite(gref)) else None,
                         claimed_minus_lmfdb=float(mp.mpf(g) - lm) if lm is not None else None))
    for r in rows:
        say("  #%2d gamma=%.10f  Z(A=1)=%+.2e  Z(A=.8)=%+.2e  Im=%+.1e  Z'=%+.2f  refined=%s  delta=%s  refined-LMFDB=%s  claimed-LMFDB=%s" % (
            r["i"], r["gamma_claimed"], r["Z_A1"], r["Z_A08"], r["imag_part_A1"], r["Zslope"], r["gamma_refined"],
            ("%.1e" % r["delta_vs_claimed"]) if r["delta_vs_claimed"] is not None else "nan",
            ("%.1e" % r["refined_minus_lmfdb"]) if r["refined_minus_lmfdb"] is not None else "-",
            ("%.1e" % r["claimed_minus_lmfdb"]) if r["claimed_minus_lmfdb"] is not None else "-"))
    res["zero_checks"] = rows
    deltas = [abs(r["delta_vs_claimed"]) for r in rows if r["delta_vs_claimed"] is not None]
    res["max_abs_Z_at_claimed"] = max(abs(r["Z_A1"]) for r in rows)
    res["max_abs_delta_refined"] = max(deltas) if deltas else None
    res["max_abs_delta_refined_1_16"] = max(deltas[:16]) if deltas else None
    res["max_abs_imag"] = max(abs(r["imag_part_A1"]) for r in rows)
    res["max_abs_refined_minus_lmfdb"] = max(abs(r["refined_minus_lmfdb"]) for r in rows if r["refined_minus_lmfdb"] is not None)
    res["max_abs_claimed_minus_lmfdb"] = max(abs(r["claimed_minus_lmfdb"]) for r in rows if r["claimed_minus_lmfdb"] is not None)
    say("  max |Z| at claimed zeros %.1e ; max |delta gamma| after 40-digit refinement %.1e (zeros 1-16: %.1e) ; max |Im part| %.1e" % (
        res["max_abs_Z_at_claimed"], res["max_abs_delta_refined"], res["max_abs_delta_refined_1_16"], res["max_abs_imag"]))
    say("  LMFDB (10 zeros, API): max |refined - LMFDB| %.1e ; max |claimed - LMFDB| %.1e" % (
        res["max_abs_refined_minus_lmfdb"], res["max_abs_claimed_minus_lmfdb"]))

    # 3. argument-principle counts
    cnts = []
    for T_ in sorted(set([20.0, 30.0, Tmax])):
        c = argument_count(Lf, T_, a_float)
        c["claimed_below_T"] = sum(1 for g in claimed if g < T_)
        cnts.append(c)
        say("  Backlund N(%.1f) = %.6f -> %d ; claimed below T: %d ; theta/pi %.3f ; S(T) %+.3f ; leg0 positive %s ; corner mismatch %.1e ; max horizontal phase step %.3f ; |Im Lambda|/|Lambda| at end %.1e" % (
            T_, c["N_T"], c["N_T_int"], c["claimed_below_T"], c["theta_over_pi"], c["S_T"], c["leg0_positive"], c["corner_mismatch"], c["max_phase_step_horizontal"], c["Lambda_end_im_over_abs"]))
    res["argument_counts"] = cnts

    # 4. finer sign-change grid
    step = 0.025
    ts = [step * i for i in range(1, int(Tmax / step) + 1)]
    t1 = time.time()
    zs = [Lf.Z(t) for t in ts]
    sc = [(ts[i], ts[i + 1]) for i in range(len(ts) - 1) if (zs[i] > 0) != (zs[i + 1] > 0)]
    say("  fine grid step %.3f: %d sign changes in %.0fs" % (step, len(sc), time.time() - t1))
    matched = []
    for lo, hi in sc:
        inside = [g for g in claimed if lo <= g <= hi]
        matched.append(dict(lo=lo, hi=hi, claimed_inside=inside))
    unmatched = [x for x in matched if not x["claimed_inside"]]
    n_orphan = sum(1 for g in claimed if not any(lo <= g <= hi for lo, hi in sc))
    say("  sign-change cells without a claimed zero: %d ; claimed zeros not in a cell: %d" % (len(unmatched), n_orphan))
    res["fine_grid"] = dict(step=step, n_sign_changes=len(sc), cells=matched, unmatched=unmatched, orphan_claimed=n_orphan)
    res["runtime_s"] = time.time() - t0
    with open(os.path.join(HERE, "verify_hecke-L-explicit_1.json"), "w") as f:
        json.dump(res, f, indent=1)
    say("saved verify_hecke-L-explicit_1.json (%.0fs)" % res["runtime_s"])


if __name__ == "__main__":
    main()
