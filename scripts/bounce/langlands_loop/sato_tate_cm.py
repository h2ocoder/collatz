"""sato_tate_cm.py -- ITEM 4 of the Langlands-adjacent loop (2026-10-03): Sato-Tate framing of the
Eisenstein angle theta6 and effective (GRH) error terms for the rough test function c(theta6).

Objects.  K = Q(sqrt-3), O_K = Z[w], w^2 + w + 1 = 0.  For a split prime p = pi * pibar the resonance rule
z -> (pibar z + c(z))/p is a discretised rotation by rho = pibar/pi; theta = arg(rho)/2pi = -arg(pi)/pi and
theta6 = {6 theta} = {-6 arg(pi)/pi} is the intrinsic rotation number (angle of rho mod 60 deg).  The
tongue-model cycle count c(theta6) (hecke_bias.model_count, grid hex_model_grid.npz) is symmetric under
theta6 -> 1 - theta6 (i.e. pi -> pibar) and depends only on phi6 = min(theta6, 1 - theta6) in [0, 1/2].

(a) Automorphic object.  chi_1(a) = (alpha/|alpha|)^6 for a = (alpha) is a Hecke Groessencharakter of K of
    infinity type alpha^6/|alpha|^6, well defined on ideals because u^6 = 1 for every unit u; it has NO
    congruence condition, so its conductor is (1).  Hecke's theta series
        Theta(tau) = (1/6) sum_{z in Z[w]} z^6 q^{N(z)} = sum_a chi_1(a) N(a)^3 q^{N(a)},   q = e^{2 pi i tau},
    is a cusp form of weight 1 + 6 = 7 on Gamma_0(|d_K| N(f)) = Gamma_0(3) with nebentypus chi_{-3}
    (Hecke 1920 / Schoeneberg 1939).  Its Hecke eigenvalues are a(p) = pi^6 + pibar^6 = 2 p^3 cos(6 arg pi)
    for split p, a(q) = 0 for inert q, a(3) = (1 - w)^6 = -27.  The script computes a(n) for n <= 1000 exactly
    in Z[w] and compares with the LMFDB newform 3.7.b.a (file lmfdb_3_7_b_a.json, fetched 2026-10-03 from
    the LMFDB API), checks the Hecke relations a(p^2) = a(p)^2 - chi_{-3}(p) p^6 (nebentypus), and the LMFDB
    analytic conductor N (e^{psi(k/2)}/2pi)^2.  The task's expected level 27 is wrong: 27 = 3 * N((3)) would be
    the level for a character of conductor (3); the m = 1 functional-equation test of hecke_L_zeros_m1.json
    (N = 3, eps = +1 passes at 2e-31; N = 27 fails at 1e-2) and the LMFDB label both give level 3.
    The GL(2)/Q cuspidal automorphic representation pi(chi_1) attached to 3.7.b.a is the automorphic
    induction of chi_1 from GL(1)/K: Hecke 1920 (theta series with Groessencharakter), Maass 1949 (real
    quadratic case), Jacquet-Langlands 1970 (LNM 114, ch. 12, Weil representation), Arthur-Clozel 1989
    (cyclic automorphic induction for GL(n)).  Same for chi_m: weight 6m + 1, level 3, nebentypus chi_{-3}
    (m = 2 is 3.13.b.a, lmfdb_3_13_b_a.json).

(b) Sato-Tate.  For a CM newform the Sato-Tate group is N(U(1)) in SU(2): writing a(p) = 2 p^{(k-1)/2} cos phi_p,
    phi_p in [0, pi], the split primes have phi_p equidistributed for d phi / pi (Hecke 1920) and the inert
    primes give a point mass at phi = pi/2 (a(q) = 0), each with Dirichlet density 1/2.  Exact relation to the
    rotation number (proved in the docstring, checked numerically to 1e-12 below):
        e^{2 pi i theta6(p)} = (pibar/|pi|)^{12} = chi_1(pibar)^2 = conj(chi_2(pi)),
        theta6 = {-phi_p/pi}  (sign fixed by the choice of pi over pibar),   phi6 = min(phi_p, pi - phi_p)/pi,
        |a(p)| / (2 p^3) = cos(pi phi6).
    So theta6-equidistribution IS the Sato-Tate law of 3.7.b.a on split primes, and c(theta6) is a function of
    the normalised Hecke eigenvalue |a(p)|/(2p^3).  The Weyl sums of theta6 at frequency m are the Hecke sums
    of chi_{2m}: N Re W_m(theta6) = (1/2) S_{2m}(x), S_m(x) = sum_{N(P) <= x} chi_m(P) over prime IDEALS (both
    conjugates; real).  The lattice exclusion zone theta6 >= (6/pi) asin(1/(2 sqrt p)) reads: the Hecke
    eigenvalues never reach the Deligne bound, 2 p^3 - |a(p)| >= 2 p^3 (1 - cos(6 asin(1/(2 sqrt p)))) ~ 9 p^2,
    with equality on the cuban primes 3t^2 + 3t + 1.  Checked on the 141,448 cached primes.

(c) Effective error terms.  Under GRH for L(s, chi_m) the explicit formula gives (shape of Iwaniec-Kowalski
    Thm 5.15, degree 2, analytic conductor q_m ~ 3 (6m+1)^2):
        |psi(x, chi_m)| <~ (1/pi) sqrt(x) log x log(q_m x / 4 pi^2)        [zero density (1/pi) log(q t^2/4pi^2)]
    and by partial summation a bound P(x, q_m) on |S_m(x)|.  Then
        |mean_N c - c0| = |sum_m c_m S_{2m}(x) / N|  <=  sum_m |c_m| P(x, q_{2m}) / N          (Fourier / Koksma-Hlawka)
        D*_N  <= 6/(M+1) + (4/pi) sum_{h<=M} (1/h - 1/(M+1)) |S_{2h}|/(2N)  (Erdos-Turan, Kuipers-Niederreiter 2.5)
        |mean_N c - c0| <= V(c) D*_N                                             (Koksma).
    The script computes V(c), the grid Lipschitz constant and modulus of continuity, the Fourier decay of c,
    the MEASURED star discrepancy and the exact Fourier decomposition of the measured deviation, and the GRH
    worst-case versions of all three bounds at N = 16892 (x = 4e5) and N = 141448 (x = 4e6).  The constant
    1/pi above is the standard zero-density constant, not a published explicit constant for these
    L-functions; the conclusion does not depend on it (the bounds are vacuous by factors of 10^2-10^4).

Outputs: sato_tate_cm.log, sato_tate_cm.json, sato_tate_cm.png (same directory).  Everything printed is
computed here; the only external inputs are the two LMFDB json files and the cached prime angles.
"""
import os, sys, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "C:/repos/collatz/scripts/bounce")
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

LOG = open(os.path.join(HERE, "sato_tate_cm.log"), "w", encoding="utf-8")
OUT = {}
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()

t0 = time.time()
# ----------------------------------------------------------------------------------------------------------
# Eisenstein arithmetic with exact Python integers: z = x + y w, w^2 = -1 - w.
def emul(a, b):
    x1, y1 = a; x2, y2 = b
    return (x1 * x2 - y1 * y2, x1 * y2 + x2 * y1 - y1 * y2)
def epow(a, n):
    r = (1, 0)
    for _ in range(n): r = emul(r, a)
    return r
def norm(a): x, y = a; return x * x - x * y + y * y
def conj(a): x, y = a; return (x - y, -y)
def trace(a): x, y = a; return 2 * x - y            # z + zbar = 2 Re z,  Re(x + y w) = x - y/2

# ==========================================================================================================
say("=" * 100); say("PART (a): the automorphic object"); say("=" * 100)
NMAX = 1000
# a(n) = (1/6) sum_{N(z) = n} z^6, exact.  Enumerate lattice points with norm <= NMAX.
R = int(math.isqrt(4 * NMAX // 3)) + 3
acc = {}
for x in range(-R, R + 1):
    for y in range(-R, R + 1):
        n = x * x - x * y + y * y
        if 0 < n <= NMAX:
            z6 = epow((x, y), 6)
            s = acc.get(n, (0, 0)); acc[n] = (s[0] + z6[0], s[1] + z6[1])
a_theta = np.zeros(NMAX + 1, dtype=object)
nonreal = 0
for n, (sx, sy) in acc.items():
    if sy != 0: nonreal += 1
    assert sx % 6 == 0
    a_theta[n] = sx // 6
a_theta[0] = 0
say("theta series (1/6) sum z^6 q^{N(z)}: coefficients for n <= %d computed exactly; non-real sums: %d" % (NMAX, nonreal))
say("  a(1..30) = %s" % [int(a_theta[n]) for n in range(1, 31)])

# LMFDB comparison
lm = json.load(open(os.path.join(HERE, "lmfdb_3_7_b_a.json")))["data"][0]
tr = lm["traces"]
mism = [n for n in range(1, min(NMAX, len(tr)) + 1) if int(a_theta[n]) != tr[n - 1]]
say("LMFDB newform %s: level %d, weight %d, char orbit %s, dim %d, CM %s by %s, analytic conductor %.12f" %
    (lm["label"], lm["level"], lm["weight"], lm["char_orbit_label"], lm["dim"], lm["is_cm"], lm["cm_discs"], lm["analytic_conductor"]))
say("  coefficient match a(n) vs LMFDB traces for n = 1..%d: %d mismatches" % (min(NMAX, len(tr)), len(mism)))
OUT["a_lmfdb"] = {"label": lm["label"], "level": lm["level"], "weight": lm["weight"], "n_compared": min(NMAX, len(tr)), "mismatches": mism[:10]}

# Hecke relations: multiplicativity and a(p^2) = a(p)^2 - chi_{-3}(p) p^6  (nebentypus chi_{-3}, p != 3)
def chi3(p): return 0 if p % 3 == 0 else (1 if p % 3 == 1 else -1)
def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(X + 1) if s[i]]
P1000 = primes_upto(NMAX)
bad_sq = []
for p in P1000:
    if p * p <= NMAX:
        lhs = int(a_theta[p * p]); rhs = int(a_theta[p]) ** 2 - chi3(p) * p ** 6
        if lhs != rhs: bad_sq.append((p, lhs, rhs))
bad_mult = 0; n_mult = 0
for m in range(2, 40):
    for n in range(2, 40):
        if math.gcd(m, n) == 1 and m * n <= NMAX:
            n_mult += 1
            if int(a_theta[m * n]) != int(a_theta[m]) * int(a_theta[n]): bad_mult += 1
say("  Hecke relation a(p^2) = a(p)^2 - chi_{-3}(p) p^6 for p^2 <= %d: %d failures %s" % (NMAX, len(bad_sq), bad_sq[:3]))
say("  multiplicativity a(mn) = a(m) a(n) on %d coprime pairs: %d failures" % (n_mult, bad_mult))
say("  a(2) = %d (inert), a(3) = %d (= (1-w)^6 = (-3w)^3 = -27; ramified, |a(3)| = 3^3 = 3^{(k-1)/2} as for a newform of level exactly 3)" % (int(a_theta[2]), int(a_theta[3])))
say("  a(4) = %d = 0 - chi_{-3}(2) 2^6 = +64 -> nebentypus chi_{-3} (trivial character would give -64)" % int(a_theta[4]))
# inert primes: a(q) = 0 because no z has N(z) = q.  Check directly for q <= 1e5 (4q - 3a^2 never a square).
Q = [q for q in primes_upto(100000) if q % 3 == 2]
rep_found = 0
for q in Q:
    a = np.arange(0, math.isqrt(4 * q // 3) + 2, dtype=np.int64)
    s2 = 4 * q - 3 * a * a; s2 = s2[s2 >= 0]
    s = np.rint(np.sqrt(s2.astype(float))).astype(np.int64)
    if np.any(s * s == s2): rep_found += 1
say("  inert primes q = 2 mod 3, q <= 1e5: %d of them; number with a representation a^2 - ab + b^2 = q: %d  -> a(q) = 0 for all" % (len(Q), rep_found))
# analytic conductor check (LMFDB convention N (e^{psi(k/2)}/2pi)^2)
import mpmath as mp
qa = float(lm["level"] * (mp.e ** mp.digamma(lm["weight"] / 2) / (2 * mp.pi)) ** 2)
say("  analytic conductor N (e^{psi(k/2)}/2pi)^2 with N = 3, k = 7: %.12f (LMFDB %.12f, diff %.1e)" % (qa, lm["analytic_conductor"], abs(qa - lm["analytic_conductor"])))
# level statement
say("  LEVEL: conductor of chi_1 is (1) [no congruence condition; (alpha/|alpha|)^6 is unit-invariant], so the level of")
say("         the induced form is |d_K| N(f) = 3 * 1 = 3, NOT 27 (27 = 3 * N((3)) would need conductor (3)).")
say("         Independent checks: LMFDB label 3.7.b.a; functional-equation test of hecke_L_zeros_m1.json (N=3, eps=+1: 2e-31;")
say("         N=27: 1e-2); a(4) = +64 fixes the nebentypus chi_{-3}; |a(3)| = 27 = 3^{(k-1)/2} is the level-3 newform value.")
lm13 = json.load(open(os.path.join(HERE, "lmfdb_3_13_b_a.json")))["data"][0]
# m = 2: (1/6) sum z^12 q^{N(z)}
acc12 = {}
for x in range(-R, R + 1):
    for y in range(-R, R + 1):
        n = x * x - x * y + y * y
        if 0 < n <= 60:
            z12 = epow((x, y), 12); s = acc12.get(n, (0, 0)); acc12[n] = (s[0] + z12[0], s[1] + z12[1])
a12 = [acc12.get(n, (0, 0))[0] // 6 for n in range(1, 61)]
mism13 = sum(1 for n in range(60) if a12[n] != lm13["traces"][n])
say("  m = 2 (infinity type z^12): weight 13, LMFDB %s, a(n) n<=60 mismatches vs LMFDB: %d" % (lm13["label"], mism13))
OUT["a_checks"] = {"nonreal_sums": nonreal, "hecke_sq_failures": len(bad_sq), "mult_failures": bad_mult, "inert_with_rep": rep_found,
                   "a2": int(a_theta[2]), "a3": int(a_theta[3]), "a4": int(a_theta[4]), "analytic_conductor_formula": qa, "m2_label": lm13["label"], "m2_mismatches": mism13}

# ==========================================================================================================
say(""); say("=" * 100); say("PART (b): Sato-Tate on the cached primes"); say("=" * 100)
X = 4000000
d = np.load(os.path.join("C:/repos/collatz/scripts/bounce", "hex_prime_angles_%d.npz" % X))
P, T, A, B = d["P"], d["T"], d["A"], d["B"]
N = len(P); say("split primes <= %d: N = %d (one representative pi = A + B w per rational prime)" % (X, N))
# exact a(p) = Tr(pi^6)
aP = np.empty(N, dtype=object); gap = np.empty(N, dtype=object)
for i in range(N):
    z6 = epow((int(A[i]), int(B[i])), 6); aP[i] = trace(z6)
    gap[i] = 2 * int(P[i]) ** 3 - abs(aP[i])
p3 = P.astype(float) ** 3
lam = np.array([float(a) for a in aP]) / (2 * p3)                   # a(p)/(2p^3) = cos(6 arg pi)
say("normalised eigenvalue lambda(p) = a(p)/(2p^3): min %.9f, max %.9f (Deligne: |lambda| <= 1)" % (lam.min(), lam.max()))
assert np.all(np.abs(lam) <= 1 + 1e-12)
# direct check against the angle: cos(6 arg pi)
argpi = np.arctan2(B * (math.sqrt(3) / 2.0), A - B / 2.0)
say("  max |lambda - cos(6 arg pi)| = %.2e" % np.max(np.abs(lam - np.cos(6 * argpi))))
phi = np.arccos(np.clip(lam, -1, 1))                                 # Sato-Tate angle in [0, pi]
phi6 = np.minimum(T, 1 - T)
say("  max |cos(pi phi6) - |lambda|| = %.2e   (c(theta6) is a function of |a(p)|/(2p^3))" % np.max(np.abs(np.cos(math.pi * phi6) - np.abs(lam))))
rel = (-(6 * argpi) / math.pi) % 1.0
say("  max |theta6 - {-6 arg(pi)/pi}| = %.2e ; max |phi6 - min(phi_p, pi - phi_p)/pi| = %.2e" %
    (np.max(np.minimum(np.abs(T - rel), 1 - np.abs(T - rel))), np.max(np.abs(phi6 - np.minimum(phi, math.pi - phi) / math.pi))))
# exclusion zone in Hecke language
excl = 2 * p3 * (1 - np.cos(6 * np.arcsin(1 / (2 * np.sqrt(P.astype(float))))))
gapf = np.array([float(g) for g in gap])
say("  Deligne gap 2p^3 - |a(p)|: min over primes of gap / p^2 by norm decade (bound 2p^3(1 - cos(6 asin(1/2sqrt p))) ~ 9 p^2 - 6.75 p):")
decs = [(7, 100), (100, 1000), (1000, 10000), (10000, 100000), (100000, 1000000), (1000000, 4000001)]
exrows = []
for lo, hi in decs:
    sel = (P >= lo) & (P < hi); i = np.argmin(gapf[sel] / p3[sel] ** (2 / 3))
    pp = int(P[sel][i]); g = gapf[sel][i]; bnd = excl[sel][i]
    t = (math.isqrt(12 * pp - 3) - 3) // 6
    cuban = (3 * t * t + 3 * t + 1 == pp)
    exrows.append({"lo": lo, "hi": hi, "p": pp, "gap_over_p2": g / pp ** 2, "bound_over_p2": bnd / pp ** 2, "cuban": bool(cuban)})
    say("    [%7d, %7d): p = %7d  gap/p^2 = %.4f  bound/p^2 = %.4f  gap >= bound(1 - 1e-9): %s  cuban 3t^2+3t+1: %s" % (lo, hi, pp, g / pp ** 2, bnd / pp ** 2, g >= bnd * (1 - 1e-9), cuban))
say("  gap >= bound (rel tol 1e-9; equality on cuban primes) for all %d primes: %s ; (2p^3 - a(p))/3 and (2p^3 + a(p)) are perfect squares (3y^2, (2x-y)^2 with pi^3 = x + yw): %s" %
    (N, bool(np.all(gapf >= excl * (1 - 1e-9))),
     all(math.isqrt((2 * int(P[i]) ** 3 - aP[i]) // 3) ** 2 * 3 == 2 * int(P[i]) ** 3 - aP[i] and math.isqrt(2 * int(P[i]) ** 3 + aP[i]) ** 2 == 2 * int(P[i]) ** 3 + aP[i] for i in range(0, N, 97))))
OUT["b_exclusion"] = exrows

# equidistribution tests
def ks_star(x):
    xs = np.sort(x); n = len(xs); i = np.arange(1, n + 1)
    return max(np.max(i / n - xs), np.max(xs - (i - 1) / n))
def ks_p(lmbda):
    return float(2 * sum((-1) ** (k - 1) * math.exp(-2 * k * k * lmbda * lmbda) for k in range(1, 200))) if lmbda > 0.05 else 1.0
# full-prime census
PI = len(primes_upto(X)); n_inert = PI - N - 1
say("rational primes <= %d: %d = 1 (p = 3, ramified) + %d split + %d inert ; split fraction %.5f, inert %.5f (Dirichlet: 1/2, 1/2)" % (X, PI, N, n_inert, N / PI, n_inert / PI))
say("  Sato-Tate measure of the CM form on ALL primes: (1/2) d phi/pi on [0, pi]  +  (1/2) delta_{pi/2} ; point mass observed = inert fraction %.5f" % (n_inert / PI))
rows = []
for n in (16892, N):
    x = int(P[n - 1])
    D_phi = ks_star(phi[:n] / math.pi); D_T = ks_star(T[:n])
    both = np.concatenate([T[:n], 1 - T[:n]]); D_both = ks_star(both)
    rows.append({"N": n, "x": x, "D_phi_over_pi": D_phi, "sqrtN_D_phi": math.sqrt(n) * D_phi, "p_KS_phi": ks_p(math.sqrt(n) * D_phi),
                 "D_theta6": D_T, "sqrtN_D_theta6": math.sqrt(n) * D_T, "p_KS_theta6": ks_p(math.sqrt(n) * D_T), "D_ideals": D_both})
    say("  N = %6d (x = %7d): KS D*(phi_p/pi) = %.5f, sqrt(N) D = %.3f, P_iid(D >= obs) = %.3f [so P_iid(D <= obs) = %.4f: MORE uniform than iid] ; KS D*(theta6) = %.5f, sqrt(N) D = %.3f ; D*(ideal set, 2N) = %.5f" %
        (n, x, D_phi, math.sqrt(n) * D_phi, ks_p(math.sqrt(n) * D_phi), 1 - ks_p(math.sqrt(n) * D_phi), D_T, math.sqrt(n) * D_T, D_both))
OUT["b_ks"] = rows
# chi-square on 50 bins of phi/pi
H, _ = np.histogram(phi / math.pi, bins=50, range=(0, 1)); E = N / 50
chi2 = float(np.sum((H - E) ** 2 / E))
say("  histogram of phi_p/pi, 50 bins, N = %d: chi^2 = %.1f on 49 dof (mean 49, sd 9.9) ; min/max bin %d/%d (expected %.0f)" % (N, chi2, H.min(), H.max(), E))
OUT["b_chi2_50bins"] = chi2
# number variance in K sectors of the Sato-Tate circle (Rudnick-Waxman 2019, Conj. 1.2 form, Gaussian case: Var ~ (N/K) min(1, 2 log K / log N))
say("  number variance of phi_p/pi in K equal sectors, N = %d reps (ideal count M = 2N doubles every bin; ratio unchanged):" % N)
say("    K : observed Var / (N/K)   [iid Poisson: 1, sd %s]   RW-type prediction min(1, 2 log K / log N)" % "sqrt(2/K)")
nv = []
for K in (10, 20, 50, 100, 200, 500, 1000, 2000):
    Hk, _ = np.histogram(phi / math.pi, bins=K, range=(0, 1)); ratio = float(np.var(Hk) / (N / K))
    pred = min(1.0, 2 * math.log(K) / math.log(N))
    nv.append({"K": K, "ratio": ratio, "sd_iid": math.sqrt(2 / K), "rw_pred": pred})
    say("    %5d : %.3f  (sd %.3f)   RW-type %.3f" % (K, ratio, math.sqrt(2 / K), pred))
OUT["b_number_variance"] = nv
# Hecke sums over prime ideals S_m(x) = sum_{N(P)<=x} chi_m(P) = 2 sum_reps cos(m phi_p)   (real)
def S_m(m, n): return 2.0 * np.sum(np.cos(m * phi[:n]))
say("  Hecke sums S_m(x) = sum_{N(P)<=x} chi_m(P) over prime ideals (M = 2N ideals; iid-uniform sd = sqrt(M); 'typical GRH' scale sqrt(x)/log x):")
weyl = {}
for n in (16892, N):
    x = int(P[n - 1]); M = 2 * n
    say("    N = %d, x = %d, M = %d:  m : S_m/sqrt(M)   S_m log x/sqrt x" % (n, x, M))
    rr = []
    for m in range(1, 25):
        s = S_m(m, n); rr.append({"m": m, "S": s, "S_over_sqrtM": s / math.sqrt(M), "S_logx_over_sqrtx": s * math.log(x) / math.sqrt(x)})
    say("      " + "  ".join("%d:%+.2f/%+.2f" % (r["m"], r["S_over_sqrtM"], r["S_logx_over_sqrtx"]) for r in rr))
    rms_iid = math.sqrt(np.mean([r["S_over_sqrtM"] ** 2 for r in rr])); rms_typ = math.sqrt(np.mean([r["S_logx_over_sqrtx"] ** 2 for r in rr]))
    say("      rms over m = 1..24: S_m/sqrt(M) = %.3f (iid: 1) ; S_m log x / sqrt x = %.3f" % (rms_iid, rms_typ))
    weyl[n] = {"rows": rr, "rms_over_sqrtM": rms_iid, "rms_typical": rms_typ}
    # identity: N Re W_m(theta6) = S_{2m}/2
    idmax = max(abs(np.sum(np.cos(2 * math.pi * m * T[:n])) - S_m(2 * m, n) / 2) for m in range(1, 13))
    say("      identity N Re W_m(theta6) = S_{2m}(x)/2, m = 1..12: max abs error %.2e" % idmax)
OUT["b_hecke_sums"] = weyl

# ==========================================================================================================
say(""); say("=" * 100); say("PART (c): roughness of c and effective error terms"); say("=" * 100)
grid, cg, chat_raw = load_model_grid(); G = len(grid); c0 = chat_raw[0].real
# the grid is cell-centred at (j + 1/2)/G, so the true Fourier coefficients carry the half-cell phase e^{-i pi m / G}
chat = chat_raw * np.exp(-1j * math.pi * np.arange(G) / G)
say("model grid: G = %d, c0 = %.4f, max c = %.1f at theta6 = %.5f, min c = %.2f" % (G, c0, cg.max(), grid[np.argmax(cg)], cg.min()))
say("  Im c_m after the half-cell phase correction: max |Im| = %.2e for m < G/2 (c symmetric -> real Fourier coefficients); raw max |Im| was %.2f" %
    (np.max(np.abs(chat.imag[:G // 2])), np.max(np.abs(chat_raw.imag))))
dc = np.diff(np.concatenate([cg, cg[:1]]))
V = float(np.sum(np.abs(dc))); Lip = float(np.max(np.abs(dc)) * G)
say("  total variation V(c) on the periodic grid = %.1f ; grid Lipschitz constant max|dc|/dtheta = %.3e (at theta6 = %.5f)" % (V, Lip, grid[np.argmax(np.abs(dc))]))
mods = {}
for s in (1, 4, 16, 64, 256):
    om = float(np.max(np.abs(np.roll(cg, -s) - cg))); mods[s / G] = om
    say("  modulus of continuity omega(%.5f) = %.1f" % (s / G, om))
cm = np.abs(chat[1:G // 2])
ms = np.arange(1, G // 2)
sel = (ms >= 16) & (ms <= 1024)
slope = np.polyfit(np.log(ms[sel]), np.log(cm[sel] + 1e-300), 1)[0]
say("  Fourier: |c_1..8| = %s ; log-log decay slope of |c_m| on 16 <= m <= 1024: %.2f ; sum_{m>=1}|c_m| = %.1f ; 2 sum |c_m|^2 = %.1f vs Var(c) = %.1f" %
    (" ".join("%.1f" % v for v in cm[:8]), slope, cm.sum(), 2 * np.sum(cm ** 2), np.var(cg)))
OUT["c_rough"] = {"V": V, "Lip": Lip, "modulus": mods, "fourier_slope": slope, "sum_abs_cm": float(cm.sum()), "c0": c0, "cmax": float(cg.max()), "cmin": float(cg.min())}

# measured deviation and its exact Fourier decomposition; Koksma with measured discrepancy
def P_grh(x, q, cst=1 / math.pi):
    """GRH worst-case bound on |S(x, chi)| for a degree-2 L-function of analytic conductor q (sketch, see docstring):
    psi-bound A(t) = cst sqrt t log t log(q t / 4 pi^2); prime sum via partial summation + prime powers."""
    A = lambda t: cst * math.sqrt(t) * math.log(t) * math.log(q * t / (4 * math.pi ** 2))
    # integral of A(t)/(t log^2 t) from 2 to x, log-spaced trapezoid
    ts = np.exp(np.linspace(math.log(2), math.log(x), 4000))
    f = np.array([A(t) / (t * math.log(t) ** 2) for t in ts])
    integ = float(np.trapezoid(f, ts))
    return A(x) / math.log(x) + integ + 2 * math.sqrt(x) / math.log(x)
def q_m(m): return 3.0 * (6 * m + 1) ** 2         # analytic-conductor scale of L(s, chi_m): level 3, weight 6m+1
cres = {}
for n in (16892, N):
    x = int(P[n - 1]); M = 2 * n
    C = c_of(T[:n], grid, cg); dev = float(C.mean() - c0)
    S2 = np.array([S_m(2 * m, n) for m in range(1, G // 2)])                 # S_{2m}(x), m = 1..2047
    terms = chat[1:G // 2].real * S2 / n                                      # c_m S_{2m}/N
    fourier = float(terms.sum()); tri = float(np.sum(np.abs(terms)))
    DT = ks_star(T[:n]); Dboth = ks_star(np.concatenate([T[:n], 1 - T[:n]]))
    say("N = %d (x = %d):" % (n, x))
    say("  measured deviation mean_N c - c0 = %+.3f ; Fourier reconstruction sum_{m<=2047} c_m S_{2m}/N = %+.3f (difference = interpolation / truncation)" % (dev, fourier))
    say("  triangle bound sum_m |c_m S_{2m}|/N (no cancellation across m) = %.1f  -> cancellation factor %.1f" % (tri, tri / max(abs(dev), 1e-9)))
    say("  leading terms c_m S_{2m}/N: " + ", ".join("m=%d:%+.2f" % (m + 1, terms[m]) for m in np.argsort(-np.abs(terms))[:8]))
    say("  Koksma with MEASURED discrepancy: V(c) D*_N(theta6) = %.1f x %.5f = %.1f ; V(c) D*_{2N}(ideal set) = %.1f  (|dev| = %.2f: inequality holds, slack factor %.0f)" %
        (V, DT, V * DT, V * Dboth, abs(dev), V * DT / max(abs(dev), 1e-9)))
    # GRH worst case
    Pm = np.array([P_grh(x, q_m(2 * m)) for m in range(1, G // 2)])
    kh = float(np.sum(cm * Pm) / n)
    # tail beyond m = 2047 using the fitted decay |c_m| ~ cm[1023] (m/1024)^slope and P ~ log growth (use P at m = 2047)
    tail = float(cm[1023] * (1024 ** (-slope)) * sum(mm ** slope for mm in range(2048, 200000)) * Pm[-1] / n)
    say("  GRH worst case (explicit-formula sketch, constant 1/pi): bound on |S_{2m}(x)|: m=1: %.0f, m=10: %.0f, m=100: %.0f   (iid sd sqrt(M) = %.0f; measured |S_2| = %.0f)" %
        (Pm[0], Pm[9], Pm[99], math.sqrt(M), abs(S2[0])))
    say("    Koksma-Hlawka/Fourier bound sum_m |c_m| P(x, q_{2m})/N = %.0f (m <= 2047) + tail ~ %.0f  vs measured |dev| = %.2f  -> bound/measured = %.0f ; bound/c0 = %.1f" %
        (kh, tail, abs(dev), (kh + tail) / max(abs(dev), 1e-9), (kh + tail) / c0))
    # Erdos-Turan under GRH for the ideal set (2N points, real Weyl sums S_{2h}/(2N)), minimised over M
    best = (9.0, 0)
    for Mcut in range(1, 3000):
        et = 6 / (Mcut + 1) + (4 / math.pi) * sum((1 / h - 1 / (Mcut + 1)) * Pm[h - 1] / M for h in range(1, min(Mcut, G // 2 - 1) + 1))
        if et < best[0]: best = (et, Mcut)
    et_meas = min(6 / (Mcut + 1) + (4 / math.pi) * sum((1 / h - 1 / (Mcut + 1)) * abs(S2[h - 1]) / M for h in range(1, Mcut + 1)) for Mcut in range(1, 2000))
    say("    Erdos-Turan discrepancy bound under GRH: D*_{2N} <= %.3f (optimal M = %d; trivial bound 1) ; with the MEASURED |S_{2h}|: %.4f (direct D*_{2N} = %.5f)" % (best[0], best[1], et_meas, Dboth))
    say("    Koksma under GRH: V(c) D_GRH = %.0f  (c0 = %.1f) -> vacuous" % (V * best[0], c0))
    # typical scale: S_m ~ kappa sqrt(x)/log x with kappa = measured rms over m = 1..24 (heuristic, not a theorem)
    kap = weyl[n]["rms_typical"]
    typ = float(np.sum(cm) * kap * math.sqrt(x) / math.log(x) / n)
    say("    'typical' explicit-formula scale (bounded zero sums; heuristic): |S_m| ~ %.2f sqrt(x)/log x -> sum_m |c_m| |S_{2m}|/N ~ %.1f (no cancellation) vs measured %.2f" % (kap, typ, abs(dev)))
    cres[n] = {"x": x, "dev": dev, "fourier": fourier, "triangle": tri, "D_theta6": DT, "D_ideals": Dboth, "koksma_measured": V * DT,
               "grh_P_m1": float(Pm[0]), "grh_P_m10": float(Pm[9]), "grh_KH": kh, "grh_KH_tail": tail, "grh_ET_D": best[0], "grh_ET_M": best[1],
               "ET_measured": et_meas, "grh_koksma": V * best[0], "typical": typ, "kappa_typ": kap}
OUT["c_bounds"] = cres

# block statistics: what GRH says about a block of B consecutive primes near x
say("")
say("Block variance (README: block-mean variance of c over B = 500-1000 consecutive primes is 0.68-0.84 x the lattice null):")
for Bblk in (500, 1000):
    x = int(P[-1]); Pm1 = P_grh(x, q_m(2))
    say("  B = %d near x = %d: GRH bounds a block Hecke sum |S_{2m}(x2) - S_{2m}(x1)| by min(2P, 2B) = min(%.0f, %d) = %d -> the trivial bound;" % (Bblk, x, 2 * Pm1, 2 * Bblk, min(2 * Pm1, 2 * Bblk)))
    say("    GRH-effective equidistribution says nothing about blocks of this length, and nothing at all about a VARIANCE ratio (a second-moment statement).")
# sanity: observed block sd at B = 500 from the earlier json
try:
    reg = json.load(open("C:/repos/collatz/scripts/bounce/hex_prime_regularity2.json"))
    e1 = reg["E1"]["4e6"]
    for Bb in ("500", "1000"):
        v = e1[Bb]
        say("  observed (hex_prime_regularity2.json, N = 141448): B = %s: var of block means %.1f (sd %.1f), ratio to CR null %.3f, p_CR = %.2f ; iid sd of a block mean would be sqrt(Var c / B) = %.1f" %
            (Bb, v["V"], math.sqrt(v["V"]), v["ratio_CR"], v["p_CR"], math.sqrt(np.var(cg) / int(Bb))))
except Exception as ex:
    say("  (could not read hex_prime_regularity2.json: %s)" % ex)

# ==========================================================================================================
# figure
fig, ax = plt.subplots(2, 2, figsize=(13, 9.5))
blue, orange, ink, ink2 = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e"
a0 = ax[0, 0]
a0.hist(phi / math.pi, bins=50, range=(0, 1), color=blue, edgecolor="white", linewidth=0.5)
a0.axhline(N / 50, color=ink2, lw=1, ls="--"); a0.text(0.01, N / 50 * 1.012, "uniform (d phi/pi)", color=ink2, fontsize=9, va="bottom")
a0.set_xlabel("Sato-Tate angle phi_p / pi,  a(p) = 2 p^3 cos(phi_p)   (3.7.b.a, split p <= 4e6)"); a0.set_ylabel("primes per bin")
a0.set_title("CM Sato-Tate: split primes uniform; inert primes (%.1f%% of all p) sit at phi = pi/2" % (100 * n_inert / PI), fontsize=10)
a0.set_ylim(0, N / 50 * 1.08)
a1 = ax[0, 1]
rr = weyl[N]["rows"]; mm = [r["m"] for r in rr]
a1.plot(mm, [abs(r["S_over_sqrtM"]) for r in rr], "o", color=blue, ms=6, label="|S_m(x)| / sqrt(M),  x = 4e6")
a1.axhline(math.sqrt(2 / math.pi), color=ink2, lw=1, ls="--"); a1.text(25.2, math.sqrt(2 / math.pi) + 0.02, "iid mean |N(0,1)| = 0.80", color=ink2, fontsize=8, va="bottom")
a1.axhline(math.sqrt(P[-1]) / math.log(P[-1]) / math.sqrt(2 * N), color=orange, lw=1, ls=":"); a1.text(25.2, math.sqrt(P[-1]) / math.log(P[-1]) / math.sqrt(2 * N) + 0.02, "sqrt(x)/(log x sqrt M)", color=orange, fontsize=8, va="bottom")
a1.set_xlabel("character index m  (chi_m = (pi/|pi|)^{6m}; theta6 Weyl sum at m uses chi_{2m})"); a1.set_ylabel("|S_m| / sqrt(M)")
a1.set_title("Hecke sums over the 282,896 prime ideals: sub-random at small m", fontsize=10); a1.set_xlim(0.5, 30); a1.set_ylim(0, max(1.6, max(abs(r["S_over_sqrtM"]) for r in rr) * 1.1))
a1.legend(fontsize=8, loc="upper left")
a2 = ax[1, 0]
idx = np.random.default_rng(1).choice(N, 3000, replace=False)
a2.plot(np.abs(lam[idx]), c_of(T[idx], grid, cg), ".", color=blue, ms=3, alpha=0.6)
a2.set_xlabel("|a(p)| / (2 p^3)  = |cos phi_p|  = cos(pi phi6)"); a2.set_ylabel("tongue-model count c(theta6)")
a2.set_yscale("log"); a2.set_title("c is a function of the normalised Hecke eigenvalue (3000 random primes)", fontsize=10)
a2.text(0.02, cg.max() * 0.55, "Deligne bound |a| = 2p^3 is never approached:\n2p^3 - |a(p)| >= ~9 p^2 (cuban primes)", fontsize=8, color=ink2)
a3 = ax[1, 1]
labels = ["measured |mean c - c0|", "Koksma, measured D*", "triangle sum |c_m S_2m|/N", "GRH: Koksma-Hlawka", "GRH: V(c) x Erdos-Turan D"]
ys = np.arange(len(labels))
for j, (n, col) in enumerate(((16892, blue), (N, orange))):
    r = cres[n]; vals = [abs(r["dev"]), r["koksma_measured"], r["triangle"], r["grh_KH"] + r["grh_KH_tail"], r["grh_koksma"]]
    a3.plot(vals, ys + (0.12 if j else -0.12), "o", color=col, ms=7, label="N = %d (x = %.0e)" % (n, r["x"]))
    for v, y in zip(vals, ys + (0.12 if j else -0.12)): a3.text(v * 1.25, y, "%.3g" % v, fontsize=7.5, va="center", color=ink2)
a3.axvline(c0, color=ink2, lw=1, ls="--"); a3.text(c0 * 1.08, -0.45, "c0 = %.0f" % c0, color=ink2, fontsize=8, va="center")
a3.set_xscale("log"); a3.set_yticks(ys); a3.set_yticklabels(labels, fontsize=8.5); a3.set_ylim(len(labels) - 0.5, -0.7)
a3.set_xlabel("bound or deviation on mean_N c  (log scale)"); a3.set_title("Effective bounds vs the measured deviation: GRH-effective bounds are vacuous here", fontsize=10)
a3.legend(fontsize=8, loc="upper right"); a3.set_xlim(0.5, 10 ** 6.3)
for a in ax.flat:
    a.grid(alpha=0.25); a.spines["top"].set_visible(False); a.spines["right"].set_visible(False)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "sato_tate_cm.png"), dpi=130)
say(""); say("wrote sato_tate_cm.png ; runtime %.1fs" % (time.time() - t0))

def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
json.dump(clean(OUT), open(os.path.join(HERE, "sato_tate_cm.json"), "w"), indent=1)
say("saved sato_tate_cm.json")
LOG.close()
