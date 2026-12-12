"""hex_prime_waves.py -- prime angles as waves, direction 1 (the ANGLE is the variable).

Question (user, 3 Oct 2026): can the Eisenstein 'prime angles' be treated as waves and added up to give a
staircase like the prime counting function?  This script makes that precise for the Hecke angle
    phi(pp) = 6 arg(pi)  mod 2 pi,   pp = (pi) a split prime ideal of Z[w], w = e^{2 pi i/3},
(the six units act trivially) and tests it numerically on the cached split primes p <= 4e6 (N = 141,448).

Conventions.  The cache hex_prime_angles_4000000.npz stores one representative (A, B), z = A + B w, per rational
split prime p, chosen with A >= 0, -A <= B <= A, smallest A then smallest B.  That rule always lands in the
30-degree wedge arg z in [-30 deg, 0] (checked below), i.e. it picks ONE of the two conjugate prime ideals above p
by its angle.  So the raw phi of the representatives lives on the HALF circle [pi, 2 pi], not on [0, 2 pi): a
staircase built from the representatives alone is flat on [0, pi) and is not Hecke's object.  The canonical object
is the staircase over prime IDEALS, which contains both pp and its conjugate: angles {x_p, 2 pi - x_p} with
    x_p = -6 arg(rep) = pi * theta6(p)  in (0, pi)        (theta6 = {6 arg(pbar/p)/2 pi} from the cache).
That ideal staircase is what is analysed; it is symmetric, so its discrepancy D is odd and its Weyl sums
    W_m = sum_{ideals} e^{-i m phi} = 2 sum_p cos(m x_p)                       are REAL.
Relation to the project's theta6 Weyl sums: sum_p e^{2 pi i k theta6(p)} = sum_p e^{2 i k x_p}, so the
theta6 mode k is the Hecke character chi_{2k} (its real part is W_{2k}/2); the ODD Hecke characters chi_m, m odd,
were never looked at before this script.

Identity (Hecke angle phi on the circle, M points phi_j):
    D(phi) := N(phi) - (M/2 pi) phi = c_0 + sum_{m != 0} W_m e^{i m phi} / (2 pi i m),
    W_m = sum_j e^{-i m phi_j},   c_0 = M/2 - (1/2 pi) sum_j phi_j   (= 0 for a symmetric set).
Derivation: D' = sum_j delta(phi - phi_j) - M/2pi on the circle, so (i m) D^_m = W_m / 2pi for m != 0.
Real form: D(phi) = c_0 + sum_{m >= 1} |W_m| sin(m phi + arg W_m) / (pi m): each prime ideal is the sawtooth
(pi - (phi - phi_j))/2 pi = sum_m sin(m(phi - phi_j))/(pi m), a wave of amplitude 1/(pi m) per mode with phase
phi_j; adding the primes adds the waves coherently, so the staircase's m-th harmonic has amplitude |W_m|/(pi m)
-- the Weyl / Hecke character sum.  For the symmetric ideal set: D(phi) = sum_{m>=1} W_m sin(m phi)/(pi m).

Sections (every number is printed to hex_prime_waves.log and saved to hex_prime_waves.json):
  0  conventions, exclusion zones as seen in the staircase (dips of D at phi = 0 and pi).
  1  Fourier identity: direct quadrature of the coefficients vs W_m/(2 pi i m); exact L2 norm of D (piecewise
     linear) vs Parseval; reconstruction error (max at the steps and on a 2^21 grid, rms) for M = 5, 20, 100, 1000
     for the full set and for the first 2000 primes; Gibbs overshoot measured at the steps once the steps are
     resolved (first 200 and first 2000 primes, M up to 1e5), vs the Wilbraham-Gibbs constant 0.08949.
  2  amplitudes |W_m|, m = 1..200 (and band means to 2000) vs (a) iid uniform angles (symmetric null: W_m real
     N(0, 2N), so E|W_m| = 2 sqrt(N/pi); the unconstrained Rayleigh values sqrt(pi N)/2 and sqrt(2 pi N)/2 are
     also given) and (b) a conjugate-pair Cramer model on the {2,3}-sieved hex lattice with ray points removed
     (the recipe of hex_prime_regularity2.py, rebuilt here: pool = sector points 0 < b < a/2, norm coprime to 6,
     each PAIR included independently with the primes' local density q(n), window h = max(200, 0.05 n)).
  3  discrepancy: sup|D| and ||D||_2 vs iid (Kolmogorov / Cramer-von Mises scale sqrt N) and vs the lattice null;
     sector (number) variance in K equal sectors of the half circle, primes / iid / lattice -- the
     Rudnick-Waxman statistic -- and its Fourier reading.
Figures: hex_prime_waves.png (staircase minus line, reconstructions, zooms, Gibbs), hex_prime_waves_amplitudes.png.
"""
import os, sys, json, math, time
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261003 + 7)
OUT = {}
t0 = time.time()
LOG = open(os.path.join(HERE, "hex_prime_waves.log"), "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); LOG.write(s + "\n"); LOG.flush()
TWO_PI = 2 * math.pi

# ------------------------------------------------------------------ helpers
def weyl(x, M):
    """W_m = 2 sum_p cos(m x_p), m = 1..M  (real Hecke sums over both ideals above each p)."""
    m = np.arange(1, M + 1, dtype=np.float64); W = np.zeros(M)
    chunk = max(1, 8_000_000 // M)
    for i in range(0, len(x), chunk):
        W += np.cos(np.outer(x[i:i + chunk], m)).sum(axis=0)
    return 2.0 * W

def recon(phi, W, M):
    """D_M(phi) = sum_{m<=M} W_m sin(m phi)/(pi m)."""
    m = np.arange(1, M + 1, dtype=np.float64); coef = W[:M] / (math.pi * m)
    out = np.empty(len(phi)); chunk = max(1, 8_000_000 // M)
    for i in range(0, len(phi), chunk):
        out[i:i + chunk] = np.sin(np.outer(phi[i:i + chunk], m)) @ coef
    return out

def recon_grid(W, M, Gg):
    """D_M on the uniform grid phi_k = 2 pi k / Gg via irfft."""
    coef = np.zeros(Gg // 2 + 1, dtype=complex); mm = np.arange(1, M + 1); coef[1:M + 1] = W[:M] / (TWO_PI * 1j * mm)
    return Gg * np.fft.irfft(coef, n=Gg)

def ideal_angles(xs):
    return np.sort(np.concatenate([xs, TWO_PI - xs]))

def D_exact(phi, ideal):
    """N(phi) - (M/2pi) phi for the (sorted) ideal angles, N(phi) = #{phi_j <= phi}."""
    return np.searchsorted(ideal, phi, "right") - (len(ideal) / TWO_PI) * phi

def sup_D(xs):
    """sup over the circle of |D| for the symmetric set built from half-circle angles xs (attained at steps)."""
    xs = np.sort(xs); n = len(xs); c = n / math.pi; j = np.arange(1, n + 1)
    return float(max(np.abs(j - c * xs).max(), np.abs(j - 1 - c * xs).max()))

def l2sq_D(xs):
    """(1/2pi) int_0^{2pi} D^2 (exact, piecewise linear) = (1/pi) int_0^pi D_half^2."""
    xs = np.sort(xs); n = len(xs); c = n / math.pi
    u = np.concatenate([[0.0], xs]); v = np.concatenate([xs, [math.pi]]); j = np.arange(0, n + 1)
    return float((((j - c * u) ** 3 - (j - c * v) ** 3) / (3 * c)).sum() / math.pi)

def sector_var(xs, K):
    cnt = np.histogram(xs, bins=K, range=(0.0, math.pi))[0]
    return float(np.mean((cnt - len(xs) / K) ** 2))

def band(x, q=(5, 95)):
    return [float(v) for v in np.percentile(x, q)]

def gauss_abs_q(mean, sd, alpha=0.05):
    """alpha-quantile of |W| for W ~ N(mean, sd) (bisection)."""
    def cdf(t): return 0.5 * (math.erf((t - mean) / (sd * math.sqrt(2))) - math.erf((-t - mean) / (sd * math.sqrt(2))))
    lo, hi = 0.0, abs(mean) + 10 * sd
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if cdf(mid) < alpha: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

# ------------------------------------------------------------------ 0. data and conventions
say("=== 0. data and conventions ===")
d = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz"))
P, T, A, B = d["P"], d["T"], d["A"], d["B"]; N = len(P)
arg = np.arctan2(B * math.sqrt(3) / 2, A - B / 2)
say("split primes <= 4e6: N = %d ; representative angles arg(rep) in [%.4f deg, %.4f deg] (all in the wedge [-30, 0]: %s)" % (
    N, np.degrees(arg.min()), np.degrees(arg.max()), bool(np.all(arg <= 1e-15) and np.all(arg >= -math.pi / 6 - 1e-12))))
X = -6.0 * arg                                   # Hecke angle of the conjugate ideal, in (0, pi)
assert np.allclose(X, math.pi * T, atol=1e-9) and X.min() > 0 and X.max() < math.pi
phi_rep = (6.0 * arg) % TWO_PI
say("raw phi(rep) = 6 arg(rep) mod 2pi: min %.4f, max %.4f -> fraction in [pi, 2pi]: %.4f (the representative convention selects the ideal by angle; the rep staircase alone is half-circle supported)" % (
    phi_rep.min(), phi_rep.max(), np.mean(phi_rep >= math.pi - 1e-12)))
say("x_p = -6 arg(rep) = pi * theta6(p) in (0, pi): min %.5f max %.5f ; ideal set = {x_p, 2pi - x_p}, 2N = %d angles" % (X.min(), X.max(), 2 * N))
c0_ideal = N - (X.sum() + (TWO_PI * N - X.sum())) / TWO_PI
say("constant c_0 = M/2 - sum phi_j / 2pi: ideal set %.6f (exactly 0 by symmetry) ; rep-only set %.1f (would be -N/4 = %.1f for uniform x)" % (
    c0_ideal, N / 2 - phi_rep.sum() / TWO_PI, -N / 4))
IDEAL = ideal_angles(X)
# exclusion zones seen in the staircase
c_full = 2 * N / TWO_PI
i0 = np.argmin(X); i1 = np.argmax(X)
say("exclusion zone at phi = 0: smallest ideal angle x = %.6f (p = %d, rep (%d,%d), on the line a^2-a+1: %s) -> D(x^-) = -(N/pi) x = %.1f" % (
    X[i0], P[i0], A[i0], B[i0], bool(B[i0] == -1), -c_full * X[i0]))
say("exclusion zone at phi = pi: largest x = %.6f (p = %d, rep (%d,%d), pi - x = %.6f) -> D(x^+) = N - (N/pi) x = %.1f" % (
    X[i1], P[i1], A[i1], B[i1], math.pi - X[i1], N - c_full * X[i1]))
j = np.arange(1, N + 1); XS = np.sort(X)
Dminus = j - 1 - c_full * XS; Dplus = j - c_full * XS
k0 = np.argmin(np.where(XS < 0.5, Dminus, 0)); k1 = np.argmax(np.where(XS > math.pi - 0.5, Dplus, 0))
say("global minimum of D on [0, pi/2): %.1f at phi = %.5f (after %d ideals; the zone edge itself is at %.5f with D = %.1f) ; maximum on (pi/2, pi]: %+.1f at phi = %.5f ; sqrt(2N) = %.1f" % (
    Dminus[k0], XS[k0], k0, X.min(), -c_full * X.min(), Dplus[k1], XS[k1], math.sqrt(2 * N)))
OUT["setup"] = dict(N=N, x_min=float(X.min()), x_max=float(X.max()), D_at_zone_edge=float(-c_full * X.min()), min_D=float(Dminus[k0]), min_D_phi=float(XS[k0]), max_D=float(Dplus[k1]), max_D_phi=float(XS[k1]),
                    rep_fraction_in_upper_half=float(np.mean(phi_rep >= math.pi - 1e-12)))
# the inert and ramified prime ideals (not in the cache): Hecke's staircase runs over ALL prime ideals
def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(X + 1) if s[i]]
INERT = np.array([q for q in primes_upto(math.isqrt(4000000)) if q % 3 == 2], dtype=np.int64); n_inert = len(INERT)
say("prime ideals missing from the cache: %d inert (q), q = 2 mod 3, q^2 <= 4e6 (q <= %d), all at Hecke angle phi = 0 ; one ramified (1 - w), norm 3, phi = pi. Full Hecke staircase has %d points." % (
    n_inert, INERT.max(), 2 * N + n_inert + 1))
OUT["setup"]["n_inert"] = int(n_inert)

# ------------------------------------------------------------------ 1. Fourier identity and reconstruction
say("\n=== 1. Fourier identity, D(phi) = sum_{m>=1} W_m sin(m phi)/(pi m), W_m = 2 sum_p cos(m x_p) ===")
MMAX = 2000
W = weyl(X, MMAX); say("Weyl sums W_1..W_%d computed [%.0f s]; W_1..W_6 = %s" % (MMAX, time.time() - t0, np.round(W[:6], 2).tolist()))
G = 1 << 21; phig = TWO_PI * np.arange(G) / G
Dg = D_exact(phig, IDEAL)
quad = [(1 / G) * np.sum(Dg * np.exp(-1j * m * phig)) for m in range(1, 6)]
pred = [W[m - 1] / (TWO_PI * 1j * m) for m in range(1, 6)]
say("coefficient check (grid quadrature, G = 2^21)  m: quadrature  vs  W_m/(2 pi i m)")
for m in range(1, 6):
    say("   m=%d: %+.5f%+.5fi  vs  %+.5f%+.5fi   |diff| = %.1e" % (m, quad[m - 1].real, quad[m - 1].imag, pred[m - 1].real, pred[m - 1].imag, abs(quad[m - 1] - pred[m - 1])))
say("mean of D over the grid (c_0): %.4f" % Dg.mean())
L2sq = l2sq_D(X); pars = np.cumsum(W ** 2 / (2 * math.pi ** 2 * np.arange(1, MMAX + 1) ** 2))
say("exact ||D||_2^2 = (1/2pi) int D^2 = %.3f ; grid value %.3f ; Parseval partial sums sum_{m<=M} W_m^2/(2 pi^2 m^2): M=5 %.3f, 20 %.3f, 100 %.3f, 1000 %.3f, 2000 %.3f (tail -> steps + zones)" % (
    L2sq, np.mean(Dg ** 2), pars[4], pars[19], pars[99], pars[999], pars[1999]))
OUT["identity"] = dict(coef_check_maxdiff=float(max(abs(q - p) for q, p in zip(quad, pred))), c0_grid=float(Dg.mean()), L2sq_exact=L2sq, L2sq_grid=float(np.mean(Dg ** 2)),
                       parseval_partial={str(M): float(pars[M - 1]) for M in (5, 20, 100, 1000, 2000)})

def recon_report(xs, W, Ms, label, Ggrid=G):
    """max / rms reconstruction error vs M for the symmetric set built from xs."""
    xs = np.sort(xs); n = len(xs); c = n / math.pi; ideal = ideal_angles(xs)
    j = np.arange(1, n + 1); dminus = j - 1 - c * xs; dplus = j - c * xs
    phig_ = TWO_PI * np.arange(Ggrid) / Ggrid; dg = D_exact(phig_, ideal); l2 = l2sq_D(xs)
    rows = []
    for M in Ms:
        dm_steps = recon(xs, W, M)
        err_steps = max(np.abs(dm_steps - dminus).max(), np.abs(dm_steps - dplus).max())
        at_mid = np.abs(dm_steps - 0.5 * (dminus + dplus)).max()
        mm = np.arange(1, M + 1)
        dmg = recon_grid(W, M, Ggrid)
        err_grid = np.abs(dmg - dg); rms_grid = float(np.sqrt(np.mean(err_grid ** 2)))
        rms_pars = float(math.sqrt(max(l2 - np.sum(W[:M] ** 2 / (2 * math.pi ** 2 * mm ** 2)), 0.0)))
        rms_iid = math.sqrt(n / math.pi ** 2 * (np.pi ** 2 / 6 - np.sum(1.0 / mm ** 2)))     # E tail for iid: sum_{m>M} 2n/(2 pi^2 m^2)
        where = phig_[np.argmax(err_grid)]
        rows.append(dict(M=M, max_err_steps=float(err_steps), max_err_step_midpoints=float(at_mid), max_err_grid=float(err_grid.max()), argmax_phi=float(where),
                         rms_grid=rms_grid, rms_parseval=rms_pars, rms_iid_expect=rms_iid, frac_grid_err_gt_1=float(np.mean(err_grid > 1))))
        say("  %s M=%6d: max|D-D_M| at steps %.2f (vs step midpoints %.2f), on grid %.2f at phi=%.4f ; rms %.3f (Parseval %.3f ; iid expectation %.3f ; ratio %.2f) ; frac of circle with |err|>1: %.3f" % (
            label, M, err_steps, at_mid, err_grid.max(), where, rms_grid, rms_pars, rms_iid, rms_grid / rms_iid, np.mean(err_grid > 1)))
    return rows, dg, phig_

say("full set (2N = %d ideal angles), sup|D| = %.2f, ||D||_2 = %.3f:" % (2 * N, sup_D(X), math.sqrt(L2sq)))
rows_full, _, _ = recon_report(X, W, (5, 20, 100, 1000), "full")
OUT["recon_full"] = rows_full
for M in (100, 1000):
    err = np.abs(recon_grid(W, M, G) - Dg)
    away = (np.minimum(np.abs(phig - 0), np.abs(TWO_PI - phig)) > 0.05) & (np.abs(phig - math.pi) > 0.05)
    say("  full M=%d: max error within 0.05 rad of phi=0 or pi: %.2f ; elsewhere: %.2f (sup error is the exclusion-zone spike: %s)" % (M, err[~away].max(), err[away].max(), bool(err[~away].max() > err[away].max())))
    OUT["recon_full_zone_vs_rest_M%d" % M] = dict(near_zones=float(err[~away].max()), elsewhere=float(err[away].max()))

n2 = 2000; X2 = X[:n2]; W2 = weyl(X2, 100000)
say("first %d primes (p <= %d; 2n = %d ideal angles), sup|D| = %.2f, ||D||_2 = %.3f:" % (n2, P[n2 - 1], 2 * n2, sup_D(X2), math.sqrt(l2sq_D(X2))))
rows_2000, dg2, _ = recon_report(X2, W2, (5, 20, 100, 1000, 10000, 100000), "2000", Ggrid=1 << 20)
OUT["recon_2000"] = rows_2000
OUT["setup"]["p_2000"] = int(P[n2 - 1])

def gibbs(xs, W, Ms, label):
    """overshoot of D_M over D at phi_j + pi/M (just right of each step), once pi/M < min gap / 2."""
    ideal = ideal_angles(xs); gaps = np.diff(np.concatenate([ideal, [ideal[0] + TWO_PI]])); gmin = gaps.min()
    res = []
    for M in Ms:
        h = math.pi / M; pts = ideal + h
        dm = recon(pts, W, M); dex = D_exact(pts % TWO_PI, ideal)
        over = dm - dex
        resolved = h < gmin / 2
        res.append(dict(M=M, h=h, min_gap=float(gmin), resolved=bool(resolved), max_over=float(over.max()), median_over=float(np.median(over)), mean_over=float(over.mean())))
        say("  %s M=%6d: pi/M = %.1e (min step gap %.1e, steps resolved: %s) ; overshoot D_M - D at phi_j + pi/M: median %.4f, mean %.4f, max %.4f  [Gibbs constant 0.08949]" % (
            label, M, h, gmin, resolved, np.median(over), over.mean(), over.max()))
    return res
say("Gibbs overshoot (Wilbraham-Gibbs constant Si(pi)/pi - 1/2 = %.5f per unit jump):" % (1.851937051982466 / math.pi - 0.5))
n3 = 200; X3 = X[:n3]; W3 = weyl(X3, 100000)
OUT["gibbs_200"] = gibbs(X3, W3, (100, 1000, 10000, 100000), "200 primes")
OUT["gibbs_2000"] = gibbs(X2, W2, (1000, 10000, 100000), "2000 primes")
OUT["gibbs_full_M1000"] = gibbs(X, W, (1000,), "full set")

# ------------------------------------------------------------------ 2. amplitudes vs nulls
say("\n=== 2. amplitudes |W_m|, m = 1..200, vs iid and the lattice (Cramer) null ===")
M2 = 200; m2 = np.arange(1, M2 + 1)
sd_iid = math.sqrt(2 * N)                         # symmetric iid null: W_m ~ N(0, 2N)
E_abs_sym = sd_iid * math.sqrt(2 / math.pi); q5_sym = sd_iid * 0.0627068
say("iid references for |W_m|: symmetric null (W real, var 2N): E|W| = 2 sqrt(N/pi) = %.1f, 5%% quantile %.1f ; unconstrained Rayleigh over N angles sqrt(pi N)/2 = %.1f ; over 2N angles sqrt(2 pi N)/2 = %.1f" % (
    E_abs_sym, q5_sym, math.sqrt(math.pi * N) / 2, math.sqrt(2 * math.pi * N) / 2))
S = W[:M2] / sd_iid
say("primes: S_m = W_m/sqrt(2N) for m = 1..12: %s" % np.round(S[:12], 3).tolist())
say("        |W_m|/sqrt(N) (project normalisation; symmetric-iid expectation %.3f): m=1..12 %s" % (E_abs_sym / math.sqrt(N), np.round(np.abs(W[:12]) / math.sqrt(N), 3).tolist()))
cplx = np.array([np.sum(np.exp(2j * k * X)) for k in (1, 2, 3, 4, 6, 12)]) / math.sqrt(N)
say("cross-check vs hex_prime_regularity2.log sqrt(N)|W_k(theta6)| (0.09, 0.56, 0.31, 0.47, 0.68, 0.16 at k = 1,2,3,4,6,12): %s" % np.round(np.abs(cplx), 3).tolist())
R_iid = 100
Ks = [2, 3, 4, 6, 8, 12, 14, 16, 24, 32, 48, 64, 100, 141, 200, 500, 1414]
iid_sup, iid_l2, iid_sec, iid_W = [], [], [], []
for r in range(R_iid):
    u = rng.random(N) * math.pi
    iid_sup.append(sup_D(u)); iid_l2.append(math.sqrt(l2sq_D(u))); iid_sec.append([sector_var(u, K) for K in Ks])
    if r < 60: iid_W.append(weyl(u, M2))
iid_sup, iid_l2, iid_sec, iid_W = map(np.array, (iid_sup, iid_l2, iid_sec, iid_W))
say("iid simulation (R=%d): mean|W_m| over m,reps %.1f (theory %.1f) ; 5%% quantile of |W_m| pooled %.1f (theory %.1f)  [%.0f s]" % (R_iid, np.abs(iid_W).mean(), E_abs_sym, np.percentile(np.abs(iid_W), 5), q5_sym, time.time() - t0))

say("lattice null: enumerating sector pairs 0 < b < a/2 with norm coprime to 6, norm <= 4e6 ...")
XL = 4000000
amax = math.isqrt(4 * XL // 3) + 2; As, Bs = [], []
for a in range(2, amax + 1):
    b = np.arange(1, (a - 1) // 2 + 1, dtype=np.int64); n = a * a - a * b + b * b
    ok = (n <= XL) & (n % 2 == 1) & (n % 3 != 0) & (n > 3)
    if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
LA = np.concatenate(As); LB = np.concatenate(Bs); LN = LA * LA - LA * LB + LB * LB
o = np.argsort(LN, kind="stable"); LA, LB, LN = LA[o], LB[o], LN[o]
LX = 6.0 * np.arctan2(LB * math.sqrt(3) / 2, LA - LB / 2)
assert LX.min() > 0 and LX.max() < math.pi
PA, PB = A - B, -B; assert np.all(PA * PA - PA * PB + PB * PB == P) and np.all((PB > 0) & (2 * PB < PA))
pos = np.searchsorted(LN, P, "left"); cnt = np.searchsorted(LN, P, "right") - pos; assert np.all(cnt == 1), "each split prime norm should give exactly one pool pair"
assert np.allclose(LX[pos], X, atol=1e-9)
hq = np.maximum(200.0, 0.05 * LN); lo_n = np.maximum(LN - hq, 7.0); hi_n = np.minimum(LN + hq, float(XL))
npr = np.searchsorted(P, hi_n, "right") - np.searchsorted(P, lo_n, "left"); npair = np.searchsorted(LN, hi_n, "right") - np.searchsorted(LN, lo_n, "left")
Q = np.minimum(1.0, npr / np.maximum(npair, 1))
say("  pool: %d pairs (%d primes among them) ; q(n) median at n~1e3 %.3f, 1e4 %.3f, 1e5 %.3f, 1e6 %.3f, 4e6 %.3f ; sum q = %.0f (N = %d)" % (
    len(LN), N, *[float(np.median(Q[(LN > 0.9 * x) & (LN < 1.1 * x)])) for x in (1e3, 1e4, 1e5, 1e6, 3.9e6)], Q.sum(), N))
mu_lat = np.zeros(M2); var_lat = np.zeros(M2)
for i in range(0, len(LX), 40000):
    C = np.cos(np.outer(LX[i:i + 40000], m2)); q = Q[i:i + 40000, None]
    mu_lat += (q * C).sum(axis=0); var_lat += (q * (1 - q) * C * C).sum(axis=0)
mu_lat *= 2; sd_lat = 2 * np.sqrt(var_lat)
say("  Cramer model, analytic: mean W_m (lattice bias) m=1..12: %s ; sd m=1..12: %s (iid sd %.1f)" % (np.round(mu_lat[:12], 1).tolist(), np.round(sd_lat[:12], 1).tolist(), sd_iid))
say("  mean bias by parity: even m<=200 mean %+.1f, odd m<=200 mean %+.1f ; |bias|/sd: even %.2f, odd %.2f" % (
    mu_lat[1::2].mean(), mu_lat[0::2].mean(), np.abs(mu_lat[1::2] / sd_lat[1::2]).mean(), np.abs(mu_lat[0::2] / sd_lat[0::2]).mean()))
Wpool = weyl(LX, 12) / 2
say("  unweighted pool sum_pairs cos(m x), m=1..12 (lattice directions are equidistributed up to boundary terms): %s (pool size %d)" % (np.round(Wpool, 1).tolist(), len(LX)))
oX = np.argsort(LX); LXs = LX[oX]; cum = np.cumsum(Q[oX]); cl = Q.sum() / math.pi
Dlat = cum - cl * LXs
say("  Cramer expected D near 0: min %.1f at phi=%.5f ; near pi: max %+.1f at phi=%.5f  (primes: %.1f at %.5f ; %+.1f at %.5f)" % (
    Dlat[LXs < 0.5].min(), LXs[LXs < 0.5][np.argmin(Dlat[LXs < 0.5])], Dlat[LXs > math.pi - 0.5].max(), LXs[LXs > math.pi - 0.5][np.argmax(Dlat[LXs > math.pi - 0.5])], Dminus[k0], XS[k0], Dplus[k1], XS[k1]))
varlat_cum = np.cumsum((Q * (1 - Q))[oX])
say("  D profile, primes vs Cramer expectation (sd = sqrt(sum q(1-q)) over the sector):")
OUT["lattice_null_profile"] = []
for ph in (0.003, 0.01, 0.03, 0.1, 0.2, 0.286, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.1, 3.138):
    kp = np.searchsorted(XS, ph, "right"); dp = kp - c_full * ph
    kl = np.searchsorted(LXs, ph, "right"); dl = (cum[kl - 1] if kl else 0.0) - cl * ph; sl = math.sqrt(varlat_cum[kl - 1]) if kl else 0.0
    OUT["lattice_null_profile"].append(dict(phi=ph, D_primes=float(dp), D_lat=float(dl), sd_lat=float(sl), z=float((dp - dl) / sl) if sl else None))
    say("    phi=%.3f: primes D=%+8.1f ; Cramer E[D]=%+8.1f sd %6.1f ; z=%+.2f" % (ph, dp, dl, sl, (dp - dl) / sl if sl else float("nan")))
OUT["lattice_null"] = dict(pool_pairs=int(len(LN)), sum_q=float(Q.sum()), mu_lat_1to12=mu_lat[:12].tolist(), sd_lat_1to12=sd_lat[:12].tolist(),
                           bias_even_mean=float(mu_lat[1::2].mean()), bias_odd_mean=float(mu_lat[0::2].mean()),
                           D_expected_dip0=float(Dlat[LXs < 0.5].min()), D_expected_peak_pi=float(Dlat[LXs > math.pi - 0.5].max()), pool_unweighted_cos_sums=Wpool.tolist())
# where does the lattice bias come from?  the ray ideals (a), a coprime to 6, a^2 <= 4e6, which the pool excludes: a Cramer weight q(a^2) each
ray_a = np.array([a for a in range(5, math.isqrt(XL) + 1) if a % 2 == 1 and a % 3 != 0]); ray_n = ray_a * ray_a
ray_q = np.interp(ray_n, LN, Q)
say("  ray ideals (a) excluded from the pool: %d with a coprime to 6, a^2 <= 4e6 ; Cramer weight sum q(a^2) = %.1f -- compare the flat bias of W_m (%.1f) and the actual count of inert prime ideals %d" % (
    len(ray_a), ray_q.sum(), mu_lat.mean(), n_inert))
OUT["lattice_null"]["ray_ideals"] = int(len(ray_a)); OUT["lattice_null"]["ray_weight"] = float(ray_q.sum()); OUT["lattice_null"]["mu_lat_mean"] = float(mu_lat.mean())
R_lat = 100; lat_W, lat_sup, lat_l2, lat_sec, lat_n = [], [], [], [], []
for r in range(R_lat):
    sel = rng.random(len(LX)) < Q; xs = LX[sel]; lat_n.append(int(sel.sum()))
    lat_W.append(weyl(xs, M2)); lat_sup.append(sup_D(xs)); lat_l2.append(math.sqrt(l2sq_D(xs))); lat_sec.append([sector_var(xs, K) for K in Ks])
lat_W, lat_sup, lat_l2, lat_sec, lat_n = map(np.array, (lat_W, lat_sup, lat_l2, lat_sec, lat_n))
say("  Cramer replicates R=%d: sizes %d..%d (N=%d) ; simulated mean W_m vs analytic, m=1..6: %s vs %s ; simulated sd vs analytic: %s vs %s  [%.0f s]" % (
    R_lat, lat_n.min(), lat_n.max(), N, np.round(lat_W.mean(axis=0)[:6], 1).tolist(), np.round(mu_lat[:6], 1).tolist(), np.round(lat_W.std(axis=0)[:6], 1).tolist(), np.round(sd_lat[:6], 1).tolist(), time.time() - t0))

absW = np.abs(W[:M2])
q5_lat_analytic = np.array([gauss_abs_q(mu_lat[k], sd_lat[k]) for k in range(M2)])
q5_lat_sim = np.percentile(np.abs(lat_W), 5, axis=0)
below_iid = m2[absW < q5_sym]; below_lat = m2[absW < q5_lat_analytic]; below_lat_sim = m2[absW < q5_lat_sim]
say("primes below the 5%% quantile of |W_m| (expected 10 of 200 under each null):")
say("  iid (symmetric, q5 = %.1f): %d modes: %s" % (q5_sym, len(below_iid), below_iid.tolist()))
say("  lattice analytic Gaussian:   %d modes: %s" % (len(below_lat), below_lat.tolist()))
say("  lattice simulated (R=%d):    %d modes: %s" % (R_lat, len(below_lat_sim), below_lat_sim.tolist()))
cnt_iid = [(np.abs(iid_W[r]) < q5_sym).sum() for r in range(len(iid_W))]; cnt_lat = [(np.abs(lat_W[r]) < q5_lat_analytic).sum() for r in range(R_lat)]
say("  calibration: count below q5 per replicate, iid %.1f +- %.1f ; lattice %.1f +- %.1f (binomial 10 +- 3.1)" % (np.mean(cnt_iid), np.std(cnt_iid), np.mean(cnt_lat), np.std(cnt_lat)))
# z-scores of the primes' W_m against the lattice null's own mean / sd
z_lat = (W[:M2] - mu_lat) / sd_lat
say("  primes' z = (W_m - mu_lat)/sd_lat, m=1..12: %s ; mean z over m<=200 %+.3f, mean z^2 %.3f (null 1) ; modes with |z| > 2.5: %s" % (
    np.round(z_lat[:12], 2).tolist(), z_lat.mean(), np.mean(z_lat ** 2), m2[np.abs(z_lat) > 2.5].tolist()))
S50 = S[:50]
say("  distribution of |S_m| for m <= 50: rms %.3f (iid 1, lattice reps %.3f) ; fraction below the iid median 0.6745: %.2f (iid 0.50) ; max |S_m| %.2f" % (
    np.sqrt(np.mean(S50 ** 2)), np.mean(np.sqrt(np.mean((lat_W[:, :50] / sd_iid) ** 2, axis=1))), np.mean(np.abs(S50) < 0.6745), np.abs(S50).max()))
OUT["S50"] = dict(rms=float(np.sqrt(np.mean(S50 ** 2))), rms_lat=float(np.mean(np.sqrt(np.mean((lat_W[:, :50] / sd_iid) ** 2, axis=1)))), frac_below_median=float(np.mean(np.abs(S50) < 0.6745)))
def agg(absw, lo, hi): return float(absw[lo - 1:hi].mean())
bands = [(1, 10), (11, 50), (51, 200)]
say("mean |W_m|/E_iid by band (E_iid = %.1f):  primes | iid reps [5,95] | lattice reps mean [5,95]" % E_abs_sym)
OUT["bands"] = {}
for lo, hi in bands:
    pr = agg(absW, lo, hi) / E_abs_sym; ii = np.array([agg(np.abs(iid_W[r]), lo, hi) for r in range(len(iid_W))]) / E_abs_sym; ll = np.array([agg(np.abs(lat_W[r]), lo, hi) for r in range(R_lat)]) / E_abs_sym
    say("  m in [%3d,%3d]: %.3f | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] ; p(lattice <= primes) = %.3f" % (lo, hi, pr, ii.mean(), *band(ii), ll.mean(), *band(ll), np.mean(ll <= pr)))
    OUT["bands"]["%d-%d" % (lo, hi)] = dict(primes=pr, iid_mean=float(ii.mean()), iid_band=band(ii), lat_mean=float(ll.mean()), lat_band=band(ll), p_lat=float(np.mean(ll <= pr)))
absWall = np.abs(W)
say("beyond 200 (primes only, no simulation): mean |W_m|/E_iid for m in [201,500] %.3f, [501,1000] %.3f, [1001,2000] %.3f" % (
    agg(absWall, 201, 500) / E_abs_sym, agg(absWall, 501, 1000) / E_abs_sym, agg(absWall, 1001, 2000) / E_abs_sym))
chi2 = float(np.sum(S ** 2)); chi2_lat = np.sum((lat_W / sd_iid) ** 2, axis=1)
say("sum_{m<=200} S_m^2: primes %.1f (iid: chi^2_200, mean 200, sd 20 -> z = %+.2f) ; lattice reps %.1f [%.1f, %.1f]" % (chi2, (chi2 - 200) / 20, chi2_lat.mean(), *band(chi2_lat)))
say("parity split of S_m^2 (m<=200): even %.1f, odd %.1f (each chi^2_100: 100 +- 14) ; lattice reps even %.1f, odd %.1f" % (
    np.sum(S[1::2] ** 2), np.sum(S[0::2] ** 2), np.mean(np.sum((lat_W[:, 1::2] / sd_iid) ** 2, axis=1)), np.mean(np.sum((lat_W[:, 0::2] / sd_iid) ** 2, axis=1))))
OUT["amplitudes"] = dict(S_1to20=S[:20].tolist(), absW_over_sqrtN_1to12=(absW[:12] / math.sqrt(N)).tolist(), crosscheck_theta6=np.abs(cplx).tolist(),
                         below_q5_iid=below_iid.tolist(), below_q5_lat_analytic=below_lat.tolist(), below_q5_lat_sim=below_lat_sim.tolist(),
                         z_lat_1to12=z_lat[:12].tolist(), z_lat_mean=float(z_lat.mean()), z_lat_meansq=float(np.mean(z_lat ** 2)),
                         chi2_200=chi2, chi2_200_lat=band(chi2_lat) + [float(chi2_lat.mean())], E_abs_sym=E_abs_sym, q5_sym=q5_sym,
                         beyond200={"201-500": agg(absWall, 201, 500) / E_abs_sym, "501-1000": agg(absWall, 501, 1000) / E_abs_sym, "1001-2000": agg(absWall, 1001, 2000) / E_abs_sym})

# ------------------------------------------------------------------ 2b. the full Hecke staircase: split + inert + ramified prime ideals
say("\n=== 2b. full prime-ideal staircase (split ideals + %d inert at phi = 0 + ramified at phi = pi) ===" % n_inert)
sgn = (-1.0) ** np.arange(1, MMAX + 1)
W_all = W + n_inert + sgn                                   # W_m^all = W_m + n_inert * 1 + (-1)^m
M_all = 2 * N + n_inert + 1; c0_all = n_inert / 2.0          # c_0 = M/2 - sum phi_j / 2pi
def sup_general(phis):
    phis = np.sort(phis); Mp = len(phis); c = Mp / TWO_PI; jj = np.arange(1, Mp + 1)
    return float(max(np.abs(jj - c * phis).max(), np.abs(jj - 1 - c * phis).max()))
def l2sq_general(phis):
    phis = np.sort(phis); Mp = len(phis); c = Mp / TWO_PI
    u = np.concatenate([[0.0], phis]); v = np.concatenate([phis, [TWO_PI]]); jj = np.arange(0, Mp + 1)
    return float((((jj - c * u) ** 3 - (jj - c * v) ** 3) / (3 * c)).sum() / TWO_PI)
ALL = np.concatenate([np.zeros(n_inert), IDEAL, [math.pi]])
sup_all = sup_general(ALL); l2sq_all = l2sq_general(ALL); l2c_all = math.sqrt(l2sq_all - c0_all ** 2)
pars_all = np.sum(W_all[:MMAX] ** 2 / (2 * math.pi ** 2 * np.arange(1, MMAX + 1) ** 2))
say("full staircase: c_0 = n_inert/2 = %.1f ; sup|D| = %.1f (= %.3f sqrt N; the jump of %d at phi = 0 alone gives >= %.1f) ; ||D - c_0||_2 = %.2f (%.3f sqrt N) ; Parseval to M=2000 %.2f -> %.1f%% of ||D - c_0||^2" % (
    c0_all, sup_all, sup_all / math.sqrt(N), n_inert, n_inert / 2, l2c_all, l2c_all / math.sqrt(N), pars_all, 100 * pars_all / (l2sq_all - c0_all ** 2)))
S_all = W_all[:M2] / sd_iid
say("W_m^all = W_m + %d + (-1)^m: m=1..12 %s ; S_m^all = W^all/sqrt(2N): %s" % (n_inert, np.round(W_all[:12], 1).tolist(), np.round(S_all[:12], 3).tolist()))
say("mean over m<=200: W_m^split %+.1f (Cramer mean %+.1f) ; W_m^all %+.1f (Cramer-with-ray mean %+.1f ; iid-plus-inert would be %+.1f)" % (
    W[:M2].mean(), mu_lat.mean(), W_all[:M2].mean(), mu_lat.mean() + n_inert, n_inert))
chi2_all = float(np.sum(S_all ** 2))
lat_W_all = lat_W + n_inert + sgn[:M2]; iid_W_all = iid_W + n_inert + sgn[:M2]
chi2_lat_all = np.sum((lat_W_all / sd_iid) ** 2, axis=1); chi2_iid_all = np.sum((iid_W_all / sd_iid) ** 2, axis=1)
say("sum_{m<=200} (S_m^all)^2: primes %.1f ; iid split + deterministic inert %.1f [%.1f, %.1f] ; Cramer split + inert %.1f [%.1f, %.1f] ; p(lat <= primes) = %.3f" % (
    chi2_all, chi2_iid_all.mean(), *band(chi2_iid_all), chi2_lat_all.mean(), *band(chi2_lat_all), np.mean(chi2_lat_all <= chi2_all)))
say("mean |W_m^all|/E_iid by band: [1,10] %.3f  [11,50] %.3f  [51,200] %.3f  (Cramer+inert reps: %.3f  %.3f  %.3f)" % (
    *[agg(np.abs(W_all[:M2]), lo, hi) / E_abs_sym for lo, hi in bands], *[np.mean([agg(np.abs(lat_W_all[r]), lo, hi) for r in range(R_lat)]) / E_abs_sym for lo, hi in bands]))
OUT["full_staircase"] = dict(n_inert=int(n_inert), c0=c0_all, sup=sup_all, sup_over_sqrtN=sup_all / math.sqrt(N), l2_centred_over_sqrtN=l2c_all / math.sqrt(N), W_all_1to12=W_all[:12].tolist(), S_all_1to12=S_all[:12].tolist(),
                             mean_W_split=float(W[:M2].mean()), mean_W_all=float(W_all[:M2].mean()), mu_lat_mean=float(mu_lat.mean()), chi2_all=chi2_all,
                             chi2_iid_all=band(chi2_iid_all) + [float(chi2_iid_all.mean())], chi2_lat_all=band(chi2_lat_all) + [float(chi2_lat_all.mean())], p_lat=float(np.mean(chi2_lat_all <= chi2_all)),
                             bands_all={"%d-%d" % (lo, hi): agg(np.abs(W_all[:M2]), lo, hi) / E_abs_sym for lo, hi in bands})

# ------------------------------------------------------------------ 3. discrepancy and sector variance
say("\n=== 3. discrepancy sup|D|, ||D||_2 and sector variance (split ideals, symmetric staircase) ===")
supP = sup_D(X); l2P = math.sqrt(L2sq)
say("sup|D| / sqrt(N): primes %.3f ; iid reps %.3f [%.3f, %.3f] (Kolmogorov mean sqrt(pi/2) ln 2 = 0.8687) ; lattice reps %.3f [%.3f, %.3f] ; p(lat <= primes) %.3f" % (
    supP / math.sqrt(N), (iid_sup / math.sqrt(N)).mean(), *band(iid_sup / math.sqrt(N)), (lat_sup / np.sqrt(lat_n)).mean(), *band(lat_sup / np.sqrt(lat_n)), np.mean(lat_sup / np.sqrt(lat_n) <= supP / math.sqrt(N))))
say("||D||_2 / sqrt(N): primes %.3f ; iid reps %.3f [%.3f, %.3f] (Cramer-von Mises mean sqrt(1/6) = 0.408) ; lattice reps %.3f [%.3f, %.3f] ; p(lat <= primes) %.3f" % (
    l2P / math.sqrt(N), (iid_l2 / math.sqrt(N)).mean(), *band(iid_l2 / math.sqrt(N)), (lat_l2 / np.sqrt(lat_n)).mean(), *band(lat_l2 / np.sqrt(lat_n)), np.mean(lat_l2 / np.sqrt(lat_n) <= l2P / math.sqrt(N))))
big0 = abs(Dminus[k0]) >= abs(Dplus[k1])
say("sup|D| for the primes is attained at phi = %.5f (D = %+.1f) -- %s" % (
    XS[k0] if big0 else XS[k1], Dminus[k0] if big0 else Dplus[k1],
    "at the exclusion-zone edge" if abs((XS[k0] if big0 else XS[k1]) - (X.min() if big0 else X.max())) < 1e-6 else "a broad deficit, NOT the zone edge (D at the edge = %.1f)" % (-c_full * X.min())))
away = (XS > 0.05) & (XS < math.pi - 0.05)
sup_away = float(max(np.abs(Dminus[away]).max(), np.abs(Dplus[away]).max()))
lat_sup_away = []
for r in range(R_lat):
    sel = rng.random(len(LX)) < Q; xs = np.sort(LX[sel]); n_ = len(xs); c_ = n_ / math.pi; jj = np.arange(1, n_ + 1); aw = (xs > 0.05) & (xs < math.pi - 0.05)
    lat_sup_away.append(max(np.abs(jj[aw] - 1 - c_ * xs[aw]).max(), np.abs(jj[aw] - c_ * xs[aw]).max()) / math.sqrt(n_))
say("sup|D| excluding 0.05 rad around phi = 0 and pi: primes %.3f sqrt(N) ; lattice reps %.3f [%.3f, %.3f] ; p(lat <= primes) %.3f" % (
    sup_away / math.sqrt(N), np.mean(lat_sup_away), *band(lat_sup_away), np.mean(np.array(lat_sup_away) <= sup_away / math.sqrt(N))))
OUT["discrepancy"] = dict(sup_over_sqrtN=supP / math.sqrt(N), sup_iid=band(iid_sup / math.sqrt(N)) + [float((iid_sup / math.sqrt(N)).mean())], sup_lat=band(lat_sup / np.sqrt(lat_n)) + [float((lat_sup / np.sqrt(lat_n)).mean())],
                          l2_over_sqrtN=l2P / math.sqrt(N), l2_iid=band(iid_l2 / math.sqrt(N)) + [float((iid_l2 / math.sqrt(N)).mean())], l2_lat=band(lat_l2 / np.sqrt(lat_n)) + [float((lat_l2 / np.sqrt(lat_n)).mean())],
                          sup_away_from_zones=sup_away / math.sqrt(N), sup_away_lat=band(lat_sup_away) + [float(np.mean(lat_sup_away))],
                          p_lat_sup=float(np.mean(lat_sup / np.sqrt(lat_n) <= supP / math.sqrt(N))), p_lat_l2=float(np.mean(lat_l2 / np.sqrt(lat_n) <= l2P / math.sqrt(N))),
                          p_lat_sup_away=float(np.mean(np.array(lat_sup_away) <= sup_away / math.sqrt(N))))
say("sector variance V_K = mean_k (N_k - N/K)^2 over K equal sectors of the half circle (= windows of L = N/K consecutive angles):")
say("  %5s %8s | %9s | %-32s | %-38s | ratio primes/iid  primes/lat  lat/iid" % ("K", "L=N/K", "primes", "iid mean [5,95]", "lattice mean [5,95]  p"))
OUT["sector_variance"] = []
for i, K in enumerate(Ks):
    v = sector_var(X, K); vi = iid_sec[:, i]; vl = lat_sec[:, i]
    row = dict(K=K, L=N / K, primes=v, iid_mean=float(vi.mean()), iid_band=band(vi), lat_mean=float(vl.mean()), lat_band=band(vl), p_lat=float(np.mean(vl <= v)), ratio_iid=v / vi.mean(), ratio_lat=v / vl.mean(), lat_over_iid=float(vl.mean() / vi.mean()))
    OUT["sector_variance"].append(row)
    say("  %5d %8.0f | %9.1f | %9.1f [%8.1f, %8.1f] | %9.1f [%8.1f, %8.1f] %.2f | %.3f  %.3f  %.3f" % (K, N / K, v, vi.mean(), *band(vi), vl.mean(), *band(vl), row["p_lat"], row["ratio_iid"], row["ratio_lat"], row["lat_over_iid"]))
say("Fourier reading: N_k - N/K = D(b_k) - D(a_k) = sum_m W_m [sin(m b_k) - sin(m a_k)]/(pi m): V_K is a weighted sum of W_m^2 concentrated on m <~ K, so sub-Poisson sector variance at K <~ 50 and sub-random |W_m| at small m are the same fact.")

# ------------------------------------------------------------------ figures
say("\nfigures ...")
fig, ax = plt.subplots(3, 2, figsize=(15, 13))
sub = slice(0, G, 64)
ax[0, 0].plot(phig[sub], Dg[sub], color="0.25", lw=0.6, label="D(phi) = N(phi) - (2N/2pi) phi, all 2N = %d ideal angles" % (2 * N))
for M, col in ((5, "C3"), (20, "C1"), (100, "C2")):
    ax[0, 0].plot(phig[sub], recon_grid(W, M, G)[sub], color=col, lw=1.0, label="M = %d modes" % M)
ax[0, 0].axhline(0, color="k", lw=0.5); ax[0, 0].set_xlim(0, TWO_PI); ax[0, 0].set_xlabel("Hecke angle phi = 6 arg(pi) mod 2pi"); ax[0, 0].set_ylabel("staircase minus line")
ax[0, 0].set_title("split Eisenstein prime ideals, norm <= 4e6: staircase minus line and Fourier partial sums"); ax[0, 0].legend(fontsize=8, loc="lower left")
G2 = 1 << 20; phig2 = TWO_PI * np.arange(G2) / G2; sub2 = slice(0, G2, 32)
ax[0, 1].plot(phig2[sub2], dg2[sub2], color="0.25", lw=0.6, label="D(phi), first 2000 primes (p <= %d), 4000 ideal angles" % P[n2 - 1])
for M, col in ((5, "C3"), (20, "C1"), (100, "C2"), (1000, "C0")):
    ax[0, 1].plot(phig2[sub2], recon_grid(W2, M, G2)[sub2], color=col, lw=0.9, label="M = %d" % M)
ax[0, 1].axhline(0, color="k", lw=0.5); ax[0, 1].set_xlim(0, TWO_PI); ax[0, 1].set_xlabel("phi"); ax[0, 1].set_title("first 2000 primes"); ax[0, 1].legend(fontsize=8, loc="lower left")
zoom = 0.06; sel = phig < zoom
ax[1, 0].plot(phig[sel], Dg[sel], color="0.25", lw=0.8, label="primes (exact D)")
selL = LXs < zoom; ax[1, 0].plot(LXs[selL], Dlat[selL], color="C1", lw=1.2, label="Cramer lattice model, expected D")
for M, col in ((100, "C2"), (1000, "C0")):
    ax[1, 0].plot(phig[sel], recon_grid(W, M, G)[sel], color=col, lw=0.9, label="primes, M = %d" % M)
ax[1, 0].axhline(0, color="k", lw=0.5); ax[1, 0].set_xlabel("phi (zoom at the unit-ray exclusion zone)"); ax[1, 0].set_title("the dip at phi = 0 is lattice geometry (no lattice point within sqrt3/2 of the ray)"); ax[1, 0].legend(fontsize=8)
lo, hi = 2.0, 2.0 + 0.004; sel = (phig > lo) & (phig < hi)
ax[1, 1].step(phig[sel], Dg[sel], where="post", color="0.25", lw=0.8, label="exact D (steps = individual prime ideals)")
for M, col in ((100, "C2"), (1000, "C0")):
    ax[1, 1].plot(phig[sel], recon_grid(W, M, G)[sel], color=col, lw=1.0, label="M = %d" % M)
ax[1, 1].set_xlabel("phi"); ax[1, 1].set_title("generic zoom: M = 1000 modes cannot resolve steps 2pi/2N = %.1e apart" % (TWO_PI / (2 * N))); ax[1, 1].legend(fontsize=8)
ideal3 = ideal_angles(X3); gaps3 = np.diff(ideal3); jbest = np.argmax(np.minimum(gaps3[1:], gaps3[:-1])) + 1; s0 = ideal3[jbest]
w = 0.4 * min(gaps3[jbest - 1], gaps3[jbest]); pts = np.linspace(s0 - w, s0 + w, 4001)
ax[2, 0].step(pts, D_exact(pts, ideal3), where="post", color="0.25", lw=1.0, label="exact D, first 200 primes")
for M, col in ((1000, "C2"), (10000, "C0"), (100000, "C3")):
    ax[2, 0].plot(pts, recon(pts, W3, M), color=col, lw=0.9, label="M = %d" % M)
ax[2, 0].set_xlim(s0 - w, s0 + w); ax[2, 0].set_xlabel("phi (one step)"); ax[2, 0].set_title("Gibbs overshoot at a resolved step -> 8.9% of the unit jump"); ax[2, 0].legend(fontsize=8)
Ms_f = [r["M"] for r in rows_full]; Ms_2 = [r["M"] for r in rows_2000]
ax[2, 1].loglog(Ms_f, [r["rms_grid"] for r in rows_full], "o-", color="C0", label="rms error, full set")
ax[2, 1].loglog(Ms_f, [r["rms_iid_expect"] for r in rows_full], "--", color="C0", alpha=0.6, label="iid expectation, full")
ax[2, 1].loglog(Ms_f, [r["max_err_grid"] for r in rows_full], "s-", color="C3", label="max error, full set")
ax[2, 1].loglog(Ms_2, [r["rms_grid"] for r in rows_2000], "o-", color="C2", label="rms error, 2000 primes")
ax[2, 1].loglog(Ms_2, [r["rms_iid_expect"] for r in rows_2000], "--", color="C2", alpha=0.6, label="iid expectation, 2000")
ax[2, 1].loglog(Ms_2, [r["max_err_grid"] for r in rows_2000], "s-", color="C1", label="max error, 2000 primes")
ax[2, 1].set_xlabel("number of modes M"); ax[2, 1].set_ylabel("|D - D_M|"); ax[2, 1].set_title("reconstruction error vs M"); ax[2, 1].legend(fontsize=8); ax[2, 1].grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "hex_prime_waves.png"), dpi=130); plt.close(fig)

fig, ax = plt.subplots(2, 1, figsize=(13, 9))
ax[0].plot(m2, absW / E_abs_sym, "o-", color="C0", ms=3, lw=0.8, label="primes |W_m| / E_iid|W|")
ax[0].fill_between(m2, np.percentile(np.abs(iid_W), 5, axis=0) / E_abs_sym, np.percentile(np.abs(iid_W), 95, axis=0) / E_abs_sym, color="0.6", alpha=0.3, label="iid 5-95% band")
ax[0].fill_between(m2, q5_lat_sim / E_abs_sym, np.percentile(np.abs(lat_W), 95, axis=0) / E_abs_sym, color="C1", alpha=0.25, label="lattice (Cramer) 5-95% band")
ax[0].plot(m2, np.abs(mu_lat) / E_abs_sym, color="C1", lw=1.0, label="|lattice bias| = |E_Cramer W_m| / E_iid|W|")
ax[0].plot(below_lat_sim, (absW / E_abs_sym)[below_lat_sim - 1], "v", color="C3", ms=7, label="below lattice 5% quantile")
ax[0].axhline(1, color="k", lw=0.5); ax[0].set_xlabel("Hecke mode m (character chi_m; theta6 mode = m/2)"); ax[0].set_ylabel("|W_m| / (2 sqrt(N/pi))")
ax[0].set_title("Hecke character sums W_m = sum_ideals chi_m(pp) = 2 sum_p cos(m x_p), split primes <= 4e6 (N = %d)" % N); ax[0].legend(fontsize=8, ncol=3); ax[0].set_ylim(0, None)
Kv = np.array(Ks); rp = np.array([r["ratio_iid"] for r in OUT["sector_variance"]]); rl = np.array([r["ratio_lat"] for r in OUT["sector_variance"]]); li = np.array([r["lat_over_iid"] for r in OUT["sector_variance"]])
ax[1].semilogx(Kv, rp, "o-", color="C0", label="primes / iid"); ax[1].semilogx(Kv, rl, "s-", color="C3", label="primes / lattice (Cramer)"); ax[1].semilogx(Kv, li, "^--", color="C1", label="lattice / iid")
ax[1].axhline(1, color="k", lw=0.5); ax[1].set_xlabel("number of sectors K of the half circle (L = N/K angles per sector)"); ax[1].set_ylabel("sector variance ratio")
ax[1].set_title("Rudnick-Waxman sector variance: sub-Poisson at large sectors, Poisson at small ones"); ax[1].legend(fontsize=8); ax[1].grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "hex_prime_waves_amplitudes.png"), dpi=130); plt.close(fig)

with open(os.path.join(HERE, "hex_prime_waves.json"), "w") as f: json.dump(OUT, f, indent=1, default=float)
say("done [%.0f s]; wrote hex_prime_waves.log/.json/.png/_amplitudes.png" % (time.time() - t0))
