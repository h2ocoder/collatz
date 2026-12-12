"""verify_hex_prime_waves.py -- skeptical re-check of the 'angle-staircase' claim (hex_prime_waves.py, 3 Oct 2026).

Claim under test.  For M points phi_j on the circle, N(phi) = #{phi_j <= phi}, D(phi) = N(phi) - (M/2pi) phi:
    D(phi) = c_0 + sum_{m != 0} W_m e^{i m phi} / (2 pi i m),   W_m = sum_j e^{-i m phi_j},   c_0 = M/2 - sum_j phi_j / 2pi,
    real form D = c_0 + sum_{m>=1} |W_m| sin(m phi + arg W_m) / (pi m);  per point the sawtooth (pi - x)/2pi = sum sin(m x)/(pi m).
and the reported numbers (N = 141,448 split primes <= 4e6, symmetric ideal set of 2N angles): coefficient check |diff| <= 6.7e-5
for m = 1..5 on a 2^21 grid, c_0 = 0, exact ||D||_2^2 = 2253.652 (grid 2253.645), rms reconstruction error = Parseval tail.

What the build agent's own check could NOT see: on the symmetric ideal set every W_m is real, so e^{-i m phi_j} and e^{+i m phi_j}
give the same W_m and the quadrature check is blind to the sign convention of the Fourier coefficient.  Here the identity is
tested on ASYMMETRIC sets (the representative-only angles on [pi, 2pi], small random sets) with EXACT (analytic, not grid)
Fourier coefficients of the piecewise-linear D, against both sign conventions.  Also re-derived independently: the exact
||D||_2^2 (full-circle integration and, for the 2000-prime set, the pair-sum formula via B_2), the Parseval tail vs the rms
reconstruction error, the inert / ramified prime-ideal bookkeeping (n_inert, Hecke angles 0 and pi), the Gibbs constant.
Writes verify_hex_prime_waves.log (every number quoted in the verdict comes from this file).
"""
import os, math, time, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(HERE, "verify_hex_prime_waves.log"), "w", encoding="utf-8")
def say(*a):
    s = " ".join(str(v) for v in a); print(s); LOG.write(s + "\n"); LOG.flush()
TWO_PI = 2 * math.pi
rng = np.random.default_rng(12345)
t0 = time.time()
OUT = {}

# ---------------------------------------------------------------- exact tools (independent implementations)
def D_exact(phi, pts):
    pts = np.sort(pts); return np.searchsorted(pts, phi, "right") - (len(pts) / TWO_PI) * phi

def c0_exact(pts):
    return len(pts) / 2 - pts.sum() / TWO_PI

def fourier_exact(pts, ms):
    """EXACT Fourier coefficients (1/2pi) int_0^{2pi} D(phi) e^{-i m phi} dphi of the piecewise-linear D, by analytic
    integration of (j - c phi) e^{-i m phi} over each interval [u_j, v_j] (j = number of points <= phi)."""
    pts = np.sort(pts); M = len(pts); c = M / TWO_PI
    u = np.concatenate([[0.0], pts]); v = np.concatenate([pts, [TWO_PI]]); j = np.arange(0, M + 1)
    out = []
    for m in ms:
        def F(phi):   # antiderivative of (j - c phi) e^{-i m phi}
            e = np.exp(-1j * m * phi)
            return j * e / (-1j * m) - c * (1j * phi * e / m + e / m ** 2)
        out.append((F(v) - F(u)).sum() / TWO_PI)
    return np.array(out)

def l2sq_fullcircle(pts):
    """(1/2pi) int_0^{2pi} D^2, exact, all points on the full circle (no symmetry assumption)."""
    pts = np.sort(pts); M = len(pts); c = M / TWO_PI
    u = np.concatenate([[0.0], pts]); v = np.concatenate([pts, [TWO_PI]]); j = np.arange(0, M + 1)
    return float((((j - c * u) ** 3 - (j - c * v) ** 3) / (3 * c)).sum() / TWO_PI)

def l2sq_pairsum(pts):
    """||D - c_0||^2 = sum_{j,k} K(phi_j - phi_k), K(x) = sum_{m>=1} cos(m x)/(2 pi^2 m^2) = (pi^2/6 - pi x/2 + x^2/4)/(2 pi^2), x in [0, 2pi).
    Independent of any Fourier computation of W_m; O(M^2) so only for small sets."""
    x = (pts[:, None] - pts[None, :]) % TWO_PI
    return float(((math.pi ** 2 / 6 - math.pi * x / 2 + x ** 2 / 4) / (2 * math.pi ** 2)).sum())

def weyl_complex(pts, Mmax):
    m = np.arange(1, Mmax + 1); W = np.zeros(Mmax, dtype=complex); chunk = max(1, 4_000_000 // Mmax)
    for i in range(0, len(pts), chunk):
        W += np.exp(-1j * np.outer(pts[i:i + chunk], m)).sum(axis=0)
    return W

def partial_sum(phi, W, M):
    """c_0-free partial sum sum_{1<=m<=M} 2 Re( W_m e^{i m phi} / (2 pi i m) ) = sum |W_m| sin(m phi + arg W_m)/(pi m)."""
    m = np.arange(1, M + 1); out = np.zeros(len(phi)); chunk = max(1, 4_000_000 // M)
    for i in range(0, len(phi), chunk):
        E = np.exp(1j * np.outer(phi[i:i + chunk], m))
        out[i:i + chunk] = (2 * (E * (W[:M] / (TWO_PI * 1j * m))).real).sum(axis=1)
    return out

# ---------------------------------------------------------------- 0. data, independent angle computation
say("=== 0. data and conventions (independent recomputation) ===")
d = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz")); P, T, A, B = d["P"], d["T"], d["A"], d["B"]; N = len(P)
w = np.exp(2j * math.pi / 3); z = A + B * w
assert np.allclose(np.abs(z) ** 2, P, rtol=0, atol=1e-6 * P), "norm check failed"
argz = np.angle(z)
say("N = %d split primes; |z|^2 == p for all reps: True; arg(rep) in [%.4f, %.4f] deg" % (N, np.degrees(argz.min()), np.degrees(argz.max())))
theta6_mine = (-12.0 * argz / TWO_PI) % 1.0
say("theta6 from the cache vs recomputed {-12 arg(z)/2pi}: max |diff| = %.2e" % np.abs(theta6_mine - T).max())
x = -6.0 * argz                                      # Hecke angle of the conjugate ideal, in (0, pi)
say("x_p = -6 arg(rep) in (0, pi): min %.6f, max %.6f ; equals pi*theta6: max|diff| %.1e" % (x.min(), x.max(), np.abs(x - math.pi * T).max()))
phi_rep = (6.0 * argz) % TWO_PI
say("representative Hecke angle 6 arg(rep) mod 2pi in [%.4f, %.4f] -> all on the half circle [pi, 2pi]: %s" % (phi_rep.min(), phi_rep.max(), bool(phi_rep.min() >= math.pi - 1e-9)))
IDEAL = np.sort(np.concatenate([x, TWO_PI - x]))
OUT["N"] = int(N)

# inert and ramified bookkeeping
def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(X + 1) if s[i]]
pr = primes_upto(2000)
inert = [q for q in pr if q % 3 == 2]; split_rat = [q for q in pr if q % 3 == 1]
say("rational primes q <= 2000 = sqrt(4e6): %d ; inert (q = 2 mod 3, includes q = 2): %d ; split (1 mod 3): %d ; ramified: 1 (q = 3)" % (len(pr), len(inert), len(split_rat)))
say("  inert prime ideal (q) has norm q^2 <= 4e6 iff q <= 2000 -> %d inert ideals ; Hecke angle 6 arg(q) = 0 -> chi_m = 1 for all m" % len(inert))
pi_ram = 1 - w
say("  ramified pi = 1 - w: arg = %.4f deg, norm %.6f ; Hecke angle 6 arg mod 2pi = %.6f (= pi: %s) -> chi_m = (-1)^m" % (
    np.degrees(np.angle(pi_ram)), abs(pi_ram) ** 2, (6 * np.angle(pi_ram)) % TWO_PI, bool(abs((6 * np.angle(pi_ram)) % TWO_PI - math.pi) < 1e-12)))
say("  number of split rational primes <= 4e6 from the cache = %d (cache's own count); the agent's 'full staircase' size 2N + n_inert + 1 = %d" % (N, 2 * N + len(inert) + 1))
OUT["n_inert"] = len(inert)
assert len(inert) == 154

# ---------------------------------------------------------------- 1. the identity, exact, on asymmetric sets (sign convention)
say("\n=== 1. identity with EXACT Fourier coefficients on asymmetric sets: tests the sign of e^{-+ i m phi_j} ===")
ms = np.arange(1, 9)
def test_set(pts, label):
    coef = fourier_exact(pts, ms)
    Wm = np.array([np.exp(-1j * m * pts).sum() for m in ms]); Wp = np.array([np.exp(+1j * m * pts).sum() for m in ms])
    pred_minus = Wm / (TWO_PI * 1j * ms); pred_plus = Wp / (TWO_PI * 1j * ms)
    dm = np.abs(coef - pred_minus).max(); dp = np.abs(coef - pred_plus).max()
    c0 = c0_exact(pts)
    # exact mean of D = (1/2pi) int D, by direct integration of the piecewise-linear D (independent of the c_0 formula)
    pts_s = np.sort(pts); M = len(pts_s); c = M / TWO_PI
    u = np.concatenate([[0.0], pts_s]); v = np.concatenate([pts_s, [TWO_PI]]); j = np.arange(0, M + 1)
    mean_D = float((j * (v - u) - c * (v ** 2 - u ** 2) / 2).sum() / TWO_PI)
    say("  %-38s M=%6d : max|D^_m - W_m^-/(2 pi i m)| = %.1e  (with W_m^+ = sum e^{+i m phi}: %.1e) ; c_0 formula %.6f vs exact mean of D %.6f (diff %.1e)" % (
        label, len(pts), dm, dp, c0, mean_D, abs(c0 - mean_D)))
    return dict(M=int(len(pts)), diff_minus=float(dm), diff_plus=float(dp), c0=float(c0), meanD=float(mean_D))
OUT["sign_tests"] = {}
OUT["sign_tests"]["random_asym_7"] = test_set(np.sort(rng.random(7) * TWO_PI), "7 random angles")
OUT["sign_tests"]["random_asym_500"] = test_set(np.sort(rng.random(500) * TWO_PI), "500 random angles")
OUT["sign_tests"]["rep_only_first_3000"] = test_set(np.sort(phi_rep[:3000]), "rep-only Hecke angles, first 3000 primes")
OUT["sign_tests"]["rep_only_all"] = test_set(np.sort(phi_rep), "rep-only Hecke angles, all N (on [pi,2pi])")
OUT["sign_tests"]["ideal_first_2000"] = test_set(np.sort(np.concatenate([x[:2000], TWO_PI - x[:2000]])), "ideal set, first 2000 primes (symmetric)")
OUT["sign_tests"]["ideal_all"] = test_set(IDEAL, "ideal set, all 2N (symmetric)")
say("  reading: with W_m = sum e^{-i m phi_j} the exact coefficients agree to machine precision on every set; the + convention fails on the")
say("           asymmetric sets and is indistinguishable only on the symmetric ideal set (W_m real there), as expected.")

# pointwise: partial sums vs exact D at random points away from jumps, asymmetric set, large M
say("\n--- pointwise convergence of the real form on an asymmetric set (rep-only, first 3000 primes), M modes, 2000 random test points ---")
pts = np.sort(phi_rep[:3000]); W_c = weyl_complex(pts, 200000); c0 = c0_exact(pts)
test = rng.random(2000) * TWO_PI
gap_to_jump = np.minimum.reduce([np.abs(test[:, None] - pts[None, :]).min(axis=1), np.abs(test[:, None] - pts[None, :] - TWO_PI).min(axis=1), np.abs(test[:, None] - pts[None, :] + TWO_PI).min(axis=1)])
Dex = D_exact(test, pts)
OUT["pointwise_asym"] = []
for M in (100, 1000, 10000, 100000, 200000):
    DM = c0 + partial_sum(test, W_c, M); err = np.abs(DM - Dex)
    far = gap_to_jump > 10 * math.pi / M
    say("  M=%6d : max |D_M - D| over all test points %.3f ; over points farther than 10 pi/M from any jump %.4f (n=%d) ; rms %.4f" % (M, err.max(), err[far].max() if far.any() else float('nan'), far.sum(), math.sqrt(np.mean(err ** 2))))
    OUT["pointwise_asym"].append(dict(M=M, max_err=float(err.max()), max_err_far=float(err[far].max()) if far.any() else None, rms=float(math.sqrt(np.mean(err ** 2)))))
# value at a jump -> midpoint
jm = pts[1500]; DM = c0 + partial_sum(np.array([jm]), W_c, 200000)[0]
left = np.searchsorted(pts, jm, "left") - (len(pts) / TWO_PI) * jm; right = left + 1
say("  at the jump phi_1500: D(phi^-) = %.4f, D(phi^+) = %.4f, Fourier partial sum (M = 2e5) = %.4f, midpoint = %.4f" % (left, right, DM, 0.5 * (left + right)))
# sawtooth identity for one point
xx = np.linspace(0.01, TWO_PI - 0.01, 1001); m = np.arange(1, 200001)
saw = np.array([np.sum(np.sin(m * t) / (math.pi * m)) for t in xx[::50]])
say("  single-point sawtooth: max |sum_{m<=2e5} sin(m x)/(pi m) - (pi - x)/(2 pi)| on x in [0.01, 2pi-0.01] = %.2e" % np.abs(saw - (math.pi - xx[::50]) / TWO_PI).max())

# ---------------------------------------------------------------- 2. reproduce the reported numbers on the symmetric ideal set
say("\n=== 2. reported numbers on the symmetric ideal set (2N = %d) ===" % (2 * N))
c0_ideal = c0_exact(IDEAL); say("c_0 = M/2 - sum phi_j/2pi = %.3e (claim: 0)" % c0_ideal)
W_c = weyl_complex(IDEAL, 2000)
say("max |Im W_m| over m <= 2000 on the ideal set = %.2e (real as claimed) ; W_1..W_6 = %s (agent: [-107.09, -54.86, -52.1, -322.43, -358.4, -189.32])" % (np.abs(W_c.imag).max(), np.round(W_c.real[:6], 2).tolist()))
coef = fourier_exact(IDEAL, np.arange(1, 6)); pred = W_c[:5] / (TWO_PI * 1j * np.arange(1, 6))
say("EXACT coefficients m=1..5 vs W_m/(2 pi i m): max|diff| = %.2e (agent's 2^21-grid quadrature gave 6.7e-5: that was grid error, not a discrepancy)" % np.abs(coef - pred).max())
for mm, cf, pd in zip(range(1, 6), coef, pred): say("   m=%d: exact %+.6f%+.6fi  vs  %+.6f%+.6fi" % (mm, cf.real, cf.imag, pd.real, pd.imag))
G = 1 << 21; phig = TWO_PI * np.arange(G) / G; Dg = D_exact(phig, IDEAL)
quad = np.array([(1 / G) * np.sum(Dg * np.exp(-1j * mm * phig)) for mm in range(1, 6)])
say("2^21-grid quadrature reproduced: max|quad - pred| = %.2e (agent 6.7e-5) ; grid mean of D = %.2e" % (np.abs(quad - pred).max(), Dg.mean()))
L2_full = l2sq_fullcircle(IDEAL); L2_grid = float(np.mean(Dg ** 2))
say("exact ||D||_2^2 by full-circle integration (no symmetry shortcut) = %.3f (agent 2253.652) ; grid %.3f (agent 2253.645)" % (L2_full, L2_grid))
m_all = np.arange(1, 2001); pars = np.cumsum(np.abs(W_c) ** 2 / (2 * math.pi ** 2 * m_all ** 2))
say("Parseval partial sums: M=5 %.3f, 20 %.3f, 100 %.3f, 1000 %.3f, 2000 %.3f (agent 1223.819, 1910.327, 2140.879, 2241.908, 2247.788)" % (pars[4], pars[19], pars[99], pars[999], pars[1999]))
OUT["ideal"] = dict(c0=float(c0_ideal), exact_coef_maxdiff=float(np.abs(coef - pred).max()), grid_coef_maxdiff=float(np.abs(quad - pred).max()), L2sq_exact=L2_full, L2sq_grid=L2_grid,
                    parseval={str(M): float(pars[M - 1]) for M in (5, 20, 100, 1000, 2000)})
say("reconstruction rms on the 2^21 grid vs Parseval tail sqrt(||D||^2 - sum_{m<=M} W_m^2/(2 pi^2 m^2)):")
OUT["recon"] = []
for M in (5, 20, 100, 1000):
    DM = partial_sum(phig, W_c, M) if M <= 100 else None
    if DM is None:  # irfft route (independent of the agent's code but same mathematics), to keep runtime modest
        coefs = np.zeros(G // 2 + 1, dtype=complex); coefs[1:M + 1] = W_c[:M] / (TWO_PI * 1j * m_all[:M]); DM = G * np.fft.irfft(coefs, n=G)
    err = DM - Dg; rms = math.sqrt(np.mean(err ** 2)); tail = math.sqrt(L2_full - pars[M - 1])
    say("  M=%5d : rms %.4f vs Parseval tail %.4f (diff %.1e) ; max |err| %.2f at phi = %.4f" % (M, rms, tail, abs(rms - tail), np.abs(err).max(), phig[np.argmax(np.abs(err))]))
    OUT["recon"].append(dict(M=M, rms=rms, tail=tail, maxerr=float(np.abs(err).max())))

# 2000-prime set: pair-sum formula for ||D||^2 (completely independent of W_m and of the piecewise-cubic integral)
sub = np.sort(np.concatenate([x[:2000], TWO_PI - x[:2000]]))
l2a = l2sq_fullcircle(sub); l2b = l2sq_pairsum(sub); c0s = c0_exact(sub)
say("first-2000-prime ideal set (4000 angles): ||D||^2 piecewise-cubic %.6f ; pair-sum (Bernoulli B_2 kernel) ||D - c_0||^2 = %.6f ; c_0 = %.1e ; agent ||D||_2 = 6.529 -> squared %.3f" % (l2a, l2b, c0s, 6.529 ** 2))
OUT["set2000"] = dict(l2sq_cubic=l2a, l2sq_pairsum=l2b)

# asymmetric rep-only full set: ||D - c0||^2 vs Parseval (checks the identity's L2 content with complex W_m)
pts = np.sort(phi_rep); Wr = weyl_complex(pts, 20000); c0r = c0_exact(pts); l2r = l2sq_fullcircle(pts) - c0r ** 2
parsr = np.cumsum(np.abs(Wr) ** 2 / (2 * math.pi ** 2 * np.arange(1, 20001) ** 2))
say("rep-only set (asymmetric, N = %d on [pi,2pi]): c_0 = %.3f ; ||D - c_0||^2 = %.3f ; Parseval sum to M = 100: %.3f, 1000: %.3f, 20000: %.3f (fraction %.5f)" % (
    N, c0r, l2r, parsr[99], parsr[999], parsr[19999], parsr[19999] / l2r))
OUT["rep_only"] = dict(c0=float(c0r), l2sq_centred=float(l2r), parseval_20000=float(parsr[19999]))

# Gibbs constant
from mpmath import si, pi as mpi
say("\nWilbraham-Gibbs constant Si(pi)/pi - 1/2 = %.6f (agent 0.08949)" % (float(si(mpi) / mpi) - 0.5))

say("\ndone [%.0f s]" % (time.time() - t0))
with open(os.path.join(HERE, "verify_hex_prime_waves.json"), "w") as f: json.dump(OUT, f, indent=1, default=float)
