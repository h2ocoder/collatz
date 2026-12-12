"""verify_exclusion_zone_ladder.py -- companion to verify_exclusion_zone.py: three nested semi-analytic models of
E[c | norm = p] for a random lattice point, to attribute the running-mean bias of c(theta6) over split primes.

All lattice points lie on lines parallel to the 12 rays.  For the pi-rays (30 deg + 60k) the lines are a + b = +-k
(distance k/2, points spaced sqrt3 along the line, norm 3a^2 - 3ak + k^2); for the unit rays (60k) they are b = +-k
(distance k sqrt3/2, spacing 1, norm a^2 - ak + k^2).  A point on rung k of a ray's ladder at norm p has
phi6 = (6/pi) asin(d_k / sqrt p).  Points per unit norm on one line at distance d: 1/(spacing * 2 sqrt(p - d^2)).
Sieve by 2 and 3 (the Cramer pool S23 of hex_prime_regularity2.py):
   pi-rung k:   norm == k^2 (mod 3)  -> 0 if 3 | k ; parity 3a^2 - 3ak + k^2 == a(1+k) + k (mod 2) -> always odd if k odd,
                half odd if k even.   fraction f_pi(k) = [3 not| k] * (1 if k odd else 1/2)
   unit-rung k: a^2 - ak + k^2 == 0 (mod 3) has exactly one root a per k -> coprime-to-3 fraction 2/3 ;
                parity a(1+k) + k -> f_u(k) = 2/3 * (1 if k odd else 1/2)
   generic lattice point: 1/2.
Models for the expected c at norm p (then averaged over the primes in norm order, as a running mean):
   M0  exclusion-only : uniform angle conditioned on phi6 >= (6/pi) asin(1/(2 sqrt p))
   M1  ladder         : all rungs of both ladders with their geometric weights (no sieve)
   M2  ladder + sieve : rung weights multiplied by f_pi(k), f_u(k)
These are the deterministic means; the CR null of hex_prime_regularity2.py adds Poisson primality noise to M2
(plus q(n) normalisation).  The models are evaluated on a log grid of norms and interpolated.
Also: sd(c) and the standard error of the per-decade mean, to say which disagreements are significant.
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of
from hecke_bias import model_count, R, KAPPA

HERE = os.path.dirname(os.path.abspath(__file__))
P4, T4 = load_angles(4000000); N4 = len(P4)
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real)
C4 = c_of(T4, grid, cg); PHI4 = np.minimum(T4, 1 - T4); SP = np.sqrt(P4.astype(float))

def model_vec(theta, E=3000):
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta); NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * theta; d = 2 * np.sin(math.pi * np.abs(x - np.round(x)) / 6)
        small = d < 1e-12; dd = np.where(small, 1.0, d)
        raw = np.where(small, R * R / (6 * e * e * KAPPA * KAPPA), (1 - np.exp(-R * R * dd * dd / (e * KAPPA * KAPPA))) / (6 * e * dd * dd))
        raw = raw * np.maximum(0.0, 1 - used); used = np.minimum(1.0, used + 6 * e * raw / NWIN); tot += raw
    return tot

# fine table of c on [0, 1/2]: dense near 0 (where the ladder rungs are), the 4096 grid elsewhere
tfine = np.concatenate([np.linspace(0, 0.07, 70001), np.linspace(0.07, 0.5, 20000)[1:]])
cfine = model_vec(tfine)
cum = np.concatenate([[0.0], np.cumsum(0.5 * (cfine[1:] + cfine[:-1]) * np.diff(tfine))])
print("check: 2 * int_0^1/2 c = %.3f vs c0 = %.3f (grid mean)" % (2 * cum[-1], c0))
def cf(th): return np.interp(th, tfine, cfine)

def ladder_mean(p, sieve):
    """E[c] over lattice points at norm ~p: both ladders up to the 15-degree midline (phi6 = 1/2)"""
    sp = math.sqrt(p); smax = math.sin(math.pi / 12) * sp       # max distance d within a ray's 30-degree sector half
    k_pi = np.arange(1, int(2 * smax) + 2); d_pi = k_pi / 2.0; d_pi = d_pi[d_pi <= smax]; k_pi = k_pi[:len(d_pi)]
    k_u = np.arange(1, int(2 * smax / math.sqrt(3)) + 2); d_u = k_u * math.sqrt(3) / 2; d_u = d_u[d_u <= smax]; k_u = k_u[:len(d_u)]
    th_pi = (6 / math.pi) * np.arcsin(d_pi / sp); th_u = (6 / math.pi) * np.arcsin(d_u / sp)
    # points per unit norm: 12 lines per rung (6 rays x 2 sides); the midline d = smax is shared by neighbouring sectors -> fine at this resolution
    w_pi = 12 / (math.sqrt(3) * 2 * np.sqrt(p - d_pi ** 2)); w_u = 12 / (1.0 * 2 * np.sqrt(p - d_u ** 2))
    if sieve:
        w_pi = w_pi * (k_pi % 3 != 0) * np.where(k_pi % 2 == 1, 1.0, 0.5); w_u = w_u * (2 / 3) * np.where(k_u % 2 == 1, 1.0, 0.5)
    W = w_pi.sum() + w_u.sum()
    return float((np.sum(w_pi * cf(th_pi)) + np.sum(w_u * cf(th_u))) / W), float(W)

def excl_mean(p):
    eps = (6 / math.pi) * math.asin(1 / (2 * math.sqrt(p))); I = np.interp(eps, tfine, cum); return (c0 - 2 * I) / (1 - 2 * eps)

pg = np.unique(np.round(np.logspace(math.log10(7), math.log10(4.0e6), 600)).astype(np.int64))
M0 = np.array([excl_mean(p) for p in pg]); M1W = np.array([ladder_mean(p, False) for p in pg]); M2W = np.array([ladder_mean(p, True) for p in pg])
M1, W1 = M1W[:, 0], M1W[:, 1]; M2, W2 = M2W[:, 0], M2W[:, 1]
print("ladder total weight (points per unit norm) at p = 1e4, 1e6: no sieve %.3f, %.3f (expect 2 pi/sqrt3 = %.3f) ; with sieve %.3f, %.3f (expect half = %.3f)" % (
    W1[np.searchsorted(pg, 1e4)], W1[np.searchsorted(pg, 1e6)], 2 * math.pi / math.sqrt(3), W2[np.searchsorted(pg, 1e4)], W2[np.searchsorted(pg, 1e6)], math.pi / math.sqrt(3)))
lp = np.log(P4.astype(float)); lg = np.log(pg.astype(float))
E0 = np.interp(lp, lg, M0); E1 = np.interp(lp, lg, M1); E2 = np.interp(lp, lg, M2)
Ns = np.arange(1, N4 + 1)
run = lambda x: np.cumsum(x) / Ns - c0
rp, r0, r1, r2 = run(C4), run(E0), run(E1), run(E2)
J = json.load(open(os.path.join(HERE, "hex_prime_regularity2.json")))
CRm = {row["N"]: row["CR"] for row in J["E5_running_mean"]}; CRb = {row["N"]: row["CR_band"] for row in J["E5_running_mean"]}
sd_c = float(C4.std())
print("sd(c) over primes <= 4e6: %.1f ; iid standard error of the running mean at N = 59, 1000, 16892, 141448: %s" % (sd_c, ", ".join("%.1f" % (sd_c / math.sqrt(n)) for n in (59, 1000, 16892, 141448))))
print("\nrunning mean of c - c0:   N        x | primes | M0 excl-only | M1 ladder | M2 ladder+sieve | CR null mean [5,95] | (primes - M2)/SE")
for n in (59, 200, 500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448):
    i = n - 1; se = sd_c / math.sqrt(n)
    print("  %7d %9d | %+6.1f |   %+6.1f     |  %+6.1f   |     %+6.1f      | %+6.1f [%+6.1f,%+6.1f] | %+.1f" % (n, P4[i], rp[i], r0[i], r1[i], r2[i], CRm[n], *CRb[n], (rp[i] - r2[i]) / se))
print("\nper decade (disjoint): mean c - c0: primes (SE) | M0 | M1 | M2 | z(primes vs M0) | z(primes vs M2)")
edges = [7, 100, 1000, 10000, 100000, 1000000, 4000001]
for a, b in zip(edges[:-1], edges[1:]):
    s = (P4 >= a) & (P4 < b); n = s.sum(); se = C4[s].std() / math.sqrt(n); m = C4[s].mean() - c0
    print("  [%7d,%7d) %7d : %+7.2f (%5.2f) | %+7.2f | %+7.2f | %+7.2f | %+5.1f | %+5.1f" % (a, b, n, m, se, E0[s].mean() - c0, E1[s].mean() - c0, E2[s].mean() - c0, (m - (E0[s].mean() - c0)) / se, (m - (E2[s].mean() - c0)) / se))
# sanity: M2's prediction for the fraction of primes on rung 1 of each ladder vs the primes (claim's G1 totals: 290 / 343)
print("\nM2 check against the prime counts on the innermost rungs (<= 4e6): predicted = sum over primes of (rung weight / total weight)")
def rung_share(p, which, k):
    sp = math.sqrt(p); smax = math.sin(math.pi / 12) * sp
    _, W = ladder_mean(p, True)
    if which == "pi": d = k / 2; w = 12 / (math.sqrt(3) * 2 * math.sqrt(p - d * d)) * (k % 3 != 0) * (1.0 if k % 2 else 0.5)
    else: d = k * math.sqrt(3) / 2; w = 12 / (2 * math.sqrt(p - d * d)) * (2 / 3) * (1.0 if k % 2 else 0.5)
    return w / W
for which, k, nm in (("pi", 1, "3t^2+3t+1 (pi rung 1)"), ("u", 1, "a^2-a+1 (unit rung 1)"), ("pi", 2, "pi rung 2"), ("u", 2, "unit rung 2")):
    sh = np.interp(lp, lg, np.array([rung_share(p, which, k) for p in pg]))
    D = SP * np.sin(math.pi * PHI4 / 6); dk = (k / 2) if which == "pi" else k * math.sqrt(3) / 2
    print("  %-24s predicted %.0f primes ; observed %d" % (nm, sh.sum(), np.sum(np.abs(D - dk) < 1e-6)))
json.dump(dict(pg=pg.tolist(), M0=M0.tolist(), M1=M1.tolist(), M2=M2.tolist(), c0=c0, sd_c=sd_c), open(os.path.join(HERE, "verify_exclusion_zone_ladder.json"), "w"))
print("\nwrote verify_exclusion_zone_ladder.json")
