"""verify_exclusion_zone.py -- correctness check of the 'exclusion zone' finding of hex_prime_regularity2.py (G1).

CLAIM under test: every split prime obeys |theta6| >= 0.955/sqrt(p) (nearest lattice line parallel to a pi-ray is at
distance 1/2: the family 3t^2+3t+1) and |theta6| >= 1.654/sqrt(p) for lines parallel to unit rays (a^2-a+1); the
tongue-model count at the boundary c(0.955/sqrt p) = 219, 1658, 3818, 4280, 4322 at p = 1e3..4e6 (c(0) = 4336); the
largest attainable count grows with the norm; the marginal distribution of c over primes is non-stationary; this
(not GRH-scale effects) is the cause of the N-dependence of the running mean of c.

Checks (all numbers printed):
  V1  exact bound.  For a lattice point z of norm p at angular offset alpha from the nearest ray (multiple of 30 deg),
      phi6 = (6/pi) alpha and the perpendicular distance to the ray is d = sqrt(p) sin(alpha).  Lattice lines
      parallel to pi (norm 3) are spaced (sqrt3/2)/sqrt3 = 1/2; parallel to 1 they are spaced sqrt3/2.  Hence
      phi6 >= (6/pi) arcsin(1/(2 sqrt p)) > 3/(pi sqrt p) = 0.954930/sqrt p.  Verify the exact inequality on all
      141448 split primes <= 4e6; count literal violations of the claim's rounded constant 0.955; find the per-decade
      argmin and test whether it is a cuban prime (12p - 3 a perfect square  <=>  p = 3t^2+3t+1).
  V2  the ladder.  d is quantised: d in (1/2)Z (pi-lines) or (sqrt3/2)Z (unit lines).  Tabulate the distinct values of
      phi6*sqrt(p)/(arcsin correction) over primes with phi6*sqrt(p) < 6 and match them to k/2 and k sqrt3/2.
  V3  model count at the boundary: direct model_count vs the claim's numbers; interpolation error of c_of (4096 grid)
      for primes with small phi6; max attainable count in the principal tongue vs the cap of the 1/2 tongue
      (c(1/2) = 1129, reachable within ~1.65/p since no lattice line lies on a 15 deg ray); crossing norm p*.
      Observed counts (resonance3.jsonl) at the boundary primes vs model.
  V4  non-stationarity: per-decade mean, median, 99th percentile and max of c over primes.
  V5  attribution of the running-mean bias.  (a) decomposition of mean_N c - c0 into the part from phi6 < delta
      (delta = 0.03 and 0.06) and the rest; (b) 'exclusion-only' model: E_i = E[c(U) | |U| >= eps_i mod 1], U uniform,
      eps_i = (6/pi) arcsin(1/(2 sqrt p_i)); running mean of E_i vs the primes and vs the CR null means stored in
      hex_prime_regularity2.json.
Output: verify_exclusion_zone.png (this directory).
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hex_prime_angles import load_angles, load_model_grid, c_of
from hecke_bias import model_count, R, KAPPA
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
P4, T4 = load_angles(4000000); N4 = len(P4)
d4 = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz")); A4, B4 = d4["A"], d4["B"]
grid, cg, chat = load_model_grid(); c0 = float(chat[0].real)
C4 = c_of(T4, grid, cg); PHI4 = np.minimum(T4, 1 - T4); SP = np.sqrt(P4.astype(float))
K_PI, K_U = 3 / math.pi, 3 * math.sqrt(3) / math.pi
print("N4 = %d split primes <= 4e6 ; c0 = %.3f ; mean c = %.3f ; 3/pi = %.6f ; 3 sqrt3/pi = %.6f" % (N4, c0, C4.mean(), K_PI, K_U))

# ---------------------------------------------------------------- V1 exact bound
print("\n=== V1: exact bound phi6 >= (6/pi) arcsin(1/(2 sqrt p)) ===")
eps_exact = (6 / math.pi) * np.arcsin(1 / (2 * SP))
viol_exact = np.sum(PHI4 < eps_exact - 1e-12)
viol_0955 = PHI4 * SP < 0.955
viol_kpi = PHI4 * SP < K_PI - 1e-9
print("  primes violating the exact bound: %d ; violating the literal '0.955/sqrt p': %d (smallest p %s, largest %s) ; violating 3/(pi sqrt p): %d" % (
    viol_exact, viol_0955.sum(), P4[viol_0955][:1], P4[viol_0955][-1:], viol_kpi.sum()))
print("  global min phi6*sqrt(p) = %.7f at p = %d ; global min of phi6/eps_exact = %.9f" % ((PHI4 * SP).min(), P4[np.argmin(PHI4 * SP)], (PHI4 / eps_exact).min()))
cuban = np.array([math.isqrt(int(12 * p - 3)) ** 2 == 12 * p - 3 for p in P4])
print("  cuban primes (3t^2+3t+1) <= 4e6: %d ; of these on the exact boundary (phi6/eps_exact < 1 + 1e-9): %d" % (cuban.sum(), np.sum(cuban & (PHI4 / eps_exact < 1 + 1e-9))))
edges = [7, 100, 1000, 10000, 100000, 1000000, 4000001]
print("  decade              n   min phi6*sqrt(p)   argmin p   cuban?  phi6*sqrt(p)/K_PI   exact-bound ratio")
for a, b in zip(edges[:-1], edges[1:]):
    s = np.nonzero((P4 >= a) & (P4 < b))[0]; v = PHI4[s] * SP[s]; i = s[np.argmin(v)]
    print("  [%7d,%7d) %7d   %.7f        %8d   %s   %.7f           %.9f" % (a, b, len(s), v.min(), P4[i], cuban[i], v.min() / K_PI, PHI4[i] / eps_exact[i]))
# unit-ray family: primes with b = +-1 in the representative (row at distance sqrt3/2)
unit_line = (np.abs(B4) == 1) | (np.abs(A4 - B4) == 1) | (np.abs(A4) == 1)
eps_u = (6 / math.pi) * np.arcsin(math.sqrt(3) / (2 * SP))
print("  primes on the unit-line family a^2-a+1 (|b| = 1 in the rep): %d ; min phi6*sqrt(p) among them: %.6f (K_U = %.6f) ; all primes NOT on the pi-ladder (d not in Z/2) obey phi6 >= eps_u: %s" % (
    unit_line.sum(), (PHI4 * SP)[unit_line].min(), K_U, "n/a (see V2)"))

# ---------------------------------------------------------------- V2 ladder
print("\n=== V2: quantisation of the distance d = sqrt(p) sin(pi phi6 / 6) to the nearest ray ===")
D = SP * np.sin(math.pi * PHI4 / 6)
near = D < 3.5
vals, counts = np.unique(np.round(D[near], 6), return_counts=True)
print("  distinct d values (rounded 1e-6) among %d primes with d < 3.5: %d" % (near.sum(), len(vals)))
for v, c in zip(vals, counts):
    k2 = v * 2; ks = v * 2 / math.sqrt(3)
    tag = ("%d/2" % round(k2)) if abs(k2 - round(k2)) < 1e-4 else (("%d*sqrt3/2" % round(ks)) if abs(ks - round(ks)) < 1e-4 else "??")
    print("    d = %.6f  (%s)  n = %d  -> phi6*sqrt(p) -> %.4f asymptotically" % (v, tag, c, (6 / math.pi) * v))
offgrid = np.sum(~((np.abs(D * 2 - np.round(D * 2)) < 1e-6) | (np.abs(D * 2 / math.sqrt(3) - np.round(D * 2 / math.sqrt(3))) < 1e-6)))
print("  primes (all %d) whose d is NOT in (1/2)Z or (sqrt3/2)Z: %d" % (N4, offgrid))

# ---------------------------------------------------------------- V3 model count at the boundary
print("\n=== V3: model count at the boundary ===")
def model_vec(theta, E=3000):
    """vectorised hecke_bias.model_count (same arithmetic)"""
    theta = np.asarray(theta, float); tot = np.zeros_like(theta); used = np.zeros_like(theta); NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * theta; d = 2 * np.sin(math.pi * np.abs(x - np.round(x)) / 6)
        small = d < 1e-12; dd = np.where(small, 1.0, d)
        raw = np.where(small, R * R / (6 * e * e * KAPPA * KAPPA), (1 - np.exp(-R * R * dd * dd / (e * KAPPA * KAPPA))) / (6 * e * dd * dd))
        raw = raw * np.maximum(0.0, 1 - used); used = np.minimum(1.0, used + 6 * e * raw / NWIN); tot += raw
    return tot
chk = np.array([0.3, 0.0302, 0.00955, 0.4974, 1e-6])
assert np.allclose(model_vec(chk), [model_count(t) for t in chk], rtol=1e-10), "vectorised model differs"
for x in (1e3, 1e4, 1e5, 1e6, 4e6):
    th = K_PI / math.sqrt(x); the = (6 / math.pi) * math.asin(1 / (2 * math.sqrt(x)))
    print("  p = %-8g c(3/(pi sqrt p)) = %.1f ; c(exact bound) = %.1f ; interpolated c_of = %.1f" % (x, model_count(th), model_count(the), c_of(np.array([th]), grid, cg)[0]))
print("  c(0) = %.1f = R^2/(6 kappa^2) = %.1f ; c(1/2) = %.1f ; c(1/3) = %.1f ; c(1/4) = %.1f" % (model_count(1e-9), R * R / (6 * KAPPA ** 2), model_count(0.5), model_count(1 / 3), model_count(0.25)))
# interpolation error for primes with small phi6
sm = np.nonzero(PHI4 < 0.01)[0]
cd = model_vec(T4[sm]); ci = C4[sm]
print("  primes with phi6 < 0.01: %d ; c_of vs direct: max |rel err| %.4f, mean signed (c_of - direct) %.2f ; contribution of the error to mean c over N4: %+.3f" % (
    len(sm), np.max(np.abs(ci / cd - 1)), np.mean(ci - cd), np.sum(ci - cd) / N4))
# principal tongue max vs 1/2 tongue
th_fine = np.linspace(1e-5, 0.06, 6000); c_fine = model_vec(th_fine)
c_half = model_count(0.5); i_cross = np.argmin(np.abs(c_fine - c_half)); th_cross = th_fine[i_cross]
print("  principal-tongue boundary count c(3/(pi sqrt p)) exceeds the 1/2-tongue cap c(1/2) = %.1f only for p > p* = %.0f (theta* = %.5f)" % (c_half, (K_PI / th_cross) ** 2, th_cross))
# how close can a prime get to 1/2 ?  (no lattice line on a 15-degree ray; Dirichlet gives offsets ~ 1/p)
off_half = np.abs(T4 - 0.5)
for a, b in zip(edges[:-1], edges[1:]):
    s = (P4 >= a) & (P4 < b)
    print("    decade [%7d,%7d): min |theta6 - 1/2| = %.2e  (x p = %.2f) ; min phi6 = %.2e (x sqrt p = %.3f) ; max c = %.0f at p = %d (theta6 = %.5f)" % (
        a, b, off_half[s].min(), (off_half[s] * P4[s]).min(), PHI4[s].min(), (PHI4[s] * SP[s]).min(), C4[s].max(), P4[s][np.argmax(C4[s])], T4[s][np.argmax(C4[s])]))
# observed counts at the boundary (resonance3.jsonl)
rows = [json.loads(l) for l in open("C:/repos/collatz/scripts/eisenstein_rules/resonance3.jsonl")]
print("  resonance3.jsonl (59 primes with computed cycle-class counts): boundary (cuban) primes vs model, and the overall max")
for r in sorted(rows, key=lambda r: r["q"]):
    q = r["q"]
    if math.isqrt(12 * q - 3) ** 2 == 12 * q - 3:
        print("    p = %4d cuban  theta6 = %.4f  observed ncls = %4d  model c = %6.1f  ratio %.2f" % (q, r["theta6"], r["ncls"], model_count(r["theta6"]), r["ncls"] / model_count(r["theta6"])))
mx = max(rows, key=lambda r: r["ncls"])
print("    max observed: p = %d theta6 = %.4f ncls = %d model %.1f  (|theta6 - 1/2| = %.4f)" % (mx["q"], mx["theta6"], mx["ncls"], model_count(mx["theta6"]), abs(mx["theta6"] - 0.5)))

# ---------------------------------------------------------------- V4 non-stationarity
print("\n=== V4: marginal distribution of c by norm decade (primes) ===")
print("  decade              n    mean c   median    q99      max   frac c>1000   frac phi6<0.01")
for a, b in zip(edges[:-1], edges[1:]):
    s = (P4 >= a) & (P4 < b); c = C4[s]
    print("  [%7d,%7d) %7d   %7.2f  %7.2f  %7.0f  %7.0f   %.4f        %.4f" % (a, b, s.sum(), c.mean(), np.median(c), np.percentile(c, 99), c.max(), np.mean(c > 1000), np.mean(PHI4[s] < 0.01)))
print("  uniform expectation: mean %.2f ; P(c > 1000) = %.4f ; P(phi6 < 0.01) = %.4f" % (c0, np.mean(cg > 1000), 0.02))

# ---------------------------------------------------------------- V5 attribution of the running-mean bias
print("\n=== V5: where does mean_N c - c0 come from? ===")
Ns = np.arange(1, N4 + 1); run_p = np.cumsum(C4) / Ns - c0
checkpoints = [59, 200, 500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448]
# (a) decomposition by angular region
G = len(grid)
def region_mean(delta):  # 2 * int_0^delta c dt via the fine vectorised model (exact), not the 4096 grid
    tt = np.linspace(0, delta, 4001)[1:]; return 2 * np.trapezoid(model_vec(tt), tt) + 0.0
print("  (a) decomposition: mean_N c - c0 = [near-0 part: mean of c*1(phi6<delta) - 2 int_0^delta c] + [rest]")
for delta in (0.03, 0.06):
    unif_near = region_mean(delta); nearmask = PHI4 < delta
    run_near = np.cumsum(C4 * nearmask) / Ns - unif_near
    print("    delta = %.2f : uniform mass of the near-0 region in c0: %.1f of %.1f" % (delta, unif_near, c0))
    print("      N      primes   near-0 part   rest")
    for n in checkpoints:
        print("    %7d  %+7.1f    %+7.1f    %+7.1f" % (n, run_p[n - 1], run_near[n - 1], run_p[n - 1] - run_near[n - 1]))
# (b) exclusion-only model
tt = np.concatenate([np.linspace(0, 0.07, 70001), np.linspace(0.07, 0.5, 20000)[1:]]); cc = model_vec(tt); cum = np.concatenate([[0.0], np.cumsum(0.5 * (cc[1:] + cc[:-1]) * np.diff(tt))])  # table to 1/2: eps > 0.07 for p < 47
def excl_mean(eps):
    """E[c(U) | U not in (-eps, eps) mod 1], U uniform on [0,1): (c0 - 2 int_0^eps c) / (1 - 2 eps)"""
    I = np.interp(eps, tt, cum); return (c0 - 2 * I) / (1 - 2 * eps)
E_excl = excl_mean(eps_exact); run_excl = np.cumsum(E_excl) / Ns - c0
# also: exclusion at the unit-ray scale only (eps_u), as a sensitivity check, and 'exclusion + ladder up to d = 1' is left to the CR null
E_excl_u = excl_mean(eps_u); run_excl_u = np.cumsum(E_excl_u) / Ns - c0
J = json.load(open(os.path.join(HERE, "hex_prime_regularity2.json")))
CRm = {row["N"]: row["CR"] for row in J["E5_running_mean"]}; CRb = {row["N"]: row["CR_band"] for row in J["E5_running_mean"]}
print("  (b) running mean - c0: primes | exclusion-only model (eps = (6/pi) asin(1/(2 sqrt p))) | same with eps_u (sqrt3/2) | CR null mean [5,95] from hex_prime_regularity2.json")
print("      N         x | primes | excl(1/2) | excl(sqrt3/2) | CR mean [5,95]      | primes/excl")
for n in checkpoints:
    print("    %7d %9d | %+6.1f |  %+6.1f   |   %+6.1f      | %+6.1f [%+6.1f,%+6.1f] | %.2f" % (
        n, P4[n - 1], run_p[n - 1], run_excl[n - 1], run_excl_u[n - 1], CRm[n], *CRb[n], run_p[n - 1] / run_excl[n - 1]))
# per-decade (disjoint, not running) comparison: mean c of primes vs exclusion-only expectation
print("  (c) per decade (disjoint): mean c - c0: primes | exclusion-only | share of the prime deficit explained by exclusion alone")
for a, b in zip(edges[:-1], edges[1:]):
    s = (P4 >= a) & (P4 < b)
    print("    [%7d,%7d) %7d : %+7.2f | %+7.2f | %.2f" % (a, b, s.sum(), C4[s].mean() - c0, E_excl[s].mean() - c0, (C4[s].mean() - c0) / (E_excl[s].mean() - c0)))

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
for a_ in ax: a_.grid(True, color="#e6e6e6", lw=0.6); a_.set_axisbelow(True)
a_ = ax[0]; s = PHI4 * SP < 8
a_.scatter(P4[s], (PHI4 * SP)[s], s=1.5, c="#2a78d6", alpha=.35, lw=0)
for k in range(1, 9): a_.axhline(k * K_PI, color="#eb6834", lw=.6, ls=":")
for k in range(1, 5): a_.axhline(k * K_U, color="#1baf7a", lw=.6, ls="--")
a_.set_xscale("log"); a_.set_xlabel("norm p"); a_.set_ylabel("φ₆·√p"); a_.set_ylim(0, 8)
a_.set_title("V1/V2: φ₆√p is a ladder of lattice lines\n(dotted k·3/π, π-lines; dashed k·3√3/π, unit lines)", fontsize=10)
a_ = ax[1]; sel = Ns >= 30
a_.plot(Ns[sel], run_p[sel], "k-", lw=1.1, label="split primes")
a_.plot(Ns[sel], run_excl[sel], color="#eb6834", lw=1.3, label="exclusion-only model (uniform outside |θ₆| < ε_p)")
a_.plot(list(CRm), [CRm[n] for n in CRm], "o", color="#2a78d6", ms=4, label="CR lattice null mean (hex_prime_regularity2)")
a_.axhline(0, color="gray", lw=.8, ls=":"); a_.set_xscale("log"); a_.set_ylim(-120, 40); a_.set_xlabel("N"); a_.set_ylabel("running mean of c − c₀"); a_.legend(fontsize=8, loc="lower right")
a_.set_title("V5: how much of the bias is the exclusion zone alone?", fontsize=10)
a_ = ax[2]
a_.semilogy(th_fine, c_fine, color="#2a78d6", lw=1.3, label="tongue model c(θ₆)")
a_.axhline(c_half, color="#eb6834", lw=1, ls="--", label="c(1/2) = %.0f (reachable within ~1.65/p)" % c_half)
for x_, lab in ((1e3, "10³"), (1e4, "10⁴"), (1e5, "10⁵"), (1e6, "10⁶")):
    a_.axvline(K_PI / math.sqrt(x_), color="gray", lw=.7, ls=":"); a_.text(K_PI / math.sqrt(x_), 60, "p=%s" % lab, rotation=90, fontsize=7, color="gray", ha="right")
a_.set_xlabel("θ₆"); a_.set_ylabel("c"); a_.set_xlim(0, 0.06); a_.legend(fontsize=8)
a_.set_title("V3: principal-tongue boundary vs the 1/2-tongue cap (p* ≈ %.0f)" % (K_PI / th_cross) ** 2, fontsize=10)
plt.tight_layout(); fig.savefig(os.path.join(HERE, "verify_exclusion_zone.png"), dpi=120)
print("\nwrote verify_exclusion_zone.png")
