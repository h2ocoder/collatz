"""Skeptical verification (framing + novelty lens) of the across-family probe's claim

    "Exclusion zone: every split prime obeys |theta6| >= 0.955/sqrt(p) (nearest lattice line parallel to a
     pi-ray is at distance 1/2: the family 3t^2+3t+1), and |theta6| >= 1.654/sqrt(p) for lines parallel to
     unit rays (a^2-a+1).  The tongue-model count at the boundary is c(0.955/sqrt p) = 219, 1658, 3818, 4280,
     4322 at p = 1e3..4e6 (c(0) = 4336), so the largest attainable count grows with the norm and the marginal
     distribution of c over primes is non-stationary."   [claimed: established; cause of the N-dependence]

What is checked here (every number in the report comes from this script):
  A. the lattice geometry itself, from first principles on the lattice (not only on the primes): the exact
     form phi6 = (6/pi) asin(d / sqrt N), the two constants 3/pi and 3 sqrt3/pi, which points attain the
     per-decade minimum (cuban primes 3t^2+3t+1), and how many cuban primes each decade has;
  B. the model numbers c(0), c(0.955/sqrt p);
  C. FRAMING: is the exclusion zone *the cause* of the running-mean bias?  Three deterministic models of the
     running mean of c over the first N split primes are compared with the observed curve:
        GAP   - the claim's literal mechanism: theta6 uniform outside the gap (-eps, eps), eps = 0.955/sqrt p;
        LAT   - deterministic Cramer expectation on the sieved lattice: for prime i, the mean of c over all
                pool points with norm in [p_i - h, p_i + h], h = max(200, 0.05 p_i) -- the expectation of the
                CR null of hex_prime_regularity2.py (smooth q(n) weights), without Monte-Carlo noise;
        LATu  - the same on the unsieved lattice (all non-ray points), to separate geometry from the sieve;
        LATw  - the per-window version (one point per disjoint prime window, weight 1/pool): this is the
                expectation of the probe's S23-type sampler and is shown only to exhibit its artifact
                (near-ray norms have all prime factors split, hence more lattice points per norm, hence
                a smaller 1/pool weight: the sampler under-weights exactly the points where c is large).
     LAT is then decomposed into angular bands measured in units of each prime's own eps:
        [0,eps) = the gap (contributes the *uniform* mass that is missing), [eps,2eps), [2eps,4eps),
        [4eps,8eps), [8eps,1/2]; a positive band contribution means the lattice puts more mass than uniform
        where c is large (the over-dense innermost lines).
  D. the magnitude of the "non-stationarity": per-prime expected bias vs norm, and the fraction of primes
     per decade that can reach c > 1000 under uniform vs lattice vs observed.
  E. the cuban / unit-line primes among the 59 primes of resonance3.jsonl: observed class counts.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_exclusion_zone_framing.py
Output: verify_exclusion_zone_framing.{log,json,png} in scripts/bounce/.
"""
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from hecke_bias import model_count

HERE = "C:/repos/collatz/scripts/bounce"
t0 = time.time()
OUT = {}
LOG = []
def say(s=""):
    print(s); LOG.append(s)

EXC_PI = 3 / math.pi                 # 0.95493 : lines parallel to a pi-ray, spacing 1/2
EXC_U = 3 * math.sqrt(3) / math.pi   # 1.65399 : lines parallel to a unit ray, spacing sqrt3/2
say("constants: 3/pi = %.5f ; 3 sqrt3/pi = %.5f ; lattice covolume sqrt3/2 = %.5f ; |pi| = sqrt3 ; line spacings 1/2 and sqrt3/2" % (EXC_PI, EXC_U, math.sqrt(3) / 2))

d = np.load(os.path.join(HERE, "hex_prime_angles_4000000.npz")); P, T, PA, PB = d["P"], d["T"], d["A"], d["B"]; N4 = len(P)
g = np.load(os.path.join(HERE, "hex_model_grid.npz")); grid, cg, chat = g["grid"], g["cg"], g["chat"]; c0 = float(chat[0].real)
def c_of(t): return np.interp(t, grid, cg, period=1.0)
def fold(t): return np.minimum(t, 1 - t)
PHI = fold(T); C = c_of(T)
say("split primes <= 4e6: %d ; c0 (uniform mean of the model) = %.3f ; observed mean c = %.3f" % (N4, c0, C.mean()))

def to_z(a, b): return (a - b / 2) + 1j * (b * math.sqrt(3) / 2)
def theta6(a, b):
    z = to_z(a, b); return (6 * np.angle(np.conj(z) / z) / (2 * math.pi)) % 1.0

# ------------------------------------------------------------------ A. geometry on the lattice itself
say("\n=== A. exclusion zone from first principles on the lattice (sector 0 <= arg < 60 deg) ===")
XL = 4_100_000
def lattice_sector(X):
    amax = math.isqrt(4 * X // 3) + 2; As = []; Bs = []
    for a in range(1, amax + 1):
        b = np.arange(0, a, dtype=np.int64); n = a * a - a * b + b * b; ok = n <= X
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A - A * B + B * B
    o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]
LA, LB, LN = lattice_sector(XL)
LT = theta6(LA, LB); LPHI = fold(LT)
Z = to_z(LA, LB)
# perpendicular distances to the three rays bounding/bisecting the sector: unit rays at 0 and 60 deg, pi-ray at 30 deg
d_u0 = np.abs(Z.imag)
d_u60 = np.abs((Z * np.exp(-1j * math.pi / 3)).imag)
d_pi = np.abs((Z * np.exp(-1j * math.pi / 6)).imag)
d_unit = np.minimum(d_u0, d_u60)
on_ray = (LB == 0) | (LA == 2 * LB)          # unit ray (b = 0) and pi-ray (a = 2b); b = a is excluded by construction
say("  lattice points: %d ; on rays: %d" % (len(LN), on_ray.sum()))
# exact identity: phi6 = (6/pi) asin(d_min / sqrt N) with d_min = min(d_unit, d_pi)
dmin = np.minimum(d_unit, d_pi); sel = ~on_ray
pred = (6 / math.pi) * np.arcsin(np.clip(dmin[sel] / np.sqrt(LN[sel]), 0, 1))
say("  identity phi6 = (6/pi)*asin(d_min/sqrt N): max abs error over %d non-ray points = %.2e" % (sel.sum(), np.max(np.abs(pred - LPHI[sel]))))
# smallest perpendicular distances realised: should be 1/2 (pi family) and sqrt3/2 (unit family)
dp_sorted = np.unique(np.round(d_pi[sel], 9))[:4]; du_sorted = np.unique(np.round(d_unit[sel], 9))[:4]
say("  distinct perpendicular distances to the pi-ray (non-ray points), smallest four: %s  (spacing 1/2)" % np.array2string(dp_sorted, precision=4))
say("  distinct perpendicular distances to the unit rays, smallest four: %s  (spacing sqrt3/2 = %.4f)" % (np.array2string(du_sorted, precision=4), math.sqrt(3) / 2))
# per-decade minimum of phi6*sqrt(N) over ALL non-ray lattice points, and over primes
decades = [(7, 100), (100, 1000), (1000, 10000), (10000, 100000), (100000, 1000000), (1000000, 4000001)]
def is_cuban(p):  # p = 3t^2+3t+1  <=>  4p - 1 = 3 m^2 (m odd)
    m2 = (4 * p - 1) // 3; m = math.isqrt(m2); return (4 * p - 1) % 3 == 0 and m * m == m2
def is_unitline(p):  # p = a^2 - a + 1  <=>  4p - 3 = m^2
    m = math.isqrt(4 * p - 3); return m * m == 4 * p - 3
A_rows = []
say("  decade          | lattice: min phi6*sqrtN  at (a,b), N, d_pi | primes: n   min phi6*sqrt p  at p   cuban?  (6/pi)asin(1/(2 sqrt p))  #cuban  #unit-line  min over primes off both lines")
for lo, hi in decades:
    m = sel & (LN >= lo) & (LN < hi); v = LPHI[m] * np.sqrt(LN[m]); i = np.argmin(v); idx = np.flatnonzero(m)[i]
    mp = (P >= lo) & (P < hi); vp = PHI[mp] * np.sqrt(P[mp]); j = np.argmin(vp); pj = int(P[mp][j])
    cub = np.array([is_cuban(int(p)) for p in P[mp]]); unl = np.array([is_unitline(int(p)) for p in P[mp]])
    off = ~cub & ~unl; vmin_off = float(np.min(vp[off])) if off.any() else float("nan")
    row = dict(lo=lo, hi=hi, lattice_min=float(v[i]), lattice_argmin=[int(LA[idx]), int(LB[idx]), int(LN[idx])], lattice_dpi=float(d_pi[idx]),
               n_primes=int(mp.sum()), prime_min=float(vp[j]), prime_argmin=pj, argmin_is_cuban=bool(is_cuban(pj)), asin_bound=(6 / math.pi) * math.asin(1 / (2 * math.sqrt(pj))) * math.sqrt(pj),
               n_cuban=int(cub.sum()), n_unitline=int(unl.sum()), prime_min_off_lines=vmin_off)
    A_rows.append(row)
    say("  [%7d,%7d) |  %.4f  at (%d,%d) N=%d d_pi=%.2f | %6d   %.4f  at %7d  %5s   %.4f   %3d   %3d   %.3f" % (lo, hi, row["lattice_min"], *row["lattice_argmin"], row["lattice_dpi"], row["n_primes"], row["prime_min"], pj, row["argmin_is_cuban"], row["asin_bound"], row["n_cuban"], row["n_unitline"], vmin_off))
OUT["A_geometry"] = dict(rows=A_rows, exc_pi=EXC_PI, exc_unit=EXC_U)
# exact lower bound check over all primes
viol = np.sum(PHI < (6 / math.pi) * np.arcsin(1 / (2 * np.sqrt(P))) - 1e-12)
say("  primes violating phi6 >= (6/pi) asin(1/(2 sqrt p)): %d of %d ; violating phi6 >= 3/(pi sqrt p): %d" % (viol, N4, np.sum(PHI * np.sqrt(P) < EXC_PI - 1e-12)))
# how far below the data does the bound sit: fraction of primes with phi6 < k*eps
eps_p = EXC_PI / np.sqrt(P)
say("  fraction of primes with phi6 < k*eps(p): " + ", ".join("k=%g: %.4f" % (k, np.mean(PHI < k * eps_p)) for k in (1, 1.5, 1.74, 2, 3, 4, 8)) + "   (uniform would give 2*k*mean(eps) = %s)" % ", ".join("%.4f" % (2 * k * eps_p.mean()) for k in (1, 1.5, 1.74, 2, 3, 4, 8)))

# ------------------------------------------------------------------ B. model numbers
say("\n=== B. tongue-model numbers (hecke_bias.model_count, R = 60, kappa = 0.372, with exclusion) ===")
cm0 = model_count(1e-6)
bnd = {int(x): float(model_count(EXC_PI / math.sqrt(x))) for x in (1e3, 1e4, 1e5, 1e6, 4e6)}
say("  c(0) = %.1f ; c at the pi-boundary 0.955/sqrt p: %s" % (cm0, ", ".join("p=%g: %.0f" % kv for kv in bnd.items())))
bndu = {int(x): float(model_count(EXC_U / math.sqrt(x))) for x in (1e3, 1e4, 1e5, 1e6, 4e6)}
say("  c at the unit-boundary 1.654/sqrt p: %s" % ", ".join("p=%g: %.0f" % kv for kv in bndu.items()))
say("  uniform-mean c0 = %.2f ; saturation value pi^2 R^2/(36 kappa^2) without the exclusion cap = %.0f (the cap is why c(0) = %.0f)" % (c0, math.pi ** 2 * 3600 / (36 * 0.372 ** 2), cm0))
# fine table of c near 0 and the integral G(eps) = int_0^eps (c - c0)
th = np.concatenate([[0.0], np.logspace(-6, math.log10(0.5), 2400)])
cth = np.array([model_count(t) if t > 0 else cm0 for t in th])
gth = cth - c0
G = np.concatenate([[0.0], np.cumsum(0.5 * (gth[1:] + gth[:-1]) * np.diff(th))])     # int_0^th (c - c0)
def Gint(e): return np.interp(e, th, G)
half = th[np.argmax(cth < cm0 / 2)]; cross = th[np.argmax(cth < c0)]
say("  half-maximum of c at theta6 = %.4f ; c falls to c0 at theta6 = %.4f ; int_0^0.5 (c - c0) = %.3f (should be ~0: %.3f)" % (half, cross, G[-1], G[-1]))
OUT["B_model"] = dict(c0=c0, c_at_zero=cm0, c_boundary_pi=bnd, c_boundary_unit=bndu, half_max_theta=float(half), c_equals_c0_theta=float(cross))

# ------------------------------------------------------------------ C. running-mean bias: observed vs GAP vs LAT vs LATu
say("\n=== C. running mean of c over the first N split primes: observed vs three deterministic models ===")
Ns = np.arange(1, N4 + 1)
run_obs = np.cumsum(C) / Ns - c0
# GAP (the claim's literal mechanism): per prime, theta6 uniform on [0,1) minus (-eps, eps)
eps = EXC_PI / np.sqrt(P)
b_gap = -2 * Gint(eps) / (1 - 2 * eps)
run_gap = np.cumsum(b_gap) / Ns
# GAPu: same with the wider unit gap 1.654/sqrt p (an upper envelope of 'gap-only' mechanisms)
epsu = EXC_U / np.sqrt(P); b_gapu = -2 * Gint(epsu) / (1 - 2 * epsu); run_gapu = np.cumsum(b_gapu) / Ns
# LAT / LATu: deterministic Cramer expectation with smooth weights (mean over pool points with norm in [p-h, p+h])
cop6 = (LN % 2 == 1) & (LN % 3 != 0)
valid = LN > 3.5
masks = {"LAT (sieved: coprime to 6, off rays)": valid & cop6 & ~on_ray, "LATu (unsieved, off rays)": valid & ~on_ray}
CL = c_of(LT)
band_edges = np.array([0, 1, 2, 4, 8, np.inf])           # in units of eps(N(z)) = 0.955/sqrt(N(z))
band_names = ["[0,eps) gap", "[eps,2eps)", "[2eps,4eps)", "[4eps,8eps)", "[8eps,1/2]"]
h_lo = np.maximum(200.0, 0.05 * P); lo_n = P - h_lo; hi_n = P + h_lo
runs, decomp = {}, {}
def window_mean(vals, mask):
    """for each prime: sum of vals over pool points (mask) with norm in [p-h, p+h], via cumulative sums over the norm-sorted pool"""
    n_ = LN[mask]; cs = np.concatenate([[0.0], np.cumsum(vals)])
    a_ = np.searchsorted(n_, lo_n, "left"); b_ = np.searchsorted(n_, hi_n, "right"); return cs[b_] - cs[a_]
for lab, mk in masks.items():
    cnt = window_mean(np.ones(mk.sum()), mk); assert cnt.min() >= 1
    b_lat = window_mean(CL[mk] - c0, mk) / cnt
    runs[lab] = np.cumsum(b_lat) / Ns
    kz = LPHI[mk] / (EXC_PI / np.sqrt(LN[mk])); bidx = np.clip(np.searchsorted(band_edges, kz, side="right") - 1, 0, len(band_names) - 1)
    lat_part = np.zeros((len(band_names), N4)); uni_part = np.zeros((len(band_names), N4))
    for bi in range(len(band_names)):
        lat_part[bi] = window_mean(np.where(bidx == bi, CL[mk] - c0, 0.0), mk) / cnt
        a_, b_ = band_edges[bi] * eps, np.minimum(band_edges[bi + 1] * eps, 0.5)
        uni_part[bi] = 2 * (Gint(b_) - Gint(a_))           # uniform (folded density 2) expectation of (c - c0) from that band
    contrib = lat_part - uni_part
    decomp[lab] = dict(lat=lat_part, uni=uni_part, contrib=contrib, b_lat=b_lat, cnt=cnt)
    say("  %s: pool points %d ; points per smoothing window median %d min %d ; band bookkeeping check max|sum - b_lat| = %.2e" % (lab, mk.sum(), np.median(cnt), cnt.min(), np.max(np.abs(contrib.sum(axis=0) - b_lat - 2 * Gint(0.5 * np.ones(N4))))))
# LATw: the per-window sampler expectation (artifact exhibit)
mid = 0.5 * (P[1:] + P[:-1]); mkw = masks["LAT (sieved: coprime to 6, off rays)"] & (LN < P[-1] + 10.0)
win = np.searchsorted(mid, LN[mkw], side="left"); cntw = np.bincount(win, minlength=N4).astype(float)
b_latw = np.bincount(win, weights=CL[mkw] - c0, minlength=N4) / cntw; run_latw = np.cumsum(b_latw) / Ns
# CR-null means from the probe's own log (hex_prime_regularity2.log, E5') for cross-check
CR_log = {59: -77.7, 200: -71.9, 500: -56.4, 1000: -42.5, 2000: -29.3, 4000: -19.4, 8000: -13.3, 16892: -8.6, 32000: -5.8, 64000: -4.1, 141448: -2.7}
checkpoints = [59, 200, 500, 1000, 2000, 4000, 8000, 16892, 32000, 64000, 141448]
labs = list(masks.keys())
say("\n  running-mean bias (mean c - c0) at N:")
say("  %7s %8s | %8s | %8s %8s | %8s %8s %8s | %8s | ratio GAP/LAT  GAP/obs" % ("N", "x", "observed", "GAP", "GAPunit", "LAT", "LATu", "LATw", "CR(log)"))
C_rows = []
for n in checkpoints:
    i = n - 1
    r = dict(N=n, x=int(P[i]), observed=float(run_obs[i]), GAP=float(run_gap[i]), GAPunit=float(run_gapu[i]), LAT=float(runs[labs[0]][i]), LATu=float(runs[labs[1]][i]), LATw=float(run_latw[i]), CR_log=CR_log[n])
    r["ratio_GAP_LAT"] = r["GAP"] / r["LAT"]; r["ratio_GAP_obs"] = r["GAP"] / r["observed"]
    C_rows.append(r)
    say("  %7d %8d | %+8.1f | %+8.1f %+8.1f | %+8.1f %+8.1f %+8.1f | %+8.1f | %6.2f  %6.2f" % (n, r["x"], r["observed"], r["GAP"], r["GAPunit"], r["LAT"], r["LATu"], r["LATw"], r["CR_log"], r["ratio_GAP_LAT"], r["ratio_GAP_obs"]))
OUT["C_running_mean"] = C_rows
say("\n  band decomposition of LAT (sieved) running-mean bias: contribution of each band = lattice mass - uniform mass, weighted by (c - c0)")
say("  %7s | " % "N" + " | ".join("%12s" % b for b in band_names) + " |    total")
D_rows = []
for n in checkpoints:
    i = n - 1; cb = decomp[labs[0]]["contrib"][:, :n].sum(axis=1) / n
    D_rows.append(dict(N=n, bands=[float(v) for v in cb], total=float(cb.sum())))
    say("  %7d | " % n + " | ".join("%+12.1f" % v for v in cb) + " | %+8.1f" % cb.sum())
OUT["C_band_decomposition_sieved"] = dict(band_names=band_names, rows=D_rows)
say("  same for LATu (unsieved):")
D_rows_u = []
for n in checkpoints:
    i = n - 1; cb = decomp[labs[1]]["contrib"][:, :n].sum(axis=1) / n
    D_rows_u.append(dict(N=n, bands=[float(v) for v in cb], total=float(cb.sum())))
    say("  %7d | " % n + " | ".join("%+12.1f" % v for v in cb) + " | %+8.1f" % cb.sum())
OUT["C_band_decomposition_unsieved"] = dict(band_names=band_names, rows=D_rows_u)
# how much of the lattice mass of band [eps,2eps) sits exactly on the two innermost lines?
mk = masks[labs[0]]; phi = LPHI[mk]; k = phi / (EXC_PI / np.sqrt(LN[mk]))
dpi_m, du_m = d_pi[mk], d_unit[mk]
on_pi1 = np.isclose(dpi_m, 0.5); on_u1 = np.isclose(du_m, math.sqrt(3) / 2)
say("  sieved pool points with phi6 in [eps, 2eps): %d ; of these on the pi-line d=1/2 (3t^2+3t+1): %d ; on the unit-line d=sqrt3/2 (a^2-a+1): %d ; the rest: %d" % (np.sum((k >= 1) & (k < 2)), np.sum((k >= 1) & (k < 2) & on_pi1), np.sum((k >= 1) & (k < 2) & on_u1), np.sum((k >= 1) & (k < 2) & ~on_pi1 & ~on_u1)))
# large-p asymptotics: per-prime expected bias from LAT vs GAP in norm decades
say("\n  per-prime expected bias (c - c0) by norm decade: mean over primes in the decade")
say("  %-20s | %9s %7s %9s %9s %9s %9s | %12s | %s" % ("decade", "observed", "(s.e.)", "GAP", "LAT", "LATu", "LATw", "EM leading", "LAT/GAP"))
say("  EM leading = -(eps_pi + eps_u)/2 * (c(0) - c0): the right-endpoint Riemann-sum (Euler-Maclaurin) value of the unsieved thin-shell lattice expectation")
E_rows = []
for lo, hi in decades:
    mp = (P >= lo) & (P < hi)
    r = dict(lo=lo, hi=hi, observed=float((C[mp] - c0).mean()), se=float(C[mp].std() / math.sqrt(mp.sum())), GAP=float(b_gap[mp].mean()), LAT=float(decomp[labs[0]]["b_lat"][mp].mean()), LATu=float(decomp[labs[1]]["b_lat"][mp].mean()), LATw=float(b_latw[mp].mean()), em_leading=float(-((eps[mp] + epsu[mp]) / 2 * (cm0 - c0)).mean()))
    E_rows.append(r)
    say("  [%7d,%7d)   | %+9.2f %7.2f %+9.2f %+9.2f %+9.2f %+9.2f | %+12.2f | %.2f" % (lo, hi, r["observed"], r["se"], r["GAP"], r["LAT"], r["LATu"], r["LATw"], r["em_leading"], r["LAT"] / r["GAP"]))
OUT["C_per_decade_bias"] = E_rows

# ------------------------------------------------------------------ D. magnitude of the non-stationarity
say("\n=== D. what 'non-stationary' amounts to: tail mass of c per decade ===")
say("  %-20s | P(c > 1000): observed   LAT   uniform | P(c > 3000): observed   LAT   uniform | max observed c   max possible c(eps)")
D2 = []
thr_u1000 = 2 * th[np.argmax(cth < 1000)]; thr_u3000 = 2 * th[np.argmax(cth < 3000)]   # uniform tail mass = 2 * theta where c crosses
for lo, hi in decades:
    mp = (P >= lo) & (P < hi); mk = masks[labs[0]] & (LN >= lo) & (LN < hi)
    r = dict(lo=lo, hi=hi, obs_1000=float(np.mean(C[mp] > 1000)), lat_1000=float(np.mean(CL[mk] > 1000)), uni_1000=float(thr_u1000),
             obs_3000=float(np.mean(C[mp] > 3000)), lat_3000=float(np.mean(CL[mk] > 3000)), uni_3000=float(thr_u3000), max_obs=float(C[mp].max()), c_eps_hi=float(np.interp(EXC_PI / math.sqrt(hi), th, cth)))
    D2.append(r)
    say("  [%7d,%7d)   | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f | %8.0f  %8.0f" % (lo, hi, r["obs_1000"], r["lat_1000"], r["uni_1000"], r["obs_3000"], r["lat_3000"], r["uni_3000"], r["max_obs"], r["c_eps_hi"]))
OUT["D_tail_mass"] = D2

# ------------------------------------------------------------------ E. cuban and unit-line primes in resonance3.jsonl
say("\n=== E. the 59 resonance primes on the two innermost lines (observed cycle-class counts) ===")
rows = [json.loads(l) for l in open("C:/repos/collatz/scripts/eisenstein_rules/resonance3.jsonl")]
rows.sort(key=lambda r: r["q"])
E5 = []
ncls_all = np.array([r["ncls"] for r in rows]); med = float(np.median(ncls_all))
say("  median ncls over 59 primes: %.0f ; c0 (model mean) = %.0f" % (med, c0))
say("  %5s %7s %8s  %8s  %6s  %8s  %s" % ("p", "theta6", "phi6*sqp", "line", "ncls", "model c", "rank by ncls (1 = largest)"))
order = {r["q"]: i + 1 for i, r in enumerate(sorted(rows, key=lambda r: -r["ncls"]))}
for r in rows:
    p = r["q"]; line = "cuban" if is_cuban(p) else ("unit" if is_unitline(p) else "")
    if line:
        ph = min(r["theta6"], 1 - r["theta6"])
        E5.append(dict(p=p, theta6=r["theta6"], phi6_sqrt_p=ph * math.sqrt(p), line=line, ncls=r["ncls"], model=float(c_of(np.array([r["theta6"]]))[0]), rank=order[p]))
        say("  %5d %7.4f %8.3f  %8s  %6d  %8.0f  %d" % (p, r["theta6"], ph * math.sqrt(p), line, r["ncls"], E5[-1]["model"], order[p]))
OUT["E_resonance_lines"] = E5

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
a = ax[0]; s = slice(29, N4)
a.plot(Ns[s], run_obs[s], "k-", lw=1.2, label="split primes (observed)")
a.plot(Ns[s], run_gap[s], "C3--", lw=1.2, label="GAP: uniform outside (−ε, ε), ε = 0.955/√p")
a.plot(Ns[s], run_gapu[s], "C3:", lw=1.0, label="GAP with the unit gap 1.654/√p")
a.plot(Ns[s], runs[labs[0]][s], "C1-", lw=1.2, label="LAT: sieved-lattice Cramér expectation")
a.plot(Ns[s], runs[labs[1]][s], "C2-", lw=1.0, label="LATu: unsieved lattice")
a.plot(Ns[s], run_latw[s], "C7-.", lw=0.9, label="LATw: one-point-per-window sampler (artifact)")
a.plot(list(CR_log.keys()), list(CR_log.values()), "C1o", ms=4, label="CR null mean (probe's log)")
a.axhline(0, color="gray", lw=0.6); a.set_xscale("log"); a.set_xlabel("N (split primes in norm order)"); a.set_ylabel("running mean of c  −  c₀"); a.set_ylim(-160, 20)
a.legend(fontsize=7.5); a.set_title("Is the exclusion zone the cause? GAP vs lattice")
a = ax[1]
cb = np.array([r["bands"] for r in D_rows]); x = np.arange(len(checkpoints)); bottom_p = np.zeros(len(x)); bottom_n = np.zeros(len(x))
cols = ["C3", "C1", "C0", "C2", "C7"]
for bi, nm in enumerate(band_names):
    v = cb[:, bi]; pos = np.where(v > 0, v, 0); neg = np.where(v < 0, v, 0)
    a.bar(x, pos, bottom=bottom_p, color=cols[bi], label=nm); a.bar(x, neg, bottom=bottom_n, color=cols[bi]); bottom_p += pos; bottom_n += neg
a.plot(x, cb.sum(axis=1), "k_", ms=14, mew=2, label="net (LAT)")
a.set_xticks(x); a.set_xticklabels([str(n) for n in checkpoints], rotation=60, fontsize=8); a.axhline(0, color="gray", lw=0.6)
a.set_ylabel("contribution to (mean c − c₀)"); a.set_title("LAT bias by angular band (units of each prime's ε)"); a.legend(fontsize=7.5)
a = ax[2]
# cumulative folded-angle mass near 0 in units of each point's own eps(N) = 0.955/sqrt N, norms 1e6-4e6:
# uniform is the straight line 2*k*mean(eps); the lattice is a staircase (atoms at k = 1, 1.73, 2, 3, 3.46, ...) that starts at k = 1
kk = np.linspace(0, 8, 801)
def cum_mass(kvals, weights_eps):  # fraction of points with phi6 < k*eps, and the uniform expectation 2*k*mean(eps)
    ks = np.sort(kvals); return np.searchsorted(ks, kk, "left") / len(ks), 2 * kk * np.mean(weights_eps)
mk = masks[labs[0]] & (LN >= 1e6) & (LN <= 4e6); k1 = LPHI[mk] / (EXC_PI / np.sqrt(LN[mk])); cs1, u1 = cum_mass(k1, EXC_PI / np.sqrt(LN[mk]))
mk2 = masks[labs[1]] & (LN >= 1e6) & (LN <= 4e6); k2 = LPHI[mk2] / (EXC_PI / np.sqrt(LN[mk2])); cs2, u2 = cum_mass(k2, EXC_PI / np.sqrt(LN[mk2]))
mp = (P >= 1e6) & (P <= 4e6); kp = PHI[mp] / eps[mp]; csp, up = cum_mass(kp, eps[mp])
a.plot(kk, u1 / u1[-1], color="gray", lw=1.0, ls="--", label="uniform angles")
a.plot(kk, cs2 / u2[-1], color="C2", lw=1.2, label="unsieved lattice, norms 1e6–4e6")
a.plot(kk, cs1 / u1[-1], color="C1", lw=1.4, label="sieved lattice (coprime to 6, off rays)")
a.plot(kk, csp / up[-1], color="k", lw=1.2, label="split primes 1e6–4e6 (n = %d)" % mp.sum())
for kv, lab in ((1, "π-line 1: 3t²+3t+1"), (EXC_U / EXC_PI, "unit-line 1: a²−a+1"), (2, "π-line 2"), (3, "π-line 3 (3 | N)")):
    a.axvline(kv, color="gray", lw=0.5, ls=":"); a.text(kv + 0.05, 0.02, lab, rotation=90, fontsize=7, color="gray", va="bottom")
a.set_xlabel("folded θ₆ in units of ε(N) = 0.955/√N"); a.set_ylabel("cumulative mass, normalised to uniform at k = 8"); a.set_xlim(0, 8); a.set_ylim(0, 1.25)
a2 = a.twinx(); a2.plot(kk[1:], np.interp(kk[1:] * EXC_PI / math.sqrt(2e6), th, cth), "C0-", lw=1, alpha=.7, label="model c(θ₆) at p = 2e6"); a2.set_ylabel("model count c (p = 2e6)", color="C0"); a2.set_ylim(0, 4600)
a.legend(fontsize=7.5, loc="upper left"); a.set_title("angles near the rays: empty gap, then over-dense first lines")
plt.tight_layout(); plt.savefig(os.path.join(HERE, "verify_exclusion_zone_framing.png"), dpi=130)
say("\nwrote verify_exclusion_zone_framing.png / .json / .log  (%.0f s)" % (time.time() - t0))
json.dump(OUT, open(os.path.join(HERE, "verify_exclusion_zone_framing.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "verify_exclusion_zone_framing.log"), "w", encoding="utf-8").write("\n".join(LOG) + "\n")
