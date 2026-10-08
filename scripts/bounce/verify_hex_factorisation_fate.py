"""verify_hex_factorisation_fate.py -- skeptical re-check of the "within-rule" claim of hex_factorisation_fate.py /
hex_factorisation_fate_followup.py (part A):

    CLAIM: within Family A (pi | z -> z/pi, else z -> 2z + u, z = u mod 3), factorisation variables (isprime, omega,
    Omega, 3-free Omega, largest-prime-factor share, local prime excess) add nothing to T = steps to the 18-cycle beyond
    poly3(log N) + z mod 27 + v_pi: joint R^2 gain 3.4e-5 (perm 95% 7.5e-5, p 0.46), every partial |r| <= 0.007 with
    CI half-width 0.007 (80,600 symmetry classes, R = 400).

What is checked here (all numbers printed, saved to verify_hex_factorisation_fate.json):

 1. Replication of the headline partial correlations and the joint Freedman-Lane gain at R = 400 from a fresh sweep
    (the probe's own code is imported for the sweep, the sieve, the table and the statistics).
 2. Finer controls on the full window: the probe's poly3(log N) is replaced by 40 quantile norm-bin indicators, and
    1-degree bins of the folded angle plus 10 bins of the perpendicular distance to the 12-ray star are added (all as
    FWL columns next to the z mod 27 x v_pi group dummies).  The two borderline partials of the probe (lpf +0.007,
    Omega3 -0.006, |z| ~ 2) are re-estimated under these controls; the v_2 placebo alongside.
 3. Spatial autocorrelation on the lattice of the T residual (after poly3 + mod27 x v_pi), of lc_excess and of isprime
    at lattice lags N(delta) = 1 .. 144, and the Bartlett inflation factor  sum_delta rho_T(delta) rho_x(delta)  that
    the variance of a correlation between two autocorrelated fields carries.  This decides whether the probe's iid
    bootstrap CI (half-width 1.96/sqrt n) is valid for lc_excess (it is valid for white covariates such as isprime).
 4. Grid-shuffle spatial null for the lc_excess partial: prime labels are permuted among points coprime to 6 within
    strata (fine norm bin x class mod 2 x class mod 3) on the padded grid, so the shuffled field has the same density
    profile, the same 2- and pi-sieve structure and -- because neighbourhoods overlap -- the same smoothness as the real
    one; lc, lc_excess and the partial correlation are recomputed per shuffle.  Full window R = 400 (100 shuffles) under
    the probe's controls and under the fine controls of item 2.
 5. The inner disc N <= 16875 (the subset where the probe's followup found partial r(lc_excess) = -0.105, z = -7.6, but
    did not resolve it): the same observed statistic and grid-shuffle null (300 shuffles) at R = 150, for THREE
    independent convergent Family-A rules sharing the one prime field:
        A1  mu = 2,      rho = 1        (the claim's rule; universal 18-cycle)
        A2  mu = 2 - w,  rho = -w^2     (N(mu) = 7; same 18-cycle)
        A13 mu = 4 + w,  rho = w^2      (N(mu) = 13; several cycles; T = steps to any cycle)
    Associate rules give the same T and conjugate rules give T o conj, so these three are the independent choices
    among the fully convergent multipliers; unit-only symmetry classes are used for all three (A2/A13 do not commute
    with conjugation).  Also the T-residual lattice autocorrelation per rule.
Run time ~ 6-8 minutes.
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, mul, norm, UNITS, pi_divides, div_pi, to_complex
from modulus_scan import conj
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import valuation, two_divides, div2, lc_excess_of, shift_sum, NEIGH6

OUT = os.path.dirname(os.path.abspath(__file__))
SEED = 7
RES = {}
def log(*a): print(*a, flush=True)

NAMES = ["isprime", "omega", "omega3", "Omega", "Omega3", "Omega_odd3", "lpf", "lc_excess", "v2_placebo"]

# ------------------------------------------------------------------------------------------------------------------
def grid_geometry(R):
    A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
    Nz = (A * A - A * Bv + Bv * Bv).astype(float); valid = Nz > 0
    lN = np.log(np.where(valid, Nz, 1.0))
    ang = np.degrees(np.arctan2(Bv * math.sqrt(3) / 2, A - Bv / 2)) % 360
    return A, Bv, Nz, valid, lN, ang

def v3_of(N):
    """3-adic valuation of an integer array (= v_pi of z since N(pi) = 3 and pi is the only prime over 3)."""
    N = np.asarray(N).astype(np.int64).copy(); v = np.zeros(N.shape, int); m = (N > 0) & (N % 3 == 0)
    while m.any():
        v[m] += 1; N[m] //= 3; m = (N > 0) & (N % 3 == 0)
    return v

def fold_angle(ang, with_conj):
    """folded angle in degrees within the fundamental domain: [0, 30) for the dihedral group (units + conjugation),
    [0, 60) for the units alone."""
    th = ang % 60.0
    return np.minimum(th, 60.0 - th) if with_conj else th

def d_ray_of(Nz, ang):
    th = ang % 30.0; th = np.minimum(th, 30.0 - th)
    return np.sqrt(Nz) * np.sin(np.radians(th))

def fwl_project(y, Xc, g):
    """residual of y after group dummies g and continuous columns Xc (FWL)."""
    return H.fwl_resid(y, Xc, g)

def resid_X(F, Xc, g):
    n = F.shape[0]; Fd = H.group_demean(F, g); Xd = np.column_stack([np.ones(n), H.group_demean(Xc, g)])
    return Fd - Xd @ np.linalg.lstsq(Xd, Fd, rcond=None)[0]

def partials(y, Xc, g, F, names, B=400, seed=SEED, nperm=200):
    n = len(y); r1 = fwl_project(y, Xc, g); F1 = resid_X(F, Xc, g)
    out = {}
    for j, nm in enumerate(names):
        r = H.corr(r1, F1[:, j]); ci = H.boot_ci(lambda idx, j=j: H.corr(r1[idx], F1[idx, j]), n, B=B, seed=seed + j)
        out[nm] = dict(r=r, ci=ci, z=r * math.sqrt(n))
    rr = H.ols_resid(r1, F1); sst = float((y - y.mean()) @ (y - y.mean())); gain = (r1 @ r1 - rr @ rr) / sst
    rng = np.random.default_rng(seed); null = []
    for _ in range(nperm):
        rp = H.ols_resid(r1, F1[rng.permutation(n)]); null.append((r1 @ r1 - rp @ rp) / sst)
    null = np.array(null)
    out["_joint"] = dict(gain=float(gain), perm95=float(np.percentile(null, 95)), perm_p=float((null >= gain).mean()), k=int(F.shape[1]), n=int(n))
    return out, r1, F1

def indicators(lab):
    lab = H.relabel(lab); K = lab.max() + 1
    M = np.zeros((len(lab), K)); M[np.arange(len(lab)), lab] = 1
    return M[:, 1:]                                       # drop one column (intercept is in the projection)

def lattice_autocorr(field_grid, valid, maxN=144):
    """shell-averaged lattice autocorrelation of a grid field (NaN outside valid) at offsets with 0 < N(delta) <= maxN."""
    n = field_grid.shape[0]; f = np.where(valid, field_grid, 0.0); fm = f[valid].mean(); f = np.where(valid, f - fm, 0.0)
    var = (f[valid] ** 2).mean()
    rmax = int(math.sqrt(4 * maxN / 3)) + 1
    shells = {}
    for x in range(-rmax, rmax + 1):
        for y in range(-rmax, rmax + 1):
            m = x * x - x * y + y * y
            if m == 0 or m > maxN: continue
            # overlap of the grid with itself shifted by (x, y)
            a0, a1 = max(0, x), min(n, n + x); b0, b1 = max(0, y), min(n, n + y)
            A1 = f[a0:a1, b0:b1]; A2 = f[a0 - x:a1 - x, b0 - y:b1 - y]
            V1 = valid[a0:a1, b0:b1]; V2 = valid[a0 - x:a1 - x, b0 - y:b1 - y]; ok = V1 & V2
            c = float((A1[ok] * A2[ok]).mean() / var)
            shells.setdefault(m, []).append(c)
    return {m: (float(np.mean(v)), len(v)) for m, v in sorted(shells.items())}

def bartlett_factor(acf_a, acf_b):
    """sum over lattice offsets (incl. 0) of rho_a(delta) rho_b(delta) -- variance inflation of corr(a, b) relative to iid."""
    s = 1.0
    for m, (ra, mult) in acf_a.items():
        rb = acf_b.get(m, (0.0, mult))[0]; s += mult * ra * rb
    return s

# ------------------------------------------------------------------------------------------------------------------
def sweep_rule(mu, rho, R):
    """T = landing time (steps to the first cycle point) under the Family-A rule; divergent points get T = nan."""
    step = make_rule(mu, rho)
    fate, land, cycles = H.sweep_fate(step, R, cap=10 ** 15, maxlen=20000)
    return step, fate, land, cycles

def build_rows(R, ar, g, S, land, fate, with_conj):
    rows_d, lc = H.build_table(R, ar, g, S, with_conj=with_conj)
    rows = []
    for r in rows_d.values():
        z = r["z"]
        if fate[z] == -1: continue
        a, b = r["zr"]
        r["T"] = land[z]; r["c27"] = (a % 27) * 27 + b % 27
        r["vpi"] = valuation(z, pi_divides, div_pi); r["v2"] = valuation(z, two_divides, div2)
        r["Omega3"] = r["Omega"] - r["vpi"]; r["omega3"] = r["omega"] - (1 if r["vpi"] > 0 else 0); r["Omega_odd3"] = r["Omega3"] - r["v2"]
        c = to_complex(z); r["ang"] = math.degrees(math.atan2(c.imag, c.real)) % 360
        rows.append(r)
    return rows, lc

def shuffle_strata(R, pad, g, S, per_bin):
    """strata on the padded grid for the grid shuffle: fine norm bin x (a, b) mod 2 x (a, b) mod 3, over points coprime to 6."""
    n = 2 * S + 1
    A, Bv = np.meshgrid(np.arange(-S, S + 1), np.arange(-S, S + 1), indexing="ij")
    Nz = (A * A - A * Bv + Bv * Bv).astype(float); valid = Nz > 0; lN = np.log(np.where(valid, Nz, 1.0))
    cop6 = valid & ((A + Bv) % 3 != 0) & ~((A % 2 == 0) & (Bv % 2 == 0))
    nbins = max(10, int(valid.sum() // per_bin))
    nb = np.zeros((n, n), int); nb[valid] = H.norm_bins(lN[valid], nbins)
    cls = ((A % 2) * 2 + Bv % 2) * 9 + (A % 3) * 3 + Bv % 3
    strata = H.relabel((nb * 36 + cls)[cop6])
    pool = np.where(cop6.ravel())[0]
    return pool, strata, nbins

def perm_within_fast(labels, strata, rng):
    """labels permuted independently within each stratum (vectorised: O(n log n))."""
    canon = np.argsort(strata, kind="stable")
    order = np.argsort(strata + rng.random(len(strata)), kind="stable")      # same blocks, random order inside each block
    out = np.empty_like(labels); out[canon] = labels[order]
    return out

def lc_from_padded(P, S, R):
    """local count over NEIGH6 for the window |a|,|b| <= R from a padded (2S+1)^2 label grid."""
    n = 2 * R + 1; out = np.zeros((n, n))
    for (x, y) in NEIGH6: out += P[S - R + x: S + R + 1 + x, S - R + y: S + R + 1 + y]
    return out

# ------------------------------------------------------------------------------------------------------------------
def analyse_window(tag, R, mu, rho, with_conj, subset_N=None, nshuf=100, B=400, fine=True, seed=SEED):
    t0 = time.time()
    step, fate, land, cycles = sweep_rule(mu, rho, R)
    pad = 13; maxN = 3 * (R + pad) ** 2 + 10
    ar = H.EisArith(maxN); g, S = H.prime_grid(R, pad, ar)
    rows, lc_grid = build_rows(R, ar, g, S, land, fate, with_conj)
    ndiv = sum(1 for z, f in fate.items() if f == -1)
    if subset_N is not None: rows = [r for r in rows if r["N"] <= subset_N]
    n = len(rows); y = H.cols(rows, "T"); Nz = H.cols(rows, "N"); logN = np.log(Nz); X0 = H.poly3(logN)
    c27 = H.relabel(H.cols(rows, "c27", int)); vpi = H.cols(rows, "vpi", int); gl = H.relabel(c27 * 16 + np.minimum(vpi, 15))
    lc = H.cols(rows, "lc"); lce = lc_excess_of(lc, logN)
    F = np.column_stack([H.cols(rows, k) for k in ["isprime", "omega", "omega3", "Omega", "Omega3", "Omega_odd3", "lpf"]] + [lce, H.cols(rows, "v2")])
    out = dict(rule="mu=%s rho=%s" % (mu, rho), R=R, with_conj=with_conj, subset_N=subset_N, n_classes=int(n), n_cycles=len(cycles),
               divergent_points=int(ndiv), T_max=int(y.max()), ci_halfwidth_iid=1.96 / math.sqrt(n))
    log("\n=== %s: %s, R=%d, %s, %d classes%s, %d cycles, %d divergent points, T max %d  (sweep %.0fs) ==="
        % (tag, out["rule"], R, "dihedral classes" if with_conj else "unit classes", n, "" if subset_N is None else " with N <= %d" % subset_N, len(cycles), ndiv, y.max(), time.time() - t0))
    # (1) probe's controls
    pc, r1, F1 = partials(y, X0, gl, F, NAMES, B=B, seed=seed)
    out["probe_controls"] = pc
    log("  probe controls poly3(logN) + mod27 x v_pi: joint gain %.3e perm95 %.3e p %.2f" % (pc["_joint"]["gain"], pc["_joint"]["perm95"], pc["_joint"]["perm_p"]))
    for nm in NAMES: log("     %-11s r=%+.4f CI [%+.4f, %+.4f] z=%+.2f" % (nm, pc[nm]["r"], *pc[nm]["ci"], pc[nm]["z"]))
    # (2) fine controls: 40 norm-bin indicators + 1-degree folded-angle indicators + 10 d_ray-bin indicators
    ang = H.cols(rows, "ang"); phi = fold_angle(ang, with_conj); dr = d_ray_of(Nz, ang)
    nbI = indicators(H.norm_bins(logN, 40)); angI = indicators(np.minimum((phi // 1.0).astype(int), (29 if with_conj else 59)))
    dre = [0, 0.5, 1.5, 2.5, 3.5, 4.5, 6.5, 8.5, 12.5, 20.5, 1e9]; drI = indicators(np.clip(np.searchsorted(dre, dr, side="right") - 1, 0, 9))
    Xf = np.column_stack([X0, nbI, angI, drI])
    if fine:
        pcf, r1f, F1f = partials(y, Xf, gl, F, NAMES, B=B, seed=seed + 100)
        out["fine_controls"] = pcf; out["fine_controls"]["_n_columns"] = int(Xf.shape[1])
        log("  fine controls (+40 norm bins, 1-deg angle bins, 10 d_ray bins; %d columns): joint gain %.3e perm95 %.3e p %.2f" % (Xf.shape[1], pcf["_joint"]["gain"], pcf["_joint"]["perm95"], pcf["_joint"]["perm_p"]))
        for nm in NAMES: log("     %-11s r=%+.4f CI [%+.4f, %+.4f] z=%+.2f" % (nm, pcf[nm]["r"], *pcf[nm]["ci"], pcf[nm]["z"]))
    else:
        r1f = fwl_project(y, Xf, gl)
    # (3) lattice autocorrelation of the T residual, lc_excess and isprime on the full grid
    n_ = 2 * R + 1
    A, Bv, Ng, vg, lNg, angg = grid_geometry(R)
    Tg = np.full((n_, n_), np.nan)
    for (a, b), t in land.items():
        if abs(a) <= R and abs(b) <= R and fate[(a, b)] != -1: Tg[a + R, b + R] = t
    okg = vg & ~np.isnan(Tg)
    if subset_N is not None: okg &= Ng <= subset_N
    c27g = ((A % 27) * 27 + Bv % 27); vpig = v3_of(np.where(vg, Ng, 1)); glg = H.relabel((c27g * 16 + np.minimum(vpig, 15))[okg])
    rT = np.full((n_, n_), np.nan); rT[okg] = fwl_project(Tg[okg], H.poly3(lNg[okg]), glg)
    lcg = lc_grid.astype(float); lceg = np.full((n_, n_), np.nan); lceg[okg] = lc_excess_of(lcg[okg], lNg[okg])
    ipg = np.full((n_, n_), np.nan); ipg[okg] = g[S - R: S + R + 1, S - R: S + R + 1][okg]
    acT = lattice_autocorr(rT, okg); acL = lattice_autocorr(lceg, okg); acP = lattice_autocorr(ipg, okg)
    bf_L = bartlett_factor(acT, acL); bf_P = bartlett_factor(acT, acP)
    out["autocorr"] = dict(T_resid={str(m): v[0] for m, v in acT.items()}, lc_excess={str(m): v[0] for m, v in acL.items()}, isprime={str(m): v[0] for m, v in acP.items()},
                           bartlett_factor_T_lc=bf_L, bartlett_factor_T_isprime=bf_P,
                           ci_halfwidth_lc_corrected=1.96 * math.sqrt(bf_L / n), ci_halfwidth_isprime_corrected=1.96 * math.sqrt(max(bf_P, 0) / n))
    log("  lattice autocorrelation (shell means):  N(delta):   " + " ".join("%6d" % m for m in list(acT)[:10]))
    log("     T residual (poly3 + mod27 x v_pi):               " + " ".join("%+6.3f" % acT[m][0] for m in list(acT)[:10]))
    log("     lc_excess:                                      " + " ".join("%+6.3f" % acL[m][0] for m in list(acL)[:10]))
    log("     isprime:                                        " + " ".join("%+6.3f" % acP[m][0] for m in list(acP)[:10]))
    log("     Bartlett inflation sum rho_T rho_x: lc_excess %.1f -> CI half-width %.4f (iid %.4f); isprime %.2f -> %.4f" % (bf_L, out["autocorr"]["ci_halfwidth_lc_corrected"], 1.96 / math.sqrt(n), bf_P, out["autocorr"]["ci_halfwidth_isprime_corrected"]))
    # (4) grid-shuffle null for the lc_excess partial (probe controls and fine controls)
    pool, strata, nbins = shuffle_strata(R, pad, g, S, per_bin=2000 if R >= 300 else 1000)
    labels0 = g.ravel()[pool].astype(float)
    za = np.array([r["z"][0] for r in rows]) + R; zb = np.array([r["z"][1] for r in rows]) + R
    def partial_lc(lc_vec, r1_, Xc):
        x1 = resid_X(lc_excess_of(lc_vec, logN)[:, None], Xc, gl)[:, 0]
        return H.corr(r1_, x1)
    def partial_x(x_vec, r1_, Xc):
        return H.corr(r1_, resid_X(np.asarray(x_vec, float)[:, None], Xc, gl)[:, 0])
    isp_obs = H.cols(rows, "isprime")
    # norm-range split of the lc_excess partial (probe controls), with the same shuffle null
    rng_lo = [(0, 2000), (2000, 8000), (8000, 16875), (16875, 60000), (60000, 10 ** 9)]
    rsel = [(lo, hi, np.where((Nz >= lo) & (Nz < hi))[0]) for lo, hi in rng_lo]; rsel = [t for t in rsel if len(t[2]) >= 300]
    def partial_lc_ranges(lc_vec):
        x1 = resid_X(lc_excess_of(lc_vec, logN)[:, None], X0, gl)[:, 0]
        return [H.corr(r1[idx], x1[idx]) for _, _, idx in rsel]
    obs_probe = partial_lc(lc, r1, X0); obs_fine = partial_lc(lc, r1f, Xf); obs_isp = partial_x(isp_obs, r1, X0); obs_rng = partial_lc_ranges(lc)
    rng = np.random.default_rng(seed + 11); nulls = []; nulls_rng = []
    t1 = time.time()
    for k in range(nshuf):
        P = g.astype(float).copy().ravel(); P[pool] = perm_within_fast(labels0, strata, rng); P = P.reshape(g.shape)
        lcs = lc_from_padded(P, S, R)[za, zb]
        nulls.append((partial_lc(lcs, r1, X0), partial_lc(lcs, r1f, Xf), partial_x(P[za + (S - R), zb + (S - R)], r1, X0)))
        nulls_rng.append(partial_lc_ranges(lcs))
    nulls = np.array(nulls); nulls_rng = np.array(nulls_rng)
    def summ(obs, v):
        return dict(obs=float(obs), null_mean=float(v.mean()), null_sd=float(v.std()), null_2p5=float(np.percentile(v, 2.5)), null_97p5=float(np.percentile(v, 97.5)),
                    p_two_sided=float((np.abs(v) >= abs(obs)).mean()), z=float((obs - v.mean()) / v.std()))
    out["grid_shuffle_null"] = dict(nshuf=nshuf, n_strata=int(strata.max() + 1), n_norm_bins=nbins,
                                    probe_controls=summ(obs_probe, nulls[:, 0]), fine_controls=summ(obs_fine, nulls[:, 1]), isprime_probe_controls=summ(obs_isp, nulls[:, 2]),
                                    by_norm_range={"N[%d,%d)" % (lo, hi): dict(n=int(len(idx)), **summ(obs_rng[j], nulls_rng[:, j])) for j, (lo, hi, idx) in enumerate(rsel)})
    gs = out["grid_shuffle_null"]
    log("  grid-shuffle null (%d shuffles, %d strata = %d norm bins x mod2 x mod3; %.0fs):" % (nshuf, gs["n_strata"], nbins, time.time() - t1))
    for lab, d in (("lc_excess | probe controls", gs["probe_controls"]), ("lc_excess | fine controls ", gs["fine_controls"]), ("isprime   | probe controls", gs["isprime_probe_controls"])):
        log("     %s: obs %+.4f | null mean %+.4f sd %.4f [%+.4f, %+.4f] -> z %+.2f, p %.3f" % (lab, d["obs"], d["null_mean"], d["null_sd"], d["null_2p5"], d["null_97p5"], d["z"], d["p_two_sided"]))
    for k_, d in gs["by_norm_range"].items():
        log("     lc_excess in %-16s (n %6d): obs %+.4f | null sd %.4f -> z %+.2f, p %.3f" % (k_, d["n"], d["obs"], d["null_sd"], d["z"], d["p_two_sided"]))
    out["seconds"] = time.time() - t0
    RES[tag] = out
    return out

if __name__ == "__main__":
    which = sys.argv[1:] or ["full", "disc"]
    if "full" in which:
        # items 1-4 on the claim's own setting
        analyse_window("A1_R400_full", 400, (2, 0), (1, 0), with_conj=True, nshuf=100, B=400)
        # reference values from the probe's JSON for side-by-side comparison
        try:
            A = json.load(open(os.path.join(OUT, "hex_factorisation_fate_followup.json")))["A_R1_R400"]["poly3(logN)+mod27+v_pi"]
            RES["A1_R400_full"]["probe_reported"] = {nm: A[nm]["r"] for nm in NAMES} | {"_joint": A["_joint"]}
            log("  probe reported: " + " ".join("%s %+.4f" % (nm, A[nm]["r"]) for nm in NAMES) + " | joint gain %.3e perm95 %.3e p %.2f" % (A["_joint"]["gain"], A["_joint"]["perm95"], A["_joint"]["perm_p"]))
        except Exception as e: log("  (could not read probe JSON: %s)" % e)
    if "disc" in which:
        # item 5: inner disc N <= 16875 at R = 150, three independent rules, unit classes
        for tag, mu, rho in (("A1_disc", (2, 0), (1, 0)), ("A2_disc", (2, -1), (1, 1)), ("A13_disc", (4, 1), (-1, -1))):
            analyse_window(tag, 150, mu, rho, with_conj=False, subset_N=16875, nshuf=300, B=400, fine=True)
        # and the same three rules on the R = 150 window WITHOUT the disc restriction (the probe's R1 setting, unit classes)
        for tag, mu, rho in (("A1_R150", (2, 0), (1, 0)), ("A2_R150", (2, -1), (1, 1)), ("A13_R150", (4, 1), (-1, -1))):
            analyse_window(tag, 150, mu, rho, with_conj=False, subset_N=None, nshuf=200, B=300, fine=True)
    fn = os.path.join(OUT, "verify_hex_factorisation_fate.json")
    old = {}
    if os.path.exists(fn):
        try: old = json.load(open(fn))
        except Exception: old = {}
    old.update(RES); json.dump(old, open(fn, "w"), indent=1, default=float); log("\nwrote", fn)
