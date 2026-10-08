"""hex_factorisation_fate_followup.py -- follow-up checks to hex_factorisation_fate.py (same probe: does a
lattice point's fate under a FIXED Eisenstein Collatz rule depend on its prime factorisation beyond its
residues mod the rule's prime and its size?).  Three loose ends of the main run are closed here.

 A. R1 (Family A mod 3, mu = 2, rho = 1), R = 400.  The main run found two ~2-sigma partial correlations
    (Omega -0.007, lpf +0.007) while the joint permutation test was null (p = 0.34).  Omega counts prime
    factors WITH multiplicity, so it contains v_pi(z): 3-adic information that the mod-27 dummies capture
    only up to v_pi <= 5.  Here the factorisation variables are split into 3-adic and 3-free parts
    (Omega3 = Omega - v_pi, omega3 = omega - [pi | z], Omega_odd3 = Omega - v_pi - v_2) and a placebo is
    added: v_2(z), the 2-adic valuation, which the rule provably never reads.  Partial correlations with
    bootstrap CIs are computed (i) under the original controls poly3(log N) + z mod 27, (ii) with v_pi
    dummies added, and (iii) out of sample: separately on the inscribed disc of the R = 150 window
    (N <= 16875, the set the main run's R = 150 pass saw) and on its complement in the R = 400 window.

 B. R1, R = 400: the lead's sentence operationalised per prime.  For every Eisenstein prime P in the
    fundamental 30-degree sector (one representative per symmetry class, so the samples are independent):
    "out-of-place-ness" = (a) prime excess in the r <= 6 neighbourhood (observed - expected at that norm),
    (b) number of primes among the 12 nearest lattice neighbours; "weird Collatz behaviour in the locality"
    = mean, sd and mean |.| of the T residual (after poly3(log N) + z mod 27) over the 126 neighbours, and
    the residual at P itself.  Pearson/Spearman with bootstrap CIs, and a SPATIAL permutation null: prime
    labels are shuffled among points coprime to 6 within norm bins and every neighbourhood statistic is
    recomputed from the shuffled grid, so the null keeps the spatial smoothness of the covariates.

 C. R3 (p13, mu = 4) at R = 60 and R = 100, R2 (p31 resonance) at R = 100: the main run's
    eta^2(local prime excess | fate) for R3 had p ~ 0.03-0.05 under label permutation, which ignores that
    the local count is spatially smooth while basins are spatial regions (anti-conservative).  Recomputed
    with the grid-shuffle null of part B, together with a block correlation (mean landing-time residual vs
    block prime excess) and the fate x isprime chi-square under the same null.  The full original analysis
    (hex_factorisation_fate.run_modulus) is also re-run at R = 100 for both rules.

Artifact found in the first version of this script and removed (kept as labelled diagnostics in the output):
"local prime excess" defined as the local count minus its mean over 30 quantile norm bins keeps a within-bin
1/log N trend that is large in the lowest bins (log N from 0 to ~5), and a null that shuffles prime labels
uniformly within those bins destroys exactly that trend.  Against such a null the excess looked "significant"
wherever the outcome is also structured in norm (inner-disc subset of A: partial r -0.09, z = -6.7; C: eta^2
p = 0.000 for R2 at R = 100, block corr p = 0.003 for R3 at R = 60).  All excess variables below remove the
smooth trend first and use fine bins; the tiny-norm core is excluded (N >= 2000 in B, N >= 200 in C).

Outputs: hex_factorisation_fate_followup.json, hex_factorisation_fate_followup.png (and the run_modulus
figures hex_factorisation_fate_R2_R100.png / _R3_R100.png).  Run time ~ 6-8 minutes.
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, UNITS, pi_divides, div_pi, make_rule as make_rule_A
from modulus_scan import conj
from modulus_scan2 import Prime, Modulus, make_rule as make_rule_M
import hex_factorisation_fate as H
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__))
SEED = 2026
RES = {}

def log(*a): print(*a, flush=True)

def two_divides(z): return z[0] % 2 == 0 and z[1] % 2 == 0
def div2(z): return (z[0] // 2, z[1] // 2)
def valuation(z, divides, div):
    v = 0
    while z != (0, 0) and divides(z): z = div(z); v += 1
    return v

PADW = 7
def shift_sum(W, offs):
    """sum of W over the lattice offsets offs around every point of the window grid W (zero padding outside)."""
    n = W.shape[0]; Wp = np.zeros((n + 2 * PADW, n + 2 * PADW), dtype=np.float64); Wp[PADW:PADW + n, PADW:PADW + n] = W
    out = np.zeros((n, n), dtype=np.float64)
    for (x, y) in offs: out += Wp[PADW + x: PADW + x + n, PADW + y: PADW + y + n]
    return out

NEIGH6 = H.NEIGH                                                                                      # 0 < N(offset) <= 36 (126 points)
NEIGH1 = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if 0 < x * x - x * y + y * y <= 3]       # the 12 nearest neighbours
assert len(NEIGH6) == 126 and len(NEIGH1) == 12

def pcorr_set(y, Xc, g, F, names, B, seed):
    """partial correlations of each column of F with y after controls (Xc continuous + group dummies g), bootstrap CIs,
    and the joint R^2 gain of F with a Freedman-Lane permutation null."""
    n = len(y); r1 = H.fwl_resid(y, Xc, g)
    Fd = H.group_demean(F, g); Xd = np.column_stack([np.ones(n), H.group_demean(Xc, g)])
    F1 = Fd - Xd @ np.linalg.lstsq(Xd, Fd, rcond=None)[0]
    out = {}
    for j, nm in enumerate(names):
        r = H.corr(r1, F1[:, j]); ci = H.boot_ci(lambda idx, j=j: H.corr(r1[idx], F1[idx, j]), n, B=B, seed=seed + j)
        out[nm] = dict(r=r, ci=ci, z=r * math.sqrt(n), n=int(n))
    rr = H.ols_resid(r1, F1); sst = float((y - y.mean()) @ (y - y.mean())); gain = (r1 @ r1 - rr @ rr) / sst
    rng = np.random.default_rng(seed); null = []
    for _ in range(200):
        rp = H.ols_resid(r1, F1[rng.permutation(n)]); null.append((r1 @ r1 - rp @ rp) / sst)
    null = np.array(null)
    out["_joint"] = dict(gain=float(gain), perm95=float(np.percentile(null, 95)), perm_p=float((null >= gain).mean()), k=int(F.shape[1]))
    return out, r1

def lc_excess_of(lc, logN, per_bin=200):
    """local prime count minus its expectation at that norm: the smooth 1/log N trend is removed first (poly3 in log N), then
    bin means over fine quantile bins (~per_bin points each).  Coarse bins alone leave a within-bin trend that is large in the
    smallest-norm bin (log N from 0 to ~5), which a shuffle-within-bins null destroys -- an anti-conservative artifact."""
    nbins = int(np.clip(len(lc) // per_bin, 5, 200))
    return H.group_demean(H.ols_resid(np.asarray(lc, float), H.poly3(logN)), H.norm_bins(logN, nbins))

def partial_r(r1, x, Xc, g, B, seed):
    """partial correlation of a single variable x with the control residual r1 (x residualised on the same controls), with CI."""
    n = len(x); xd = H.group_demean(x, g); Xd = np.column_stack([np.ones(n), H.group_demean(Xc, g)])
    x1 = xd - Xd @ np.linalg.lstsq(Xd, xd, rcond=None)[0]
    r = H.corr(r1, x1); ci = H.boot_ci(lambda idx: H.corr(r1[idx], x1[idx]), n, B=B, seed=seed)
    return dict(r=r, ci=ci, z=r * math.sqrt(n), n=int(n))

# =============================================================================================
# A. 3-adic / 3-free split, placebo, out-of-sample
# =============================================================================================
NAMES = ["isprime", "omega", "omega3", "Omega", "Omega3", "Omega_odd3", "lpf", "lc_excess", "v2_placebo"]

def part_A(R=400, B=400):
    t0 = time.time()
    log("\n================ A: Family A (mod 3, mu=2, rho=1), R = %d: 3-adic vs 3-free factorisation, placebo, out of sample ================" % R)
    step = make_rule_A((2, 0), (1, 0))
    z = (1, 0); cyc = [z]
    while True:
        z = step(z)
        if z == (1, 0): break
        cyc.append(z)
    T, PK = H.sweep_T(step, cyc, R)
    pad = 13; maxN = 3 * (R + pad) ** 2 + 10
    ar = H.EisArith(maxN); g, S = H.prime_grid(R, pad, ar)
    rows_d, lc = H.build_table(R, ar, g, S, with_conj=True)
    rows = list(rows_d.values())
    for r in rows:
        z = r["z"]; a, b = r["zr"]
        r["T"] = T[z]; r["c27"] = (a % 27) * 27 + b % 27
        r["vpi"] = valuation(z, pi_divides, div_pi); r["v2"] = valuation(z, two_divides, div2)
        r["Omega3"] = r["Omega"] - r["vpi"]; r["omega3"] = r["omega"] - (1 if r["vpi"] > 0 else 0)
        r["Omega_odd3"] = r["Omega3"] - r["v2"]
    n = len(rows); y = H.cols(rows, "T"); logN = np.log(H.cols(rows, "N")); X0 = H.poly3(logN)
    c27 = H.relabel(H.cols(rows, "c27", int)); vpi = H.cols(rows, "vpi", int); v2 = H.cols(rows, "v2")
    c27v = H.relabel(c27 * 16 + np.minimum(vpi, 15))
    lc_ex = lc_excess_of(H.cols(rows, "lc"), logN)
    F = np.column_stack([H.cols(rows, k) for k in ["isprime", "omega", "omega3", "Omega", "Omega3", "Omega_odd3", "lpf"]] + [lc_ex, v2])
    Om = H.cols(rows, "Omega")
    log("  %d symmetry classes; max v_pi %d (classes with v_pi >= 6: %d), max v_2 %d; corr(Omega, v_pi) = %.3f, corr(Omega, v_2) = %.3f, corr(Omega3, lpf) = %.3f"
        % (n, vpi.max(), int((vpi >= 6).sum()), int(v2.max()), H.corr(Om, vpi.astype(float)), H.corr(Om, v2), H.corr(H.cols(rows, "Omega3"), H.cols(rows, "lpf"))))
    out = dict(n_classes=int(n), ci_halfwidth_partial_r=1.96 / math.sqrt(n))
    # v_pi itself as an extra variable under the original controls (how much 3-adic information leaks past mod 27?)
    pcv, _ = pcorr_set(y, X0, c27, vpi.astype(float)[:, None], ["vpi"], B, SEED + 50)
    out["vpi_partial_under_mod27"] = pcv["vpi"]
    log("  partial corr(v_pi, T resid | poly3 logN + mod27) = %+.4f CI [%+.4f, %+.4f]  (leak of 3-adic information past mod 27)" % (pcv["vpi"]["r"], *pcv["vpi"]["ci"]))
    for cname, gl in (("poly3(logN)+mod27", c27), ("poly3(logN)+mod27+v_pi", c27v)):
        pc, _ = pcorr_set(y, X0, gl, F, NAMES, B, SEED)
        out[cname] = pc
        log("  controls %s (%d classes): joint gain of %d factorisation vars %.6f, perm 95%% %.6f, p %.2f" % (cname, gl.max() + 1, F.shape[1], pc["_joint"]["gain"], pc["_joint"]["perm95"], pc["_joint"]["perm_p"]))
        for nm in NAMES: log("     %-11s r=%+.4f CI [%+.4f, %+.4f] z=%+.2f" % (nm, pc[nm]["r"], *pc[nm]["ci"], pc[nm]["z"]))
    # diagnostic on the full window: the main run's coarse version (30 quantile bins, no trend removal)
    lc_raw = H.cols(rows, "lc"); lc_coarse = H.group_demean(lc_raw, H.norm_bins(logN, 30))
    _, r1_full = pcorr_set(y, X0, c27v, F[:, :1], ["isprime"], 10, SEED)
    out["lc_excess_coarse30_full"] = partial_r(r1_full, lc_coarse, X0, c27v, B, SEED + 60)
    log("  diagnostic, full window: coarse 30-bin lc_excess (main run's definition): partial r %+.4f CI [%+.4f, %+.4f]" % (out["lc_excess_coarse30_full"]["r"], *out["lc_excess_coarse30_full"]["ci"]))
    Nz = H.cols(rows, "N"); inner = Nz <= 3 * 150 * 150 // 4
    oos = {}
    for sname, m in (("inner_disc_N<=16875", inner), ("outer_N>16875", ~inner)):
        idx = np.where(m)[0]
        # lc_excess is recomputed WITHIN the subset.  Diagnostic kept on record: with the full-window 30 quantile bins the inner
        # disc falls into a few coarse bins and lc_excess keeps a sawtooth in log N that poly3(log N) cannot absorb, while T is a
        # stepped function of log N -- in the first version of this script that produced a spurious partial r of -0.09 (z = -6.7).
        F_sub = F[idx].copy(); F_sub[:, NAMES.index("lc_excess")] = lc_excess_of(lc_raw[idx], logN[idx])
        gsub = H.relabel(c27v[idx])
        pc, r1s = pcorr_set(y[idx], X0[idx], gsub, F_sub, NAMES, B, SEED + 100)
        pc["lc_excess_FULLWINDOW_COARSE_BINS_artifact"] = partial_r(r1s, lc_coarse[idx], X0[idx], gsub, B, SEED + 61)
        oos[sname] = pc
        log("  subset %s (n %d), controls poly3+mod27+v_pi: joint gain %.6f perm95 %.6f p %.2f" % (sname, len(idx), pc["_joint"]["gain"], pc["_joint"]["perm95"], pc["_joint"]["perm_p"]))
        for nm in NAMES + ["lc_excess_FULLWINDOW_COARSE_BINS_artifact"]:
            log("     %-40s r=%+.4f CI [%+.4f, %+.4f] z=%+.2f" % (nm, pc[nm]["r"], *pc[nm]["ci"], pc[nm]["z"]))
    out["out_of_sample"] = oos
    RES["A_R1_R400"] = out; log("  part A %.0fs" % (time.time() - t0))
    return T, g, S, R

# =============================================================================================
# B. per-prime locality with a spatial null
# =============================================================================================
PAIRS = [("pe", "mean"), ("pe", "sd"), ("pe", "absm"), ("pe", "self"), ("near", "mean"), ("near", "sd"), ("near", "absm"), ("near", "self")]

def part_B(T, g, S, R, nperm=200, B=1000):
    t0 = time.time(); n = 2 * R + 1
    log("\n================ B: per-prime locality test, Family A, R = %d ================" % R)
    A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
    Nz = (A * A - A * Bv + Bv * Bv).astype(float); valid = Nz > 0
    yall = np.zeros((n, n))
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a, b) != (0, 0): yall[a + R, b + R] = T[(a, b)]
    lN = np.log(np.where(valid, Nz, 1.0))
    lab = H.relabel(((A % 27) * 27 + Bv % 27)[valid])
    resid = np.zeros((n, n)); resid[valid] = H.fwl_resid(yall[valid], H.poly3(lN[valid]), lab)
    pg = g[S - R: S + R + 1, S - R: S + R + 1].astype(float)
    # expected prime probability at each point: empirical fraction in FINE quantile bins of log N (~2000 points each), so the
    # within-bin 1/log N trend is negligible except in the lowest bins; primes with N < 2000 are excluded from the analysis set
    nbins = int(valid.sum() // 2000)
    nb = np.zeros((n, n), int); nb[valid] = H.norm_bins(lN[valid], nbins)
    frac = np.zeros((n, n)); frac[valid] = (np.bincount(nb[valid], weights=pg[valid]) / np.bincount(nb[valid]))[nb[valid]]
    cnt = shift_sum(valid.astype(float), NEIGH6); s1 = shift_sum(resid, NEIGH6); s2 = shift_sum(resid ** 2, NEIGH6); sa = shift_sum(np.abs(resid), NEIGH6)
    mean_res = s1 / cnt; sd_res = np.sqrt(np.maximum(s2 / cnt - mean_res ** 2, 0)); abs_res = sa / cnt
    S_frac = shift_sum(frac, NEIGH6)
    ang = np.degrees(np.arctan2(Bv * math.sqrt(3) / 2, A - Bv / 2)) % 360
    inside = (np.abs(A) <= R - PADW) & (np.abs(Bv) <= R - PADW) & valid
    sector = inside & (ang >= 0) & (ang < 30) & (Nz >= 2000)
    cop6 = valid & ((A + Bv) % 3 != 0) & ~((A % 2 == 0) & (Bv % 2 == 0))
    pool = np.where(cop6.ravel())[0]; labels0 = pg.ravel()[pool]
    strata1 = nb.ravel()[pool]                                                      # null 1: shuffle within fine norm bins
    strata2 = H.relabel((nb * 12 + (ang // 30).astype(int)).ravel()[pool])           # null 2: within norm bins x 30-degree angle bins
    def stats_for(P):
        Sp = shift_sum(P, NEIGH6); Sp1 = shift_sum(P, NEIGH1)
        m = sector & (P == 1)
        return dict(pe=(Sp - S_frac)[m], near=Sp1[m], mean=mean_res[m], sd=sd_res[m], absm=abs_res[m], self=resid[m], n=int(m.sum()))
    def corrs(d): return np.array([H.corr(d[a], d[b]) for a, b in PAIRS])
    obs = stats_for(pg); c_obs = corrs(obs); nP = obs["n"]
    sp_obs = np.array([stats.spearmanr(obs[a], obs[b]).statistic for a, b in PAIRS])
    cis = [H.boot_ci(lambda idx, a=a, b=b: H.corr(obs[a][idx], obs[b][idx]), nP, B=B, seed=SEED + 7) for a, b in PAIRS]
    rng = np.random.default_rng(SEED + 5); nulls = {}
    for nname, strata in (("norm bins", strata1), ("norm x angle bins", strata2)):
        nl = []
        for k in range(nperm):
            lab_p = H.perm_within(labels0, strata, rng); P = np.zeros(n * n); P[pool] = lab_p; P = P.reshape(n, n)
            nl.append(corrs(stats_for(P)))
        nulls[nname] = np.array(nl)
    null = nulls["norm bins"]
    out = dict(n_primes=nP, nperm=nperm, n_norm_bins=nbins, min_N=2000, pairs=[], prime_excess_sd=float(obs["pe"].std()), near_mean=float(obs["near"].mean()),
               near_sd=float(obs["near"].std()), nbhd_mean_resid_sd=float(obs["mean"].std()), nbhd_sd_resid_mean=float(obs["sd"].mean()))
    log("  %d primes with N >= 2000 in the fundamental 30-degree sector (neighbourhoods inside the window); %d spatial permutations per null; %d norm bins" % (nP, nperm, nbins))
    log("  prime excess sd %.2f; primes among 12 nearest: mean %.2f sd %.2f; nbhd mean-resid sd %.3f; nbhd resid sd (mean) %.3f" % (obs["pe"].std(), obs["near"].mean(), obs["near"].std(), obs["mean"].std(), obs["sd"].mean()))
    for j, (a, b) in enumerate(PAIRS):
        rec = dict(x=a, y=b, pearson=float(c_obs[j]), ci=cis[j], spearman=float(sp_obs[j]))
        for nname, nl in nulls.items():
            rec[nname] = dict(null_sd=float(nl[:, j].std()), null_2p5=float(np.percentile(nl[:, j], 2.5)), null_97p5=float(np.percentile(nl[:, j], 97.5)),
                              perm_p_two_sided=float((np.abs(nl[:, j]) >= abs(c_obs[j])).mean()))
        rec["null_2p5"] = rec["norm bins"]["null_2p5"]; rec["null_97p5"] = rec["norm bins"]["null_97p5"]; rec["perm_p_two_sided"] = rec["norm bins"]["perm_p_two_sided"]
        out["pairs"].append(rec)
        log("     corr(%-4s, %-4s) = %+.4f  boot CI [%+.4f, %+.4f]  Spearman %+.4f | null(norm) sd %.4f p = %.3f | null(norm x angle) sd %.4f p = %.3f"
            % (a, b, c_obs[j], *cis[j], sp_obs[j], rec["norm bins"]["null_sd"], rec["norm bins"]["perm_p_two_sided"], rec["norm x angle bins"]["null_sd"], rec["norm x angle bins"]["perm_p_two_sided"]))
    iso = obs["near"] == 0; crowd = obs["near"] >= 3
    def mdiff(key):
        d = float(obs[key][iso].mean() - obs[key][crowd].mean())
        se = math.sqrt(obs[key][iso].var() / iso.sum() + obs[key][crowd].var() / crowd.sum())
        return dict(iso=float(obs[key][iso].mean()), crowd=float(obs[key][crowd].mean()), diff=d, ci=[d - 1.96 * se, d + 1.96 * se])
    out["isolated_vs_crowded"] = dict(n_iso=int(iso.sum()), n_crowd=int(crowd.sum()), nbhd_mean_resid=mdiff("mean"), nbhd_sd_resid=mdiff("sd"), own_resid=mdiff("self"))
    ivc = out["isolated_vs_crowded"]
    log("     isolated primes (0 of 12 nearest prime, n %d) vs crowded (>= 3, n %d): nbhd mean resid %+.3f vs %+.3f (diff %+.3f CI [%+.3f, %+.3f]); nbhd sd %.3f vs %.3f (diff %+.3f CI [%+.3f, %+.3f]); own resid %+.3f vs %+.3f (diff %+.3f CI [%+.3f, %+.3f])"
        % (iso.sum(), crowd.sum(), ivc["nbhd_mean_resid"]["iso"], ivc["nbhd_mean_resid"]["crowd"], ivc["nbhd_mean_resid"]["diff"], *ivc["nbhd_mean_resid"]["ci"],
           ivc["nbhd_sd_resid"]["iso"], ivc["nbhd_sd_resid"]["crowd"], ivc["nbhd_sd_resid"]["diff"], *ivc["nbhd_sd_resid"]["ci"],
           ivc["own_resid"]["iso"], ivc["own_resid"]["crowd"], ivc["own_resid"]["diff"], *ivc["own_resid"]["ci"]))
    RES["B_prime_locality_R400"] = out; log("  part B %.0fs" % (time.time() - t0))
    return obs, null

# =============================================================================================
# C. R2 / R3 with a spatial (grid-shuffle) null
# =============================================================================================
def part_C(tag, prime, mu, R, nperm=300):
    t0 = time.time()
    M = Modulus(prime.name, [prime]); step = make_rule_M(M, mu)
    fate, land, cycles = H.sweep_fate(step, R)
    cls_of = {}; classes = {}
    for cyc, cid in cycles.items(): cls_of[cid] = classes.setdefault(H.unit_class(cyc), len(classes))
    cls_of[-1] = -1
    n = 2 * R + 1
    A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
    Nz = (A * A - A * Bv + Bv * Bv).astype(float); valid = Nz > 0
    fg = np.full((n, n), -2); lg = np.full((n, n), np.nan); copP = np.zeros((n, n), bool)
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a, b) == (0, 0): continue
            fg[a + R, b + R] = cls_of[fate[(a, b)]]; lg[a + R, b + R] = land[(a, b)]; copP[a + R, b + R] = not prime.divides((a, b))
    pad = 13; maxN = 3 * (R + pad) ** 2 + 10
    ar = H.EisArith(maxN); g, S = H.prime_grid(R, pad, ar)
    pg = g[S - R: S + R + 1, S - R: S + R + 1].astype(float)
    lN = np.log(np.where(valid, Nz, 1.0))
    nbins = max(20, int(valid.sum() // 300))                                           # fine norm bins for the expected density / shuffle strata
    nb = np.zeros((n, n), int); nb[valid] = H.norm_bins(lN[valid], nbins)
    ang = np.degrees(np.arctan2(Bv * math.sqrt(3) / 2, A - Bv / 2)) % 360
    inside = (np.abs(A) <= R - PADW) & (np.abs(Bv) <= R - PADW) & valid
    sector = inside & (ang >= 0) & (ang < 60)
    an = sector & copP & (Nz >= 200)                                                   # analysis points: one per unit class, coprime to p, not the tiny-norm core
    cop6 = valid & copP & ((A + Bv) % 3 != 0) & ~((A % 2 == 0) & (Bv % 2 == 0))
    pool = np.where(cop6.ravel())[0]; strata = nb.ravel()[pool]; labels0 = pg.ravel()[pool]
    fl = H.relabel(fg[an]); cp_an = H.relabel(((A % prime.N) * prime.N + Bv % prime.N)[an])
    nb30 = np.zeros((n, n), int); nb30[an] = H.norm_bins(lN[an], 30)                    # the main run's coarse binning, kept as a diagnostic
    conv = valid & (fg != -1)
    labp = H.relabel(((A % prime.N) * prime.N + Bv % prime.N)[conv])
    resid = np.full((n, n), np.nan); resid[conv] = H.fwl_resid(lg[conv], H.poly3(lN[conv]), labp)
    frac = np.zeros((n, n)); frac[valid] = (np.bincount(nb[valid], weights=pg[valid]) / np.bincount(nb[valid]))[nb[valid]]
    dN = 60 / ((60 / 360.0) * 2 * math.pi / math.sqrt(3))              # annulus width in N giving ~60 lattice points per block in the sector
    blk = np.floor(Nz / dN).astype(int)
    mb = an & ~np.isnan(resid); bl = H.relabel(blk[mb]); cb = np.bincount(bl); keep = cb >= 30
    mr = (np.bincount(bl, weights=resid[mb]) / cb)[keep]
    def lce_of(P):
        lc = shift_sum(P, NEIGH6)
        return lc_excess_of(lc[an], lN[an], per_bin=60), H.group_demean(lc[an], nb30[an])
    ok = ~np.isnan(resid[an]); r_an = resid[an]
    def stat(P):
        lce, lce_coarse = lce_of(P)
        pe = np.bincount(bl, weights=(P - frac)[mb])[keep]
        chi, V = H.chi2_table(fl, P[an].astype(int))
        isp = (P[an] == 1) & ok
        return np.array([H.eta2(lce, fl), H.eta2(lce_coarse, fl), H.corr(mr, pe), chi, H.corr(r_an[ok], lce[ok]), H.corr(r_an[isp], lce[isp])])
    o = stat(pg)
    rng = np.random.default_rng(SEED + 17)
    null = []
    for k in range(nperm):
        lab_p = H.perm_within(labels0, strata, rng); P = np.zeros(n * n); P[pool] = lab_p; P = P.reshape(n, n)
        null.append(stat(P))
    null = np.array(null)
    # residue check: does lc_excess carry information about z mod p (which drives fate)?  eta2(lce | z mod p) vs its permutation null,
    # and eta2(lce | fate) against a label-permutation null that keeps the residue structure of lce (permute within z mod p classes)
    lce_obs, _ = lce_of(pg)
    e_res = H.eta2(lce_obs, cp_an); null_res = np.array([H.eta2(lce_obs[rng.permutation(len(lce_obs))], cp_an) for _ in range(nperm)])
    null_lab = np.array([H.eta2(H.perm_within(lce_obs, cp_an, rng), fl) for _ in range(nperm)])
    def summ(j, two_sided=False):
        v = null[:, j]
        d = dict(obs=float(o[j]), null_mean=float(v.mean()), null_sd=float(v.std()), null_2p5=float(np.percentile(v, 2.5)), null_95=float(np.percentile(v, 95)), null_97p5=float(np.percentile(v, 97.5)))
        d["p"] = float((np.abs(v) >= abs(o[j])).mean()) if two_sided else float((v >= o[j]).mean())
        return d
    out = dict(R=R, n_points=int(an.sum()), min_N=200, n_fates=int(fl.max() + 1), n_cycles=len(cycles), n_classes=len(classes), divergent_points=int((fg == -1).sum()),
               n_primes=int(pg[an].sum()), nperm=nperm, n_blocks=int(keep.sum()), n_norm_bins=nbins, eta2_iid_baseline=float(fl.max() / (an.sum() - 1)),
               eta2_lc=summ(0), eta2_lc_COARSE30_artifact=summ(1), block_corr=summ(2, True), chi2_fate_isprime=summ(3),
               corr_landing_resid_lc_all=summ(4, True), corr_landing_resid_lc_primes_only=summ(5, True),
               eta2_lc_given_modp=dict(obs=float(e_res), null_mean=float(null_res.mean()), null_95=float(np.percentile(null_res, 95)), p=float((null_res >= e_res).mean()), n_classes=int(cp_an.max() + 1)),
               eta2_lc_fate_label_perm_within_modp=dict(null_mean=float(null_lab.mean()), null_95=float(np.percentile(null_lab, 95)), p=float((null_lab >= o[0]).mean())))
    log("  %s R=%d (%s, mu=%s): %d analysis points with N >= 200 (%d primes), %d fates incl. divergent, %d cycles, %d divergent points; %d grid shuffles within %d norm bins"
        % (tag, R, prime.name, mu, an.sum(), int(pg[an].sum()), fl.max() + 1, len(cycles), (fg == -1).sum(), nperm, nbins))
    log("     eta2(lc_excess | fate) = %.4f  vs grid-shuffle null mean %.4f, 95%% %.4f -> p = %.3f   [iid baseline (k-1)/(n-1) = %.4f]" % (o[0], null[:, 0].mean(), np.percentile(null[:, 0], 95), out["eta2_lc"]["p"], out["eta2_iid_baseline"]))
    log("     same with the main run's COARSE 30-bin lc_excess (no trend removal): %.4f vs null mean %.4f, 95%% %.4f -> p = %.3f   <- artifact diagnostic" % (o[1], null[:, 1].mean(), np.percentile(null[:, 1], 95), out["eta2_lc_COARSE30_artifact"]["p"]))
    log("     eta2(lc_excess | z mod p) = %.4f vs permutation null mean %.4f, 95%% %.4f -> p = %.3f (%d classes); eta2(lc|fate) vs label permutation within z mod p: null 95%% %.4f -> p = %.3f"
        % (e_res, null_res.mean(), np.percentile(null_res, 95), out["eta2_lc_given_modp"]["p"], cp_an.max() + 1, out["eta2_lc_fate_label_perm_within_modp"]["null_95"], out["eta2_lc_fate_label_perm_within_modp"]["p"]))
    log("     block corr(mean landing resid, prime excess) = %+.3f (n %d blocks)  null 95%% [%+.3f, %+.3f] -> p = %.3f" % (o[2], keep.sum(), out["block_corr"]["null_2p5"], out["block_corr"]["null_97p5"], out["block_corr"]["p"]))
    log("     chi2(fate x isprime) = %.1f  null mean %.1f, 95%% %.1f -> p = %.3f" % (o[3], null[:, 3].mean(), np.percentile(null[:, 3], 95), out["chi2_fate_isprime"]["p"]))
    log("     corr(landing resid, lc_excess): all points %+.4f (null 95%% [%+.4f, %+.4f], p %.3f); primes only %+.4f (null 95%% [%+.4f, %+.4f], p %.3f)"
        % (o[4], out["corr_landing_resid_lc_all"]["null_2p5"], out["corr_landing_resid_lc_all"]["null_97p5"], out["corr_landing_resid_lc_all"]["p"],
           o[5], out["corr_landing_resid_lc_primes_only"]["null_2p5"], out["corr_landing_resid_lc_primes_only"]["null_97p5"], out["corr_landing_resid_lc_primes_only"]["p"]))
    RES["C_%s_R%d" % (tag, R)] = out; log("  %.0fs" % (time.time() - t0))
    return null, o

# =============================================================================================
def figure(obsB, nullB, resC):
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
    pe, mr = obsB["pe"], obsB["mean"]; rec = RES["B_prime_locality_R400"]["pairs"][0]
    ax[0].scatter(pe, mr, s=3, c="0.6", alpha=0.35)
    dec = H.norm_bins(pe, 10)
    ax[0].errorbar([pe[dec == k].mean() for k in range(10)], [mr[dec == k].mean() for k in range(10)],
                   yerr=[mr[dec == k].std() / math.sqrt((dec == k).sum()) for k in range(10)], fmt="o-", color="C3", label="decile means ± se")
    ax[0].axhline(0, color="gray", lw=0.6); ax[0].legend(fontsize=8)
    ax[0].set_xlabel("prime excess around the prime P (r ≤ 6, observed − expected at that norm)"); ax[0].set_ylabel("mean T residual over the 126 neighbours of P")
    ax[0].set_title("per prime (n=%d): corr %+.3f CI [%+.3f, %+.3f]; spatial-null p %.2f" % (RES["B_prime_locality_R400"]["n_primes"], rec["pearson"], *rec["ci"], rec["perm_p_two_sided"]), fontsize=10)
    # forest plot of partial correlations
    A_ = RES["A_R1_R400"]; sets = [("full, poly3+mod27", A_["poly3(logN)+mod27"]), ("full, +v_pi", A_["poly3(logN)+mod27+v_pi"]),
                                  ("inner disc (R150 saw)", A_["out_of_sample"]["inner_disc_N<=16875"]), ("outer annulus", A_["out_of_sample"]["outer_N>16875"])]
    show = ["isprime", "omega3", "Omega", "Omega3", "Omega_odd3", "lpf", "lc_excess", "v2_placebo"]
    for i, (lab_, pc) in enumerate(sets):
        ys = np.arange(len(show)) + (i - 1.5) * 0.18
        ax[1].errorbar([pc[nm]["r"] for nm in show], ys, xerr=np.array([[pc[nm]["r"] - pc[nm]["ci"][0], pc[nm]["ci"][1] - pc[nm]["r"]] for nm in show]).T, fmt="o", ms=3, capsize=2, label=lab_)
    ax[1].set_yticks(range(len(show))); ax[1].set_yticklabels(show); ax[1].axvline(0, color="gray", lw=0.6); ax[1].legend(fontsize=7, loc="lower right")
    ax[1].set_xlabel("partial correlation with T residual (95% bootstrap CI)"); ax[1].set_title("R1, R=400: factorisation variables after norm + residue controls", fontsize=10)
    # eta2 nulls
    for (key, col) in (("C_R3_R60", "C0"), ("C_R3_R100", "C1"), ("C_R2_R100", "C2")):
        if key in resC:
            nl, o = resC[key]; ax[2].hist(nl[:, 0], bins=30, alpha=0.4, color=col, label="%s grid-shuffle null (p=%.2f)" % (key[2:], RES[key]["eta2_lc"]["p"]))
            ax[2].axvline(o[0], color=col, lw=1.5)
    ax[2].set_xlabel("eta² (local prime excess | fate)"); ax[2].set_ylabel("count"); ax[2].legend(fontsize=7)
    ax[2].set_title("R2/R3: observed eta² (lines) vs spatial permutation nulls", fontsize=10)
    plt.tight_layout(); fn = os.path.join(OUT, "hex_factorisation_fate_followup.png"); plt.savefig(fn, dpi=130); plt.close(fig); log("wrote", fn)

if __name__ == "__main__":
    which = sys.argv[1:] or ["A", "B", "C"]
    obsB = nullB = None; resC = {}
    if "A" in which or "B" in which:
        T, g, S, R = part_A(R=400)
    if "B" in which: obsB, nullB = part_B(T, g, S, R)
    if "C" in which:
        log("\n================ C: R2 / R3 with grid-shuffle nulls ================")
        for tag, pr, mu, R_ in (("R3", Prime("p13", (4, 1)), (4, 0), 60), ("R3", Prime("p13", (4, 1)), (4, 0), 100), ("R2", Prime("p31", (6, 1)), conj((6, 1)), 100)):
            resC["C_%s_R%d" % (tag, R_)] = part_C(tag, pr, mu, R_)
        log("\n---- full original analysis (hex_factorisation_fate.run_modulus) replicated at R = 100 ----")
        H.run_modulus("R3_R100", Prime("p13", (4, 1)), (4, 0), R=100)
        H.run_modulus("R2_R100", Prime("p31", (6, 1)), conj((6, 1)), R=100)
        RES["C_full_rerun_R100"] = H.RESULTS
    fn = os.path.join(OUT, "hex_factorisation_fate_followup.json")
    old = {}
    if os.path.exists(fn):
        try: old = json.load(open(fn))
        except Exception: old = {}
    old.update(RES); json.dump(old, open(fn, "w"), indent=1, default=float); log("wrote", fn)
    if obsB is not None and resC and "A_R1_R400" in RES: figure(obsB, nullB, resC)
