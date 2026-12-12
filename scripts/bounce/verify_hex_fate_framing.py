"""verify_hex_fate_framing.py -- verifier's independent checks on the claim "Eisenstein primes and composites
coprime to the rule's prime have the same T distribution at matched norm" (hex_factorisation_fate.py, Family A,
mu = 2, rho = 1, R = 400).  Lens: framing and novelty.

Three questions the claim as stated does not answer:
 1. WHY is the null expected?  Quantify the hex-Terras structure: adjusted R^2 of T on poly3(log N) plus z mod 3,
    9, 27, 81 (the classes that fix the first 2k-1 .. 3k decisions, hex_terras_check.py), and the chi-square of
    homogeneity of Eisenstein primes vs coprime composites over the coprime residue classes mod 3^k (Landau/Hecke
    equidistribution of prime ideals in ray classes).  Whatever part of T is a residue-class function is prime-blind
    by theorem given that equidistribution; only the remainder is a genuine test.
 2. Is "+0.005 at R = 400" for the PRIMES-ONLY local-excess correlation a replication or a cancellation?  The
    all-points diagnostics (diag2-4) found -0.10..-0.16 inside N in [2000, 16875) and +0.10 in [16875, 60000).
    Here the primes-only partial correlation (controls poly3(log N) + z mod 27 x v_pi; local excess with the
    followup's trend-corrected definition) is computed by norm range with bootstrap CIs, for the original rule A1
    and for the independent rule A2 (mu = 2 - w, rho = -w^2).  R = 400 contains R = 150, so it is not an independent
    replication; the by-range split and the second rule are.
 3. Ray confound: points on the twelve rays have T residual -2..-4 steps and a lower prime fraction (diag2).  The
    prime - composite residual difference is recomputed with ray-adjacent points (d_ray < 1.5) removed and with
    d_ray strata added to the matched comparison.
Also reported: the equivalence margin of the matched comparison in units of T and of the residual sd.

Output: verify_hex_fate_framing.json, verify_hex_fate_framing.log, verify_hex_fate_framing.png (this directory).
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, pi_divides, div_pi
import hex_factorisation_fate as H
from hex_factorisation_fate_followup import lc_excess_of, valuation
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__)); RES = {}
LOGF = open(os.path.join(OUT, "verify_hex_fate_framing.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGF.write(s + "\n"); LOGF.flush()

R = 400; B = 400; SEED = 7
RANGES = [(2000, 16875), (16875, 60000), (60000, 150000), (150000, 500000)]
RULES = {"A1 mu=2 rho=1": ((2, 0), (1, 0)), "A2 mu=2-w rho=-w2": ((2, -1), (1, 1))}

def cycle_of(step, z0=(1, 0)):
    seen = {}; z = z0; i = 0
    while z not in seen:
        seen[z] = i; z = step(z); i += 1
    cyc = [z]; w = step(z)
    while w != z: cyc.append(w); w = step(w)
    return cyc

def sweep_T_memo(step, cyc, R, cap=20000):
    T = {w: 0 for w in cyc}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0) or z in T: continue
            path = []; w = z
            while w not in T and len(path) < cap:
                path.append(w); w = step(w)
            base = T.get(w, float("nan"))
            for j, p in enumerate(reversed(path)): T[p] = base + j + 1
    return T

def fisher_mean(rs, ns):
    rs = np.asarray(rs, float); w = np.asarray(ns, float) - 3
    zs = np.arctanh(np.clip(rs, -0.999, 0.999)); zm = (zs * w).sum() / w.sum(); se = 1 / math.sqrt(w.sum())
    return float(math.tanh(zm)), [float(math.tanh(zm - 1.96 * se)), float(math.tanh(zm + 1.96 * se))]

def corr_ci(x, y, seed):
    r = H.corr(x, y); ci = H.boot_ci(lambda idx: H.corr(x[idx], y[idx]), len(x), B=B, seed=seed)
    return dict(n=int(len(x)), r=float(r), ci=ci)

# ---------------------------------------------------------------- table (rule-independent)
t0 = time.time()
pad = 13; ar = H.EisArith(3 * (R + pad) ** 2 + 10); g, S = H.prime_grid(R, pad, ar)
rows_d, _ = H.build_table(R, ar, g, S, with_conj=True); rows = list(rows_d.values())
n = len(rows); log("table: %d symmetry classes (%d points), %.0fs" % (n, sum(r["mult"] for r in rows), time.time() - t0))
N = H.cols(rows, "N"); logN = np.log(N); isprime = H.cols(rows, "isprime", int); lc = H.cols(rows, "lc")
zr = [r["zr"] for r in rows]; zz = [r["z"] for r in rows]
c3 = np.array([(a % 3) * 3 + b % 3 for a, b in zr]); c9 = np.array([(a % 9) * 9 + b % 9 for a, b in zr])
c27 = np.array([(a % 27) * 27 + b % 27 for a, b in zr]); c81 = np.array([(a % 81) * 81 + b % 81 for a, b in zr])
cop3 = np.array([(a + b) % 3 != 0 for a, b in zr])
vpi = np.array([valuation(z, pi_divides, div_pi) for z in zz])
g27v = H.relabel(c27 * 20 + np.minimum(vpi, 19))
X0 = H.poly3(logN)
# angle and distance to the nearest of the twelve rays (multiples of 30 degrees)
xs = np.array([a - b / 2 for a, b in zz]); ys = np.array([b * math.sqrt(3) / 2 for a, b in zz])
th = np.arctan2(ys, xs) % (math.pi / 6); dth = np.minimum(th, math.pi / 6 - th); d_ray = np.sqrt(N) * np.sin(dth)
prime = isprime == 1; compc = (isprime == 0) & cop3
log("primes %d (%.1f%%), composites coprime to pi %d, on-ray (d_ray < 1.5) %d" % (prime.sum(), 100 * prime.mean(), compc.sum(), (d_ray < 1.5).sum()))

# ---------------------------------------------------------------- 1. residue homogeneity primes vs coprime composites
RES["residue_homogeneity"] = {}
for k, lab in ((1, c3), (2, c9), (3, c27), (4, c81)):
    sel = prime | compc
    classes = np.unique(lab[sel]); idx = {c: i for i, c in enumerate(classes)}
    tab = np.zeros((2, len(classes)))
    for grp, m in ((1, prime), (0, compc)):
        for c in lab[m]: tab[grp, idx[c]] += 1
    keep = tab.sum(0) >= 5; tab = tab[:, keep]
    chi2, p, dof, _ = stats.chi2_contingency(tab)
    RES["residue_homogeneity"]["mod_3^%d" % k] = dict(n_coprime_classes=int(tab.shape[1]), chi2=float(chi2), dof=int(dof), p=float(p),
                                                       cramers_v=float(math.sqrt(chi2 / tab.sum())), n_prime=int(tab[1].sum()), n_comp=int(tab[0].sum()))
    log("[1] primes vs coprime composites over %d coprime classes mod 3^%d: chi2 %.1f (dof %d) p = %.3f, Cramer V %.4f"
        % (tab.shape[1], k, chi2, dof, p, math.sqrt(chi2 / tab.sum())))

# ---------------------------------------------------------------- per rule
RES["rules"] = {}
for rname, (mu, rho) in RULES.items():
    t1 = time.time(); step = make_rule(mu, rho); cyc = cycle_of(step); T = sweep_T_memo(step, cyc, R)
    y = np.array([T[z] for z in zz], float); ok = np.isfinite(y)
    log("\n== %s: cycle length %d, sweep %.0fs, T range %d..%d, non-converged %d" % (rname, len(cyc), time.time() - t1, np.nanmin(y), np.nanmax(y), (~ok).sum()))
    out = {}
    # R^2 ladder (adjusted)
    adj = lambda R2, k: 1 - (1 - R2) * (n - 1) / (n - k - 1)
    r0 = H.ols_resid(y, X0); ladder = dict(norm_only=float(H.r2(y, r0)), adj_norm_only=float(adj(H.r2(y, r0), 3)))
    for nm, lab in (("mod3", c3), ("mod9", c9), ("mod27", c27), ("mod81", c81), ("mod27_x_vpi", c27 * 20 + np.minimum(vpi, 19))):
        gg = H.relabel(lab); rr = H.fwl_resid(y, X0, gg); ladder[nm] = float(H.r2(y, rr)); ladder["adj_" + nm] = float(adj(H.r2(y, rr), 3 + gg.max()))
        ladder["n_" + nm] = int(gg.max() + 1)
    out["R2_ladder"] = ladder
    log("   R2 of T: norm %.3f | +mod3 %.3f | +mod9 %.3f | +mod27 %.3f | +mod81 %.3f (adj %.3f) | +mod27 x v_pi %.3f" %
        (ladder["norm_only"], ladder["mod3"], ladder["mod9"], ladder["mod27"], ladder["mod81"], ladder["adj_mod81"], ladder["mod27_x_vpi"]))
    # residuals and local excess
    r1 = H.fwl_resid(y, X0, g27v); out["sd_resid"] = float(r1.std()); out["mean_T"] = float(y.mean()); out["mean_T_primes"] = float(y[prime].mean())
    lex = lc_excess_of(lc, logN, 200)
    Xd = np.column_stack([np.ones(n), H.group_demean(X0, g27v)]); xd = H.group_demean(lex, g27v); xd = xd - Xd @ np.linalg.lstsq(Xd, xd, rcond=None)[0]
    ip = H.group_demean(isprime.astype(float), g27v); ip = ip - Xd @ np.linalg.lstsq(Xd, ip, rcond=None)[0]
    out["isprime_partial"] = corr_ci(r1, ip, SEED)
    log("   partial corr(isprime, resid) = %+.4f CI [%+.4f, %+.4f]" % (out["isprime_partial"]["r"], *out["isprime_partial"]["ci"]))
    # 2. local-excess partial correlation by subset and norm range
    subsets = {"primes": prime, "composites_coprime": compc, "all": np.ones(n, bool)}
    ranges = {"full": (0, 10 ** 9), "inner_N<=16875": (0, 16875.5), "outer_N>16875": (16875.5, 10 ** 9)}
    ranges.update({"N[%d,%d)" % r_: r_ for r_ in RANGES})
    out["lc_partial"] = {}; sd = 100
    for sname, sm in subsets.items():
        out["lc_partial"][sname] = {}
        for rn, (lo, hi) in ranges.items():
            sel = sm & (N >= lo) & (N < hi); sd += 1
            if sel.sum() < 50: continue
            out["lc_partial"][sname][rn] = corr_ci(r1[sel], xd[sel], sd)
        log("   [2] %-19s " % sname + "  ".join("%s %+.3f [%+.3f,%+.3f]" % (rn, v["r"], *v["ci"]) for rn, v in out["lc_partial"][sname].items()))
    # 2b. within fine norm bins (~150 per bin), T minus class mean vs RAW local count, Fisher mean -- primes and composites
    y27 = H.group_demean(y, g27v); out["lc_rawbin_fisher"] = {}
    for sname, sm in (("primes", prime), ("composites_coprime", compc)):
        out["lc_rawbin_fisher"][sname] = {}
        for lo, hi in RANGES:
            idx = np.where(sm & (N >= lo) & (N < hi))[0]
            if len(idx) < 300: continue
            nb = H.norm_bins(logN[idx], max(2, len(idx) // 150)); rs = []; ns = []
            for k in range(nb.max() + 1):
                s = idx[nb == k]
                if len(s) >= 30: rs.append(H.corr(y27[s], lc[s])); ns.append(len(s))
            fm, ci = fisher_mean(rs, ns); out["lc_rawbin_fisher"][sname]["N[%d,%d)" % (lo, hi)] = dict(fisher_mean=fm, ci=ci, n_bins=len(ns), n=int(len(idx)))
        log("   [2b] within-bin raw-count corr, %-19s " % sname + "  ".join("%s %+.3f [%+.3f,%+.3f]" % (rn, v["fisher_mean"], *v["ci"]) for rn, v in out["lc_rawbin_fisher"][sname].items()))
    # 3. ray confound and equivalence margin (matched comparison, 12 norm bins)
    nb12 = H.norm_bins(logN, 12); dr3 = np.digitize(d_ray, [1.5, 4.5])
    sel = prime | compc; yy = y[sel]; gg = isprime[sel]; s12 = nb12[sel]; s12d = H.relabel(nb12[sel] * 3 + dr3[sel])
    def strat(idx_sel, strata):
        d0 = H.strat_mean_diff(yy[idx_sel], gg[idx_sel], strata[idx_sel])
        ci = H.boot_ci(lambda idx: H.strat_mean_diff(yy[idx_sel][idx], gg[idx_sel][idx], strata[idx_sel][idx]), int(idx_sel.sum()), B=B, seed=SEED + 3)
        return dict(diff=float(d0), ci=ci, n=int(idx_sel.sum()))
    allsel = np.ones(sel.sum(), bool); offray = d_ray[sel] >= 1.5
    out["matched"] = {"12 norm bins": strat(allsel, s12), "12 norm bins, d_ray >= 1.5 only": strat(offray, s12), "12 norm bins x 3 d_ray bins": strat(allsel, s12d)}
    rd_all = float(r1[prime].mean() - r1[compc].mean()); rd_off = float(r1[prime & (d_ray >= 1.5)].mean() - r1[compc & (d_ray >= 1.5)].mean())
    out["resid_diff_prime_minus_comp"] = dict(all=rd_all, off_ray=rd_off)
    out["ray"] = dict(n_on_ray=int((d_ray < 1.5).sum()), prime_frac_on_ray=float(prime[d_ray < 1.5].mean()), prime_frac_off_ray=float(prime[d_ray >= 1.5].mean()),
                      mean_resid_on_ray=float(r1[d_ray < 1.5].mean()), mean_resid_off_ray=float(r1[d_ray >= 1.5].mean()))
    m = out["matched"]["12 norm bins"]; hw = (m["ci"][1] - m["ci"][0]) / 2
    out["equivalence_margin"] = dict(ci_halfwidth_steps=float(hw), relative_to_mean_T=float(hw / y.mean()), relative_to_sd_resid=float(hw / r1.std()),
                                     KS_crit_D_5pct=float(1.36 * math.sqrt(1 / prime.sum() + 1 / compc.sum())))
    for k_, v_ in out["matched"].items(): log("   [3] matched %-32s diff %+.4f CI [%+.4f, %+.4f] (n %d)" % (k_, v_["diff"], *v_["ci"], v_["n"]))
    log("   [3] ray: %d classes with d_ray < 1.5, prime frac on/off ray %.3f / %.3f, mean resid on/off ray %+.2f / %+.2f; resid diff p-c all %+.4f, off-ray %+.4f"
        % (out["ray"]["n_on_ray"], out["ray"]["prime_frac_on_ray"], out["ray"]["prime_frac_off_ray"], out["ray"]["mean_resid_on_ray"], out["ray"]["mean_resid_off_ray"], rd_all, rd_off))
    log("   equivalence margin: +-%.3f steps = %.2f%% of mean T %.1f = %.3f residual sd; KS 5%% critical D %.4f" %
        (hw, 100 * hw / y.mean(), y.mean(), hw / r1.std(), out["equivalence_margin"]["KS_crit_D_5pct"]))
    RES["rules"][rname] = out

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
keys = ["N[%d,%d)" % r_ for r_ in RANGES] + ["full"]
for j, (rname, out) in enumerate(RES["rules"].items()):
    for i, (sname, mk) in enumerate((("primes", "o"), ("composites_coprime", "s"))):
        v = [out["lc_partial"][sname][k] for k in keys]; x = np.arange(len(keys)) + (j * 2 + i) * 0.12 - 0.18
        ax[0].errorbar(x, [a["r"] for a in v], yerr=[[a["r"] - a["ci"][0] for a in v], [a["ci"][1] - a["r"] for a in v]], fmt=mk, ms=4, capsize=2,
                       label="%s, %s" % (rname.split()[0], sname.replace("_", " ")))
ax[0].axhline(0, color="gray", lw=0.6); ax[0].set_xticks(range(len(keys))); ax[0].set_xticklabels(keys, rotation=20, fontsize=8)
ax[0].set_ylabel("partial corr(T residual, local prime excess)"); ax[0].legend(fontsize=7); ax[0].set_title("by norm range: the full-window value is a cancellation", fontsize=9)
lad = RES["rules"]["A1 mu=2 rho=1"]["R2_ladder"]; names = ["norm_only", "mod3", "mod9", "mod27", "mod81"]
ax[1].bar(range(5), [lad["adj_" + k_ if k_ != "norm_only" else "adj_norm_only"] for k_ in names], color="0.5")
ax[1].set_xticks(range(5)); ax[1].set_xticklabels(["poly3(log N)", "+ z mod 3", "+ z mod 9", "+ z mod 27", "+ z mod 81"], fontsize=8)
ax[1].set_ylabel("adjusted R$^2$ of T"); ax[1].set_title("A1: residue classes mod 3^k carry the T structure (hex-Terras)", fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "verify_hex_fate_framing.png"), dpi=130)
json.dump(RES, open(os.path.join(OUT, "verify_hex_fate_framing.json"), "w"), indent=1)
log("\nwrote verify_hex_fate_framing.json / .png  (total %.0fs)" % (time.time() - t0))
