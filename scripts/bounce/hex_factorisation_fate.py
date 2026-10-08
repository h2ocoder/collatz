"""hex_factorisation_fate.py -- does a lattice point's fate under a FIXED hex-lattice Collatz
rule depend on its Eisenstein-prime factorisation beyond its residue classes mod the rule's
own prime(s) and its size?

Probe for the hypothesis "an out-of-place prime (anomalous factorisation) makes the hexagonal
Collatz act weird in its locality".  Mathematical prior: the step reads z only through z mod p
(kick) and p | z (contraction), so the orbit is a function of the p-adic expansion of z plus
size/angle; factorisation by OTHER Eisenstein primes should be irrelevant except through those
residues.  Both are tested.

Rules (code from scripts/eisenstein_rules):
  R1  Family A, mod 3:  pi | z -> z/pi, else z -> 2z + u (z = u mod 3), window |a|,|b| <= 150
      (and a replication at R = 400).  Outcome T(z) = steps to the universal 18-cycle; also the
      log excursion  log(max norm on the way / N(z)).
  R2  Resonance rule p31 = 6+w, mu = conj(p31) = 5-w (N(mu) = N(p) = 31), window |a|,|b| <= 60.
      Outcomes: fate = cycle class (mod units) the orbit lands in; landing time.
  R3  Non-resonant p13 = 4+w, mu = 4 (N(mu) = 16, at threshold 16.1), window |a|,|b| <= 60.

Per point: N(z); isprime (N(z) rational prime, or z = unit * inert rational prime); omega(z) =
number of DISTINCT Eisenstein primes dividing z (exact: factor N(z) over Z, 3 -> pi, inert q -> q,
split q -> test p | z and pbar | z separately); Omega(z) (with multiplicity); omega_N = distinct
rational primes dividing N(z) (the approximation, reported alongside); lpf = log(norm of largest
Eisenstein prime factor)/log N(z); local Eisenstein-prime count within Euclidean distance 6
(excluding z itself; ~126 neighbours) and its excess over the mean at similar norm;
p-adic residue labels (z mod 3, 9, 27 for R1; z mod p and the first-two-kick class for R2/R3).

Symmetry: the rules commute with the six units (and R1 also with conjugation), so T, fate class,
isprime, omega and the local count are all invariant under a group of order 12 (R1) or 6 (R2/R3).
All inferential statistics are computed on ONE representative per symmetry class (otherwise the
CIs would be ~12x too narrow).

Analyses:
 (i)   OLS of the outcome on poly3(log N) -> + residue-class dummies -> + factorisation variables;
       R^2 gains, partial correlations of each factorisation variable with the residual, bootstrap
       95% CIs, and the mean residual difference primes - composites in steps.
 (ii)  Matched comparison primes vs composites coprime to the rule's prime (and to 6), stratified
       by norm bin: per-bin KS and mean difference; pooled stratified mean difference with bootstrap
       CI; the same stratified additionally by residue class (z mod 9 for R1, z mod p for R2/R3).
 (iii) Residual outcome vs local prime excess residualised on the same controls (decile means).
 (iv)  Block analysis: 15x15 blocks of the window; mean residual vs prime excess per block, with the
       CI computed on blocks from a fundamental domain of the symmetry group.
 (v)   R2/R3: fate x isprime chi-square against permutations of isprime WITHIN residue classes
       mod p (and within norm bins, and within residue x norm-half); eta^2 of omega / local excess
       across fates with the same permutation null.

Outputs (this directory): hex_factorisation_fate_results.json, hex_factorisation_fate_R1.png,
hex_factorisation_fate_R2.png, hex_factorisation_fate_R3.png.  Run time ~ 2-3 minutes.
"""
from __future__ import annotations
import sys, os, math, json, time
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from explore import mul, add, norm, UNITS, make_rule as make_rule_A, canonical
from modulus_scan import conj
from modulus_scan2 import Prime, Modulus, make_rule as make_rule_M
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats

OUT = os.path.dirname(os.path.abspath(__file__))
SEED = 2026
RESULTS = {}

def log(*a):
    print(*a, flush=True)

# =============================================================================================
# Eisenstein arithmetic: sieve, primality, exact factorisation
# =============================================================================================
def spf_sieve(X):
    spf = np.zeros(X + 1, dtype=np.int64)
    for i in range(2, X + 1):
        if spf[i] == 0:
            spf[i::i][spf[i::i] == 0] = i
    return spf

class EisArith:
    def __init__(self, maxN):
        self.maxN = maxN
        self.spf = spf_sieve(maxN)
        self.isp = np.zeros(maxN + 1, dtype=bool)
        self.isp[2:] = self.spf[2:] == np.arange(2, maxN + 1)
        # one generator of a prime ideal above each split rational prime q <= maxN
        self.rep = {}
        A = int(math.sqrt(4 * maxN / 3)) + 2
        for a in range(1, A + 1):
            for b in range(0, a + 1):
                n = a * a - a * b + b * b
                if n <= maxN and self.isp[n] and n % 3 == 1 and n not in self.rep:
                    self.rep[n] = (a, b)

    def factor_int(self, n):
        f = {}
        while n > 1:
            q = int(self.spf[n]); f[q] = f.get(q, 0) + 1; n //= q
        return f

    def is_prime(self, z, Nz):
        if Nz <= 1: return False
        if self.isp[Nz]: return True
        q = math.isqrt(Nz)
        return q * q == Nz and self.isp[q] and q % 3 == 2 and z[0] % q == 0 and z[1] % q == 0

    def factor(self, z, Nz):
        """Return (omega, Omega, omega_N, lpf_norm) -- omega/Omega count DISTINCT / all Eisenstein
        primes dividing z; omega_N = distinct rational primes dividing N(z); lpf_norm = norm of the
        largest Eisenstein prime factor."""
        if Nz <= 1: return 0, 0, 0, 1
        f = self.factor_int(Nz)
        om = Om = 0; lpf = 1
        for q, v in f.items():
            if q == 3:
                om += 1; Om += v; lpf = max(lpf, 3)
            elif q % 3 == 2:
                om += 1; Om += v // 2; lpf = max(lpf, q * q)      # inert: N(q) = q^2, v even
            else:
                p = self.rep[q]; cnt = 0
                m1 = mul(z, conj(p))
                if m1[0] % q == 0 and m1[1] % q == 0: cnt += 1   # p | z
                m2 = mul(z, p)
                if m2[0] % q == 0 and m2[1] % q == 0: cnt += 1   # pbar | z
                om += cnt; Om += v; lpf = max(lpf, q)
        return om, Om, len(f), lpf

# =============================================================================================
# symmetry representatives
# =============================================================================================
def sym_rep(z, with_conj):
    imgs = [mul(u, z) for u in UNITS]
    if with_conj:
        zc = conj(z); imgs += [mul(u, zc) for u in UNITS]
    return min(imgs)

# =============================================================================================
# local prime density on a padded grid
# =============================================================================================
NEIGH = [(x, y) for x in range(-12, 13) for y in range(-12, 13) if 0 < x * x - x * y + y * y <= 36]

def prime_grid(R, pad, ar):
    S = R + pad; n = 2 * S + 1
    g = np.zeros((n, n), dtype=np.int8)
    for a in range(-S, S + 1):
        for b in range(-S, S + 1):
            z = (a, b); Nz = norm(z)
            if Nz <= ar.maxN and ar.is_prime(z, Nz): g[a + S, b + S] = 1
    return g, S

def local_counts(g, S, R):
    """count of Eisenstein primes within Euclidean distance 6 of each z in |a|,|b| <= R (z excluded)."""
    n = 2 * R + 1
    out = np.zeros((n, n), dtype=np.int32)
    for (x, y) in NEIGH:
        out += g[S - R + x: S + R + 1 + x, S - R + y: S + R + 1 + y]
    return out

# =============================================================================================
# statistics helpers
# =============================================================================================
def relabel(labels):
    _, inv = np.unique(labels, return_inverse=True)
    return inv

def group_demean(X, g):
    X = np.asarray(X, dtype=float)
    one = X.ndim == 1
    if one: X = X[:, None]
    G = g.max() + 1; cnt = np.bincount(g, minlength=G).astype(float)
    out = np.empty_like(X)
    for j in range(X.shape[1]):
        s = np.bincount(g, weights=X[:, j], minlength=G)
        out[:, j] = X[:, j] - (s / cnt)[g]
    return out[:, 0] if one else out

def ols_resid(y, X):
    X1 = np.column_stack([np.ones(len(y)), X])
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    return y - X1 @ beta

def r2(y, res): return 1 - res @ res / ((y - y.mean()) @ (y - y.mean()))

def poly3(x): return np.column_stack([x, x ** 2, x ** 3])

def fwl_resid(y, Xc, g):
    """residual of y after controls Xc (continuous) and group dummies g (FWL: demean within g)."""
    yd = group_demean(y, g); Xd = group_demean(Xc, g)
    return yd - np.column_stack([np.ones(len(y)), Xd]) @ np.linalg.lstsq(np.column_stack([np.ones(len(y)), Xd]), yd, rcond=None)[0]

def corr(a, b):
    a = a - a.mean(); b = b - b.mean(); d = math.sqrt((a @ a) * (b @ b))
    return float(a @ b / d) if d > 0 else float("nan")

def boot_ci(fn, n, B=400, seed=SEED):
    rng = np.random.default_rng(seed); vals = []
    for _ in range(B):
        idx = rng.integers(0, n, n); vals.append(fn(idx))
    vals = np.array(vals, dtype=float)
    return [float(np.nanpercentile(vals, 2.5)), float(np.nanpercentile(vals, 97.5))]

def strat_mean_diff(y, grp, strata):
    """mean over strata of (mean_y[grp=1] - mean_y[grp=0]) weighted by n1 in stratum; strata lacking a group are skipped."""
    tot = 0.0; w = 0.0
    for s in np.unique(strata):
        m = strata == s; y1 = y[m & (grp == 1)]; y0 = y[m & (grp == 0)]
        if len(y1) and len(y0): tot += len(y1) * (y1.mean() - y0.mean()); w += len(y1)
    return tot / w if w else float("nan")

def chi2_table(fate, grp):
    """Pearson chi-square of the fate x grp table and Cramer's V."""
    F = fate.max() + 1
    t = np.zeros((F, 2))
    np.add.at(t, (fate, grp), 1)
    rs = t.sum(1, keepdims=True); cs = t.sum(0, keepdims=True); n = t.sum()
    E = rs @ cs / n; ok = E > 0
    chi = float(((t - E)[ok] ** 2 / E[ok]).sum())
    return chi, math.sqrt(chi / (n * (min(t.shape) - 1)))

def perm_within(labels, strata, rng):
    out = labels.copy()
    for s in np.unique(strata):
        idx = np.where(strata == s)[0]
        out[idx] = labels[rng.permutation(idx)]
    return out

def eta2(x, fate):
    g = relabel(fate); mu = np.bincount(g, weights=x) / np.bincount(g)
    ssb = (np.bincount(g) * (mu - x.mean()) ** 2).sum(); sst = ((x - x.mean()) ** 2).sum()
    return float(ssb / sst) if sst > 0 else float("nan")

# =============================================================================================
# orbit sweeps
# =============================================================================================
def sweep_T(step, cyc, R):
    """Family-A style: T = steps to the given cycle; PK = max norm along the way (incl. cycle)."""
    T = {w: 0 for w in cyc}; PK = {w: norm(w) for w in cyc}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in T: continue
            path = []; z = z0
            while z not in T:
                path.append(z); z = step(z)
                if len(path) > 10 ** 6: raise RuntimeError("no convergence from %s" % (z0,))
            t = T[z]; pk = PK[z]
            for w in reversed(path):
                t += 1; pk = max(pk, norm(w)); T[w] = t; PK[w] = pk
    return T, PK

def sweep_fate(step, R, cap=10 ** 15, maxlen=20000):
    """fate id per point (-1 = divergent), landing time (steps to first cycle point), cycles dict."""
    fate = {}; land = {}; cycles = {}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0
            while True:
                if z in fate: res = fate[z]; t = land[z]; break
                if z in seen:
                    j = seen[z]; res = cycles.setdefault(canonical(path[j:]), len(cycles))
                    for w in path[j:]: fate[w] = res; land[w] = 0
                    path = path[:j]; t = 0; break
                if norm(z) > cap or len(path) > maxlen: res = -1; t = float("nan"); break
                seen[z] = len(path); path.append(z); z = step(z)
            for w in reversed(path):
                t = t + 1; fate[w] = res; land[w] = t
    return fate, land, cycles

def unit_class(cyc):
    return min(canonical([mul(u, z) for z in cyc]) for u in UNITS)

# =============================================================================================
# per-point table
# =============================================================================================
def build_table(R, ar, g, S, with_conj, extra_label_fn=None):
    lc = local_counts(g, S, R)
    rows = {}
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0): continue
            zr = sym_rep(z, with_conj)
            if zr in rows: rows[zr]["mult"] += 1; continue
            Nz = norm(z); om, Om, omN, lpf = ar.factor(z, Nz)
            rows[zr] = dict(z=z, zr=zr, N=Nz, isprime=int(ar.is_prime(z, Nz)), omega=om, Omega=Om, omega_N=omN,
                            lpf=math.log(lpf) / math.log(Nz) if Nz > 1 else 1.0, lc=int(lc[a + R, b + R]),
                            lc_full=int(lc[a + R, b + R]), mult=1)
    return rows, lc

def cols(rows, key, dtype=float):
    return np.array([r[key] for r in rows], dtype=dtype)

def norm_bins(logN, nb):
    edges = np.quantile(logN, np.linspace(0, 1, nb + 1)); edges[-1] += 1e-9
    return np.clip(np.searchsorted(edges, logN, side="right") - 1, 0, nb - 1)

# =============================================================================================
# generic analysis given a table
# =============================================================================================
def analyse_outcome(name, rows, y, controls_label, control_name, extra_strata_label, extra_strata_name,
                    cop_mask, cop6_mask, res, B=400):
    """rows: list of dicts (one per symmetry class); y: outcome; controls_label: residue labels (ints)."""
    n = len(rows); logN = np.log(cols(rows, "N"))
    isprime = cols(rows, "isprime"); omega = cols(rows, "omega"); Omega = cols(rows, "Omega")
    omN = cols(rows, "omega_N"); lpf = cols(rows, "lpf"); lc = cols(rows, "lc")
    nb = norm_bins(logN, 30)
    lc_excess = group_demean(lc, nb)                         # local count minus mean at similar norm
    out = {}
    X0 = poly3(logN)
    # (i) nested models
    r0 = ols_resid(y, X0); R2_0 = r2(y, r0)
    g = relabel(controls_label)
    r1 = fwl_resid(y, X0, g); R2_1 = r2(y, r1)
    F = np.column_stack([isprime, omega, Omega, lc_excess, lpf])
    F1 = group_demean(F, g) ; F1 = F1 - np.column_stack([np.ones(n), group_demean(X0, g)]) @ np.linalg.lstsq(np.column_stack([np.ones(n), group_demean(X0, g)]), F1, rcond=None)[0]
    r2_ = ols_resid(r1, F1); R2_2 = 1 - r2_ @ r2_ / ((y - y.mean()) @ (y - y.mean()))
    k1 = 3 + g.max(); k2 = k1 + F.shape[1]
    adj = lambda R, k: 1 - (1 - R) * (n - 1) / (n - k - 1)
    out["n_classes"] = int(n); out["n_points"] = int(cols(rows, "mult").sum())
    out["R2"] = dict(norm_only=R2_0, plus_residues=R2_1, plus_factorisation=R2_2,
                     adj_norm_only=adj(R2_0, 3), adj_plus_residues=adj(R2_1, k1), adj_plus_factorisation=adj(R2_2, k2),
                     n_residue_classes=int(g.max() + 1), gain_residues=R2_1 - R2_0, gain_factorisation=R2_2 - R2_1)
    # permutation null for the factorisation gain (Freedman-Lane: permute the residualised F rows)
    rng = np.random.default_rng(SEED); gains = []
    for _ in range(200):
        Fp = F1[rng.permutation(n)]; rp = ols_resid(r1, Fp); gains.append(R2_1 - (1 - rp @ rp / ((y - y.mean()) @ (y - y.mean()))))
    gains = -np.array(gains)
    out["R2"]["gain_factorisation_perm_null_95pct"] = float(np.percentile(gains, 95))
    out["R2"]["gain_factorisation_perm_p"] = float((gains >= R2_2 - R2_1).mean())
    log("  [%s] n classes %d (points %d); R2: norm %.4f -> +%s(%d) %.4f -> +factorisation %.4f  (gain %.5f; perm 95%% %.5f, p=%.2f)"
        % (name, n, out["n_points"], R2_0, control_name, g.max() + 1, R2_1, R2_2, R2_2 - R2_1, out["R2"]["gain_factorisation_perm_null_95pct"], out["R2"]["gain_factorisation_perm_p"]))
    # partial correlations with bootstrap CI
    pc = {}
    names = ["isprime", "omega", "Omega", "lc_excess", "lpf"]
    for j, nm in enumerate(names):
        r_hat = corr(r1, F1[:, j])
        ci = boot_ci(lambda idx: corr(r1[idx], F1[idx, j]), n, B=B, seed=SEED + j)
        pc[nm] = dict(r=r_hat, ci=ci, z=r_hat * math.sqrt(n))
        log("     partial corr(%-9s, resid) = %+.4f  95%% CI [%+.4f, %+.4f]   (z = %+.2f)" % (nm, r_hat, ci[0], ci[1], r_hat * math.sqrt(n)))
    # also omega_N (approximation) for reference
    oN = group_demean(omN, g); oN = oN - np.column_stack([np.ones(n), group_demean(X0, g)]) @ np.linalg.lstsq(np.column_stack([np.ones(n), group_demean(X0, g)]), oN, rcond=None)[0]
    pc["omega_N"] = dict(r=corr(r1, oN), ci=boot_ci(lambda idx: corr(r1[idx], oN[idx]), n, B=B, seed=SEED + 9))
    out["partial_corr"] = pc
    # primes only: is an "isolated" / "crowded" prime weirder?  residual vs local excess among primes
    ip = isprime == 1
    pc["lc_excess_primes_only"] = dict(n=int(ip.sum()), r=corr(r1[ip], F1[ip, 3]),
                                       ci=boot_ci(lambda idx: corr(r1[ip][idx], F1[ip, 3][idx]), int(ip.sum()), B=B, seed=SEED + 13))
    log("     primes only (n %d): corr(resid, local excess) = %+.4f  CI [%+.4f, %+.4f]" % (ip.sum(), pc["lc_excess_primes_only"]["r"], *pc["lc_excess_primes_only"]["ci"]))
    # mean residual difference primes - composites (in outcome units)
    m = cop_mask
    d = lambda idx: (r1[idx][isprime[idx] == 1].mean() - r1[idx][(isprime[idx] == 0) & m[idx]].mean())
    out["resid_diff_prime_minus_composite"] = dict(value=float(d(np.arange(n))), ci=boot_ci(d, n, B=B, seed=SEED + 11), sd_resid=float(r1.std()))
    log("     primes - composites (coprime) residual difference = %+.3f  CI [%+.3f, %+.3f]  (resid sd %.3f)" %
        (out["resid_diff_prime_minus_composite"]["value"], *out["resid_diff_prime_minus_composite"]["ci"], r1.std()))

    # (ii) matched comparison by norm bins: primes vs composites coprime to rule prime(s)
    def matched(mask_c, label, strata):
        sel = (isprime == 1) | mask_c
        yy = y[sel]; gg = isprime[sel].astype(int); ss = strata[sel]
        per_bin = []
        for s in np.unique(ss):
            mm = ss == s; y1 = yy[mm & (gg == 1)]; y0 = yy[mm & (gg == 0)]
            if len(y1) >= 5 and len(y0) >= 5:
                ks = stats.ks_2samp(y1, y0)
                per_bin.append(dict(stratum=int(s), n_prime=int(len(y1)), n_comp=int(len(y0)), mean_prime=float(y1.mean()), mean_comp=float(y0.mean()),
                                    diff=float(y1.mean() - y0.mean()), KS_D=float(ks.statistic), KS_p=float(ks.pvalue)))
        sd = strat_mean_diff(yy, gg, ss)
        ci = boot_ci(lambda idx: strat_mean_diff(yy[idx], gg[idx], ss[idx]), len(yy), B=B, seed=SEED + 21)
        # pooled KS on within-stratum-demeaned outcome
        yd = group_demean(yy, relabel(ss)); ks = stats.ks_2samp(yd[gg == 1], yd[gg == 0])
        rec = dict(label=label, n_prime=int((gg == 1).sum()), n_comp=int((gg == 0).sum()), strat_mean_diff=float(sd), ci=ci,
                   pooled_KS_D=float(ks.statistic), pooled_KS_p=float(ks.pvalue), per_bin=per_bin)
        log("     matched [%s]: n_p %d n_c %d  stratified mean diff %+.3f CI [%+.3f, %+.3f]; pooled KS D %.4f p %.3f; per-bin KS p min %.3f (of %d bins)"
            % (label, rec["n_prime"], rec["n_comp"], sd, ci[0], ci[1], ks.statistic, ks.pvalue, min([b["KS_p"] for b in per_bin] or [float("nan")]), len(per_bin)))
        return rec
    nb12 = norm_bins(logN, 12)
    out["matched"] = [matched(cop_mask & (isprime == 0), "composites coprime to rule prime(s), 12 norm bins", nb12),
                      matched(cop6_mask & (isprime == 0), "composites coprime to rule prime(s) and to 6, 12 norm bins", nb12)]
    if extra_strata_label is not None:
        combo = relabel(np.array(["%d_%d" % (a_, b_) for a_, b_ in zip(nb12, relabel(extra_strata_label))]))
        out["matched"].append(matched(cop_mask & (isprime == 0), "composites coprime, strata = 12 norm bins x %s" % extra_strata_name, combo))

    # (iii) residual vs local prime excess, residualised on the same controls
    lcr = F1[:, 3]
    dec = norm_bins(lcr, 10)
    out["local_excess"] = dict(partial_corr=pc["lc_excess"], decile_mean_resid=[float(r1[dec == k].mean()) for k in range(10)],
                               decile_se=[float(r1[dec == k].std() / math.sqrt((dec == k).sum())) for k in range(10)],
                               decile_mean_excess=[float(lcr[dec == k].mean()) for k in range(10)],
                               raw_count_mean=float(lc.mean()), raw_count_sd=float(lc.std()),
                               theory_mean=float(np.mean(3 * math.sqrt(3) / math.pi * len(NEIGH) / np.maximum(logN, 1.0))))
    log("     local prime count: mean %.2f sd %.2f over %d neighbours (crude theory 1.654*%d/log N -> %.2f)" % (lc.mean(), lc.std(), len(NEIGH), len(NEIGH), out["local_excess"]["theory_mean"]))
    res[name] = out
    return r1, F1, lc_excess, nb

def block_analysis(name, R, resid_grid, g, S, sector_deg, res, target=60, nang=2):
    """Polar blocks (equal-area annuli x angle bins) inside the fundamental sector 0 <= arg < sector_deg of the
    inscribed disc N <= 3R^2/4, so every symmetry class contributes to exactly one block and blocks are independent
    samples.  Per block: mean residual outcome and prime excess = sum(isprime - empirical prime fraction at that norm).
    For comparison the naive 15x15 (a,b)-grid blocks are also reported sector by sector; they are NOT symmetric
    images of each other, so their spread shows the noise level of a ~25-block estimate."""
    n = 2 * R + 1
    A, Bv = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing="ij")
    Nz = (A * A - A * Bv + Bv * Bv).astype(float)
    ang = np.degrees(np.arctan2(Bv * math.sqrt(3) / 2, A - Bv / 2)) % 360
    pg = g[S - R: S + R + 1, S - R: S + R + 1].astype(float)
    Nmax = math.floor(3 * R * R / 4)
    disc = (Nz <= Nmax) & (Nz > 0)
    lN = np.log(Nz[disc]); nb = norm_bins(lN, 60)
    frac = np.zeros_like(Nz); frac[disc] = (np.bincount(nb, weights=pg[disc]) / np.bincount(nb))[nb]
    sel = disc & (ang >= 0) & (ang < sector_deg) & ~np.isnan(resid_grid)
    dN = target / ((sector_deg / 360.0) * 2 * math.pi / math.sqrt(3) / nang)     # lattice density 2/sqrt3 per unit area
    ann = np.floor(Nz / dN).astype(int); ai = np.minimum((ang // (sector_deg / nang)).astype(int), nang - 1)
    lab = relabel((ann * nang + ai)[sel])
    cnt = np.bincount(lab); mr = np.bincount(lab, weights=resid_grid[sel]) / cnt
    pe = np.bincount(lab, weights=(pg - frac)[sel]); npr = np.bincount(lab, weights=pg[sel])
    keep = cnt >= 0.5 * target
    mr, pe, npr, cnt = mr[keep], pe[keep], npr[keep], cnt[keep]
    nbk = len(mr)
    r_hat = corr(mr, pe); rho = float(stats.spearmanr(mr, pe).statistic)
    ci = boot_ci(lambda idx: corr(mr[idx], pe[idx]), nbk, B=2000, seed=SEED + 31)
    rng = np.random.default_rng(SEED + 33); null = np.array([corr(mr, pe[rng.permutation(nbk)]) for _ in range(4000)])
    p_perm = float((np.abs(null) >= abs(r_hat)).mean())
    zpe = pe / np.sqrt(np.maximum(npr - pe, 1)); r_z = corr(mr, zpe)          # excess as a per-block z-score
    # naive (a,b)-grid blocks, per 30-degree sector of block centres
    block = 15; sec = {}; valid = ~np.isnan(resid_grid)
    for i0 in range(0, n - block + 1, block):
        for j0 in range(0, n - block + 1, block):
            sl = (slice(i0, i0 + block), slice(j0, j0 + block)); v = valid[sl]
            if v.sum() < block * block * 0.8: continue
            ca, cb = i0 + block / 2 - R, j0 + block / 2 - R
            a_ = math.degrees(math.atan2(cb * math.sqrt(3) / 2, ca - cb / 2)) % 360
            sec.setdefault(int(a_ // 30), []).append((float(resid_grid[sl][v].mean()), float((pg[sl] - frac[sl])[v].sum())))
    grid_sector_corr = {str(k): corr(np.array([x for x, _ in v]), np.array([y for _, y in v])) for k, v in sorted(sec.items()) if len(v) >= 8}
    allv = [t for v in sec.values() for t in v]
    grid_all = corr(np.array([x for x, _ in allv]), np.array([y for _, y in allv]))
    res[name]["blocks"] = dict(kind="polar blocks in fundamental sector", sector_deg=sector_deg, target_points=target, n_blocks=int(nbk),
                               mean_points=float(cnt.mean()), pearson=r_hat, ci=ci, spearman=rho, perm_p_two_sided=p_perm,
                               pearson_vs_zscored_excess=r_z, prime_excess_sd=float(pe.std()), mean_resid_sd=float(mr.std()),
                               grid15_all_blocks_corr=grid_all, grid15_n_blocks=len(allv), grid15_per_sector_corr=grid_sector_corr)
    log("     polar blocks (%d deg sector, ~%d pts): n %d, corr(mean resid, prime excess) = %+.3f CI [%+.3f, %+.3f], Spearman %+.3f, perm p %.3f; vs z-scored excess %+.3f"
        % (sector_deg, target, nbk, r_hat, ci[0], ci[1], rho, p_perm, r_z))
    log("     naive 15x15 (a,b) blocks: all %d blocks corr %+.3f; per 30-deg sector: %s"
        % (len(allv), grid_all, " ".join("%s:%+.2f" % (k, v) for k, v in grid_sector_corr.items())))
    return dict(mr=mr, pe=pe)

# =============================================================================================
# R1: Family A mod 3
# =============================================================================================
def run_R1(R=150, tag="R1", B=400, make_fig=True):
    t0 = time.time()
    log("\n================ %s: Family A (mod 3, mu = 2, rho = 1), window |a|,|b| <= %d ================" % (tag, R))
    step = make_rule_A((2, 0), (1, 0))
    z = (1, 0); cyc = [z]
    while True:
        z = step(z)
        if z == (1, 0): break
        cyc.append(z)
    assert len(cyc) == 18
    T, PK = sweep_T(step, cyc, R)
    pad = 13; maxN = 3 * (R + pad) ** 2 + 10
    ar = EisArith(maxN)
    g, S = prime_grid(R, pad, ar)
    rows_d, lc = build_table(R, ar, g, S, with_conj=True)
    rows = list(rows_d.values())
    # symmetry check: T and PK equal across all 12 images that lie in the window
    bad = 0
    for r in rows[:3000]:
        z = r["z"]; imgs = [mul(u, z) for u in UNITS] + [mul(u, conj(z)) for u in UNITS]
        for w in imgs:
            if abs(w[0]) <= R and abs(w[1]) <= R and (T[w] != T[z] or PK[w] != PK[z]): bad += 1
    assert bad == 0, "symmetry violated %d" % bad
    for r in rows:
        r["T"] = T[r["z"]]; r["excursion"] = math.log(PK[r["z"]] / r["N"]) if r["N"] > 0 else 0.0
        a, b = r["zr"]
        r["c3"] = (a % 3) * 3 + b % 3; r["c9"] = (a % 9) * 9 + b % 9; r["c27"] = (a % 27) * 27 + b % 27
        r["cop3"] = (a + b) % 3 != 0; r["cop6"] = r["cop3"] and not (a % 2 == 0 and b % 2 == 0)
    log("  sweep + table: %.1fs; %d points -> %d symmetry classes; T range %d..%d; primes %d (%.1f%%); max excursion norm %.3g"
        % (time.time() - t0, sum(r["mult"] for r in rows), len(rows), min(r["T"] for r in rows), max(r["T"] for r in rows),
           sum(r["isprime"] for r in rows), 100 * np.mean([r["isprime"] for r in rows]), max(PK[r["z"]] for r in rows)))
    # omega exact vs omega_N
    om = cols(rows, "omega"); omN = cols(rows, "omega_N")
    log("  omega exact vs omega_N (distinct rational primes of N): equal in %.1f%% of classes; mean %.3f vs %.3f" % (100 * np.mean(om == omN), om.mean(), omN.mean()))
    res = {}
    y = cols(rows, "T"); cop = cols(rows, "cop3", bool); cop6 = cols(rows, "cop6", bool)
    c27 = cols(rows, "c27", int); c9 = cols(rows, "c9", int)
    # positive control: residue classes mod 3, 9, 27 nested
    logN = np.log(cols(rows, "N")); X0 = poly3(logN)
    r0 = ols_resid(y, X0)
    pos = dict(norm_only=r2(y, r0))
    for nm, lab in (("mod3", cols(rows, "c3", int)), ("mod9", c9), ("mod27", c27)):
        pos[nm] = r2(y, fwl_resid(y, X0, relabel(lab)))
    log("  positive control R2 of T: norm %.4f, +mod3 %.4f, +mod9 %.4f, +mod27 %.4f" % (pos["norm_only"], pos["mod3"], pos["mod9"], pos["mod27"]))
    r1, F1, lc_excess, nb = analyse_outcome("T", rows, y, c27, "mod27", c9, "z mod 9", cop, cop6, res, B=B)
    res["T"]["positive_control_R2"] = pos
    # robustness: drop tiny norms (N < 100) where poly3(log N) is a poor size control
    big = [r for r in rows if r["N"] >= 100]
    analyse_outcome("T_Nge100", big, cols(big, "T"), cols(big, "c27", int), "mod27", cols(big, "c9", int), "z mod 9",
                    cols(big, "cop3", bool), cols(big, "cop6", bool), res, B=B)
    # excursion log(max norm / N) is DEGENERATE for this rule: the max is attained at the first step (2z+u, then a forced
    # pi^2 division), so it equals ~log 4 or 0 by z mod 3 plus an O(1/sqrt N) geometric term; reported for completeness only
    y2 = cols(rows, "excursion")
    analyse_outcome("excursion_DEGENERATE", rows, y2, c27, "mod27", c9, "z mod 9", cop, cop6, res, B=B)
    res["excursion_DEGENERATE"]["note"] = ("max norm is attained at the first step for mu=2; outcome is a function of z mod 3 "
                                           "plus an O(N^-1/2) geometric term; not a Collatz-behaviour outcome")
    # block analysis on the full grid: residual of T after poly3(logN) + mod27 fitted on the full window
    n = 2 * R + 1
    allz = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0)]
    yall = np.array([T[z] for z in allz], float); lNall = np.log(np.array([norm(z) for z in allz], float))
    lab = relabel(np.array([(z[0] % 27) * 27 + z[1] % 27 for z in allz]))
    rall = fwl_resid(yall, poly3(lNall), lab)
    grid = np.full((n, n), np.nan)
    for (a, b), v in zip(allz, rall): grid[a + R, b + R] = v
    recs = block_analysis("T", R, grid, g, S, 30, res, target=60, nang=2)
    RESULTS[tag] = dict(rule="family A mod 3, mu=2, rho=1", R=R, seconds=time.time() - t0, outcomes=res)
    if make_fig:
        fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
        isp = cols(rows, "isprime") == 1
        rng = np.random.default_rng(1); jit = rng.uniform(-0.3, 0.3, len(y))
        ax[0].scatter(logN[~isp & cop], y[~isp & cop] + jit[~isp & cop], s=3, c="0.6", alpha=0.35, label="composite, coprime to 3")
        ax[0].scatter(logN[isp], y[isp] + jit[isp], s=4, c="C3", alpha=0.6, label="Eisenstein prime")
        for mk, col, lab_ in ((~isp & cop, "k", "composite bin mean"), (isp, "C3", "prime bin mean")):
            bm = [y[mk & (nb == k)].mean() for k in range(30) if (mk & (nb == k)).sum() > 5]; bx = [logN[mk & (nb == k)].mean() for k in range(30) if (mk & (nb == k)).sum() > 5]
            ax[0].plot(bx, bm, "-" if col == "k" else "--", color=col, lw=1.3, label=lab_)
        ax[0].set_xlabel("log N(z)"); ax[0].set_ylabel("T(z) = steps to the 18-cycle"); ax[0].legend(fontsize=8); ax[0].set_title("%s: T vs norm, primes vs composites" % tag)
        lcr = F1[:, 3]; dec = norm_bins(lcr, 10)
        ax[1].scatter(lcr, r1, s=3, c="0.7", alpha=0.3)
        ax[1].errorbar([lcr[dec == k].mean() for k in range(10)], [r1[dec == k].mean() for k in range(10)],
                       yerr=[r1[dec == k].std() / math.sqrt((dec == k).sum()) for k in range(10)], fmt="o-", color="C0", label="decile means ± se")
        ax[1].axhline(0, color="gray", lw=0.6); ax[1].set_xlabel("local Eisenstein-prime excess (r ≤ 6), residualised on norm + z mod 27")
        ax[1].set_ylabel("T residual after poly3(log N) + z mod 27"); ax[1].legend(fontsize=8)
        ax[1].set_title("partial corr %+.3f  CI [%+.3f, %+.3f]" % (res["T"]["partial_corr"]["lc_excess"]["r"], *res["T"]["partial_corr"]["lc_excess"]["ci"]))
        mr, pe = recs["mr"], recs["pe"]
        ax[2].scatter(pe, mr, s=16, c="C2", label="polar blocks, 30° fundamental sector")
        ax[2].axhline(0, color="gray", lw=0.6); ax[2].axvline(0, color="gray", lw=0.6)
        ax[2].set_xlabel("block prime excess (observed − expected at that norm)"); ax[2].set_ylabel("block mean T residual")
        ax[2].legend(fontsize=8)
        ax[2].set_title("blocks (n=%d): corr %+.3f CI [%+.3f, %+.3f], perm p %.2f" % (res["T"]["blocks"]["n_blocks"], res["T"]["blocks"]["pearson"],
                                                                                    *res["T"]["blocks"]["ci"], res["T"]["blocks"]["perm_p_two_sided"]))
        plt.tight_layout(); fn = os.path.join(OUT, "hex_factorisation_fate_%s.png" % tag); plt.savefig(fn, dpi=130); plt.close(fig); log("  wrote", fn)
    return rows

# =============================================================================================
# R2 / R3: modulus rules with several cycles
# =============================================================================================
def run_modulus(tag, prime, mu, R=60, B=400):
    t0 = time.time()
    M = Modulus(prime.name, [prime]); step = make_rule_M(M, mu)
    log("\n================ %s: modulus %s (N=%d), mu = %s (N(mu)=%d, threshold %.1f), window |a|,|b| <= %d ================"
        % (tag, prime.name, prime.N, mu, norm(mu), M.pred, R))
    fate, land, cycles = sweep_fate(step, R)
    cls_of = {}; classes = {}
    for cyc, cid in cycles.items():
        uc = unit_class(cyc); cls_of[cid] = classes.setdefault(uc, len(classes))
    cls_of[-1] = -1
    pad = 13; maxN = 3 * (R + pad) ** 2 + 10
    ar = EisArith(maxN); g, S = prime_grid(R, pad, ar)
    rows_d, lc = build_table(R, ar, g, S, with_conj=False)
    rows = list(rows_d.values())
    # symmetry check (units only)
    bad = 0
    for r in rows:
        z = r["z"]
        for u in UNITS:
            w = mul(u, z)
            if abs(w[0]) <= R and abs(w[1]) <= R and (cls_of[fate[w]] != cls_of[fate[z]] or not (land[w] == land[z] or (math.isnan(land[w]) and math.isnan(land[z])))): bad += 1
    assert bad == 0, "unit symmetry violated %d" % bad
    Np = prime.N
    kick_cache = {}
    def kick_class(z):
        """first two kicks (determined by z mod p^2)."""
        ks = []
        for _ in range(2):
            if prime.divides(z): ks.append(("d",)); z = prime.div(z)
            else:
                w = step(z); ks.append((w[0] - mu[0] * z[0] + mu[1] * z[1], w[1] - mu[0] * z[1] - mu[1] * z[0] + mu[1] * z[1])); z = w
        return str(ks)
    for r in rows:
        z = r["z"]; r["fate"] = cls_of[fate[z]]; r["fate_raw"] = fate[z]; r["land"] = land[z]
        a, b = r["zr"]; r["cp"] = (a % Np) * Np + b % Np; r["copP"] = not prime.divides(z)
        r["cop6"] = r["copP"] and not (a % 2 == 0 and b % 2 == 0) and (a + b) % 3 != 0
        r["kick2"] = kick_class(z)
    ndiv = sum(r["mult"] for r in rows if r["fate"] == -1)
    log("  sweep + table %.1fs: %d points -> %d unit classes; %d cycles / %d classes mod units; divergent points %d; primes %d (%.1f%%); landing time median %.0f max %.0f"
        % (time.time() - t0, sum(r["mult"] for r in rows), len(rows), len(cycles), len(classes), ndiv, sum(r["isprime"] for r in rows), 100 * np.mean([r["isprime"] for r in rows]),
           np.nanmedian([r["land"] for r in rows]), np.nanmax([r["land"] for r in rows])))
    res = {}
    conv = [r for r in rows if r["fate"] != -1]
    y = cols(conv, "land"); cp = cols(conv, "cp", int); cop = cols(conv, "copP", bool); cop6 = cols(conv, "cop6", bool)
    k2 = relabel(np.array([r["kick2"] for r in conv]))
    logN = np.log(cols(conv, "N")); X0 = poly3(logN)
    pos = dict(norm_only=r2(y, ols_resid(y, X0)), plus_modp=r2(y, fwl_resid(y, X0, relabel(cp))), plus_kick2=r2(y, fwl_resid(y, X0, k2)),
               n_modp_classes=int(relabel(cp).max() + 1), n_kick2_classes=int(k2.max() + 1))
    log("  positive control R2 of landing time: norm %.4f, +z mod p (%d cls) %.4f, +first-two-kick class (%d cls) %.4f" % (pos["norm_only"], pos["n_modp_classes"], pos["plus_modp"], pos["n_kick2_classes"], pos["plus_kick2"]))
    r1, F1, lc_excess, nb = analyse_outcome("landing_time", conv, y, cp, "mod p", k2, "first-two-kick class", cop, cop6, res, B=B)
    res["landing_time"]["positive_control_R2"] = pos
    # (v) fate x isprime permutation tests, among points coprime to p (primes are never divisible by p)
    sel = np.array([r["copP"] for r in rows], bool)
    fr = cols(rows, "fate", int)[sel]; isp = cols(rows, "isprime", int)[sel]; cpr = relabel(cols(rows, "cp", int)[sel])
    lNr = np.log(cols(rows, "N")[sel]); nbr = norm_bins(lNr, 10)
    omr = cols(rows, "omega")[sel]; lcr = group_demean(cols(rows, "lc")[sel], norm_bins(lNr, 30))
    fr_lab = relabel(fr)
    chi_obs, V_obs = chi2_table(fr_lab, isp)
    fate_tests = dict(n=int(sel.sum()), n_fates=int(fr_lab.max() + 1), chi2=chi_obs, cramers_V=V_obs)
    rng = np.random.default_rng(SEED)
    half = (lNr > np.median(lNr)).astype(int)
    for sname, strata in (("within z mod p", cpr), ("within 10 norm bins", nbr), ("within z mod p x norm half", relabel(cpr * 2 + half)), ("unstratified", np.zeros(len(fr), int))):
        null = np.array([chi2_table(fr_lab, perm_within(isp, strata, rng))[0] for _ in range(1000)])
        e_om = eta2(omr, fr_lab); e_lc = eta2(lcr, fr_lab)
        # eta^2 nulls: permute omega / lc within strata
        null_om = np.array([eta2(perm_within(omr, strata, rng), fr_lab) for _ in range(500)])
        null_lc = np.array([eta2(perm_within(lcr, strata, rng), fr_lab) for _ in range(500)])
        fate_tests[sname] = dict(chi2_p=float((null >= chi_obs).mean()), chi2_null_mean=float(null.mean()), chi2_null_95=float(np.percentile(null, 95)),
                                 eta2_omega=e_om, eta2_omega_p=float((null_om >= e_om).mean()), eta2_omega_null_95=float(np.percentile(null_om, 95)),
                                 eta2_lc=e_lc, eta2_lc_p=float((null_lc >= e_lc).mean()), eta2_lc_null_95=float(np.percentile(null_lc, 95)))
        log("     fate x isprime chi2 = %.1f (V %.3f) vs perm null [%s] mean %.1f 95%% %.1f -> p = %.3f | eta2(omega|fate) %.4f p %.3f (95%% %.4f) | eta2(lc|fate) %.4f p %.3f (95%% %.4f)"
            % (chi_obs, V_obs, sname, null.mean(), np.percentile(null, 95), fate_tests[sname]["chi2_p"], e_om, fate_tests[sname]["eta2_omega_p"], fate_tests[sname]["eta2_omega_null_95"],
               e_lc, fate_tests[sname]["eta2_lc_p"], fate_tests[sname]["eta2_lc_null_95"]))
    # positive control for the fate test: fate x (z mod p) must be hugely non-random
    chi_pos, V_pos = chi2_table(fr_lab, (cpr % 2).astype(int))
    null_pos = np.array([chi2_table(fr_lab, rng.permutation((cpr % 2).astype(int)))[0] for _ in range(300)])
    fate_tests["positive_control_fate_x_parity_of_modp_label"] = dict(chi2=chi_pos, V=V_pos, null_95=float(np.percentile(null_pos, 95)))
    # basin shares: top fates, prime fraction in each
    top = np.argsort(-np.bincount(fr_lab))[:8]
    fate_tests["top_fates"] = [dict(fate=int(f), n=int((fr_lab == f).sum()), prime_frac=float(isp[fr_lab == f].mean())) for f in top]
    fate_tests["overall_prime_frac"] = float(isp.mean())
    res["fate"] = fate_tests
    # blocks for landing time
    n = 2 * R + 1
    allz = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and fate[(a, b)] != -1]
    yall = np.array([land[z] for z in allz], float); lNall = np.log(np.array([norm(z) for z in allz], float))
    lab = relabel(np.array([(z[0] % Np) * Np + z[1] % Np for z in allz]))
    rall = fwl_resid(yall, poly3(lNall), lab)
    grid = np.full((n, n), np.nan)
    for (a, b), v in zip(allz, rall): grid[a + R, b + R] = v
    recs = block_analysis("landing_time", R, grid, g, S, 60, res, target=60, nang=1)
    RESULTS[tag] = dict(rule="%s, mu=%s" % (prime.name, mu), N_p=prime.N, N_mu=norm(mu), threshold=M.pred, R=R, n_cycles=len(cycles), n_classes=len(classes),
                        divergent_points=ndiv, seconds=time.time() - t0, outcomes=res)
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
    isp_c = cols(conv, "isprime") == 1
    rng = np.random.default_rng(1); jit = rng.uniform(-0.3, 0.3, len(y))
    ax[0].scatter(logN[~isp_c & cop], y[~isp_c & cop] + jit[~isp_c & cop], s=4, c="0.6", alpha=0.4, label="composite, coprime to p")
    ax[0].scatter(logN[isp_c], y[isp_c] + jit[isp_c], s=5, c="C3", alpha=0.7, label="Eisenstein prime")
    ax[0].set_xlabel("log N(z)"); ax[0].set_ylabel("landing time (steps to a cycle)"); ax[0].legend(fontsize=8); ax[0].set_title("%s: landing time vs norm" % tag)
    lcr1 = F1[:, 3]; dec = norm_bins(lcr1, 10)
    ax[1].scatter(lcr1, r1, s=4, c="0.7", alpha=0.4)
    ax[1].errorbar([lcr1[dec == k].mean() for k in range(10)], [r1[dec == k].mean() for k in range(10)], yerr=[r1[dec == k].std() / math.sqrt((dec == k).sum()) for k in range(10)], fmt="o-", color="C0")
    ax[1].axhline(0, color="gray", lw=0.6); ax[1].set_xlabel("local prime excess, residualised"); ax[1].set_ylabel("landing-time residual (norm + z mod p)")
    ax[1].set_title("partial corr %+.3f CI [%+.3f, %+.3f]" % (res["landing_time"]["partial_corr"]["lc_excess"]["r"], *res["landing_time"]["partial_corr"]["lc_excess"]["ci"]))
    tf = fate_tests["top_fates"]
    ax[2].bar(range(len(tf)), [t["prime_frac"] for t in tf], color="C1"); ax[2].axhline(fate_tests["overall_prime_frac"], color="k", ls="--", label="overall prime fraction")
    ax[2].set_xticks(range(len(tf))); ax[2].set_xticklabels(["cls %d\nn=%d" % (t["fate"], t["n"]) for t in tf], fontsize=7)
    ax[2].set_ylabel("prime fraction in basin (coprime-to-p points)"); ax[2].legend(fontsize=8)
    ax[2].set_title("fate × isprime: perm p = %.3f (within z mod p)" % fate_tests["within z mod p"]["chi2_p"])
    plt.tight_layout(); fn = os.path.join(OUT, "hex_factorisation_fate_%s.png" % tag); plt.savefig(fn, dpi=130); plt.close(fig); log("  wrote", fn)

if __name__ == "__main__":
    which = sys.argv[1:] or ["R1", "R1big", "R2", "R3"]
    if "R1" in which: run_R1(R=150, tag="R1")
    if "R1big" in which: run_R1(R=400, tag="R1_R400", B=200, make_fig=False)
    if "R2" in which: run_modulus("R2", Prime("p31", (6, 1)), conj((6, 1)), R=60)
    if "R3" in which: run_modulus("R3", Prime("p13", (4, 1)), (4, 0), R=60)
    fn = os.path.join(OUT, "hex_factorisation_fate_results.json")
    old = {}
    if os.path.exists(fn):
        try: old = json.load(open(fn))
        except Exception: old = {}
    old.update(RESULTS)
    json.dump(old, open(fn, "w"), indent=1, default=float)
    log("\nwrote", fn)
