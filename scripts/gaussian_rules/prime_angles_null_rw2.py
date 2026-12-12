"""prime_angles_null_rw2.py -- follow-up to section (e) of prime_angles_null.py (Rudnick-Waxman sector variance).

Two things the first pass left open:
  1. The Cramer null CR on the lam-sieved pool rises ABOVE Poisson at small sectors (ratio 1.22 at beta = 1) because the pool
     contains non-primitive multiples d (a, b) at exactly the angle of (a, b) (8.2% of the points; two of them selected
     together = a coincident pair).  Primes are primitive, so the small-sector comparison needs a null without coincident
     angles: CRp (Cramer on the primitive pool, q recomputed) and CR-dedup (CR with exact duplicate angles removed).
  2. The small-sector (saturation) level of the primes is below the Poisson value 1 by an amount that scales like a
     constant / log x (0.784 / 0.808 / 0.843 at x = 1e5 / 4e5 / 4e6).  Two candidate readings:
       (i) the Bernoulli finite-density level of a random subset of the lattice: Var/mean -> 1 - qbar_2 with
           qbar_2 = sum q^2 / sum q over the pool (depends on the sieve level: lam-only, {lam,3}, primitive);
       (ii) the Delta_Phi / (C_Phi log X) lower-order term of Chen-Kim-Lichtman-Miller-Shubina-Sweitzer-Waxman-Winsor-Yang
            (arXiv 1901.07386, Conjecture 1.2, lambda = log K / log X > 1/2), derived from the Ratios Conjecture for the
            smoothed Lambda-weighted count.
     Here: the ratio curves vs lambda = log K / log x (their parametrisation; beta = log K / log N = lambda log x / log N)
     for the primes at x = 1e5, 4e5, 4e6, the nulls CR / CR-dedup / CRp / iid at 4e6, the hex primes and hex CR-dedup,
     the Bernoulli levels per pool, and the deficits (1 - ratio) log x in the saturation regime and (2 lambda - ratio) log x
     at lambda = 0.3 in the rigidity regime, for the three x.
Outputs: prime_angles_null_rw2.log / .json / .png.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/prime_angles_null_rw2.py
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

X4 = 4000000; XL = int(X4 * 1.02) + 100; R_RW = 30
rng = np.random.default_rng(20261003 + 44)
LOG = []; t0 = time.time(); OUT = {}
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#4a3aa7", "#008300", "#e34948"]


def say(s=""):
    print(s, flush=True); LOG.append(s)


def band(x, q=(5, 95)): return [float(v) for v in np.percentile(x, q)]


def rw_var(u, K):
    n = len(u); w = 1.0 / K; lo = (u - w / 2) % 1.0; hi = (u + w / 2) % 1.0
    pts = np.concatenate([lo, hi]); vals = np.concatenate([np.ones(n), -np.ones(n)]); o = np.argsort(pts, kind="stable"); pts = pts[o]; vals = vals[o]
    counts = int(np.sum(lo > hi)) + np.cumsum(vals); lengths = np.diff(np.append(pts, pts[0] + 1.0)); mean = n * w
    return float(np.sum((counts - mean) ** 2 * lengths))


def rw_curve_lambda(u, x, lams):
    n = len(u); return np.array([rw_var(u, K) / (n / K) for K in [max(2, int(round(x ** l))) for l in lams]])


LAMS = np.round(np.arange(0.10, 1.001, 0.05), 2)
P4, T4, A4, B4 = load_angles(X4); N4 = len(P4); N5 = int(np.searchsorted(P4, 400000, "right")); N6 = int(np.searchsorted(P4, 100000, "right"))
U4 = 2.0 * np.arctan2(B4.astype(float), A4.astype(float)) / math.pi
# lattice pool
As, Bs = [], []
for a in range(2, math.isqrt(XL) + 1):
    b = np.arange(1, a, dtype=np.int64); n = a * a + b * b; ok = (n <= XL) & ((a + b) % 2 == 1)
    if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
LA = np.concatenate(As); LB = np.concatenate(Bs); LN = LA * LA + LB * LB; o = np.argsort(LN, kind="stable"); LA, LB, LN = LA[o], LB[o], LN[o]
LU = 2.0 * np.arctan2(LB.astype(float), LA.astype(float)) / math.pi
pools = {"CR": np.ones(len(LN), bool), "CR3": ~((LA % 3 == 0) & (LB % 3 == 0)), "CRp": np.gcd(LA, LB) == 1}


def qfun(mask, X, Pr):
    idx0 = np.nonzero(mask & (LN <= X))[0]; SN_ = LN[idx0]
    hq = np.maximum(200.0, 0.05 * SN_); lo_n = np.maximum(SN_ - hq, 5.0); hi_n = np.minimum(SN_ + hq, float(X))
    npr = np.searchsorted(Pr, hi_n, "right") - np.searchsorted(Pr, lo_n, "left"); nS = np.searchsorted(SN_, hi_n, "right") - np.searchsorted(SN_, lo_n, "left")
    return idx0, np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))


say("Bernoulli finite-density level of the lattice nulls: 1 - qbar_2, qbar_2 = sum q^2 / sum q over the pool <= x  (and qbar_2 log x)")
E = {"lams": LAMS.tolist(), "bernoulli": {}}
for X, n in ((100000, N6), (400000, N5), (X4, N4)):
    row = {}
    for k, m in pools.items():
        idx0, Q = qfun(m, X, P4[:n]); q2 = float(np.sum(Q * Q) / np.sum(Q)); row[k] = dict(qbar2=q2, level=1 - q2, qbar2_logx=q2 * math.log(X))
    E["bernoulli"][X] = row
    say("  x = %7d: " % X + " ; ".join("%s 1 - qbar_2 = %.3f (qbar_2 log x = %.2f)" % (k, v["level"], v["qbar2_logx"]) for k, v in row.items()))
# curves vs lambda
say("\nVar(N_K)/(N/K) vs lambda = log K / log x (Chen et al. parametrisation); RW Conj. 1.2 line in this variable: min(1, 2 lambda log x / log N)")
for label, n, X in (("1e5", N6, 100000), ("4e5", N5, 400000), ("4e6", N4, X4)):
    u = np.concatenate([U4[:n], 1 - U4[:n]]); E["primes_" + label] = dict(N=2 * n, x=X, ratio=rw_curve_lambda(u, X, LAMS).tolist(), conj=np.minimum(1, 2 * LAMS * math.log(X) / math.log(2 * n)).tolist())


def null_curves(mask, X, n, R, dedup=False):
    idx0, Q = qfun(mask, X, P4[:n]); SU = LU[idx0]; out = []; nn = []
    for r in range(R):
        idx = np.nonzero(rng.random(len(SU)) < Q)[0][:n]; u = SU[idx]
        if dedup: u = np.unique(np.round(u, 12))
        nn.append(len(u)); out.append(rw_curve_lambda(np.concatenate([u, 1 - u]), X, LAMS))
    out = np.array(out); return dict(mean=out.mean(axis=0).tolist(), lo=np.percentile(out, 5, axis=0).tolist(), hi=np.percentile(out, 95, axis=0).tolist(), n_mean=float(np.mean(nn)))


E["CR_4e6"] = null_curves(pools["CR"], X4, N4, R_RW); say("  CR built [%.0f s]" % (time.time() - t0))
E["CRdedup_4e6"] = null_curves(pools["CR"], X4, N4, R_RW, dedup=True); say("  CR-dedup built (mean points %.0f of %d) [%.0f s]" % (E["CRdedup_4e6"]["n_mean"], N4, time.time() - t0))
E["CRp_4e6"] = null_curves(pools["CRp"], X4, N4, R_RW); say("  CRp built [%.0f s]" % (time.time() - t0))
E["CR3dedup_4e6"] = null_curves(pools["CR3"], X4, N4, R_RW, dedup=True); say("  CR3-dedup built [%.0f s]" % (time.time() - t0))
iid = np.array([rw_curve_lambda(rng.random(2 * N4), X4, LAMS) for r in range(R_RW)]); E["iid_4e6"] = dict(mean=iid.mean(axis=0).tolist(), lo=np.percentile(iid, 5, axis=0).tolist(), hi=np.percentile(iid, 95, axis=0).tolist())
E["CRp_4e5"] = null_curves(pools["CRp"], 400000, N5, R_RW); E["CRp_1e5"] = null_curves(pools["CRp"], 100000, N6, R_RW)
# hex
HEXF = os.path.join(HERE, "..", "bounce", "hex_prime_angles_4000000.npz")
dh = np.load(HEXF); PH, AH, BH_ = dh["P"], dh["A"], dh["B"]; NH = len(PH)
uh = (3.0 * np.arctan2(BH_ * math.sqrt(3) / 2.0, AH - BH_ / 2.0) / math.pi) % 1.0
E["hex_primes_4e6"] = dict(N=2 * NH, ratio=rw_curve_lambda(np.concatenate([uh, 1 - uh]), X4, LAMS).tolist(), conj=np.minimum(1, 2 * LAMS * math.log(X4) / math.log(2 * NH)).tolist())
As, Bs = [], []
for a in range(2, math.isqrt(4 * XL // 3) + 2):
    b = np.arange(1, (a + 1) // 2, dtype=np.int64); b = b[2 * b < a]; n = a * a - a * b + b * b; ok = (n <= XL) & (n % 2 == 1) & (n % 3 != 0)
    if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
HA = np.concatenate(As); HB = np.concatenate(Bs); HN = HA * HA - HA * HB + HB * HB; o = np.argsort(HN, kind="stable"); HA, HB, HN = HA[o], HB[o], HN[o]
HU = (3.0 * np.arctan2(HB * math.sqrt(3) / 2.0, HA - HB / 2.0) / math.pi) % 1.0; hprim = np.gcd(HA, HB) == 1
sel = HN <= X4; SNh, SUh, SPh = HN[sel], HU[sel], hprim[sel]; hq = np.maximum(200.0, 0.05 * SNh); lo_n = np.maximum(SNh - hq, 5.0); hi_n = np.minimum(SNh + hq, float(X4))
npr = np.searchsorted(PH, hi_n, "right") - np.searchsorted(PH, lo_n, "left"); nS = np.searchsorted(SNh, hi_n, "right") - np.searchsorted(SNh, lo_n, "left"); Qh = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
E["bernoulli"]["hex_4e6"] = dict(CR=dict(qbar2=float(np.sum(Qh * Qh) / np.sum(Qh)), level=1 - float(np.sum(Qh * Qh) / np.sum(Qh)), qbar2_logx=float(np.sum(Qh * Qh) / np.sum(Qh)) * math.log(X4)))
hx = []
for r in range(20):
    idx = np.nonzero(rng.random(len(SNh)) < Qh)[0][:NH]; u = np.unique(np.round(SUh[idx], 12)); hx.append(rw_curve_lambda(np.concatenate([u, 1 - u]), X4, LAMS))
hx = np.array(hx); E["hexCRdedup_4e6"] = dict(mean=hx.mean(axis=0).tolist(), lo=np.percentile(hx, 5, axis=0).tolist(), hi=np.percentile(hx, 95, axis=0).tolist())
say("  hex: {2,3}-sieved CR-dedup Bernoulli level 1 - qbar_2 = %.3f (qbar_2 log x = %.2f)   [%.0f s]" % (E["bernoulli"]["hex_4e6"]["CR"]["level"], E["bernoulli"]["hex_4e6"]["CR"]["qbar2_logx"], time.time() - t0))
say("  %5s | %-7s %-7s %-7s | %-7s | %-22s | %-22s | %-22s | %-22s | %-7s | %-22s" % ("lam", "p 1e5", "p 4e5", "p 4e6", "RW(4e6)", "CR [5,95]", "CR-dedup [5,95]", "CRp [5,95]", "iid [5,95]", "hex p", "hex CR-dedup [5,95]"))
for i, l in enumerate(LAMS):
    g = lambda k: (E[k]["mean"][i], E[k]["lo"][i], E[k]["hi"][i])
    say("  %5.2f | %7.3f %7.3f %7.3f | %7.3f | %7.3f [%6.3f,%6.3f] | %7.3f [%6.3f,%6.3f] | %7.3f [%6.3f,%6.3f] | %7.3f [%6.3f,%6.3f] | %7.3f | %7.3f [%6.3f,%6.3f]" % (
        l, E["primes_1e5"]["ratio"][i], E["primes_4e5"]["ratio"][i], E["primes_4e6"]["ratio"][i], E["primes_4e6"]["conj"][i], *g("CR_4e6"), *g("CRdedup_4e6"), *g("CRp_4e6"), *g("iid_4e6"), E["hex_primes_4e6"]["ratio"][i], *g("hexCRdedup_4e6")))
# deficits
say("\nsaturation regime (lambda in [0.7, 1.0]): mean ratio, (1 - ratio) log x ; rigidity regime: ratio at lambda = 0.30 vs 2 lambda, (2 lambda - ratio) log x")
sat = (LAMS >= 0.7) & (LAMS <= 1.0); i3 = int(np.argmin(np.abs(LAMS - 0.30)))
E["deficits"] = {}
for label, X in (("1e5", 100000), ("4e5", 400000), ("4e6", X4)):
    r = np.array(E["primes_" + label]["ratio"]); s = float(r[sat].mean()); d = (1 - s) * math.log(X); r3 = float(r[i3]); d3 = (0.6 - r3) * math.log(X)
    cp = E["CRp_" + label]["mean"]; sp = float(np.array(cp)[sat].mean())
    E["deficits"][label] = dict(x=X, sat_ratio=s, sat_deficit_logx=d, r_lam03=r3, rig_deficit_logx=d3, CRp_sat=sp, bern_CRp=E["bernoulli"][X]["CRp"]["level"], bern_CR=E["bernoulli"][X]["CR"]["level"])
    say("  x = %s: primes saturation %.3f, (1 - r) log x = %.2f | CRp null saturation %.3f (Bernoulli 1 - qbar_2: CRp %.3f, CR %.3f, CR3 %.3f) | lambda = 0.3: primes %.3f vs 2 lambda = 0.6, deficit x log x = %.2f" % (
        label, s, d, sp, E["bernoulli"][X]["CRp"]["level"], E["bernoulli"][X]["CR"]["level"], E["bernoulli"][X]["CR3"]["level"], r3, d3))
rh = np.array(E["hex_primes_4e6"]["ratio"]); E["deficits"]["hex_4e6"] = dict(sat_ratio=float(rh[sat].mean()), sat_deficit_logx=(1 - float(rh[sat].mean())) * math.log(X4), r_lam03=float(rh[i3]), rig_deficit_logx=(0.6 - float(rh[i3])) * math.log(X4), hexCRdedup_sat=float(np.array(E["hexCRdedup_4e6"]["mean"])[sat].mean()))
say("  hex x = 4e6: primes saturation %.3f, (1 - r) log x = %.2f ; hex CR-dedup saturation %.3f ; lambda = 0.3: primes %.3f, deficit x log x = %.2f" % (
    E["deficits"]["hex_4e6"]["sat_ratio"], E["deficits"]["hex_4e6"]["sat_deficit_logx"], E["deficits"]["hex_4e6"]["hexCRdedup_sat"], E["deficits"]["hex_4e6"]["r_lam03"], E["deficits"]["hex_4e6"]["rig_deficit_logx"]))
OUT.update(E)
with open(os.path.join(HERE, "prime_angles_null_rw2.json"), "w") as f: json.dump(OUT, f, indent=1)
with open(os.path.join(HERE, "prime_angles_null_rw2.log"), "w", encoding="utf-8") as f: f.write("\n".join(LOG) + "\n")
# figure
fig, ax = plt.subplots(1, 2, figsize=(16, 6))
a_ = ax[0]
a_.plot(LAMS, E["primes_4e6"]["conj"], color="gray", lw=2, label="RW Conj. 1.2, min(1, 2 log K / log N), x = 4e6")
a_.plot(LAMS, np.minimum(1, 2 * LAMS), color="gray", lw=1, ls=":", label="Chen et al. main term min(1, 2λ)")
a_.fill_between(LAMS, E["iid_4e6"]["lo"], E["iid_4e6"]["hi"], color=PAL[0], alpha=.15, label="iid angles 90% band")
a_.fill_between(LAMS, E["CR_4e6"]["lo"], E["CR_4e6"]["hi"], color=PAL[1], alpha=.2, label="CR (λ-sieved, with coincident multiples) 90%")
a_.fill_between(LAMS, E["CRdedup_4e6"]["lo"], E["CRdedup_4e6"]["hi"], color=PAL[3], alpha=.3, label="CR-dedup 90%")
a_.fill_between(LAMS, E["CRp_4e6"]["lo"], E["CRp_4e6"]["hi"], color=PAL[5], alpha=.25, label="CRp (primitive pool) 90%")
a_.plot(LAMS, E["primes_4e6"]["ratio"], "ko-", ms=4, label="Gaussian primes x = 4e6"); a_.plot(LAMS, E["primes_4e5"]["ratio"], "k^--", ms=4, lw=.8, label="x = 4e5"); a_.plot(LAMS, E["primes_1e5"]["ratio"], "ks:", ms=3, lw=.8, label="x = 1e5")
for k, lv in (("CR", PAL[1]), ("CRp", PAL[5])): a_.axhline(E["bernoulli"][X4][k]["level"], color=lv, lw=.8, ls="--")
a_.set_xlabel("λ = log K / log x"); a_.set_ylabel("Var(N_K) / (N/K)"); a_.set_ylim(0, 1.35); a_.set_title("Z[i]: sector variance vs λ; dashed = Bernoulli levels 1 − q̄₂ (CR, CRp)"); a_.legend(fontsize=7.5, loc="lower right")
a_ = ax[1]
a_.plot(LAMS, E["hex_primes_4e6"]["conj"], color="gray", lw=2, label="min(1, 2 log K / log N), hex x = 4e6")
a_.fill_between(LAMS, E["hexCRdedup_4e6"]["lo"], E["hexCRdedup_4e6"]["hi"], color=PAL[2], alpha=.25, label="hex CR-dedup ({2,3}-sieved) 90%")
a_.plot(LAMS, E["hex_primes_4e6"]["ratio"], "o-", color=PAL[2], ms=4, label="Eisenstein primes x = 4e6"); a_.plot(LAMS, E["primes_4e6"]["ratio"], "ko-", ms=3, lw=.8, label="Gaussian primes x = 4e6")
a_.axhline(E["bernoulli"]["hex_4e6"]["CR"]["level"], color=PAL[2], lw=.8, ls="--")
a_.set_xlabel("λ = log K / log x"); a_.set_ylabel("Var(N_K) / (N/K)"); a_.set_ylim(0, 1.35); a_.set_title("Z[ω] vs Z[i]"); a_.legend(fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "prime_angles_null_rw2.png"), dpi=110); plt.close(fig)
say("wrote prime_angles_null_rw2.json / .log / .png  [%.0f s]" % (time.time() - t0))
