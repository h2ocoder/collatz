"""Analyse resonance.jsonl (Gaussian resonance sweep, 74 split primes 5 <= q <= 900, R = 60):

(i)   log(#classes) vs log q and vs log Diophantine proximity P = max_{n<=30} 1/(n^2 ||n theta4||)
      (hex: exponent 0.28 / slope 0.74, R^2 0.70).
(ii)  Tongue model for the square lattice, DERIVED (not transcribed) from the closure condition:
      a point z on a quotient cycle of period e satisfies z_e - h z_0 = (rho^e - h) z_0 + K_e = 0 for a unit h,
      K_e = sum of e kicks c_j/p (each uniform on the Voronoi square of side 1, isotropic covariance (1/12) I,
      kappa^2 = E|c/p|^2 = 1/6; gauss.kappa_rms gives 0.400-0.408 for the discrete residues).
      Gaussian CLT: K_e ~ N(0, (e kappa^2/2) I); offset delta_e r with delta_e = min_h |rho^e - h|
      = 2 sin(pi ||e theta4|| / 4)   [h ranges over the FOUR units e^{2 pi i k/4}];
      P(closure at z) ~ covolume(=1) * (1/(pi e kappa^2)) exp(-r^2 delta_e^2/(e kappa^2)).
      Summing over the window and dividing by the 4e lattice points of a class (e quotient points x 4 units):
         disc |z| <= R :        n_e = (1 - exp(-R^2 delta_e^2/(e kappa^2))) / (4 e delta_e^2)
         square [-R,R]^2 :      n_e = erf(R delta_e/(kappa sqrt e))^2 / (4 e delta_e^2)
      (small-delta limits R^2/(4 e^2 kappa^2) and R^2/(pi e^2 kappa^2); ratio 4/pi = window-area ratio).
      Saturation/exclusion as in the hex model: periods filled in increasing order, each class removes 4e
      points from the pool (2R+1)^2.  Saturation ceilings in a tongue at h/n: disc sum_k R^2/(4 (kn)^2 kappa^2)
      = pi^2 R^2/(24 kappa^2 n^2); square pi R^2/(6 kappa^2 n^2); hard pool cap (2R+1)^2/(4n) classes of period n.
      Fit with NO free parameters (per-prime kappa from gauss.kappa_rms): corr, slope, median ratio, quartiles.
(iii) Model c(theta4) on a 4096-point half-cell grid (saved gauss_model_grid.npz: grid, cg; kappa = sqrt(1/6),
      disc+exclusion = literal square analogue of hecke_bias.model_count) and on 65536 for the Fourier tail:
      c_0, c_m for m <= 2000 (and to 32767), decay law m^2 c_m -> -A cos(2 pi m theta*) at the e = 1 saturation
      kink theta*, sum |c_m|, enriched m (7-smooth vs dyadic band mean).
Figures: gauss_tongue_model.png (count vs theta4 with model; observed vs model), gauss_periods_cf.png
(quotient periods vs theta4 and best-approximation denominators; per-period bars for 4 primes),
gauss_fourier.png (|c_m| and the m^2 c_m tail).  Results: resonance_analysis.json, resonance_analyse.log.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/resonance_analyse.py
"""
from __future__ import annotations
import os, sys, json, math
from collections import Counter
import numpy as np
from scipy.special import erf as sp_erf
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gauss  # noqa: E402

R = 60; NWIN = (2 * R + 1) ** 2; E_MAX = 3000; KAPPA0 = math.sqrt(1 / 6)
LOG = os.path.join(HERE, "resonance_analyse.log"); _logf = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _logf.write(s + "\n"); _logf.flush()
def dist(x): return np.abs(x - np.round(x))

# ---------------- model ----------------
def model_terms(theta, kappa, window="disc", exclusion=True, E=E_MAX, units=4):
    """Vectorised over theta; returns (total, dict e -> term array) for the first 60 periods and the total."""
    theta = np.atleast_1d(np.asarray(theta, dtype=float)); tot = np.zeros_like(theta); used = np.zeros_like(theta); terms = {}
    k2 = kappa * kappa
    for e in range(1, E + 1):
        d = 2.0 * np.sin(np.pi * dist(e * theta) / units); d2 = d * d; tiny = d < 1e-12
        with np.errstate(divide="ignore", invalid="ignore"):
            if window == "disc":
                raw = (1.0 - np.exp(-R * R * d2 / (e * k2))) / (units * e * d2); lim = R * R / (units * e * e * k2)
            else:
                raw = sp_erf(R * d / (kappa * math.sqrt(e))) ** 2 / (units * e * d2); lim = R * R / (np.pi * units / 4 * e * e * k2)
        raw = np.where(tiny, lim, raw)
        if exclusion:
            raw = raw * np.maximum(0.0, 1.0 - used); used = np.minimum(1.0, used + units * e * raw / NWIN)
        tot += raw
        if e <= 120: terms[e] = raw
    return tot, terms

def model_count(theta, kappa, **kw): return model_terms(theta, kappa, **kw)[0]

# ---------------- data ----------------
recs = [json.loads(l) for l in open(os.path.join(HERE, "resonance.jsonl"), encoding="utf-8")]
recs.sort(key=lambda r: r["q"]); n = len(recs)
Q = np.array([r["q"] for r in recs], float); T4 = np.array([r["theta4"] for r in recs]); NC = np.array([r["ncls"] for r in recs], float)
K = np.array([r["kappa"] for r in recs])
out = dict(n_primes=n, R=R)
log("Gaussian resonance analysis: %d primes, q in [%d, %d], R = %d, NWIN = %d" % (n, recs[0]["q"], recs[-1]["q"], R, NWIN))

# ---- sanity totals from the sweep ----
q1 = sum(r["q1"][0] for r in recs); q1t = sum(r["q1"][1] for r in recs)
assoc_ok = all(all(r["assoc"]["same_rq_set"]) for r in recs); assoc_cls = all(all(x == r["ncls"] for x in r["assoc"]["ncls"]) for r in recs)
assoc_eq = all(all(r["assoc"]["eq_multiset_same"]) for r in recs)
hol = Counter(); hol_by_q = {}
for r in recs:
    for h, c in r["hol"].items(): hol[h] += c
divmax = max(r["div"] for r in recs)
log("\n== sweep-level checks ==")
log("  e = e_q * ord(h): %d/%d classes" % (q1, q1t))
log("  four associates u*pbar: identical reduced quotient-cycle SETS for %d/%d primes (exact); identical #classes %s; identical e_q multisets %s"
    % (sum(all(r["assoc"]["same_rq_set"]) for r in recs), n, assoc_cls, assoc_eq))
log("  divergent fraction: max over primes %.2e" % divmax)
log("  holonomy totals over %d classes: 1: %d, -1: %d, i: %d, -i: %d  (orders 1/2/4: %d/%d/%d; uniform would be 1/4,1/4,1/2)"
    % (q1t, hol["1"], hol["-1"], hol["i"], hol["-i"], hol["1"], hol["-1"], hol["i"] + hol["-i"]))
ncyc_tot = sum(r["ncyc"] for r in recs)
log("  cycles per class = 4/ord(h) check: sum 4/ord = %d vs #cycles %d" % (hol["1"] * 4 + hol["-1"] * 2 + hol["i"] + hol["-i"], ncyc_tot))
# holonomy predicted by the tongue: for theta in (3/4, 1) (our wedge), rho^e ~ i^(h + 3e) where e theta4 ~ h: check per class
pred_ok = pred_n = 0
for r in recs:
    for c in r["classes"]:
        if c["eq"] is None: continue
        e = c["eq"]; h = round(e * r["theta4"]); hp = (h + 3 * e) % 4; name = ["1", "i", "-1", "-i"][hp]
        pred_n += 1; pred_ok += (name == c["h"])
log("  holonomy = nearest unit to rho^e_q, i.e. i^(round(e theta4) + 3 e): %d/%d classes" % (pred_ok, pred_n))
out.update(q1=[q1, q1t], assoc_exact_all=assoc_ok, holonomy=dict(hol), holonomy_pred=[pred_ok, pred_n], divmax=divmax)

# ---- best-approximation denominators ----
tot_qp = sum(len(r["qp"]) for r in recs); tot_ba = sum(r["n_ba"] for r in recs)
mult = 0
for r in recs:
    ba = set(gauss.best_approx_denoms(r["theta4"], 10000))
    mult += sum(1 for e in r["qp"] if e not in ba and any(e % b == 0 for b in ba if 1 < b < e))
# baseline density: fraction of integers <= max period that are best-approx denominators, averaged
base = np.mean([len([b for b in gauss.best_approx_denoms(r["theta4"], 10000) if b <= max(r["qp"])]) / max(r["qp"]) for r in recs])
log("\n== quotient periods vs best approximations of theta4 ==")
log("  distinct quotient periods: %d; best-approximation denominators of theta4: %d (%.0f%%; hex 25%%); multiples of one: %d; baseline density %.1f%%"
    % (tot_qp, tot_ba, 100 * tot_ba / tot_qp, mult, 100 * base))
out.update(qp_total=tot_qp, qp_ba=tot_ba, qp_ba_frac=tot_ba / tot_qp, qp_multiples=mult, qp_baseline=float(base))

# ---------------- (i) regressions ----------------
def fit(x, y):
    A = np.column_stack([np.ones(len(x)), x]); c, *_ = np.linalg.lstsq(A, y, rcond=None); pred = A @ c
    r2 = 1 - ((y - pred) ** 2).sum() / ((y - y.mean()) ** 2).sum(); return c, r2
def corr(x, y): return float(np.corrcoef(x, y)[0, 1])
def proximity(t, nmax=30): return max(1 / (k * k * max(float(dist(k * t)), 1e-12)) for k in range(1, nmax + 1))
lq = np.log(Q); ly = np.log(NC); lP = np.log(np.array([proximity(t) for t in T4]))
c1, r2_1 = fit(lq, ly); c2, r2_2 = fit(lP, ly)
A3 = np.column_stack([np.ones(n), lq, lP]); c3, *_ = np.linalg.lstsq(A3, ly, rcond=None); p3 = A3 @ c3; r2_3 = 1 - ((ly - p3) ** 2).sum() / ((ly - ly.mean()) ** 2).sum()
res1 = ly - (c1[0] + c1[1] * lq)
log("\n== (i) regressions, %d primes ==" % n)
log("  log #classes = %.2f + %.3f log q        corr %.3f  R^2 %.3f      (hex: exponent 0.28, corr 0.38)" % (c1[0], c1[1], corr(lq, ly), r2_1))
log("  log #classes = %.2f + %.3f log P        corr %.3f  R^2 %.3f      (hex: residual corr 0.78)" % (c2[0], c2[1], corr(lP, ly), r2_2))
log("  residual of the q-law vs log P: corr %.3f" % corr(lP, res1))
log("  two-variable: log #classes = %.2f + %.3f log q + %.3f log P   R^2 %.3f   (hex: 2.95 + 0.115 log N + 0.700 log P, R^2 0.70)" % (c3[0], c3[1], c3[2], r2_3))
# badly-approximable half
thr = np.median(lP); sel = lP <= thr; cb, r2b = fit(lq[sel], ly[sel])
log("  badly-approximable half (P <= %.1f): #classes ~ q^%.3f (corr %.3f, n = %d)   (hex: N^0.16)" % (math.exp(thr), cb[1], corr(lq[sel], ly[sel]), sel.sum()))
out["regressions"] = dict(q_exponent=float(c1[1]), q_corr=corr(lq, ly), q_r2=float(r2_1), P_slope=float(c2[1]), P_corr=corr(lP, ly), P_r2=float(r2_2),
                          two_var=[float(x) for x in c3], two_var_r2=float(r2_3), bad_half_exponent=float(cb[1]))
log("  top counts:")
for i in np.argsort(-NC)[:10]:
    r = recs[i]; log("    q=%-4d theta4 %.4f cf %-24s P %7.1f classes %4d  qp %s  hol %s" % (r["q"], r["theta4"], str(r["cf"][:7]), math.exp(lP[i]), r["ncls"], r["qp"][:8], r["hol"]))
log("  tongues: primes with theta4 within 0.01 n of h/n, n <= 4:")
tongues = []
for r in recs:
    for nn in (1, 2, 3, 4):
        d = float(dist(nn * r["theta4"]))
        if d < 0.01 * nn:
            per = Counter(c["eq"] for c in r["classes"])
            tongues.append(dict(q=r["q"], theta4=r["theta4"], h=int(round(nn * r["theta4"])), n=nn, d=d, ncls=r["ncls"], periods=dict(per)))
            log("    q=%-4d theta4 %.4f ~ %d/%d (|n theta4 - h| = %.4f) classes %4d  periods %s" % (r["q"], r["theta4"], round(nn * r["theta4"]), nn, d, r["ncls"], dict(sorted(per.items())[:8])))
out["tongues"] = tongues

# ---------------- (ii) tongue model fit ----------------
log("\n== (ii) tongue model, no free parameters (kappa per prime from kappa_rms: %.4f-%.4f; continuum sqrt(1/6) = %.4f) ==" % (K.min(), K.max(), KAPPA0))
def stats(label, model):
    lm = np.log(model); c = corr(lm, ly); sl = fit(lm, ly)[0][1]; ratios = np.sort(NC / model)
    pslope = fit(lP, lm)[0][1]
    log("  %-34s corr %.3f  R^2 %.3f  slope(obs vs model) %.2f  median obs/model %.2f  [%.2f-%.2f]  model slope vs proximity %.2f"
        % (label, c, c * c, sl, np.median(ratios), ratios[n // 4], ratios[3 * n // 4], pslope))
    return dict(corr=c, r2=c * c, slope=float(sl), median_ratio=float(np.median(ratios)), q1=float(ratios[n // 4]), q3=float(ratios[3 * n // 4]), prox_slope=float(pslope))
variants = {}
for window in ("disc", "square"):
    for excl in (False, True):
        m = np.array([model_count(t, k, window=window, exclusion=excl)[0] for t, k in zip(T4, K)])
        variants["%s%s" % (window, "+excl" if excl else "")] = (m, stats("%s window%s" % (window, ", exclusion" if excl else ""), m))
mk = np.array([model_count(t, KAPPA0, window="disc", exclusion=True)[0] for t in T4])
variants["disc+excl, kappa=sqrt(1/6)"] = (mk, stats("disc, exclusion, kappa = sqrt(1/6)", mk))
log("  (hex, disc + exclusion: corr 0.88, slope 1.02, median 1.27 [0.97-1.50]; model slope vs proximity 0.52 vs observed 0.74)")
out["model_fit"] = {k: v[1] for k, v in variants.items()}
MODEL = variants["disc+excl"][0]; MODEL_SQ = variants["square+excl"][0]
log("  largest misses (disc + exclusion):")
for i in np.argsort(-np.abs(np.log(NC / MODEL)))[:8]:
    r = recs[i]; log("    q=%-4d theta4 %.4f observed %4d model %7.1f (square-window %7.1f) ratio %.2f  qp %s" % (r["q"], r["theta4"], r["ncls"], MODEL[i], MODEL_SQ[i], NC[i] / MODEL[i], r["qp"][:6]))
# saturation ceilings
log("  saturation ceilings in a tongue at h/n (R = %d, kappa = %.4f):  disc pi^2 R^2/(24 kappa^2 n^2) | square pi R^2/(6 kappa^2 n^2) | pool cap (2R+1)^2/(4n) | exclusion model at exactly h/n (disc / square)" % (R, KAPPA0))
ceil = {}
for nn in (1, 2, 3, 4):
    disc_c = math.pi ** 2 * R * R / (24 * KAPPA0 ** 2 * nn * nn); sq_c = math.pi * R * R / (6 * KAPPA0 ** 2 * nn * nn); cap = NWIN / (4 * nn)
    at = model_count(1.0 / nn if nn > 1 else 0.0, KAPPA0, window="disc")[0]; at_sq = model_count(1.0 / nn if nn > 1 else 0.0, KAPPA0, window="square")[0]
    ceil[nn] = dict(disc=disc_c, square=sq_c, pool_cap=cap, excl_disc=float(at), excl_square=float(at_sq))
    log("    n=%d: %8.1f | %8.1f | %8.1f | %8.1f / %8.1f" % (nn, disc_c, sq_c, cap, at, at_sq))
log("  (hex: pi^2 R^2/(36 kappa^2 n^2) = 1777 (n=2), 790 (n=3) with kappa 0.372; observed p181 1406, p619 979, p409 916)")
out["ceilings"] = ceil
# per-period comparison for a few primes
def per_period(r):
    return Counter(c["eq"] for c in r["classes"] if c["eq"])
show = [241, 13, 797, 449, 5, 761]
log("  per-period comparison (observed / disc+excl model / square+excl model), dominant periods:")
pp_out = {}
for qq in show:
    r = next(r for r in recs if r["q"] == qq); obs = per_period(r)
    _, td = model_terms(r["theta4"], r["kappa"], window="disc"); _, ts = model_terms(r["theta4"], r["kappa"], window="square")
    es = sorted(set(obs) | {e for e, v in td.items() if v[0] > 0.5})[:10]
    log("    q=%d theta4 %.4f: total obs %d / %.0f / %.0f   " % (qq, r["theta4"], sum(obs.values()), MODEL[recs.index(r)], MODEL_SQ[recs.index(r)]) +
        "  ".join("e=%d: %d/%.0f/%.0f" % (e, obs.get(e, 0), td.get(e, [0])[0], ts.get(e, [0])[0]) for e in es))
    pp_out[qq] = dict(obs={str(e): obs[e] for e in es}, disc={str(e): float(td.get(e, [0])[0]) for e in es}, square={str(e): float(ts.get(e, [0])[0]) for e in es})
out["per_period"] = pp_out

# ---------------- (iii) grid, Fourier ----------------
log("\n== (iii) model grid and Fourier coefficients (disc + exclusion, kappa = sqrt(1/6)) ==")
def coeffs(cg):
    G = len(cg); F = np.fft.fft(cg) / G; m = np.arange(G); return (F * np.exp(-1j * np.pi * m / G)).real, np.abs((F * np.exp(-1j * np.pi * m / G)).imag).max()
G = 4096; grid = (np.arange(G) + 0.5) / G; cg = model_count(grid, KAPPA0, window="disc", exclusion=True)
np.savez(os.path.join(HERE, "gauss_model_grid.npz"), grid=grid, cg=cg, kappa=KAPPA0, R=R, E=E_MAX, window="disc", exclusion=True)
cm4, im4 = coeffs(cg)
G2 = 65536; grid2 = (np.arange(G2) + 0.5) / G2; cg2 = model_count(grid2, KAPPA0, window="disc", exclusion=True); cm, im = coeffs(cg2)
log("  wrote gauss_model_grid.npz (G = 4096): c range [%.2f, %.2f], max at theta4 = %.5f; c(0) analytic R^2/(4 kappa^2) = %.1f; c_0 = %.4f (4096) %.4f (65536); max|Im| %.1e"
    % (cg.min(), cg.max(), grid[np.argmax(cg)], R * R / (4 * KAPPA0 ** 2), cm4[0], cm[0], max(im4, im)))
log("  (hex: c range [50.7, 4335], c_0 = 181.76)")
log("  c_m (65536 grid) m = 1..12: " + " ".join("%.1f" % cm[m] for m in range(1, 13)))
log("  |c_m| 4096 vs 65536 for m <= 2000: max |diff| %.2e" % np.abs(cm4[1:2001] - cm[1:2001]).max())
absc = np.abs(cm[1:G2 // 2])
S2000 = absc[:2000].sum(); Sall = absc.sum()
log("  sum_{1<=m<=2000} |c_m| = %.2f ; sum to 32767 = %.2f   (hex: 2147 total); fraction of sum|c_m|^2 (m>=1) in m <= 12: %.3f"
    % (S2000, Sall, (absc[:12] ** 2).sum() / (absc ** 2).sum()))
# dyadic bins
log("  dyadic bins of |c_m| (65536 grid): [lo,hi] mean median max")
lo = 1; dy = []
while lo <= 32767:
    hi = min(2 * lo - 1, 32767); b = absc[lo - 1:hi]; dy.append((lo, hi, b.mean(), np.median(b), b.max())); log("    [%5d,%5d] %9.4f %9.4f %9.4f" % dy[-1]); lo *= 2
# decay law: pointwise log-log slope on bands
def slope(mlo, mhi):
    m = np.arange(mlo, mhi + 1); return fit(np.log(m), np.log(absc[mlo - 1:mhi]))[0][1]
for (a, b) in ((20, 2000), (200, 2000), (512, 2000), (2000, 32767), (8000, 32767)):
    log("  log-log slope of |c_m| on [%d, %d]: %.3f" % (a, b, slope(a, b)))
# kink theta*: where 'used' saturates after e = 1 (4 * n_1 = NWIN) -> solve numerically; also locate from second differences
f = lambda t: 4 * model_terms(t, KAPPA0, window="disc", exclusion=False, E=1)[1][1][0] - NWIN
a_, b_ = 1e-4, 0.05
for _ in range(80):
    mid = (a_ + b_) / 2
    if f(mid) > 0: a_ = mid
    else: b_ = mid
theta_star = (a_ + b_) / 2
s2 = (cg2[2:] - 2 * cg2[1:-1] + cg2[:-2]) * G2; kink_idx = np.argsort(-np.abs(s2))[:12]
kinks = sorted(set(round(float(grid2[1:-1][i]), 5) for i in kink_idx))
Jstar = float(s2[np.argmin(np.abs(grid2[1:-1] - theta_star))])     # slope jump at theta* (second difference x G)
log("  e = 1 saturation kink: theta* = %.5f (hex 0.00671); slope jump J* = %.4g; largest |second difference x G| at theta = %s" % (theta_star, Jstar, kinks))
# fit m^2 c_m = -A cos(2 pi m theta*) on [512, 2000] and on [4000, 32767]
def tail_fit(mlo, mhi):
    m = np.arange(mlo, mhi + 1); y = m * m * cm[mlo:mhi + 1]; x = -np.cos(2 * np.pi * m * theta_star)
    A = (x * y).sum() / (x * x).sum(); c = corr(x, y); return float(A), c
A1, c1_ = tail_fit(512, 2000); A2, c2_ = tail_fit(4000, 32767)
log("  m^2 c_m vs -A cos(2 pi m theta*): m in [512, 2000]: A = %.1f corr %.4f ; m in [4000, 32767]: A = %.1f corr %.4f ; kink prediction A = J*/(2 pi^2) = %.1f   (hex: A = 4190, corr 0.9999)"
    % (A1, c1_, A2, c2_, Jstar / (2 * math.pi ** 2)))
# enriched m: 7-smooth vs band mean
def smooth7(m):
    for p in (2, 3, 5, 7):
        while m % p == 0: m //= p
    return m == 1
enr = []
lo = 16
while lo <= 2048:
    hi = min(2 * lo - 1, 2000); ms = np.arange(lo, hi + 1); b = absc[lo - 1:hi]; sm = np.array([smooth7(int(m)) for m in ms])
    if sm.any() and (~sm).any(): enr.append((lo, hi, float(b[sm].mean() / b[~sm].mean()), float(np.median(b[sm]) / np.median(b[~sm])))); log("    7-smooth m enrichment in [%d,%d]: mean ratio %.2f, median ratio %.2f" % enr[-1])
    lo *= 2
top = sorted(range(100, 2001), key=lambda m: -absc[m - 1])[:12]
log("  top |c_m| for m in [100, 2000]: " + ", ".join("m=%d (%.3f)" % (m, absc[m - 1]) for m in top))
# which m dominate the low band: compare |c_m| for m = 1..12 with hex plateau 44-94
out["fourier"] = dict(c0=float(cm[0]), c0_4096=float(cm4[0]), cmax=float(cg.max()), theta_max=float(grid[np.argmax(cg)]), cm_1_12=[float(cm[m]) for m in range(1, 13)],
                      sum_abs_2000=float(S2000), sum_abs_32767=float(Sall), slopes={"20-2000": slope(20, 2000), "200-2000": slope(200, 2000), "512-2000": slope(512, 2000), "2000-32767": slope(2000, 32767), "8000-32767": slope(8000, 32767)},
                      theta_star=theta_star, Jstar=Jstar, tail_fit_512_2000=[A1, c1_], tail_fit_4000_32767=[A2, c2_], A_pred=Jstar / (2 * math.pi ** 2), kinks=kinks, enrichment=enr, top_m=top, dyadic=dy)

# ---------------- figures ----------------
fig, ax = plt.subplots(1, 2, figsize=(15, 5.8))
tg = np.linspace(0.0005, 0.9995, 3000); ax[0].plot(tg, model_count(tg, KAPPA0, window="disc"), "C3-", lw=1, label="model: disc window + exclusion, κ=√(1/6)")
ax[0].plot(tg, model_count(tg, KAPPA0, window="square"), "C2--", lw=0.8, label="model: square window + exclusion")
sc = ax[0].scatter(T4, NC, c=np.log10(Q), cmap="viridis", s=28, zorder=3, label="observed (74 primes)"); plt.colorbar(sc, ax=ax[0], label="log10 q")
for i in np.argsort(-NC)[:8]: ax[0].annotate("q=%d" % recs[i]["q"], (T4[i], NC[i]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax[0].set_yscale("log"); ax[0].set_xlabel("θ₄ = {4θ}"); ax[0].set_ylabel("# cycle classes mod units (R = 60)"); ax[0].legend(fontsize=8); ax[0].set_title("Z[i] resonance: count vs rotation number")
ax[1].loglog(MODEL, NC, "o", ms=5, label="disc + exclusion"); ax[1].loglog(MODEL_SQ, NC, "s", ms=4, mfc="none", color="C2", label="square + exclusion")
lo_, hi_ = min(MODEL.min(), MODEL_SQ.min()) * .8, max(MODEL.max(), MODEL_SQ.max()) * 1.3; ax[1].loglog([lo_, hi_], [lo_, hi_], "k--", lw=.7)
for i in range(n):
    if abs(math.log(NC[i] / MODEL[i])) > 0.5 or NC[i] > 250: ax[1].annotate("q=%d" % recs[i]["q"], (MODEL[i], NC[i]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax[1].set_xlabel("model (no fitted parameters)"); ax[1].set_ylabel("observed classes"); ax[1].legend(fontsize=8)
ax[1].set_title("corr %.2f (disc) / %.2f (square), median obs/model %.2f / %.2f" % (variants["disc+excl"][1]["corr"], variants["square+excl"][1]["corr"], variants["disc+excl"][1]["median_ratio"], variants["square+excl"][1]["median_ratio"]))
plt.tight_layout(); plt.savefig(os.path.join(HERE, "gauss_tongue_model.png"), dpi=130); plt.close()

fig = plt.figure(figsize=(16, 9)); gs = fig.add_gridspec(2, 4)
ax0 = fig.add_subplot(gs[0, :])
for r in recs:
    ba = set(gauss.best_approx_denoms(r["theta4"], 10000)); per = per_period(r)
    for e, cnt in per.items():
        ax0.scatter([r["theta4"]], [e], s=8 + 3 * math.sqrt(cnt), c="C3" if e in ba else "C0", alpha=0.75, edgecolors="none")
for nn in range(1, 13):
    for h in range(0, nn + 1):
        if math.gcd(h, nn) == 1 or nn == 1: ax0.axvline(h / nn, color="gray", lw=0.3, alpha=0.5)
ax0.set_yscale("log"); ax0.set_xlabel("θ₄"); ax0.set_ylabel("quotient period e_q"); ax0.set_title("quotient periods per prime (red: best-approximation denominator of θ₄; size ∝ √#classes); grey: h/n, n ≤ 12")
for j, qq in enumerate((241, 13, 797, 761)):
    ax = fig.add_subplot(gs[1, j]); r = next(r for r in recs if r["q"] == qq); obs = per_period(r)
    _, td = model_terms(r["theta4"], r["kappa"], window="disc"); es = sorted(set(obs) | {e for e, v in td.items() if v[0] > 0.5})
    ax.bar(range(len(es)), [obs.get(e, 0) for e in es], alpha=.6, label="observed"); ax.plot(range(len(es)), [td.get(e, [0])[0] for e in es], "r.", ms=7, label="model")
    ax.set_xticks(range(len(es))); ax.set_xticklabels(es, fontsize=7, rotation=90); ax.set_yscale("log"); ax.set_title("q=%d, θ₄=%.4f, cf %s" % (qq, r["theta4"], r["cf"][:5]), fontsize=9); ax.set_xlabel("quotient period"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "gauss_periods_cf.png"), dpi=130); plt.close()

fig, ax = plt.subplots(1, 3, figsize=(18, 5.2))
ax[0].plot(grid2, cg2, "k-", lw=0.6); ax[0].set_yscale("log"); ax[0].set_xlabel("θ₄"); ax[0].set_ylabel("c(θ₄)"); ax[0].set_title("model count c(θ₄), κ=√(1/6), R=60; c₀=%.1f" % cm[0])
ms = np.arange(1, 32768); ax[1].loglog(ms, absc, ",", color="C0", alpha=0.5); ax[1].loglog(ms[11:], absc[11] * (ms[11:] / 12.0) ** -2, "r--", lw=1, label="m⁻²")
ax[1].set_xlabel("m"); ax[1].set_ylabel("|c_m|"); ax[1].legend(); ax[1].set_title("Fourier coefficients of c(θ₄); Σ|c_m| = %.0f" % Sall)
mm = np.arange(512, 2001); ax[2].plot(mm, mm * mm * cm[512:2001], "k.", ms=2, label="m² c_m"); ax[2].plot(mm, -A1 * np.cos(2 * np.pi * mm * theta_star), "r-", lw=0.6, alpha=0.7, label="−A cos(2πmθ*), A=%.0f, θ*=%.5f" % (A1, theta_star))
ax[2].set_xlabel("m"); ax[2].legend(fontsize=8); ax[2].set_title("tail law, corr %.4f" % c1_)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "gauss_fourier.png"), dpi=130); plt.close()
log("\nwrote gauss_tongue_model.png, gauss_periods_cf.png, gauss_fourier.png, gauss_model_grid.npz")
json.dump(out, open(os.path.join(HERE, "resonance_analysis.json"), "w"), indent=1, default=float)
log("wrote resonance_analysis.json")
