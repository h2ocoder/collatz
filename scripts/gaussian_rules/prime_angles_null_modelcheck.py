"""prime_angles_null_modelcheck.py -- sensitivity of the item-4 headline numbers to the tongue model.

prime_angles_null.py used gauss_model_grid.npz (written by item 2: kappa = 1/sqrt6 = 0.4082, R = 60, E = 3000, 4096 points,
its own window/exclusion variant).  Here the same running-mean (c) and block-variance (d) comparisons are redone with the
model exactly as specified for this item (hecke_bias.model_count with 6 -> 4, kappa = 0.405, R = 60, square window
(2R+1)^2, e <= 3000) on a 16384-point grid, against the SAME Cramer replicas (same seed, same construction order), so any
difference is the model alone.  Output: prime_angles_null_modelcheck.log / .json.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/prime_angles_null_modelcheck.py
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles  # noqa: E402

X4 = 4000000; XL = int(X4 * 1.02) + 100; R_NULL = 60; R_IID = 100
rng = np.random.default_rng(20261003 + 4)   # same seed and draw order as prime_angles_null.py -> identical CR replicas
LOG = []; t0 = time.time()


def say(s=""):
    print(s, flush=True); LOG.append(s)


def band(x, q=(5, 95)): return [float(v) for v in np.percentile(x, q)]
def pct(x, v): x = np.asarray(x); return float(min(1.0, 2 * min(np.mean(x <= v), np.mean(x >= v))))
def block_var(x, B): n = len(x) // B; return float(x[:n * B].reshape(n, B).mean(axis=1).var(ddof=1))
def block_var_rows(X, B): n = X.shape[1] // B; return X[:, :n * B].reshape(X.shape[0], n, B).mean(axis=2).var(axis=1, ddof=1)


def model_count_grid(th, kappa, R=60, E=3000):
    th = np.asarray(th, float); tot = np.zeros_like(th); used = np.zeros_like(th); NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * th; d = 2 * np.sin(np.pi * np.abs(x - np.round(x)) / 4); small = d < 1e-12; dd = np.where(small, 1.0, d * d)
        raw = np.where(small, R * R / (4 * e * e * kappa * kappa), (1 - np.exp(-R * R * dd / (e * kappa * kappa))) / (4 * e * dd))
        raw = raw * np.maximum(0.0, 1 - used); used = np.minimum(1.0, used + 4 * e * raw / NWIN); tot += raw
    return tot


P4, T4, A4, B4 = load_angles(X4); N4 = len(P4); N5 = int(np.searchsorted(P4, 400000, "right"))
d2 = np.load(os.path.join(HERE, "gauss_model_grid.npz"), allow_pickle=True); g2, c2 = d2["grid"], d2["cg"]
G = 16384; g1 = (np.arange(G) + 0.5) / G; c1 = model_count_grid(g1, 0.405)
models = {"item2 (kappa %.4f, G %d)" % (float(d2["kappa"]), len(g2)): (g2, c2), "item4 spec (kappa 0.405, square window, G 16384)": (g1, c1)}
say("model check: c_0 = %s ; c(first grid point) = %s" % (", ".join("%.2f" % v[1].mean() for v in models.values()), ", ".join("%.0f" % v[1][0] for v in models.values())))
# rebuild the CR null exactly as prime_angles_null.py (same code path and rng order: CR, then CR3, then CRp, then iid, then perm)
As, Bs = [], []
for a in range(2, math.isqrt(XL) + 1):
    b = np.arange(1, a, dtype=np.int64); n = a * a + b * b; ok = (n <= XL) & ((a + b) % 2 == 1)
    if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
LA = np.concatenate(As); LB = np.concatenate(Bs); LN = LA * LA + LB * LB; o = np.argsort(LN, kind="stable"); LA, LB, LN = LA[o], LB[o], LN[o]
LT = (-4.0 * np.arctan2(LB.astype(float), LA.astype(float)) / math.pi) % 1.0
not3 = ~((LA % 3 == 0) & (LB % 3 == 0))


def cramer(mask):
    idx0 = np.nonzero(mask & (LN <= X4))[0]; SN_, ST_ = LN[idx0], LT[idx0]
    hq = np.maximum(200.0, 0.05 * SN_); lo_n = np.maximum(SN_ - hq, 5.0); hi_n = np.minimum(SN_ + hq, float(X4))
    npr = np.searchsorted(P4, hi_n, "right") - np.searchsorted(P4, lo_n, "left"); nS = np.searchsorted(SN_, hi_n, "right") - np.searchsorted(SN_, lo_n, "left")
    Q_ = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1)); T_ = np.empty((R_NULL, N4))
    for r in range(R_NULL):
        idx = np.nonzero(rng.random(len(SN_)) < Q_)[0]; T_[r] = ST_[idx[:N4]]
    return T_


TS = cramer(np.ones(len(LN), bool)); T3 = cramer(not3)
OUT = {}
for name, (g, c) in models.items():
    C4 = np.interp(T4, g, c, period=1.0); c0 = float(c.mean()); CS = np.interp(TS, g, c, period=1.0); C3 = np.interp(T3, g, c, period=1.0)
    Ns4 = np.arange(1, N4 + 1); run_p = np.cumsum(C4) / Ns4; run_l = np.cumsum(CS, axis=1) / Ns4; run_3 = np.cumsum(C3, axis=1) / Ns4
    say("\n--- %s: c_0 = %.2f, mean c(primes) = %.2f ---" % (name, c0, C4.mean()))
    say("  running mean - c_0:   N | primes | CR mean [5,95] p | CR3 mean [5,95] p")
    res = {}
    for n in (60, 1000, 16000, N4):
        i = n - 1; res[n] = dict(primes=float(run_p[i] - c0), CR=float(run_l[:, i].mean() - c0), CR_band=[v - c0 for v in band(run_l[:, i])], p_CR=pct(run_l[:, i], run_p[i]), CR3=float(run_3[:, i].mean() - c0), CR3_band=[v - c0 for v in band(run_3[:, i])], p_CR3=pct(run_3[:, i], run_p[i]))
        say("  %7d | %+7.2f | %+7.2f [%+7.2f, %+7.2f] %.2f | %+7.2f [%+7.2f, %+7.2f] %.2f" % (n, res[n]["primes"], res[n]["CR"], *res[n]["CR_band"], res[n]["p_CR"], res[n]["CR3"], *res[n]["CR3_band"], res[n]["p_CR3"]))
    bv = {}
    say("  block-mean variance ratio primes / CR [band] p ; / CR3 p   (norm <= 4e6)")
    for B in (100, 300, 1000):
        v = block_var(C4, B); vl = block_var_rows(CS, B); v3 = block_var_rows(C3, B)
        bv[B] = dict(ratio_CR=float(v / vl.mean()), band_CR=[float(b / vl.mean()) for b in band(vl)], p_CR=pct(vl, v), ratio_CR3=float(v / v3.mean()), p_CR3=pct(v3, v))
        say("  B = %5d: %.3f [%.3f, %.3f] p = %.2f ; CR3 %.3f p = %.2f" % (B, bv[B]["ratio_CR"], *bv[B]["band_CR"], bv[B]["p_CR"], bv[B]["ratio_CR3"], bv[B]["p_CR3"]))
    OUT[name] = dict(c0=c0, running_mean=res, block=bv)
with open(os.path.join(HERE, "prime_angles_null_modelcheck.json"), "w") as f: json.dump(OUT, f, indent=1)
with open(os.path.join(HERE, "prime_angles_null_modelcheck.log"), "w", encoding="utf-8") as f: f.write("\n".join(LOG) + "\n")
say("[%.0f s]" % (time.time() - t0))
