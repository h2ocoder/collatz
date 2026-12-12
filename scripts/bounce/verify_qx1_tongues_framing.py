"""Skeptical re-check of the probe claim "H1 refuted: qx+1 cycle count does not correlate with
Diophantine proximity P(q) of theta_q = {log2 q}; it correlates with q / drift / entropy deficit and
with the Crandall-Lagarias heuristic lambda(q)".

Everything is recomputed from scratch (own necklace / continued-fraction / proximity code) using only
the census file qx1_bigwindow.json (cycles with min|n| <= 10^7, odd q = 3..61) produced earlier by
qx1_bigwindow.py.  Checks, in order:

  0. reproduce the headline numbers of qx1_resonance.log (Pearson / Spearman / Mann-Whitney);
  1. the three "controls" q, drift = log2(q/4), entropy deficit 1 - h(1/log2 q) are monotone
     transforms of one another -> identical Spearman, i.e. ONE predictor reported three times;
  2. lambda(q) contains EXACT terms: for s = 1 a cycle exists iff |2^k - q| = 1, and then the
     s = 1 cell contributes exactly lambda = 1.  Decompose lambda = lambda_exact + lambda_heur and
     re-correlate; also correlate the count with the bare indicator [|2^k - q| = 1];
  3. calibration (not just correlation): sum lambda vs observed, by stratum (s = 1 / s >= 2,
     q = 3, 5 / q >= 7), with Poisson tail probabilities;
  4. does the Crandall-Lagarias heuristic ITSELF predict zero correlation between the count and
     P(q)?  Simulate counts ~ Poisson(lambda_q) and read off the distribution of Spearman(count, P)
     and Spearman(count, q).  If the known heuristic already implies "no correlation with P",
     the negative result is a corollary, not a new fact;
  5. confidence interval (Fisher z) of the P-correlations at n = 30: what effect sizes are excluded;
  6. relative vs absolute closeness: P(q) is driven by ||s theta|| ~ |2^k - q^s| / q^s (relative),
     whereas integrality needs the ABSOLUTE divisor |2^k - q^s| to be small; table of the ten
     "P > 5, no cycle" q with their absolute divisors;
  7. census-completeness check: the value cap of the census vs the largest element a cycle with
     min|n| <= 10^7 and s odd steps could have (q^s * 10^7), for the s-range the heuristic cares about.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_qx1_tongues_framing.py
Figure: verify_qx1_tongues_framing.png
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
mp.mp.dps = 50
LN2 = math.log(2)
RNG = np.random.default_rng(2026)
DMAX = 30
SMAX = 400


# ----------------------------------------------------------------------------- own helpers
def mobius(n: int) -> int:
    if n == 1:
        return 1
    res, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            res = -res
        p += 1
    return -res if m > 1 else res


def lyndon_count(k: int, s: int) -> int:
    """Primitive binary necklaces of length k with s ones = cycles of exact period k, s odd steps."""
    g = math.gcd(k, s)
    return sum(mobius(d) * math.comb(k // d, s // d) for d in range(1, g + 1) if g % d == 0) // k


def dist_int(x: float) -> float:
    return abs(x - round(x))


def h2(p: float) -> float:
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


def lam_cells(q: int, smax: int = SMAX):
    """(s, sign, k, D, N, lam, Hbound) for every forced cell."""
    x = mp.log(q) / mp.log(2)
    out = []
    for s in range(1, smax + 1):
        sx = s * x
        km = int(mp.floor(sx))
        for sign, k in ((+1, km + 1), (-1, km)):
            D = abs(2 ** k - q ** s)
            N = lyndon_count(k, s)
            lam = math.exp(math.log(N) - math.log(D)) if N > 0 else 0.0
            E = float(abs(k - sx))
            H = s / (q * LN2 * E) if E > 0 else float("inf")
            out.append((s, sign, k, D, N, lam, H))
    return out


def fisher_ci(r: float, n: int, alpha: float = 0.05):
    z = math.atanh(r)
    se = 1 / math.sqrt(n - 3)
    zc = stats.norm.ppf(1 - alpha / 2)
    return math.tanh(z - zc * se), math.tanh(z + zc * se)


# ----------------------------------------------------------------------------- data
big = json.load(open(HERE / "qx1_bigwindow.json", encoding="utf-8"))
M, VCAP, SCAP = big["M"], big["value_cap"], big["step_cap"]
rows = []
for r in big["results"]:
    q = r["q"]
    x = float(mp.log(q) / mp.log(2))
    theta = x - math.floor(x)
    prox = [(1.0 / (d * d * dist_int(d * theta)), d) for d in range(1, DMAX + 1)]
    P, dstar = max(prox)
    P2, dstar2 = max(p for p in prox if p[1] >= 2)
    cells = lam_cells(q)
    lam = sum(c[5] for c in cells)
    lam_s1 = sum(c[5] for c in cells if c[0] == 1)
    lam_nt = lam - lam_s1
    lam_exact = sum(1.0 for c in cells if c[0] == 1 and c[3] == 1)      # provable 1-cycles
    lam_s1_bogus = lam_s1 - lam_exact                                   # s=1 mass on D>1: impossible cycles
    kq = round(x)
    mers = abs(2 ** kq - q) == 1
    cyc = r["cycles"]
    rows.append(dict(q=q, theta=theta, P=P, dstar=dstar, P2=P2, dstar2=dstar2,
                     n=len(cyc), n_nt=sum(1 for c in cyc if c["s"] >= 2),
                     n_s1=sum(1 for c in cyc if c["s"] == 1),
                     lam=lam, lam_s1=lam_s1, lam_nt=lam_nt, lam_exact=lam_exact, lam_s1_bogus=lam_s1_bogus,
                     lam_heur=lam - lam_exact, mers=mers, Dq=abs(2 ** kq - q),
                     drift=math.log2(q / 4), delta=1 - h2(1 / x), cells=cells))
rows.sort(key=lambda r: r["q"])
qs = np.array([r["q"] for r in rows], float)
n = np.array([r["n"] for r in rows], float)
nnt = np.array([r["n_nt"] for r in rows], float)
P = np.array([r["P"] for r in rows])
P2 = np.array([r["P2"] for r in rows])
lam = np.array([r["lam"] for r in rows])
lam_nt = np.array([r["lam_nt"] for r in rows])
lam_exact = np.array([r["lam_exact"] for r in rows])
lam_heur = np.array([r["lam_heur"] for r in rows])
mers = np.array([r["mers"] for r in rows], float)
drift = np.array([r["drift"] for r in rows])
delta = np.array([r["delta"] for r in rows])
N = len(rows)

print(f"census: {N} odd q in [{int(qs[0])},{int(qs[-1])}], cycles with min|n| <= {M:.0e}; "
      f"value cap {VCAP:.1e}, step cap {SCAP}")
print(f"total cycles {int(n.sum())}, nontrivial (s>=2) {int(nnt.sum())}, 1-cycles {int(n.sum()-nnt.sum())}")


def rep(name, y, x, logx=True):
    xx = np.log(x) if logx else x
    pr = stats.pearsonr(np.log(y + 1), xx)
    sr = stats.spearmanr(y, x)
    print(f"  {name:36s} Pearson(log(n+1),{'log ' if logx else ''}x) = {pr[0]:+.3f} (p={pr[1]:.3f})"
          f"   Spearman = {sr[0]:+.3f} (p={sr[1]:.3f})")
    return pr[0], sr[0]


# ----------------------------------------------------------------------------- 0. reproduce
print("\n[0] headline reproduction (claim: P +0.060/+0.198; q -0.767; drift -0.767; delta -0.747; lambda +0.861/+0.757)")
rep("P(q), d<=30", n, P)
rep("P2(q), 2<=d<=30", n, P2)
rep("q", n, qs)
rep("drift log2(q/4)", n, drift, logx=False)
rep("entropy deficit", n, delta, logx=False)
rep("lambda(q)", n, lam)
rep("nontrivial count vs P(q)", nnt, P)
has = n > 0
mw = stats.mannwhitneyu(P[has], P[~has], alternative="two-sided")
print(f"  Mann-Whitney P | cycle vs none: U={mw[0]:.0f} p={mw[1]:.3f}   (claim p=0.170)")
print(f"  cycle-bearing q: {[int(q) for q, h in zip(qs, has) if h]};  q with |2^k-q|=1: {[int(q) for q, m in zip(qs, mers) if m]}")

# ----------------------------------------------------------------------------- 1. one predictor, three names
print("\n[1] are q, drift, entropy-deficit distinct predictors?")
rq, rd, rdel = stats.rankdata(qs), stats.rankdata(drift), stats.rankdata(delta)
print(f"  ranks(q) == ranks(drift): {np.array_equal(rq, rd)};  ranks(q) == ranks(delta): {np.array_equal(rq, rdel)}")
print(f"  Spearman(count, q) = {stats.spearmanr(n, qs)[0]:+.3f}, (count, drift) = {stats.spearmanr(n, drift)[0]:+.3f}, "
      f"(count, delta) = {stats.spearmanr(n, delta)[0]:+.3f}  -> identical by construction (monotone in q)")
print(f"  Pearson(log q, drift) = {stats.pearsonr(np.log(qs), drift)[0]:.4f} (drift = log2 q - 2 exactly), "
      f"Pearson(log q, delta) = {stats.pearsonr(np.log(qs), delta)[0]:.4f}")

# ----------------------------------------------------------------------------- 2. tautological part of lambda
print("\n[2] lambda(q) decomposition: exact 1-cycle terms vs heuristic remainder")
print(f"  sum lambda_exact (s=1, D=1) = {lam_exact.sum():.0f} = number of q with |2^k-q| = 1 = observed 1-cycles {int((n-nnt).sum())}")
print(f"  sum of s=1 mass on D>1 cells (cycles provably impossible) = {sum(r['lam_s1_bogus'] for r in rows):.2f}")
print(f"  sum lambda_heur (everything except exact s=1) = {lam_heur.sum():.2f} vs observed nontrivial {int(nnt.sum())}")
rep("count vs indicator [|2^k-q|=1]", n, mers, logx=False)
rep("count vs lambda_exact + 0 (same thing)", n, lam_exact, logx=False)
rep("count vs lambda_heur (no exact terms)", n, lam_heur)
rep("count vs lambda (full)", n, lam)
rep("nontrivial count vs lambda_nt", nnt, lam_nt)
keep = qs >= 7
print(f"  restricted to q >= 7 ({keep.sum()} maps; all counts in {{0,1}}, all cycles are 1-cycles):")
pb = stats.pointbiserialr(n[keep], np.log(P[keep]))
print(f"    point-biserial(count, log P)      = {pb[0]:+.3f} (p={pb[1]:.3f})")
pb = stats.pointbiserialr(n[keep], np.log(lam_heur[keep]))
print(f"    point-biserial(count, log lam_heur) = {pb[0]:+.3f} (p={pb[1]:.3f})  <- heuristic part has no signal there either")
pb = stats.pointbiserialr(n[keep], mers[keep])
print(f"    point-biserial(count, [|2^k-q|=1]) = {pb[0]:+.3f}  (exact)")
print(f"  leave-out q=3,5: Spearman(count, lambda) = {stats.spearmanr(n[keep], lam[keep])[0]:+.3f}, "
      f"Spearman(count, q) = {stats.spearmanr(n[keep], qs[keep])[0]:+.3f} (p={stats.spearmanr(n[keep], qs[keep])[1]:.3f}), "
      f"Spearman(count, P) = {stats.spearmanr(n[keep], P[keep])[0]:+.3f}")

# ----------------------------------------------------------------------------- 3. calibration
print("\n[3] calibration of the Crandall-Lagarias heuristic (sum lambda vs observed)")
def ptail(obs, lamsum):
    # two-sided-ish: P(X <= obs) if obs < lam else P(X >= obs)
    if obs <= lamsum:
        return stats.poisson.cdf(obs, lamsum)
    return stats.poisson.sf(obs - 1, lamsum)
strata = [
    ("all cells, all q", lam.sum(), n.sum()),
    ("s>=2, all q", lam_nt.sum(), nnt.sum()),
    ("s>=2, q=3,5", lam_nt[~keep].sum(), nnt[~keep].sum()),
    ("s>=2, q>=7", lam_nt[keep].sum(), nnt[keep].sum()),
    ("s=1, D>1 (impossible)", sum(r["lam_s1_bogus"] for r in rows), 0),
]
for name, ls, ob in strata:
    print(f"  {name:26s} sum lambda = {ls:6.2f}   observed = {int(ob):3d}   Poisson tail p = {ptail(ob, ls):.3f}")

# ----------------------------------------------------------------------------- 4. does the heuristic predict no P-correlation?
print("\n[4] simulate counts ~ Poisson(lambda_q) under the Crandall-Lagarias model itself (10000 draws)")
NS = 10000
sp_P, sp_q, sp_lam, pe_P = [], [], [], []
for _ in range(NS):
    c = RNG.poisson(lam)
    if c.std() == 0:
        continue
    sp_P.append(stats.spearmanr(c, P)[0])
    sp_q.append(stats.spearmanr(c, qs)[0])
    sp_lam.append(stats.spearmanr(c, lam)[0])
    pe_P.append(stats.pearsonr(np.log(c + 1), np.log(P))[0])
sp_P, sp_q, sp_lam, pe_P = map(np.array, (sp_P, sp_q, sp_lam, pe_P))
obs_spP, obs_spq, obs_splam, obs_peP = (stats.spearmanr(n, P)[0], stats.spearmanr(n, qs)[0],
                                        stats.spearmanr(n, lam)[0], stats.pearsonr(np.log(n + 1), np.log(P))[0])
for name, arr, obs in (("Spearman(count, P)", sp_P, obs_spP), ("Pearson(log(n+1), log P)", pe_P, obs_peP),
                       ("Spearman(count, q)", sp_q, obs_spq), ("Spearman(count, lambda)", sp_lam, obs_splam)):
    lo, hi = np.percentile(arr, [2.5, 97.5])
    print(f"  {name:26s} model median {np.median(arr):+.3f}  95% [{lo:+.3f}, {hi:+.3f}]   observed {obs:+.3f}"
          f"   P(model <= obs) = {(arr <= obs).mean():.3f}")
# same under the nontrivial-only model (exact terms removed): Poisson(lam_heur)
sp_P2 = []
for _ in range(NS):
    c = RNG.poisson(lam_heur) + mers.astype(int)     # exact 1-cycles added deterministically
    sp_P2.append(stats.spearmanr(c, P)[0])
sp_P2 = np.array(sp_P2)
lo, hi = np.percentile(sp_P2, [2.5, 97.5])
print(f"  Spearman(count, P) with exact 1-cycles deterministic + Poisson(lam_heur): median {np.median(sp_P2):+.3f} "
      f"95% [{lo:+.3f}, {hi:+.3f}]")

# ----------------------------------------------------------------------------- 5. CI of the null result
print("\n[5] what the n=30 null result excludes (Fisher-z 95% CI)")
for name, r in (("Pearson(log(n+1), log P)", obs_peP), ("Spearman(count, P)", obs_spP),
                ("Spearman(nontrivial, P)", stats.spearmanr(nnt, P)[0])):
    lo, hi = fisher_ci(r, N)
    print(f"  {name:26s} r = {r:+.3f}   95% CI [{lo:+.3f}, {hi:+.3f}]")

# ----------------------------------------------------------------------------- 6. relative vs absolute
print("\n[6] relative (P) vs absolute (|2^k - q^s|) closeness for the 'P > 5 and no cycle' maps")
print("   q   P(q)  d*   k   |2^k - q^d*|   q^d*     ||d* theta||   lambda(cell)   note")
for r in rows:
    if r["P"] > 5 and r["n"] == 0:
        d = r["dstar"]
        x = math.log2(r["q"])
        k = round(d * x)
        D = abs(2 ** k - r["q"] ** d)
        cell = next((c for c in r["cells"] if c[0] == d and c[2] == k), None)
        lamc = cell[5] if cell else float("nan")
        print(f"  {r['q']:3d} {r['P']:6.1f} {d:3d} {k:3d} {D:13d} {r['q']**d:8d}   {dist_int(d*r['theta']):.4f}       {lamc:.3f}"
              f"      {'relative gap small, absolute divisor ' + str(D) + ' > 1'}")
print("  for comparison, the cycle-bearing q (all s=1, D=1):", [(r["q"], r["Dq"]) for r in rows if r["n"] > 0])
print("  so P(q) ~ q^s/|2^k - q^s| rewards RELATIVE closeness; an integer s-cycle needs |2^k - q^s| to divide a numerator")
print("  of size ~ q^s, i.e. ABSOLUTE smallness, which is exactly the Crandall 1978 / Lagarias 1985 divisor.")

# ----------------------------------------------------------------------------- 7. census completeness
print("\n[7] census completeness: value cap vs q^s * M (worst-case largest element of a cycle with min <= M)")
print("   q   largest s with q^s*M <= cap   sum lambda over cells with s beyond that (cells the census could not certify)")
for r in rows:
    q = r["q"]
    smax_ok = max(s for s in range(1, 400) if q ** s * M <= VCAP)
    lost = sum(c[5] for c in r["cells"] if c[0] > smax_ok)
    hb = sum(c[5] for c in r["cells"] if c[6] > M)
    if r["q"] in (3, 5, 7, 11, 61) or lost > 0.01:
        print(f"  {q:3d}   {smax_ok:3d}    {lost:.2e}   (cells with H-bound > M: {hb:.2e})")

# ----------------------------------------------------------------------------- figure
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
ax = axes[0]
ax.hist(sp_P, bins=40, color="0.7", label="Poisson(λ) model draws")
ax.axvline(obs_spP, color="tab:red", lw=2, label=f"observed {obs_spP:+.2f}")
ax.set_xlabel("Spearman(count, P(q))"); ax.set_title("The heuristic itself predicts ~no P-correlation"); ax.legend(fontsize=8)
ax = axes[1]
ax.hist(sp_q, bins=40, color="0.7", label="Poisson(λ) model draws")
ax.axvline(obs_spq, color="tab:red", lw=2, label=f"observed {obs_spq:+.2f}")
ax.set_xlabel("Spearman(count, q)"); ax.set_title("...and predicts the negative q-correlation"); ax.legend(fontsize=8)
ax = axes[2]
for r in rows:
    col = "tab:red" if r["mers"] else ("tab:blue" if r["n"] else "0.6")
    ax.scatter(r["lam_heur"], r["n_nt"] + RNG.uniform(-0.06, 0.06), color=col, s=40)
    ax.annotate(str(r["q"]), (r["lam_heur"], r["n_nt"]), textcoords="offset points", xytext=(3, 3), fontsize=7)
xx = np.logspace(-2.5, 1, 50); ax.plot(xx, xx, "k--", lw=0.8)
ax.set_xscale("log"); ax.set_xlabel("λ with exact s=1 terms removed"); ax.set_ylabel("nontrivial cycles observed")
ax.set_title("Heuristic part: all signal is q = 3, 5; q ≥ 7 over-predicted")
fig.tight_layout(); fig.savefig(HERE / "verify_qx1_tongues_framing.png", dpi=120)
print(f"\nfigure: {HERE / 'verify_qx1_tongues_framing.png'}")
