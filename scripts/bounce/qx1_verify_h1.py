"""Skeptical re-check of the qx1-tongues H1 finding (correctness lens).

Claim under test: "the cycle count of qx+1 (odd q = 3..61) does NOT correlate with the Diophantine
proximity P(q) = max_{d<=30} 1/(d^2 ||d theta_q||), theta_q = {log2 q}; it correlates strongly and
negatively with q, drift log2(q/4) and the entropy deficit, and positively with the Crandall-Lagarias
heuristic lambda(q)."  Status claimed: established.

Inputs: qx1_resonance_summary.json (per-q table written by qx1_resonance.py) and qx1_bigwindow.json.

Checks:
  1. reproduce the reported Pearson/Spearman numbers from the JSON (independent code path);
  2. CONFOUND: the d = 1 term of P(q) is 1/||theta_q|| = 1/|k - log2 q| ~ q ln2 / |2^k - q|, i.e. it
     multiplies the trivial-cycle small divisor by q.  Count is anti-correlated with q and correlated
     with 1/|2^k - q|, so the marginal correlation with P can vanish even if the Diophantine part matters.
     -> partial correlation of log(count+1) with log P given log q; OLS log(count+1) ~ log q + log P;
        same with the binary has-cycle indicator; same for P restricted to d = 1 and to d >= 2;
  3. POWER: bootstrap 95% CI of the marginal Pearson r(log(count+1), log P), and the r detectable at
     80% power for n = 30 (Fisher z);
  4. TAUTOLOGY: lambda(q) >= 1 iff |2^k - q| = 1 iff a 1-cycle exists.  Recompute the lambda correlation
     with the exact s = 1 cells removed (lambda_nt) and with q = 3, 5 removed; the count data for q >= 7
     are then identically zero -> no correlation is computable, so the +0.86 rests on an identity;
  5. DISTINCTNESS: drift, entropy deficit and log q are monotone (hence Spearman-identical) on 3..61;
     check and report pairwise Spearman among the three predictors;
  6. SENSITIVITY of the null result to DMAX (10, 30, 100) and to the d-weighting (1/(d^2||d th||),
     1/(d||d th||), tongue-like sum_e 1/(e ||e th||^2) with e <= 30);
  7. does P(q) separate the q = 2^k +- 1 from the q = 2^k +- 3, 5 (the thing a d = 1 proxy would need
     to do to predict the trivial cycle)?  Table of P for |2^k - q| in {1, 3, 5}.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_verify_h1.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
RNG = np.random.default_rng(2026)


def dist_to_int(x: float) -> float:
    return abs(x - round(x))


def P_general(theta: float, dmax: int, weight: str) -> tuple[float, int]:
    best = (-1.0, 0)
    for d in range(1, dmax + 1):
        e = dist_to_int(d * theta)
        if e == 0:
            e = 1e-300
        if weight == "d2":
            v = 1.0 / (d * d * e)
        elif weight == "d1":
            v = 1.0 / (d * e)
        else:
            raise ValueError(weight)
        if v > best[0]:
            best = (v, d)
    return best


def tongue_sum(theta: float, emax: int = 30) -> float:
    tot = 0.0
    for e in range(1, emax + 1):
        de = dist_to_int(e * theta)
        tot += 1.0 / (e * max(de, 1e-12) ** 2)
    return tot


def partial_corr(y, x, z):
    """Pearson partial correlation of y and x given z (all 1-d arrays)."""
    Z = np.column_stack([np.ones_like(z), z])
    ry = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    rx = x - Z @ np.linalg.lstsq(Z, x, rcond=None)[0]
    r = stats.pearsonr(ry, rx)
    n = len(y)
    # t-test with n - 3 dof
    t = r[0] * math.sqrt((n - 3) / max(1e-12, 1 - r[0] ** 2))
    p = 2 * stats.t.sf(abs(t), n - 3)
    return r[0], p


def ols_report(name, y, X, cols):
    X1 = np.column_stack([np.ones(len(y))] + [X[:, i] for i in range(X.shape[1])])
    beta, *_ = np.linalg.lstsq(X1, y, rcond=None)
    resid = y - X1 @ beta
    n, p = X1.shape
    s2 = resid @ resid / (n - p)
    cov = s2 * np.linalg.inv(X1.T @ X1)
    se = np.sqrt(np.diag(cov))
    tvals = beta / se
    pvals = 2 * stats.t.sf(np.abs(tvals), n - p)
    r2 = 1 - resid @ resid / np.sum((y - y.mean()) ** 2)
    print(f"  OLS {name}: R^2 = {r2:.3f}")
    for c, b, s, t, pv in zip(["const"] + cols, beta, se, tvals, pvals):
        print(f"      {c:12s} beta = {b:+.3f}  se = {s:.3f}  t = {t:+.2f}  p = {pv:.4f}")


def main() -> None:
    d = json.load(open(HERE / "qx1_resonance_summary.json", encoding="utf-8"))
    table = d["table"]
    big = {r["q"]: r for r in json.load(open(HERE / "qx1_bigwindow.json", encoding="utf-8"))["results"]}
    qs = np.array([t["q"] for t in table], float)
    theta = np.array([t["theta"] for t in table])
    n_all = np.array([t["n_all"] for t in table], float)
    n_nt = np.array([t["n_nontriv"] for t in table], float)
    P = np.array([t["P"] for t in table])
    P2 = np.array([t["P2"] for t in table])
    lam = np.array([t["lam"] for t in table])
    lam_nt = np.array([t["lam_nontriv"] for t in table])
    drift = np.array([t["drift"] for t in table])
    delta = np.array([t["delta"] for t in table])

    # independent recount from the census file
    n_big = np.array([len(big[int(q)]["cycles"]) for q in qs], float)
    n_big_nt = np.array([sum(1 for c in big[int(q)]["cycles"] if c["s"] >= 2) for q in qs], float)
    print("0. census recount vs summary table: all equal =", bool(np.all(n_big == n_all) and np.all(n_big_nt == n_nt)))
    print("   counts:", n_all.astype(int).tolist())
    print("   nonzero q:", qs[n_all > 0].astype(int).tolist(), " nontrivial nonzero q:", qs[n_nt > 0].astype(int).tolist())

    # independent recompute of theta and P
    theta2 = np.array([math.log2(q) % 1 for q in qs])
    P_re = np.array([P_general(th, 30, "d2")[0] for th in theta2])
    P1_re = np.array([1.0 / dist_to_int(th) for th in theta2])          # d = 1 term only
    P2_re = np.array([max(1.0 / (dd * dd * dist_to_int(dd * th)) for dd in range(2, 31)) for th in theta2])
    print(f"   theta max |diff| = {np.max(np.abs(theta - theta2)):.2e}; P max rel diff = {np.max(np.abs(P - P_re) / P):.2e}; "
          f"P2 max rel diff = {np.max(np.abs(P2 - P2_re) / P2):.2e}")
    print(f"   d* = 1 for {int(np.sum(P1_re >= P_re - 1e-9))} of 30 q (P is the d=1 term 1/||theta|| there)")

    y = np.log(n_all + 1)
    ynt = np.log(n_nt + 1)
    has = (n_all > 0).astype(float)
    lq = np.log(qs)
    lP = np.log(P)
    lP1 = np.log(P1_re)
    lP2 = np.log(P2)
    llam = np.log(lam)

    print("\n1. reproduce marginal correlations (Pearson on log(count+1); Spearman on raw count)")
    for name, x, logx in (("P(q)", P, True), ("P2(q)", P2, True), ("q", qs, True), ("drift", drift, False),
                          ("|drift|", np.abs(drift), False), ("delta", delta, False), ("lambda", lam, True)):
        xx = np.log(x) if logx else x
        pr = stats.pearsonr(y, xx)
        sr = stats.spearmanr(n_all, x)
        print(f"   {name:10s} Pearson {pr[0]:+.3f} (p={pr[1]:.3f})  Spearman {sr[0]:+.3f} (p={sr[1]:.3f})")

    print("\n2. CONFOUND: P's d=1 term is ~ q ln2 / |2^k - q|.  Correlation of log P with log q:")
    print(f"   r(log P, log q) = {stats.pearsonr(lP, lq)[0]:+.3f};  r(log P1, log q) = {stats.pearsonr(lP1, lq)[0]:+.3f}")
    r, p = partial_corr(y, lP, lq)
    print(f"   partial r(log(count+1), log P | log q) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(y, lP1, lq)
    print(f"   partial r(log(count+1), log P1 (d=1 term) | log q) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(y, lP2, lq)
    print(f"   partial r(log(count+1), log P2 (d>=2) | log q) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(has, lP, lq)
    print(f"   partial r(has-cycle, log P | log q) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(ynt, lP, lq)
    print(f"   partial r(log(nontriv+1), log P | log q) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(ynt, lP2, lq)
    print(f"   partial r(log(nontriv+1), log P2 | log q) = {r:+.3f} (p = {p:.4f})")
    ols_report("log(count+1) ~ log q + log P", y, np.column_stack([lq, lP]), ["log q", "log P"])
    ols_report("log(count+1) ~ log q + log P1(d=1)", y, np.column_stack([lq, lP1]), ["log q", "log P1"])
    ols_report("log(count+1) ~ log q + log P2(d>=2)", y, np.column_stack([lq, lP2]), ["log q", "log P2"])
    ols_report("log(count+1) ~ log q + log P1 + log P2", y, np.column_stack([lq, lP1, lP2]), ["log q", "log P1", "log P2"])
    # the exact trivial-cycle divisor as a predictor
    Dtriv = np.array([min(abs(2 ** k - q) for k in (math.floor(math.log2(q)), math.ceil(math.log2(q)))) for q in qs.astype(int)], float)
    print(f"   exact trivial divisor |2^k - q| (nearest k): {Dtriv.astype(int).tolist()}")
    print(f"   check: P1 * |2^k-q| / (q ln2) = {np.round(P1_re * Dtriv / (qs * math.log(2)), 3).tolist()}")
    ols_report("log(count+1) ~ log q + log(1/Dtriv)", y, np.column_stack([lq, -np.log(Dtriv)]), ["log q", "-log D"])

    # logistic on has-cycle
    try:
        from sklearn.linear_model import LogisticRegression  # noqa: F401
        have_sk = True
    except Exception:
        have_sk = False
    print(f"   (sklearn available: {have_sk}; using OLS linear-probability model above instead)")

    print("\n3. POWER of the null result")
    boots = []
    idx = np.arange(len(y))
    for _ in range(5000):
        b = RNG.choice(idx, size=len(idx), replace=True)
        if np.std(y[b]) == 0 or np.std(lP[b]) == 0:
            continue
        boots.append(stats.pearsonr(y[b], lP[b])[0])
    boots = np.array(boots)
    print(f"   bootstrap 95% CI for r(log(count+1), log P): [{np.percentile(boots, 2.5):+.3f}, {np.percentile(boots, 97.5):+.3f}]  (point {stats.pearsonr(y, lP)[0]:+.3f})")
    n = len(y)
    z_crit = stats.norm.ppf(0.975)
    z_pow = stats.norm.ppf(0.80)
    r80 = math.tanh((z_crit + z_pow) / math.sqrt(n - 3))
    print(f"   smallest |r| detectable at 80% power, alpha 0.05, n = {n}: {r80:.2f}  (Fisher z)")
    print(f"   effective information: {int((n_all > 0).sum())} nonzero counts of {n}; nontrivial: {int((n_nt > 0).sum())} nonzero of {n}")

    print("\n4. TAUTOLOGY check on lambda(q)")
    s1_exact = np.array([1.0 if dd == 1 else 0.0 for dd in Dtriv])
    print(f"   lambda >= 1  <->  |2^k - q| = 1: {bool(np.all((lam >= 1) == (Dtriv == 1)))};  q with lambda>=1: {qs[lam >= 1].astype(int).tolist()}")
    print(f"   r(log(count+1), log lambda) = {stats.pearsonr(y, llam)[0]:+.3f}")
    print(f"   r(log(count+1), s1-exact indicator [|2^k-q|=1]) = {stats.pearsonr(y, s1_exact)[0]:+.3f}  (the identity alone)")
    r, p = partial_corr(y, llam, s1_exact)
    print(f"   partial r(log(count+1), log lambda | s1-exact indicator) = {r:+.3f} (p = {p:.4f})")
    r, p = partial_corr(y, llam, lq)
    print(f"   partial r(log(count+1), log lambda | log q) = {r:+.3f} (p = {p:.4f})")
    big_q = qs >= 7
    print(f"   nontrivial counts for q >= 7: {n_nt[big_q].astype(int).tolist()}  -> std = {np.std(n_nt[big_q]):.1f}; correlation with lambda_nt undefined on q >= 7")
    sr = stats.spearmanr(n_nt, lam_nt)
    print(f"   Spearman(nontriv count, lambda_nt), all q: {sr[0]:+.3f} (p={sr[1]:.3f}); rank of lambda_nt at q=3,5: "
          f"{[int(stats.rankdata(-lam_nt)[i]) for i in range(2)]} of 30")
    print(f"   Poisson check (probe's own): sum lambda_nt(q>=7) = {lam_nt[big_q].sum():.2f}, observed 0, P(0) = {math.exp(-lam_nt[big_q].sum()):.4f}")

    print("\n5. DISTINCTNESS of q / drift / delta as predictors")
    print(f"   Spearman(q, drift) = {stats.spearmanr(qs, drift)[0]:+.4f}; Spearman(q, delta) = {stats.spearmanr(qs, delta)[0]:+.4f}; "
          f"Spearman(q, |drift|) = {stats.spearmanr(qs, np.abs(drift))[0]:+.4f}")
    print(f"   delta(3) = {delta[0]:.4f} > delta(5) = {delta[1]:.4f}: entropy deficit is NOT monotone at the two cycle-rich q "
          f"(both have count 4, so Spearman cannot see it)")
    # with the forced s=1 cycles removed, what remains?
    print(f"   nontrivial counts: {n_nt.astype(int).tolist()}")
    for name, x in (("q", qs), ("delta", delta), ("|drift|", np.abs(drift)), ("1/q", 1 / qs), ("rank-of-q", stats.rankdata(qs))):
        sr = stats.spearmanr(n_nt, x)
        print(f"   Spearman(nontriv count, {name}) = {sr[0]:+.3f} (p={sr[1]:.3f})")
    # any monotone decreasing function gives the same; test an arbitrary one
    arb = -np.log(np.log(qs))
    print(f"   Spearman(count, -log log q) = {stats.spearmanr(n_all, arb)[0]:+.3f}  (any decreasing function of q scores the same)")

    print("\n6. SENSITIVITY of the null to the proxy definition")
    for dmax in (5, 10, 30, 100):
        for w in ("d2", "d1"):
            Pv = np.array([P_general(th, dmax, w)[0] for th in theta2])
            pr = stats.pearsonr(y, np.log(Pv))
            sr = stats.spearmanr(n_all, Pv)
            rp, pp = partial_corr(y, np.log(Pv), lq)
            print(f"   dmax={dmax:3d} weight={w}: Pearson {pr[0]:+.3f} (p={pr[1]:.3f}) Spearman {sr[0]:+.3f}  partial|log q {rp:+.3f} (p={pp:.3f})")
    Tv = np.array([tongue_sum(th) for th in theta2])
    pr = stats.pearsonr(y, np.log(Tv))
    rp, pp = partial_corr(y, np.log(Tv), lq)
    print(f"   tongue-like sum_e 1/(e||e th||^2), e<=30: Pearson {pr[0]:+.3f} (p={pr[1]:.3f})  partial|log q {rp:+.3f} (p={pp:.3f})")
    # d >= 2 only variants
    for dmax in (10, 30):
        Pv = np.array([max(1.0 / (dd * dd * dist_to_int(dd * th)) for dd in range(2, dmax + 1)) for th in theta2])
        pr = stats.pearsonr(y, np.log(Pv))
        rp, pp = partial_corr(y, np.log(Pv), lq)
        prn = stats.pearsonr(ynt, np.log(Pv))
        print(f"   d>=2 only, dmax={dmax}: Pearson(all) {pr[0]:+.3f} (p={pr[1]:.3f}) partial|log q {rp:+.3f} (p={pp:.3f}); "
              f"Pearson(nontriv) {prn[0]:+.3f} (p={prn[1]:.3f})")

    print("\n7. Does P(q) separate |2^k - q| = 1 from 3, 5?")
    for Dv in (1, 3, 5):
        sel = Dtriv == Dv
        print(f"   |2^k-q| = {Dv}: q = {qs[sel].astype(int).tolist()}  P = {np.round(P[sel], 1).tolist()}  counts = {n_all[sel].astype(int).tolist()}")
    print("   -> P is a monotone function of q within each |2^k - q| class and overlaps across classes; "
          "the proxy cannot reproduce the exact condition |2^k - q| = 1 without q.")

    # 8. the actual Diophantine quantity that enters each observed cycle
    print("\n8. per-cycle small divisors: E = |k - s log2 q| vs D = |2^k - q^s| = q^s (2^{+-E} - 1)")
    for q in (3, 5):
        for c in big[q]["cycles"]:
            s, k = c["s"], c["k"]
            E = abs(k - s * math.log2(q))
            D = abs(2 ** k - q ** s)
            print(f"   q={q} s={s} k={k:2d} E={E:.4f}  ||s theta||={dist_to_int(s * (math.log2(q) % 1)):.4f}  D={D}  q^s={q**s}")
    print("   -> for q = 3 the s = 2 cycle (-5) has ||2 theta|| = 0.17 (not a close approach) yet D = 1 because 3^2 = 9 is tiny:"
          " the integer divisor D = q^s |2^{E}-1| needs the q^s factor, which no pure function of theta_q has.")


if __name__ == "__main__":
    main()
