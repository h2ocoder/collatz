"""Does the resonance-tongue picture predict cycle richness of the integer qx+1 maps?

Input:  qx1_cycles.json (window |n| <= 20000 census, T and accelerated forms) and, if present,
        qx1_bigwindow.json (complete census of cycles with min|n| <= 10^7).

For each odd q = 3..61:
  * theta_q = {log2 q}, its continued fraction, convergents and intermediate fractions;
  * Diophantine proximity P(q) = max_{1<=d<=30} 1/(d^2 ||d theta_q||) (and P2 with d >= 2);
  * drift log2(q/4), |drift|, and the entropy deficit delta(q) = 1 - h(1/log2 q), where h is the
    binary entropy -- the exponential rate at which parity words of a would-be cycle are suppressed;
  * the Crandall/Lagarias cycle heuristic, which is the integer analogue of the tongue model:
        lambda(q) = sum_{s>=1} sum_{sign} N(k_sign(s), s) / |2^{k_sign(s)} - q^s|
    with k_+(s) = ceil(s log2 q) (positive cycles), k_-(s) = floor(s log2 q) (negative cycles) and
    N(k, s) the number of binary necklaces of length k with s ones (Burnside).  Every cycle with
    s odd steps has k = k_sign(s) exactly, because the closure identity
        k - s log2 q = sum_i log2(1 + 1/(q n_i))        (n_i the odd elements)
    forces 0 < |k - s log2 q| < s/(q*min|n|*ln 2) < 1/ln2 ... < 1.  The identity is the integer
    version of 'rotation by theta_q plus a bounded kick' and is verified numerically on every cycle.
    It also gives min|n| < H_sign(s) := s / (q ln2 |k_sign(s) - s log2 q|), so the heuristic's
    expected number of cycles with min|n| > M is sum over s with H_sign(s) > M -- reported as the
    window-completeness estimate.

Tests:
  H1  cycle count vs P(q): Pearson on log(count+1) vs log P, Spearman, Mann-Whitney (cycles vs none);
      controls: q, drift, |drift|, entropy deficit, and the heuristic lambda(q).
  H2  for every cycle, is the reduced k/s a convergent or intermediate fraction of log2 q?
      Baseline: the same question for the forced pairs (s, k_sign(s)), s = 1..60.
  H3  are the odd-step counts s multiples of the dominant tongue denominator d*(q)?  (q = 5: d* = 3.)
  Model: Poisson log-likelihood of the observed per-q counts under lambda(q), compared with a
      permutation null that reassigns the fractional parts theta_q among the 30 maps (keeping the
      integer part of log2 q, hence the entropy/drift factor).

Figure: qx1_resonance.png (count vs P(q); theta_q on [0,1) with counts; observed vs heuristic;
        per-(s, sign) heuristic for q = 3, 5, 7, 11 with observed cycles).

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_resonance.py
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
mp.mp.dps = 60
LN2 = math.log(2)
SMAX = 400          # odd steps summed in the heuristic
DMAX = 30           # denominators in P(q)
RNG = np.random.default_rng(12345)


# ----------------------------------------------------------------------------- number theory
def cf_terms(x: mp.mpf, n: int = 25) -> list[int]:
    a = []
    y = x
    for _ in range(n):
        ai = int(mp.floor(y))
        a.append(ai)
        frac = y - ai
        if frac == 0:
            break
        y = 1 / frac
    return a


def convergents(a: list[int]) -> list[Fraction]:
    p0, q0, p1, q1 = 0, 1, 1, 0
    out = []
    for ai in a:
        p0, q0, p1, q1 = p1, q1, ai * p1 + p0, ai * q1 + q0
        out.append(Fraction(p1, q1))
    return out


def intermediates(a: list[int]) -> list[Fraction]:
    """(p_{i-1} + j p_i)/(q_{i-1} + j q_i), 1 <= j < a_{i+1}."""
    ps, qs = [0, 1], [1, 0]          # p_{-2}, p_{-1}; q_{-2}, q_{-1}
    for ai in a:
        ps.append(ai * ps[-1] + ps[-2])
        qs.append(ai * qs[-1] + qs[-2])
    out = []
    # convergent i lives at index i+2
    for i in range(len(a) - 1):
        for j in range(1, a[i + 1]):
            out.append(Fraction(ps[i + 1] + j * ps[i + 2], qs[i + 1] + j * qs[i + 2]))
    return out


def dist_to_int(x: float) -> float:
    return abs(x - round(x))


def mobius(n: int) -> int:
    if n == 1:
        return 1
    result, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            result = -result
        p += 1
    if m > 1:
        result = -result
    return result


def necklaces(k: int, s: int) -> int:
    """Number of PRIMITIVE binary necklaces (Lyndon words) of length k with s ones:
    (1/k) sum_{d | gcd(k,s)} mu(d) C(k/d, s/d).  Each T-cycle of exact period k with s odd
    elements corresponds to exactly one of these."""
    g = math.gcd(k, s)
    tot = 0
    for d in range(1, g + 1):
        if g % d == 0:
            tot += mobius(d) * math.comb(k // d, s // d)
    return tot // k


def totient(n: int) -> int:
    result, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            result -= result // p
        p += 1
    if m > 1:
        result -= result // m
    return result


def binary_entropy(p: float) -> float:
    return -p * math.log2(p) - (1 - p) * math.log2(1 - p)


# ----------------------------------------------------------------------------- per-q data
def heuristic(q: int, smax: int = SMAX) -> dict:
    x = mp.log(q) / mp.log(2)
    rows = []
    for s in range(1, smax + 1):
        sx = s * x
        kminus = int(mp.floor(sx))
        kplus = kminus + 1
        qs_ = q ** s
        for sign, k in ((1, kplus), (-1, kminus)):
            D = abs(2 ** k - qs_)
            E = float(abs(k - sx))
            N = necklaces(k, s)
            lam = math.exp(math.log(N) - math.log(D)) if N > 0 else 0.0
            H = s / (q * LN2 * E)
            rows.append({"s": s, "k": k, "sign": sign, "D": D, "E": E, "N": N, "lam": lam, "H": H})
    return {"rows": rows, "lam_total": sum(r["lam"] for r in rows),
            "lam_nontrivial": sum(r["lam"] for r in rows if r["s"] >= 2)}


def heuristic_null(q: int, theta_prime: float, smax: int = 200) -> tuple[float, float]:
    """Null version of the heuristic: keep the entropy factor N(k_sign(s), s)/q^s of the TRUE q
    (k_sign(s) from the true log2 q) but replace the small-divisor factor by the one a map with
    rotation number theta_prime would have:  E'_+(s) = 1 - {s theta'},  E'_-(s) = {s theta'},
    D'_+ = q^s (2^{E'_+} - 1),  D'_- = q^s (1 - 2^{-E'_-}).
    Returns (total over s >= 1, total over s >= 2)."""
    x = math.log2(q)
    tot = tot2 = 0.0
    for s in range(1, smax + 1):
        sx = s * x
        kminus = math.floor(sx)
        kplus = kminus + 1
        frac = (s * theta_prime) % 1.0
        for k, E, dfac in ((kplus, 1.0 - frac, lambda e: 2 ** e - 1), (kminus, frac, lambda e: 1 - 2 ** (-e))):
            if E < 1e-12:
                E = 1e-12
            N = necklaces(k, s)
            if N == 0:
                continue
            logD = s * math.log(q) + math.log(dfac(E))
            lam = math.exp(math.log(N) - logD)
            tot += lam
            if s >= 2:
                tot2 += lam
    return tot, tot2


def main() -> None:
    data = json.load(open(HERE / "qx1_cycles.json", encoding="utf-8"))
    window = data["window"]
    byq = {}
    for res in data["results"]:
        if res["form"] == "T":
            byq[res["q"]] = res
    big = None
    if (HERE / "qx1_bigwindow.json").exists():
        big = {r["q"]: r for r in json.load(open(HERE / "qx1_bigwindow.json", encoding="utf-8"))["results"]}

    qs = sorted(byq)
    table = []
    all_cycles = []
    for q in qs:
        x = mp.log(q) / mp.log(2)
        xf = float(x)
        theta = float(x - mp.floor(x))
        a = cf_terms(x, 20)
        conv = convergents(a)
        inter = intermediates(a)
        prox = [(1.0 / (d * d * dist_to_int(d * theta)), d) for d in range(1, DMAX + 1)]
        P, dstar = max(prox)
        P2, dstar2 = max(p for p in prox if p[1] >= 2)
        heur = heuristic(q)
        cyc = byq[q]["cycles"]
        if big is not None and q in big:
            cyc_census = big[q]["cycles"]
            census_M = big[q].get("M", 10**7) if "M" in big[q] else 10**7
        else:
            cyc_census = [c for c in cyc if c["min_abs"] <= window]
            census_M = window
        n_all = len(cyc_census)
        n_pos = sum(1 for c in cyc_census if c["sign"] > 0)
        n_neg = n_all - n_pos
        n_1000 = sum(1 for c in cyc_census if c["min_abs"] <= 1000)
        n_nontriv = sum(1 for c in cyc_census if c["s"] >= 2)
        drift = math.log2(q / 4)
        delta = 1 - binary_entropy(1 / xf)
        missed_M = sum(r["lam"] for r in heur["rows"] if r["H"] > census_M)
        missed_20k = sum(r["lam"] for r in heur["rows"] if r["H"] > window)
        for c in cyc_census:
            s, k = c["s"], c["k"]
            fr = Fraction(k, s)
            odd = [n for n in c["elements"] if n % 2]
            kick = sum(math.log2(1 + 1 / (q * n)) for n in odd)
            E = k - s * xf
            Hmean = s / sum(1 / abs(n) for n in odd)
            Hpred = s / (q * LN2 * abs(E))
            all_cycles.append({
                "q": q, "s": s, "k": k, "sign": c["sign"], "min_abs": c["min_abs"],
                "k_over_s": fr, "is_conv": fr in conv, "is_inter": fr in inter,
                "E": E, "kick_sum": kick, "identity_err": abs(kick - E),
                "D": abs(2 ** k - q ** s), "dirichlet": s * abs(E),
                "harm_mean": Hmean, "harm_pred": Hpred,
                "s_mult_dstar": (s % dstar == 0), "dstar": dstar,
            })
        table.append({
            "q": q, "log2q": xf, "theta": theta, "cf": a[:10], "P": P, "dstar": dstar, "P2": P2, "dstar2": dstar2,
            "n_all": n_all, "n_pos": n_pos, "n_neg": n_neg, "n_1000": n_1000, "n_nontriv": n_nontriv,
            "n_reached_20k": len(cyc), "div_frac_20k": byq[q]["div_fraction"],
            "drift": drift, "absdrift": abs(drift), "delta": delta,
            "lam": heur["lam_total"], "lam_nontriv": heur["lam_nontrivial"],
            "missed_M": missed_M, "missed_20k": missed_20k, "census_M": census_M,
            "top_cells": sorted(heur["rows"], key=lambda r: -r["lam"])[:4],
            "sk": sorted((c["sign"] * c["min_abs"], c["s"], c["k"]) for c in cyc_census),
        })

    # ------------------------------------------------------------------ print per-q table
    print(f"census: cycles with min|n| <= {table[0]['census_M']}; window census |n| <= {window}")
    print(" q  log2q   theta   P(q)  d*   P2  d2  cyc pos neg <=1e3 nontriv  div20k  drift  delta   lam   lam_nt  miss_M   cf")
    for t in table:
        print(f"{t['q']:2d} {t['log2q']:6.3f} {t['theta']:6.3f} {t['P']:6.2f} {t['dstar']:2d} {t['P2']:5.2f} {t['dstar2']:2d} "
              f"{t['n_all']:4d} {t['n_pos']:3d} {t['n_neg']:3d} {t['n_1000']:5d} {t['n_nontriv']:6d}  "
              f"{t['div_frac_20k']:.4f} {t['drift']:6.3f} {t['delta']:.4f} {t['lam']:6.3f} {t['lam_nontriv']:6.3f} "
              f"{t['missed_M']:.1e}  {t['cf']}")
    print("\ncycles (sign*min, s, k):")
    for t in table:
        if t["sk"]:
            print(f"  q={t['q']:2d}: {t['sk']}")

    # ------------------------------------------------------------------ H1
    n = np.array([t["n_all"] for t in table], float)
    nnt = np.array([t["n_nontriv"] for t in table], float)
    P = np.array([t["P"] for t in table])
    P2 = np.array([t["P2"] for t in table])
    lam = np.array([t["lam"] for t in table])
    lamnt = np.array([t["lam_nontriv"] for t in table])
    qarr = np.array(qs, float)
    drift = np.array([t["drift"] for t in table])
    absdrift = np.abs(drift)
    delta = np.array([t["delta"] for t in table])

    def corr_report(name, yv, xv, logx=True):
        xx = np.log(xv) if logx else xv
        pr = stats.pearsonr(np.log(yv + 1), xx)
        sr = stats.spearmanr(yv, xv)
        print(f"  {name:38s} Pearson(log(n+1), {'log ' if logx else ''}x) = {pr[0]:+.3f} (p={pr[1]:.3f})   "
              f"Spearman = {sr[0]:+.3f} (p={sr[1]:.3f})")

    print("\nH1: cycle count (census) vs predictors, n =", len(qs))
    corr_report("P(q), d<=30", n, P)
    corr_report("P2(q), 2<=d<=30", n, P2)
    corr_report("q", n, qarr)
    corr_report("drift log2(q/4)", n, drift, logx=False)
    corr_report("|drift|", n, absdrift, logx=False)
    corr_report("entropy deficit 1-h(1/log2 q)", n, delta, logx=False)
    corr_report("heuristic lambda(q)", n, lam)
    print("  -- nontrivial cycles only (s >= 2):")
    corr_report("P(q)", nnt, P)
    corr_report("P2(q)", nnt, P2)
    corr_report("|drift|", nnt, absdrift, logx=False)
    corr_report("heuristic lambda_nt(q)", nnt, lamnt)
    has = n > 0
    mw = stats.mannwhitneyu(P[has], P[~has], alternative="two-sided")
    print(f"  Mann-Whitney P(q) | has cycle ({has.sum()}) vs none ({(~has).sum()}): U={mw[0]:.0f} p={mw[1]:.3f}; "
          f"median P: {np.median(P[has]):.2f} vs {np.median(P[~has]):.2f}")
    mers = np.array([abs(2 ** round(math.log2(q)) - q) == 1 for q in qs])
    print(f"  q with |2^k - q| = 1 (trivial +-1 cycle forced): {[q for q, m in zip(qs, mers) if m]}")
    print(f"  cycle-bearing q: {[q for q, h in zip(qs, has) if h]}")
    print(f"  cycle-bearing q that are NOT 2^k+-1: {[q for q, h, m in zip(qs, has, mers) if h and not m]}")
    print(f"  q with P(q) > 5 and no cycle: {[(q, round(p, 1)) for q, p, h in zip(qs, P, has) if p > 5 and not h]}")

    # ------------------------------------------------------------------ Poisson model test
    def poisson_ll(obs, lamv):
        lamv = np.maximum(lamv, 1e-12)
        return float(np.sum(obs * np.log(lamv) - lamv - np.array([math.lgamma(o + 1) for o in obs])))

    ll_true = poisson_ll(n, lam)
    ll_true_nt = poisson_ll(nnt, lamnt)
    print(f"\nModel: sum lambda = {lam.sum():.2f} vs observed {int(n.sum())}; nontrivial (s>=2): {lamnt.sum():.2f} vs {int(nnt.sum())}")
    print("  NOTE s = 1 is exact, not heuristic: the word '1' has Sigma = 1, so a 1-cycle exists iff |2^k - q| = 1.")
    print(f"  Poisson log-lik (all) = {ll_true:.2f};  (nontrivial) = {ll_true_nt:.2f}")
    big_q = qarr >= 7
    print(f"  nontrivial heuristic for q >= 7: sum lambda_nt = {lamnt[big_q].sum():.2f}, observed {int(nnt[big_q].sum())}, "
          f"Poisson P(0) = {math.exp(-lamnt[big_q].sum()):.4f}")
    print(f"  nontrivial heuristic for q = 3, 5: lambda_nt = {lamnt[~big_q].round(2)}, observed {nnt[~big_q].astype(int)}")
    # like-for-like true value from the null routine (D approximated by q^s |2^E - 1|)
    thetas = np.array([t["theta"] for t in table])
    same = np.array([heuristic_null(q, thetas[i]) for i, q in enumerate(qs)])
    ll_same_nt = poisson_ll(nnt, same[:, 1])
    ll_same_all = poisson_ll(n, same[:, 0])
    # null 1: uniform random rotation numbers
    ndraw = 2000
    ll_u, ll_u_all, sums_u = [], [], []
    for _ in range(ndraw):
        th = RNG.uniform(0, 1, len(qs))
        lam_p = np.array([heuristic_null(q, th[i]) for i, q in enumerate(qs)])
        ll_u.append(poisson_ll(nnt, lam_p[:, 1]))
        ll_u_all.append(poisson_ll(n, lam_p[:, 0]))
        sums_u.append(lam_p[:, 1].sum())
    ll_u, ll_u_all, sums_u = map(np.array, (ll_u, ll_u_all, sums_u))
    print(f"  null A (uniform random theta', entropy factor kept; {ndraw} draws), nontrivial cycles: true LL {ll_same_nt:.2f}, "
          f"null median {np.median(ll_u):.2f} [5-95%: {np.percentile(ll_u, 5):.2f}, {np.percentile(ll_u, 95):.2f}], "
          f"P(null >= true) = {(ll_u >= ll_same_nt).mean():.3f}; null sum lambda_nt median {np.median(sums_u):.2f}")
    print(f"      all cycles incl. s=1: true LL {ll_same_all:.2f}, null median {np.median(ll_u_all):.2f}, "
          f"P(null >= true) = {(ll_u_all >= ll_same_all).mean():.3f}")
    # null 2: permute the actual theta_q among the 30 maps
    nperm = 1000
    ll_p = []
    for _ in range(nperm):
        perm = RNG.permutation(len(qs))
        lam_p = np.array([heuristic_null(q, thetas[perm[i]])[1] for i, q in enumerate(qs)])
        ll_p.append(poisson_ll(nnt, lam_p))
    ll_p = np.array(ll_p)
    print(f"  null B (permute theta_q among maps; {nperm}), nontrivial: null median {np.median(ll_p):.2f}, "
          f"P(null >= true) = {(ll_p >= ll_same_nt).mean():.3f}")
    # entropy-only control: lambda with Diophantine factor replaced by its median (E = 1/2)
    lam_ent = []
    for q in qs:
        tot = 0.0
        for s in range(2, 201):
            k0 = math.floor(s * math.log2(q))
            for k, c in ((k0 + 1, math.sqrt(2) - 1), (k0, 1 - 1 / math.sqrt(2))):
                N = necklaces(k, s)
                if N:
                    tot += math.exp(math.log(N) - s * math.log(q) - math.log(c))
        lam_ent.append(tot)
    lam_ent = np.array(lam_ent)
    print(f"  entropy-only control (E fixed at 1/2, s>=2): sum = {lam_ent.sum():.2f}, LL(nontrivial) = {poisson_ll(nnt, lam_ent):.2f} "
          f"(vs Diophantine model {ll_true_nt:.2f})")

    print("\n  heuristic cells with lambda >= 0.15 (q, s, sign, k, D, N, lambda, H_bound) and observed count:")
    obs_cells = {}
    for c in all_cycles:
        obs_cells[(c["q"], c["s"], c["sign"])] = obs_cells.get((c["q"], c["s"], c["sign"]), 0) + 1
    for t in table:
        for r in heuristic(t["q"], 60)["rows"]:
            if r["lam"] >= 0.15:
                o = obs_cells.get((t["q"], r["s"], r["sign"]), 0)
                print(f"    q={t['q']:2d} s={r['s']:2d} sign={r['sign']:+d} k={r['k']:3d} D={r['D']:<8d} N={r['N']:<6d} "
                      f"lam={r['lam']:.3f} H<{r['H']:8.1f}  observed={o}")
    print("  observed cycles in cells with lambda < 0.15:")
    for c in all_cycles:
        r = next(r for r in heuristic(c["q"], max(c["s"], 1))["rows"] if r["s"] == c["s"] and r["sign"] == c["sign"])
        if r["lam"] < 0.15:
            print(f"    q={c['q']} s={c['s']} sign={c['sign']:+d} k={c['k']} D={c['D']} lam={r['lam']:.3f} min={c['min_abs']}")

    # ------------------------------------------------------------------ H2
    print("\nH2: k/s vs continued fraction of log2 q (all census cycles)")
    nconv = sum(c["is_conv"] for c in all_cycles)
    ninter = sum(c["is_inter"] and not c["is_conv"] for c in all_cycles)
    print(f"  cycles: {len(all_cycles)}; k/s convergent: {nconv}; intermediate (not convergent): {ninter}; "
          f"neither: {len(all_cycles) - nconv - ninter}")
    for c in all_cycles:
        tag = "conv" if c["is_conv"] else ("inter" if c["is_inter"] else "NEITHER")
        print(f"    q={c['q']:2d} s={c['s']} k={c['k']:2d} k/s={str(c['k_over_s']):6s} {tag:7s} E={c['E']:+.4f} "
              f"kick-sum={c['kick_sum']:+.4f} |id err|={c['identity_err']:.1e} s|E|={c['dirichlet']:.3f} "
              f"D={c['D']} harm.mean={c['harm_mean']:.2f} pred={c['harm_pred']:.2f} min={c['min_abs']}")
    # baseline: forced pairs (s, k_sign(s))
    tot = conv_b = inter_b = 0
    for q in qs:
        x = mp.log(q) / mp.log(2)
        a = cf_terms(x, 25)
        conv, inter = convergents(a), intermediates(a)
        for s in range(1, 61):
            k0 = int(mp.floor(s * x))
            for k in (k0, k0 + 1):
                fr = Fraction(k, s)
                tot += 1
                conv_b += fr in conv
                inter_b += (fr in inter) and (fr not in conv)
    print(f"  baseline over forced pairs (s<=60, both signs, 30 q): convergent {conv_b/tot:.3f}, "
          f"intermediate {inter_b/tot:.3f}, either {(conv_b+inter_b)/tot:.3f}")
    tot = conv_b = inter_b = 0
    for q in qs:
        x = mp.log(q) / mp.log(2)
        a = cf_terms(x, 25)
        conv, inter = convergents(a), intermediates(a)
        for s in range(1, 8):
            k0 = int(mp.floor(s * x))
            for k in (k0, k0 + 1):
                fr = Fraction(k, s)
                tot += 1
                conv_b += fr in conv
                inter_b += (fr in inter) and (fr not in conv)
    print(f"  baseline restricted to s <= 7 (the range of observed cycles): either {(conv_b+inter_b)/tot:.3f}")
    tot = hit = 0
    for q in qs:
        x = mp.log(q) / mp.log(2)
        a = cf_terms(x, 25)
        conv, inter = convergents(a), intermediates(a)
        for s in range(2, 8):
            k0 = int(mp.floor(s * x))
            for k in (k0, k0 + 1):
                fr = Fraction(k, s)
                tot += 1
                hit += (fr in conv) or (fr in inter)
    nt = [c for c in all_cycles if c["s"] >= 2]
    nt_hit = sum(c["is_conv"] or c["is_inter"] for c in nt)
    p_binom = stats.binomtest(nt_hit, len(nt), hit / tot, alternative="greater").pvalue
    print(f"  nontrivial cycles: {nt_hit}/{len(nt)} convergent-or-intermediate; forced-pair baseline for 2<=s<=7: "
          f"{hit/tot:.3f}; one-sided binomial p = {p_binom:.3f}")
    print(f"  Dirichlet quality s|E| of nontrivial cycles: {[round(c['dirichlet'], 3) for c in nt]} "
          f"(uniform-E expectation s/4 = {[c['s']/4 for c in nt]})")

    # ------------------------------------------------------------------ H3
    print("\nH3: odd-step counts vs dominant tongue denominator d*(q)")
    for q in (3, 5):
        t = next(t for t in table if t["q"] == q)
        cs = [c for c in all_cycles if c["q"] == q]
        print(f"  q={q}: theta={t['theta']:.4f} d*={t['dstar']} (P={t['P']:.2f}), d*2={t['dstar2']} (P2={t['P2']:.2f}); "
              f"s values {[c['s'] for c in cs]}; s % 3 == 0 for {[c['s'] % 3 == 0 for c in cs]}; "
              f"nontrivial s: {[c['s'] for c in cs if c['s'] >= 2]}")
    t5 = next(t for t in table if t["q"] == 5)
    print(f"  5x+1: 3*log2(5) = {3*math.log2(5):.4f}, ||3 theta|| = {dist_to_int(3*t5['theta']):.4f}, "
          f"D(3,+) = 2^7 - 5^3 = {2**7 - 5**3}; harmonic-mean bound H = {3/(5*LN2*(7-3*math.log2(5))):.1f}")
    print(f"  3x+1: 2*log2(3) = {2*math.log2(3):.4f} -> D(2,-) = 3^2 - 2^3 = 1 (cycle -5); "
          f"7*log2(3) = {7*math.log2(3):.4f} -> D(7,-) = 3^7 - 2^11 = {3**7 - 2**11} (cycle -17); "
          f"5*log2(3) = {5*math.log2(3):.4f} -> D(5,+) = 2^8 - 3^5 = {2**8 - 3**5}, lam = {necklaces(8,5)}/13, no cycle")

    # ------------------------------------------------------------------ figure
    fig, axes = plt.subplots(2, 2, figsize=(13, 10))
    ax = axes[0, 0]
    for t, m in zip(table, mers):
        col = "tab:red" if m else ("tab:blue" if t["n_all"] > 0 else "0.6")
        ax.scatter(t["P"], t["n_all"], s=60, color=col, zorder=3)
        ax.annotate(str(t["q"]), (t["P"], t["n_all"]), textcoords="offset points", xytext=(4, 4), fontsize=8)
    ax.set_xscale("log")
    ax.set_xlabel("Diophantine proximity P(q) = max over d <= 30 of 1 / (d^2 ||d theta_q||)")
    ax.set_ylabel(f"cycles with min|n| <= {table[0]['census_M']:.0e} (both signs)")
    ax.set_title("H1: cycle count vs proximity (red: q = 2^k ± 1)")
    ax.grid(alpha=0.3)
    ax.set_yticks(range(0, 6))

    ax = axes[0, 1]
    for t in table:
        ax.scatter(t["theta"], 0.0, s=40 + 200 * t["n_all"], color="tab:blue", alpha=0.45, zorder=3)
        ax.scatter(t["theta"], 0.0, s=40 + 200 * t["lam"], facecolors="none", edgecolors="tab:orange", zorder=4)
        ax.annotate(str(t["q"]), (t["theta"], 0.0), textcoords="offset points", xytext=(0, 14 + 6 * (t["q"] % 3)),
                    fontsize=7, ha="center")
    for d in range(1, 6):
        for h in range(0, d + 1):
            if math.gcd(h, d) == 1 or d == 1:
                ax.axvline(h / d, color="0.8", lw=0.8, zorder=1)
                ax.text(h / d, -0.06, f"{h}/{d}", fontsize=6, ha="center", color="0.4")
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.1, 0.15)
    ax.set_yticks([])
    ax.set_xlabel("theta_q = fractional part of log2 q")
    ax.set_title("rotation numbers: filled = observed cycles, ring = heuristic λ(q)")

    ax = axes[1, 0]
    jitter = RNG.uniform(-0.08, 0.08, len(qs))
    ax.scatter(lam, n + jitter, s=50, color="tab:blue", zorder=3)
    for t, j in zip(table, jitter):
        ax.annotate(str(t["q"]), (t["lam"], t["n_all"] + j), textcoords="offset points", xytext=(4, 2), fontsize=7)
    xx = np.logspace(-2.5, 1, 100)
    ax.plot(xx, xx, "k--", lw=0.8, label="observed = λ")
    ax.set_xscale("log")
    ax.set_xlabel("Crandall-Lagarias heuristic lambda(q) = sum over s, sign of N(k, s) / |2^k - q^s|")
    ax.set_ylabel("observed cycles")
    ax.set_title(f"observed vs heuristic (Σλ = {lam.sum():.1f}, observed {int(n.sum())})")
    ax.legend()
    ax.grid(alpha=0.3)

    ax = axes[1, 1]
    for q, col in ((3, "tab:green"), (5, "tab:blue"), (7, "tab:orange"), (11, "tab:red")):
        rows = heuristic(q, 40)["rows"]
        sv = np.array([r["s"] for r in rows if r["sign"] > 0])
        lp = np.array([r["lam"] for r in rows if r["sign"] > 0])
        lm = np.array([r["lam"] for r in rows if r["sign"] < 0])
        ax.plot(sv, lp, "-", color=col, lw=1.2, label=f"q={q} (+)")
        ax.plot(sv, lm, "--", color=col, lw=1.2, label=f"q={q} (−)")
        for c in all_cycles:
            if c["q"] == q:
                ax.scatter(c["s"], max(1e-6, next(r["lam"] for r in rows if r["s"] == c["s"] and r["sign"] == c["sign"])),
                           marker="*" if c["sign"] > 0 else "v", s=120, color=col, edgecolors="k", zorder=5)
    ax.set_yscale("log")
    ax.set_ylim(1e-6, 3)
    ax.set_xlim(0.5, 40)
    ax.set_xlabel("odd steps per period s")
    ax.set_ylabel("heuristic expected cycles N / |2^k - q^s|")
    ax.set_title("per-s heuristic; stars/triangles = observed cycles (+/−)")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(alpha=0.3)
    fig.suptitle("Integer qx+1 maps, odd q = 3..61: resonance-tongue picture vs census", fontsize=13)
    fig.tight_layout()
    fig.savefig(HERE / "qx1_resonance.png", dpi=130)
    print(f"\nfigure: {HERE / 'qx1_resonance.png'}")

    json.dump({"table": [{k: (v if not isinstance(v, list) or k in ("cf", "sk") else None) for k, v in t.items() if k != "top_cells"} for t in table],
               "cycles": [{k: (str(v) if isinstance(v, Fraction) else v) for k, v in c.items()} for c in all_cycles]},
              open(HERE / "qx1_resonance_summary.json", "w", encoding="utf-8"), indent=1, default=str)


if __name__ == "__main__":
    main()
