"""Follow-up to verify_qx1_tongues_framing.py (same census file qx1_bigwindow.json).

 A. Census completeness, sharper: a cycle with min m and s odd steps has every element <= m*((q+1)/2)^s,
    so the census (value cap 1e14, M = 1e7) certifies every cycle with s <= s_cap(q) := max{s : ((q+1)/2)^s * M <= cap}.
    Report, per q, s_cap, the heuristic mass in cells s > s_cap, the number of cells (s <= 2000) whose
    Crandall-type min-element bound H(s) = s/(q ln2 |k - s log2 q|) exceeds M (cells where a cycle with
    min > M is not excluded), and the heuristic mass there.
 B. Stratified view of the P(q)-correlation (Simpson check): pooled n=30; q >= 7 only; 2^k+-1 maps only;
    d=1 component log(1/||theta||) only; Spearman p-values for each.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy import stats
import mpmath as mp
mp.mp.dps = 50
HERE = Path(__file__).resolve().parent
LN2 = math.log(2)

def mobius(n):
    if n == 1: return 1
    res, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            res = -res
        p += 1
    return -res if m > 1 else res

def lyndon(k, s):
    g = math.gcd(k, s)
    return sum(mobius(d) * math.comb(k // d, s // d) for d in range(1, g + 1) if g % d == 0) // k

big = json.load(open(HERE / "qx1_bigwindow.json", encoding="utf-8"))
M, CAP = big["M"], big["value_cap"]
print(f"A. census completeness (M={M:.0e}, cap={CAP:.0e}); cells s <= 2000")
print("   q  s_cap  mass(s>s_cap)  #cells H>M (smallest s)  mass(H>M)")
tot_uncert = 0.0
for r in big["results"]:
    q = r["q"]
    x = mp.log(q) / mp.log(2)
    s_cap = max(s for s in range(1, 200) if ((q + 1) / 2) ** s * M <= CAP)
    mass_cap = 0.0; nH = 0; massH = 0.0; smin = None
    for s in range(1, 2001):
        sx = s * x; km = int(mp.floor(sx))
        for k in (km, km + 1):
            E = float(abs(k - sx)); D = abs(2 ** k - q ** s); N = lyndon(k, s)
            lam = math.exp(math.log(N) - math.log(D)) if N > 0 else 0.0
            H = s / (q * LN2 * E)
            if s > s_cap: mass_cap += lam
            if H > M:
                nH += 1; massH += lam
                if smin is None: smin = s
    tot_uncert += mass_cap
    if q in (3, 5, 7, 9, 11, 13, 61) or mass_cap > 0.01 or nH:
        print(f"  {q:3d}  {s_cap:4d}   {mass_cap:.2e}        {nH:3d} ({smin})            {massH:.2e}")
print(f"  total heuristic mass in cells the cap could hide, all 30 q: {tot_uncert:.3f} expected cycles")

print("\nB. stratified P-correlations")
rows = []
for r in big["results"]:
    q = r["q"]; x = math.log2(q); th = x - math.floor(x)
    P = max(1 / (d * d * abs(d * th - round(d * th))) for d in range(1, 31))
    P1 = 1 / abs(th - round(th))
    rows.append((q, len(r["cycles"]), P, P1, abs(2 ** round(x) - q) == 1))
q = np.array([r[0] for r in rows], float); n = np.array([r[1] for r in rows], float)
P = np.array([r[2] for r in rows]); P1 = np.array([r[3] for r in rows]); mers = np.array([r[4] for r in rows])
def sp(name, a, b):
    s = stats.spearmanr(a, b); print(f"  {name:55s} Spearman {s[0]:+.3f} (p={s[1]:.3f}, n={len(a)})")
sp("pooled: count vs P", n, P)
sp("pooled: count vs d=1 component 1/||theta||", n, P1)
sp("q >= 7: count vs P", n[q >= 7], P[q >= 7])
sp("q >= 7: count vs 1/||theta||", n[q >= 7], P1[q >= 7])
sp("2^k+-1 maps only (8): count vs P", n[mers], P[mers])
sp("2^k+-1 maps only (8): count vs q", n[mers], q[mers])
print("  non-2^k+-1 maps (22): counts all zero -> no correlation defined")
print(f"  P for q=3,5 (the 4-cycle maps): {P[q==3][0]:.2f}, {P[q==5][0]:.2f}; median P of the other six 2^k+-1 maps: "
      f"{np.median(P[mers & (q>=7)]):.2f}; median P of the 22 no-cycle maps: {np.median(P[~mers]):.2f}")
