"""Ratchet up the class count and hunt the within-class residual.

Earlier: log2(width) is largely a function of the dropping class (k,s), with ~1.06
bits of scatter left over, measured on only 10 classes.

Hypothesis: the leftover is the NUMEN. A class (k,s) splits into affine subgroups
(k,s,c) with different intercepts c = r(w). If width is really a function of the
subgroup, then grouping by (k,s,c) should collapse the scatter.

Strategy: don't scan n densely -- enumerate classes first, then sample members of
each, so compute goes to class coverage instead of to the 50% of integers that are
even (class (1,0), width 0.5, already pinned to sd 0.021).
"""

import math
import sys
from collections import defaultdict
from mpmath import mp, mpf, cos, pi, isfinite

mp.dps = 34
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30000
PER = int(sys.argv[2]) if len(sys.argv) > 2 else 5
L3 = math.log2(3)


def f(x):
    return (4 * x + 1 - (2 * x + 1) * cos(pi * x)) / 4


def rdt(x, K=400):
    x0 = x
    y = x
    for k in range(1, K + 1):
        y = f(y)
        if not isfinite(y) or y > mpf(10) ** 18 or y < -(mpf(10) ** 18):
            return None
        if y < x0:
            return k
    return None


def idrop(n):
    x, k, s = n, 0, 0
    while True:
        if x % 2 == 0:
            x //= 2
        else:
            x = (3 * x + 1) // 2
            s += 1
        k += 1
        if x < n:
            return k, s, x
        if k > 3000:
            return None


def halfwidth(n, kn):
    """adaptive: shrink from 0.5 until the class matches, then bisect"""
    hi = mpf("0.5")
    for _ in range(90):
        if rdt(mpf(n) + hi) == kn and rdt(mpf(n) - hi) == kn:
            break
        hi /= 2
    else:
        return 0.0
    lo = hi
    hi = lo * 2
    for _ in range(40):
        mid = (lo + hi) / 2
        if rdt(mpf(n) + mid) == kn and rdt(mpf(n) - mid) == kn:
            lo = mid
        else:
            hi = mid
    return float(lo)


# ---- pass 1: catalogue classes and subgroups (cheap, integer only)
sub = defaultdict(list)
for n in range(3, NMAX, 2):                      # odd only: skip class (1,0)
    r = idrop(n)
    if r is None:
        continue
    k, s, d = r
    c = d * (2 ** k) - (3 ** s) * n              # intercept: d = (3^s n + c)/2^k
    sub[(k, s, c)].append(n)

cls = defaultdict(set)
for (k, s, c) in sub:
    cls[(k, s)].add(c)
print(f"odd n < {NMAX}:  {len(cls)} distinct classes (k,s),  {len(sub)} distinct subgroups (k,s,c)")
print(f"  classes with >1 subgroup: {sum(1 for v in cls.values() if len(v) > 1)}")
print(f"  {'(k,s)':>9} {'#subgroups':>11}  intercepts c")
for ks in sorted(cls, key=lambda t: t[0])[:14]:
    cs = sorted(cls[ks])
    print(f"  {str(ks):>9} {len(cs):>11}  {cs[:7]}{' ...' if len(cs) > 7 else ''}")

# ---- pass 2: measure widths, sampling members per SUBGROUP
print(f"\nmeasuring widths ({PER} members per subgroup, up to a budget)...")
rows = []
done = 0
for (k, s, c), ns in sorted(sub.items(), key=lambda kv: (kv[0][0], kv[0][2])):
    if k > 22:
        continue                                  # keep the f-eval cost bounded
    for n in ns[:PER]:
        w = halfwidth(n, k)
        if w > 0:
            rows.append(dict(n=n, k=k, s=s, c=c, lw=math.log2(w)))
        done += 1
    if done > 900:
        break
print(f"  {len(rows)} widths measured\n")


def sd(v):
    if len(v) < 2:
        return None
    m = sum(v) / len(v)
    return math.sqrt(sum((x - m) ** 2 for x in v) / len(v))


byc = defaultdict(list)
byks = defaultdict(list)
for r in rows:
    byc[(r["k"], r["s"], r["c"])].append(r["lw"])
    byks[(r["k"], r["s"])].append(r["lw"])
sc = [sd(v) for v in byc.values() if sd(v) is not None]
sk = [sd(v) for v in byks.values() if sd(v) is not None]
print("THE TEST -- does the intercept explain the within-class scatter?")
print(f"  grouped by CLASS    (k,s)   : {len(sk):>3} groups, mean sd = {sum(sk)/len(sk):.4f} bits")
print(f"  grouped by SUBGROUP (k,s,c) : {len(sc):>3} groups, mean sd = {sum(sc)/len(sc):.4f} bits")
if sk and sc:
    print(f"  -> scatter {'COLLAPSES' if sum(sc)/len(sc) < 0.4*sum(sk)/len(sk) else 'does NOT collapse'}"
          f" ({100*(1-(sum(sc)/len(sc))/(sum(sk)/len(sk))):.1f}% reduction)")

print(f"\n  {'(k,s,c)':>16} {'#n':>3} {'mean log2 w':>12} {'sd':>7}   members")
shown = 0
for key, v in sorted(byc.items(), key=lambda kv: (kv[0][0], kv[0][2])):
    if len(v) < 2 or shown > 16:
        continue
    m = sum(v) / len(v)
    ns = [r["n"] for r in rows if (r["k"], r["s"], r["c"]) == key][:5]
    print(f"  {str(key):>16} {len(v):>3} {m:>12.3f} {sd(v):>7.3f}   {ns}")
    shown += 1


def pe(u, v):
    m = len(u)
    mu, mv = sum(u) / m, sum(v) / m
    su = math.sqrt(sum((x - mu) ** 2 for x in u)) or 1e-30
    sv = math.sqrt(sum((y - mv) ** 2 for y in v)) or 1e-30
    return sum((x - mu) * (y - mv) for x, y in zip(u, v)) / (su * sv)


lw = [r["lw"] for r in rows]
print(f"\n  {'variable':>28} {'Pearson':>9}")
for lab, v in [("waste k - s log2 3", [r["k"] - r["s"] * L3 for r in rows]),
               ("dropping time k", [r["k"] for r in rows]),
               ("log2 n", [math.log2(r["n"]) for r in rows]),
               ("log2 |intercept c|", [math.log2(abs(r["c"]) + 1) for r in rows]),
               ("log2(c / 2^k)", [math.log2(abs(r["c"]) / 2 ** r["k"] + 1e-30) for r in rows])]:
    print(f"  {lab:>28} {pe(lw, v):>9.4f}")
