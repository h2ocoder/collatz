"""How correlated are 3x+1 and 3x-1 as maps on the SAME integer n?

Earlier claim (mine, wrong): squaring is even, so n and -n give the same orbital
triple and the same Hopf fibre. False -- because d(-n) = -d_(3x-1)(n), and the
3x-1 destination is not the 3x+1 destination. The two maps send the same n to
DIFFERENT fibres.

So the honest pair of statements is:
  * the CATALOGUE of classes (words, slopes, |intercepts|, densities) is identical
    between the maps  -> structure is mirror-blind;
  * the ASSIGNMENT of integers to classes is not -> per-integer, the two maps
    disagree, and that disagreement is a genuine sign-aware observable.

This script measures the disagreement.
"""

import math
import sys
from collections import Counter

LIM = int(sys.argv[1]) if len(sys.argv) > 1 else 200000


def drop(n, sign):
    x, k, s = n, 0, 0
    while True:
        if x % 2 == 0:
            x //= 2
        else:
            x = 3 * x + sign
            s += 1
        k += 1
        if 0 < x < n:
            return x, k, s
        if k > 100000 or x <= 0 or x == n:
            return None


rows = []
for n in range(3, LIM, 2):
    a, b = drop(n, +1), drop(n, -1)
    if a is None or b is None:
        continue
    rows.append((n, a, b))
print(f"{len(rows)} odd n < {LIM} where both maps drop\n")

# ---- 1. how often do the two maps agree at all?
eq_d = [n for n, a, b in rows if a[0] == b[0]]
eq_k = sum(1 for n, a, b in rows if a[1] == b[1])
eq_cls = sum(1 for n, a, b in rows if (a[1], a[2]) == (b[1], b[2]))
print("1. AGREEMENT on the same n")
print(f"   same destination d:       {len(eq_d):6d} / {len(rows)}  ({100*len(eq_d)/len(rows):.3f}%)")
print(f"   same dropping time k:     {eq_k:6d} / {len(rows)}  ({100*eq_k/len(rows):.3f}%)")
print(f"   same class (k, s):        {eq_cls:6d} / {len(rows)}  ({100*eq_cls/len(rows):.3f}%)")
print(f"   n with identical destination: {eq_d[:12]}")

# ---- 2. correlation of dropping times
ks_p = [a[1] for _, a, b in rows]
ks_m = [b[1] for _, a, b in rows]


def pearson(u, v):
    n = len(u)
    mu, mv = sum(u) / n, sum(v) / n
    su = math.sqrt(sum((x - mu) ** 2 for x in u))
    sv = math.sqrt(sum((x - mv) ** 2 for x in v))
    return sum((x - mu) * (y - mv) for x, y in zip(u, v)) / (su * sv)


print("\n2. CORRELATION of dropping time k between the two maps")
print(f"   Pearson r(k+, k-) = {pearson(ks_p, ks_m):+.5f}")
print(f"   mean k:  3x+1 {sum(ks_p)/len(ks_p):.4f}   3x-1 {sum(ks_m)/len(ks_m):.4f}")
cp, cm = Counter(ks_p), Counter(ks_m)
print(f"   class-count distributions identical: {cp == cm}")
print(f"   {'k':>5} {'#(3x+1)':>10} {'#(3x-1)':>10}")
for k in sorted(set(cp) | set(cm))[:8]:
    print(f"   {k:>5} {cp.get(k,0):>10} {cm.get(k,0):>10}")

# ---- 3. geometry: angle between the two fibres of the same n
print("\n3. GEOMETRY  the two maps put n on different Hopf fibres.")
print("   fibre coordinate is n/d; compare ray angles arctan(d/n).")
angs = []
for n, a, b in rows:
    angs.append(abs(math.degrees(math.atan2(a[0], n) - math.atan2(b[0], n))))
angs.sort()
print(f"   |angle+ - angle-|  :  mean {sum(angs)/len(angs):7.3f}deg   "
      f"median {angs[len(angs)//2]:7.3f}deg   max {angs[-1]:7.3f}deg")
print(f"   exactly 0 (same fibre): {sum(1 for x in angs if x == 0)}")
print(f"   under 1 degree:         {sum(1 for x in angs if x < 1)}")

# ---- 4. is the disagreement structured or noise?  condition on n mod 8
print("\n4. IS THE DISAGREEMENT STRUCTURED?  (same-class rate by n mod 2^j)")
for j in (3, 4, 5, 6):
    M = 1 << j
    by = {}
    for n, a, b in rows:
        r = n % M
        hit, tot = by.get(r, (0, 0))
        by[r] = (hit + ((a[1], a[2]) == (b[1], b[2])), tot + 1)
    rates = {r: h / t for r, (h, t) in by.items() if t}
    lo = min(rates.items(), key=lambda kv: kv[1])
    hi = max(rates.items(), key=lambda kv: kv[1])
    print(f"   mod {M:3d}: same-class rate ranges {100*lo[1]:6.2f}% (r={lo[0]}) "
          f"to {100*hi[1]:6.2f}% (r={hi[0]})")

# ---- 5. does agreement persist down the orbit?
print("\n5. AGREEMENT DECAY  first j drops agreeing, for n < 20000")
depth = Counter()
for n, a, b in rows:
    if n >= 20000:
        break
    xp = xm = n
    j = 0
    while True:
        ap, am = drop(xp, +1), drop(xm, -1)
        if ap is None or am is None or ap[0] != am[0]:
            break
        xp, xm = ap[0], am[0]
        j += 1
        if xp <= 2:
            break
    depth[j] += 1
tot = sum(depth.values())
for j in sorted(depth)[:6]:
    print(f"   agree for exactly {j} drop(s): {depth[j]:6d}  ({100*depth[j]/tot:5.2f}%)")
