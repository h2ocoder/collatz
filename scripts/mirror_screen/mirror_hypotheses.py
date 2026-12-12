"""H1-H4: structure in the mirror pair.

H1  every dropping slope lies in (1/2, 1), so every ray angle lies in
    (26.565, 45) degrees -- a band 18.435 deg wide. Check, then ask the real
    question: are MIRROR pairs tighter than chance? (permutation test)
H2  is the anti-correlation r(k+, k-) entirely the first step v2(3n+-1)?
H3  is the threshold n* = c/(q-p) actually binding, or vacuous in practice?
H4  mutual information between class+ and class- (the rigorous "correlation").
"""

import math
import random
import sys
from collections import Counter, defaultdict
from fractions import Fraction

LIM = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
random.seed(11)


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


def v2(x):
    k = 0
    while x % 2 == 0:
        x //= 2
        k += 1
    return k


rows = []
for n in range(3, LIM, 2):
    a, b = drop(n, +1), drop(n, -1)
    if a and b:
        rows.append((n, a, b))
print(f"{len(rows)} odd n < {LIM}\n")

# ================================================================= H1
print("=" * 74)
print("H1  slope band, and are mirror pairs tighter than chance?")
print("=" * 74)
slopes = set()
for n, a, b in rows:
    for (d, k, s) in (a, b):
        slopes.add(Fraction(3**s, 2 ** (k - s)))
lo, hi = min(slopes), max(slopes)
print(f"  distinct slopes seen: {len(slopes)}")
print(f"  min slope {lo} = {float(lo):.6f}   max slope {hi} = {float(hi):.6f}")
print(f"  all slopes in (1/2, 1)? {all(Fraction(1,2) < m < 1 for m in slopes)}")
print(f"  => ray angles in ({math.degrees(math.atan(0.5)):.3f}, 45.000) deg, "
      f"band width {45 - math.degrees(math.atan(0.5)):.3f} deg")

ang_p = [math.degrees(math.atan2(a[0], n)) for n, a, b in rows]
ang_m = [math.degrees(math.atan2(b[0], n)) for n, a, b in rows]
obs = [abs(p - m) for p, m in zip(ang_p, ang_m)]
shuf = ang_m[:]
random.shuffle(shuf)
null = [abs(p - m) for p, m in zip(ang_p, shuf)]
obs_s, null_s = sorted(obs), sorted(null)


def q(v, f):
    return v[int(f * (len(v) - 1))]


print(f"\n  {'':12} {'mean':>8} {'median':>8} {'p90':>8} {'max':>8}")
print(f"  {'observed':12} {sum(obs)/len(obs):8.3f} {q(obs_s,.5):8.3f} {q(obs_s,.9):8.3f} {obs_s[-1]:8.3f}")
print(f"  {'shuffled':12} {sum(null)/len(null):8.3f} {q(null_s,.5):8.3f} {q(null_s,.9):8.3f} {null_s[-1]:8.3f}")
print(f"  ratio of means: {(sum(obs)/len(obs))/(sum(null)/len(null)):.4f}"
      "   (1.00 = mirror pairing carries no extra tightness)")

# ================================================================= H2
print("\n" + "=" * 74)
print("H2  is the anti-correlation just the first step?")
print("=" * 74)


def pearson(u, v):
    n = len(u)
    mu, mv = sum(u) / n, sum(v) / n
    su = math.sqrt(sum((x - mu) ** 2 for x in u)) or 1
    sv = math.sqrt(sum((x - mv) ** 2 for x in v)) or 1
    return sum((x - mu) * (y - mv) for x, y in zip(u, v)) / (su * sv)


kp = [a[1] for _, a, b in rows]
km = [b[1] for _, a, b in rows]
print(f"  overall  r(k+, k-) = {pearson(kp, km):+.5f}")
cells = defaultdict(list)
for n, a, b in rows:
    cells[(v2(3 * n + 1), v2(3 * n - 1))].append((a[1], b[1]))
print(f"\n  conditioning on (v2(3n+1), v2(3n-1)) -- the first step:")
print(f"  {'(a,b)':>10} {'count':>8} {'r within cell':>15}")
tot_w = 0.0
big = sorted(cells.items(), key=lambda kv: -len(kv[1]))[:8]
for key, v in big:
    if len(v) < 50:
        continue
    r = pearson([x for x, _ in v], [y for _, y in v])
    tot_w += r * len(v)
    print(f"  {str(key):>10} {len(v):>8} {r:>+15.5f}")
nn = sum(len(v) for _, v in cells.items() if len(v) >= 50)
print(f"\n  weighted mean within-cell r = {tot_w/nn:+.5f}")
print("  if that is near 0, the whole anti-correlation is the first step;")
print("  if it stays negative, there is structure deeper in the orbit.")

# ================================================================= H3
print("\n" + "=" * 74)
print("H3  is the threshold n* actually binding?")
print("=" * 74)
sub = {}
for n, a, b in rows:
    d, k, s = a
    q_, p_ = 2 ** (k - s), 3**s
    c = d * q_ - p_ * n
    key = (k, s, c)
    if key not in sub or n < sub[key]:
        sub[key] = n
ratios = []
for (k, s, c), nmin in sub.items():
    q_, p_ = 2 ** (k - s), 3**s
    nstar = Fraction(c, q_ - p_)
    if nstar > 0:
        ratios.append((float(nmin / nstar), nmin, float(nstar), (k, s, c)))
ratios.sort()
print(f"  {len(ratios)} affine classes; ratio = (smallest member) / n*")
print(f"  {'ratio':>10} {'n_min':>8} {'n*':>10}  class")
for r, nmin, ns, key in ratios[:6]:
    print(f"  {r:>10.3f} {nmin:>8} {ns:>10.3f}  {key}")
print(f"  ...")
for r, nmin, ns, key in ratios[-3:]:
    print(f"  {r:>10.3f} {nmin:>8} {ns:>10.3f}  {key}")
med = ratios[len(ratios) // 2][0]
print(f"\n  median ratio {med:.2f}, min {ratios[0][0]:.3f}, "
      f"classes with ratio < 2: {sum(1 for r,*_ in ratios if r < 2)}/{len(ratios)}")

# ================================================================= H4
print("\n" + "=" * 74)
print("H4  mutual information between class+ and class-")
print("=" * 74)


def H(counter, tot):
    return -sum((c / tot) * math.log2(c / tot) for c in counter.values() if c)


cp = Counter((a[1], a[2]) for _, a, b in rows)
cm = Counter((b[1], b[2]) for _, a, b in rows)
cj = Counter(((a[1], a[2]), (b[1], b[2])) for _, a, b in rows)
T = len(rows)
hp, hm, hj = H(cp, T), H(cm, T), H(cj, T)
print(f"  H(class+)        = {hp:.5f} bits")
print(f"  H(class-)        = {hm:.5f} bits")
print(f"  H(class+, class-) = {hj:.5f} bits")
print(f"  mutual information I = {hp + hm - hj:+.5f} bits "
      f"({100*(hp+hm-hj)/min(hp,hm):.2f}% of the smaller marginal)")
print("\n  0 bits => knowing one map's class tells you nothing about the other's.")
