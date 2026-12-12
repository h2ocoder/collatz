"""Prime factorisation of 3n+1 versus 3n-1.

Facts to test:
  F1  gcd(3n+1, 3n-1) = 2 for odd n, so the ODD PARTS are coprime -- the two sides
      share no odd prime at all.
  F2  (3n+1)(3n-1) = 9n^2 - 1, so the primes of 9n^2-1 PARTITION between the two
      sides. p goes right iff 3n = +1 (mod p), left iff 3n = -1 (mod p).
  F3  gcd(n, 3n+-1) = 1: the primes of n never appear on either side. The map
      erases factorisation at every odd step.
  F4  is the partition biased? does any prime prefer a side?
  F5  do the factorisation SHAPES (Omega, omega) of the two sides correlate?
  F6  units: Z has 2, Z[i] has 4, Z[omega] has 6. Negative n gives nothing new in Z.
"""

import sys
from collections import Counter, defaultdict
from math import gcd

from sympy import factorint, isprime

LIM = int(sys.argv[1]) if len(sys.argv) > 1 else 40000


def odd_part(x):
    while x % 2 == 0:
        x //= 2
    return x


print("=" * 72)
print("F1  gcd(3n+1, 3n-1) and coprimality of the odd parts")
print("=" * 72)
bad_g = bad_c = bad_n = 0
for n in range(3, LIM, 2):
    a, b = 3 * n + 1, 3 * n - 1
    if gcd(a, b) != 2:
        bad_g += 1
    if gcd(odd_part(a), odd_part(b)) != 1:
        bad_c += 1
    if gcd(n, a) != 1 or gcd(n, b) != 1:
        bad_n += 1
N = len(range(3, LIM, 2))
print(f"  gcd(3n+1, 3n-1) = 2                : {N - bad_g}/{N}")
print(f"  odd parts coprime                  : {N - bad_c}/{N}")
print(f"  gcd(n, 3n+-1) = 1  (F3)            : {N - bad_n}/{N}")
print("  => the two sides share NO odd prime, and neither shares a prime with n.")

print("\n" + "=" * 72)
print("F2/F4  how the primes of 9n^2-1 split, and whether any prime is biased")
print("=" * 72)
side = defaultdict(lambda: [0, 0])   # p -> [times on 3n-1 side, times on 3n+1 side]
for n in range(3, LIM, 2):
    for p in factorint(odd_part(3 * n - 1)):
        side[p][0] += 1
    for p in factorint(odd_part(3 * n + 1)):
        side[p][1] += 1
print(f"  {'p':>6} {'on 3n-1':>9} {'on 3n+1':>9} {'share +':>9}   rule")
for p in sorted(side)[:12]:
    m, q = side[p]
    tot = m + q
    print(f"  {p:>6} {m:>9} {q:>9} {q/tot:>9.4f}   p | 3n{'+1' if True else ''} iff 3n = -1 (mod p)")
tots = [(q / (m + q)) for p, (m, q) in side.items() if m + q > 400]
print(f"\n  primes with >400 hits: {len(tots)}, share-on-plus min {min(tots):.4f} "
      f"max {max(tots):.4f} mean {sum(tots)/len(tots):.4f}")
print("  (0.5 = no bias; the split is decided by which square root of 1 the value 3n hits.)")

print("\n" + "=" * 72)
print("F5  do the factorisation shapes of the two sides correlate?")
print("=" * 72)
import math

OA, OB, WA, WB = [], [], [], []
for n in range(3, min(LIM, 20000), 2):
    fa, fb = factorint(odd_part(3 * n + 1)), factorint(odd_part(3 * n - 1))
    OA.append(sum(fa.values()))
    OB.append(sum(fb.values()))
    WA.append(len(fa))
    WB.append(len(fb))


def pearson(u, v):
    k = len(u)
    mu, mv = sum(u) / k, sum(v) / k
    su = math.sqrt(sum((x - mu) ** 2 for x in u)) or 1
    sv = math.sqrt(sum((y - mv) ** 2 for y in v)) or 1
    return sum((x - mu) * (y - mv) for x, y in zip(u, v)) / (su * sv)


print(f"  Omega (with multiplicity)  r = {pearson(OA, OB):+.5f}   means {sum(OA)/len(OA):.3f} / {sum(OB)/len(OB):.3f}")
print(f"  omega (distinct primes)    r = {pearson(WA, WB):+.5f}   means {sum(WA)/len(WA):.3f} / {sum(WB)/len(WB):.3f}")

print("\n" + "=" * 72)
print("F6  units: what 'more than one factorisation' can and cannot mean")
print("=" * 72)
print("  Z       units {1, -1}       -> -12 = (-1)*2^2*3 uniquely. Sign moves, nothing new.")
print("  Z[i]    units {1,i,-1,-i}   -> 4 associates of every factor.")
print("  Z[w]    units {+-1,+-w,+-w^2} -> 6 associates.")
print()
print("  Where the ring actually matters: a rational prime can SPLIT.")
for p in (2, 3, 5, 7, 11, 13, 17, 19, 29, 37):
    zi = "ramifies" if p == 2 else ("splits" if p % 4 == 1 else "inert")
    zw = "ramifies" if p == 3 else ("splits" if p % 3 == 1 else "inert")
    print(f"    p = {p:<3}  Z[i]: {zi:<9}  Z[w]: {zw}")
print("\n  This is the real 'multiple factorisations': 5 = (2+i)(2-i) in Z[i] but is inert in Z[w];")
print("  3 ramifies in Z[w] but is inert in Z[i]. That duality is already the Gaussian/Eisenstein")
print("  split the lift work uses -- and it is about the RING, not about the sign of n.")
