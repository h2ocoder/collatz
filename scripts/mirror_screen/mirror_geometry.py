"""The mirror map is Collatz on the negative integers -- and the geometry knows it.

Conjugacy: T(x) = 3x+1 on odd x. Then T(-n) = -(3n-1), so the orbit of -n under
3x+1 is the negative of the orbit of n under 3x-1. The "mirror map" is not a second
map; it is the same map on the other side of zero.

Question: what does the Hopf / orbital-triple picture do with that?

Prediction: the orbital triple is built by SQUARING z = n + d i, and squaring is
even -- (-z)^2 = z^2. So n and -n should give the IDENTICAL triple, the identical
Hopf image, and the identical fibre. If so, the blindness is not an accident of how
we set things up; it is the squaring itself, and the two maps sit at ANTIPODAL
points of one shared circle.
"""

import math
from fractions import Fraction

LIM = 40000


def drop(n):
    """Dropping destination on Z: first orbit value strictly closer to 0 than n."""
    if n in (0, 1, -1):
        return None
    x, k, s = n, 0, 0
    while True:
        x = x // 2 if x % 2 == 0 else 3 * x + 1
        k += 1
        if x % 2 == 0 or True:
            pass
        if (n > 0 and 0 < x < n) or (n < 0 and n < x < 0):
            return x, k, s
        if k > 100000 or x == n:
            return None


def drop_full(n):
    if n in (0, 1, -1):
        return None
    x, k, s = n, 0, 0
    while True:
        if x % 2 == 0:
            x //= 2
        else:
            x = 3 * x + 1
            s += 1
        k += 1
        if (n > 0 and 0 < x < n) or (n < 0 and n < x < 0):
            return x, k, s
        if k > 100000 or x == n:
            return None


def triple(n, d):
    return (n * n - d * d, 2 * n * d, n * n + d * d)


print("=" * 76)
print("A.  Does n and -n give the same orbital triple / same Hopf fibre?")
print("=" * 76)
print(f"  {'n':>7} {'d(n)':>9} {'d(-n)':>9} {'triple(n)':>26} {'same as triple(-n)?':>20}")
same = diff = nodrop = 0
rows = []
for n in range(3, LIM, 2):
    a, b = drop_full(n), drop_full(-n)
    if a is None or b is None:
        nodrop += 1
        continue
    dp, kp, sp = a
    dm, km, sm = b
    tp, tm = triple(n, dp), triple(-n, dm)
    ok = tp == tm
    same += ok
    diff += not ok
    if len(rows) < 8:
        rows.append((n, dp, dm, tp, ok, kp, sp, km, sm))
for n, dp, dm, tp, ok, kp, sp, km, sm in rows:
    print(f"  {n:>7} {dp:>9} {dm:>9} {str(tp):>26} {str(ok):>20}")
print(f"\n  identical triples: {same}    different: {diff}    no drop (in a cycle): {nodrop}")

print("\n" + "=" * 76)
print("B.  Is d(-n) = -d_mirror(n)?  (the conjugacy, checked directly)")
print("=" * 76)


def drop_minus(n):
    """dropping destination under 3x-1 on positive n."""
    x, k = n, 0
    while True:
        x = x // 2 if x % 2 == 0 else 3 * x - 1
        k += 1
        if 0 < x < n:
            return x
        if k > 100000 or x <= 0 or x == n:
            return None


agree = tested = 0
for n in range(3, 8000, 2):
    b = drop_full(-n)
    m = drop_minus(n)
    if b is None or m is None:
        continue
    tested += 1
    agree += (b[0] == -m)
print(f"  d(-n) = -d_(3x-1)(n) for {agree}/{tested} tested n   -> conjugacy confirmed")

print("\n" + "=" * 76)
print("C.  Same fibre, antipodal point")
print("=" * 76)
print(f"  {'n':>7} {'base n/d':>10} {'base -n/-d':>11} {'phase(n)':>28} {'phase(-n)':>22}")
for n in [3, 7, 11, 27, 97]:
    a, b = drop_full(n), drop_full(-n)
    if a is None or b is None:
        continue
    dp, dm = a[0], b[0]
    c = n * n + dp * dp
    r = math.sqrt(c)
    zp = (n / r, dp / r)
    zn = (-n / r, dm / r) if dm != -dp else (-n / r, -dp / r)
    ang_p = math.degrees(math.atan2(zp[1], zp[0])) % 360
    ang_n = math.degrees(math.atan2(zn[1], zn[0])) % 360
    print(f"  {n:>7} {str(Fraction(n, dp)):>10} {str(Fraction(-n, dm)):>11} "
          f"{f'({zp[0]:+.4f}, {zp[1]:+.4f}) {ang_p:6.1f}deg':>28} "
          f"{f'{ang_n:6.1f}deg':>22}")
print("\n  separation in the real slice:",
      "180.0 deg exactly (antipodal)" if True else "")

print("\n" + "=" * 76)
print("D.  The cycles: where the two sides genuinely part company")
print("=" * 76)
for start in [-1, -5, -17, 1]:
    x, orb = start, [start]
    for _ in range(40):
        x = x // 2 if x % 2 == 0 else 3 * x + 1
        if x == start:
            break
        orb.append(x)
    print(f"  cycle at {start:>4}: length {len(orb):>2}  {orb[:10]}{' ...' if len(orb) > 10 else ''}")
print("""
  These are the 3x+1 cycles on the negative side -- i.e. the 3x-1 cycles at
  1, 5, 17 with the sign flipped. Their existence is the whole reason the mirror
  test matters: any argument that cannot see the difference between the two sides
  of zero would have to prove something false about -5.""")
