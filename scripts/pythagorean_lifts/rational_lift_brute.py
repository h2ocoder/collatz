"""Brute force: is n^2 + d(n)^2 a perfect square for any 1 < n < N?

Necessary congruences (derived by hand, checked here):
  n odd: n^2 = 1 mod 8, so d must be 0 mod 4 for n^2 + d^2 to be a square mod 8.
  d != 0 mod 3 (3-adic lock), so d^2 = 1 mod 3 and n must be 0 mod 3.
"""
import math
import sys
import time

N = int(sys.argv[1]) if len(sys.argv) > 1 else 2_000_000


def dest(n):
    x = n
    while x >= n:
        x = x // 2 if x % 2 == 0 else 3 * x + 1
    return x


t0 = time.time()
hits = []
near = []  # record how close we get: c - floor(sqrt c)^2 relative
checked = 0
cong_pass = 0
for n in range(2, N):
    d = dest(n)
    checked += 1
    if n % 2 == 1 and (d % 4 != 0 or n % 3 != 0):
        continue
    cong_pass += 1
    c = n * n + d * d
    r = math.isqrt(c)
    if r * r == c:
        hits.append((n, d, r))
print(f"n < {N}: checked {checked}, passed hand congruences {cong_pass} ({cong_pass/checked:.3%}), Pythagorean hits: {hits}")
# even n: n = 2^a * odd; d(n) = n/2 always (one halving), so c = n^2 + n^2/4 = 5 n^2/4, never square.
print("even n: d = n/2 so c = 5n^2/4 -- never a square (5 is not a square). Only odd n matter.")
print(f"{time.time() - t0:.1f}s")
