"""Pythagorean lifts from the trivial Pell orbit only (fast, no sympy).

(X, Y) = (cp, c) solves X^2 - D Y^2 = -(cq)^2 (it is n = 0). Multiplying by
powers of the fundamental unit eps = u + v sqrt(D) of x^2 - D y^2 = 1 gives
integer points  n_t = (X_t - cp)/D  whenever D | X_t - cp.  We walk t in
[-T, T], keep n_t integer, in the residue class r (mod q) and > n*, verify
exactly, and report the smallest per class.  Nonexistence is NOT concluded
(other Pell orbits may exist); existence is constructive.
"""
import math
import sys
import time
from fractions import Fraction

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity

N0 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 24
T = int(sys.argv[3]) if len(sys.argv) > 3 else 200


def fundamental_unit(D):
    """Smallest (u, v) with u^2 - D v^2 = 1 via the continued fraction of sqrt D."""
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        return None
    m, d, a = 0, 1, a0
    p0, p1 = 1, a0
    q0, q1 = 0, 1
    while p1 * p1 - D * q1 * q1 != 1:
        m = d * a - m
        d = (D - m * m) // d
        a = (a0 + m) // d
        p0, p1 = p1, a * p1 + p0
        q0, q1 = q1, a * q1 + q0
    return p1, q1


def dest_exact(n):
    x = n
    while x >= n:
        x = x // 2 if x % 2 == 0 else 3 * x + 1
    return x


subgroups = {}
for n in range(3, N0, 2):
    k, s = dropping_time(n), orbital_oddity(n)
    if k > KMAX:
        continue
    q, p = 2 ** (k - s), 3**s
    d = dropping_destination(n)
    c = int((Fraction(d) - Fraction(p, q) * n) * q)
    subgroups.setdefault((k, s, c), n % q)

print(f"{len(subgroups)} subgroups with k <= {KMAX} among odd n < {N0}; trivial orbit, |t| <= {T}")
t0 = time.time()
units = {}
per_class = []
for (k, s, c), r in sorted(subgroups.items()):
    q, p = 2 ** (k - s), 3**s
    D = p * p + q * q
    nstar = Fraction(c, q) / (1 - Fraction(p, q))
    if D not in units:
        units[D] = fundamental_unit(D)
    if units[D] is None:
        per_class.append(((k, s, c), None, "D square"))
        continue
    u, v = units[D]
    hits = []
    for direction in (1, -1):
        X, Y = c * p, c
        for t in range(1, T + 1):
            X, Y = X * u + D * Y * v * direction, X * v * direction + Y * u
            for Xs in (X, -X):
                num = Xs - p * c
                if num > 0 and num % D == 0:
                    n = num // D
                    if n % q == r and n > nstar:
                        hits.append((n, t * direction))
    hits.sort()
    if hits:
        n, t = hits[0]
        d = dest_exact(n)
        cc = n * n + d * d
        rt = math.isqrt(cc)
        ok = rt * rt == cc and d == (p * n + c) // q
        per_class.append(((k, s, c), n, f"t={t} ok={ok}"))
    else:
        per_class.append(((k, s, c), None, "no hit on trivial orbit"))

hit_classes = [x for x in per_class if x[1] is not None]
print(f"classes with a verified Pythagorean lift on the trivial orbit: {len(hit_classes)} / {len(per_class)}   [{time.time() - t0:.1f}s]")
print("all verified:", all("ok=True" in x[2] for x in hit_classes))
print("\nsmallest lift per class (first 25 classes):")
for key, n, info in per_class[:25]:
    ns = str(n) if n is not None else "-"
    print(f"  {str(key):22s} {ns[:40]:>40s}{'…' if n is not None and len(ns) > 40 else ' '} ({len(ns) if n else 0:4d} digits)  {info}")
print("\nten smallest lifts overall:")
for key, n, info in sorted(hit_classes, key=lambda x: x[1])[:10]:
    print(f"  n = {n}  class {key}")
print("\nunit sizes (digits of u) by D:", {D: len(str(uv[0])) for D, uv in list(units.items())[:12] if uv})
