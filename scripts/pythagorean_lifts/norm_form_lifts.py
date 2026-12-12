"""The three norm-form lift questions, decided per affine subgroup.

For lambda in {-1, 0, 1} ask: is  Q_lambda(n, d) = n^2 + lambda*n*d + d^2  a perfect
square, where d = d(n) is the dropping destination?

  lambda =  0 : Gaussian norm  |n + d i|^2       (last night's Pythagorean lift)
  lambda = -1 : Eisenstein norm |n + d w|^2, w = (-1+sqrt(-3))/2
  lambda = +1 : Eisenstein norm |n - d w|^2  (the other sign)

Within a subgroup d = (p n + c)/q, p = 3^s, q = 2^(k-s):

    q^2 * Q_lambda(n, d) = A n^2 + B n + c^2,   A = p^2 + lambda p q + q^2,
                                                B = c (lambda q + 2 p)
    => X^2 - 4A Y^2 = c^2 q^2 (lambda^2 - 4),   X = 2 A n + B.

So lambda^2 < 4 is exactly what makes the right side negative -- the three integer
cases above are the whole family, and they are the norm forms of Z[i] and Z[w].

Decision method as in rational_lift_decide.py: fundamental solutions of the
generalised Pell equation, then periodicity of the two residue conditions along
each unit-orbit.
"""

import math
import sys
import time
from fractions import Fraction

from sympy.solvers.diophantine.diophantine import diop_DN

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity

N0 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 13


def fundamental_unit(D):
    a0 = math.isqrt(D)
    if a0 * a0 == D:
        return None
    m, d, a = 0, 1, a0
    p0, p1, q0, q1 = 1, a0, 0, 1
    while p1 * p1 - D * q1 * q1 != 1:
        m = d * a - m
        d = (D - m * m) // d
        a = (a0 + m) // d
        p0, p1 = p1, a * p1 + p0
        q0, q1 = q1, a * q1 + q0
    return p1, q1


def orbit_residues(X0, Y0, u, v, D, M, target, cap=20_000_000):
    X, Y = X0 % M, Y0 % M
    um, vm, Dm = u % M, v % M, D % M
    start = (X, Y)
    good, t = set(), 0
    while True:
        if X == target % M:
            good.add(t)
        X, Y = (X * um + Dm * Y * vm) % M, (X * vm + Y * um) % M
        t += 1
        if (X, Y) == start:
            return good, t
        if t > cap:
            return None, t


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

print(f"{len(subgroups)} subgroups with k <= {KMAX} among odd n < {N0}\n")

for lam in (0, -1, 1):
    name = {0: "Gaussian n^2+d^2", -1: "Eisenstein n^2-nd+d^2", 1: "Eisenstein n^2+nd+d^2"}[lam]
    print(f"===== lambda = {lam:+d}   {name} =====")
    t0 = time.time()
    tally = {"lift": 0, "empty": 0, "undecided": 0, "squareA": 0}
    for (k, s, c), r in sorted(subgroups.items()):
        q, p = 2 ** (k - s), 3**s
        A = p * p + lam * p * q + q * q
        DD = 4 * A
        nstar = Fraction(c, q) / (1 - Fraction(p, q))
        B = c * (lam * q + 2 * p)
        rhs = c * c * q * q * (lam * lam - 4)
        unit = fundamental_unit(DD)
        if unit is None:
            tally["squareA"] += 1
            print(f"  ({k:2d},{s:2d}, c={c:5d})  4A={DD}: square -> degenerate")
            continue
        u, v = unit
        try:
            fund = diop_DN(DD, rhs)
        except Exception as e:  # noqa: BLE001
            tally["undecided"] += 1
            print(f"  ({k:2d},{s:2d}, c={c:5d})  4A={DD}: solver error {type(e).__name__}")
            continue
        fund = sorted({(abs(X), abs(Y)) for X, Y in fund})
        found, undec = None, False
        for X0, Y0 in fund:
            for Ys in (Y0, -Y0):
                for sign in (1, -1):
                    # n integer  <=>  X = B (mod 2A); n in class  <=>  X = B + 2A r (mod 2A q)
                    Aset, PA = orbit_residues(X0, Ys, u, v, DD, 2 * A, sign * B)
                    Bset, Pq = orbit_residues(X0, Ys, u, v, DD, 2 * A * q, sign * (B + 2 * A * r))
                    if Aset is None or Bset is None:
                        undec = True
                        continue
                    if Bset:
                        found = found or True
        if found:
            tally["lift"] += 1
            print(f"  ({k:2d},{s:2d}, c={c:5d})  4A={DD}: LIFTS EXIST")
        elif undec:
            tally["undecided"] += 1
            print(f"  ({k:2d},{s:2d}, c={c:5d})  4A={DD}: undecided")
        else:
            tally["empty"] += 1
            print(f"  ({k:2d},{s:2d}, c={c:5d})  4A={DD}: none (periods closed)")
        sys.stdout.flush()
    print(f"  --> {tally}   [{time.time() - t0:.1f}s]\n")
