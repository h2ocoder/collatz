"""Exact per-class decision of "n^2 + d(n)^2 = square for some n in the class".

Solutions of X^2 - D Y^2 = -(cq)^2 are finitely many orbits (X0 +- Y0 sqrt D) eps^t
(sympy diop_DN gives the fundamental representatives; eps = fundamental unit).
"n integer, in class r mod q" <=> X = pc (mod D) and X = pc + D r (mod q), and
gcd(D, q) = 1.  Along an orbit, (X, Y) mod D is periodic with period P_D = order
of eps mod D (small: eps has norm 1) and likewise mod q.  So collect
    A = {t mod P_D : X_t = pc (mod D)},   B = {t mod P_q : X_t = pc + D r (mod q)}
and the class has a solution on this orbit iff some a in A, b in B agree mod gcd(P_D, P_q).
Then reconstruct the smallest such t and the exact n (big integers) to verify.
"""
import math
import sys
import time
from fractions import Fraction

from sympy.solvers.diophantine.diophantine import diop_DN

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity

N0 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
KMIN = int(sys.argv[2]) if len(sys.argv) > 2 else 3
KMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 13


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


def orbit_residues(X0, Y0, u, v, D, M, target, cap=50_000_000):
    """Set of t mod period with X_t = target (mod M), and the period; None if cap hit."""
    X, Y = X0 % M, Y0 % M
    um, vm, Dm = u % M, v % M, D % M
    start = (X, Y)
    good = set()
    t = 0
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
    if not (KMIN <= k <= KMAX):
        continue
    q, p = 2 ** (k - s), 3**s
    d = dropping_destination(n)
    c = int((Fraction(d) - Fraction(p, q) * n) * q)
    subgroups.setdefault((k, s, c), n % q)

print(f"{len(subgroups)} subgroups with {KMIN} <= k <= {KMAX} among odd n < {N0}")
t0 = time.time()
rows = []
for (k, s, c), r in sorted(subgroups.items()):
    q, p = 2 ** (k - s), 3**s
    D = p * p + q * q
    nstar = Fraction(c, q) / (1 - Fraction(p, q))
    t1 = time.time()
    unit = fundamental_unit(D)
    if unit is None:
        rows.append(((k, s, c), "D square: finitely many; none in class", None))
        print(f"({k:2d},{s:2d}, c={c:5d})  D={D}: D is a square -> finite, none")
        continue
    u, v = unit
    fund = diop_DN(D, -(c * q) ** 2)
    fund = sorted({(abs(X), abs(Y)) for X, Y in fund} | {(c * p, c)})
    best = None
    undecided = False
    for X0, Y0 in fund:
        for Ys in (Y0, -Y0):
          # a solution may enter with X_t < 0; then -X_t is the positive solution, so test
          # both signs: X = +target and X = -target along the orbit.
          for sign in (1, -1):
            A, PD = orbit_residues(X0, Ys, u, v, D, D, sign * p * c)
            B, Pq = orbit_residues(X0, Ys, u, v, D, q, sign * (p * c + D * r))
            if A is None or B is None:
                undecided = True
                continue
            g = math.gcd(PD, Pq)
            # smallest t >= 0 with t = a (mod PD), t = b (mod Pq)
            for a in sorted(A):
                for b in sorted(B):
                    if (a - b) % g == 0:
                        # CRT
                        L = PD * Pq // g
                        # solve t = a mod PD, t = b mod Pq
                        inv = pow(PD // g, -1, Pq // g) if Pq // g > 1 else 0
                        t = (a + PD * (((b - a) // g * inv) % (Pq // g))) % L
                        if t > 400:
                            # existence is exact (congruences), but the integer has ~t*log10(u)
                            # digits; record it without reconstructing.
                            if best is None or (best[0] is None and t < best[1]):
                                best = (None, t, (X0, Ys))
                            continue
                        # walk exactly to t
                        X, Y = X0, Ys
                        for _ in range(t):
                            X, Y = X * u + D * Y * v, X * v + Y * u
                        for Xs in (X, -X):
                            num = Xs - p * c
                            if num > 0 and num % D == 0:
                                n = num // D
                                if n % q == r and n > nstar and (best is None or best[0] is None or n < best[0]):
                                    best = (n, t, (X0, Ys))
    if best and best[0] is None:
        t = best[1]
        digits = int(t * math.log10(u)) if u > 1 else 0
        rows.append(((k, s, c), f"LIFT exists at unit power t={t} (~{digits} digits; not reconstructed)", -1))
        print(f"({k:2d},{s:2d}, c={c:5d})  D={D}: lift EXISTS at unit power t={t} (~{digits} digits, congruence-exact)  [{time.time()-t1:.1f}s]")
        sys.stdout.flush()
        continue
    if best:
        n, t, orb = best
        d = dest_exact(n)
        cc = n * n + d * d
        rt = math.isqrt(cc)
        ok = rt * rt == cc and d == (p * n + c) // q
        rows.append(((k, s, c), f"LIFT n={n} ({len(str(n))} digits), t={t}, verified={ok}", n))
        print(f"({k:2d},{s:2d}, c={c:5d})  D={D}: smallest lift n = {str(n)[:30]}{'…' if len(str(n)) > 30 else ''} ({len(str(n))} digits) verified={ok}  [{time.time()-t1:.1f}s]")
    elif undecided:
        rows.append(((k, s, c), "undecided (period cap)", None))
        print(f"({k:2d},{s:2d}, c={c:5d})  D={D}: undecided  [{time.time()-t1:.1f}s]")
    else:
        rows.append(((k, s, c), f"NONE (proved: {len(fund)} orbits, periods closed)", None))
        print(f"({k:2d},{s:2d}, c={c:5d})  D={D}: NO lift in class (proved; {len(fund)} fundamental orbits)  [{time.time()-t1:.1f}s]")
    sys.stdout.flush()

print(f"\n{sum(1 for r in rows if r[2])} classes with a lift, {sum(1 for r in rows if r[1].startswith('NONE'))} proved empty, "
      f"{sum(1 for r in rows if r[1].startswith('undecided'))} undecided, {sum(1 for r in rows if r[1].startswith('D square'))} square-D.  [{time.time()-t0:.1f}s]")
lifts = sorted(r[2] for r in rows if r[2])
print("smallest lifts:", [str(x)[:25] + ('…' if len(str(x)) > 25 else '') for x in lifts[:6]])
