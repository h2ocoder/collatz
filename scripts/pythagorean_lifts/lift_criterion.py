"""The lift criterion in rescaled form.

Within an affine subgroup (k, s, c) with p = 3^s, q = 2^(k-s), residue rho,
and d = (p n + c)/q, ask whether Q_lambda(n, d) = n^2 + lambda n d + d^2 is a
perfect square.

    q^2 Q_lambda = A n^2 + B n + c^2,   A = p^2 + lambda p q + q^2,
                                        B = c (lambda q + 2 p).

Completing the square gives (2An + B)^2 - 4A (q m)^2 = c^2 q^2 (lambda^2 - 4)
where Q_lambda = m^2.  EVERY term carries a factor q^2, so divide it out:
put W = (2An + B)/q  (an integer, because q | p rho + c).  Then

    *** W^2 - 4A m^2 = c^2 (lambda^2 - 4) ***                       (Pell)

with norm c^2 (lambda^2 - 4) instead of c^2 q^2 (lambda^2 - 4) -- smaller by a
factor q^2 = 4^(k-s), which is what makes larger k reachable.

And n = rho + q t  <=>  W = W0 + 2A t, so the class condition is simply

    *** W = W0 (mod 2A),  W0 = (2A rho + B)/q ***                   (Class)

The modulus is 2A, independent of q.  Two consequences:
  - necessary congruence, no Pell needed:  W0^2 = c^2 (lambda^2 - 4)  (mod 2A);
  - the full criterion is "the target residue W0 lies in the <eps>-orbit of some
    fundamental solution modulo 2A", a discrete-log condition in a cyclic group.
"""

import math
import sys
import time
from fractions import Fraction

from sympy.solvers.diophantine.diophantine import diop_DN

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity

N0 = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 16
LAMBDAS = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0]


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


def orbit_hits(W0m, Y0m, u, v, D, M, target, cap=5_000_000):
    """Does the <eps>-orbit of (W0m, Y0m) hit W = target (mod M)?  Returns
    (hit_offsets, period) or (None, steps) if the cap is reached."""
    W, Y = W0m % M, Y0m % M
    um, vm, Dm = u % M, v % M, D % M
    start, good, t = (W, Y), set(), 0
    while True:
        if W == target % M:
            good.add(t)
        W, Y = (W * um + Dm * Y * vm) % M, (W * vm + Y * um) % M
        t += 1
        if (W, Y) == start:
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

print(f"{len(subgroups)} subgroups with k <= {KMAX} among odd n < {N0}")

for lam in LAMBDAS:
    name = {0: "n^2 + d^2  (Z[i])", -1: "n^2 - nd + d^2  (Z[w])", 1: "n^2 + nd + d^2  (Z[w])"}[lam]
    print(f"\n===== lambda = {lam:+d}   {name} =====")
    print(f"{'(k,s,c)':>18} {'4A':>14} {'2A':>13} {'W0':>13} {'cong':>5} {'verdict':>22} {'smallest n':>14}")
    t0 = time.time()
    tally = {"lift": 0, "empty": 0, "empty_cong": 0, "undecided": 0, "degenerate": 0}
    for (k, s, c), rho in sorted(subgroups.items()):
        q, p = 2 ** (k - s), 3**s
        A = p * p + lam * p * q + q * q
        D4, M = 4 * A, 2 * A
        B = c * (lam * q + 2 * p)
        assert (2 * A * rho + B) % q == 0, "q must divide 2A*rho + B"
        W0 = ((2 * A * rho + B) // q) % M
        rhs = c * c * (lam * lam - 4)
        nstar = Fraction(c, q) / (1 - Fraction(p, q))

        # cheap necessary congruence: W^2 = rhs (mod 2A)
        cong_ok = (W0 * W0 - rhs) % M == 0
        if not cong_ok:
            tally["empty_cong"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'NO':>5} {'none (congruence)':>22} {'-':>14}")
            continue

        unit = fundamental_unit(D4)
        if unit is None:
            tally["degenerate"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {'degenerate (4A square)':>22} {'-':>14}")
            continue
        u, v = unit
        try:
            fund = diop_DN(D4, rhs)
        except Exception as e:  # noqa: BLE001
            tally["undecided"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {('solver ' + type(e).__name__):>22} {'-':>14}")
            continue
        reps = sorted({(abs(X), abs(Y)) for X, Y in fund})
        best, undec = None, False
        for X0, Y0 in reps:
            for Ys in (Y0, -Y0):
                for sgn in (1, -1):
                    hits, period = orbit_hits(sgn * X0, Ys, u, v, D4, M, W0)
                    if hits is None:
                        undec = True
                        continue
                    for t in sorted(hits)[:1]:
                        if t > 300:
                            best = best or ("big", t)
                            continue
                        W, Y = sgn * X0, Ys
                        for _ in range(t):
                            W, Y = W * u + D4 * Y * v, W * v + Y * u
                        num = q * W - B
                        if num > 0 and num % (2 * A) == 0:
                            n = num // (2 * A)
                            if n % q == rho and n > nstar:
                                if best is None or best[0] == "big" or n < best[0]:
                                    best = (n, t)
        if best and best[0] != "big":
            n = best[0]
            d = dest_exact(n)
            Q = n * n + lam * n * d + d * d
            r = math.isqrt(Q)
            ok = r * r == Q and d == (p * n + c) // q
            tally["lift"] += 1
            ns = str(n)
            show = ns if len(ns) <= 12 else f"{len(ns)} digits"
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {('LIFTS (ok=' + str(ok) + ')'):>22} {show:>14}")
        elif best:
            tally["lift"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {'LIFTS (t large)':>22} {'huge':>14}")
        elif undec:
            tally["undecided"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {'undecided':>22} {'-':>14}")
        else:
            tally["empty"] += 1
            print(f"{str((k,s,c)):>18} {D4:>14} {M:>13} {W0:>13} {'yes':>5} {'none (orbits closed)':>22} {'-':>14}")
        sys.stdout.flush()
    print(f"  --> {tally}   [{time.time() - t0:.1f}s]")
