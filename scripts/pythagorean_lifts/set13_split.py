"""Why does exactly one of the seven Set_13 intercepts admit a Pythagorean lift?

All seven share D = 3^10 + 2^16 = 124585 (p = 3^5 = 243, q = 2^8 = 256).
c = 211, 227, 251, 259, 283, 287, 319; only c = 227 has lifts.

Solvability of X^2 - D Y^2 = -(cq)^2 is an ideal-class question in Z[sqrt D].
We test the elementary invariants first: factorisations, residues, whether -1 and
-c^2 q^2 are norms, and the genus characters (Legendre symbols of D at the primes
dividing the conductor and of the target at primes dividing D).
"""

import math
from sympy import factorint, jacobi_symbol, legendre_symbol, isprime
from sympy.solvers.diophantine.diophantine import diop_DN

p, q = 3**5, 2**8
D = p * p + q * q
CS = [211, 227, 251, 259, 283, 287, 319]
GOOD = {227}

print(f"p = {p}, q = {q}, D = p^2 + q^2 = {D} = {factorint(D)}")
print(f"D squarefree: {all(e == 1 for e in factorint(D).values())}")
print(f"is -1 a norm from Q(sqrt D)?  x^2 - D y^2 = -1 solvable: {bool(diop_DN(D, -1))}")
print(f"fundamental solutions of x^2 - D y^2 = -1: {diop_DN(D, -1)[:1]}")
print()

primes_D = sorted(factorint(D))
print(f"primes dividing D: {primes_D}")
print(f"{'c':>5} {'lift':>5} {'factor(c)':>22} {'c mod 8':>8} {'c mod 3':>8} "
      + " ".join(f"(c|{r})".rjust(8) for r in primes_D) + f" {'(D|c) parts':>18}")
for c in CS:
    fac = factorint(c)
    chars = []
    for r in primes_D:
        chars.append(legendre_symbol(c % r, r) if c % r else 0)
    # characters of D modulo the primes of c
    dchars = {r: (legendre_symbol(D % r, r) if D % r and isprime(r) else None) for r in factorint(c)}
    print(f"{c:5d} {('YES' if c in GOOD else 'no'):>5} {str(fac):>22} {c % 8:8d} {c % 3:8d} "
          + " ".join(str(x).rjust(8) for x in chars) + f"   {dchars}")

print()
print("Direct check: is -(c*q)^2 represented, and what are the primitive representations?")
for c in CS:
    N = -(c * q) ** 2
    sols = diop_DN(D, N)
    prim = [(X, Y) for X, Y in sols if math.gcd(int(X), int(Y)) == 1]
    print(f"  c={c:4d}: {len(sols):3d} fundamental classes, {len(prim):3d} primitive; lift={'YES' if c in GOOD else 'no'}")

print()
print("The residue that decides: r = n mod q for each subgroup, and X = pc (mod D) reachability")
from fractions import Fraction
from collatz.dropping import dropping_destination, dropping_time, orbital_oddity
res = {}
for n in range(3, 20000, 2):
    k, s = dropping_time(n), orbital_oddity(n)
    if (k, s) != (13, 5):
        continue
    d = dropping_destination(n)
    c = int((Fraction(d) - Fraction(p, q) * n) * q)
    res.setdefault(c, n % q)
for c in CS:
    print(f"  c={c:4d}  residue n = {res.get(c)} (mod {q})   c mod 256 = {c % 256}, "
          f"c*p mod D = {(c*p) % D}, lift={'YES' if c in GOOD else 'no'}")
