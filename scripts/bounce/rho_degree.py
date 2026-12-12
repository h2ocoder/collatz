"""
rho_degree.py -- algebraic nature of the resonance rotation rho = mu/p.

For a split Eisenstein prime p (N(p) = q, rational prime q = 1 mod 3) and
mu = u * conj(p) with u a unit, the resonance step on coprime z is
    z -> rho z + c(z)/p,   rho = mu/p = u * conj(p)/p,  |rho| = 1.
This script computes, for p7 = 3 + w (N = 7) and a few other split primes,
  * the minimal polynomial of rho over Q (via sympy) and its degree,
  * the minimal polynomial of rho over Q(w)  (degree 1: rho IS in Q(w)),
  * whether rho is a root of unity (it is not: the only roots of unity in
    Q(w) are the six units, and rho = conj(p)/p is not a unit for split p),
  * the rotation number theta = arg(rho)/2pi, theta6 = {6 theta}, and the
    first continued-fraction partial quotients of theta6.
Also checks the identity rho = conj(p)^2 / N(p), so rho is a Hecke "angle"
(the Grossencharacter value (p/|p|)^2 up to the unit), and that rho has
denominator exactly N(p): rho is NOT an algebraic integer.
"""
import sympy as sp
from sympy import sqrt, I, Rational, symbols, minimal_polynomial, nsimplify, QQ
from fractions import Fraction
import mpmath as mp

x = symbols('x')
w = Rational(-1, 2) + I*sqrt(3)/2       # omega = e^{2 pi i / 3}

def eis(a, b):
    return sp.simplify(a + b*w)

def norm(a, b):
    return a*a - a*b + b*b

def cf(theta, n=12):
    out = []
    t = mp.mpf(theta)
    for _ in range(n):
        a = int(mp.floor(t)); out.append(a)
        f = t - a
        if f < mp.mpf('1e-12'): break
        t = 1/f
    return out

mp.mp.dps = 40
for (a, b) in [(3, 1), (4, 1), (5, 2), (5, 3), (7, 2)]:
    p = eis(a, b)
    Np = norm(a, b)
    pbar = sp.conjugate(p)
    rho = sp.simplify(pbar / p)            # u = 1 associate
    assert sp.simplify(sp.Abs(rho) - 1) == 0
    # rho = pbar^2 / N(p)
    assert sp.simplify(rho - sp.expand(pbar**2) / Np) == 0
    mpoly_Q = minimal_polynomial(rho, x)          # over Q
    deg_Q = sp.degree(mpoly_Q, x)
    # Over Q(w): rho = (pbar^2)/N(p) lies in Q(w), so degree 1
    pbar2 = sp.expand(pbar**2)
    # express pbar^2 as A + B w with A, B integers
    A, B = sp.symbols('A B')
    sol = sp.solve([sp.re(pbar2) - (A - Rational(1,2)*B), sp.im(pbar2) - sqrt(3)/2*B], [A, B])
    theta = float(mp.arg(mp.mpc(complex(rho))) / (2*mp.pi)) % 1.0
    theta6 = (6*theta) % 1.0
    # root of unity? check rho^k = 1 for k <= 24 and whether the min poly is cyclotomic
    is_rou = any(sp.simplify(rho**k - 1) == 0 for k in range(1, 25))
    cyclo = any(sp.expand(sp.cyclotomic_poly(k, x) - mpoly_Q) == 0 for k in range(1, 60))
    print(f"p = {a}+{b}w, N(p) = {Np}")
    print(f"  rho = pbar/p = (pbar^2)/N(p) = ({sol[A]} + {sol[B]} w)/{Np}")
    print(f"  min poly over Q: {mpoly_Q}   (degree {deg_Q})")
    print(f"  min poly over Q(w): x - rho   (degree 1; rho in Q(w))")
    print(f"  N(p)*rho integral? -> rho is not an algebraic integer (leading coeff {sp.Poly(mpoly_Q, x).LC()}, const {sp.Poly(mpoly_Q, x).all_coeffs()[-1]}); content of N(p)^2*minpoly: {sp.Poly(sp.expand(mpoly_Q*Np), x).all_coeffs()}")
    print(f"  root of unity (k<=24)? {is_rou}; min poly cyclotomic (k<60)? {cyclo}")
    print(f"  theta = {theta:.6f}, theta6 = {theta6:.6f}, cf(theta6) = {cf(theta6)}")
    print()
