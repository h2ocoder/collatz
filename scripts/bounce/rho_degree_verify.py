"""
rho_degree_verify.py -- independent exact check (Fraction arithmetic, no sympy) of the
"billiards-vivaldi" claim about the resonance rotation rho = conj(p)/p = conj(p)^2/N(p)
for split Eisenstein primes p = a + b*w.

Checks, for every primitive p = a + b*w with q = N(p) <= NMAX:
  * identity  tr(conj(p)^2) = 2q - 3 b^2   and   disc = t^2 - 4q^2 = -3 b^2 (2a - b)^2
    (so rho lies in Q(sqrt(-3)) = Q(w) always; its minimal polynomial over Q is
    q x^2 - t x + q once gcd(q, t) = 1);
  * for q a rational prime == 1 mod 3 (p split):  gcd(q, t) = 1, so the primitive integer
    minimal polynomial has leading coefficient q > 1  =>  rho is not an algebraic integer
    =>  rho is not a root of unity  =>  theta = arg(rho)/2pi is irrational.
    Independent route: 2 cos(2 pi theta) = t/q is rational; by Niven's theorem a rational
    cosine at a rational angle is in {0, +-1/2, +-1}, i.e. t in {0, +-q, +-2q}; with
    t = 2q - 3b^2 that forces 3b^2 in {2q, q, 3q, 0, 4q}, impossible for q prime != 3, b != 0.
  * edge cases the claim must exclude: ramified p = 1 + 2w (rho = -1, a root of unity),
    inert p = rational prime q == 2 mod 3 (rho = 1), composite primitive p (content of
    the polynomial cancels, leading coefficient is NOT N(p): e.g. 7 + 2w, N = 39).
  * theta6 = {6 theta} and its continued fraction for the four primes quoted in the claim.
"""
from fractions import Fraction
from math import gcd, isqrt
import mpmath as mp

def norm(a, b): return a*a - a*b + b*b
def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)          # w^2 = -1 - w
def conj(x):
    a, b = x
    return (a - b, -b)                            # conj(a + b w) = a - b - b w
def tr(x):
    a, b = x
    return 2*a - b                                # tr(A + B w) = 2A - B
def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0: return False
    return True

NMAX = 1000
n_split = n_identity_fail = n_gcd_fail = 0
composite_examples = []
for a in range(-60, 61):
    for b in range(-60, 61):
        if (a, b) == (0, 0) or gcd(a, b) != 1: continue
        q = norm(a, b)
        if q > NMAX: continue
        p = (a, b)
        pb2 = mul(conj(p), conj(p))
        t = tr(pb2)
        # identities
        if t != 2*q - 3*b*b: n_identity_fail += 1
        if t*t - 4*q*q != -3*b*b*(2*a - b)**2: n_identity_fail += 1
        g = gcd(q, abs(t))
        if is_prime(q) and q % 3 == 1:
            n_split += 1
            if g != 1: n_gcd_fail += 1
            # Niven route: t in {0, +-q, +-2q}?
            assert t not in (0, q, -q, 2*q, -2*q), (a, b, q, t)
            assert abs(t) < 2*q
        elif not is_prime(q) and g > 1 and len(composite_examples) < 5:
            composite_examples.append(((a, b), q, t, g, q // g))

print(f"primitive p with N(p) <= {NMAX}: split primes checked = {n_split}")
print(f"identity failures (t = 2q - 3b^2, disc = -3 b^2 (2a-b)^2): {n_identity_fail}")
print(f"split primes with gcd(N(p), t) != 1 (would break 'leading coeff = N(p)'): {n_gcd_fail}")
print(f"Niven exclusion t in {{0, +-q, +-2q}} never hit for split primes: OK (asserted)")

# edge cases
for name, p in [("ramified 1+2w", (1, 2)), ("inert 2", (2, 0)), ("inert 5", (5, 0)), ("composite 7+2w", (7, 2)), ("composite 2+5w... (N=19? no)", (5, 1))]:
    q = norm(*p); t = tr(mul(conj(p), conj(p))); g = gcd(q, abs(t))
    rho_num = mul(conj(p), conj(p))
    print(f"  {name:28s} N(p) = {q:3d}  rho = ({rho_num[0]} + {rho_num[1]} w)/{q}  t = {t:4d}  gcd(N,t) = {g}  primitive minpoly leading coeff = {q//g}")
print("composite primitive examples with content cancellation:", composite_examples[:3])

# theta6 and CF for the four quoted primes
mp.mp.dps = 50
w = mp.mpc(-0.5, mp.sqrt(3)/2)
def cf(x, n=8):
    out = []
    for _ in range(n):
        a = int(mp.floor(x)); out.append(a); x -= a
        if x < mp.mpf('1e-30'): break
        x = 1/x
    return out
for (a, b) in [(3, 1), (4, 1), (5, 2), (5, 3)]:
    q = norm(a, b)
    pc = mp.mpc(a, 0) + b*w
    rho = mp.conj(pc)/pc
    theta = (mp.arg(rho)/(2*mp.pi)) % 1
    theta6 = (6*theta) % 1
    t = tr(mul(conj((a, b)), conj((a, b))))
    print(f"p = {a}+{b}w N={q}: minpoly {q}x^2 - ({t})x + {q}; |rho| = {mp.nstr(abs(rho), 12)}; theta = {mp.nstr(theta, 6)}; theta6 = {mp.nstr(theta6, 6)}; cf(theta6) = {cf(theta6)}")
