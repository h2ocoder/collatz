"""
verify_vivaldi_class.py -- skeptical re-check of the "billiards-vivaldi" probe claim.

Claim under test: for a split Eisenstein prime p (N(p) = q, rational prime q = 1 mod 3) and
mu = u*conj(p), the resonance step z -> (mu z + c(z))/p is the nearest-point rounding of the
rotation rho = mu/p, and in the discretised-rotation parametrisation
    alpha = 2 cos(2 pi theta) = tr(rho) = t/q
is a rational with PRIME denominator q = N(p) (Vivaldi 2006 eq. (2): alpha = q/p, p prime,
|q| < 2p; ABPS 2008 class (4): theta irrational, lambda rational).  Also:
Q(sqrt(alpha^2 - 4)) = Q(sqrt(-3)); Vivaldi's Z[lambda] (lambda a root of x^2 - t x + q^2,
i.e. lambda = q*rho = u*conj(p)^2) is the order Z[u*conj(p)^2] of index |B| in Z[w].

Everything here is EXACT integer / Fraction arithmetic -- no floats in the assertions.

Checks:
  A. all split primes q <= QMAX, all six associates: alpha in lowest terms has denominator
     exactly q; |t| < 2q; alpha not in {0, +-1, +-2} (so theta irrational by Niven);
     4q^2 - t^2 = 3 B^2 (so alpha^2 - 4 = -3 (B/q)^2 and the field is Q(sqrt(-3)));
     lambda = u*conj(p)^2 is a root of x^2 - t x + q^2; index [Z[w] : Z[lambda]] = |B|
     = sqrt((4q^2 - t^2)/3); gcd(B, q) = 1 (so q splits in the order Z[lambda] exactly as
     Vivaldi's eq. (16) requires: x^2 - t x + q^2 = x(x - t) mod q with t != 0 mod q).
  B. PROOF-CHECK that step == nearest point (ties excepted): |mu z / p - w|^2 = N(mu z - p w)/q,
     and mu z - p w runs over the residue class of mu z mod p, so the minimum is attained
     exactly at p w = mu z + c with c the min-norm rep of -mu z.  We count, for every residue
     class of every prime q <= QTIE, how many minimal-norm representatives there are (ties).
  C. The map is NOT Vivaldi's map: Vivaldi's Phi(x,y) = (floor(alpha x) - y, x) is a bijection
     of Z^2 for every alpha; our nearest-point map has collisions (exact count in a window)
     for larger primes, so only the PARAMETER is shared, not the dynamical system.
  D. alpha is not intrinsic: the six associates give six different alpha's (all with
     denominator q); the intrinsic datum is theta6 = {6 theta}.
"""
import math, sys
from fractions import Fraction
from math import gcd, isqrt

QMAX = 3000      # primes for the algebraic checks
QTIE = 400       # primes for the exhaustive tie count (O(q^2) each)

# ---- Eisenstein arithmetic, z = (a, b) = a + b w, w^2 = -1 - w ----------------------------
def norm(z): a, b = z; return a*a - a*b + b*b
def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def conj(z): a, b = z; return (a - b, -b)
def add(x, y): return (x[0] + y[0], x[1] + y[1])
def neg(z): return (-z[0], -z[1])
def tr(z): a, b = z; return 2*a - b
UNITS = [(1,0), (1,1), (0,1), (-1,0), (-1,-1), (0,-1)]   # 1, -w^2, w, -1, w^2, -w

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    r = isqrt(n)
    for d in range(3, r+1, 2):
        if n % d == 0: return False
    return True

def split_prime_rep(q):
    """some a + b w with a^2 - ab + b^2 = q (q = 1 mod 3 prime)."""
    for a in range(1, isqrt(4*q//3) + 2):
        # solve b^2 - a b + (a^2 - q) = 0
        disc = a*a - 4*(a*a - q)
        if disc < 0: continue
        s = isqrt(disc)
        if s*s == disc and (a + s) % 2 == 0:
            return (a, (a + s)//2)
    return None

def divisible(z, p):
    t = mul(z, conj(p)); n = norm(p)
    return t[0] % n == 0 and t[1] % n == 0
def divide(z, p):
    t = mul(z, conj(p)); n = norm(p)
    return (t[0]//n, t[1]//n)

def residue_table(p):
    """for each class mod p (keyed by z*conj(p) mod N(p)): (min norm, list of min-norm reps)."""
    n = norm(p)
    best = {}
    R = int(2*math.sqrt(n)) + 2
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            t = mul((a, b), conj(p)); key = (t[0] % n, t[1] % n)
            nn = norm((a, b))
            if key not in best or nn < best[key][0]:
                best[key] = (nn, [(a, b)])
            elif nn == best[key][0]:
                best[key][1].append((a, b))
    assert len(best) == n, (len(best), n)
    return best

# ---- A. algebraic checks over all split primes ---------------------------------------------
primes = [q for q in range(7, QMAX+1) if q % 3 == 1 and is_prime(q)]
nA = 0; alphas_listed = {}
for q in primes:
    p = split_prime_rep(q); assert p is not None and norm(p) == q
    pb = conj(p)
    alpha_set = set()
    for u in UNITS:
        lam = mul(u, mul(pb, pb))               # lambda = u * conj(p)^2 = q * rho
        A, B = lam
        t = tr(lam)
        alpha = Fraction(t, q)
        assert alpha.denominator == q, (q, u, alpha)               # denominator exactly q
        assert abs(t) < 2*q, (q, t)
        assert alpha not in (0, 1, -1, 2, -2)                       # Niven: theta irrational
        assert 4*q*q - t*t == 3*B*B, (q, t, B)                      # alpha^2 - 4 = -3 (B/q)^2
        # lambda is a root of x^2 - t x + q^2  (exact in Z[w])
        lam2 = mul(lam, lam)
        assert add(add(lam2, neg((t*A, t*B))), (q*q, 0)) == (0, 0)
        # index of Z[lambda] = Z + Z*lambda in Z[w]: |det [[1,0],[A,B]]| = |B|
        assert abs(B) == isqrt((4*q*q - t*t)//3)
        assert gcd(abs(B), q) == 1                                  # order is maximal at q
        assert t % q != 0                                           # q splits in Z[lambda]
        alpha_set.add(alpha)
        nA += 1
    assert len(alpha_set) == 6                                      # six distinct alphas
    if q in (7, 13, 19, 37, 79):
        # the probe's listed values use mu = conj(p) with p = (3,1),(4,1),(5,2),(7,3),(10,3)
        alphas_listed[q] = sorted(alpha_set, key=lambda f: float(f))
print(f"A. {len(primes)} split primes 7..{QMAX}, {nA} (prime, associate) pairs: all exact checks pass")
for q, s in alphas_listed.items():
    print(f"   q={q}: six alphas (one per associate) = {', '.join(str(a) for a in s)}")
# the probe's specific listed values, with its specific representatives
for p, want in [((3,1), Fraction(11,7)), ((4,1), Fraction(23,13)), ((5,2), Fraction(26,19)),
                ((7,3), Fraction(47,37)), ((10,3), Fraction(131,79))]:
    pb = conj(p); lam = mul(pb, pb); q = norm(p)
    got = Fraction(tr(lam), q)
    print(f"   p={p} N={q} conj(p)^2={lam} alpha={got} (claimed {want}) {'OK' if got == want else 'MISMATCH'}"
          f"  alpha^2-4 = {got*got-4} = -3*({Fraction(abs(lam[1]), q)})^2  index[Z[w]:Z[lambda]]={abs(lam[1])}")

# ---- B. ties in minimal-norm representatives (exact) ---------------------------------------
tie_primes = [q for q in primes if q <= QTIE]
tot_classes = tot_tie_classes = 0
for q in tie_primes:
    p = split_prime_rep(q)
    tab = residue_table(p)
    ties = sum(1 for v in tab.values() if len(v[1]) > 1)
    tot_classes += q; tot_tie_classes += ties
    if ties: print(f"   TIE: q={q} has {ties} classes with >1 min-norm representative")
print(f"B. {len(tie_primes)} primes, {tot_classes} residue classes: {tot_tie_classes} with tied min-norm reps")
print("   (step == nearest-point rounding is then an identity: |mu z/p - w|^2 = N(mu z - p w)/q,")
print("    minimised over w exactly when p w = mu z + c, c = min-norm rep of -mu z)")

# ---- C. non-injectivity of our map vs Vivaldi's bijection ----------------------------------
def step(z, p, mu, tab, n):
    t = mul(mu, z); tt = mul(neg(t), conj(p)); key = (tt[0] % n, tt[1] % n)
    c = tab[key][1][0]
    return divide(add(t, c), p)

R = 40
print(f"C. collisions of z -> round(rho z) on coprime z, window |a|,|b| <= {R} (Vivaldi's Phi: always 0)")
for p in [(3,1), (10,3), (12,5), (20,7), (31,5)]:
    n = norm(p); mu = conj(p); tab = residue_table(p)
    imgs = {}; ncop = 0
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z = (a, b)
            if z == (0, 0) or divisible(z, p): continue
            ncop += 1
            imgs.setdefault(step(z, p, mu, tab, n), 0)
            imgs[step(z, p, mu, tab, n)] += 1
    coll = sum(v - 1 for v in imgs.values())
    print(f"   p={p} N={n} prime={is_prime(n)} coprime={ncop} collisions={coll} ({coll/ncop:.3f})")

# Vivaldi's Phi for alpha = 11/7 is a bijection: check injectivity on a window exactly
from fractions import Fraction as F
alpha = F(11, 7)
seen = {}
coll = 0
for x in range(-R, R+1):
    for y in range(-R, R+1):
        img = (math.floor(alpha*x) - y, x)
        if img in seen: coll += 1
        seen[img] = (x, y)
print(f"   Vivaldi Phi, alpha=11/7, same window: collisions={coll} (inverse (x,y)->(y, floor(alpha y)-x))")
print("done")
