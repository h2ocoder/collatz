"""
verify_rho_degree.py -- independent check of the "billiards-vivaldi" claim about the resonance
rotation rho = mu/p for split Eisenstein primes p, using exact integer / Fraction arithmetic only
(no sympy), over ALL split primes q = N(p) < QMAX and all six associates and both conjugates.

Claim under test:
  rho = conj(p)/p = conj(p)^2/N(p) in Q(w); degree 1 over Q(w), degree 2 over Q; primitive integer
  minimal polynomial q x^2 - t x + q with q = N(p), t = tr(conj(p)^2); not an algebraic integer
  (leading coefficient q), hence not a root of unity.

Checks (all exact):
  1. rho = pbar^2 / q  (as an element of Q(w) with Fraction coordinates).
  2. |rho|^2 = 1 exactly, so rho satisfies x^2 - (t/q) x + 1 with t = tr(pbar^2) in Z.
  3. PRIMITIVITY: gcd(q, t) = 1.  This is the load-bearing step: if q | t the polynomial
     q x^2 - t x + q would be q times a monic integer polynomial and rho WOULD be an algebraic
     integer.  Proof it never happens: q | t = p^2 + pbar^2 would give p | pbar^2, so p | pbar,
     impossible for split p.  Checked numerically anyway.
  4. Degree exactly 2 over Q: rho is non-real (w-coordinate of pbar^2 is b(b-2a) != 0 for split p).
  5. Identity t = tr(p)^2 - 2q, hence 2cos(2 pi theta) = tr(p)^2/q - 2 in (-2, 2).
  6. Not a root of unity: via (3) (non-integral), and via the Q(w)-argument (roots of unity in
     Q(w) are the six units; rho is a unit iff p | pbar).  Also theta irrational as a corollary.
  7. theta6 = {6 theta} at 50 digits (mpmath on the exact rational coordinates), CF partial
     quotients, compared with the probe's double-precision values for p7 and p13.
  8. Associate / conjugate dependence: minpoly depends on the associate class of p only through
     u^2 (three distinct polynomials per rational prime q from the six associates of p, and their
     conjugates), while theta6 is the same for all six associates of p and is 1 - theta6 for pbar.
"""
import math
from fractions import Fraction
from math import gcd
import mpmath as mp

mp.mp.dps = 50
QMAX = 5000

# ---- Z[w] arithmetic, z = (a, b) = a + b w, w^2 = -1 - w ----
def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def conj(x):
    a, b = x
    return (a - b, -b)
def norm(x):
    a, b = x
    return a*a - a*b + b*b
def tr(x):           # z + conj(z) = 2a - b
    a, b = x
    return 2*a - b
UNITS = [(1,0), (1,1), (0,1), (-1,0), (-1,-1), (0,-1)]   # 1, -w^2=1+w, w, -1, w^2, -w

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    i = 3
    while i*i <= n:
        if n % i == 0: return False
        i += 2
    return True

def split_prime_reps():
    """one Eisenstein prime p = a + b w above each rational prime q = 1 mod 3, q < QMAX."""
    reps = {}
    R = int(2*math.sqrt(QMAX)) + 2
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            n = a*a - a*b + b*b
            if n < QMAX and n % 3 == 1 and is_prime(n) and n not in reps:
                reps[n] = (a, b)
    return dict(sorted(reps.items()))

def to_mpc(x):
    a, b = x
    return mp.mpc(a) + mp.mpc(b) * mp.mpc(mp.mpf(-1)/2, mp.sqrt(3)/2)

def theta_of(num, q):
    """theta = arg(num/q)/(2 pi) mod 1, exact rational coordinates -> 50 digits."""
    z = to_mpc(num) / q
    th = mp.arg(z) / (2*mp.pi)
    return th % 1

def cf(t, n=10):
    out = []
    for _ in range(n):
        a = int(mp.floor(t)); out.append(a)
        f = t - a
        if f < mp.mpf(10)**(-40): break
        t = 1/f
    return out

reps = split_prime_reps()
print(f"{len(reps)} split primes with N(p) < {QMAX}")

n_checked = 0
bad_prim = []; bad_real = []; bad_identity = []; bad_unitmod = []
assoc_poly_classes = {}
for q, p0 in reps.items():
    thetas6_assoc = set()
    polys = set()
    for u in UNITS:
        for cj in (False, True):
            p = mul(u, p0)
            if cj: p = conj(p)
            assert norm(p) == q
            pbar = conj(p)
            # 1. rho = pbar/p = pbar^2/q : multiply numerator and denominator by pbar
            num = mul(pbar, pbar)              # pbar^2 in Z[w]
            # exact Fraction coordinates of rho
            rho = (Fraction(num[0], q), Fraction(num[1], q))
            # 2. |rho|^2 = N(num)/q^2 must equal 1
            if norm(num) != q*q: bad_unitmod.append((q, p))
            t = tr(num)
            # 3. primitivity
            if gcd(q, abs(t)) != 1: bad_prim.append((q, p, t))
            # 4. non-real
            if num[1] == 0: bad_real.append((q, p))
            # 5. identity t = tr(p)^2 - 2q
            if t != tr(p)**2 - 2*q: bad_identity.append((q, p, t, tr(p)))
            # |t| < 2q  (so 2cos in (-2,2))
            assert abs(t) < 2*q
            # 6. rho a unit?  pbar/p in Z[w] iff p | pbar iff q | pbar*conj(p)... = pbar^2 componentwise
            assert not (num[0] % q == 0 and num[1] % q == 0), "rho integral -> unit -> contradiction"
            polys.add((q, -t, q))
            th = theta_of(num, q)
            thetas6_assoc.add((cj, mp.nstr((6*th) % 1, 12)))
            n_checked += 1
    # 8. three distinct polys per q (u^2 ranges over the 3 cube roots of unity), x2 for conjugate
    assoc_poly_classes[q] = len(polys)
    # theta6 identical across the six associates (per conjugate), mirror between conjugates
    t6 = {c: sorted(v for cc, v in thetas6_assoc if cc == c) for c in (False, True)}
    assert len(t6[False]) == 1 and len(t6[True]) == 1, (q, t6)
    assert abs((mp.mpf(t6[False][0]) + mp.mpf(t6[True][0])) % 1) < mp.mpf('1e-9') or \
           abs((mp.mpf(t6[False][0]) + mp.mpf(t6[True][0])) % 1 - 1) < mp.mpf('1e-9'), (q, t6)

print(f"checked {n_checked} (prime, associate, conjugate) triples")
print(f"  |rho|^2 != 1          : {len(bad_unitmod)}")
print(f"  gcd(q, t) != 1        : {len(bad_prim)}   (primitivity -> non-integrality)")
print(f"  rho real (deg 1 /Q)   : {len(bad_real)}")
print(f"  t != tr(p)^2 - 2q     : {len(bad_identity)}")
from collections import Counter
print(f"  distinct primitive polys per rational prime q (over 6 assoc x 2 conj): {Counter(assoc_poly_classes.values())}")
print(f"  theta6 same across six associates, mirrored under conjugation: asserted OK")

# 7. the probe's four examples at 50 digits, mu = pbar (u = 1), no conjugation
print("\nprobe examples, exact and 50-digit:")
for (a, b) in [(3,1), (4,1), (5,2), (5,3)]:
    p = (a, b); q = norm(p); pbar = conj(p); num = mul(pbar, pbar); t = tr(num)
    th = theta_of(num, q); th6 = (6*th) % 1
    # also theta6 directly from rho^6 = pbar^12 / q^6 to cross-check the {6 theta} reduction
    num6 = num
    for _ in range(5): num6 = mul(num6, num)
    th6_direct = theta_of(num6, q**6)
    print(f"  p={a}+{b}w q={q}: rho=({num[0]} + {num[1]} w)/{q}, minpoly {q}x^2 - ({t})x + {q}, "
          f"gcd(q,t)={gcd(q,abs(t))}, tr(p)^2-2q={tr(p)**2-2*q}")
    print(f"     theta={mp.nstr(th, 15)} theta6={mp.nstr(th6, 15)} (direct from rho^6: {mp.nstr(th6_direct, 15)})")
    print(f"     cf(theta6) = {cf(th6, 12)}")
    print(f"     2cos(2 pi theta) = t/q = {Fraction(t, q)} = {t/q:.6f}")

# does theta6 (or its mirror) from an exact rational-coordinate computation ever hit a rational
# with small denominator exactly?  It cannot (theta irrational), but check the nearest for p181 etc.
print("\nirrationality sanity: ||q0*theta6|| for q0 <= 6 at the tongue primes 181, 619, 409:")
for q in (181, 619, 409):
    p = reps[q]; pbar = conj(p); num = mul(pbar, pbar)
    th6 = (6*theta_of(num, q)) % 1
    best = min((abs(k*th6 - mp.nint(k*th6)), k) for k in range(1, 7))
    print(f"  q={q} p={p} theta6={mp.nstr(th6, 12)} min_k<=6 ||k theta6|| = {mp.nstr(best[0], 6)} at k={best[1]}")
