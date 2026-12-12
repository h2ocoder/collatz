"""The trit vector: a Terras theory for Z[omega].

In Z the map T(n) = n/2 (even), (3n+1)/2 (odd) divides by the ramified prime 2 at
EVERY step, and Terras proved n mod 2^k <-> parity word is a bijection {0,1}^k.

Z[omega] has ramified prime pi = 1 - omega, N(pi) = 3, and Z[omega]/pi = F_3. The
analogous map divides by pi at every step:

    E(z) = z/pi            if z = 0 (mod pi)
         = (2z+1)/pi       if z = 1 (mod pi)      [2*1+1 = 3 = 0 mod pi]
         = (2z-1)/pi       if z = 2 (mod pi)      [2*2-1 = 3 = 0 mod pi]

Each step is z -> (c*z + e)/pi with (c,e) = (1,0), (2,+1), (2,-1). So after k steps

    E^k(z) = (2^s z + R(w)) / pi^k ,   s = #{nonzero trits},
    R(w)   = sum_{j: w_j != 0} e_j * pi^j * 2^(#nonzero after j)

and hence the closed-form inverse   z = -R(w) * 2^(-s)  (mod pi^k).

Tests:
  T1  is z mod pi^k -> trit word a BIJECTION {0,1,2}^k?
  T2  does the affine formula hold exactly?
  T3  does the closed-form inverse recover z mod pi^k?
  T4  are trit words uniform (hence incompressible), as parity words are?
"""

import sys
from collections import Counter
from itertools import product

K = int(sys.argv[1]) if len(sys.argv) > 1 else 5

# ---- Z[omega] arithmetic:  z = a + b*omega,  omega^2 = -1 - omega
def mul(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c - b * d)


def add(z, w):
    return (z[0] + w[0], z[1] + w[1])


def smul(k, z):
    return (k * z[0], k * z[1])


PI = (1, -1)            # 1 - omega,  N = 3


def norm(z):
    a, b = z
    return a * a - a * b + b * b


def res_pi(z):
    """z mod pi in F_3:  omega = 1 (mod pi), so residue = (a+b) mod 3."""
    return (z[0] + z[1]) % 3


def div_pi(z):
    """z / (1-omega) = z*(2+omega)/3 ; exact iff (a+b) = 0 mod 3."""
    a, b = z
    assert (a + b) % 3 == 0 and (2 * a - b) % 3 == 0, (z,)
    return ((2 * a - b) // 3, (a + b) // 3)


def pi_pow(k):
    p = (1, 0)
    for _ in range(k):
        p = mul(p, PI)
    return p


def step(z):
    r = res_pi(z)
    if r == 0:
        return div_pi(z), 0
    if r == 1:
        return div_pi(add(smul(2, z), (1, 0))), 1
    return div_pi(add(smul(2, z), (-1, 0))), 2


def word(z, k):
    w = []
    for _ in range(k):
        z, t = step(z)
        w.append(t)
    return tuple(w), z


def from_digits(d):
    """z = sum d_i pi^i  -- the pi-adic digit expansion, 3^k classes mod pi^k."""
    z = (0, 0)
    p = (1, 0)
    for di in d:
        z = add(z, smul(di, p))
        p = mul(p, PI)
    return z


# ---------------------------------------------------------------- T1 bijection
print(f"T1  is z mod pi^k -> trit word a bijection?   (k = 1..{K})")
for k in range(1, K + 1):
    seen = {}
    dup = 0
    for d in product((0, 1, 2), repeat=k):
        z = from_digits(d)
        w, _ = word(z, k)
        if w in seen:
            dup += 1
        seen[w] = d
    print(f"    k={k}: {3**k:>5} residues -> {len(seen):>5} distinct words, collisions {dup}   "
          f"bijection: {len(seen) == 3**k and dup == 0}")

# ---------------------------------------------------------------- T2 affine law
print(f"\nT2  affine law   E^k(z) = (2^s z + R(w)) / pi^k")


def R_of(w):
    R = (0, 0)
    for j in range(len(w)):
        if w[j]:
            e = 1 if w[j] == 1 else -1
            after = sum(1 for t in w[j + 1:] if t)
            R = add(R, smul(e * (2 ** after), pi_pow(j)))
    return R


bad = 0
tested = 0
for d in product((0, 1, 2), repeat=min(K, 5)):
    z = from_digits(d)
    for extra in range(3):
        zz = add(z, mul(smul(extra + 1, (7, 3)), pi_pow(min(K, 5))))
        k = min(K, 5)
        w, zk = word(zz, k)
        s = sum(1 for t in w if t)
        lhs = mul(zk, pi_pow(k))
        rhs = add(smul(2 ** s, zz), R_of(w))
        tested += 1
        bad += lhs != rhs
print(f"    checked {tested} cases: mismatches {bad}   formula holds: {bad == 0}")

# ---------------------------------------------------------------- T3 inverse
print(f"\nT3  closed-form inverse   z = -R(w) * 2^(-s)  (mod pi^k)")


def mod_pi_k(z, k):
    """reduce z to its pi-adic digits mod pi^k"""
    d = []
    for _ in range(k):
        r = res_pi(z)
        d.append(r)
        z = div_pi(add(z, (-r, 0)))
    return tuple(d)


bad = 0
for d in product((0, 1, 2), repeat=min(K, 5)):
    k = min(K, 5)
    z = from_digits(d)
    w, _ = word(z, k)
    s = sum(1 for t in w if t)
    # solve  2^s * x = -R(w)  (mod pi^k)  : 2 is invertible mod pi
    inv = pow(2, -1, 3 ** k) ** s
    target = smul(-1, R_of(w))
    # multiply by inverse of 2^s modulo pi^k : 2^s * inv = 1 + 3^k * m, and 3^k = pi^(2k)*unit
    x = smul(pow(pow(2, s, 3 ** k), -1, 3 ** k), target)
    bad += mod_pi_k(x, k) != d
print(f"    checked {3**min(K,5)} residues: mismatches {bad}   inverse works: {bad == 0}")

# ---------------------------------------------------------------- T4 uniformity
print(f"\nT4  are trit words uniform (incompressible)?")
k = min(K, 6)
c = Counter()
for d in product((0, 1, 2), repeat=k):
    w, _ = word(from_digits(d), k)
    c[w] += 1
vals = Counter(c.values())
print(f"    k={k}: {len(c)} distinct words, multiplicities {dict(vals)}")
print(f"    -> every word occurs exactly once: {set(c.values()) == {1}}")
print(f"       so a k-step trit word costs exactly k trits = {k * 1.585:.2f} bits. No compression.")
