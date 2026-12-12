"""
pluta_bijectivity_check.py -- is the repo's 'resonance step is injective for some primes and not
others' finding just Theorem 1 of Pluta-Roussillon-Coeurjolly-Romon-Kenmochi-Ostromoukhov,
'Characterization of bijective digitized rotations on the hexagonal grid' (J. Math. Imaging Vis. 2018)?

Their setting: hexagonal lattice Lambda = Z[w], Euclidean rotation by theta, digitization D = nearest
lattice point (hexagonal Voronoi cell), 'Eisenstein rational' when theta = 2 arg(alpha) for an
Eisenstein integer alpha, i.e. e^{i theta} = alpha/conj(alpha).  Theorem 1: the digitized rotation is
bijective iff alpha (up to units/conjugation) is (1+t) + t w (t > 0) or (2s+1) + (s+1) w (s > 0),
i.e. N(alpha) = t^2 + t + 1 or N(alpha) = 3 s^2 + 3 s + 1.

The repo's resonance step on z coprime to p is step(z) = (conj(p) z + c(z))/p = round(rho z),
rho = conj(p)/p = alpha/conj(alpha) with alpha = conj(p): exactly a Pluta et al. Eisenstein rational
digitized rotation.  Collisions can only occur between adjacent lattice points (|z1 - z2| = 1 < 2/sqrt3),
and a p-multiple pw maps exactly to conj(p) w which is at distance 1 from rho z for adjacent z, so the
collision set of the full digitized rotation equals the collision set of the resonance step on coprime z.

This script counts collisions EXACTLY per residue class mod p (c depends only on z mod p), for every
split prime N(p) < 600, and compares 'injective' with the Theorem-1 criterion on N(p).  Ties in the
smallest-norm representative (rho z on a Voronoi edge) are counted separately, since the repo's
tie-break is lexicographic while Pluta et al. use half-open cells.
"""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nearest_point_rounding import norm, mul, conj, divisible

UNITS = [(1,0), (1,1), (0,1), (-1,0), (-1,-1), (0,-1)]

def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))
def eis_rep(q):
    for a in range(1, int(2*q**0.5) + 2):
        for b in range(0, a + 1):
            if norm(a, b) == q: return (a, b)
    raise ValueError(q)

def residues_with_ties(p):
    n = norm(*p); best = {}; ties = set()
    R = int(2*math.sqrt(n)) + 2
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            t = mul((a, b), conj(p)); key = (t[0] % n, t[1] % n); nn = norm(a, b)
            if key not in best or nn < best[key][0]:
                best[key] = (nn, (a, b)); ties.discard(key)
            elif nn == best[key][0]:
                ties.add(key)
                if (a, b) < best[key][1]: best[key] = (nn, (a, b))
    assert len(best) == n
    return {k: v[1] for k, v in best.items()}, ties

def theorem1(q):
    fam1 = any(t*t + t + 1 == q for t in range(1, int(q**0.5) + 2))
    fam2 = any(3*s*s + 3*s + 1 == q for s in range(1, int(q**0.5) + 2))
    return fam1, fam2

print(f"{'N(p)':>5} {'p':>8} {'collisions':>10} {'tie classes':>11} {'injective':>9} {'Thm1 (t^2+t+1 | 3s^2+3s+1)':>28} {'agree':>5}")
agree_all = True; rows = []
for q in [q for q in range(7, 600) if q % 3 == 1 and is_prime(q)]:
    p = eis_rep(q); mu = conj(p); n = q
    res, ties = residues_with_ties(p)
    def kick(z):
        t = mul(mu, z); tt = mul(t, conj(p)); return res[((-tt[0]) % n, (-tt[1]) % n)]
    # residue classes keyed by z*conj(p) mod n; enumerate coprime classes via coordinates mod n
    seen = set(); coll = 0
    for a in range(n):
        for b in range(n):
            z = (a, b)
            t = mul(z, conj(p)); key = (t[0] % n, t[1] % n)
            if key in seen or key == (0, 0): continue
            seen.add(key)
            c = kick(z)
            for u in UNITS:
                z2 = (a + u[0], b + u[1])
                if divisible(z2, p): continue
                # collision: c(z) - c(z2) == mu*u
                c2 = kick(z2); d = (c[0] - c2[0], c[1] - c2[1])
                if d == mul(mu, u): coll += 1
    assert len(seen) == n - 1
    f1, f2 = theorem1(q)
    inj = coll == 0; thm = f1 or f2
    ok = inj == thm; agree_all &= ok
    rows.append((q, coll, len(ties), inj, thm))
    print(f"{q:>5} {str(p):>8} {coll:>10} {len(ties):>11} {str(inj):>9} {str(f1):>12} {str(f2):>14} {str(ok):>5}")
print(f"\nTheorem 1 of Pluta et al. (2018) predicts injectivity of the resonance step for ALL {len(rows)} split primes < 600: {agree_all}")
print("injective primes:", [r[0] for r in rows if r[3]])
