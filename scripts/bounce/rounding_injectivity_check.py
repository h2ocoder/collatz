"""
rounding_injectivity_check.py -- is the nearest-point discretised rotation z -> round(rho z)
on Z[w] a permutation (as Vivaldi's floor-discretised rotation on Z^2 is) or many-to-one?

Counts, for split primes p (mu = conj(p), rho = mu/p), over coprime z in a window |a|,|b| <= R:
  * number of coprime points, number of distinct images, collisions (points sharing an image),
  * images landing in the ideal (p) (= 'extra division' events of the full Collatz-type rule),
  * images landing outside the window (just bookkeeping).
Collisions can only occur between z and z+u with u a unit (|rho u| = 1 < 2/sqrt3 = twice the
covering radius), so the map is 'locally' at most 2-to-1 along lattice edges.
"""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nearest_point_rounding import norm, mul, conj, divisible, divide, residues

def step(z, p, mu, res, n):
    t = mul(mu, z); tt = mul(t, conj(p)); key = ((-tt[0]) % n, (-tt[1]) % n)
    c = res[key]; s = (t[0] + c[0], t[1] + c[1])
    return divide(s, p)

R = 40
print(f"{'p':>8} {'N':>4} {'coprime':>8} {'distinct':>9} {'collisions':>10} {'frac':>6} {'img in (p)':>10} {'frac':>6}")
for p in [(3,1), (4,1), (5,2), (7,3), (10,3), (12,5)]:
    n = norm(*p); mu = conj(p); res = residues(p)
    imgs = {}; ncop = 0; ndiv = 0
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z = (a, b)
            if z == (0, 0) or divisible(z, p): continue
            ncop += 1
            w = step(z, p, mu, res, n)
            imgs.setdefault(w, []).append(z)
            if divisible(w, p): ndiv += 1
    coll = sum(len(v) - 1 for v in imgs.values())
    # check collision partners are adjacent (differ by a unit)
    units = {(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)}
    adj = all((v[i][0]-v[j][0], v[i][1]-v[j][1]) in units
              for v in imgs.values() if len(v) > 1
              for i in range(len(v)) for j in range(len(v)) if i != j)
    print(f"{str(p):>8} {n:>4} {ncop:>8} {len(imgs):>9} {coll:>10} {coll/ncop:>6.3f} {ndiv:>10} {ndiv/ncop:>6.3f}  partners adjacent: {adj}")
