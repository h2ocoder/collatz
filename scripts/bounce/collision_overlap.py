"""
collision_overlap.py -- predicted collision fraction of the nearest-point discretised rotation
z -> round(rho z) on Z[w] from Voronoi-cell geometry.

Two coprime lattice points z, z+u (u a unit) collide iff rho z and rho z + rho u fall in the same
Voronoi cell V of Z[w] (regular hexagon, inradius 1/2, circumradius 1/sqrt3, edge normals at
0, 60, ... degrees).  If the round-off positions rho z mod Z[w] are equidistributed in V (true in
the large-prime limit since the kicks are the N(p) residues), then
    P(z collides with z+u) = A(phi) = area(V  intersect (V - e^{i phi})) / area(V),  phi = arg(rho u),
and A depends on phi only mod 60 degrees, i.e. on theta6.  Each collision pair is counted once
among ncop points with 6 neighbours each, so   collisions/ncop  ~  3 A(phi).
Monte Carlo of A(phi) and comparison with rounding_injectivity_check.py (R = 40):
    p79  (theta = 0.90558): observed 0.076;    p109: observed 0.055;   p7, p13, p19, p37: observed 0.
"""
import numpy as np, math, cmath

rng = np.random.default_rng(1)
def in_hex(x, y):
    # regular hexagon, inradius 1/2, edge normals at k*60 deg
    ok = np.ones_like(x, dtype=bool)
    for k in range(3):
        a = k*math.pi/3
        ok &= np.abs(x*math.cos(a) + y*math.sin(a)) <= 0.5 + 1e-12
    return ok

def A(phi, n=2_000_000):
    # sample uniformly in the hexagon by rejection from the bounding box
    R = 1/math.sqrt(3)
    x = rng.uniform(-R, R, 3*n); y = rng.uniform(-R, R, 3*n)
    m = in_hex(x, y); x, y = x[m][:n], y[m][:n]
    return in_hex(x + math.cos(phi), y + math.sin(phi)).mean()

W = complex(-0.5, math.sqrt(3)/2)
for (a, b), obs in [((3,1), 0.0), ((4,1), 0.0), ((5,2), 0.0), ((7,3), 0.0), ((10,3), 0.076), ((12,5), 0.055)]:
    p = a + b*W; rho = p.conjugate()/p
    theta = cmath.phase(rho)/(2*math.pi) % 1; theta6 = (6*theta) % 1
    phi = 2*math.pi*theta6/6           # angle of rho mod 60 degrees
    Aphi = A(phi)
    print(f"p=({a},{b}) N={a*a-a*b+b*b:>4} theta6={theta6:.4f} phi={math.degrees(phi):5.1f} deg  A={Aphi:.4f}  3A={3*Aphi:.4f}  observed coll/ncop={obs:.3f}")
print("note: A(phi)=0 only at phi = 0 mod 60 deg; small primes show 0 because their N(p) kick values are too coarse to populate the overlap sliver")
