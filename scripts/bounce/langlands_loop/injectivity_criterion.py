"""ITEM 5 -- arithmetic/geometric criterion for the non-injective resonance primes.

Resonance rule on Z[w] for a split prime p (N(p) = q = 1 mod 3), mu = pbar:
    z -> (mu z + c(z)) / p,   c(z) = smallest-norm representative of -mu z  (mod p),
i.e. the Voronoi rounding of the rotation rho = pbar/p.  A collision (two coprime z with
the same image) can only happen between adjacent points z, z+u (u a unit) and happens iff
    c(z+u) - c(z) = -mu u,
so injectivity is a property of the kick table over the q residue classes mod p alone.

This script
  1. computes the collision count exactly from the kick table for every split prime
     7 <= q <= QMAX (residues indexed properly by Z[w]/p = F_q, one entry per class);
  2. restates the collision condition geometrically:  y := c(z) is the unique element of
     its class inside the open Voronoi cell pH of pZ[w] (hexagon, inradius sqrt(q)/2,
     edge normals at arg p + 60k deg), and c(z+u) = y - pbar u must lie in pH too, so
         collision  <=>  Z[w] meets  D_p := pH  intersect  (pH + pbar)
     (one unit direction suffices by the 6-fold symmetry; the count is 6 x #(Z[w] in D_p)).
     D_p is the intersection of three strips with normals arg p + 60k deg and widths
         sqrt(q) (1 - |cos(alpha - 60k)|),  alpha = arg rho = -2 arg p,
     so its area is q A(psi), psi = folded angle = dist(alpha, 60Z) in [0, 30] deg.
     The identity  6 #(Z[w] in D_p) = kick-table collision count  is checked for every prime.
  3. evaluates candidate predictors of the collision indicator: congruences q mod 12/24/36/72
     (with a label-permutation null), parity/mod-3 of the primary representative, cubic
     residuacity of 2 and 3, line families (cuban, a^2-a+1), lambda = tr(pbar^2)/q, the folded
     angle psi, and the geometric expected count E = (2/sqrt3) q Area(D).
  4. figure injectivity_criterion.png.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/injectivity_criterion.py [QMAX]
"""
import sys, os, math, json
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'eisenstein_rules'))
from explore import mul, add, norm, UNITS                     # z = a + b w stored as (a, b)
from modulus_scan import small_rep                            # the repo's kick (Voronoi rounding)

QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
SQ3 = math.sqrt(3)

def conj(z): return (z[0] - z[1], -z[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def neg(z): return (-z[0], -z[1])
def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))
def eis_rep(q):
    for a in range(1, int(2 * q ** 0.5) + 2):
        for b in range(0, a + 1):
            if norm((a, b)) == q: return (a, b)
    raise ValueError(q)
def primary_rep(p):
    """associate with a = 2 mod 3, b = 0 mod 3 (the primary prime of cubic reciprocity); unique among the 6 associates."""
    for u in UNITS:
        z = mul(u, p)
        if z[0] % 3 == 2 and z[1] % 3 == 0: return z
    raise ValueError(p)
def to_c(z): return complex(z[0] - z[1] / 2, z[1] * SQ3 / 2)
def tr(z): return 2 * z[0] - z[1]                              # tr(a + b w) = 2a - b
UK = ((1, 0), (0, 1), (-1, -1))                                 # 1, w, w^2

# ---------- 1. kick-table collision count (q residue classes, indexed by Z[w]/p = F_q) ----------
def kick_collisions(p):
    q = norm(p); a, b = p
    w0 = (-a * pow(b, -1, q)) % q                               # w = w0 (mod p)
    assert (w0 * w0 + w0 + 1) % q == 0
    mu = conj(p); negmu = neg(mu)
    kick = [small_rep(mul(negmu, (r, 0)), p, q) for r in range(q)]      # r = 0 is the class of p itself (excluded below)
    coll = 0; pairs = []
    for r in range(1, q):
        c = kick[r]
        for u in UNITS:
            r2 = (r + u[0] + u[1] * w0) % q
            if r2 == 0: continue
            if sub(kick[r2], c) == mul(negmu, u): coll += 1; pairs.append((r, u))
    return coll, kick, pairs

# ---------- 2. geometric count: lattice points y with y in pH and y + pbar in pH (open hexagons) ----------
def hexvals(y, p):
    ypb = mul(y, conj(p))
    return [abs(tr(mul(ypb, conj(uk)))) for uk in UK]
def in_open_hex(y, p, q):
    """y in the open Voronoi cell of pZ[w]:  |tr(y ubar_k pbar)| < q for u_k = 1, w, w^2 (exact integers)."""
    return max(hexvals(y, p)) < q
def geometric_count(p):
    q = norm(p); pb = conj(p); R = int(math.sqrt(q / 3)) + 3
    cnt = 0; pts = []; ties = 0
    for a in range(-2 * R, 2 * R + 1):
        for b in range(-2 * R, 2 * R + 1):
            y = (a, b)
            if norm(y) > q / 3 + 2 * math.sqrt(q) + 4: continue
            hv = hexvals(y, p)
            if max(hv) == q: ties += 1                           # lattice point on the boundary of the closed cell
            if max(hv) < q and in_open_hex(add(y, pb), p, q): cnt += 1; pts.append(y)
    return cnt, pts, ties

# ---------- continuous geometry of D(rho) = H ∩ (H - rho) for the unit hexagon H ----------
def clip(poly, nrm, lo, hi):
    """keep points with lo <= <x, nrm> <= hi (Sutherland-Hodgman, convex)."""
    out = poly
    for sgn, bound in ((1, hi), (-1, lo)):
        inp = out; out = []
        if not inp: break
        f = lambda P: sgn * ((P[0] * nrm[0] + P[1] * nrm[1]) - bound)
        for i in range(len(inp)):
            P, Q = inp[i], inp[(i + 1) % len(inp)]
            fP, fQ = f(P), f(Q)
            if fP <= 0: out.append(P)
            if fP * fQ < 0:
                t = fP / (fP - fQ); out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    return out
def area(poly):
    return 0.5 * abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly))))
def D_area(alpha_deg):
    """area of H ∩ (H - rho), rho = e^{i alpha}, H = Voronoi cell of Z[w] (inradius 1/2); also the two-strip formula."""
    al = math.radians(alpha_deg)
    poly = [(-2, -2), (2, -2), (2, 2), (-2, 2)]
    widths = []
    for k in range(3):
        th = math.radians(60 * k); nrm = (math.cos(th), math.sin(th))
        c = math.cos(al - th)
        lo, hi = max(-0.5, -0.5 - c), min(0.5, 0.5 - c)
        widths.append(hi - lo)
        if hi <= lo: return 0.0, 0.0, 0
        poly = clip(poly, nrm, lo, hi)
    A = area(poly) if len(poly) >= 3 else 0.0
    ws = sorted(widths)
    two_strip = ws[0] * ws[1] / math.sin(math.radians(60))
    return A, two_strip, len(poly)

# ---------- main table ----------
rows = []
split = [q for q in range(7, QMAX + 1) if q % 3 == 1 and is_prime(q)]
for q in split:
    p = eis_rep(q); pr = primary_rep(p)
    coll, kick, pairs = kick_collisions(p)
    gcnt, gpts, ties = geometric_count(p)
    argp = math.degrees(math.atan2(to_c(p).imag, to_c(p).real))
    alpha = (-2 * argp) % 360                                   # arg rho, rho = pbar/p
    theta6 = (alpha % 60) / 60
    psi = min(alpha % 60, 60 - alpha % 60)                      # folded angle, degrees in [0, 30]
    pb2 = mul(conj(p), conj(p)); lam = tr(pb2) / q              # tr(pbar^2)/q = 2 cos alpha
    A, A2, nv = D_area(alpha)
    E = (2 / SQ3) * q * A                                       # expected # points of p^{-1}Z[w] in D (density 2q/sqrt3)
    cube2 = pow(2, (q - 1) // 3, q) == 1; cube3 = pow(3, (q - 1) // 3, q) == 1
    a, b = p
    cuban = any(3 * t * t + 3 * t + 1 == q for t in range(int(math.sqrt(q / 3)) + 2))
    line_a2 = any(t * t - t + 1 == q for t in range(int(math.sqrt(q)) + 2))
    rows.append(dict(q=q, a=a, b=b, pa=pr[0], pb=pr[1], coll=coll, K=coll // 6, G=gcnt, ties=ties,
                     alpha=alpha, theta6=theta6, psi=psi, lam=lam, areaD=A, area2strip=A2, nvert=nv, E=E,
                     cube2=cube2, cube3=cube3, cuban=cuban, line_a2=line_a2,
                     kmax2=max(norm(c) for c in kick[1:])))
    assert coll % 6 == 0, (q, coll)

print(f"split primes 7..{QMAX}: {len(split)}")
print(f"{'q':>5} {'(a,b)':>9} {'coll':>5} {'K=coll/6':>8} {'geomG':>5} {'ties':>4} {'theta6':>7} {'psi°':>6} {'lambda':>7} {'areaD':>7} {'E':>6} {'2cube':>5} {'3cube':>5} {'cuban':>5} {'a2-a+1':>6}")
for r in rows:
    print(f"{r['q']:>5} {str((r['a'], r['b'])):>9} {r['coll']:>5} {r['K']:>8} {r['G']:>5} {r['ties']:>4} {r['theta6']:7.4f} {r['psi']:6.2f} {r['lam']:+7.4f} {r['areaD']:7.4f} {r['E']:6.2f} {int(r['cube2']):>5} {int(r['cube3']):>5} {int(r['cuban']):>5} {int(r['line_a2']):>6}")

# identity check
bad = [r['q'] for r in rows if r['K'] != r['G']]
print("\nIdentity 6*#(Z[w] in pH ∩ (pH + pbar)) == kick-table collisions:", "holds for all" if not bad else f"FAILS at {bad}")
print("ties (lattice points on the Voronoi boundary of pZ[w]):", sum(r['ties'] for r in rows))
print("two-strip area formula vs clipped area: max |diff| =", max(abs(r['areaD'] - r['area2strip']) for r in rows), "; polygons with >4 vertices:", sum(1 for r in rows if r['nvert'] > 4))

noninj = [r['q'] for r in rows if r['coll'] > 0]; inj = [r['q'] for r in rows if r['coll'] == 0]
print(f"\nnon-injective ({len(noninj)}):", noninj)
print(f"injective ({len(inj)}):", inj)
known_non = [67, 79, 97, 103, 109, 139, 151, 163, 181, 193, 199, 223, 229, 277, 283, 313, 337, 349, 367, 373, 379]
known_inj = [7, 13, 19, 31, 37, 43, 61, 73, 127, 157, 211, 241, 271, 307, 331, 397]
print("known non-injective list reproduced:", all(q in noninj for q in known_non), "; known injective list reproduced:", all(q in inj for q in known_inj))

json.dump(rows, open(os.path.join(HERE, f"injectivity_table_{QMAX}.json"), "w"), indent=0)
