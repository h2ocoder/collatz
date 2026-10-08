"""
nearest_point_rounding.py -- is the resonance step a nearest-lattice-point discretised rotation?

Claim to test (exact, small window): for a split Eisenstein prime p and mu = conj(p)
(N(mu) = N(p)), the resonance step on z coprime to p,
    step(z) = (mu*z + c(z)) / p,   c(z) = smallest-norm representative of -mu*z mod p,
equals  round_{Z[w]}(rho*z),  rho = mu/p, i.e. the Eisenstein integer nearest to the
exactly rotated point rho*z (ties excepted).  Reason: mu*z + c is the point of the ideal
lattice (p) nearest to mu*z, and division by p is a similarity (p)->Z[w].
So the map is the hexagonal-lattice analogue of the Vivaldi / Akiyama-Petho "discretised
rotation", with nearest-point (Voronoi) rounding instead of floor rounding, and with the
sublattice (p) acting as a drain (there z -> z/p instead).

Also checks:
  * kappa = rms |c|/|p| over residue classes against the uniform-hexagon value
    sqrt(5/36) = 0.37268 (rms radius of the Voronoi cell of the unit triangular lattice);
  * alpha = 2cos(2 pi theta) = tr(rho) = tr(conj(p)^2)/N(p) is a rational with prime
    denominator N(p) -- exactly Vivaldi's parameter family alpha = q/p (p prime, |q| < 2p)
    in "The arithmetic of discretized rotations", and ABPS class (4) (lambda rational,
    theta irrational).
"""
import cmath, math
from fractions import Fraction

W = complex(-0.5, math.sqrt(3)/2)

def norm(a, b): return a*a - a*b + b*b
def mul(x, y):
    # (a+bw)(c+dw) = ac + (ad+bc)w + bd w^2, w^2 = -1 - w
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def conj(x):
    a, b = x
    return (a - b, -b)          # conj(a+bw) = a + b w^2 = (a-b) - b w
def cx(x): return x[0] + x[1]*W
def divisible(z, p):
    # p | z  <=>  z*conj(p) == 0 mod N(p) componentwise
    t = mul(z, conj(p)); n = norm(*p)
    return t[0] % n == 0 and t[1] % n == 0
def divide(z, p):
    t = mul(z, conj(p)); n = norm(*p)
    return (t[0]//n, t[1]//n)

def residues(p):
    """smallest-norm representative for each class mod p, keyed by (z*conj(p)) mod N(p)."""
    n = norm(*p)
    best = {}
    R = int(2*math.sqrt(n)) + 2
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            t = mul((a, b), conj(p)); key = (t[0] % n, t[1] % n)
            nn = norm(a, b)
            if key not in best or nn < best[key][0] or (nn == best[key][0] and (a, b) < best[key][1]):
                best[key] = (nn, (a, b))
    assert len(best) == n, (len(best), n)
    return {k: v[1] for k, v in best.items()}

def nearest_eisenstein(zc):
    # brute force over a small neighbourhood of the real/imag coordinates
    b0 = round(zc.imag / (math.sqrt(3)/2)); a0 = round(zc.real + 0.5*b0)
    cands = [(a0+da, b0+db) for da in (-2,-1,0,1,2) for db in (-2,-1,0,1,2)]
    d = [(abs(cx(c) - zc), c) for c in cands]
    d.sort()
    return d[0], d[1]   # best and runner-up (to flag ties)

for p in [(3,1), (4,1), (5,2), (7,2), (10,3)]:   # N = 7, 13, 19, 39? (39 not prime) -> use (7,3)->37
    if norm(*p) == 39: p = (7, 3)
    n = norm(*p); mu = conj(p)
    res = residues(p)
    rho = cx(mu) / cx(p)
    alpha = 2*rho.real
    # kappa
    kap = math.sqrt(sum(norm(*c) for c in res.values()) / n / n)
    # exact rational alpha = tr(conj(p)^2)/N(p)
    pb2 = mul(mu, mu); tr = 2*pb2[0] - pb2[1]      # tr(a+bw) = 2a - b
    assert abs(alpha - tr/n) < 1e-12
    agree = ties = total = 0
    R = 30
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            z = (a, b)
            if z == (0, 0) or divisible(z, p): continue
            t = mul(mu, z); key = ((-t[0]) % n, (-t[1]) % n)
            # c must satisfy mu z + c = 0 mod p: look up residue of -mu z
            tt = mul(t, conj(p)); key = ((-tt[0]) % n, (-tt[1]) % n)
            c = res[key]
            s = (t[0] + c[0], t[1] + c[1]); assert divisible(s, p)
            step = divide(s, p)
            (d1, best), (d2, second) = nearest_eisenstein(rho * cx(z))
            total += 1
            if abs(d1 - d2) < 1e-9: ties += 1
            if step == best or (abs(d1 - d2) < 1e-9 and step == second): agree += 1
            assert abs(abs(cx(step) - rho*cx(z)) - d1) < 1e-9, "step is not at nearest distance"
    print(f"p={p} N={n} alpha=tr(rho)={tr}/{n}={alpha:.5f} theta={cmath.phase(rho)/(2*math.pi)%1:.5f} "
          f"kappa={kap:.4f} (hex uniform {math.sqrt(5/36):.4f}) | step==nearest: {agree}/{total}, ties {ties}")
