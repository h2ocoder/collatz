"""Collatz-like rules on the Gaussian integers Z[i] -- the square-lattice twin of scripts/eisenstein_rules.

z = a + bi is stored as (a, b).  N(z) = a^2 + b^2.  Units {1, i, -1, -i} are the four lattice directions.
lam = 1 + i is the ramified prime above 2 (N = 2).  lam^3 = 2 + 2i has N = 8 and (Z[i]/lam^3)^* has order 4,
represented exactly by the four units: every z coprime to lam (a + b odd) has a unique *direction* u with
z = u (mod 2 + 2i).            [hex analogue: the six units are the coprime residues mod 3 = pi^2]

Rule family (same construction as eisenstein_rules/modulus_scan2.Modulus / make_rule):
    for a modulus m = product of Gaussian primes (a list, with multiplicity),
    p | z for some p | m :  z -> z / p        (first prime in the list that divides z)
    else                 :  z -> mu z + c(z),  c(z) = smallest-norm representative of -mu z  (mod m),
so that mu z + c(z) is the nearest point of the lattice m Z[i] to mu z (Voronoi cell = square).
Critical norm (Moller 1978 / Matthews-Watts first-moment heuristic, ideal version, as in the hex README):
    N(mu)_crit = N(m) * prod_{p | m, distinct} N(p)^{1/(N(p)-1)}.
Resonance: m = (p) a split prime (N(p) = q = 1 mod 4), mu = pbar  =>  z -> round(rho z) with rho = pbar/p:
a discretised rotation by the Pythagorean angle -2 arg p (cos = (a^2 - b^2)/q, sin = -2ab/q).
theta = arg(rho)/2pi; theta4 = {4 theta} is the intrinsic rotation number (quotient by the units).

Family A ("direction rule", hex analogue: pi | z -> z/pi, else mu z + rho u):
    lam | z :  z -> z / lam
    else    :  z -> mu z + rho * direction(z)      (rho a unit)
    mu z + rho u = (mu + rho) u (mod lam^3), so the number of guaranteed lam-divisions after an expansion
    is min(v_lam(mu + rho), 3): tiers 0, 1, 2, >= 3.
"""
from __future__ import annotations
import math, cmath
from collections import Counter
from fractions import Fraction

# ---------- Gaussian arithmetic ----------
def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c)

def add(x, y): return (x[0] + y[0], x[1] + y[1])
def sub(x, y): return (x[0] - y[0], x[1] - y[1])
def neg(z): return (-z[0], -z[1])
def conj(z): return (z[0], -z[1])
def norm(z): return z[0] * z[0] + z[1] * z[1]
def to_complex(z): return complex(z[0], z[1])
def fmt(z): return "%d%+di" % (z[0], z[1])

ONE, I = (1, 0), (0, 1)
UNITS = [ONE, I, neg(ONE), neg(I)]
UNIT_NAME = {ONE: "1", I: "i", neg(ONE): "-1", neg(I): "-i"}
ORD = {ONE: 1, neg(ONE): 2, I: 4, neg(I): 4}          # multiplicative order of each unit
LAMBDA = (1, 1)                                         # 1 + i, N = 2
LAMBDA3 = (2, 2)                                        # (1 + i)^3 = -2 + 2i ~ 2 + 2i, N = 8

def lam_divides(z): return (z[0] + z[1]) % 2 == 0
def div_lam(z):
    """z / (1 + i) = z (1 - i) / 2, assuming lam | z."""
    a, b = mul(z, (1, -1)); assert a % 2 == 0 and b % 2 == 0
    return (a // 2, b // 2)

def divides(d, z):
    """d | z in Z[i]."""
    q = mul(z, conj(d)); Nd = norm(d)
    return q[0] % Nd == 0 and q[1] % Nd == 0

def exact_div(d, z):
    q = mul(z, conj(d)); Nd = norm(d); assert q[0] % Nd == 0 and q[1] % Nd == 0
    return (q[0] // Nd, q[1] // Nd)

def v_lam(z):
    """lam-adic valuation (z != 0)."""
    if z == (0, 0): return float("inf")
    v = 0
    while lam_divides(z): z = div_lam(z); v += 1
    return v

def _mod_lam3(z):
    """Canonical residue of z mod lam^3 = 2 + 2i (8 classes): reduce via z (2 - 2i) / 8."""
    q = mul(z, (2, -2)); x, y = q[0] % 8, q[1] % 8
    return (x, y)

UNIT_BY_RESIDUE = {_mod_lam3(u): u for u in UNITS}
assert len(UNIT_BY_RESIDUE) == 4

def direction(z):
    """The unique unit u with z = u (mod 2 + 2i); None if lam | z."""
    if lam_divides(z): return None
    return UNIT_BY_RESIDUE[_mod_lam3(z)]

# every coprime residue mod lam^3 is a unit:
assert all(direction((a, b)) is not None for a in range(8) for b in range(8) if (a + b) % 2 == 1)

def canonical(cyc):
    k = min(range(len(cyc)), key=lambda i: (norm(cyc[i]), cyc[i]))
    return tuple(cyc[k:] + cyc[:k])

def unit_class(cyc):
    return min(canonical([mul(u, z) for z in cyc]) for u in UNITS)

def unit_mult(z, w):
    """The unit h with w = h z, or None."""
    for h in UNITS:
        if mul(h, z) == w: return h
    return None

# ---------- Voronoi rounding ----------
def small_rep(z, m, Nm):
    """Smallest-norm element of z + (m): nearest point of m Z[i] to z, subtracted.  The four floor corners
    of z conj(m) / N(m) suffice on the square lattice.  Ties broken by (norm, tuple) -- deterministic."""
    num = mul(z, conj(m)); x0, y0 = num[0] // Nm, num[1] // Nm
    best = None
    for dx in (0, 1):
        for dy in (0, 1):
            r = sub(z, mul((x0 + dx, y0 + dy), m)); cand = (norm(r), r)
            if best is None or cand < best: best = cand
    return best[1]

# ---------- moduli and rules ----------
class Prime:
    def __init__(self, name, p):
        self.name, self.p, self.N, self.conj = name, p, norm(p), conj(p)
    def divides(self, z):
        q = mul(z, self.conj); return q[0] % self.N == 0 and q[1] % self.N == 0
    def div(self, z):
        q = mul(z, self.conj); return (q[0] // self.N, q[1] // self.N)
    def __repr__(self): return "Prime(%s=%s, N=%d)" % (self.name, fmt(self.p), self.N)

class Modulus:
    def __init__(self, name, primes):
        self.name, self.primes = name, list(primes)
        m = ONE
        for p in self.primes: m = mul(m, p.p)
        self.m, self.N = m, norm(m)
        self.pred = self.N * math.prod(p.N ** (1 / (p.N - 1)) for p in {q.N: q for q in self.primes}.values())
    def coprime(self, z): return not any(p.divides(z) for p in self.primes)
    def __repr__(self): return "Modulus(%s, N=%d, crit=%.2f)" % (self.name, self.N, self.pred)

def make_rule(M, mu):
    """General rule: divide by the first prime of M that divides z, else mu z + c(z)."""
    Nm, m = M.N, M.m; cache = {}; negmu = neg(mu)
    def step(z):
        for p in M.primes:
            if p.divides(z): return p.div(z)
        key = (z[0] % Nm, z[1] % Nm); c = cache.get(key)
        if c is None: c = small_rep(mul(negmu, z), m, Nm); cache[key] = c
        return add(mul(mu, z), c)
    return step

def make_direction_rule(mu, rho):
    """Family A: lam | z -> z/lam ; else mu z + rho * direction(z)."""
    def step(z):
        if lam_divides(z): return div_lam(z)
        return add(mul(mu, z), mul(rho, direction(z)))
    return step

LAM_PRIME = Prime("lam", LAMBDA)
LAM_MODULUS = Modulus("lam", [LAM_PRIME])

# ---------- orbits and cycle sweeps ----------
def run_orbit(step, z0, max_steps=5000, norm_cap=10 ** 14):
    """(fate, canonical cycle or None, steps, orbit)."""
    seen = {}; orbit = [z0]; z = z0
    for i in range(max_steps):
        if z in seen:
            return "cycle", canonical(orbit[seen[z]:-1]), i, orbit
        seen[z] = i
        z = step(z); orbit.append(z)
        if norm(z) > norm_cap: return "diverge", None, i, orbit
    return "undecided", None, max_steps, orbit

def sweep_cycles(M, mu, R=40, cap=10 ** 15, maxlen=20000, step=None, coprime=None):
    """All cycles reached from the window |a|,|b| <= R.  Returns (list of cycle dicts, divergent fraction).
    Each dict: cyc, len, e (#expansions), k (#divisions per prime name), minN, basin, cls (class mod units).
    Pass step/coprime to sweep a rule that is not a Modulus rule (e.g. the direction rule)."""
    step = step or make_rule(M, mu); coprime = coprime or M.coprime
    fate = {}; cycles = {}; basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap or len(path) > maxlen: res = "div"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
    tot = sum(basin.values()); out = []
    for cyc, cid in cycles.items():
        e = sum(1 for z in cyc if coprime(z))
        k = {}
        if M is not None:
            for j, p in enumerate(M.primes):
                k[p.name] = sum(1 for z in cyc if p.divides(z) and all(not q.divides(z) for q in M.primes[:j]))
        out.append(dict(cyc=cyc, len=len(cyc), e=e, k=k, minN=norm(cyc[0]), basin=basin[cid] / tot, cls=unit_class(cyc)))
    return out, basin["div"] / tot

def quotient_data(cyc_pts, step, coprime):
    """(e_q, h): e_q = number of EXPANSIONS until step^j(z0) = h z0 for a unit h (quotient period, holonomy)."""
    z0 = cyc_pts[0]; z = z0; eq = 0
    for _ in range(1, len(cyc_pts) + 1):
        if coprime(z): eq += 1
        z = step(z); h = unit_mult(z0, z)
        if h is not None: return eq, h
    return None, None

# ---------- rotation numbers and Diophantine helpers ----------
def rotation_theta(mu, p):
    """theta = arg(mu/p)/2pi in [0,1) and theta4 = {4 theta}."""
    rho = to_complex(mu) / to_complex(p); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
    return theta, (4 * theta) % 1

def dist(x): return abs(x - round(x))

def cf(x, n=14):
    a = []; r = x
    for _ in range(n):
        q = math.floor(r); a.append(q)
        if abs(r - q) < 1e-13: break
        r = 1 / (r - q)
    return a

def convergent_denoms(a):
    k0, k1 = 1, 0; out = []
    for ai in a: k0, k1 = k1, ai * k1 + k0; out.append(k1)
    return out[1:]

def best_approx_denoms(theta, emax):
    """Denominators of best approximations of the first kind up to emax (record lows of ||q theta||)."""
    best = 1.0; out = []
    for q in range(1, emax + 1):
        d = dist(q * theta)
        if d < best: best = d; out.append(q)
    return out

# ---------- primes ----------
def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))

def gauss_rep(q):
    """(a, b) with a > b > 0 and a^2 + b^2 = q for a prime q = 1 mod 4 (Hermite-Serret via sqrt(-1) mod q)."""
    c = 2
    while pow(c, (q - 1) // 2, q) != q - 1: c += 1
    r = pow(c, (q - 1) // 4, q)
    a, b = q, r
    while b * b > q: a, b = b, a % b
    x = b; y = math.isqrt(q - x * x); assert x * x + y * y == q, q
    return (max(x, y), min(x, y))

def split_primes(lo, hi):
    """[(q, rep)] for rational primes q = 1 mod 4 in [lo, hi]."""
    return [(q, gauss_rep(q)) for q in range(lo, hi + 1) if q % 4 == 1 and is_prime(q)]

def kappa_rms(p):
    """rms kick |c(z)|/|p| over the residues mod p (= sqrt(second moment of the square Voronoi cell))."""
    Nm = norm(p); reps = {small_rep((a, b), p, Nm) for a in range(Nm) for b in range(Nm)}
    return (sum(norm(c) / Nm for c in reps) / len(reps)) ** 0.5

if __name__ == "__main__":
    # smoke tests
    assert mul((1, 1), (1, -1)) == (2, 0)
    assert div_lam((2, 0)) == (1, -1) and lam_divides((2, 0))
    assert direction((3, 0)) == neg(ONE) and direction((1, 0)) == ONE and direction((0, 1)) == I
    p = Prime("p5", (2, 1)); M = Modulus("p5", [p]); assert M.pred == 5 * 5 ** 0.25
    step = make_rule(M, conj((2, 1)))
    # resonance step = nearest-integer rounding of rho z
    rho = complex(2, -1) / complex(2, 1)
    for a in range(-6, 7):
        for b in range(-6, 7):
            if (a, b) != (0, 0) and M.coprime((a, b)):
                w = rho * complex(a, b); r = exact_div((2, 1), step((a, b))); assert r == (round(w.real), round(w.imag)) or abs(w.real - round(w.real)) == 0.5 or abs(w.imag - round(w.imag)) == 0.5, (a, b, w, r)
    assert gauss_rep(5) == (2, 1) and gauss_rep(13) == (3, 2) and gauss_rep(1000033)[0] ** 2 + gauss_rep(1000033)[1] ** 2 == 1000033
    print("gauss.py OK; lam crit %.3f, lam^2 crit %.3f, lam^3 crit %.3f, p5 crit %.3f, kappa_rms(p5) %.3f kappa_rms(p13) %.3f" % (
        LAM_MODULUS.pred, Modulus("2", [LAM_PRIME, LAM_PRIME]).pred, Modulus("lam3", [LAM_PRIME] * 3).pred, M.pred, kappa_rms((2, 1)), kappa_rms((3, 2))))
