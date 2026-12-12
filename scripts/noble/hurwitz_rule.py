"""Collatz-type rules on the Hurwitz quaternions H -- the 4D continuation of scripts/gaussian_rules (Z[i], 4 units)
and scripts/eisenstein_rules (Z[w], 6 units).  ITEM 5 of the noble-polyhedra investigation, 2026-10-03.

Representation.  z = a + b i + c j + d k in H (a, b, c, d all in Z or all in Z + 1/2) is stored by its DOUBLED
coordinates Z = (2a, 2b, 2c, 2d): four integers of equal parity.  N(z) = a^2 + b^2 + c^2 + d^2 is the reduced norm;
the code keeps qn(Z) = |Z|^2 = 4 N(z) as an integer.  The Hamilton product of doubled coordinates is twice the
doubled coordinates of the product, so Z * W // 2 is exact.  The 24 units (8 Lipschitz +-1, +-i, +-j, +-k and the 16
half-units (+-1 +-i +-j +-k)/2) are the vertices of a 24-cell and form the binary tetrahedral group 2T.

Conventions (non-commutative; fixed once).  pi = 1 + i, N(pi) = 2; P = pi H = H pi is the two-sided prime ideal
above 2 (checked numerically, section a), P^2 = 2H.  "pi | z" means z in P (one notion, P being two-sided).
Division by pi is LEFT division z -> pi^{-1} z = (1 - i) z / 2; right division z pi^{-1} differs from it by the
automorphism z -> pi z pi^{-1} of H (i -> i, j -> k, k -> -j), i.e. by a coordinate change.  Multipliers act by LEFT
multiplication z -> mu z.  With these choices every rule commutes with RIGHT multiplication by units, z -> z u,
PROVIDED every tie (two equally good choices) is broken by a right-invariant key: norms, inner products <., z>, and
finally the quaternion y zbar (invariant because (y u)(z u)^bar = y zbar).  The rules marked "equivariant" below do
exactly that, and right-equivariance is checked exactly (sample x 24 units, and every cycle image C u).  Left
multiplication by a unit u is a symmetry only when u commutes with mu (resp. q).

(a)  Residues: |H/P^k| = 4^k, coprime residues 3 * 4^(k-1); the 24 units give 3, 12, 24, 24, 24 distinct residues
     for k = 1..5.  As SETS the unit residues equal the coprime residues for k = 1 (8-to-1, kernel Q_8) and k = 2
     (2-to-1, kernel {+-1}; (H/2H)^* = 2T/{+-1} = A_4, the tetrahedral rotation group); a BIJECTION (the Z[i] fact
     at lam^3, the Z[w] fact at 3 = -w^2 (1-w)^2) never happens, because 24 is not 3 * 4^(k-1).  From k = 3 on the
     units inject; (H/P^3)^* = 2T x C_2 (order 48) and the units are its index-2 subgroup.  So a "direction" is a
     unit up to sign (read mod 2H); the sign is fixed here geometrically: dir(z) = the unit u = z mod 2H with
     <z, u> > 0 (ties <z, u> = 0 broken by right-invariant keys, see make_direction_rule), so dir(z h) = dir(z) h.
(b)  Direction rule: pi | z -> pi^{-1} z ; else z -> mu z + rho dir(z) (left multiplications).  Forced divisions
     = min(v_P(mu + rho), 2): tiers 0 / 1 / 2 hold 16 / 6 / 2 of the 24 units for every coprime mu, top tier
     rho = +-dir(mu).  Voronoi rule mod P^k:  else-branch z -> mu z + c_k(z), c_k(z) = smallest-norm representative
     of -mu z mod P^k; "lex" = ties broken by a fixed residue table (tails exactly 4^-j over residues, NOT
     equivariant), "equivariant"/vorG = ties broken towards the origin, then by y zbar.  Forced divisions k; tail
     P(extra >= j) = 4^-j EXACTLY over a complete residue system for lex (the geometric tie-breaks agree with 4^-j only
     for large |z|: checked on random boxes up to |coords| <= 3000); first-moment critical norm
         N(mu)_crit = 2^k * 2^(1/3) :  2 = N(pi) is the norm shrink per division, 1/3 = sum_j 4^-j = 1/(|H/P| - 1)
     is the expected number of extra divisions (Z[i]: 2^k * 2^1 because |Z[i]/lam| = 2 = N(lam); here |H/P| = N(pi)^2;
     in index-norm form |H/mu H| = N(mu)^2 this is the Z[i]/Z[w] formula N(m) prod N(p)^(1/(N(p)-1)) with N(P) = 4).
     The tier-2 direction rule is the k = 2 case (crit 2^(7/3) = 5.04).
(c)  Resonance: q a Hurwitz prime of odd norm p, modulus the right ideal qH, mu = qbar:
         z in qH -> q^{-1} z ;   else z -> qbar z + c(z),  c(z) = smallest-norm representative of -qbar z mod qH.
     Expansion followed by the forced division is  z -> round_H(rho z),  rho = q^{-1} qbar = qbar^2 / p,  a UNIT
     quaternion: the nearest-Hurwitz-integer digitisation of the left-isoclinic rotation by rho (both invariant
     planes turn by the same angle alpha, cos alpha = Re(qbar^2)/p = (2 Re(q)^2 - p)/p; single angle, not two).
     The literal map round(qbar z / p) = round(q^{-1} z) is a contraction by sqrt(p) (N(q^{-1}) = 1/p); it is run for
     the record only.  round_H(x) = the better of the nearest Z^4 point and the nearest (Z^4 + h) point,
     h = (1+i+j+k)/2, all comparisons in exact integers; ties (counted) are resolved by the right-invariant keys
     (smaller norm, then smaller y zbar), so the rule is exactly right-equivariant.
     Primes: every Hurwitz element of norm 5, 13, 17 up to sign and the automorphisms of H (conjugation by the 24
     units and by 1 + i); Re q = 0 gives rho = -1 (T(z) = -z exactly) and is not swept.  For each cycle C: e (#
     expansions), e_q and the holonomy h (first return of the orbit of z0 to z0 h), the right-unit class {C u}, the
     number of right-2T orbits among its vertices (= e_q, so the class is vertex-transitive iff e_q = 1), and the
     prediction h = the unit nearest z0^-1 rho^e_q z0, guaranteed when there is no extra division and
     delta = e_q / (sqrt 2 |z0|) < 1/2 (covering radius of H = 1/sqrt 2, units pairwise >= 1 apart).
     An e_q = 1 class is {z0 h^m u}: 24/ord(h) disjoint regular ord(h)-gons whose union z0 2T is a similar copy of the
     24-cell, i.e. a discrete Hopf fibration of a 24-cell (classical geometry), = Hill's G(F) with G = 2T acting on
     the right and F the cycle polygon -- a compound of polygons, not a polyhedron.
     Sub-dynamics: Z[i] (q Gaussian) and Z[w_H], w_H = (-1+i+j+k)/2 (q = (A,B,B,B)/2) are invariant planes; on them the
     H rule is checked to coincide with scripts/gaussian_rules/gauss.py and scripts/eisenstein_rules respectively.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/hurwitz_rule.py
Outputs (same directory): hurwitz_rule.log, hurwitz_rule.json, hurwitz_rule.png, hurwitz_rule_classes.png.
"""
from __future__ import annotations
import os, sys, json, math, time, itertools
from collections import Counter, defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "gaussian_rules"))
LOG = os.path.join(HERE, "hurwitz_rule.log"); JSN = os.path.join(HERE, "hurwitz_rule.json")
PNG = os.path.join(HERE, "hurwitz_rule.png"); PNG2 = os.path.join(HERE, "hurwitz_rule_classes.png")

R_WINDOW = 6            # |coords| <= 6, half-integer points included: 13^4 - 1 + 12^4 = 49,296 points (origin excluded)
S_MAX_B = 3000          # vectorised Brent steps for the Voronoi rules
S_MAX_C = 20000         # vectorised Brent steps for the resonance rules (all orbits settle far earlier)
CAP_QN = 4 * 10 ** 12   # divergence cap on qn = 4N
RNG = np.random.default_rng(20261003)

_logf = None
def log(s=""):
    global _logf
    if _logf is None: _logf = open(LOG, "w", encoding="utf-8")
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

# =====================================================================================================================
# 1. Hurwitz arithmetic in doubled coordinates
# =====================================================================================================================
def qmul(x, y):
    """Hamilton product of raw 4-tuples."""
    a, b, c, d = x; e, f, g, h = y
    return (a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e)

def mul(x, y):
    """Product of two Hurwitz integers in doubled coordinates (exact: the raw product is even)."""
    r = qmul(x, y); return (r[0] // 2, r[1] // 2, r[2] // 2, r[3] // 2)

def add(x, y): return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] + y[3])
def neg(x): return (-x[0], -x[1], -x[2], -x[3])
def conj(x): return (x[0], -x[1], -x[2], -x[3])
def qn(x): return x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3]      # 4 N(z)
def norm(x): return qn(x) // 4
def is_hurwitz(x): return (x[0] & 1) == (x[1] & 1) == (x[2] & 1) == (x[3] & 1)
def to_float(x): return np.array(x, dtype=float) / 2.0

def tiekey(y, z):
    """right-invariant tie-break key: (y u)(z u)^bar = y zbar for every unit u."""
    return mul(y, conj(z))

def fmt(x):
    if x[0] % 2 == 0: return "(%d,%d,%d,%d)" % tuple(t // 2 for t in x)
    return "(%d,%d,%d,%d)/2" % tuple(x)

ONE = (2, 0, 0, 0); I_ = (0, 2, 0, 0); J_ = (0, 0, 2, 0); K_ = (0, 0, 0, 2); ZERO = (0, 0, 0, 0)
PI = (2, 2, 0, 0)                       # 1 + i
W_ = (1, 1, 1, 1); W2_ = (-1, 1, 1, 1)  # w = (1+i+j+k)/2 (order 6), w^2 = (-1+i+j+k)/2 (order 3)
H_HALF = (1, 1, 1, 1)

def _units():
    lip = []
    for i in range(4):
        for s in (2, -2):
            u = [0, 0, 0, 0]; u[i] = s; lip.append(tuple(u))
    half = [tuple(s) for s in itertools.product((1, -1), repeat=4)]
    def pos_first(u): return next(t for t in u if t) > 0
    allu = lip + half
    return sorted(allu, key=lambda u: (not pos_first(u), u[0] % 2 == 1, [-t for t in u]))

UNITS = _units(); assert len(UNITS) == 24 and all(qn(u) == 4 for u in UNITS)
UNIT_INDEX = {u: i for i, u in enumerate(UNITS)}

def unit_name(u):
    if u[0] % 2 == 0:
        i = next(k for k in range(4) if u[k]); return ("" if u[i] > 0 else "-") + "1ijk"[i]
    return "(" + "".join(("+" if t > 0 else "-") + s for t, s in zip(u, "1ijk")) + ")/2"

def unit_order(u):
    x, n = u, 1
    while x != ONE: x = mul(x, u); n += 1
    return n

ORD = {u: unit_order(u) for u in UNITS}
assert Counter(ORD.values()) == Counter({1: 1, 2: 1, 4: 6, 6: 8, 3: 8}), Counter(ORD.values())

def left_div(d, z):
    """d^{-1} z if it is a Hurwitz integer, else None.  d^{-1} = conj(d)/N(d)."""
    y = mul(conj(d), z); Nd = norm(d)
    if any(t % Nd for t in y): return None
    r = (y[0] // Nd, y[1] // Nd, y[2] // Nd, y[3] // Nd)
    return r if is_hurwitz(r) else None

def right_div(z, d):
    y = mul(z, conj(d)); Nd = norm(d)
    if any(t % Nd for t in y): return None
    r = (y[0] // Nd, y[1] // Nd, y[2] // Nd, y[3] // Nd)
    return r if is_hurwitz(r) else None

def v_P(z):
    """P-adic valuation (left divisions by pi); inf for 0."""
    if z == ZERO: return float("inf")
    v = 0
    while True:
        y = left_div(PI, z)
        if y is None: return v
        z = y; v += 1

# ---- vectorised versions (Z: (n, 4) int64 arrays of doubled coordinates) ----
def vmul_l(P, Z):
    a, b, c, d = (int(t) for t in P); e, f, g, h = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3]
    out = np.empty_like(Z)
    out[:, 0] = a * e - b * f - c * g - d * h; out[:, 1] = a * f + b * e + c * h - d * g
    out[:, 2] = a * g - b * h + c * e + d * f; out[:, 3] = a * h + b * g - c * f + d * e
    return out >> 1

def vmul_r(Z, P):
    a, b, c, d = (int(t) for t in P); e, f, g, h = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3]
    out = np.empty_like(Z)
    out[:, 0] = e * a - f * b - g * c - h * d; out[:, 1] = e * b + f * a + g * d - h * c
    out[:, 2] = e * c - f * d + g * a + h * b; out[:, 3] = e * d + f * c - g * b + h * a
    return out >> 1

def vleft_div(D, Z):
    """(mask, quotient) for d^{-1} z; quotient rows are garbage where mask is False."""
    Y = vmul_l(conj(D), Z); Nd = norm(D)
    ok = (Y % Nd == 0).all(1)
    Q = Y // Nd
    par = Q & 1
    ok &= (par[:, 0] == par[:, 1]) & (par[:, 0] == par[:, 2]) & (par[:, 0] == par[:, 3])
    return ok, Q

def vqn(Z): return (Z * Z).sum(1)

def window_points(R):
    ev = np.arange(-2 * R, 2 * R + 1, 2); od = np.arange(-2 * R + 1, 2 * R, 2)
    pts = [np.array(list(itertools.product(v, repeat=4)), dtype=np.int64) for v in (ev, od)]
    Z = np.concatenate(pts); Z = Z[vqn(Z) > 0]
    return Z

# =====================================================================================================================
# 2. Residues mod P^k
# =====================================================================================================================
def key2m(Z, m):
    """Canonical residue of Z mod 2^m H: coords mod 2^(m+1), first coordinate normalised to [0, 2^m)."""
    M = 1 << (m + 1); zm = [t % M for t in Z]
    if zm[0] >= M // 2: zm = [(t + M // 2) % M for t in zm]
    return tuple(zm)

def _shifts(m):
    """Representatives of P^(2m-1) / 2^m H = 2^(m-1) pi {0, 1, w, w^2}."""
    s = 1 << (m - 1)
    return [ZERO] + [tuple(s * t for t in mul(PI, r)) for r in (ONE, W_, W2_)]

def keyP(Z, k):
    """Canonical residue of Z mod P^k (two-sided ideal pi^k H)."""
    m = (k + 1) // 2
    if k % 2 == 0: return key2m(Z, m)
    return min(key2m(add(Z, s), m) for s in _shifts(m))

def residue_system(k):
    """All Hurwitz integers of a box that cover H/P^k, as {key: representative}."""
    m = (k + 1) // 2; M = 1 << (m + 1); reps = {}
    for par in (0, 1):
        for Z in itertools.product(range(par, M, 2), repeat=4):
            reps.setdefault(keyP(Z, k), Z)
    return reps

def section_a():
    log("=" * 100); log("(a) residue structure of H at the prime pi = 1 + i"); log("=" * 100)
    out = {}
    # two-sidedness of P: left divisibility by pi == right divisibility by pi on a box, and pi H pi^{-1} = H on units
    box = [Z for Z in itertools.product(range(-4, 5), repeat=4) if is_hurwitz(Z)]
    bad = sum(1 for Z in box if (left_div(PI, Z) is None) != (right_div(Z, PI) is None))
    auto = {}
    for u in UNITS:
        y = right_div(mul(PI, u), PI)  # pi u pi^{-1}
        auto[u] = y
    auto_ok = all(y in UNIT_INDEX for y in auto.values())
    log("P two-sided: left|pi == right|pi on %d box points, %d mismatches; pi u pi^-1 a unit for all 24 units: %s "
        "(i->%s, j->%s, k->%s)" % (len(box), bad, auto_ok, unit_name(auto[I_]), unit_name(auto[J_]), unit_name(auto[K_])))
    out["P_two_sided_mismatches"] = bad; out["conjugation_by_pi"] = {unit_name(u): unit_name(auto[u]) for u in (I_, J_, K_)}
    assert bad == 0 and auto_ok
    # residue counts
    rows = []
    for k in range(1, 6):
        reps = residue_system(k); n_all = len(reps)
        cop = {key for key, Z in reps.items() if v_P(Z) == 0}
        ukeys = {keyP(u, k) for u in UNITS}
        rows.append(dict(k=k, residues=n_all, coprime=len(cop), unit_residues=len(ukeys),
                         units_subset_of_coprime=ukeys <= cop, coincide=(ukeys == cop)))
        log("k=%d  |H/P^k| = %4d (4^k = %4d)  coprime = %4d (3*4^(k-1) = %4d)  distinct unit residues = %2d  "
            "units == coprime residues: %s" % (k, n_all, 4 ** k, len(cop), 3 * 4 ** (k - 1), len(ukeys), ukeys == cop))
        assert n_all == 4 ** k and len(cop) == 3 * 4 ** (k - 1)
    out["residue_table"] = rows
    # which units are congruent mod P and mod 2H
    for k in (1, 2, 3):
        groups = defaultdict(list)
        for u in UNITS: groups[keyP(u, k)].append(unit_name(u))
        sizes = Counter(len(g) for g in groups.values())
        log("mod P^%d: %d unit classes, sizes %s" % (k, len(groups), dict(sizes)))
        if k <= 2:
            for g in groups.values(): log("    {%s}" % ", ".join(g))
        out["unit_classes_mod_P^%d" % k] = [sorted(g) for g in groups.values()]
    # F_4 structure of H/P
    k1 = lambda Z: keyP(Z, 1)
    f4 = {k1(ZERO): "0", k1(ONE): "1", k1(W_): "w", k1(W2_): "w2"}
    assert len(f4) == 4
    table = {}
    for a, an in ((ONE, "1"), (W_, "w"), (W2_, "w2")):
        for b, bn in ((ONE, "1"), (W_, "w"), (W2_, "w2")):
            table["%s*%s" % (an, bn)] = f4[k1(mul(a, b))]; table["%s+%s" % (an, bn)] = f4[k1(add(a, b))]
    log("H/P = F_4 = {0, 1, w, w^2}: w*w = %s, w*w2 = %s, 1+w = %s, 1+1 = %s, w+w2 = %s  (char 2, w^3 = 1)" % (
        table["w*w"], table["w*w2"], table["1+w"], table["1+1"], table["w+w2"]))
    assert table["w*w"] == "w2" and table["w*w2"] == "1" and table["1+w"] == "w2" and table["1+1"] == "0"
    out["F4_table"] = table
    kernel = sorted(unit_name(u) for u in UNITS if k1(u) == k1(ONE))
    log("kernel of 2T -> F_4^*: %s  (= Q_8)" % kernel); out["kernel_mod_P"] = kernel
    # non-unit coprime classes mod P^3: smallest norms
    reps3 = residue_system(3); minn = {}
    m, M = 2, 8
    for par in (0, 1):
        for Z in itertools.product(range(par - M, M + 1, 2), repeat=4):
            key = keyP(Z, 3); q = qn(Z)
            if key not in minn or q < minn[key][0]: minn[key] = (q, 1, Z)
            elif q == minn[key][0]: minn[key] = (q, minn[key][1] + 1, minn[key][2])
    cop3 = [key for key, Z in reps3.items() if v_P(Z) == 0]
    hist = Counter((minn[key][0] // 4, minn[key][1]) for key in cop3)
    log("coprime classes mod P^3 by (min norm, #min-norm reps): %s" % dict(sorted(hist.items())))
    out["coprime_classes_mod_P3_minnorm_hist"] = {"%d,%d" % k: v for k, v in hist.items()}
    # group structure of (H/P^k)^*
    grp = {}
    for k in (2, 3, 4):
        reps = residue_system(k); cop = {key: Z for key, Z in reps.items() if v_P(Z) == 0}; one = keyP(ONE, k)
        mt = {(a, b): keyP(mul(cop[a], cop[b]), k) for a in cop for b in cop}
        def order(a):
            x, n = a, 1
            while x != one: x = mt[(x, a)]; n += 1
            return n
        orders = Counter(order(a) for a in cop)
        centre = [a for a in cop if all(mt[(a, b)] == mt[(b, a)] for b in cop)]
        ukeys = {keyP(u, k) for u in UNITS}
        # a central involution outside the unit image splits the group as (unit image) x C_2
        split = [a for a in centre if a not in ukeys and order(a) == 2]
        grp[k] = dict(order=len(cop), element_orders=dict(sorted(orders.items())), centre=len(centre),
                      unit_image=len(ukeys), central_involutions_outside_unit_image=len(split))
        log("(H/P^%d)^*: order %d, element orders %s, centre %d, unit image %d, central involutions outside it %d" % (
            k, len(cop), dict(sorted(orders.items())), len(centre), len(ukeys), len(split)))
    assert grp[2]["element_orders"] == {1: 1, 2: 3, 3: 8}                     # A_4
    assert grp[3]["element_orders"] == {1: 1, 2: 3, 3: 8, 4: 12, 6: 24} and grp[3]["central_involutions_outside_unit_image"] > 0
    log("=> (H/2H)^* = A_4 (= 2T/{+-1}, element orders of A_4); (H/P^3)^* = 2T x C_2 (2T injects with index 2 and a "
        "central involution lies outside it)")
    out["unit_groups"] = grp
    return out

# =====================================================================================================================
# 3. Voronoi tables and the direction rule
# =====================================================================================================================
class Voronoi:
    """Smallest-norm representatives of the classes of H/P^k, looked up by the mod-2^m H index.
    c_* (lex): one fixed representative per class (residue-determined -> exact tails, not equivariant at ties).
    g_* (greedy): among ALL smallest-norm representatives c of the class, the one making |W + c| smallest, i.e. the
    nearest point of P^k to W with ties broken towards the origin (right-equivariant off a residual tie set)."""
    def __init__(self, k):
        self.k = k; self.m = m = (k + 1) // 2; self.M = M = 1 << (m + 1)
        self.weights = np.array([1, M, M * M, M ** 3], dtype=np.int64)
        best = {}
        for par in (0, 1):
            for Z in itertools.product(range(par - M, M + 1, 2), repeat=4):
                key = keyP(Z, k); q = qn(Z)
                if key not in best or q < best[key][0]: best[key] = [q, [Z]]
                elif q == best[key][0]: best[key][1].append(Z)
        self.allreps = {key: sorted(v[1]) for key, v in best.items()}
        self.rep = {key: v[0] for key, v in self.allreps.items()}; self.ties = {key: len(v) for key, v in self.allreps.items()}
        assert len(self.rep) == 4 ** k
        T = max(self.ties.values()); self.T = T
        table = np.zeros((M ** 4, 4), dtype=np.int64); seen = np.zeros(M ** 4, dtype=bool)
        tall = np.zeros((M ** 4, T, 4), dtype=np.int64); cnt = np.zeros(M ** 4, dtype=np.int64)
        for par in (0, 1):
            for Z in itertools.product(range(par, M, 2), repeat=4):
                idx = self.index_scalar(Z)
                if not seen[idx]:
                    key = keyP(Z, k); table[idx] = self.rep[key]; seen[idx] = True
                    reps = self.allreps[key]; cnt[idx] = len(reps); tall[idx, :len(reps)] = reps
        self.table = table; self.tall = tall; self.cnt = cnt; self.gties = 0
        coprime_keys = [key for key, Z in self.rep.items() if v_P(Z) == 0]
        self.tie_hist = Counter(self.ties[key] for key in coprime_keys)
        self.minnorm_hist = Counter(norm(self.rep[key]) for key in coprime_keys)
    def index_scalar(self, Z):
        return int(np.dot(key2m(Z, self.m), self.weights))
    def c_scalar(self, X):
        """smallest-norm representative of the class of X (fixed choice)."""
        return tuple(int(t) for t in self.table[self.index_scalar(X)])
    def _idx(self, X):
        M = self.M; zm = X % M
        s = np.where(zm[:, 0] >= M // 2, M // 2, 0)
        zm = (zm + s[:, None]) % M
        return zm @ self.weights
    def c_vec(self, X):
        return self.table[self._idx(X)]
    def g_scalar(self, W, z):
        """greedy: c in the class of -W of smallest norm, then smallest |W + c|, then smallest (W + c) zbar
        (all right-invariant: exact right-equivariance)."""
        reps = self.allreps[keyP(neg(W), self.k)]
        vals = sorted((qn(add(W, c)), tiekey(add(W, c), z), i) for i, c in enumerate(reps))
        return reps[vals[0][2]]
    def g_vec(self, W, Z):
        idx = self._idx(-W); C = self.tall[idx]; n = self.cnt[idx]          # (n, T, 4)
        q = ((W[:, None, :] + C) ** 2).sum(2)
        q = np.where(np.arange(self.T)[None, :] < n[:, None], q, np.iinfo(np.int64).max)
        j = q.argmin(1); out = C[np.arange(len(W)), j]
        if self.T > 1:
            qs = np.sort(q, 1); tie = qs[:, 0] == qs[:, 1]
            for i in np.nonzero(tie)[0]:
                out[i] = self.g_scalar(tuple(int(t) for t in W[i]), tuple(int(t) for t in Z[i]))
            return out, tie
        return out, np.zeros(len(W), bool)

def direction2(Z, _cache={}):
    """unit u with Z = +-u (mod 2H), sign fixed by UNITS order (first-listed of the pair); None if pi | Z."""
    if not _cache:
        for u in UNITS: _cache.setdefault(keyP(u, 2), u)
    return _cache.get(keyP(Z, 2))

_DIR_W = np.array([1, 4, 16, 64], dtype=np.int64)
_DIR_TABLE = np.zeros((256, 4), dtype=np.int64)
for _u in UNITS:
    _DIR_TABLE[int(np.dot(key2m(_u, 1), _DIR_W))] = direction2(_u)
DIR_TIES = [0, 0]

def direction(Z):
    """geometric direction: the unit u with Z = u (mod 2H) and <Z, u> > 0 (right-equivariant: dir(Z h) = dir(Z) h).
    <Z, u> = 0 cannot be decided; then the list-order unit is used and the tie counted.  None if pi | Z."""
    u = direction2(Z)
    if u is None: return None
    s = sum(a * b for a, b in zip(Z, u))
    return u if s >= 0 else neg(u)

def make_voronoi_rule(V, mu, greedy=False):
    negmu = neg(mu)
    def step(z):
        y = left_div(PI, z)
        if y is not None: return y
        w = mul(mu, z)
        return add(w, V.g_scalar(w, z) if greedy else V.c_scalar(mul(negmu, z)))
    def vstep(Z):
        ok, Q = vleft_div(PI, Z)
        W = vmul_l(mu, Z)
        if greedy:
            C, tie = V.g_vec(W, Z); V.gties += int((tie & ~ok).sum())     # ties on the expansion branch
        else:
            C = V.c_vec(-W)
        out = W + C; out[ok] = Q[ok]
        return out, ok
    return step, vstep

def make_direction_rule(mu, rho, geometric=True):
    """pi | z -> pi^{-1} z ; else z -> mu z + s rho v,  v = direction2(z) (z = +-v mod 2H), s = +-1:
    geometric=True: s = sign <z, v> (so s v = dir(z)); if <z, v> = 0, s = the sign giving the smaller |mu z + s rho v|
    (= -sign <mu z, rho v>); if that is 0 too, the smaller quaternion (mu z + s rho v) zbar.  Every criterion is
    invariant under z -> z u, v -> v u, so the rule is exactly right-equivariant (DIR_TIES = [#first-level, #second-level]).
    geometric=False: s = +1 (list-order sign; not equivariant)."""
    def step(z):
        y = left_div(PI, z)
        if y is not None: return y
        v = direction2(z); w = mul(mu, z); c = mul(rho, v)
        if geometric:
            a = sum(x * y for x, y in zip(z, v))
            if a == 0:
                DIR_TIES[0] += 1; b = sum(x * y for x, y in zip(w, c))
                if b == 0:
                    DIR_TIES[1] += 1; sg = 1 if tiekey(add(w, c), z) <= tiekey(add(w, neg(c)), z) else -1
                else: sg = -1 if b > 0 else 1
            else: sg = 1 if a > 0 else -1
            if sg < 0: c = neg(c)
        return add(w, c)
    def vstep(Z):
        ok, Q = vleft_div(PI, Z)
        zm = Z % 4; sh = np.where(zm[:, 0] >= 2, 2, 0); zm = (zm + sh[:, None]) % 4
        Vd = _DIR_TABLE[zm @ _DIR_W]; W = vmul_l(mu, Z); C = vmul_l(rho, Vd)
        if geometric:
            a = (Z * Vd).sum(1); b = (W * C).sum(1)
            sg = np.where(a > 0, 1, np.where(a < 0, -1, np.where(b > 0, -1, 1)))
            exp_ = ~ok; DIR_TIES[0] += int(((a == 0) & exp_).sum())
            dbl = np.nonzero((a == 0) & (b == 0) & exp_)[0]; DIR_TIES[1] += len(dbl)
            for i in dbl:
                w = tuple(int(t) for t in W[i]); c = tuple(int(t) for t in C[i]); z = tuple(int(t) for t in Z[i])
                sg[i] = 1 if tiekey(add(w, c), z) <= tiekey(add(w, neg(c)), z) else -1
            C = C * sg[:, None]
        out = W + C; out[ok] = Q[ok]
        return out, ok
    return step, vstep

def right_equiv_rate(step, Zs, units=None):
    """fraction of (z, u) with step(z u) == step(z) u (exact)."""
    units = units or UNITS; ok = tot = 0
    for Z in Zs:
        z = tuple(int(t) for t in Z); fz = step(z)
        for u in units: tot += 1; ok += (step(mul(z, u)) == mul(fz, u))
    return ok, tot

# =====================================================================================================================
# 4. Vectorised Brent sweep (fates on a window)
# =====================================================================================================================
def canonical(cyc):
    k = min(range(len(cyc)), key=lambda i: (qn(cyc[i]), cyc[i]))
    return tuple(cyc[k:] + cyc[:k])

def brent_sweep(vstep, step, Z0, max_steps, cap_qn=CAP_QN, checkpoints=()):
    """Fates of every row of Z0 under the rule.  Returns dict with fate array (-1 undecided, -2 diverged, >= 0 cycle id),
    the cycles (canonical point tuples), division / expansion counts, checkpoint statistics of the active set."""
    n = len(Z0); fate = np.full(n, -1, dtype=np.int64); det = {}
    active = np.arange(n); Z = Z0.copy(); tort = Z.copy(); next_pow = 1; block_start = 0
    ndiv = nexp = 0; ck = []
    for s in range(1, max_steps + 1):
        Z, dmask = vstep(Z); nd = int(dmask.sum()); ndiv += nd; nexp += len(Z) - nd
        q = vqn(Z); dv = q > cap_qn
        cyc = (Z == tort).all(1) & ~dv
        if cyc.any():
            for i in np.nonzero(cyc)[0]: det[int(active[i])] = (tuple(int(t) for t in Z[i]), s - block_start)
        if dv.any(): fate[active[dv]] = -2
        keep = ~(dv | cyc)
        if not keep.all(): active = active[keep]; Z = Z[keep]; tort = tort[keep]; q = q[keep]
        if s in checkpoints and len(active): ck.append((s, len(active), float(np.median(q)) / 4, float(q.mean()) / 4))
        if len(active) == 0: break
        if s == next_pow: tort = Z.copy(); block_start = s; next_pow *= 2
    cycles = []; point2id = {}
    for idx, (pt, lam) in det.items():
        cid = point2id.get(pt)
        if cid is None:
            cyc = [pt]; z = pt
            for _ in range(lam - 1): z = step(z); cyc.append(z)
            assert step(z) == pt, "Brent period mismatch"
            cyc = canonical(cyc); cid = len(cycles); cycles.append(cyc)
            for p in cyc: point2id[p] = cid
        fate[idx] = cid
    und_q = vqn(Z) / 4 if len(active) else np.zeros(0)
    return dict(fate=fate, cycles=cycles, ndiv=ndiv, nexp=nexp, steps=s, checkpoints=ck, undecided_idx=active,
                undecided_N=und_q)

def fate_summary(res, n):
    f = res["fate"]
    return dict(n=int(n), div=float((f == -2).mean()), cyc=float((f >= 0).mean()), und=float((f == -1).mean()),
                ncycles=len(res["cycles"]), steps=res["steps"], div_per_exp=(res["ndiv"] / res["nexp"] if res["nexp"] else None))

# =====================================================================================================================
# 5. Section (b): direction rule tiers, tails, thresholds, fates
# =====================================================================================================================
def coprime_multipliers(max_norm):
    """One representative per (norm, multiset of |coords|) with 1 < N <= max_norm, coprime to pi (N odd)."""
    seen = {}; r = 2 * int(math.isqrt(max_norm)) + 1
    for par in (0, 1):
        for Z in itertools.product(range(par - r, r + 1, 2), repeat=4):
            N4 = qn(Z)
            if N4 % 4 or N4 // 4 > max_norm or N4 // 4 <= 1 or (N4 // 4) % 2 == 0: continue
            seen.setdefault((N4 // 4, tuple(sorted(abs(t) for t in Z))), Z)
    return [v for k, v in sorted(seen.items())]

def cycle_table(res, step, coprime, nshow=12):
    """per-cycle rows (sorted by basin) + number of right-unit classes among the cycles found."""
    cyc = res["cycles"]; f = res["fate"]
    rows = sorted([dict(len=len(c), e=sum(1 for z in c if coprime(z)), minN=norm(c[0]), basin=float((f == i).mean()),
                        pts=[fmt(z) for z in c] if len(c) <= 12 else None) for i, c in enumerate(cyc)], key=lambda d: -d["basin"])
    ncls = len({unit_class(c) for c in cyc}) if len(cyc) <= 3000 else None
    return rows[:nshow], ncls

def section_b(Z0):
    log(""); log("=" * 100); log("(b) direction rule and Voronoi rules mod P^k"); log("=" * 100)
    out = {}
    V = {k: Voronoi(k) for k in (2, 3, 4)}
    for k in (2, 3, 4):
        log("Voronoi k=%d: coprime classes by #min-norm reps %s; by min norm %s" % (
            k, dict(sorted(V[k].tie_hist.items())), dict(sorted(V[k].minnorm_hist.items()))))
    out["voronoi_tables"] = {k: dict(ties=dict(V[k].tie_hist), minnorm=dict(V[k].minnorm_hist)) for k in (2, 3, 4)}
    # ---- tiers of the direction rule: forced divisions = min(v_P(mu + rho), 2) over the 24 units ----
    mus = coprime_multipliers(15); agg = Counter(); tier_rows = []; top_ok = 0
    for mu in mus:
        forced = Counter(min(v_P(add(mu, rho)), 2) for rho in UNITS)
        top = {rho for rho in UNITS if v_P(add(mu, rho)) >= 2}; d = direction(mu)
        top_ok += (top == {d, neg(d)})
        agg[tuple(sorted(forced.items()))] += 1
        tier_rows.append(dict(mu=fmt(mu), N=norm(mu), forced=dict(forced), top=[unit_name(r) for r in top]))
    log("direction-rule tiers (forced divisions = min(v_P(mu+rho), 2)) over the 24 units, %d multipliers with "
        "1 < N(mu) <= 15 odd: patterns %s; top tier = {+dir(mu), -dir(mu)} for %d/%d" % (
        len(mus), [(dict(p), c) for p, c in agg.items()], top_ok, len(mus)))
    out["tiers"] = tier_rows; out["tier_patterns"] = [[dict(p), c] for p, c in agg.items()]; out["top_tier_is_pm_dir_mu"] = [top_ok, len(mus)]
    # ---- extra-division distribution: exact 4^-j for the residue-defined (Voronoi) rules ----
    tails = {}
    for k in (2, 3):
        J = 4; reps = residue_system(k + J); cop = [Z for Z in reps.values() if v_P(Z) == 0]
        for mu in ((4, 2, 0, 0), (2, 2, 2, 0), (3, 3, 1, 1)):
            extra = []
            for z in cop:
                w = add(mul(mu, z), V[k].c_scalar(mul(neg(mu), z))); v = v_P(w); assert v >= k; extra.append(v - k)
            fr = [sum(1 for e in extra if e >= j) / len(extra) for j in range(1, J + 1)]
            tails["voronoi_k%d_%s" % (k, fmt(mu))] = fr
            log("tail Voronoi k=%d mu=%s over all %d coprime residues mod P^%d: P(extra>=j) = %s  vs 4^-j = %s" % (
                k, fmt(mu), len(cop), k + J, ["%.5f" % f for f in fr], ["%.5f" % 4 ** -j for j in range(1, J + 1)]))
            assert all(abs(f - 4 ** -j) < 1e-12 for j, f in enumerate(fr, 1))
    # direction rule: the sign of dir(z) is geometric, so measure on the window instead
    cz = [tuple(int(t) for t in Z) for Z in Z0 if left_div(PI, tuple(int(t) for t in Z)) is None]
    for mu in ((4, 2, 0, 0), (2, 2, 2, 0), (3, 3, 1, 1)):
        for sgn in (1, -1):
            rho = direction(mu) if sgn > 0 else neg(direction(mu)); st = make_direction_rule(mu, rho)[0]
            ex = [v_P(st(z)) - 2 for z in cz]; assert min(ex) >= 0
            fr = [sum(1 for e in ex if e >= j) / len(ex) for j in range(1, 5)]
            tails["direction_%s_rho%+d" % (fmt(mu), sgn)] = fr
            log("tail direction rule mu=%s rho=%sdir(mu) over the %d coprime window points: P(extra>=j) = %s" % (
                fmt(mu), "+" if sgn > 0 else "-", len(cz), ["%.5f" % f for f in fr]))
    for k in (2, 3):
        for mu in ((4, 2, 0, 0), (3, 3, 1, 1)):
            st = make_voronoi_rule(V[k], mu, greedy=True)[0]
            ex = [v_P(st(z)) - k for z in cz]; assert min(ex) >= 0
            fr = [sum(1 for e in ex if e >= j) / len(ex) for j in range(1, 5)]
            tails["voronoi_greedy_k%d_%s" % (k, fmt(mu))] = fr
            log("tail greedy Voronoi k=%d mu=%s over the %d coprime window points: P(extra>=j) = %s" % (
                k, fmt(mu), len(cz), ["%.5f" % f for f in fr]))
    out["tails"] = tails
    # the window tails of the geometric rules deviate from 4^-j; is that a finite-|z| effect?  Random coprime points
    # in boxes |coords| <= R (integer and half-integer points, 50/50), 200,000 draws per box.
    rng = np.random.default_rng(7); mu = (4, 2, 0, 0); d = direction(mu); scale = {}
    rr = {"direction rho=+dir": make_direction_rule(mu, d)[1], "direction rho=-dir": make_direction_rule(mu, neg(d))[1],
          "Voronoi k=2 equivariant": make_voronoi_rule(V[2], mu, greedy=True)[1], "Voronoi k=2 lex": make_voronoi_rule(V[2], mu)[1],
          "Voronoi k=3 equivariant": make_voronoi_rule(V[3], mu, greedy=True)[1]}
    kk = {"Voronoi k=3 equivariant": 3}
    for Rb in (6, 30, 300, 3000):
        n = 200000; Z = rng.integers(-Rb, Rb + 1, size=(n, 4)) * 2; half = rng.random(n) < 0.5
        Z[half] = rng.integers(-Rb, Rb, size=(int(half.sum()), 4)) * 2 + 1
        ok, _ = vleft_div(PI, Z); Z = Z[~ok]; row = {}
        for name, vs in rr.items():
            Y, _ = vs(Z); v = np.zeros(len(Y), dtype=np.int64); cur = Y; alive = np.ones(len(Y), bool)
            for _ in range(kk.get(name, 2) + 2):
                okd, Qd = vleft_div(PI, cur); alive &= okd; v += alive; cur = np.where(okd[:, None], Qd, cur)
            ex = v - kk.get(name, 2); assert ex.min() >= 0
            row[name] = [float((ex >= 1).mean()), float((ex >= 2).mean())]
        scale[Rb] = dict(n=int(len(Z)), **row)
        log("tail vs scale, mu = 2+i, box |coords| <= %4d (%d coprime points): %s   [4^-1 = 0.25, 4^-2 = 0.0625]" % (
            Rb, len(Z), " | ".join("%s: %.4f, %.4f" % (k, a, b) for k, (a, b) in row.items())))
    out["tails_vs_scale"] = scale
    crit = {k: 2 ** (k + 1 / 3) for k in (2, 3, 4)}
    log("critical norms N(mu)_crit = 2^(k + 1/3): " + ", ".join("k=%d: %.3f" % (k, v) for k, v in crit.items()) +
        "   (direction rule: tier 2 -> 2^(7/3); tier 1 -> 2 (exactly one division, no tail); tier 0 -> 1)")
    out["crit"] = crit
    # ---- direction rule vs Voronoi k = 2 (both add a unit = mu dir(z) mod 2H; they can differ in sign) ----
    samp = Z0[RNG.choice(len(Z0), 3000, replace=False)]
    cmpd = {}
    for mu in ((4, 2, 0, 0), (3, 3, 1, 1)):
        s2, _ = make_voronoi_rule(V[2], mu); g2, _ = make_voronoi_rule(V[2], mu, greedy=True); d = direction(mu)
        sp, _ = make_direction_rule(mu, d); sm, _ = make_direction_rule(mu, neg(d))
        n = eqp = eqm = gp = gm = 0
        for Z in samp:
            z = tuple(int(t) for t in Z)
            if left_div(PI, z) is not None: continue
            a = s2(z); g = g2(z); n += 1; eqp += (a == sp(z)); eqm += (a == sm(z)); gp += (g == sp(z)); gm += (g == sm(z))
        cmpd[fmt(mu)] = dict(n=n, lex_eq_plus=eqp, lex_eq_minus=eqm, greedy_eq_plus=gp, greedy_eq_minus=gm)
        log("direction rule vs Voronoi k=2, mu=%s, %d coprime sample points: lex-Voronoi equals rho=+dir(mu) on %d, rho=-dir(mu) on %d "
            "(sum %d of %d: both add +-rho dir(z); the shortfall = <z, v> = 0 ties, where the two direction rules can coincide); "
            "greedy-Voronoi equals rho=+dir(mu) on %d, rho=-dir(mu) on %d" % (fmt(mu), n, eqp, eqm, eqp + eqm, n, gp, gm))
    out["direction_vs_voronoi2"] = cmpd
    # ---- equivariance (units act on the right; all multiplications in the rules are on the left) ----
    eqv = {}; samp = Z0[RNG.choice(len(Z0), 400, replace=False)]; mu = (4, 2, 0, 0); d = direction(mu)
    for name, st in (("direction_geometric_sign", make_direction_rule(mu, d)[0]),
                     ("direction_list_sign", make_direction_rule(mu, d, geometric=False)[0]),
                     ("voronoi_k2", make_voronoi_rule(V[2], mu)[0]), ("voronoi_k3", make_voronoi_rule(V[3], mu)[0]),
                     ("voronoi_k4", make_voronoi_rule(V[4], mu)[0]),
                     ("voronoi_greedy_k2", make_voronoi_rule(V[2], mu, greedy=True)[0]),
                     ("voronoi_greedy_k3", make_voronoi_rule(V[3], mu, greedy=True)[0]),
                     ("voronoi_greedy_k4", make_voronoi_rule(V[4], mu, greedy=True)[0])):
        ok, tot = right_equiv_rate(st, samp); eqv[name] = [ok, tot]
    lok = ltot = 0; st = make_direction_rule(mu, d)[0]
    for Z in samp[:200]:
        z = tuple(int(t) for t in Z); fz = st(z)
        for u in UNITS: ltot += 1; lok += (st(mul(u, z)) == mul(u, fz))
    eqv["direction_geometric_sign_LEFT"] = [lok, ltot]
    log("right-equivariance f(z u) == f(z) u, mu = 2+i, 400 sample points x 24 units: %s ; left f(u z) == u f(z) for the "
        "geometric direction rule: %d/%d" % ({k: "%d/%d" % tuple(v) for k, v in eqv.items() if not k.endswith("LEFT")}, lok, ltot))
    out["equivariance"] = eqv
    # ---- fates on the window ----
    fates = []
    sel = [(3, (2, 2, 2, 0)), (3, (3, 1, 1, 1)), (5, (4, 2, 0, 0)), (5, (3, 3, 1, 1)), (7, (4, 2, 2, 2)), (7, (5, 1, 1, 1)),
           (9, (6, 0, 0, 0)), (9, (4, 4, 2, 0)), (11, (6, 2, 2, 0)), (11, (5, 3, 3, 1)), (13, (6, 4, 0, 0)), (13, (7, 1, 1, 1)),
           (15, (7, 3, 1, 1)), (17, (8, 2, 0, 0)), (19, (8, 2, 2, 2)), (21, (8, 4, 2, 0))]
    rules = []
    for N, mu in sel:
        assert norm(mu) == N and v_P(mu) == 0, (mu, norm(mu))
        if N <= 9:
            d = direction(mu)
            for sgn in (1, -1):
                st, vst = make_direction_rule(mu, d if sgn > 0 else neg(d))
                rules.append((N, mu, "dir%+d" % sgn, 2, st, vst))
        for k in (2, 3, 4):
            if k == 4 and N < 9: continue
            if k == 2 and N > 13: continue
            st, vst = make_voronoi_rule(V[k], mu); rules.append((N, mu, "vor%d" % k, k, st, vst))
            st, vst = make_voronoi_rule(V[k], mu, greedy=True); rules.append((N, mu, "vorG%d" % k, k, st, vst))
    coprime = lambda z: left_div(PI, z) is None
    for N, mu, name, k, step, vstep in rules:
        samp = Z0[RNG.choice(len(Z0), 200, replace=False)]
        vs, _ = vstep(samp); assert all(tuple(int(t) for t in vs[i]) == step(tuple(int(t) for t in samp[i])) for i in range(len(samp))), name
        DIR_TIES[0] = DIR_TIES[1] = 0
        for v in V.values(): v.gties = 0
        t0 = time.time(); res = brent_sweep(vstep, step, Z0, S_MAX_B, checkpoints=(500, 1000, 2000, 3000)); dt = time.time() - t0
        summ = fate_summary(res, len(Z0)); rows, ncls = cycle_table(res, step, coprime)
        ratio = N / crit[k]
        row = dict(N=N, mu=fmt(mu), rule=name, k=k, crit=crit[k], ratio=ratio, **summ, n_unit_classes=ncls, cycles=rows, t=dt,
                   ties=(list(DIR_TIES) if name.startswith("dir") else [V[k].gties] if name.startswith("vorG") else None),
                   checkpoints=res["checkpoints"],
                   und_medN=float(np.median(res["undecided_N"])) if len(res["undecided_N"]) else None)
        fates.append(row)
        log("N=%2d mu=%-14s %-6s crit=%6.2f N/crit=%.2f  div %.4f cyc %.4f und %.4f  #cycles %4d (%s right-unit classes)  "
            "div/exp %.3f (k+1/3=%.3f)  steps %d  ties %s  %.1fs  top cycles (len,e,minN,basin) %s" % (
            N, fmt(mu), name, crit[k], ratio, summ["div"], summ["cyc"], summ["und"], summ["ncycles"], ncls,
            summ["div_per_exp"] or 0, k + 1 / 3, summ["steps"], row["ties"], dt,
            [(c["len"], c["e"], c["minN"], round(c["basin"], 3)) for c in rows[:4]]))
    out["fates"] = fates
    return out

# =====================================================================================================================
# 6. Section (c): resonance rules
# =====================================================================================================================
def round_H(W, p):
    """nearest Hurwitz integer to the point W/(2p) (W doubled coords of a Hurwitz integer): (doubled coords, nonunique)."""
    A = tuple(2 * ((t + p) // (2 * p)) for t in W); B = tuple(1 + 2 * (t // (2 * p)) for t in W)
    dA = sum((t - p * a) ** 2 for t, a in zip(W, A)); dB = sum((t - p * b) ** 2 for t, b in zip(W, B))
    if dA <= dB:
        nonu = dA == dB or any((t + p) % (2 * p) == 0 for t in W); return A, nonu
    return B, any(t % (2 * p) == 0 for t in W)

def round_H_exact(W, p, z):
    """all nearest Hurwitz integers y to W/(2p) (W = doubled coords of qbar^2 z); returns (choice, residual_tie):
    smallest distance, then smallest norm, then lexicographically smallest quaternion y zbar.  All three keys are
    invariant under (y, z) -> (y u, z u), so the choice is exactly right-equivariant; residual_tie = the norm
    criterion did not decide (the y zbar key did)."""
    cands = []
    for coset in (0, 1):
        opts = []
        for t in W:
            if coset == 0:
                a = 2 * ((t + p) // (2 * p)); opts.append((a, a - 2) if (t + p) % (2 * p) == 0 else (a,))
            else:
                b = 1 + 2 * (t // (2 * p)); opts.append((b, b - 2) if t % (2 * p) == 0 else (b,))
        for c in itertools.product(*opts):
            cands.append((sum((t - p * x) ** 2 for t, x in zip(W, c)), qn(c), tiekey(c, z), c))
    cands.sort(); d0 = cands[0][0]
    best = [c for c in cands if c[0] == d0]
    return best[0][3], (len(best) > 1 and best[0][1] == best[1][1])

def vround_H(W, p):
    A = 2 * ((W + p) // (2 * p)); B = 1 + 2 * (W // (2 * p))
    dA = ((W - p * A) ** 2).sum(1); dB = ((W - p * B) ** 2).sum(1)
    useA = dA <= dB
    out = np.where(useA[:, None], A, B)
    nonu = (dA == dB) | (useA & ((W + p) % (2 * p) == 0).any(1)) | (~useA & (W % (2 * p) == 0).any(1))
    return out, nonu

class Resonance:
    """z in qH -> q^{-1} z ;  else z -> q * round_H(qbar^2 z / p)  (= qbar z + c(z), c = smallest-norm rep of -qbar z mod qH).
    Ties of the nearest-point problem are resolved by right-invariant keys (round_H_exact: towards the origin, then by
    y zbar), which makes the rule exactly right-equivariant; ties = #tied expansions, rties = #ties the norm key left open."""
    def __init__(self, q, label=None):
        self.q = q; self.p = norm(q); self.qbar = conj(q); self.q2 = mul(self.qbar, self.qbar)  # qbar^2
        self.label = label or fmt(q)
        self.rho = to_float(self.q2) / self.p            # unit quaternion
        self.cos_alpha = float(self.rho[0]); self.alpha = math.acos(max(-1, min(1, self.cos_alpha)))
        self.theta = self.alpha / (2 * math.pi)
        im = self.rho[1:]; self.axis = im / np.linalg.norm(im) if np.linalg.norm(im) > 1e-12 else None
        self.ties = 0; self.rties = 0
    def T(self, z):
        """combined map: nearest Hurwitz integer to rho z (ties towards the origin)."""
        W = mul(self.q2, z); y, nonu = round_H(W, self.p)
        if nonu:
            self.ties += 1; y, r = round_H_exact(W, self.p, z); self.rties += r
        return y
    def coprime(self, z): return left_div(self.q, z) is None
    def step(self, z):
        y = left_div(self.q, z)
        if y is not None: return y
        return mul(self.q, self.T(z))
    def vstep(self, Z):
        ok, Q = vleft_div(self.q, Z)
        W = vmul_l(self.q2, Z); Y, nonu = vround_H(W, self.p)
        fix = np.nonzero(nonu & ~ok)[0]
        for i in fix:
            y, r = round_H_exact(tuple(int(t) for t in W[i]), self.p, tuple(int(t) for t in Z[i])); Y[i] = y; self.rties += r
        self.ties += len(fix)
        out = vmul_l(self.q, Y); out[ok] = Q[ok]
        return out, ok
    def vT0(self, Z):
        """the literal contraction round(qbar z / p)."""
        Y, _ = vround_H(vmul_l(self.qbar, Z), self.p); return Y, np.zeros(len(Z), dtype=bool)
    def T0(self, z): return round_H(mul(self.qbar, z), self.p)[0]

def unit_class(cyc):
    return min(canonical([mul(z, u) for z in cyc]) for u in UNITS)

def class_key(cyc):
    """min over the cycle's points of the smallest point of their right-unit orbit (same for C and C u)."""
    return min(min((qn(w), w) for w in (mul(z, u) for u in UNITS)) for z in cyc)

def quotient_data_fast(cyc, coprime):
    """(e_q, h, z0, i0): z0 = first coprime point; first return of the orbit of z0 to z0 h (h a unit, right side);
    e_q = number of expansions (coprime points) on the way."""
    i0 = next(i for i, z in enumerate(cyc) if coprime(z)); z0 = cyc[i0]; L = len(cyc)
    pos = {z: i for i, z in enumerate(cyc)}
    best = None
    for u in UNITS:
        j = pos.get(mul(z0, u))
        if j is None: continue
        d = (j - i0) % L or L
        if best is None or d < best[0]: best = (d, u)
    d, h = best
    eq = sum(1 for t in range(d) if coprime(cyc[(i0 + t) % L]))
    return eq, h, z0, i0

def fquat(x, y):
    return np.array(qmul(tuple(x), tuple(y)), dtype=float)

def plane_coords(res, cyc, z0):
    """coordinates of the cycle points in the plane span{z0, v z0} (v = rotation axis) + out-of-plane distance."""
    z = to_float(z0); e1 = z / np.linalg.norm(z)
    v = np.concatenate([[0.0], res.axis]); e2 = fquat(v, z); e2 /= np.linalg.norm(e2)
    assert abs(e1 @ e2) < 1e-9
    pts = np.array([to_float(c) for c in cyc])
    x, y = pts @ e1, pts @ e2; off = np.linalg.norm(pts - np.outer(x, e1) - np.outer(y, e2), axis=1)
    return x, y, off

def total_turn(x, y):
    a = np.arctan2(y, x); d = np.diff(np.concatenate([a, a[:1]])); d = (d + math.pi) % (2 * math.pi) - math.pi
    return float(d.sum() / (2 * math.pi))

def gauss_cycles_2d(rep, R):
    import gauss
    p = gauss.Prime("p%d" % gauss.norm(rep), rep); M = gauss.Modulus(p.name, [p])
    cyc, dv = gauss.sweep_cycles(M, gauss.conj(rep), R=R, maxlen=60000)
    return [frozenset((2 * a, 2 * b, 0, 0) for a, b in c["cyc"]) for c in cyc], dv

def hex_embedded_check(res, q, cycles, R=12):
    """q = (A, B, B, B)/2 lies in Z[w_H], w_H = (-1+i+j+k)/2 (a copy of the Eisenstein integers, w_H^2 + w_H + 1 = 0).
    Embed Z[w] -> H, a + b w -> a + b w_H (doubled (2a - b, b, b, b)), and compare with scripts/eisenstein_rules:
    the resonance rule there (modulus = prime p_E, mu = conj(p_E), nearest point of p_E Z[w], 4 hex corners) must
    agree with the H rule on every Eisenstein point of the box |a|, |b| <= R (the nearest Hurwitz integer to a point
    of the plane Q(w_H) is always in the plane: off-plane Hurwitz integers are >= sqrt(2/3) > 1/sqrt(3) away)."""
    sys.path.insert(0, os.path.join(HERE, "..", "eisenstein_rules"))
    import explore as ex, modulus_scan2 as ms2, cycles as ecyc
    A, B = q[0], q[1]; pe = ((A + B) // 2, B); assert ex.norm(pe) == res.p
    M = ms2.Modulus("q", [ms2.Prime("q", pe)]); mu = (pe[0] - pe[1], -pe[1]); st = ms2.make_rule(M, mu)
    E = lambda z: (2 * z[0] - z[1], z[1], z[1], z[1])
    mism = tot = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if (a, b) == (0, 0): continue
            tot += 1; mism += (E(st((a, b))) != res.step(E((a, b))))
    ec, _ = ecyc.sweep_cycles(M, mu, R=R)
    hex_sets = {frozenset(E(z) for z in c["cyc"]) for c in ec}
    inpl = {frozenset(c) for c in cycles if all(z[1] == z[2] == z[3] for z in c)}
    return dict(eis_prime=list(pe), points=tot, step_mismatches=mism, n_hex_cycles_R=len(ec), n_inplane_H_cycles=len(inpl),
                inplane_subset_of_hex=inpl <= hex_sets)

# ---- conjugacy classes of 2T and the automorphisms of H used to classify the primes ----
def conjugacy_classes():
    seen = {}; out = []
    for u in UNITS:
        if u in seen: continue
        cls = sorted({mul(mul(g, u), conj(g)) for g in UNITS}, key=lambda t: UNIT_INDEX[t])
        for c in cls: seen[c] = len(out)
        out.append(cls)
    return out, seen

CONJ_CLASSES, CONJ_OF = conjugacy_classes()
def conj_label(h):
    cls = CONJ_CLASSES[CONJ_OF[h]]
    return "ord%d:%s(%d)" % (ORD[h], unit_name(cls[0]), len(cls))

def aut_orbit(q):
    """orbit of q under conjugation by the 24 units and by pi = 1 + i (pi H pi^-1 = H): the automorphism group of H
    induced by the binary octahedral group; rules for q and g q g^-1 are conjugate by the lattice isometry z -> g z g^-1."""
    orb = {q}; fr = [q]
    def by_pi(z):
        y = mul(mul(PI, z), conj(PI)); return tuple(t // 2 for t in y)
    while fr:
        x = fr.pop()
        for y in [mul(mul(g, x), conj(g)) for g in UNITS] + [by_pi(x)]:
            if y not in orb: orb.add(y); fr.append(y)
    return orb

def prime_classes(p):
    """Hurwitz elements of norm p up to sign and automorphisms; returns list of (representative, orbit size)."""
    r = 2 * int(math.isqrt(p)) + 1; els = []
    for par in (0, 1):
        for Z in itertools.product(range(par - r, r + 1, 2), repeat=4):
            if qn(Z) == 4 * p: els.append(Z)
    assert len(els) == 24 * (p + 1), (p, len(els))
    left = set(els); classes = []
    while left:
        q = max(left, key=lambda z: (z[0], z[2] == 0 and z[3] == 0, z))
        orb = aut_orbit(q) | {neg(x) for x in aut_orbit(q)}
        classes.append((q, len(orb))); left -= orb
    return sorted(classes, key=lambda t: -t[0][0])

def section_c(Z0):
    log(""); log("=" * 100)
    log("(c) resonance rules: z in qH -> q^-1 z ; else z -> q round_H(qbar^2 z / p)  (left-isoclinic rotation, digitised)")
    log("=" * 100)
    log("conjugacy classes of 2T: %s" % [(ORD[c[0]], len(c), unit_name(c[0])) for c in CONJ_CLASSES])
    primes = []
    for p in (5, 13, 17):
        cl = prime_classes(p)
        log("p=%d: %d Hurwitz elements of norm p (= 24(p+1)), %d classes up to sign and automorphisms of H: %s" % (
            p, 24 * (p + 1), len(cl), [(fmt(q), n, "Re=%s" % (q[0] / 2)) for q, n in cl]))
        for q, n in cl: primes.append((p, q, n))
    out = []; figs = dict(eq1=None, big=None); escape = {}
    for p, q, orbsize in primes:
        res = Resonance(q)
        if res.axis is None or abs(res.cos_alpha + 1) < 1e-12:
            log("p=%2d q=%-14s Re q = 0: rho = qbar^2/p = -1 exactly, T(z) = -z, every cycle is {z, -qz, -z, qz} (e=2, e_q=1, h=-1); "
                "not swept" % (p, fmt(q)))
            out.append(dict(p=p, q=fmt(q), re_q=q[0] / 2, cos_alpha=-1.0, trivial=True)); continue
        step, vstep = res.step, res.vstep
        # equivariance checks on a sample (exact): right units commute with the rule, left units do not
        samp = Z0[RNG.choice(len(Z0), 1000, replace=False)]; r_ok = l_ok = tot = 0
        cent = [u for u in UNITS if mul(u, q) == mul(q, u)]; lc_ok = lc_tot = 0
        for Z in samp:
            z = tuple(int(t) for t in Z); fz = step(z)
            for u in UNITS:
                tot += 1; r_ok += (step(mul(z, u)) == mul(fz, u)); lu = (step(mul(u, z)) == mul(u, fz)); l_ok += lu
                if u in cent: lc_tot += 1; lc_ok += lu
        vs, _ = vstep(samp); assert all(tuple(int(t) for t in vs[i]) == step(tuple(int(t) for t in samp[i])) for i in range(len(samp)))
        res.ties = res.rties = 0
        t0 = time.time(); sw = brent_sweep(vstep, step, Z0, S_MAX_C, cap_qn=CAP_QN, checkpoints=(250, 500, 1000, 2000, 4000, 8000))
        dt = time.time() - t0
        summ = fate_summary(sw, len(Z0)); cycles = sw["cycles"]; fate = sw["fate"]
        ties, rties = res.ties, res.rties
        # group the cycles into right-unit classes
        groups = defaultdict(list)
        for i, c in enumerate(cycles): groups[class_key(c)].append(i)
        rows = []
        for key, idxs in groups.items():
            c = cycles[idxs[0]]; L = len(c)
            e = sum(1 for z in c if res.coprime(z))
            eq, h, z0, i0 = quotient_data_fast(c, res.coprime)
            # exact equivariance on the cycle: every right image C u is again a cycle of the rule (one vectorised step)
            IM = np.array([[mul(z, u) for z in c] for u in UNITS], dtype=np.int64)          # (24, L, 4)
            nxt, _ = vstep(IM.reshape(-1, 4)); nxt = nxt.reshape(24, L, 4)
            images_ok = bool((nxt == np.roll(IM, -1, axis=1)).all())
            n_images = len({frozenset(map(tuple, IM[j].tolist())) for j in range(24)})
            # exact-rotation prediction: z0 h ~ rho^eq z0  =>  Re(h) ~ cos(eq alpha).  Without extra divisions the
            # accumulated rounding error is <= eq / sqrt(2) (covering radius of H), so |h - z0^-1 rho^eq z0| <= delta:
            extra = L - 2 * e
            pred_re = math.cos(eq * res.alpha); delta = eq / (math.sqrt(2) * math.sqrt(norm(z0)))
            near_re = min((1.0, 0.5, 0.0, -0.5, -1.0), key=lambda t: abs(t - pred_re))
            g = np.array([1.0, 0, 0, 0])
            for _ in range(eq): g = fquat(res.rho, g)
            zf = to_float(z0); g = fquat(fquat(np.array([zf[0], -zf[1], -zf[2], -zf[3]]) / (zf @ zf), g), zf)   # z0^-1 rho^eq z0
            u_near = min(UNITS, key=lambda u: float(np.linalg.norm(to_float(u) - g)))
            cop = [z for z in c[i0:] + c[:i0] if res.coprime(z)]
            x, y, off = plane_coords(res, cop, z0)
            # vertex orbits of the class under right-2T: exactly e_q (so the class is vertex-transitive iff e_q = 1)
            n_vorb = len({min(mul(z, u) for u in UNITS) for z in cop})
            # e_q = 1: the cycle is {z0 h^m}, a regular ord(h)-gon (equal edges, planar, centred at 0)
            reg = None
            if eq == 1 and len(cop) >= 3:
                P = np.array([to_float(z) for z in cop]); ed = np.linalg.norm(np.roll(P, -1, 0) - P, axis=1)
                sv = np.linalg.svd(P, compute_uv=False)
                reg = bool(ed.max() - ed.min() < 1e-9 and sv[2] < 1e-9 and np.allclose(P.sum(0), 0))
            rows.append(dict(e=e, eq=eq, h=unit_name(h), ordh=ORD[h], conj=conj_label(h), e_is_eq_ordh=(e == eq * ORD[h]),
                             extra_div=extra, delta=delta, pred_match=(near_re == to_float(h)[0]), pred_unit_match=(u_near == h),
                             dist_h_g=float(np.linalg.norm(to_float(h) - g)),
                             n_vertex_orbits=n_vorb, regular_polygon=reg,
                             len=L, minN=norm(c[0]), maxN=max(norm(z) for z in c), ncyc_found=len(idxs),
                             basin=float(sum((fate == i).sum() for i in idxs)) / len(Z0),
                             images_all_cycles=images_ok, n_images=n_images, n_images_is_24_over_ordh=(n_images == 24 // ORD[h]),
                             re_h=to_float(h)[0], cos_eq_alpha=pred_re, pred_err=abs(pred_re - to_float(h)[0]),
                             winding=total_turn(x, y), e_theta=e * res.theta, offplane_rms=float(np.sqrt((off ** 2).mean())),
                             offplane_rel=float(np.sqrt((off ** 2).mean()) / np.mean([math.sqrt(norm(z)) for z in cop])),
                             radius_rel_spread=float(np.std(np.hypot(x, y)) / np.mean(np.hypot(x, y))),
                             in_Zi_plane=all(z[2] == 0 and z[3] == 0 for z in c), z0=fmt(z0),
                             cycle=[fmt(z) for z in c] if L <= 24 else None, cop_pts=[list(z) for z in cop] if len(cop) <= 600 else None))
        rows.sort(key=lambda r: -r["basin"])
        n_eq1 = sum(1 for r in rows if r["eq"] == 1)
        # embedded Z[i] check for Gaussian q
        emb = None
        if q[2] == 0 and q[3] == 0:
            c2d, dv2 = gauss_cycles_2d((q[0] // 2, q[1] // 2), R_WINDOW)
            inpl = {frozenset(c) for c in cycles if all(z[2] == 0 and z[3] == 0 for z in c)}
            emb = dict(n2d=len(c2d), n_inplane=len(inpl), subset=set(c2d) <= inpl, equal=set(c2d) == inpl)
        hemb = hex_embedded_check(res, q, cycles) if (q[1] == q[2] == q[3]) else None
        hol_ord = Counter(r["ordh"] for r in rows); hol_conj = Counter(r["conj"] for r in rows)
        rec = dict(p=p, q=fmt(q), q_doubled=list(q), aut_orbit_size=orbsize, gaussian=(q[2] == 0 and q[3] == 0), re_q=q[0] / 2,
                   cos_alpha=res.cos_alpha, alpha_deg=math.degrees(res.alpha), theta=res.theta,
                   right_equiv=[r_ok, tot], left_equiv=[l_ok, tot], centralizer=[unit_name(u) for u in cent],
                   left_equiv_centralizer=[lc_ok, lc_tot], ties=ties, residual_ties=rties, **summ,
                   n_classes=len(rows), n_classes_eq1=n_eq1,
                   all_images_cycles=all(r["images_all_cycles"] for r in rows),
                   all_n_images_24_over_ordh=all(r["n_images_is_24_over_ordh"] for r in rows),
                   all_e_is_eq_ordh=all(r["e_is_eq_ordh"] for r in rows),
                   all_vertex_orbits_eq_eq=all(r["n_vertex_orbits"] == r["eq"] for r in rows),
                   eq1_by_ord=dict(Counter(r["ordh"] for r in rows if r["eq"] == 1)),
                   eq1_regular=[sum(1 for r in rows if r["regular_polygon"]), sum(1 for r in rows if r["regular_polygon"] is not None)],
                   holonomy_orders=dict(hol_ord), holonomy_conj=dict(hol_conj),
                   max_pred_err=max(r["pred_err"] for r in rows) if rows else None,
                   n_classes_extra0=sum(1 for r in rows if r["extra_div"] == 0),
                   pred_unit_guaranteed=[sum(1 for r in rows if r["extra_div"] == 0 and r["delta"] < 0.5 and r["pred_unit_match"]),
                                         sum(1 for r in rows if r["extra_div"] == 0 and r["delta"] < 0.5)],
                   pred_unit_all=[sum(1 for r in rows if r["pred_unit_match"]), len(rows)],
                   pred_re_all=[sum(1 for r in rows if r["pred_match"]), len(rows)],
                   max_dist_h_g_guaranteed=max([r["dist_h_g"] for r in rows if r["extra_div"] == 0 and r["delta"] < 0.5] or [0.0]),
                   dominant_eq=Counter(r["eq"] for r in rows).most_common(1)[0][0],
                   dominant_eq_share=Counter(r["eq"] for r in rows).most_common(1)[0][1] / len(rows),
                   dominant_eq_theta_mod1=(Counter(r["eq"] for r in rows).most_common(1)[0][0] * res.theta) % 1,
                   eq1_pred_ord={1.0: 1, 0.5: 6, 0.0: 4, -0.5: 3, -1.0: 2}[min((1.0, 0.5, 0.0, -0.5, -1.0), key=lambda t: abs(t - res.cos_alpha))],
                   eq_hist=dict(Counter(r["eq"] for r in rows).most_common(15)), embedded_2d=emb, embedded_hex=hemb,
                   checkpoints=sw["checkpoints"], t=dt,
                   classes=[{k: v for k, v in r.items() if k != "cop_pts"} for r in rows[:40]])
        out.append(rec)
        log("p=%2d q=%-14s Re q=%4.1f cos a=%+.3f a=%6.2f deg theta=%.4f | right-equiv %d/%d left-equiv %d/%d (centralizer %d units: %d/%d) | ties %d (residual %d) | "
            "cyc %.4f und %.4f div %.4f in %d steps (%.0fs) | #cycles %d #classes %d (e_q=1: %d) | images-are-cycles %s, "
            "#images = 24/ord(h) %s, e = e_q ord(h) %s | holonomy orders %s | h = unit nearest z0^-1 rho^e_q z0: %d/%d all, %d/%d where "
            "guaranteed (no extra div, delta<1/2); Re h = nearest of cos(e_q a): %d/%d" % (
            p, fmt(q), q[0] / 2, res.cos_alpha, math.degrees(res.alpha), res.theta, r_ok, tot, l_ok, tot, len(cent), lc_ok, lc_tot, ties, rties,
            summ["cyc"], summ["und"], summ["div"], summ["steps"], dt, summ["ncycles"], len(rows), n_eq1,
            rec["all_images_cycles"], rec["all_n_images_24_over_ordh"], rec["all_e_is_eq_ordh"], dict(sorted(hol_ord.items())),
            rec["pred_unit_all"][0], rec["pred_unit_all"][1], rec["pred_unit_guaranteed"][0], rec["pred_unit_guaranteed"][1],
            rec["pred_re_all"][0], rec["pred_re_all"][1]))
        log("      holonomy conjugacy classes %s ; e_q histogram (top) %s" % (dict(hol_conj), rec["eq_hist"]))
        log("      dominant e_q = %d (%.0f%% of classes), e_q*theta mod 1 = %.4f ; e_q = 1 polygon order predicted from cos(alpha) "
            "(nearest of 1, 1/2, 0, -1/2, -1 -> ord 1, 6, 4, 3, 2): %d" % (rec["dominant_eq"], 100 * rec["dominant_eq_share"],
                                                                         rec["dominant_eq_theta_mod1"], rec["eq1_pred_ord"]))
        log("      vertex orbits under right-2T == e_q for every class: %s ; e_q = 1 classes by ord(h): %s ; of those with "
            "ord(h) >= 3, regular planar polygons centred at 0: %d/%d" % (rec["all_vertex_orbits_eq_eq"], rec["eq1_by_ord"],
                                                                          rec["eq1_regular"][0], rec["eq1_regular"][1]))
        if emb: log("      embedded Z[i] check: gauss.py sweep (R=%d) %d cycles; in-plane H cycles %d; 2D subset of in-plane %s, equal %s" % (
            R_WINDOW, emb["n2d"], emb["n_inplane"], emb["subset"], emb["equal"]))
        if hemb: log("      embedded Z[w] check (Eisenstein prime %s): H step == eisenstein_rules step on %d Eisenstein points, "
                     "%d mismatches; in-plane H cycles %d, all among the %d hex cycles of the |a|,|b| <= 12 sweep: %s" % (
            tuple(hemb["eis_prime"]), hemb["points"], hemb["step_mismatches"], hemb["n_inplane_H_cycles"], hemb["n_hex_cycles_R"],
            hemb["inplane_subset_of_hex"]))
        for r in rows[:5]:
            log("      class e=%4d e_q=%4d h=%-12s %-14s len %4d extra %d minN %4d basin %.4f found %2d/%2d wind %+.2f e*theta %.3f "
                "offplane %.3f r-spread %.3f inplane %s" % (
                r["e"], r["eq"], r["h"], r["conj"], r["len"], r["extra_div"], r["minN"], r["basin"], r["ncyc_found"], r["n_images"],
                r["winding"], r["e_theta"], r["offplane_rms"], r["radius_rel_spread"], r["in_Zi_plane"]))
        eq1 = [r for r in rows if r["eq"] == 1 and r["ordh"] >= 3 and r["cop_pts"]]
        if eq1 and (figs["eq1"] is None or eq1[0]["ordh"] > figs["eq1"][1]["ordh"]): figs["eq1"] = (res, eq1[0])
        if not rec["gaussian"] and not (q[1] == q[2] == q[3]):
            # q outside the commutative sub-rings Z[i], Z[w_H] (whose planes carry exactly planar 2D cycles): the most
            # nearly planar long cycle over all such primes (smallest rms off-plane distance / radius) -- a genuinely 4D cycle
            big = min((r for r in rows if r["cop_pts"] and r["e"] >= 30 and r["eq"] > 1 and r["offplane_rel"] > 1e-6), key=lambda r: r["offplane_rel"], default=None)
            if big is not None and (figs["big"] is None or big["offplane_rel"] < figs["big"][1]["offplane_rel"]): figs["big"] = (res, big)
        escape[rec["q"]] = sw["checkpoints"]
    # literal contraction map, for the record
    res = Resonance((4, 2, 0, 0)); sw = brent_sweep(res.vT0, res.T0, Z0, 200); summ = fate_summary(sw, len(Z0))
    lit = dict(q="2+i", map="round(qbar z / p)", **summ, cycles=[[fmt(z) for z in c] for c in sw["cycles"]][:10], steps_to_decide=sw["steps"])
    log("literal map round(qbar z/p), q = 2+i: contraction by sqrt(5): cyc %.4f und %.4f, %d cycles %s, all decided by step %d" % (
        summ["cyc"], summ["und"], summ["ncycles"], lit["cycles"], sw["steps"]))
    return out, figs, escape, lit

# =====================================================================================================================
# 7. Figures
# =====================================================================================================================
def fixed_projection(P4):
    """4D -> 3D (orthonormal complement of n = (2,3,5,7)/|n|) -> 2D (azimuth 35 deg, elevation 25 deg)."""
    n = np.array([2.0, 3, 5, 7]); n /= np.linalg.norm(n)
    basis = []
    for e in np.eye(4):
        v = e - (e @ n) * n
        for b in basis: v = v - (v @ b) * b
        if np.linalg.norm(v) > 1e-9: basis.append(v / np.linalg.norm(v))
        if len(basis) == 3: break
    B = np.array(basis); X3 = P4 @ B.T
    az, el = math.radians(35), math.radians(25)
    Rz = np.array([[math.cos(az), -math.sin(az), 0], [math.sin(az), math.cos(az), 0], [0, 0, 1]])
    Rx = np.array([[1, 0, 0], [0, math.cos(el), -math.sin(el)], [0, math.sin(el), math.cos(el)]])
    X = X3 @ Rz.T @ Rx.T
    return X[:, 0], X[:, 2], X[:, 1]  # screen x, screen y, depth

SURF, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e6e5e1"
SER = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]

def _style(ax):
    ax.set_facecolor(SURF); ax.grid(True, color=GRID, lw=0.6); ax.tick_params(colors=MUTED, labelsize=8)
    for sp in ax.spines.values(): sp.set_color(GRID)

def _edges_24cell(P):
    """index pairs at the 24-cell edge length (= |P_i| for a scaled copy)."""
    r = np.linalg.norm(P[0]); out = []
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            if abs(np.linalg.norm(P[i] - P[j]) - r) < 1e-6 * max(1, r): out.append((i, j))
    return out

def make_figures(figs, B, C):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 3, figsize=(17, 10.5)); fig.patch.set_facecolor(SURF)
    for ax in axes.flat: _style(ax)
    # (1) the 24 units = 24-cell
    ax = axes[0, 0]; U = np.array([to_float(u) for u in UNITS]); x, y, d = fixed_projection(U)
    for i, j in _edges_24cell(U): ax.plot([x[i], x[j]], [y[i], y[j]], color=MUTED, lw=0.6, alpha=0.6)
    lip = np.array([u[0] % 2 == 0 for u in UNITS])
    ax.scatter(x[lip], y[lip], s=36, color=SER[0], zorder=3, label="8 Lipschitz units (16-cell)")
    ax.scatter(x[~lip], y[~lip], s=36, color=SER[1], marker="D", zorder=3, label="16 half-units (tesseract)")
    ax.set_title("the 24 units of H = 2T = vertices of the 24-cell (96 edges)\nfixed projection 4D -> 3D -> 2D", color=INK, fontsize=10)
    ax.set_aspect("equal"); ax.legend(fontsize=8, frameon=False, loc="lower left")
    # (2) an e_q = 1 class: 24 / ord(h) regular polygons whose union is z0 * 2T (a 24-cell)
    ax = axes[0, 1]
    if figs.get("eq1"):
        res, row = figs["eq1"]; cop = [tuple(z) for z in row["cop_pts"]]; z0 = cop[0]
        Z24 = [mul(z0, u) for u in UNITS]; P = np.array([to_float(z) for z in Z24]); x, y, d = fixed_projection(P)
        for i, j in _edges_24cell(P): ax.plot([x[i], x[j]], [y[i], y[j]], color=GRID, lw=0.8, zorder=1)
        idx = {z: i for i, z in enumerate(Z24)}; done = set(); k = 0
        mk = ["o", "s", "^", "D", "v", "P", "X", "*"]
        for u in UNITS:
            poly = [mul(z, u) for z in cop]
            if frozenset(poly) in done: continue
            done.add(frozenset(poly)); ii = [idx[z] for z in poly] + [idx[poly[0]]]
            ax.plot(x[ii], y[ii], color=SER[k % 8], lw=2, zorder=2, marker=mk[k % 8], ms=7, mec=SURF, mew=1,
                    label="cycle C u%s" % ("" if k else " (C = %s ...)" % fmt(z0)))
            k += 1
        ax.set_title("q = %s (p = %d), an e_q = 1 class: h = %s (order %d)\n%d cycles = right cosets z0<h>u, union z0*2T = a 24-cell" % (
            res.label, res.p, row["h"], row["ordh"], k, ), color=INK, fontsize=10)
        ax.legend(fontsize=7, frameon=False, loc="lower left", ncol=2); ax.set_aspect("equal")
    # (3) a large cycle polygon (e_q > 1) in the fixed projection
    if figs.get("big"):
        res, row = figs["big"]; cop = [tuple(z) for z in row["cop_pts"]]
        P4 = np.array([to_float(z) for z in cop]); x, y, d = fixed_projection(P4)
        ax = axes[0, 2]; xc, yc = np.append(x, x[0]), np.append(y, y[0])
        ax.plot(xc, yc, color=SER[1], lw=1.0, alpha=0.8, zorder=2)
        ax.scatter(x, y, c=np.arange(len(x)), cmap="Blues", s=22, zorder=3, edgecolor=INK, lw=0.3)
        ax.set_title("cycle polygon, q = %s (p = %d): e = %d, e_q = %d, h = %s\nfixed projection; colour = step (light -> dark)" % (
            res.label, res.p, row["e"], row["eq"], row["h"]), color=INK, fontsize=10); ax.set_aspect("equal")
        # (4) same cycle in its intrinsic plane
        ax = axes[1, 0]; z0 = cop[0]; xx, yy, off = plane_coords(res, cop, z0)
        r0 = np.linalg.norm(to_float(z0)); t = np.linspace(0, 2 * math.pi, 400)
        ax.plot(r0 * np.cos(t), r0 * np.sin(t), color=MUTED, lw=0.8, ls="--", label="exact rotation orbit of z0")
        ax.plot(np.append(xx, xx[0]), np.append(yy, yy[0]), color=SER[1], lw=1.0, alpha=0.8, label="digitised cycle")
        ax.scatter(xx, yy, s=14 + 50 * off, color=SER[0], zorder=3, label="points (size = distance from the plane)")
        ax.set_title("same cycle in the plane span{z0, v z0} (v = axis of rho)\nturn %.2f, e*theta = %.3f, rms off-plane %.2f" % (
            row["winding"], row["e_theta"], row["offplane_rms"]), color=INK, fontsize=10)
        ax.set_aspect("equal"); ax.legend(fontsize=8, frameon=False, loc="lower left")
    # (5) section (b): fraction of window orbits that reach a cycle vs N(mu)/crit
    ax = axes[1, 1]; fam = {"dir": ("direction rule (tier 2)", SER[0], "o"), "vor": ("Voronoi mod P^k, residue tie-break", SER[1], "s"),
                            "vorG": ("Voronoi mod P^k, equivariant tie-break", SER[2], "^")}
    for key, (lab, col, m) in fam.items():
        rr = [r for r in B["fates"] if (r["rule"].startswith("dir") if key == "dir" else
                                        (r["rule"].startswith("vorG") if key == "vorG" else (r["rule"].startswith("vor") and not r["rule"].startswith("vorG"))))]
        ax.scatter([r["ratio"] for r in rr], [r["cyc"] for r in rr], s=40, color=col, marker=m, label=lab, edgecolor=SURF, lw=0.8, zorder=3)
    ax.axvline(1.0, color=INK2, lw=1, ls="--"); ax.text(1.02, 0.5, "first-moment\nthreshold", color=INK2, fontsize=8)
    ax.set_xlabel("N(mu) / N_crit,   N_crit = 2^(k + 1/3)", color=INK, fontsize=9); ax.set_ylabel("fraction of window orbits reaching a cycle", color=INK, fontsize=9)
    ax.set_title("(b) fates on the window |coords| <= %d (%d points), %d steps" % (R_WINDOW, B["fates"][0]["n"], S_MAX_B), color=INK, fontsize=10)
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    # (6) tails
    ax = axes[1, 2]; js = np.arange(1, 5)
    ax.plot(js, 4.0 ** -js, color=INK, lw=1.5, ls="--", label="4^-j (= exact, Voronoi rules, all residues)", zorder=2)
    ax.plot(js, 2.0 ** -js, color=MUTED, lw=1, ls=":", label="2^-j (the Z[i] tail)", zorder=2)
    tl = B["tails"]; pick = [("direction_(2,1,0,0)_rho+1", "direction rule, mu = 2+i, rho = +dir(mu)", SER[0], "o"),
                             ("direction_(2,1,0,0)_rho-1", "direction rule, mu = 2+i, rho = -dir(mu)", SER[0], "s"),
                             ("voronoi_greedy_k2_(2,1,0,0)", "equivariant Voronoi k = 2, mu = 2+i", SER[2], "^")]
    for key, lab, col, m in pick:
        if key in tl:
            v = np.array(tl[key], dtype=float); ok = v > 0
            ax.plot(js[ok], v[ok], color=col, lw=2, marker=m, ms=8, mec=SURF, label=lab + " (window)", zorder=3)
    ax.set_yscale("log"); ax.set_xlabel("j (extra pi-divisions)", color=INK, fontsize=9); ax.set_ylabel("P(extra >= j)", color=INK, fontsize=9)
    ax.set_title("tail of the extra divisions after an expansion", color=INK, fontsize=10); ax.legend(fontsize=7.5, frameon=False, loc="lower left")
    fig.tight_layout(); fig.savefig(PNG, dpi=130, facecolor=SURF); plt.close(fig)
    # second figure: per-prime class structure
    rc = [r for r in C if not r.get("trivial")]
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.2)); fig.patch.set_facecolor(SURF)
    for ax in axes: _style(ax)
    ax = axes[0]; labs = ["%s\np=%d" % (r["q"], r["p"]) for r in rc]; xs = np.arange(len(rc)); bottom = np.zeros(len(rc))
    for k, (o, lab) in enumerate(((1, "h = 1 (no twist)"), (2, "h = -1"), (3, "ord(h) = 3"), (4, "ord(h) = 4"), (6, "ord(h) = 6"))):
        v = np.array([r["holonomy_orders"].get(o, r["holonomy_orders"].get(str(o), 0)) / r["n_classes"] for r in rc])
        ax.bar(xs, v, bottom=bottom, color=SER[k], width=0.8, label=lab, edgecolor=SURF, lw=1); bottom += v
    ax.set_xticks(xs); ax.set_xticklabels(labs, fontsize=6.5, rotation=90, color=INK2)
    ax.set_ylabel("share of right-unit classes", color=INK, fontsize=9)
    ax.set_title("holonomy h of the resonance cycles, by order (every prime class of norm 5, 13, 17)", color=INK, fontsize=10)
    ax.legend(fontsize=8, frameon=False, ncol=5, loc="upper center", bbox_to_anchor=(0.5, -0.32))
    ax = axes[1]; rng = np.random.default_rng(1)
    rows = [cl for r in rc for cl in r["classes"]]
    for flag, col, m, lab in ((False, SER[1], "s", "other classes"),
                              (True, SER[0], "o", "no extra division, delta < 1/2 (h = nearest unit guaranteed)")):
        rr = [cl for cl in rows if (cl["extra_div"] == 0 and cl["delta"] < 0.5) == flag]
        ax.scatter([cl["cos_eq_alpha"] for cl in rr], [cl["re_h"] + rng.uniform(-0.06, 0.06) for cl in rr], s=14, color=col, marker=m,
                   alpha=0.7 if not flag else 0.9, edgecolor="none", label=lab + " (%d)" % len(rr), zorder=3 if not flag else 4)
    for t in (1.0, 0.5, 0.0, -0.5, -1.0):
        ax.axhline(t, color=GRID, lw=0.8, zorder=1)
    for b in (0.75, 0.25, -0.25, -0.75): ax.axvline(b, color=MUTED, lw=0.8, ls=":", zorder=1)
    ax.set_xlabel("cos(e_q alpha)  =  Re(z0^-1 rho^e_q z0)   (exact rotation after e_q expansions)", color=INK, fontsize=9)
    ax.set_ylabel("Re(h) of the observed holonomy (jittered)", color=INK, fontsize=9)
    ax.set_yticks([1, 0.5, 0, -0.5, -1]); ax.set_yticklabels(["1  (h = 1)", "1/2  (ord 6)", "0  (ord 4)", "-1/2  (ord 3)", "-1  (h = -1)"])
    ax.set_title("holonomy = the 2T element nearest the exact rotation (top 40 classes per prime)", color=INK, fontsize=10)
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    fig.tight_layout(); fig.savefig(PNG2, dpi=130, facecolor=SURF); plt.close(fig)

def big_window_probe():
    """Robustness of section (c): window |coords| <= 9 (19^4 - 1 + 18^4 = 235,296 points), 20,000 steps, three primes."""
    log(""); log("big-window probe (c): |coords| <= 9")
    Zs = window_points(9); out = []
    for q in ((4, 2, 0, 0), (3, 3, 1, 1), (6, 4, 0, 0)):
        res = Resonance(q)
        t0 = time.time(); sw = brent_sweep(res.vstep, res.step, Zs, 20000, checkpoints=(1000, 4000, 10000, 20000)); dt = time.time() - t0
        summ = fate_summary(sw, len(Zs)); groups = defaultdict(list)
        for i, c in enumerate(sw["cycles"]): groups[class_key(c)].append(i)
        eqs = []; ords = Counter()
        for key, idxs in groups.items():
            eq, h, z0, i0 = quotient_data_fast(sw["cycles"][idxs[0]], res.coprime); eqs.append(eq); ords[ORD[h]] += 1
        rec = dict(q=fmt(q), p=norm(q), **summ, n_classes=len(groups), n_classes_eq1=sum(1 for e in eqs if e == 1),
                   holonomy_orders=dict(ords), max_len=max(len(c) for c in sw["cycles"]), ties=res.ties, residual_ties=res.rties,
                   checkpoints=sw["checkpoints"], t=dt)
        out.append(rec)
        log("  q=%-14s p=%2d  %d points: cyc %.4f und %.4f div %.4f in %d steps | #cycles %d, #classes %d (e_q=1: %d), holonomy orders %s, "
            "longest cycle %d | %.0fs" % (fmt(q), norm(q), len(Zs), summ["cyc"], summ["und"], summ["div"], summ["steps"], summ["ncycles"],
                                          len(groups), rec["n_classes_eq1"], dict(sorted(ords.items())), rec["max_len"], dt))
    return out

# =====================================================================================================================
def main():
    t_all = time.time()
    log("hurwitz_rule.py  --  Collatz-type rules on the Hurwitz quaternions; window |coords| <= %d" % R_WINDOW)
    # smoke tests
    assert mul(I_, J_) == K_ and mul(J_, I_) == neg(K_) and mul(W_, W_) == W2_ and mul(W2_, W_) == neg(ONE)
    assert left_div(PI, (4, 0, 0, 0)) == (2, -2, 0, 0) and left_div(PI, ONE) is None and v_P((4, 0, 0, 0)) == 2
    assert norm(PI) == 2 and v_P(PI) == 1 and v_P((8, 0, 0, 0)) == 4
    Z0 = window_points(R_WINDOW); log("window points: %d (integer %d + half-integer %d)" % (len(Z0), 13 ** 4 - 1, 12 ** 4))
    A = section_a()
    B = section_b(Z0)
    C, figs, escape, lit = section_c(Z0)
    probe = big_window_probe()
    make_figures(figs, B, C)
    lit_refs = [
        "Pluta, Romon, Kenmochi, Passat 2016 (CTIC, LNCS 9667): bijectivity certification of 3D digitized rotations via Lipschitz quaternions",
        "Pluta, Roussillon, Coeurjolly, Romon, Kenmochi, Ostromoukhov 2018 (JMIV): bijective digitized rotations on the hexagonal grid",
        "Roussillon, Coeurjolly 2016: characterisation of bijective discretized rotations by Gaussian integers",
        "Nouvel, Remila 2005: configurations induced by discrete rotations, periodicity",
        "Conway, Smith 2003 'On quaternions and octonions' (Hurwitz order, 24 units = 24-cell = 2T, factorisation up to unit migration)",
        "Moller 1978 / Matthews-Watts 1984: first-moment critical multiplier for generalised Collatz maps",
    ]
    out = dict(script="scripts/noble/hurwitz_rule.py", date="2026-10-03", window=R_WINDOW, n_points=int(len(Z0)), a=A, b=B, c=C,
               literal_contraction=lit, big_window_probe=probe, literature=lit_refs, runtime_s=time.time() - t_all)
    def conv(o):
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, dict): return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)): return [conv(v) for v in o]
        return o
    json.dump(conv(out), open(JSN, "w"), indent=1)
    log(""); log("wrote %s, %s, %s, %s  (%.0f s)" % (JSN, PNG, PNG2, LOG, time.time() - t_all))

if __name__ == "__main__":
    main()
