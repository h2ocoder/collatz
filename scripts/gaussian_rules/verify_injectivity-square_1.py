"""verify_injectivity-square_1.py -- skeptical re-check of the 'twin Pythagorean triple = F1, not F2' claim
(build agent 'injectivity-square').

Independent of injectivity_square.py (no code shared except gauss.py primitives):
  [A] recompute the resonance-map collision count K for every split prime q <= QA by a brute-force kick table
      built from gauss.small_rep (the actual rule), and ALSO by complex-rounding round(rho z) on a window;
      compare with injectivity_square.json K_all.
  [B] F1 = (k+1)+ki: triple (Re p^2, Im p^2, N p) = (2k+1, 2k(k+1), 2k^2+2k+1), hypotenuse - long leg = 1
      (k = 3 gives (7, 24, 25); note q = 25 is NOT prime).  K = 0 on F1 (all primes in JSON) and
      K = 0 for the composite members too (geometric count: no primality needed).
  [C] F2 = Pell (A-B)^2 - 2B^2 = +-1 (legs of the triple differ by 1: |A^2 - B^2 - 2AB| = 1).  Extend beyond
      the 4 prime members to the composite members with the geometric count (valid for primitive p) and
      check K/q -> 3/2 - sqrt2.  E/q = 2 sin^2 phi (cos phi - sin phi)^2 identity and its maximiser (sympy).
  [D] Is F2 'maximally non-injective'?  sup K/q over all primes <= 2e5 vs 3/2 - sqrt2; list the primes that
      exceed it.
  [E] Hex comparison: overlap area of the Voronoi cell with its unit translate, square vs hexagon, as a
      function of the rotation angle; and the hex collision count K_hex(q)/q vs theta6 on split primes of
      Z[w] up to QH by the same geometric count (K_hex = #(Z[w] cap pH cap (pH + pbar))), to test
      'the rotation nearest the half-symmetry angle is the worst case' on BOTH lattices.
Writes verify_injectivity-square_1.{log,json}.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/verify_injectivity-square_1.py
"""
import sys, os, math, json, time
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss import mul, add, sub, neg, conj, norm, UNITS, small_rep, gauss_rep, is_prime, Prime, Modulus, make_rule, exact_div  # noqa: E402

QA = int(sys.argv[1]) if len(sys.argv) > 1 else 3000       # brute-force kick-table range
QH = int(sys.argv[2]) if len(sys.argv) > 2 else 20000      # hex geometric-count range
LOG = open(os.path.join(HERE, "verify_injectivity-square_1.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()
out = {}
t0 = time.time()
LIM = 1.5 - math.sqrt(2)

J = json.load(open(os.path.join(HERE, "injectivity_square.json")))
K_json = dict(zip(J["q_all"], J["K_all"]))
log(f"# verify_injectivity-square_1.py  QA = {QA}  QH = {QH}  ({time.strftime('%Y-%m-%d %H:%M')})")
log(f"loaded injectivity_square.json: {len(K_json)} primes, QMAX {J['QMAX']}")

# ---------------- [A] independent K ----------------
def K_kick_table(p):
    """4K = #{(z mod p, u) : z, z+u coprime to p, (pbar z + c(z))/p == (pbar (z+u) + c(z+u))/p}, c = small_rep(-pbar z)."""
    q = norm(p); pb = conj(p); negpb = neg(pb)
    P = Prime("p", p); M = Modulus("p", [P]); step = make_rule(M, pb)
    # residue representatives: a + b i with 0 <= a < q, b = 0 does NOT cover all classes in general; use (a, b) for
    # 0 <= a, b < q then dedupe by Voronoi rep -- too slow for big q; instead use the isomorphism Z[i]/(p) ~ Z/q:
    # every class contains a rational integer x in [0, q) because gcd(A, B) = 1 (B invertible mod q => i ~ r).
    coll = {u: 0 for u in UNITS}
    for x in range(1, q):                       # x = 0 is the class of p (not coprime)
        z = (x, 0)
        w = step(z); assert P.divides(w) or True  # step returns pbar z + c(z) (not yet divided) -- divide:
        w = exact_div(p, w)
        for u in UNITS:
            z2 = add(z, u)
            if P.divides(z2): continue
            w2 = exact_div(p, step(z2))
            if w == w2: coll[u] += 1
    vals = list(coll.values())
    return sum(vals), vals

def K_rounding_window(p, R):
    """collisions of z -> round(rho z) over the window |a|,|b| <= R (ordered pairs (z, u) with z, z+u coprime to p)."""
    q = norm(p); rho = complex(*conj(p)) / complex(*p); P = Prime("p", p)
    def rnd(z):
        w = rho * complex(*z); return (round(w.real), round(w.imag))
    seen_classes = set(); coll = 0; ties = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if P.divides(z): continue
            w = rho * complex(*z)
            if abs(w.real - round(w.real)) > 0.4999 or abs(w.imag - round(w.imag)) > 0.4999: ties += 1
            for u in UNITS:
                z2 = add(z, u)
                if P.divides(z2): continue
                if rnd(z) == rnd(z2): coll += 1
    return coll, ties

def K_geometric_square(A, B):
    """#(Z[i] cap pH cap (pH + pbar)), H = open unit square Voronoi cell; valid for any primitive p = A + Bi with q odd."""
    q = A * A + B * B; R = int(math.sqrt(q)) + 3
    a = np.arange(-R, R + 1); aa, bb = np.meshgrid(a, a, indexing="ij")
    X = aa * A + bb * B; Y = bb * A - aa * B
    X2 = X + (A * A - B * B); Y2 = Y - 2 * A * B
    inside = (2 * np.abs(X) < q) & (2 * np.abs(Y) < q) & (2 * np.abs(X2) < q) & (2 * np.abs(Y2) < q)
    return int(inside.sum())

split = [(q, gauss_rep(q)) for q in range(5, QA + 1, 4) if is_prime(q)]
mism = []; mism_geo = []; nonuniform = []
for q, (A, B) in split:
    coll, per_unit = K_kick_table((A, B))
    if len(set(per_unit)) != 1: nonuniform.append((q, per_unit))
    K = coll // 4
    if K != K_json.get(q): mism.append((q, K, K_json.get(q)))
    Kg = K_geometric_square(A, B)
    if Kg != K: mism_geo.append((q, K, Kg))
log(f"[A] brute-force kick-table K (gauss.make_rule / small_rep) for {len(split)} split primes <= {QA}: "
    f"mismatches vs injectivity_square.json: {len(mism)} {mism[:5]}; vs geometric count: {len(mism_geo)} {mism_geo[:5]}; "
    f"per-unit counts unequal: {len(nonuniform)} {nonuniform[:3]}")
# rounding-window check for a few primes (window collisions = 4K * (#classes represented) -- compare per-class via residue dedupe is messy;
# instead check that window collision count / (window size / q) ~ 4K and that there are no ties)
win = []
for q, (A, B) in [(5, (2, 1)), (13, (3, 2)), (17, (4, 1)), (29, (5, 2)), (41, (5, 4)), (53, (7, 2)), (97, (9, 4))]:
    R = 60; coll, ties = K_rounding_window((A, B), R)
    n_pts = (2 * R + 1) ** 2 * (q - 1) / q
    win.append((q, coll, ties, round(coll / n_pts * q, 2), 4 * K_json[q]))
log(f"[A2] complex-rounding round(rho z) on |a|,|b| <= 60: (q, #collisions, #ties, collisions scaled to one period ~ 4K, 4K_json): {win}")
out["A"] = dict(n=len(split), mismatches=mism, geo_mismatches=mism_geo, window=win)

# ---------------- [B] F1 ----------------
log("\n[B] F1 = (k+1) + ki: p^2 = (2k+1) + 2k(k+1) i, N(p) = 2k^2+2k+1 (Euclid (m,n) = (k+1,k))")
rowsB = []
for k in range(1, 13):
    p = (k + 1, k); p2 = mul(p, p); q = norm(p)
    assert p2 == (2 * k + 1, 2 * k * (k + 1)) and q == 2 * k * k + 2 * k + 1
    hyp_minus_leg = q - max(p2); legs_diff = abs(p2[0] - p2[1])
    Kg = K_geometric_square(k + 1, k)
    rowsB.append((k, (p2[0], p2[1], q), is_prime(q), hyp_minus_leg, legs_diff, Kg))
log("    k, triple (a, b, c), c prime?, c - max(a,b), |a - b|, K_geometric:")
for r in rowsB: log("    ", r)
assert all(r[3] == 1 for r in rowsB) and all(r[5] == 0 for r in rowsB)
log("    => hypotenuse - longer leg = 1 for every k (k = 3: (7,24,25), 25 composite); K = 0 for every k incl. composite q (geometric count): "
    f"{all(r[5] == 0 for r in rowsB)}")
F1_json = [q for q in J["q_all"] if gauss_rep(q)[0] - gauss_rep(q)[1] == 1]
log(f"    JSON: F1 primes <= 2e5: {len(F1_json)}, all K = 0: {all(K_json[q] == 0 for q in F1_json)}; injective primes = F1: {sorted(J['injective_primes']) == sorted(F1_json)}")
out["B"] = dict(rows=rowsB, F1_count=len(F1_json))

# ---------------- [C] F2 ----------------
log("\n[C] F2 = Pell (A-B)^2 - 2B^2 = +-1  <=>  legs |A^2-B^2| and 2AB differ by 1")
rowsC = []; x, y = 1, 1
while True:
    A, B = x + y, y; q = A * A + B * B
    if q > 3 * 10 ** 7: break
    p2 = (A * A - B * B, 2 * A * B)
    assert abs((A - B) ** 2 - 2 * B * B) == 1 and abs(p2[0] - p2[1]) == 1 and math.gcd(A, B) == 1 and (A + B) % 2 == 1
    E = 2 * B * B * (A - B) ** 2 / q
    Kg = K_geometric_square(A, B) if q <= 3 * 10 ** 6 else None
    phi = math.atan2(B, A); rot = math.degrees(2 * phi) % 90
    rowsC.append(dict(q=q, A=A, B=B, prime=is_prime(q), K=Kg, K_over_q=(Kg / q if Kg is not None else None), E_over_q=E / q,
                      K_json=K_json.get(q), rotation_deg_mod90=rot))
    x, y = x + 2 * y, x + y                      # alternates the sign of x^2 - 2y^2: both Pell branches
log("    q, (A,B), prime?, K (geometric), K/q, E/q, K_json, rotation angle 2 arg p mod 90:")
for r in rowsC:
    log(f"    {r['q']:>9} {str((r['A'], r['B'])):>14} {str(r['prime']):>5} {str(r['K']):>7} {('%.6f' % r['K_over_q']) if r['K_over_q'] is not None else '   -':>9} {r['E_over_q']:.6f} {str(r['K_json']):>6} {r['rotation_deg_mod90']:8.4f}")
log(f"    limit 3/2 - sqrt2 = {LIM:.6f}; prime members: {[r['q'] for r in rowsC if r['prime']]}; K_json agrees on prime members <= 2e5: "
    f"{all(r['K_json'] == r['K'] for r in rowsC if r['prime'] and r['q'] <= 200000)}")
# E/q identity and maximiser
ph = sp.symbols('phi', real=True)
f = 2 * sp.sin(ph) ** 2 * (sp.cos(ph) - sp.sin(ph)) ** 2
g = sp.simplify(f - (1 - sp.cos(2 * ph)) * (1 - sp.sin(2 * ph)))
crit = sp.solve(sp.diff(f, ph), ph)
fmax = sp.nsimplify(sp.simplify(f.subs(ph, sp.pi / 8)))
log(f"    E/q = 2 sin^2 phi (cos phi - sin phi)^2 == (1 - cos 2phi)(1 - sin 2phi): {g == 0}; critical points of f on R: {crit};"
    f" f(pi/8) = {fmax} = {float(fmax):.6f}; f(0) = {f.subs(ph, 0)}, f(pi/4) = {sp.simplify(f.subs(ph, sp.pi/4))}")
phis = np.linspace(0, math.pi / 4, 100001); fv = 2 * np.sin(phis) ** 2 * (np.cos(phis) - np.sin(phis)) ** 2
log(f"    numeric max of E/q over phi in [0, pi/4]: {fv.max():.6f} at phi = {math.degrees(phis[fv.argmax()]):.3f} deg (rotation 2 phi = {2 * math.degrees(phis[fv.argmax()]):.3f} deg)")
# identity check against JSON rows (E from A,B)
chk = []
for q in J["q_all"][:2000]:
    A, B = gauss_rep(q); phi = math.atan2(B, A)
    chk.append(abs(2 * B * B * (A - B) ** 2 / q / q - 2 * math.sin(phi) ** 2 * (math.cos(phi) - math.sin(phi)) ** 2))
log(f"    identity E/q = 2 sin^2 phi (cos phi - sin phi)^2 on 2000 primes: max abs error {max(chk):.2e}")
out["C"] = dict(rows=rowsC, limit=LIM, fmax=str(fmax))

# ---------------- [D] is F2 the maximum? ----------------
qs = np.array(J["q_all"], float); Ks = np.array(J["K_all"], float); r = Ks / qs
above = [(int(q), int(K), round(K / q, 4)) for q, K in zip(qs, Ks) if K / q > LIM]
log(f"\n[D] primes <= 2e5 with K/q > 3/2 - sqrt2 = {LIM:.5f}: {len(above)} of {len(qs)}; largest such q = {max(a[0] for a in above) if above else None}")
log(f"    list (q, K, K/q): {above[:40]}")
for lo in (0, 100, 1000, 10000, 50000):
    m = qs > lo; i = np.argmax(r[m])
    log(f"    sup K/q over q > {lo:>6}: {r[m][i]:.5f} at q = {int(qs[m][i])}  (A,B) = {gauss_rep(int(qs[m][i]))}")
# K - E bounded?
Es = np.array([2 * gauss_rep(int(q))[1] ** 2 * (gauss_rep(int(q))[0] - gauss_rep(int(q))[1]) ** 2 / q for q in qs])
log(f"    K - E over all primes: min {np.min(Ks - Es):.2f}, max {np.max(Ks - Es):.2f}; |K - E| / sqrt(q) max {np.max(np.abs(Ks - Es) / np.sqrt(qs)):.3f}")
out["D"] = dict(n_above=len(above), above=above, sup_by_range={})

# ---------------- [E] hex comparison ----------------
log("\n[E] overlap of the Voronoi cell H with its translate by the unit vector e^{i alpha} (alpha = rotation angle):")
def overlap_area(poly_half_widths_normals, alpha, n=400):
    """Monte-Carlo-free: exact via polygon clipping is overkill; use a fine grid on H."""
    pass
# exact formulas: square: (1 - |cos a|)(1 - |sin a|). hexagon (inradius 1/2, edge normals at 0,60,120 deg): compute by grid.
def hex_inside(x, y):
    ok = np.ones_like(x, dtype=bool)
    for k in range(3):
        c, s = math.cos(k * math.pi / 3), math.sin(k * math.pi / 3)
        ok &= np.abs(x * c + y * s) < 0.5
    return ok
g = np.linspace(-0.6, 0.6, 1201); gx, gy = np.meshgrid(g, g, indexing="ij"); cell = (g[1] - g[0]) ** 2
hex_area = hex_inside(gx, gy).sum() * cell
rows_ov = []
for deg in range(0, 91, 5):
    a = math.radians(deg); ex, ey = math.cos(a), math.sin(a)
    sq = (1 - abs(math.cos(a))) * (1 - abs(math.sin(a)))
    hx = (hex_inside(gx, gy) & hex_inside(gx + ex, gy + ey)).sum() * cell / hex_area
    rows_ov.append((deg, round(sq, 5), round(hx, 5)))
log("    alpha(deg), square overlap/area, hex overlap/area (hex normalised by cell area sqrt3/2 = %.4f):" % hex_area)
log("    " + str(rows_ov))
sq_max = max(rows_ov, key=lambda t: t[1]); hx_max = max(rows_ov, key=lambda t: t[2])
log(f"    square max at alpha = {sq_max[0]} deg ({sq_max[1]}), hex max at alpha = {hx_max[0]} deg ({hx_max[2]}); zeros: square at 0/90, hex at 0/60 (edge-normal directions)")
out["E_overlap"] = rows_ov

# [E2] exact overlap constants by half-plane clipping (sympy): area(H cap (H - e)) / area(H), e a unit vector
def clip(poly, n, c):
    """keep the part of convex polygon poly (list of sympy points) with <x, n> <= c (Sutherland-Hodgman)."""
    res = []
    for i in range(len(poly)):
        P, Q = poly[i], poly[(i + 1) % len(poly)]
        fP, fQ = n[0] * P[0] + n[1] * P[1] - c, n[0] * Q[0] + n[1] * Q[1] - c
        if fP <= 0: res.append(P)
        if (fP < 0 < fQ) or (fQ < 0 < fP):
            t = fP / (fP - fQ); res.append((sp.simplify(P[0] + t * (Q[0] - P[0])), sp.simplify(P[1] + t * (Q[1] - P[1]))))
    return res
def shoelace(poly):
    return sp.simplify(sp.Rational(1, 2) * abs(sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))))
def overlap_exact(normals, half, e):
    """H = {x : |<x, n_k>| < half for all k}; returns area(H cap (H - e)) / area(H) exactly."""
    big = [(sp.Integer(-5), sp.Integer(-5)), (sp.Integer(5), sp.Integer(-5)), (sp.Integer(5), sp.Integer(5)), (sp.Integer(-5), sp.Integer(5))]
    H = big
    for n in normals:
        H = clip(H, n, half); H = clip(H, (-n[0], -n[1]), half)
    areaH = shoelace(H); O = H
    for n in normals:   # <x + e, n> <= half  <=>  <x, n> <= half - <e, n>
        O = clip(O, n, half - (n[0] * e[0] + n[1] * e[1])); O = clip(O, (-n[0], -n[1]), half + (n[0] * e[0] + n[1] * e[1]))
    return sp.simplify(shoelace(O) / areaH) if len(O) >= 3 else sp.Integer(0)
r2, r3 = sp.sqrt(2), sp.sqrt(3)
sq_normals = [(sp.Integer(1), sp.Integer(0)), (sp.Integer(0), sp.Integer(1))]
hx_normals = [(sp.Integer(1), sp.Integer(0)), (sp.Rational(1, 2), r3 / 2), (-sp.Rational(1, 2), r3 / 2)]
sq45 = overlap_exact(sq_normals, sp.Rational(1, 2), (r2 / 2, r2 / 2))
hx30 = overlap_exact(hx_normals, sp.Rational(1, 2), (r3 / 2, sp.Rational(1, 2)))
hx90 = overlap_exact(hx_normals, sp.Rational(1, 2), (sp.Integer(0), sp.Integer(1)))
hx0 = overlap_exact(hx_normals, sp.Rational(1, 2), (sp.Integer(1), sp.Integer(0)))
log(f"    [E2] exact overlap/area: square, e at 45 deg: {sq45} = {float(sq45):.6f} (3/2 - sqrt2 = {LIM:.6f}); "
    f"hexagon, e at 30 deg: {hx30} = {float(hx30):.6f}, e at 90 deg: {hx90} = {float(hx90):.6f}, e at 0 deg: {hx0}; "
    f"(2/sqrt3 - 1)^2 = {float((2 / r3 - 1) ** 2):.6f}; equal: {sp.simplify(hx30 - (2 / r3 - 1) ** 2) == 0 and sp.simplify(hx90 - hx30) == 0}")
out["E2_exact"] = dict(square45=str(sq45), hex30=str(hx30), hex90=str(hx90), hex0=str(hx0))

# hex K on split primes of Z[w]: w = e^{2 pi i/3}; z = a + b w -> complex a + b w. Voronoi cell of Z[w] = hexagon inradius 1/2.
def eis_rep(q):
    """a + b w with norm a^2 - ab + b^2 = q, prime q = 1 mod 3 (search)."""
    for a in range(1, int(math.sqrt(4 * q / 3)) + 2):
        for b in range(0, a + 1):
            if a * a - a * b + b * b == q: return (a, b)
    raise ValueError(q)
W = complex(-0.5, math.sqrt(3) / 2)
def K_geometric_hex(a, b):
    """#(Z[w] cap pH cap (pH + pbar)) = #{y : y/p in H and y/p + pbar/p in H}, H the open hexagon inradius 1/2."""
    p = a + b * W; q = a * a - a * b + b * b; rho = p.conjugate() / p
    R = int(math.sqrt(q)) * 2 + 4
    m = np.arange(-R, R + 1); mm, nn = np.meshgrid(m, m, indexing="ij")
    y = (mm + nn * W) / p
    x1, y1 = y.real, y.imag
    ok = hex_inside(x1, y1) & hex_inside(x1 + rho.real, y1 + rho.imag)
    return int(ok.sum()), rho
hexrows = []; th = time.time()
for q in range(7, QH + 1, 3):
    if not is_prime(q): continue
    a, b = eis_rep(q); K, rho = K_geometric_hex(a, b)
    theta = (math.atan2(rho.imag, rho.real) / (2 * math.pi)) % 1; theta6 = (6 * theta) % 1
    hexrows.append((q, a, b, K, K / q, theta6))
hq = np.array([r[0] for r in hexrows]); hK = np.array([r[3] for r in hexrows]); ht6 = np.array([r[5] for r in hexrows])
log(f"\n    hex: {len(hexrows)} split primes 7 <= q <= {QH} in {time.time() - th:.1f}s; injective (K = 0): {int((hK == 0).sum())}: {[int(q) for q in hq[hK == 0]][:30]}")
cub = [q for q in hq if any(3 * t * t + 3 * t + 1 == q for t in range(int(math.sqrt(q)) + 1))]
fam2 = [q for q in hq if any(t * t - t + 1 == q for t in range(int(math.sqrt(q)) + 2))]
inj = sorted(int(q) for q in hq[hK == 0])
log(f"    injective == cuban (3t^2+3t+1) or a^2-a+1: {inj == sorted(set(cub) | set(fam2))}  (README theorem; sanity check of this hex implementation)")
dist_half = np.abs(ht6 - 0.5)
for lo in (0, 500, 2000, 5000):
    m = hq > lo; i = np.argmax((hK / hq)[m])
    log(f"    hex sup K/q over q > {lo:>5}: {(hK / hq)[m][i]:.5f} at q = {int(hq[m][i])}, theta6 = {ht6[m][i]:.4f} (|theta6 - 1/2| = {dist_half[m][i]:.4f})")
# binned K/q vs theta6
bins = np.linspace(0, 0.5, 11); fold = np.minimum(ht6, 1 - ht6)
binned = []
for i in range(10):
    m = (fold >= bins[i]) & (fold < bins[i + 1])
    if m.sum(): binned.append((round(float(bins[i]), 2), round(float(bins[i + 1]), 2), int(m.sum()), round(float(np.mean((hK / hq)[m])), 5), round(float(np.max((hK / hq)[m])), 5)))
log(f"    hex K/q binned by folded theta6 = min(t6, 1 - t6) (0 = rotation 0 mod 60, 0.5 = rotation 30 deg): (lo, hi, n, mean K/q, max K/q): {binned}")
sbins = []
sfold = np.array([min(t, 1 - t) for t in [((-4 * math.atan2(gauss_rep(int(q))[1], gauss_rep(int(q))[0]) / math.pi) % 1) for q in qs]])
for i in range(10):
    m = (sfold >= bins[i]) & (sfold < bins[i + 1])
    if m.sum(): sbins.append((round(float(bins[i]), 2), round(float(bins[i + 1]), 2), int(m.sum()), round(float(np.mean(r[m])), 5), round(float(np.max(r[m])), 5)))
log(f"    square K/q binned by folded theta4 (0 = rotation 0 mod 90, 0.5 = rotation 45 deg): {sbins}")
hex_max_overlap = max(rows_ov, key=lambda t: t[2])[2]
log(f"    hex: max K/q = {np.max(hK / hq):.5f} vs max overlap/area = {hex_max_overlap:.5f} (expected asymptotic sup of K/q); square: max K/q (q>1000) vs {LIM:.5f}")
out["E_hex"] = dict(n=len(hexrows), binned=binned, square_binned=sbins, hex_max_overlap=hex_max_overlap, hex_inj=inj)
json.dump(out, open(os.path.join(HERE, "verify_injectivity-square_1.json"), "w"), indent=1, default=str)
log(f"\ndone in {time.time() - t0:.1f}s")
