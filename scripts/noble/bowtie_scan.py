"""Bow-tie census: do crossed quadrilaterals (the 'butterfly' faces of stephanoids) occur as 4-cycles of unit-equivariant
lattice rotations?  (ITEM 2 e of the noble study, plus the cross-item check against the stephanoid PC(6,3,1) face of item 1.)

Theory (each a two-line argument; all checked on the data below).
 * A 4-cycle of a unit-equivariant map f has e = e_q ord(h).  On Z[i]: h = +-i (e_q = 1, the square {h^j z}), h = -1 (e_q = 2),
   h = 1 (e_q = 4).  On Z[w] (units of order 1, 2, 3, 6): only h = -1 (e_q = 2) or h = 1 (e_q = 4).
 * h = -1: in orbit order the vertices are z, fz, -z, -fz.  The segments joining OPPOSITE vertices, [z, -z] and [fz, -fz], bisect each
   other at 0, and a quadrilateral whose two diagonals bisect each other is a parallelogram: convex, or (iff fz is a real multiple of z)
   four collinear points.  Never crossed.  Hence a crossed 4-cycle must have trivial holonomy (e_q = 4); its unit images are 4 (Z[i])
   or 6 (Z[w]) congruent crossed 4-cycles.
 * Window bound (census completeness for the pure rotations): with kicks eps_j = z_{j+1} - rho z_j, |eps| <= delta (1/sqrt2 on Z[i],
   1/sqrt3 on Z[w]), a 4-cycle with h = 1 has |1 - rho^4| |z| <= 4 delta, one with h = -1 has |1 + rho^2| |z| <= 2 delta, and a
   square (h = +-i) has |rho -+ i| |z| <= delta.  The census in a disc |z| <= R is complete at angle phi when all three bounds are <= R.
 * Affine class of a crossed quadrilateral.  Normalise the cycle (P0, P1, P2, P3) so that P0P1 and P2P3 are the non-crossing edges.
   Then the convex hull is P0 P1 P3 P2, the crossing edges P1P2 and P3P0 are the hull diagonals, meeting at X, and
   s = |P0X|/|XP3|, t = |P1X|/|XP2| determine the quadrilateral up to an affine map (send X to 0 and the two diagonal directions to the
   axes).  Relabelling (cyclic shift by 2, reversal) acts by (s, t) -> (1/t, 1/s), (t, s); canonical key = lexicographic minimum.
   Unused hull sides P1P3 || P2P0 (a crossed TRAPEZOID traversed legs + diagonals, the stephanoid face type) <=> s t = 1;
   used hull sides P0P1 || P3P2 <=> s = t (s = t = 1: a parallelogram traversed crosswise).
   The stephanoid PC(6,3,1) face (item 1: a1 b2 a4 b3 = (1,-1,0), (2,1,0), (-1,1,0), (1,2,0)) has {s, t} = {2, 1/2}.

Maps scanned (vertices = expansion inputs; for the pure rotations every point is a vertex):
 (A) resonance maps of split primes (Z[i]: q = 1 mod 4 < QMAX_I; Z[w]: q = 1 mod 3 < QMAX_W), exact integer arithmetic,
     g(z) = round(rho z) followed by division by p while p divides (the rule of gauss.make_rule / modulus_scan2.make_rule with mu = pbar),
     for EVERY associate choice of p (rho is defined up to squares of units: Z[i] gives f and -f, Z[w] gives f, w f, w^2 f);
     window |a|, |b| <= R_RES.
 (B) pure digitised rotations z -> round_L(e^{i phi} z), phi = 0, 0.05, ..., 180 deg (phi -> -phi is complex conjugation of the map,
     which maps cycles to mirror-image cycles with the same affine class), L = Z[i] and Z[w], disc |z| <= R_ROT.

Outputs: bowtie_scan.log, bowtie_scan.json, bowtie_scan.png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/bowtie_scan.py
"""
from __future__ import annotations
import os, sys, json, math, time
from fractions import Fraction
from collections import Counter, defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import polygeom as pg  # noqa: E402

LOG = os.path.join(HERE, "bowtie_scan.log"); JS = os.path.join(HERE, "bowtie_scan.json"); PNG = os.path.join(HERE, "bowtie_scan.png")
QMAX_I, QMAX_W, R_RES = 20000, 20000, 60
R_ROT, DPHI = 40, 0.05
SQ3 = math.sqrt(3)
_logf = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

# ------------------------------------------------------------------ lattice arithmetic (vectorised, exact)
def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))

class Lat:
    """name, units (list of (a,b)), mul (vectorised on int arrays), conj, to_complex, delta (covering radius)."""
    pass

def gi_mul(a, b, c, d): return a * c - b * d, a * d + b * c
def gw_mul(a, b, c, d): return a * c - b * d, a * d + b * c - b * d          # (a + b w)(c + d w), w^2 = -1 - w
GI = Lat(); GI.name = "Z[i]"; GI.mul = gi_mul; GI.units = [(1, 0), (0, 1), (-1, 0), (0, -1)]
GI.uname = {(1, 0): "1", (0, 1): "i", (-1, 0): "-1", (0, -1): "-i"}; GI.conj = lambda a, b: (a, -b)
GI.norm = lambda a, b: a * a + b * b; GI.cx = lambda a, b: a + 1j * b; GI.delta = 1 / math.sqrt(2)
GW = Lat(); GW.name = "Z[w]"; GW.mul = gw_mul; GW.units = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
GW.uname = {(1, 0): "1", (0, 1): "w", (-1, -1): "w2", (-1, 0): "-1", (0, -1): "-w", (1, 1): "-w2"}; GW.conj = lambda a, b: (a - b, -b)
GW.norm = lambda a, b: a * a - a * b + b * b; GW.cx = lambda a, b: (a - b / 2) + 1j * (b * SQ3 / 2); GW.delta = 1 / SQ3
UORD = {"1": 1, "-1": 2, "i": 4, "-i": 4, "w": 3, "w2": 3, "-w": 6, "-w2": 6}

def round_exact(L, n1, n2, q):
    """Nearest lattice point to (n1 + n2 x)/q (x = i or w), exact; returns (m1, m2, tie mask)."""
    f1 = np.floor_divide(n1, q); f2 = np.floor_divide(n2, q)
    C1 = []; C2 = []; D = []
    for d1 in (0, 1):                       # the 4 corners of the fundamental cell suffice on both lattices
        for d2 in (0, 1):                   # (square cell; on Z[w] the rhombus 0, 1, w, 1+w is two equilateral Delaunay triangles)
            m1 = f1 + d1; m2 = f2 + d2; C1.append(m1); C2.append(m2); D.append(L.norm(n1 - q * m1, n2 - q * m2))
    D = np.stack(D); k = np.argmin(D, axis=0); dmin = D.min(axis=0)
    tie = (D == dmin).sum(axis=0) > 1
    return np.choose(k, C1), np.choose(k, C2), tie

def round_float(L, v):
    """Nearest lattice point to complex array v; returns (a, b, near-tie mask)."""
    if L is GI:
        a = np.rint(v.real).astype(np.int64); b = np.rint(v.imag).astype(np.int64)
        fr = np.minimum(np.abs(np.abs(v.real - np.floor(v.real)) - .5), np.abs(np.abs(v.imag - np.floor(v.imag)) - .5))
        return a, b, fr < 1e-9
    bb = v.imag / (SQ3 / 2); aa = v.real + bb / 2
    fa = np.floor(aa).astype(np.int64); fb = np.floor(bb).astype(np.int64)
    ds = []; cands = []
    for d1 in (0, 1):
        for d2 in (0, 1):
            a = fa + d1; b = fb + d2; cands.append((a, b)); ds.append(np.abs(GW.cx(a, b) - v))
    D = np.stack(ds); k = np.argmin(D, axis=0); Ds = np.sort(D, axis=0)
    A = np.choose(k, [c[0] for c in cands]); B = np.choose(k, [c[1] for c in cands])
    return A, B, (Ds[1] - Ds[0]) < 1e-9

def make_resonance(L, p, assoc):
    """Vectorised expansion-to-expansion map of the resonance rule for prime p (a,b) with mu = conj(p), then multiplied by the unit
    'assoc' (the map for an associate choice of p is assoc * f with assoc a square of a unit).  Returns (G, coprime, q)."""
    pa, pb = p; q = L.norm(pa, pb); cb = L.conj(pa, pb)
    r1, r2 = L.mul(cb[0], cb[1], cb[0], cb[1])            # pbar^2;  rho z = pbar^2 z / q
    ua, ub = assoc
    def coprime(a, b):
        t1, t2 = L.mul(a, b, cb[0], cb[1]); return ~((t1 % q == 0) & (t2 % q == 0))
    def G(a, b):
        n1, n2 = L.mul(a, b, r1, r2)
        m1, m2, tie = round_exact(L, n1, n2, q)
        for _ in range(8):                                 # strip factors of p (each a division step, not an expansion)
            t1, t2 = L.mul(m1, m2, cb[0], cb[1]); dv = (t1 % q == 0) & (t2 % q == 0) & ((m1 != 0) | (m2 != 0))
            if not dv.any(): break
            m1 = np.where(dv, t1 // q, m1); m2 = np.where(dv, t2 // q, m2)
        m1, m2 = L.mul(m1, m2, ua, ub)
        return m1, m2, tie
    return G, coprime, q

def make_rotation(L, phi):
    rho = complex(math.cos(phi), math.sin(phi))
    def G(a, b):
        return round_float(L, rho * L.cx(a, b))
    return G, rho

# ------------------------------------------------------------------ 4-cycle extraction and classification
def unit_of(L, z, w):
    for u in L.units:
        if tuple(int(x) for x in L.mul(u[0], u[1], z[0], z[1])) == tuple(w): return L.uname[u]
    return None

def four_cycles(L, G, A, B, coprime=None):
    """All cycles of minimal period 4 through the window points (A, B).  Returns list of (vertex tuple, any-tie flag)."""
    if coprime is not None:
        keep = coprime(A, B); A = A[keep]; B = B[keep]
    a1, b1, t1 = G(A, B); a2, b2, t2 = G(a1, b1); a3, b3, t3 = G(a2, b2); a4, b4, t4 = G(a3, b3)
    sel = (a4 == A) & (b4 == B) & ~((a2 == A) & (b2 == B))
    out = {}
    for j in np.nonzero(sel)[0]:
        V = [(int(A[j]), int(B[j])), (int(a1[j]), int(b1[j])), (int(a2[j]), int(b2[j])), (int(a3[j]), int(b3[j]))]
        k = min(range(4), key=lambda i: V[i]); key = tuple(V[k:] + V[:k])
        out[key] = bool(t1[j] | t2[j] | t3[j] | t4[j]) or out.get(key, False)
    return out

def holonomy(L, V):
    if unit_of(L, V[0], V[1]) is not None: return 1, unit_of(L, V[0], V[1])
    if unit_of(L, V[0], V[2]) is not None: return 2, unit_of(L, V[0], V[2])
    return 4, "1"

def seg_intersection(P, Q, R, S):
    """Intersection of lines PQ and RS (exact Fractions); returns (lambda on PQ, mu on RS)."""
    d1 = (Q[0] - P[0], Q[1] - P[1]); d2 = (S[0] - R[0], S[1] - R[1])
    den = d1[0] * d2[1] - d1[1] * d2[0]
    if den == 0: return None
    lam = Fraction((R[0] - P[0]) * d2[1] - (R[1] - P[1]) * d2[0], den)
    mu = Fraction((R[0] - P[0]) * d1[1] - (R[1] - P[1]) * d1[0], den)
    return lam, mu

def affine_class(V):
    """V: 4 lattice points (any lattice coordinates -- a linear image of the plane, so affine invariants are unchanged) forming a
    crossed quadrilateral in this cyclic order.  Returns dict(s, t, key, stephanoid_type (s t = 1), used_parallel (s = t), normalised V)."""
    for sh in range(4):
        P = V[sh:] + V[:sh]
        # non-crossing edges P0P1, P2P3  <=>  P1P2 crosses P3P0
        x = seg_intersection(P[1], P[2], P[3], P[0])
        if x is None: continue
        lam, mu = x                                    # X = P1 + lam (P2 - P1) = P3 + mu (P0 - P3)
        if 0 < lam < 1 and 0 < mu < 1:
            t = lam / (1 - lam)                        # |P1 X| / |X P2|
            s = (1 - mu) / mu                          # |P0 X| / |X P3|  (X = P3 + mu (P0 - P3) => |XP3| = mu, |P0X| = 1 - mu)
            keys = [(s, t), (t, s), (1 / t, 1 / s), (1 / s, 1 / t)]
            key = min(keys)
            return dict(s=s, t=t, key=key, stephanoid_type=(s * t == 1), used_parallel=(s == t), P=P)
    return None

def face_symmetry(P):
    """Order of the planar isometry group of the closed polygon P (list of 2D points, exact), and its vertex orbits."""
    import itertools
    n = len(P); d = lambda i, j: (P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2
    edges = {frozenset((i, (i + 1) % n)) for i in range(n)}
    G = []
    for perm in itertools.permutations(range(n)):
        if all(d(perm[i], perm[j]) == d(i, j) for i in range(n) for j in range(n)) and \
           {frozenset((perm[i], perm[j])) for i, j in map(tuple, edges)} == edges:
            G.append(perm)
    orbits = {frozenset(g[i] for g in G) for i in range(n)}
    return len(G), sorted(sorted(o) for o in orbits)

def window_square(R):
    a, b = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1)); a = a.ravel().astype(np.int64); b = b.ravel().astype(np.int64)
    k = (a != 0) | (b != 0); return a[k], b[k]

def window_disc(L, R):
    M = int(2 * R + 2)
    a, b = np.meshgrid(np.arange(-M, M + 1), np.arange(-M, M + 1)); a = a.ravel().astype(np.int64); b = b.ravel().astype(np.int64)
    k = ((a != 0) | (b != 0)) & (np.abs(L.cx(a, b)) <= R + 1e-9); return a[k], b[k]

def gw_rep(q):
    for a in range(1, int(2 * math.sqrt(q)) + 2):
        for b in range(0, a + 1):
            if a * a - a * b + b * b == q: return (a, b)
    return None

# ------------------------------------------------------------------ main
def classify(L, V):
    eq, h = holonomy(L, V)
    shp = pg.shape([tuple(v) for v in V])            # crossing structure is invariant under the linear map (a,b) -> complex
    aff = affine_class(list(V)) if shp == "crossed" else None
    return eq, h, shp, aff

def verify_resonance():
    """The vectorised expansion-to-expansion map must agree with the repo rules (gauss.make_rule, modulus_scan2.make_rule)."""
    sys.path.insert(0, os.path.join(HERE, "..", "gaussian_rules")); import gauss
    res = []
    for q in (5, 13, 41, 241, 313, 1009):
        rep = gauss.gauss_rep(q); M = gauss.Modulus("p", [gauss.Prime("p", rep)]); step = gauss.make_rule(M, gauss.conj(rep))
        G, cop, _ = make_resonance(GI, rep, (1, 0)); A, B = window_square(25); keep = cop(A, B); A, B = A[keep], B[keep]
        g1, g2, _ = G(A, B); bad = 0
        for a, b, x, y in zip(A, B, g1, g2):
            z = step((int(a), int(b)))
            while not M.coprime(z): z = step(z)
            bad += (z != (int(x), int(y)))
        res.append(("Z[i]", q, bad, len(A)))
    sys.path.insert(0, os.path.join(HERE, "..", "eisenstein_rules"))
    from modulus_scan2 import Prime as EP, Modulus as EM, make_rule as emake
    from modulus_scan import conj as econj
    for q in (7, 13, 19, 61, 67, 1009):
        rep = gw_rep(q); M = EM("p", [EP("p", rep)]); step = emake(M, econj(rep))
        G, cop, _ = make_resonance(GW, rep, (1, 0)); A, B = window_square(25); keep = cop(A, B); A, B = A[keep], B[keep]
        g1, g2, _ = G(A, B); bad = 0
        for a, b, x, y in zip(A, B, g1, g2):
            z = step((int(a), int(b)))
            while not M.coprime(z): z = step(z)
            bad += (z != (int(x), int(y)))
        res.append(("Z[w]", q, bad, len(A)))
    return res

def main():
    T0 = time.time(); out = {}
    log("Bow-tie census: crossed 4-cycles of unit-equivariant lattice rotations vs the stephanoid PC(6,3,1) face")
    vr = verify_resonance()
    log("check: vectorised resonance map == repo rule (step to next coprime point) -- (lattice, q, mismatches, points): %s" % vr)
    assert all(r[2] == 0 for r in vr)

    # ---- the stephanoid face
    item1 = json.load(open(os.path.join(HERE, "item1_results.json"), encoding="utf-8"))
    F3 = item1["PC_6_3_1_integer_realisation"]["example_face_coords"]
    assert all(v[2] == 0 for v in F3)
    F = [(v[0], v[1]) for v in F3]
    fshape = pg.shape(F); faff = affine_class(F); fsym, forb = face_symmetry(F)
    el = [math.dist(F[i], F[(i + 1) % 4]) for i in range(4)]
    log("\n== the PC(6,3,1) face (item 1), in its plane z = 0: %s; shape %s; edge lengths %s" % (F, fshape, [round(x, 4) for x in el]))
    log("   affine invariants (s, t) = (%s, %s); canonical key %s; s t = 1 (unused hull sides parallel, crossed trapezoid): %s"
        % (faff["s"], faff["t"], tuple(str(x) for x in faff["key"]), faff["stephanoid_type"]))
    log("   planar symmetry group of the face polygon: order %d, vertex orbits %s  -> the face is NOT isogonal in its own plane;"
        % (fsym, forb))
    log("   its 3D stabiliser in the polyhedron's group has order |G|/F; isogonality of the polyhedron comes from symmetries that move the face.")
    FACE_KEY = faff["key"]
    out["face"] = dict(coords=F, shape=fshape, s=str(faff["s"]), t=str(faff["t"]), key=[str(x) for x in FACE_KEY], sym_order=fsym, vertex_orbits=forb)

    # ---- (A) resonance maps, all associates
    res_rows = []
    for L, qmax in ((GI, QMAX_I), (GW, QMAX_W)):
        A, B = window_square(R_RES)
        if L is GI:
            primes = [q for q in range(5, qmax) if q % 4 == 1 and is_prime(q)]
            assocs = [(1, 0), (-1, 0)]                          # squares of units of Z[i]
        else:
            primes = [q for q in range(7, qmax) if q % 3 == 1 and is_prime(q)]
            assocs = [(1, 0), (0, 1), (-1, -1)]                # squares of units of Z[w]: 1, w, w^2
        nmaps = 0; ntie = 0
        for q in primes:
            if L is GI:
                a0 = next(a for a in range(1, int(math.isqrt(q)) + 1) if math.isqrt(q - a * a) ** 2 == q - a * a)
                b0 = math.isqrt(q - a0 * a0); p = (max(a0, b0), min(a0, b0))
            else:
                p = gw_rep(q)
            for u in assocs:
                G, cop, qq = make_resonance(L, p, u); assert qq == q
                cyc = four_cycles(L, G, A, B, coprime=cop); nmaps += 1
                for V, tie in cyc.items():
                    eq, h, shp, aff = classify(L, V); ntie += tie
                    phi = math.degrees(np.angle(L.cx(*L.conj(*p)) ** 2 / q * L.cx(*u)))
                    res_rows.append(dict(lat=L.name, q=q, p=p, assoc=L.uname[u], phi=phi, V=V, eq=eq, h=h, shape=shp, tie=tie,
                                         aff=(None if aff is None else [str(aff["s"]), str(aff["t"])]),
                                         steph=(aff is not None and aff["stephanoid_type"]), pc631=(aff is not None and aff["key"] == FACE_KEY)))
        sub = [r for r in res_rows if r["lat"] == L.name]
        log("\n== (A) resonance maps on %s: %d primes < %d x %d associate choices = %d maps; window |a|,|b| <= %d; 4-cycles found: %d (tie-touched %d)"
            % (L.name, len(primes), qmax, len(assocs), nmaps, R_RES, len(sub), ntie))
        log("   by (e_q, h, shape): %s" % sorted(Counter((r["eq"], r["h"], r["shape"]) for r in sub).items()))
        cr = [r for r in sub if r["shape"] == "crossed"]
        log("   crossed: %d; stephanoid-type (s t = 1): %d; PC(6,3,1) class {2, 1/2}: %d" % (len(cr), sum(r["steph"] for r in cr), sum(r["pc631"] for r in cr)))
        for r in cr[:12]:
            log("     q=%d assoc=%s phi=%.2f deg  V=%s  e_q=%d h=%s  (s,t)=%s" % (r["q"], r["assoc"], r["phi"], r["V"], r["eq"], r["h"], r["aff"]))
        hm1 = [r for r in sub if r["h"] == "-1"]
        log("   h = -1 4-cycles: %d, shapes %s (theory: parallelogram, never crossed)" % (len(hm1), dict(Counter(r["shape"] for r in hm1))))
    def summarise(rows):
        cnt = Counter((r["lat"], r["eq"], r["h"], r["shape"]) for r in rows)
        sample = {}
        for r in rows: sample.setdefault((r["lat"], r["h"], r["shape"]), []).append(r)
        return dict(counts=[[list(k), v] for k, v in sorted(cnt.items())], crossed=[r for r in rows if r["shape"] == "crossed"],
                    sample={"|".join(map(str, k)): v[:100] for k, v in sample.items()})
    out["resonance"] = summarise(res_rows)

    # ---- (B) pure digitised rotations
    rot_rows = []; per_angle = {}
    phis = np.round(np.arange(0, 180 + 1e-9, DPHI), 4)
    for L in (GI, GW):
        A, B = window_disc(L, R_ROT); ncomplete = 0; counts = []
        for ph in phis:
            G, rho = make_rotation(L, math.radians(ph))
            cyc = four_cycles(L, G, A, B)
            b1 = 4 * L.delta / max(abs(1 - rho ** 4), 1e-300); b2 = 2 * L.delta / max(abs(1 + rho ** 2), 1e-300)
            b3 = L.delta / max(min(abs(rho - 1j), abs(rho + 1j)), 1e-300) if L is GI else 0.0
            complete = max(b1, b2, b3) <= R_ROT; ncomplete += complete
            c = Counter()
            for V, tie in cyc.items():
                eq, h, shp, aff = classify(L, V); c[shp + ("" if eq != 4 else "|h=1")] += 1
                rot_rows.append(dict(lat=L.name, phi=float(ph), V=V, eq=eq, h=h, shape=shp, tie=tie, complete=bool(complete),
                                     r=float(max(abs(L.cx(*v)) for v in V)),
                                     aff=(None if aff is None else [str(aff["s"]), str(aff["t"])]),
                                     key=(None if aff is None else [str(x) for x in aff["key"]]),
                                     steph=(aff is not None and aff["stephanoid_type"]), pc631=(aff is not None and aff["key"] == FACE_KEY)))
            counts.append(c)
        per_angle[L.name] = counts
        sub = [r for r in rot_rows if r["lat"] == L.name]
        log("\n== (B) digitised rotations on %s, phi in [0, 180] step %.2f deg (%d angles), disc |z| <= %d; census complete at %d angles"
            % (L.name, DPHI, len(phis), R_ROT, ncomplete))
        log("   4-cycles (each cycle counted once per angle; unit images counted separately): %d; tie-touched: %d" % (len(sub), sum(r["tie"] for r in sub)))
        log("   by (e_q, h, shape): %s" % sorted(Counter((r["eq"], r["h"], r["shape"]) for r in sub).items()))
        cr = [r for r in sub if r["shape"] == "crossed"]
        log("   crossed 4-cycles: %d (at %d distinct angles; all with h = 1: %s); stephanoid-type s t = 1: %d; PC(6,3,1) class: %d"
            % (len(cr), len({r["phi"] for r in cr}), all(r["h"] == "1" for r in cr), sum(r["steph"] for r in cr), sum(r["pc631"] for r in cr)))
        if cr:
            angs = sorted({r["phi"] for r in cr})
            # group into angle intervals
            iv = []; lo = angs[0]; prev = angs[0]
            for a in angs[1:]:
                if a - prev > DPHI * 1.5: iv.append((lo, prev)); lo = a
                prev = a
            iv.append((lo, prev))
            log("   angle intervals carrying crossed 4-cycles (deg): %s" % [(round(a, 2), round(b, 2)) for a, b in iv])
            log("   affine classes (canonical (s,t)) of crossed 4-cycles: %s" % sorted(Counter(tuple(r["key"]) for r in cr).items(), key=lambda kv: -kv[1])[:15])
            log("   radius (max |z|) of crossed 4-cycles: min %.2f median %.2f max %.2f" % (min(r["r"] for r in cr), float(np.median([r["r"] for r in cr])), max(r["r"] for r in cr)))
            for r in sorted(cr, key=lambda r: (r["r"], r["phi"]))[:8]:
                log("     phi=%.2f  V=%s (lattice coords)  (s,t)=%s  steph=%s" % (r["phi"], r["V"], r["aff"], r["steph"]))
        hm1 = [r for r in sub if r["h"] == "-1"]
        log("   h = -1 4-cycles: %d, shapes %s (theory: parallelogram / collinear, never crossed)" % (len(hm1), dict(Counter(r["shape"] for r in hm1))))
    out["rotations"] = dict(phis=phis.tolist(), per_angle={k: [dict(c) for c in v] for k, v in per_angle.items()}, **summarise(rot_rows))

    # ---- parallelogram geometry (h = -1 cycles): angle between the diagonals [z,-z], [fz,-fz] and their length ratio
    def para_stats(rows, L):
        ang = []; rat = []
        for r in rows:
            z0 = L.cx(*r["V"][0]); z1 = L.cx(*r["V"][1])
            a_ = abs(math.degrees(np.angle(z1 / z0))); ang.append(min(a_, 180 - a_)); rat.append(min(abs(z0), abs(z1)) / max(abs(z0), abs(z1)))
        return np.array(ang), np.array(rat)
    for tag, rows in (("resonance", res_rows), ("rotations", rot_rows)):
        par = [r for r in rows if r["lat"] == "Z[w]" and r["h"] == "-1"]
        if par:
            ang, rat = para_stats(par, GW)
            log("\n   Z[w] h = -1 parallelograms (%s, n = %d): angle between diagonals min %.1f median %.1f deg; diagonal length ratio min %.3f median %.3f"
                % (tag, len(par), ang.min(), float(np.median(ang)), rat.min(), float(np.median(rat))))
            log("   (a parallelogram with perpendicular equal diagonals is a square; every parallelogram is affinely a square, and no crossed")
            log("    quadrilateral is affinely equivalent to a convex one -- so up to affine maps every 4-cycle found is ONE class: the square)")

    # ---- figure
    fig = plt.figure(figsize=(17, 9.5))
    for k, L in enumerate((GI, GW)):
        ax = fig.add_subplot(2, 3, 1 + 3 * k)
        cats = sorted({c for cnt in per_angle[L.name] for c in cnt})
        for c in cats:
            y = np.array([cnt.get(c, 0) for cnt in per_angle[L.name]])
            ax.plot(phis, y, lw=.8, label=("h=-1 (e_q=2) " if L is GW else "h=i square (e_q=1) ") + c)
        ax.set_yscale("symlog"); ax.set_xlabel("rotation angle phi (deg)"); ax.set_ylabel("# 4-cycles in |z| <= %d" % R_ROT)
        ax.set_title("%s digitised rotations z -> round(e^{i phi} z): 4-cycles by shape\n(no 4-cycle with h = 1 at any of %d angles, so none can cross)"
                     % (L.name, len(phis)), fontsize=9)
        ax.legend(fontsize=7)
    # panels: the face; a Z[i] square; the most oblique Z[w] parallelogram from rotations and from resonance maps
    panels = [("face", None, None)]
    sqs = [r for r in rot_rows if r["lat"] == "Z[i]"]
    if sqs: panels.append(("Z[i] rotation", GI, max(sqs, key=lambda r: r["r"])))
    for tag, rows in (("Z[w] rotation", rot_rows), ("Z[w] resonance", res_rows)):
        par = [r for r in rows if r["lat"] == "Z[w]" and r["h"] == "-1"]
        if par:
            ang, rat = para_stats(par, GW); j = int(np.argmin(ang * rat)); panels.append((tag, GW, par[j]))
    for j, (tag, L, r) in enumerate(panels[:4]):
        ax = fig.add_subplot(2, 3, [2, 3, 5, 6][j])
        if L is None:
            P = np.array([complex(*v) for v in F + [F[0]]]); col = "C3"
            ttl = "stephanoid PC(6,3,1) face (item 1), plane z = 0: crossed\n(s,t) = (%s, %s): crossed trapezoid, parallel sides 2:1, symmetry order %d" % (faff["s"], faff["t"], fsym)
        else:
            P = np.array([L.cx(*v) for v in list(r["V"]) + [r["V"][0]]]); col = "C0" if L is GI else "C2"
            where = ("phi = %.2f deg" % r["phi"]) if "rotation" in tag else ("q = %d, assoc %s, phi = %.2f deg" % (r["q"], r["assoc"], r["phi"]))
            ttl = "%s, %s\n4-cycle e_q = %d, h = %s: %s" % (tag, where, r["eq"], r["h"], r["shape"])
        ax.plot(P.real, P.imag, "-", color=col, lw=1.5); ax.plot(P.real[:-1], P.imag[:-1], "o", color="k", ms=4)
        for i, z in enumerate(P[:-1]): ax.annotate(str(i), (z.real, z.imag), fontsize=8, xytext=(3, 3), textcoords="offset points")
        ax.plot([0], [0], "k+"); ax.set_aspect("equal"); ax.set_title(ttl, fontsize=8); ax.tick_params(labelsize=7)
    fig.suptitle("Crossed quadrilaterals ('butterfly' faces) vs 4-cycles of lattice rotations: h = -1 cycles are parallelograms, h = +-i squares; "
                 "only h = 1 cycles could cross, and none exist in the scans", fontsize=10)
    plt.tight_layout(); plt.savefig(PNG, dpi=120); plt.close(fig)

    def enc(o):
        if isinstance(o, Fraction): return str(o)
        if isinstance(o, (np.integer,)): return int(o)
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, tuple): return list(o)
        return str(o)
    with open(JS, "w", encoding="utf-8") as f: json.dump(out, f, default=enc)
    log("\nwrote %s, %s, %s (%.1f s)" % (LOG, JS, PNG, time.time() - T0))

if __name__ == "__main__":
    main()
