"""Resonance rules on Z[zeta5] (rank 4): the 2D exact version of the noble 'approximant' thread  (ITEM D).

Setting.  K = Q(zeta), zeta = e^{2 pi i/5}, O = Z[zeta], power basis 1, zeta, zeta^2, zeta^3 (z stored as an int 4-tuple).
Embeddings sigma1(zeta) = zeta, sigma2(zeta) = zeta^2 (the other two are their complex conjugates).  Minkowski metric
|z|_M^2 = |sigma1 z|^2 + |sigma2 z|^2 = Tr(z zbar)/2.  Units: mu_10 = {+-zeta^k} (finite, the 'directions') times
phi^Z with phi = -(zeta^2 + zeta^3) (sigma1 phi = phi, sigma2 phi = -1/phi): the first rank-1 unit group in the family
Z[i] (4 units), Z[w] (6 units), Z[zeta5] (10 roots of unity + phi).

(a) Arithmetic.  Gram matrix of the power basis, identification of (O, Minkowski) with a scaled A4* (dual check:
    inverse Gram = A4; 10 minimal vectors = the roots of unity), covolume sqrt(125)/4.  Exact nearest-point rounding:
    with c = (a0, a1, a2, a3, 0) in Z^5, Tr(z zbar) = 5|c|^2 - (sum c)^2 = 5|P c|^2 (P = projection orthogonal to
    (1,1,1,1,1)), so O = P(Z^5) = A4* and the nearest point is found among the 5 'upper sets' of fractional parts
    (Conway-Sloane A_n* decoding) -- exact integer arithmetic, ties detected; verified against a float brute force over
    a +-2 box in the power basis.  Kick statistics (rms per plane kappa).
(b) Resonance rule.  q = 1 mod 5 splits into 4 primes p, tau p, pbar, tau^3 p (tau: zeta -> zeta^2).  rho = pbar/p =
    pbar^2 tau(p) tau^3(p) / q has |sigma_i rho| = 1 in both planes; T(z) = round(rho z) (Minkowski nearest point) is a
    digitised DOUBLE rotation by (alpha1, alpha2).  Checks: unit equivariance T(uz) = uT(z); Galois conjugacy of the
    four primes; phi-(non)equivariance and the conjugacy phi^-k T_w phi^k = T_{w phi^{4k}} (w = metric weight ratio);
    the Collatz form (expansion pbar z + c(z), c = Minkowski-smallest residue, forced division) = rounding in the metric
    with weights |sigma_i p|^2, and its conjugacy under p -> phi p.  Cycle sweeps on two windows (coefficient box
    |a_k| <= 6, and the unit/Galois-invariant polydisc |sigma1|, |sigma2| <= R), classes mod mu_10, quotient period e_q,
    holonomy h, e = e_q ord(h), windings in both planes vs round(e alpha_i'), best-fit regular stars per plane,
    e_q = 1 census (exact regular polygons, conjugate star types in the two planes), simultaneous-approximation test on
    the quotient torus R^2/L, L = Z^2 + Z(1/10, 7/10), and a two-plane tongue model for the class counts.
(c) Square / hex comparison: period-5 cycles of z -> round(u rho z) on Z[i] and Z[w] (u the associate making u rho
    nearest a 5th root of unity) for primes whose quotient rotation number is near k/5: shape defect of the best 5-cycle
    vs the angle error (the 2D 'approximant ladder') vs the exact pentagrams of Z[zeta5].
(d) Prior art reproduced: the discretised rotation F(x, y) = (floor(lam x) - y, x) (Lowenstein-Hatjispyros-Vivaldi
    1997; Kouptsov-Lowenstein-Vivaldi 2002; Akiyama-Brunotte-Petho-Steiner 2008) for the golden lam, and the
    Akiyama-Harriss (DCDS 2013, arXiv 1102.4310) piecewise isometry on the lozenge with its omega^2 self-induction.

Outputs (this directory): cyclotomic5.log, cyclotomic5.json, cyclotomic5_gallery.png (exact e_q = 1 cycles in both
embeddings), cyclotomic5_square_hex_pentagons.png (best Z[i] / Z[w] 5-cycles + defect ladder), cyclotomic5_tongue.png,
cyclotomic5_ah_selfsim.png.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/cyclotomic5.py   (~4 min; --qmax, --R)
      ... cyclotomic5.py --figs-only    redraws the four figures from cyclotomic5.json without recomputing.
Imports (read-only): scripts/noble/polygeom.py, scripts/gaussian_rules/gauss.py (+ its prime-angle cache npz).
Nothing here is about the Collatz conjecture or RH.
"""
from __future__ import annotations
import os, sys, json, math, cmath, time, itertools, random, argparse
from collections import Counter, defaultdict
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NOBLE = os.path.dirname(HERE)
sys.path.insert(0, NOBLE)
sys.path.insert(0, os.path.join(NOBLE, "..", "gaussian_rules"))
import polygeom as pg  # noqa: E402  (read-only import from scripts/noble)

LOG = os.path.join(HERE, "cyclotomic5.log"); JS = os.path.join(HERE, "cyclotomic5.json")
_logf = None
def log(s=""):
    global _logf
    if _logf is None: _logf = open(LOG, "w", encoding="utf-8")
    print(s, flush=True); _logf.write(s + "\n"); _logf.flush()

TAU2PI = 2 * math.pi
ZETA = cmath.exp(2j * math.pi / 5)
PW1 = np.array([ZETA ** k for k in range(4)]); PW2 = np.array([ZETA ** (2 * k) for k in range(4)])

# =====================================================================================================
# (a) arithmetic in Z[zeta5]
# =====================================================================================================
def from5(c):
    """5-vector in the spanning set 1..zeta^4 -> power basis (zeta^4 = -1 - zeta - zeta^2 - zeta^3)."""
    return (c[0] - c[4], c[1] - c[4], c[2] - c[4], c[3] - c[4])

def mul(x, y):
    c = [0, 0, 0, 0, 0]
    for i in range(4):
        xi = x[i]
        if xi == 0: continue
        for j in range(4):
            c[(i + j) % 5] += xi * y[j]
    return from5(c)

def add(x, y): return tuple(a + b for a, b in zip(x, y))
def neg(x): return tuple(-a for a in x)
def conj(x):
    """complex conjugation zeta -> zeta^4 (= Galois tau^2)."""
    return from5([x[0], 0, x[3], x[2], x[1]])
def tau(x):
    """Galois generator zeta -> zeta^2 (order 4)."""
    c = [0] * 5
    for j in range(4): c[(2 * j) % 5] += x[j]
    return from5(c)
def s1(x): return complex(sum(x[k] * PW1[k] for k in range(4)))
def s2(x): return complex(sum(x[k] * PW2[k] for k in range(4)))
def trnorm(x):
    """Tr(x xbar) exactly (= 2 |x|_M^2)."""
    c = list(x) + [0]; s = sum(c)
    return 5 * sum(v * v for v in c) - s * s
def fieldnorm(x):
    a = mul(x, conj(x)); b = mul(tau(x), tau(conj(x))); n = mul(a, b)
    assert n[1] == n[2] == n[3] == 0, n
    return n[0]
def fmt(x): return "(" + ",".join(str(v) for v in x) + ")"

ONE = (1, 0, 0, 0); Z1 = (0, 1, 0, 0); Z2 = (0, 0, 1, 0); Z3 = (0, 0, 0, 1); Z4 = (-1, -1, -1, -1)
ZPOW = [ONE, Z1, Z2, Z3, Z4]
PHI = (0, 0, -1, -1)          # -(zeta^2 + zeta^3) = golden ratio in sigma1
PHIINV = (-1, 0, -1, -1)      # phi - 1
G10 = neg(Z3)                 # -zeta^3: primitive 10th root, angles (1/10, 7/10) in (sigma1, sigma2)
MU10 = []                     # (name, element, order, angle1 (turns), angle2 (turns), j with element = G10^j)
_g = ONE
for j in range(10):
    MU10.append([None, _g, 10 // math.gcd(j, 10), (j / 10) % 1.0, (7 * j / 10) % 1.0, j]); _g = mul(_g, G10)
for rec in MU10:
    k = ZPOW.index(rec[1]) if rec[1] in ZPOW else None
    rec[0] = ("z^%d" % k) if k is not None else ("-z^%d" % ZPOW.index(neg(rec[1])))
UNIT_BY_NAME = {r[0]: r for r in MU10}
UNITS = [r[1] for r in MU10]

def unit_class(cyc):
    return min(canonical([mul(u, z) for z in cyc]) for u in UNITS)
def canonical(cyc):
    k = min(range(len(cyc)), key=lambda i: cyc[i]); return tuple(cyc[k:] + cyc[:k])

def gram_power_basis():
    G = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            G[i, j] = (np.conj(PW1[i]) * PW1[j] + np.conj(PW2[i]) * PW2[j]).real
    return G

# ---------- exact nearest-point rounding (A4* decoding) ----------
def make_T(r, q):
    """T(z) = nearest point of O to (r z)/q in the Minkowski metric (exact). Returns (T, stats) with stats['ties']."""
    stats = {"ties": 0, "calls": 0}
    r0, r1, r2, r3 = r
    def T(z):
        a0, a1, a2, a3 = z
        # cyclic product mod x^5 - 1 (5-vector; Y4 stays as is, no reduction needed for the decoding)
        Y = [0, 0, 0, 0, 0]
        for i, ri in enumerate((r0, r1, r2, r3)):
            if ri == 0: continue
            Y[i] += ri * a0; Y[(i + 1) % 5] += ri * a1; Y[(i + 2) % 5] += ri * a2; Y[(i + 3) % 5] += ri * a3
        fl = [y // q for y in Y]; fr = [Y[i] - q * fl[i] for i in range(5)]
        order = sorted(range(5), key=lambda k: -fr[k])
        k = fl[:]; best = None; bestk = None; nb = 0
        for m in range(5):
            if m > 0: k[order[m - 1]] += 1
            d0 = q * k[0] - Y[0]; d1 = q * k[1] - Y[1]; d2 = q * k[2] - Y[2]; d3 = q * k[3] - Y[3]; d4 = q * k[4] - Y[4]
            s = d0 + d1 + d2 + d3 + d4
            cost = 5 * (d0 * d0 + d1 * d1 + d2 * d2 + d3 * d3 + d4 * d4) - s * s
            if best is None or cost < best: best = cost; bestk = k[:]; nb = 1
            elif cost == best: nb += 1
        if nb > 1: stats["ties"] += 1
        stats["calls"] += 1
        return (bestk[0] - bestk[4], bestk[1] - bestk[4], bestk[2] - bestk[4], bestk[3] - bestk[4])
    return T, stats

def brute_round(w1, w2, guess, rad=2, weights=(1.0, 1.0)):
    """Float brute force: nearest O-point to (w1, w2) in C^2 under weights, searching guess + {-rad..rad}^4."""
    best = None; second = None
    for d in itertools.product(range(-rad, rad + 1), repeat=4):
        c = (guess[0] + d[0], guess[1] + d[1], guess[2] + d[2], guess[3] + d[3])
        D = weights[0] * abs(s1(c) - w1) ** 2 + weights[1] * abs(s2(c) - w2) ** 2
        if best is None or D < best[0]: second = best; best = (D, c)
        elif second is None or D < second[0]: second = (D, c)
    return best[1], (second[0] - best[0])

def rho_numerator(p):
    """r with rho = pbar/p = r/q:  r = pbar^2 tau(p) tau^3(p)."""
    return mul(mul(conj(p), conj(p)), mul(tau(p), tau(tau(tau(p)))))

def divides_p(p, q):
    inv = mul(conj(p), mul(tau(p), tau(tau(tau(p)))))         # z/p = z * inv / q
    def dv(z):
        w = mul(z, inv); return all(v % q == 0 for v in w)
    def div(z):
        w = mul(z, inv); assert all(v % q == 0 for v in w); return tuple(v // q for v in w)
    return dv, div

# ---------- primes ----------
def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))

def box_points(B):
    rng = np.arange(-B, B + 1)
    A = np.array(np.meshgrid(rng, rng, rng, rng, indexing="ij")).reshape(4, -1).T
    return A

def emb_np(A):
    return A @ PW1, A @ PW2

def find_generator(q, B=4):
    A = box_points(B); e1, e2 = emb_np(A)
    nrm = (np.abs(e1) ** 2) * (np.abs(e2) ** 2)
    idx = np.where(np.abs(nrm - q) < 1e-6 * q)[0]
    cands = [tuple(int(v) for v in A[i]) for i in idx]
    cands = [c for c in cands if fieldnorm(c) == q]
    if not cands: return None
    cands.sort(key=lambda c: (trnorm(c), c))
    return cands[0]

def phi_pow(k):
    x = ONE
    for _ in range(abs(k)): x = mul(x, PHI if k > 0 else PHIINV)
    return x

def balanced(p):
    """associate phi^-k p with |sigma1|/|sigma2| in [phi^-1, phi]."""
    t = math.log(abs(s1(p)) / abs(s2(p))) / math.log((1 + 5 ** 0.5) / 2)
    k = int(round(t / 2)); pb = mul(phi_pow(-k), p)
    return pb, k

def alphas(r, q):
    a1 = (cmath.phase(s1(r) / q) / TAU2PI) % 1.0; a2 = (cmath.phase(s2(r) / q) / TAU2PI) % 1.0
    return a1, a2

def signed(x):
    x = x % 1.0
    return x - 1.0 if x > 0.5 else x

def torus_dist(x): return abs(x - round(x))

def quotient_dist(e, a1, a2, norm_="sup"):
    """min over units h = G10^j of the distance of e*(a1,a2) - angles(h) on R^2/Z^2 (sup norm); returns (d, j, (d1, d2))."""
    best = None
    for j in range(10):
        d1 = torus_dist(e * a1 - j / 10); d2 = torus_dist(e * a2 - 7 * j / 10)
        d = max(d1, d2) if norm_ == "sup" else math.hypot(d1, d2)
        if best is None or d < best[0]: best = (d, j, (d1, d2))
    return best

def record_denoms(dfun, emax):
    best = 1e9; out = []
    for e in range(1, emax + 1):
        d = dfun(e)
        if d < best - 1e-15: best = d; out.append(e)
    return out

# =====================================================================================================
# sweeps
# =====================================================================================================
def sweep(T, starts, maxlen=400000):
    fate = {}; cycles = {}; basin = Counter(); und = 0
    for z0 in starts:
        if z0 == (0, 0, 0, 0) or z0 in fate: continue
        path = []; seen = {}; z = z0
        while True:
            if z in fate: res = fate[z]; break
            if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
            if len(path) > maxlen: res = "und"; break
            seen[z] = len(path); path.append(z); z = T(z)
        for pp in path: fate[pp] = res
        basin[res] += 1
    return cycles, basin, len(fate)

def polydisc_points(R):
    B = int(math.ceil(1.6 * R)) + 1
    A = box_points(B); e1, e2 = emb_np(A)
    keep = (np.abs(e1) <= R + 1e-9) & (np.abs(e2) <= R + 1e-9)
    return [tuple(int(v) for v in a) for a in A[keep]]

def coeff_box_points(B):
    return [tuple(int(v) for v in a) for a in box_points(B)]

def analyse_classes(cycles, basin, T, a1, a2, dv=None, keep_pts=60, kappas=(0.5, 0.5)):
    """One record per class mod mu_10 (first cycle met), with the count of cycles per class.
    Per plane i: Fourier best-fit star {e/w_i}, geometric winding about the centroid, prediction round(e a_i'),
    exact phase slip = w_geo_i - e a_i' (sum of kick-induced angle increments, in turns), drift statistic
    s_i = sqrt(e) kappa_i / r_i, and the holonomy predicted as the unit h minimising mean_z |(rho^{e_q} - h) z|_M."""
    tot = sum(basin.values())
    a1s, a2s = signed(a1), signed(a2)
    cls = {}
    for cyc, cid in cycles.items():
        key = unit_class(list(cyc))
        if key in cls:
            cls[key]["ncyc"] += 1; cls[key]["basin"] += basin[cid] / tot; continue
        cl = list(cyc); e = len(cl); z0 = cl[0]
        umap = {mul(u, z0): r for r in MU10 for u in [r[1]]}
        eq = h = None
        for j in range(1, e + 1):
            z = cl[j % e]
            if z in umap: eq = j; h = umap[z]; break
        P1 = np.array([s1(z) for z in cl]); P2 = np.array([s2(z) for z in cl])
        f1 = pg.fourier_fit(P1); f2 = pg.fourier_fit(P2)
        wg1 = pg.winding(P1, f1["center"]) if e >= 2 else 0.0
        wg2 = pg.winding(P2, f2["center"]) if e >= 2 else 0.0
        r1 = float(np.mean(np.abs(P1))); r2 = float(np.mean(np.abs(P2)))
        hp = None
        if eq:
            R1 = cmath.exp(2j * math.pi * eq * a1); R2 = cmath.exp(2j * math.pi * eq * a2)
            best = None
            for rr_ in MU10:
                d = float(np.mean(np.sqrt(np.abs((R1 - s1(rr_[1])) * P1) ** 2 + np.abs((R2 - s2(rr_[1])) * P2) ** 2)))
                if best is None or d < best[0]: best = (d, rr_[0])
            hp = best[1]
        rec = dict(e=e, eq=eq, h=(h[0] if h else None), ordh=(h[2] if h else None), ok=(h is not None and e == eq * h[2]),
                   hpred=hp, ncyc=1, basin=basin[cid] / tot, minM=min(trnorm(z) for z in cl) / 2.0,
                   r1=r1, r2=r2,
                   w1=f1["w"], w2=f2["w"], wg1=(None if wg1 is None else round(wg1, 6)), wg2=(None if wg2 is None else round(wg2, 6)),
                   wp1=int(round(e * a1s)), wp2=int(round(e * a2s)),
                   slip1=(None if wg1 is None else wg1 - e * a1s), slip2=(None if wg2 is None else wg2 - e * a2s),
                   s1=math.sqrt(e) * kappas[0] / max(r1, 1e-12), s2=math.sqrt(e) * kappas[1] / max(r2, 1e-12),
                   rms1=f1["rms_over_r"] if e >= 2 else 0.0, rms2=f2["rms_over_r"] if e >= 2 else 0.0,
                   c1=abs(f1["center"]), c2=abs(f2["center"]),
                   pdiv=(sum(1 for z in cl if dv(z)) if dv else None))
        if e <= keep_pts: rec["pts"] = [list(z) for z in cl]
        cls[key] = rec
    return list(cls.values())

def exact_kappas(r, q):
    """per-plane rms kick over a complete residue system mod p (the rational integers 0..q-1): exact for the
    equidistributed-residue model, since kick(z + p w) = kick(z)."""
    T, _ = make_T(r, q); rho1, rho2 = s1(r) / q, s2(r) / q
    k1 = []; k2 = []
    for n in range(q):
        z = (n, 0, 0, 0); w = T(z); k1.append(abs(s1(w) - rho1 * n) ** 2); k2.append(abs(s2(w) - rho2 * n) ** 2)
    return math.sqrt(sum(k1) / q), math.sqrt(sum(k2) / q)

# =====================================================================================================
def part_a(out):
    log("=" * 110)
    log("(a) ARITHMETIC OF Z[zeta5]")
    log("=" * 110)
    G = gram_power_basis()
    log("Minkowski Gram matrix of the power basis 1, zeta, zeta^2, zeta^3 (|s1|^2 + |s2|^2):")
    for row in G: log("   " + "  ".join("%6.3f" % v for v in row))
    det = float(np.linalg.det(G)); log("   det = %.6f = 125/16 = %.6f;  covolume sqrt(det) = %.6f = sqrt(125)/4" % (det, 125 / 16, math.sqrt(det)))
    G5 = G * 2 / 5; Ginv = np.linalg.inv(G5)
    log("   (2/5) Gram = (5I - J)/5 ; its inverse =\n" + "\n".join("     " + "  ".join("%5.2f" % v for v in row) for row in Ginv))
    log("   inverse is integral, even (diag 2), det %.4f: an even positive lattice of det 5 in dim 4 -> A4 (checked below by its 20 roots);"
        % np.linalg.det(Ginv))
    # roots of the dual (A4): integer vectors x with x^T Ginv x = 2
    roots = [v for v in itertools.product(range(-2, 3), repeat=4) if any(v) and abs(np.array(v) @ Ginv @ np.array(v) - 2) < 1e-9]
    log("   #vectors of norm 2 in the inverse-Gram lattice = %d (A4 has 20 roots)  =>  (O, (2/5)|.|_M^2) = A4*  (dual of A4)" % len(roots))
    mins = [v for v in itertools.product(range(-2, 3), repeat=4) if any(v) and trnorm(v) == 4]
    log("   minimal vectors of O (Tr(z zbar) = 4, |z|_M^2 = 2): %d; all roots of unity: %s" % (len(mins), sorted(mins) == sorted(UNITS)))
    log("   => the 10 'directions' are the 10 minimal vectors of A4* (kissing number 2(n+1) = 10), as the 4 / 6 units are the")
    log("      minimal vectors of Z^2 / A2.  Identification: z <-> P(a0, a1, a2, a3, 0), Tr(z zbar) = 5 |P c|^2.")
    # units
    log("\nroots of unity (name, order, angle pair in turns (sigma1, sigma2)):")
    for r in MU10: log("   %-5s ord %2d  (%.1f, %.1f)  = G10^%d" % (r[0], r[2], r[3], r[4], r[5]))
    log("   G10 = -zeta^3 = e^{i pi/5} in sigma1, acts as (1/10, 7/10): the unit shifts form L = Z^2 + Z(1/10, 7/10), index 10 over Z^2")
    log("phi = -(zeta^2+zeta^3): sigma1 = %.12f, sigma2 = %.12f, field norm %d, phi^-1 = %s (s1 %.6f); phi^2 = phi + 1: %s"
        % (s1(PHI).real, s2(PHI).real, fieldnorm(PHI), fmt(PHIINV), s1(PHIINV).real, mul(PHI, PHI) == add(PHI, ONE)))
    out["arith"] = dict(gram=G.tolist(), det=det, covol=math.sqrt(det), a4_roots=len(roots), n_minimal=len(mins),
                        units=[dict(name=r[0], el=list(r[1]), ord=r[2], ang=[r[3], r[4]]) for r in MU10],
                        phi=[s1(PHI).real, s2(PHI).real])

def setup_prime(q):
    p0 = find_generator(q, 3) or find_generator(q, 5)
    assert p0 is not None, q
    conjs = [p0, tau(p0), conj(p0), tau(conj(p0))]
    assert conj(p0) == tau(tau(p0))
    pb, k = balanced(p0)
    r = rho_numerator(p0)
    assert mul(r, p0) == tuple(q * v for v in conj(p0)), "rho p != pbar"
    a1, a2 = alphas(r, q)
    return dict(q=q, p=p0, conjs=conjs, pbal=pb, kbal=k, r=r, a1=a1, a2=a2, kappas=exact_kappas(r, q),
                ratio=abs(s1(p0)) / abs(s2(p0)), ratio_bal=abs(s1(pb)) / abs(s2(pb)))

def part_a_rounding(out, P):
    log("\n-- exact A4* rounding vs float brute force (+-2 box in the power basis around coordinate rounding) --")
    random.seed(12345); res = {}
    for q in [11, 31, 41]:
        pr = P[q]; r, p = pr["r"], pr["p"]; T, st = make_T(r, q)
        rho1, rho2 = s1(r) / q, s2(r) / q
        bad = 0; n = 0; minmargin = 1e9
        for _ in range(1500):
            z = tuple(random.randint(-40, 40) for _ in range(4))
            Y = mul(r, z); guess = tuple(int(round(v / q)) for v in Y)
            c, margin = brute_round(rho1 * s1(z), rho2 * s2(z), guess, 2)
            n += 1; bad += (c != T(z)); minmargin = min(minmargin, margin)
        # a wider +-3 brute force on a smaller sample
        bad3 = 0
        for _ in range(150):
            z = tuple(random.randint(-200, 200) for _ in range(4)); Y = mul(r, z); guess = tuple(int(round(v / q)) for v in Y)
            c, _ = brute_round(rho1 * s1(z), rho2 * s2(z), guess, 3); bad3 += (c != T(z))
        log("   q=%d p=%s: %d/%d agree (+-2), %d/150 disagree (+-3, |a| <= 200); exact ties %d; min float margin %.2e"
            % (q, fmt(p), n - bad, n, bad3, st["ties"], minmargin))
        res[q] = dict(n=n, bad=bad, bad3=bad3, ties=st["ties"], minmargin=minmargin)
    # kick statistics
    log("\n-- kick statistics: kick = T(z) - rho z per plane, z uniform in a large box (residues mod the lattice equidistributed) --")
    kstats = {}
    for q in [11, 31, 61, 101]:
        pr = P[q]; T, _ = make_T(pr["r"], q); rho1, rho2 = s1(pr["r"]) / q, s2(pr["r"]) / q
        k1 = []; k2 = []
        for _ in range(20000):
            z = tuple(random.randint(-10 ** 6, 10 ** 6) for _ in range(4)); w = T(z)
            k1.append(s1(w) - rho1 * s1(z)); k2.append(s2(w) - rho2 * s2(z))
        k1 = np.array(k1); k2 = np.array(k2)
        kk = dict(kappa1=float(np.sqrt(np.mean(np.abs(k1) ** 2))), kappa2=float(np.sqrt(np.mean(np.abs(k2) ** 2))),
                  maxM=float(np.max(np.sqrt(np.abs(k1) ** 2 + np.abs(k2) ** 2))), mean1=complex(np.mean(k1)))
        kstats[q] = kk
        log("   q=%-4d kappa1 %.4f  kappa2 %.4f  max |kick|_M %.4f  mean kick1 %.1e" % (q, kk["kappa1"], kk["kappa2"], kk["maxM"], abs(kk["mean1"])))
    covol = math.sqrt(125) / 4
    log("   second-moment check: if G(A4*) = 0.078543 (Conway-Sloane SPLAG table; quoted, not recomputed), per-plane kappa^2 = 2 G covol^(1/2) = %.4f"
        " -> kappa = %.4f" % (2 * 0.078543 * covol ** 0.5, math.sqrt(2 * 0.078543 * covol ** 0.5)))
    out["rounding"] = res; out["kicks"] = {str(k): v for k, v in kstats.items()}
    return float(np.mean([v["kappa1"] for v in kstats.values()] + [v["kappa2"] for v in kstats.values()]))

def part_b_symmetry(out, P):
    log("\n" + "=" * 110)
    log("(b0) SYMMETRIES OF T: units, Galois, phi, and the Collatz form")
    log("=" * 110)
    res = {}
    W = coeff_box_points(4)                        # 9^4 = 6561 points
    for q in [11, 31, 61]:
        pr = P[q]; T, st = make_T(pr["r"], q)
        bad_u = sum(1 for z in W for u in UNITS if T(mul(u, z)) != mul(u, T(z)))
        # Galois: T_{tau p} = tau o T_p o tau^-1 ; T_{pbar} = conj o T_p o conj
        r_tau = rho_numerator(tau(pr["p"])); Ttau, _ = make_T(r_tau, q)
        r_bar = rho_numerator(conj(pr["p"])); Tbar, _ = make_T(r_bar, q)
        bad_tau = sum(1 for z in W if Ttau(tau(z)) != tau(T(z)))
        bad_bar = sum(1 for z in W if Tbar(conj(z)) != conj(T(z)))
        # associates of rho: T_{u^2 rho}? rho(u p) = u^-2 rho; the quotient map is the same: T_{u rho} = u o T_rho for u in mu_10
        bad_assoc = 0
        for u in UNITS[1:4]:
            Tu, _ = make_T(mul(u, pr["r"]), q)
            bad_assoc += sum(1 for z in W[:2000] if Tu(z) != mul(u, T(z)))
        # phi: equivariance fails
        bad_phi = sum(1 for z in W if T(mul(PHI, z)) != mul(PHI, T(z)))
        bad_phiinv = sum(1 for z in W if T(mul(PHIINV, z)) != mul(PHIINV, T(z)))
        res[q] = dict(unit_fail=bad_u, unit_tests=len(W) * 10, galois_tau_fail=bad_tau, galois_conj_fail=bad_bar, n=len(W),
                      assoc_fail=bad_assoc, phi_fail=bad_phi, phiinv_fail=bad_phiinv, ties=st["ties"])
        log("q=%-3d p=%s  T(uz)=uT(z): %d failures / %d;  T_{tau p} = tau T tau^-1: %d/%d fail;  T_{pbar} = conj T conj: %d/%d fail;"
            "  T_{u rho} = u T: %d fail;  T(phi z) != phi T(z): %d/%d (%.1f%%), phi^-1: %d/%d"
            % (q, fmt(pr["p"]), bad_u, len(W) * 10, bad_tau, len(W), bad_bar, len(W), bad_assoc, bad_phi, len(W), 100 * bad_phi / len(W), bad_phiinv, len(W)))
    log("  -> unit equivariance and Galois conjugacy hold exactly (isometries of the Minkowski metric preserving O);")
    log("     the four primes over q give conjugate maps: one map per rational prime q, up to conjugacy.")
    log("  -> phi is NOT a Minkowski isometry (scales sigma1 by phi, sigma2 by 1/phi): T is not phi-equivariant.")
    # what happens: conjugation by phi changes the rounding metric
    log("\n  conjugacy: phi^-1 T(phi z) = nearest point of O to rho z in the metric phi^2|x1|^2 + phi^-2|x2|^2 (substitution w = phi v).")
    log("  So phi^Z acts on the 1-parameter family of diagonal rounding metrics t|x1|^2 + |x2|^2 by t -> t phi^{4k};")
    log("  inequivalent digitised double rotations <-> t in R_+/phi^{4Z} (a circle of rounding conventions); T is t = 1.")
    # Collatz form: modulus p, mu = pbar, expansion pbar z + c(z), c(z) = Minkowski-smallest rep of -pbar z mod p, then /p
    log("\n  Collatz form (modulus p, mu = pbar): z -> pbar z + c(z) [nearest point of pO to pbar z, Minkowski], then /p.")
    log("  The field norm N(c) = |s1 c|^2 |s2 c|^2 is not a metric here (every unit phi^k has N = 1), so 'smallest representative'")
    log("  needs the Minkowski (trace) form; dividing by p turns it into rounding of rho z with weights |sigma_i p|^2.")
    random.seed(7); cres = {}
    for q in [11, 31]:
        pr = P[q]
        for label, pgen in [("p", pr["p"]), ("phi p", mul(PHI, pr["p"])), ("balanced", pr["pbal"])]:
            E = make_collatz_composite(pgen, q)
            w1, w2 = abs(s1(pgen)) ** 2, abs(s2(pgen)) ** 2
            r = rho_numerator(pgen); rho1, rho2 = s1(r) / q, s2(r) / q
            bad = 0; n = 0
            for _ in range(400):
                z = tuple(random.randint(-25, 25) for _ in range(4))
                if E["dv"](z): continue
                Y = mul(r, z); guess = tuple(int(round(v / q)) for v in Y)
                c, _ = brute_round(rho1 * s1(z), rho2 * s2(z), guess, 2, weights=(w1, w2))
                n += 1; bad += (c != E["E"](z))
            cres["%d %s" % (q, label)] = dict(n=n, bad=bad, w_ratio=w1 / w2, ties=E["ties"])
            log("   q=%-3d generator %-8s %-18s weight ratio |s1 p|^2/|s2 p|^2 = %8.4f : composite == weighted rounding on %d/%d; min-rep ties %d"
                % (q, label, fmt(pgen), w1 / w2, n - bad, n, E["ties"]))
        # conjugacy E_{phi p} = phi^-1 E_p phi on coprime points
        Ep = make_collatz_composite(pr["p"], q); Ephi = make_collatz_composite(mul(PHI, pr["p"]), q)
        bad = 0; n = 0
        for z in W:
            if Ep["dv"](z) or z == (0, 0, 0, 0): continue
            n += 1; lhs = Ephi["E"](z); rhs = mul(PHIINV, Ep["E"](mul(PHI, z)))
            bad += (lhs != rhs)
        cres["%d conj" % q] = dict(n=n, bad=bad)
        log("   q=%-3d E_{phi p}(z) == phi^-1 E_p(phi z): %d/%d coprime window points" % (q, n - bad, n))
        # T vs Collatz form with the balanced generator
        T, _ = make_T(pr["r"], q); Eb = make_collatz_composite(pr["pbal"], q)
        diff = sum(1 for z in W if not Eb["dv"](z) and Eb["E"](z) != T(z))
        cres["%d T_vs_bal" % q] = dict(diff=diff, n=len(W))
        log("   q=%-3d T (t = 1) vs balanced Collatz form (t = %.3f): differ on %d/%d window points" % (q, abs(s1(pr['pbal'])) ** 2 / abs(s2(pr['pbal'])) ** 2, diff, len(W)))
    out["symmetry"] = {str(k): v for k, v in res.items()}; out["collatz_form"] = cres

def make_collatz_composite(p, q):
    """Composite of the Collatz-form expansion and the forced division: E(z) = (pbar z + c(z))/p, c = Minkowski-smallest
    representative of -pbar z mod p (exact table over the q residues; ties counted)."""
    dv, div = divides_p(p, q)
    # residue map O -> F_q: zeta -> t with p | (zeta - t)
    t = None
    for cand in range(q):
        if (cand ** 4 + cand ** 3 + cand ** 2 + cand + 1) % q == 0 and dv((-cand, 1, 0, 0)): t = cand; break
    assert t is not None
    tp = [1, t, t * t % q, t * t * t % q]
    def res(z): return (z[0] * tp[0] + z[1] * tp[1] + z[2] * tp[2] + z[3] * tp[3]) % q
    table = {}; ties = 0
    B = 2
    while True:
        cand = sorted(((trnorm(c), c) for c in itertools.product(range(-B, B + 1), repeat=4)))
        table = {}; tiecount = Counter()
        # only trust entries with trnorm below the max trnorm guaranteed complete for this box
        # completeness radius: all elements with Minkowski norm <= rM lie in the box if 1.6 * rM < B  (|a_j| <= 1.6 max|s_i|)
        rM = B / 1.6
        lim = 2 * rM * rM            # trnorm = 2|.|_M^2 >= ... use the max-plane bound conservatively: |s_i| <= |.|_M
        for tn, c in cand:
            if tn > lim: break
            s = res(c)
            if s not in table: table[s] = (tn, c)
            elif table[s][0] == tn: tiecount[s] += 1
        if len(table) == q: break
        B += 1
    ties = sum(1 for s in tiecount)
    pbar = conj(p)
    def E(z):
        w = mul(pbar, z); c = table[(-res(w)) % q][1]
        return div(add(w, c))
    return dict(E=E, dv=dv, div=div, ties=ties, B=B)


def coset_minima(p, q, ts, B0=6):
    """For each residue class of O/pO and each metric weight ratio t (cost t|s1 c|^2 + |s2 c|^2), the minimising
    representative c (exact enumeration; completeness verified; ties counted).  Returns {t: (argmins dict, ties)}."""
    dv, _ = divides_p(p, q)
    tr = None
    for cand in range(q):
        if (cand ** 4 + cand ** 3 + cand ** 2 + cand + 1) % q == 0 and dv((-cand, 1, 0, 0)): tr = cand; break
    tp = np.array([1, tr, tr * tr % q, tr * tr * tr % q], dtype=np.int64)
    B = B0
    while True:
        A = box_points(B).astype(np.int64); e1, e2 = A @ PW1, A @ PW2
        res = (A @ tp) % q
        m1 = np.abs(e1) ** 2; m2 = np.abs(e2) ** 2
        outd = {}; complete = True
        for t in ts:
            cost = t * m1 + m2
            order = np.lexsort((np.arange(len(cost)), cost))
            arg = {}; best = {}; ties = 0
            for idx in order:
                r_ = int(res[idx]); c_ = float(cost[idx])
                if r_ not in arg: arg[r_] = tuple(int(v) for v in A[idx]); best[r_] = c_
                elif abs(c_ - best[r_]) < 1e-9: ties += 1
            if len(arg) < q: complete = False; break
            Cmax = max(best.values())
            bound = 0.8 * (math.sqrt(Cmax / t) + math.sqrt(Cmax))
            if bound >= B: complete = False; break
            outd[t] = (arg, ties)
        if complete: return outd, B
        B += 2

def part_b_collatz_identity(out, P, qs):
    log("\n-- exact identity test: T = Collatz form with generator phi^k p ?  (composite map on coprime z) --")
    log("   T(z) = (pbar z + c)/p with c minimising |s2 p|^2 |s1 c|^2 + |s1 p|^2 |s2 c|^2 over the coset of -pbar z mod p (metric ratio t_T = |s2 p|^2/|s1 p|^2);")
    log("   the Collatz form with generator phi^k p minimises the same coset under ratio t_k = phi^{4k}.  The maps coincide iff the q coset minima agree.")
    PHI_ = (1 + 5 ** 0.5) / 2
    res = {}
    for q in qs:
        pr = P[q]; p = pr["p"]
        tT = abs(s2(p)) ** 2 / abs(s1(p)) ** 2
        ks = list(range(-2, 3))
        ts = [tT] + [PHI_ ** (4 * k) for k in ks]
        mins, B = coset_minima(p, q, ts)
        argT, tiesT = mins[tT]
        diffs = {}
        for k, t in zip(ks, ts[1:]):
            argk, tiesk = mins[t]
            diffs[k] = sum(1 for r_ in range(q) if argk[r_] != argT[r_])
        kbest = min(ks, key=lambda k: abs(math.log(tT) - 4 * k * math.log(PHI_)))
        same = [k for k in ks if diffs[k] == 0]
        res[q] = dict(tT=tT, kbest=kbest, diffs=diffs, tiesT=tiesT, identical_for_k=same, B=B)
        log("   q=%-4d t_T = %7.4f  log_phi^4 t_T = %+.3f  classes differing from T for k = -2..2: %s   T == Collatz form for k in %s; ties %d"
            % (q, tT, math.log(tT) / (4 * math.log(PHI_)), [diffs[k] for k in ks], same, tiesT))
    nid = sum(1 for v in res.values() if v["identical_for_k"])
    log("   -> T is exactly a Collatz-form rule (some generator phi^k p) for %d of %d primes; the generator is the 'balanced' one where |s1|,|s2| of"
        " the modulus are closest." % (nid, len(qs)))
    out["collatz_identity"] = {str(k): v for k, v in res.items()}


def generators_by_norm(qmax, B=7):
    """one generator (smallest trace norm) for every prime q = 1 mod 5 up to qmax, from a single box enumeration."""
    A = box_points(B); e1, e2 = emb_np(A)
    nrm = np.rint((np.abs(e1) ** 2) * (np.abs(e2) ** 2)).astype(np.int64)
    tn = np.rint(np.abs(e1) ** 2 + np.abs(e2) ** 2).astype(np.int64)
    want = {q for q in range(11, qmax + 1) if q % 5 == 1 and is_prime(q)}
    idx = np.where(np.isin(nrm, list(want)))[0]
    idx = idx[np.lexsort((idx, tn[idx], nrm[idx]))]
    gens = {}
    for i in idx:
        q = int(nrm[i])
        if q in gens: continue
        g = tuple(int(v) for v in A[i])
        if fieldnorm(g) == q: gens[q] = g
    return gens, sorted(want - set(gens))

def part_b_eq1(out, P, qs_census, qmax_search=20000, cap=2_500_000):
    log("\n-- e_q = 1 classes: COMPLETE census (all z with T(z) = h z, not window-limited) --")
    log("   T(z) = hz  <=>  rho z - h z in the Voronoi cell  =>  |(s_i rho - s_i h) s_i z| <= covering radius = 1 (both planes);")
    log("   so the solutions lie in the polydisc |s_i z| <= 1/|s_i rho - s_i h|, enumerated exactly.")
    cen = {}; agg = Counter(); maxr = {}
    for q in qs_census:
        found, ties = eq1_exact_search(P[q], cap=cap)
        cen[q] = {k: {kk: vv for kk, vv in v.items() if kk != "cls"} for k, v in found.items()}
        line = []
        for name, f in found.items():
            if f.get("skipped"): line.append("%s:skip" % name); continue
            agg[(name, f["ord"])] += f["ncls"]
            if f["ncls"]: line.append("%s:%d(maxR %.1f)" % (name, f["ncls"], f["maxM"]))
            if f["ncls"] and f["ord"] in (5, 10):
                key = f["ord"]
                if key not in maxr or f["minr_best"] > maxr[key][0]: maxr[key] = (f["minr_best"], q, name, f["cls"][0])
        log("   q=%-4d %s%s" % (q, "  ".join(line) if line else "(none)", "  ties %d" % ties if ties else ""))
    # exact counting identity: if pbar - h p is a unit, {z : T(z) = hz} = O-points z with (rho - h) z in the Voronoi cell V;
    # (rho - h) O = (pbar - hp) p^-1 O = p^-1 O, and a fundamental domain of O contains exactly [p^-1 O : O] = q points of it.
    ident = Counter(); other = []
    for q in qs_census:
        for name, f in cen[q].items():
            if f.get("skipped"): continue
            if f["N_pbar_minus_hp"] == 1:
                ident["unit cases"] += 1; ident["#{z != 0: T z = h z} == q - 1"] += (f["nhits"] == q - 1)
            else:
                other.append((f["nhits"] + 1) / (q / f["N_pbar_minus_hp"]))
    log("   identity: N(pbar - h p) = 1  =>  exactly q - 1 nonzero solutions of T(z) = hz, i.e. (q - 1)/10 classes (h != 1) [index argument]:")
    log("      %s" % dict(ident))
    if other:
        log("      other units h (N(pbar - hp) = n > 1): (#solutions incl. 0)/(q/n): median %.3f, range [%.3f, %.3f], n = %d (volume heuristic, not exact)"
            % (float(np.median(other)), min(other), max(other), len(other)))
    out["eq1_identity"] = dict(ident=dict(ident), ratio_other=[float(np.median(other)), min(other), max(other), len(other)] if other else None)
    log("   totals by unit (classes): %s" % dict(agg))
    by_ord = Counter()
    for (name, o), v in agg.items(): by_ord[o] += v
    log("   totals by ord(h): %s  (ord 5: pentagon in one plane + pentagram in the other; ord 10: decagon + decagram {10/3}; ord 2: digon)" % dict(by_ord))
    out["eq1_census"] = dict(per_prime={str(k): v for k, v in cen.items()}, totals={"%s|%d" % k: v for k, v in agg.items()}, by_ord=dict(by_ord))
    # search further primes for large exact pentagrams/decagrams (gallery)
    gens, missing = generators_by_norm(qmax_search)
    log("\n   gallery search: generators found for %d primes q = 1 mod 5 <= %d (missing from the |a| <= 7 box: %d)" % (len(gens), qmax_search, len(missing)))
    cands = []
    for q, g in gens.items():
        r = rho_numerator(g); rho1, rho2 = s1(r) / q, s2(r) / q
        for rec in MU10[1:]:
            if rec[2] not in (5, 10): continue
            d1 = abs(rho1 - s1(rec[1])); d2 = abs(rho2 - s2(rec[1]))
            cands.append((max(d1, d2), q, rec[0], rec[2], d1, d2))
    cands.sort()
    best = {}
    for c in cands:
        if c[3] not in best: best[c[3]] = []
        if len(best[c[3]]) < 4 and all(c[1] != b[1] for b in best[c[3]]): best[c[3]].append(c)
    gallery = []
    for o in (5, 10):
        for (dm, q, name, _, d1, d2) in best[o]:
            pr = P.get(q) or dict(q=q, p=gens[q], r=rho_numerator(gens[q]))
            found, ties = eq1_exact_search(pr, cap=cap)
            f = found[name]
            if f.get("skipped") or not f["ncls"]:
                log("   q=%-6d h=%-5s |rho - h| = (%.4f, %.4f): %s" % (q, name, d1, d2, "skipped" if f.get("skipped") else "no class")); continue
            log("   q=%-6d h=%-5s |rho - h| = (%.4f, %.4f), bound radii (%.1f, %.1f): %d classes (N(pbar - hp) = %d, (q-1)/10 = %d), largest |z|_M = %.2f"
                % (q, name, d1, d2, f["R1"], f["R2"], f["ncls"], f["N_pbar_minus_hp"], (q - 1) // 10, f["maxM"]))
            gallery.append(dict(q=q, p=list(gens[q]), h=name, ord=o, d=[d1, d2], ncls=f["ncls"], cls=f["cls"][:3]))
    # add the largest ones from the census primes
    for o, (m, q, name, cl) in maxr.items():
        gallery.append(dict(q=q, p=list(P[q]["p"]), h=name, ord=o, ncls=None, cls=[cl], from_census=True))
    out["eq1_gallery"] = gallery
    return gallery

# =====================================================================================================
# (b) sweeps, classes, e_q = 1 census, simultaneous approximation, tongue model
# =====================================================================================================
def star_name(e, w):
    if e <= 2: return "{%d}" % e
    g = math.gcd(e, abs(w))
    return "{%d/%d}" % (e, abs(w)) if g == 1 else "{%d/%d}(compound x%d)" % (e, abs(w), g)

def run_prime(pr, windows, maxlen=400000):
    q = pr["q"]; T, st = make_T(pr["r"], q); dv, _ = divides_p(pr["p"], q)
    recs = {}
    for wname, starts in windows.items():
        t0 = time.time(); cyc, basin, nvis = sweep(T, starts, maxlen)
        cls = analyse_classes(cyc, basin, T, pr["a1"], pr["a2"], dv, kappas=pr["kappas"])
        recs[wname] = dict(ncyc=len(cyc), ncls=len(cls), und=basin.get("und", 0), visited=nvis, nstart=len(starts),
                           t=time.time() - t0, classes=cls)
    recs["ties"] = st["ties"]
    return recs

def eq1_exact_search(pr, cov=1.0, cap=3_000_000):
    """All z with T(z) = h z, h != 1.  Complete: T(z) = hz forces rho z - h z into the Voronoi cell, so
    |(sigma_i rho - sigma_i h) sigma_i z| <= covering radius (= 1 in Minkowski units, checked) in each plane."""
    q = pr["q"]; T, st = make_T(pr["r"], q); rho1, rho2 = s1(pr["r"]) / q, s2(pr["r"]) / q
    found = {}
    p = pr["p"]
    for rec in MU10:
        name, h, o = rec[0], rec[1], rec[2]
        nrm_ph = abs(fieldnorm(add(conj(p), neg(mul(h, p)))))
        d1 = abs(rho1 - s1(h)); d2 = abs(rho2 - s2(h))
        R1 = cov / d1 * 1.000001; R2 = cov / d2 * 1.000001
        vol = math.pi ** 2 * R1 ** 2 * R2 ** 2 / (math.sqrt(125) / 4)
        if vol > cap: found[name] = dict(ord=o, skipped=True, R1=R1, R2=R2, vol=vol, N_pbar_minus_hp=nrm_ph); continue
        B = int(math.ceil(0.8 * (R1 + R2))) + 1           # |a_j| <= (4/5)(|s1| + |s2|)
        rng = np.arange(-B, B + 1)
        pts = []
        for a0 in rng:
            A = np.array(np.meshgrid([a0], rng, rng, rng, indexing="ij")).reshape(4, -1).T
            e1, e2 = A @ PW1, A @ PW2
            keep = (np.abs(e1) <= R1) & (np.abs(e2) <= R2)
            pts.extend(tuple(int(v) for v in a) for a in A[keep])
        hits = [z for z in pts if z != (0, 0, 0, 0) and T(z) == mul(h, z)]
        classes = {}
        for z in hits:
            cyc = [z]; w = z
            for _ in range(o - 1): w = mul(h, w); cyc.append(w)
            key = unit_class(cyc)
            if key not in classes: classes[key] = cyc
        cl = sorted(classes.values(), key=lambda c: -min(abs(s1(c[0])), abs(s2(c[0]))))
        found[name] = dict(ord=o, R1=R1, R2=R2, vol=vol, npts=len(pts), nhits=len(hits), ncls=len(classes), N_pbar_minus_hp=nrm_ph,
                           pred_vol=q / nrm_ph,
                           cls=[[list(z) for z in c] for c in cl[:6]], minr_best=(min(abs(s1(cl[0][0])), abs(s2(cl[0][0]))) if cl else 0.0),
                           maxM=max((trnorm(c[0]) / 2) ** 0.5 for c in cl) if cl else 0.0)
    return found, st["ties"]

def tongue_model(a1, a2, kappas, R, E=3000, exclusion=True, nwin=None):
    """two-plane tongue model on a polydisc window of radius R: classes with quotient period e and holonomy G10^j,
    n_{e,j} = prod_i (1 - exp(-R^2 d_i^2/(e k^2)))/d_i^2 / (10 e),  d_i = 2 sin(pi ||e a_i - j g_i||)."""
    nwin = nwin or math.pi ** 2 * R ** 4 / (math.sqrt(125) / 4)
    used = 0.0; terms = {}
    for e in range(1, E + 1):
        tot = 0.0
        for j in range(10):
            f = 1.0
            for ai, gi, kappa in ((a1, j / 10, kappas[0]), (a2, 7 * j / 10, kappas[1])):
                d = 2 * math.sin(math.pi * torus_dist(e * ai - gi))
                x = R * R * d * d / (e * kappa * kappa)
                f *= (R * R / (e * kappa * kappa)) if x < 1e-12 else (1 - math.exp(-x)) / (d * d)
            tot += f / (10 * e)
        if exclusion:
            tot *= max(0.0, 1 - used); used = min(1.0, used + 10 * e * tot / nwin)
        terms[e] = tot
    return terms

def corr(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    return float(np.corrcoef(x, y)[0, 1])

def part_b(out, P, kappa, qs, R_pd=10.0, B_box=6):
    log("\n" + "=" * 110)
    log("(b) RESONANCE RULE T(z) = round(rho z), rho = pbar/p, on Z[zeta5]: sweeps")
    log("=" * 110)
    pd = polydisc_points(R_pd); box = coeff_box_points(B_box)
    log("windows: coefficient box |a_k| <= %d (%d points, task window)  and polydisc |s1|,|s2| <= %.0f (%d points; invariant under mu_10,"
        " Galois and complex conjugation; pi^2 R^4/covol = %.0f)" % (B_box, len(box), R_pd, len(pd), math.pi ** 2 * R_pd ** 4 / (math.sqrt(125) / 4)))
    windows = {"box": box, "pd": pd}
    log("\n%-5s %-16s %-7s %-7s %-7s %-7s | %-24s | %-24s | ties und" % ("q", "p", "a1", "a2", "10a1", "10a2", "box: ncyc ncls  t(s)", "polydisc: ncyc ncls t(s)"))
    allrec = {}
    for q in qs:
        pr = P[q]
        rr = run_prime(pr, windows)
        allrec[q] = rr
        log("%-5d %-16s %.4f  %.4f  %.4f  %.4f | %6d %5d %7.1f        | %6d %5d %7.1f        | %d %d/%d"
            % (q, fmt(pr["p"]), pr["a1"], pr["a2"], (10 * pr["a1"]) % 1, (10 * pr["a2"]) % 1,
               rr["box"]["ncyc"], rr["box"]["ncls"], rr["box"]["t"], rr["pd"]["ncyc"], rr["pd"]["ncls"], rr["pd"]["t"],
               rr["ties"], rr["box"]["und"], rr["pd"]["und"]))
    # ---------- structural checks ----------
    log("\n-- structural checks over all classes, per window --")
    allchk = {}
    hol = Counter(); eq1 = Counter(); eq1_types = Counter(); slips = []
    for wn in ("box", "pd"):
        chk = Counter(); n = 0
        for q, rr in allrec.items():
            for c in rr[wn]["classes"]:
                n += 1
                chk["holonomy in mu_10 found"] += c["eq"] is not None
                chk["e == e_q ord(h)"] += c["ok"]
                chk["ncyc per class == 10/ord(h)"] += (c["ordh"] is not None and c["ncyc"] == 10 // c["ordh"])
                chk["h == unit minimising mean |(rho^eq - h) z|_M"] += (c["hpred"] == c["h"])
                chk["w_geo1 == w_fit1"] += (c["e"] <= 1) or (c["wg1"] is not None and abs(c["wg1"] - c["w1"]) < 1e-6)
                chk["w_geo2 == w_fit2"] += (c["e"] <= 1) or (c["wg2"] is not None and abs(c["wg2"] - c["w2"]) < 1e-6)
                chk["w_geo1 == round(e a1')"] += (c["e"] <= 1) or (c["wg1"] is not None and abs(c["wg1"] - c["wp1"]) < 1e-6)
                chk["w_geo2 == round(e a2')"] += (c["e"] <= 1) or (c["wg2"] is not None and abs(c["wg2"] - c["wp2"]) < 1e-6)
                chk["both windings == round(e a_i')"] += (c["e"] <= 1) or (c["wg1"] is not None and c["wg2"] is not None and abs(c["wg1"] - c["wp1"]) < 1e-6 and abs(c["wg2"] - c["wp2"]) < 1e-6)
                chk["centre 0 (both planes) when h != 1"] += (c["h"] == "z^0") or (c["c1"] < 1e-9 and c["c2"] < 1e-9)
                chk["no p-divisible point on the cycle"] += (c["pdiv"] == 0)
                hol[c["ordh"]] += 1
                if c["e"] >= 2:
                    for i in (1, 2):
                        if c["slip%d" % i] is not None: slips.append((c["s%d" % i], abs(c["slip%d" % i]), c["e"], c["eq"] == 1))
                if c["eq"] == 1:
                    eq1[(c["h"], c["ordh"])] += 1
                    eq1_types[(c["ordh"], star_name(c["e"], c["w1"]), star_name(c["e"], c["w2"]))] += 1
        log("   window %s: %d classes" % (wn, n))
        for k, v in chk.items(): log("     %-48s %d / %d" % (k, v, n))
        allchk[wn] = dict(n=n, **chk)
    log("   (the box window is not unit-invariant, so some unit images of a cycle are not reached from it: ncyc < 10/ord(h) there)")
    log("   holonomy orders over classes (both windows): %s" % dict(sorted(hol.items(), key=lambda t: (t[0] is None, t[0] or 0))))
    sl = np.array([(x[0], x[1]) for x in slips])
    log("\n   winding law: w_i = e a_i' + slip_i exactly (slip = sum of kick-induced angle increments, turns); round(e a_i') holds iff |slip_i| < 1/2.")
    log("   |slip| vs drift statistic s_i = sqrt(e) kappa_i / r_i (per plane, all classes with e >= 2, both windows):")
    edges = [0, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 1e9]
    sbins = []
    for lo_, hi_ in zip(edges[:-1], edges[1:]):
        m = (sl[:, 0] >= lo_) & (sl[:, 0] < hi_)
        if m.sum() == 0: continue
        frac = float(np.mean(sl[m, 1] < 0.5)); med = float(np.median(sl[m, 1]))
        sbins.append(dict(lo=lo_, hi=hi_, n=int(m.sum()), frac_ok=frac, median_slip=med, rms_slip=float(np.sqrt(np.mean(sl[m, 1] ** 2)))))
        log("     s in [%4.1f, %4s): n %5d  |slip| < 1/2: %5.1f%%   median |slip| %.3f  rms %.3f" % (lo_, ("%.1f" % hi_) if hi_ < 1e8 else "inf", m.sum(), 100 * frac, med, sbins[-1]["rms_slip"]))
    cs = corr(np.log(sl[:, 0] + 1e-12), np.log(sl[:, 1] + 1e-6))
    log("     corr(log s, log |slip|) = %.3f" % cs)
    log("   e_q = 1 classes (exact regular polygons, {h^j z}): %s" % dict(eq1))
    log("   e_q = 1 star types (ord h, plane 1, plane 2): %s" % dict(eq1_types))
    mx = 0.0
    for q, rr in allrec.items():
        for wn in ("box", "pd"):
            for c in rr[wn]["classes"]:
                if c["eq"] == 1 and c["e"] >= 3: mx = max(mx, c["rms1"], c["rms2"])
    log("   max Fourier residual rms/r over e_q = 1 classes with e >= 3 (both planes): %.2e  (float round-off: exact regular polygons)" % mx)
    out["sweep_checks"] = dict(per_window=allchk, holonomy_orders={str(k): v for k, v in hol.items()}, slip_bins=sbins, corr_logs_logslip=cs,
                               eq1={"%s|%s" % k: v for k, v in eq1.items()}, eq1_types={"%s|%s|%s" % k: v for k, v in eq1_types.items()}, eq1_max_rms=mx)
    return allrec, pd

def part_b_analysis(out, P, allrec, kappa, R_pd):
    # ---------- simultaneous approximation ----------
    log("\n-- quotient periods vs simultaneous Diophantine approximation of (a1, a2) on R^2/L, L = Z^2 + Z(1/10, 7/10) --")
    log("   D_L(e) = min_j max_i ||e a_i - j g_i||  (g = (1/10, 7/10));  D_10(e) = max_i ||10 e a_i|| (the task's theta = 10 a mod 1)")
    log("   records = best simultaneous approximation denominators (record lows of D up to Emax = max(max e_q, 20000))")
    log("%-5s %5s %6s | %-9s %-5s %-6s | %-9s %-6s | %-12s | %s" % ("q", "#eq", "max", "rec_L", "mult", "base", "rec_10", "base", "hol sup/w", "records_L (first 12)"))
    SA = {}; tot = Counter()
    for q, rr in allrec.items():
        pr = P[q]; a1, a2 = pr["a1"], pr["a2"]
        eqs = sorted({c["eq"] for wn in ("box", "pd") for c in rr[wn]["classes"] if c["eq"]})
        emax = max(eqs + [1]); E = max(emax, 20000)
        recL = record_denoms(lambda e: quotient_dist(e, a1, a2)[0], E)
        rec10 = record_denoms(lambda e: max(torus_dist(10 * e * a1), torus_dist(10 * e * a2)), E)
        sL = set(recL); s10 = set(rec10)
        inL = sum(1 for e in eqs if e in sL); mulL = sum(1 for e in eqs if e not in sL and any(e % d == 0 and d > 1 for d in recL if d <= e))
        in10 = sum(1 for e in eqs if e in s10)
        baseL = sum(1 for d in recL if d <= emax) / emax; base10 = sum(1 for d in rec10 if d <= emax) / emax
        rsm = [d for d in recL if 1 < d <= emax]
        basemul = sum(1 for e in range(1, emax + 1) if e not in sL and any(e % d == 0 for d in rsm if d <= e)) / emax
        hp = Counter()
        for wn in ("box", "pd"):
            for c in rr[wn]["classes"]:
                if not c["eq"]: continue
                j_obs = UNIT_BY_NAME[c["h"]][5]
                d_sup, j_sup, _ = quotient_dist(c["eq"], a1, a2, "sup")
                best = None
                for j in range(10):
                    d1 = 2 * math.sin(math.pi * torus_dist(c["eq"] * a1 - j / 10)); d2 = 2 * math.sin(math.pi * torus_dist(c["eq"] * a2 - 7 * j / 10))
                    v = max(c["r1"] * d1, c["r2"] * d2)
                    if best is None or v < best[0]: best = (v, j)
                hp["sup"] += (j_sup == j_obs); hp["weighted"] += (best[1] == j_obs); hp["n"] += 1
        SA[q] = dict(eqs=eqs, recL=[d for d in recL if d <= max(emax, 200)], rec10=[d for d in rec10 if d <= max(emax, 200)], inL=inL, mulL=mulL, in10=in10,
                     baseL=baseL, base10=base10, basemul=basemul, hol_sup=hp["sup"], hol_w=hp["weighted"], hol_n=hp["n"])
        tot["eq"] += len(eqs); tot["inL"] += inL; tot["mulL"] += mulL; tot["in10"] += in10; tot["baseL"] += baseL * len(eqs); tot["base10"] += base10 * len(eqs)
        tot["basemul"] += basemul * len(eqs)
        tot["hs"] += hp["sup"]; tot["hw"] += hp["weighted"]; tot["hn"] += hp["n"]
        log("%-5d %5d %6d | %4d %3.0f%% %4d  %5.1f%% | %4d %3.0f%% %5.1f%% | %4d/%-4d %4d | %s"
            % (q, len(eqs), emax, inL, 100 * inL / max(len(eqs), 1), mulL, 100 * baseL, in10, 100 * in10 / max(len(eqs), 1), 100 * base10,
               hp["sup"], hp["n"], hp["weighted"], recL[:12]))
    log("   pooled: %d distinct quotient periods; %d (%.1f%%) are L-records (baseline %.1f%%), %d (%.1f%%) more are multiples of a record > 1 (baseline %.1f%%);"
        % (tot["eq"], tot["inL"], 100 * tot["inL"] / tot["eq"], 100 * tot["baseL"] / tot["eq"], tot["mulL"], 100 * tot["mulL"] / tot["eq"], 100 * tot["basemul"] / tot["eq"]))
    log("           %d (%.1f%%) are records of the task's D_10 (baseline %.1f%%)" % (tot["in10"], 100 * tot["in10"] / tot["eq"], 100 * tot["base10"] / tot["eq"]))
    log("   holonomy = unit nearest rho^{e_q}: sup-norm angle distance %d/%d, radius-weighted chord %d/%d" % (tot["hs"], tot["hn"], tot["hw"], tot["hn"]))
    out["simultaneous_approx"] = {str(k): v for k, v in SA.items()}
    out["simultaneous_approx_pooled"] = dict(tot)
    # ---------- tongue model ----------
    log("\n-- two-plane tongue model vs observed class counts (polydisc window R = %.0f, kappa = %.4f) --" % (R_pd, kappa))
    log("   n_{e,j} = prod_i (1 - exp(-R^2 d_i^2/(e kappa^2)))/d_i^2 / (10 e), d_i = 2 sin(pi ||e a_i - j g_i||), summed over j and e <= 3000;")
    log("   exclusion: periods filled in increasing order, each class uses 10 e window points (pool pi^2 R^4/covol).")
    rows = []
    for q, rr in allrec.items():
        pr = P[q]
        plain = sum(tongue_model(pr["a1"], pr["a2"], pr["kappas"], R_pd, exclusion=False).values())
        exc_terms = tongue_model(pr["a1"], pr["a2"], pr["kappas"], R_pd, exclusion=True); exc = sum(exc_terms.values())
        iso_terms = tongue_model(pr["a1"], pr["a2"], (kappa, kappa), R_pd, exclusion=True); iso = sum(iso_terms.values())
        obs = rr["pd"]["ncls"]
        prox = 0.0
        for e in range(1, 31):
            s = 0.0
            for j in range(10):
                d1 = 2 * math.sin(math.pi * torus_dist(e * pr["a1"] - j / 10)); d2 = 2 * math.sin(math.pi * torus_dist(e * pr["a2"] - 7 * j / 10))
                s += 1 / (10 * e * max(d1, 1e-9) ** 2 * max(d2, 1e-9) ** 2)
            prox = max(prox, s)
        obs_e = Counter(c["eq"] for c in rr["pd"]["classes"])
        top = obs_e.most_common(3)
        rows.append((q, obs, plain, exc, prox, top, {e: exc_terms.get(e, 0.0) for e, _ in top}, iso))
    log("   kappa_i per prime = exact rms kick over a complete residue system mod p (q residues); 'iso' uses the pooled kappa in both planes")
    log("%-5s %6s %9s %9s %9s %9s | top observed e_q (obs : model_exc)" % ("q", "obs", "plain", "exclusion", "iso_exc", "prox"))
    for q, obs, plain, exc, prox, top, mt, iso in rows:
        log("%-5d %6d %9.1f %9.1f %9.1f %9.2f | %s" % (q, obs, plain, exc, iso, prox, ", ".join("e=%d %d:%.1f" % (e, n, mt[e]) for e, n in top)))
    log("   strongly under-predicted single periods (obs >= 10 classes and obs/model > 3):")
    anom = []
    for q, rr in allrec.items():
        pr = P[q]; terms = tongue_model(pr["a1"], pr["a2"], pr["kappas"], R_pd, exclusion=True)
        for e, n_ in Counter(c["eq"] for c in rr["pd"]["classes"]).items():
            if n_ >= 10 and n_ > 3 * terms.get(e, 0.0):
                d, j, dd = quotient_dist(e, pr["a1"], pr["a2"])
                hol = Counter(c["h"] for c in rr["pd"]["classes"] if c["eq"] == e).most_common(2)
                anom.append(dict(q=q, e=e, obs=n_, model=terms.get(e, 0.0), e_a=[(e * pr["a1"]) % 1, (e * pr["a2"]) % 1], nearest_unit=MU10[j][0], dist=dd, hol=hol))
                log("      q=%-4d e_q=%-3d obs %3d  model %6.1f  (x%.1f)   e*(a1,a2) mod 1 = (%.3f, %.3f), nearest unit %s at (%.3f, %.3f); observed holonomies %s"
                    % (q, e, n_, terms.get(e, 0.0), n_ / max(terms.get(e, 0.0), 1e-9), (e * pr["a1"]) % 1, (e * pr["a2"]) % 1, MU10[j][0], dd[0], dd[1], hol))
    out["tongue_anomalies"] = anom
    lo = np.log([r[1] for r in rows]); lp = np.log([r[2] for r in rows]); le = np.log([r[3] for r in rows]); lx = np.log([r[4] for r in rows]); li = np.log([r[7] for r in rows])
    ratio = sorted(r[1] / r[3] for r in rows)
    nr = len(rows)
    slope = float(np.polyfit(le, lo, 1)[0])
    log("   corr(log obs, log model): plain %.3f, exclusion %.3f (R^2 %.3f, slope %.2f), iso-kappa exclusion %.3f, naive proxy %.3f; median obs/model(exc) %.2f [%.2f-%.2f]; n = %d"
        % (corr(lo, lp), corr(lo, le), corr(lo, le) ** 2, slope, corr(lo, li), corr(lo, lx), ratio[nr // 2], ratio[nr // 4], ratio[3 * nr // 4], nr))
    out["tongue"] = dict(rows=[dict(q=r[0], obs=r[1], plain=r[2], exc=r[3], iso=r[7], prox=r[4], top=r[5]) for r in rows],
                         corr_plain=corr(lo, lp), corr_exc=corr(lo, le), corr_iso=corr(lo, li), corr_prox=corr(lo, lx), slope=slope,
                         median_ratio=ratio[nr // 2], quartiles=[ratio[nr // 4], ratio[3 * nr // 4]], kappa=kappa, R=R_pd)
    return rows

# =====================================================================================================
# (c) period-5 cycles of the square / hex resonance maps vs the exact pentagrams of Z[zeta5]
# =====================================================================================================
SQRT3 = math.sqrt(3.0)

def gi_round_iter(m, q, a, b):
    """z -> round((m/q) z) on Z[i] (m = u pbar^2 a Gaussian integer); q odd => no ties."""
    re = m[0] * a - m[1] * b; im = m[0] * b + m[1] * a
    return (2 * re + q) // (2 * q), (2 * im + q) // (2 * q)

def eis_round_iter(m, q, a, b):
    """z = a + b w -> nearest point of Z[w] to (m/q) z; returns (a', b', tie mask)."""
    X = m[0] * a - m[1] * b; Y = m[0] * b + m[1] * a - m[1] * b
    fa = X // q; fb = Y // q
    best = None; ba = bb = None; tie = np.zeros(a.shape, bool)
    for da in (0, 1):
        for db in (0, 1):
            x = q * (fa + da) - X; y = q * (fb + db) - Y
            nn = x * x - x * y + y * y
            if best is None:
                best = nn.copy(); ba = fa + da; bb = fb + db
            else:
                lt = nn < best; eq_ = nn == best
                tie = (tie & ~lt) | eq_
                best = np.where(lt, nn, best); ba = np.where(lt, fa + da, ba); bb = np.where(lt, fb + db, bb)
    return ba, bb, tie

def eis_mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)

def eis_c(a, b): return complex(a - b / 2, b * SQRT3 / 2)

def five_cycles(lattice, m, q, R, chunk=2_000_000):
    """all 5-cycles (minimal period 5) of z -> round((m/q) z) with a vertex in the disc |z| <= R (exact)."""
    if lattice == "Zi":
        rng = np.arange(-R, R + 1, dtype=np.int64)
    else:
        rng = np.arange(-int(1.2 * R) - 1, int(1.2 * R) + 2, dtype=np.int64)
    A, B = np.meshgrid(rng, rng, indexing="ij"); A = A.ravel(); B = B.ravel()
    if lattice == "Zi":
        keep = A * A + B * B <= R * R
    else:
        keep = A * A - A * B + B * B <= R * R
    A = A[keep]; B = B[keep]
    cyc = {}; ties_on = 0
    for s0 in range(0, len(A), chunk):
        a0 = A[s0:s0 + chunk]; b0 = B[s0:s0 + chunk]
        seq = [(a0, b0)]; tie_any = np.zeros(a0.shape, bool)
        a, b = a0, b0
        for _ in range(5):
            if lattice == "Zi": a, b = gi_round_iter(m, q, a, b)
            else:
                a, b, t = eis_round_iter(m, q, a, b); tie_any |= t
            seq.append((a, b))
        ok = (seq[5][0] == a0) & (seq[5][1] == b0) & ~((seq[1][0] == a0) & (seq[1][1] == b0)) & ~((a0 == 0) & (b0 == 0))
        for i in np.where(ok)[0]:
            pts = [(int(seq[j][0][i]), int(seq[j][1][i])) for j in range(5)]
            if len(set(pts)) < 5: continue
            key = min(pts)
            k = pts.index(key); pts = pts[k:] + pts[:k]
            if key not in cyc: cyc[key] = pts; ties_on += int(tie_any[i])
    return list(cyc.values()), ties_on

def pentagon_geometry(lattice, pts):
    zs = np.array([complex(*p) if lattice == "Zi" else eis_c(*p) for p in pts])
    f = pg.fourier_fit(zs)
    fit = f["fit"]; maxdev = float(np.max(np.abs(zs - fit))) / f["radius"]
    return dict(w=f["w"], r=f["radius"], rms_over_r=f["rms_over_r"], maxdev_over_r=maxdev, center=abs(f["center"]))

def eisenstein_primes(qmax):
    """one generator a + b w (0 <= b <= a, the first found; one per conjugate pair) for every prime q = 1 mod 3 <= qmax."""
    lim = int(math.sqrt(4 * qmax / 3)) + 2
    out = {}
    for a in range(1, lim + 1):
        for b in range(0, a + 1):
            n = a * a - a * b + b * b
            if n > qmax or n % 3 != 1 or n in out: continue
            if not is_prime(n): continue
            ang = cmath.phase(eis_c(a, b))
            # bring to (0, 60) by the six units then pick the conjugate in (0, 30)
            out[n] = (a, b)
    return out

def assoc_for_five(theta, nunits):
    """associate shift m (rotation theta + m/nunits) making 5*(theta + m/n) nearest an integer; returns (m, n5 star index, ||5 theta'||)."""
    best = None
    for mm in range(nunits):
        t = theta + mm / nunits
        d = torus_dist(5 * t)
        if best is None or d < best[2]: best = (mm, int(round(5 * t)) % 5, d)
    return best

def gauss_rot(u, z):
    return (u[0] * z[0] - u[1] * z[1], u[0] * z[1] + u[1] * z[0])

def eis_unit_img(k, z, cj):
    if cj: z = (z[0] - z[1], -z[1])
    u = (1, 0)
    for _ in range(k): u = eis_mul(u, (1, 1))
    return eis_mul(u, z)

def part_c(out, Rcap=1400, qmax_sq=4_000_000, qmax_hex=1_000_000, nsel=10):
    log("\n" + "=" * 110)
    log("(c) SQUARE / HEX LATTICES: period-5 cycles of z -> round(u rho z) as pentagon / pentagram approximants")
    log("=" * 110)
    log("For a prime p (Z[i]: N = q = 1 mod 4; Z[w]: q = 1 mod 3), rho = pbar/p rotates by theta = -2 arg(p)/2pi.  The quotient rotation")
    log("number (theta4 = {4 theta}, theta6 = {6 theta}) near k/5 means ONE associate u rho (u a unit) has 5 theta'' near an integer n:")
    log("its 5-cycles (h = 1) are lattice pentagons {5/1} (n = +-1) or pentagrams {5/2} (n = +-2).  Rigorous search radius: a 5-cycle")
    log("needs |((u rho)^5 - 1) z| = |sum of 5 rotated kicks| <= 5 k_max (k_max = 1/sqrt2 square, 1/sqrt3 hex), so |z| <= 5 k_max/delta5,")
    log("delta5 = |(u rho)^5 - 1|; every z in that disc is tested exactly (complete).  Defect = Fourier rms residual / radius of the best-fit")
    log("regular {5/n} (polygeom.fourier_fit); max vertex deviation / radius also reported.")
    import gauss  # noqa  (read-only import from scripts/gaussian_rules)
    res = {"Zi": [], "Zw": []}
    # ---------- Z[i] ----------
    d = np.load(os.path.join(NOBLE, "..", "gaussian_rules", "gauss_prime_angles_4000000.npz"))
    Pq, A_, B_ = d["P"], d["A"], d["B"]
    theta = (-2 * np.arctan2(B_, A_) / TAU2PI) % 1.0                 # rho = pbar/p
    best_m = np.zeros(len(Pq), int); d5 = np.full(len(Pq), 9.0); nst = np.zeros(len(Pq), int)
    for mm in range(4):
        t = (theta + mm / 4) % 1.0; dd = np.abs(5 * t - np.round(5 * t))
        better = dd < d5; d5 = np.where(better, dd, d5); best_m = np.where(better, mm, best_m); nst = np.where(better, np.round(5 * t).astype(int) % 5, nst)
    kmax = {"Zi": 1 / math.sqrt(2), "Zw": 1 / math.sqrt(3)}
    def select(qarr, d5arr, nstarr, kind):
        sel = []
        for star in ("pentagon", "pentagram"):
            mask = np.isin(nstarr, [1, 4]) if star == "pentagon" else np.isin(nstarr, [2, 3])
            idx = np.where(mask)[0]
            # record approximants in order of q, subject to the complete-search cap
            rec = []; bestd = 1.0
            for i in idx[np.argsort(qarr[idx])]:
                dl = 2 * math.sin(math.pi * d5arr[i])
                if dl < bestd and 5 * kmax[kind] / dl <= Rcap: bestd = dl; rec.append(int(i))
            sel += [(int(i), star) for i in rec[-nsel:]]
            # plus the smallest primes with ||5 theta''|| < 0.05 (a broad sample)
            small = [int(i) for i in idx[np.argsort(qarr[idx])] if d5arr[i] < 0.05][:6]
            sel += [(i, star) for i in small if i not in rec[-nsel:]]
        return sel
    selZi = select(Pq, d5, nst, "Zi")
    log("\n-- Z[i]: %d primes selected (record approximants of 1/5 and 2/5 rotation up to q = %d with complete-search radius <= %d, + small primes) --"
        % (len(selZi), int(Pq.max()), Rcap))
    log("%-8s %-12s %-3s %-9s %-9s %-7s | %5s %8s %10s %10s  %s" % ("q", "p", "u", "star", "delta5", "R5", "n5cyc", "r_best", "rms/r best", "maxdev/r", "kappa sqrt5/r_best"))
    for i, star in selZi:
        q = int(Pq[i]); p = (int(A_[i]), int(B_[i])); mm = int(best_m[i]); u = gauss.UNITS[mm]
        pb2 = gauss.mul(gauss.conj(p), gauss.conj(p)); m = gauss.mul(u, pb2)
        dl = 2 * math.sin(math.pi * d5[i]); R5 = int(math.ceil(5 * kmax["Zi"] / dl)) + 1
        cycs, _ = five_cycles("Zi", m, q, min(R5, Rcap))
        geo = [pentagon_geometry("Zi", c) for c in cycs]
        geo_ok = [g for g in geo if g["r"] > 0]
        bestg = min(geo_ok, key=lambda g: g["rms_over_r"]) if geo_ok else None
        rec = dict(q=q, p=list(p), u=gauss.UNIT_NAME[u], star=star, nstar=int(nst[i]), d5=float(d5[i]), delta5=dl, R5=R5, complete=R5 <= Rcap,
                   n5=len(cycs), best=(dict(bestg, pts=cycs[geo.index(bestg)]) if bestg else None),
                   summary=(dict(n=len(geo_ok), rms_min=min(g["rms_over_r"] for g in geo_ok), rms_med=float(np.median([g["rms_over_r"] for g in geo_ok])),
                                 r_max=max(g["r"] for g in geo_ok), w=sorted(set(g["w"] for g in geo_ok))) if geo_ok else None))
        res["Zi"].append(rec)
        if bestg:
            log("%-8d %-12s %-3s %-9s %-9.5f %-7d | %5d %8.2f %10.5f %10.5f  %.5f  (w = %+d)" % (q, gauss.fmt(p), gauss.UNIT_NAME[u], star, dl, R5, len(cycs),
                bestg["r"], bestg["rms_over_r"], bestg["maxdev_over_r"], math.sqrt(1 / 6) * math.sqrt(5) / bestg["r"], bestg["w"]))
        else:
            log("%-8d %-12s %-3s %-9s %-9.5f %-7d | %5d   (no 5-cycle)" % (q, gauss.fmt(p), gauss.UNIT_NAME[u], star, dl, R5, len(cycs)))
    # cross-check one small prime against gauss.sweep_cycles (full Collatz-form rule, mu = u pbar)
    cross = None
    for rec in res["Zi"]:
        if rec["n5"] and rec["R5"] <= 60:
            q = rec["q"]; p = tuple(rec["p"]); u = [x for x in gauss.UNITS if gauss.UNIT_NAME[x] == rec["u"]][0]
            M = gauss.Modulus("p", [gauss.Prime("p", p)]); mu = gauss.mul(u, gauss.conj(p))
            cyc_s, _ = gauss.sweep_cycles(M, mu, R=rec["R5"], maxlen=60000)
            five_s = {min(tuple(z) for z in c["cyc"] if M.coprime(z)) for c in cyc_s if c["e"] == 5}
            m = gauss.mul(u, gauss.mul(gauss.conj(p), gauss.conj(p)))
            mine = {min(c) for c in five_cycles("Zi", m, q, rec["R5"])[0] if max(abs(complex(*z)) for z in c) <= rec["R5"]}
            within = {k for k in five_s}
            cross = dict(q=q, sweep_e5=len(five_s), vectorised=len(mine), common=len(five_s & mine))
            log("   cross-check q=%d: gauss.sweep_cycles (Collatz form, mu = u pbar, window R=%d) e = 5 cycles: %d; vectorised round(u rho z) search: %d; common: %d"
                % (q, rec["R5"], len(five_s), len(mine), len(five_s & mine)))
            break
    # ---------- Z[w] ----------
    ep = eisenstein_primes(qmax_hex)
    qs_h = np.array(sorted(ep)); AB = np.array([ep[q] for q in qs_h])
    zc = AB[:, 0] - AB[:, 1] / 2 + 1j * AB[:, 1] * SQRT3 / 2
    th = (-2 * np.angle(zc) / TAU2PI) % 1.0
    best_mh = np.zeros(len(qs_h), int); d5h = np.full(len(qs_h), 9.0); nsth = np.zeros(len(qs_h), int)
    for mm in range(6):
        t = (th + mm / 6) % 1.0; dd = np.abs(5 * t - np.round(5 * t))
        better = dd < d5h; d5h = np.where(better, dd, d5h); best_mh = np.where(better, mm, best_mh); nsth = np.where(better, np.round(5 * t).astype(int) % 5, nsth)
    # conjugates: pbar gives theta -> -theta (mirror); include them so both chiralities of each prime ideal pair are available
    selZw = select(qs_h, d5h, nsth, "Zw")
    # hex units as rotations by m/6: unit = (-w2)^m with -w2 = 1 + w = e^{i pi/3}
    U6 = [(1, 0)]
    for _ in range(5): U6.append(eis_mul(U6[-1], (1, 1)))
    log("\n-- Z[w]: %d primes q = 1 mod 3 <= %d (one generator per conjugate pair), %d selected --" % (len(qs_h), qmax_hex, len(selZw)))
    log("%-8s %-10s %-3s %-9s %-9s %-7s | %5s %8s %10s %10s  %s" % ("q", "p=a+bw", "m", "star", "delta5", "R5", "n5cyc", "r_best", "rms/r best", "maxdev/r", "ties"))
    for i, star in selZw:
        q = int(qs_h[i]); a, b = (int(v) for v in AB[i]); mm = int(best_mh[i]); u = U6[mm]
        pbar = (a - b, -b)                                  # conj(a + b w) = a + b w^2 = (a - b) - b w
        m = eis_mul(u, eis_mul(pbar, pbar))
        assert abs(eis_c(*m) / q - cmath.exp(2j * math.pi * (th[i] + mm / 6))) < 1e-9
        dl = 2 * math.sin(math.pi * d5h[i]); R5 = int(math.ceil(5 * kmax["Zw"] / dl)) + 1
        cycs, ties = five_cycles("Zw", m, q, min(R5, Rcap))
        geo = [pentagon_geometry("Zw", c) for c in cycs]
        geo_ok = [g for g in geo if g["r"] > 0]
        bestg = min(geo_ok, key=lambda g: g["rms_over_r"]) if geo_ok else None
        rec = dict(q=q, p=[a, b], m=mm, star=star, nstar=int(nsth[i]), d5=float(d5h[i]), delta5=dl, R5=R5, complete=R5 <= Rcap, n5=len(cycs), ties=ties,
                   best=(dict(bestg, pts=cycs[geo.index(bestg)]) if bestg else None),
                   summary=(dict(n=len(geo_ok), rms_min=min(g["rms_over_r"] for g in geo_ok), rms_med=float(np.median([g["rms_over_r"] for g in geo_ok])),
                                 r_max=max(g["r"] for g in geo_ok), w=sorted(set(g["w"] for g in geo_ok))) if geo_ok else None))
        res["Zw"].append(rec)
        if bestg:
            log("%-8d %-10s %-3d %-9s %-9.5f %-7d | %5d %8.2f %10.5f %10.5f  %d" % (q, "%d%+dw" % (a, b), mm, star, dl, R5, len(cycs), bestg["r"], bestg["rms_over_r"], bestg["maxdev_over_r"], ties))
        else:
            log("%-8d %-10s %-3d %-9s %-9.5f %-7d | %5d   (no 5-cycle)" % (q, "%d%+dw" % (a, b), mm, star, dl, R5, len(cycs)))
    # ---------- the same lattice pentagon is the best 5-cycle of several primes ----------
    for kind, units in (("Zi", [(1, 0), (0, 1), (-1, 0), (0, -1)]), ("Zw", None)):
        groups = defaultdict(list)
        for rec in res[kind]:
            if not rec["best"]: continue
            pts = [tuple(p) for p in rec["best"]["pts"]]
            if kind == "Zi":
                imgs = [frozenset(gauss_rot(u, z) for z in pts) for u in units] + [frozenset(gauss_rot(u, (z[0], -z[1])) for z in pts) for u in units]
            else:
                imgs = [frozenset(eis_unit_img(k, z, cj) for z in pts) for k in range(6) for cj in (False, True)]
            groups[min(tuple(sorted(x)) for x in imgs)].append(rec["q"])
        shared = [v for v in groups.values() if len(v) > 1]
        log("   %s: %d selected primes have a best 5-cycle; %d distinct vertex sets up to the lattice point group; shared by several primes: %s"
            % (kind, sum(len(v) for v in groups.values()), len(groups), shared))
        out.setdefault("square_hex_shared", {})[kind] = shared
    log("   -> a lattice 5-cycle is a cycle for every rotation in an open angle interval (its own tongue): the best approximants are lattice")
    log("      pentagons, and nearby primes inherit the same one.")
    # ---------- ladder statistics ----------
    log("\n-- approximant ladder: best defect vs angle error --")
    lad = {}
    for kind in ("Zi", "Zw"):
        xs = []; ys = []; rs = []
        for rec in res[kind]:
            if rec["best"] and rec["complete"]:
                xs.append(rec["delta5"]); ys.append(rec["best"]["rms_over_r"]); rs.append(rec["best"]["r"])
        if len(xs) >= 3:
            sl, ic = np.polyfit(np.log(xs), np.log(ys), 1); slr, icr = np.polyfit(np.log(xs), np.log(rs), 1)
            lad[kind] = dict(n=len(xs), slope_defect=float(sl), icpt=float(ic), slope_rbest=float(slr), min_defect=min(ys), ratio_median=float(np.median(np.array(ys) / np.array(xs))))
            log("   %s: n = %d primes; log(best rms/r) = %.3f + %.3f log delta5;  log r_best = %.3f + %.3f log delta5;  median (best rms/r)/delta5 = %.3f;"
                " smallest defect %.2e" % (kind, len(xs), ic, sl, icr, slr, lad[kind]["ratio_median"], min(ys)))
    log("   Z[zeta5]: the e_q = 1 cycles are EXACT regular pentagons/pentagrams (defect 0 up to float round-off, see (b)) -- no ladder needed;")
    log("   their size, not their shape, is what the rotation's distance to zeta^k controls (bound radii 1/|s_i rho - s_i h|).")
    # the CF ladder of tan 36 deg (all Gaussian integers, not only primes) -- where the 'approximants' come from on Z[i]
    t36 = math.tan(math.pi / 5)
    a_cf = []; x = t36
    for _ in range(10):
        a_ = math.floor(x); a_cf.append(a_); x = 1 / (x - a_) if x - a_ > 1e-12 else 1e12
    log("   on Z[i] the pentagon rotation -72 deg = -2 arg(a + bi) needs b/a ~ tan 36 deg = sqrt(5 - 2 sqrt5) = %.6f (degree 4, CF %s):" % (t36, a_cf[:9]))
    h0, h1, k0, k1 = 1, a_cf[0], 0, 1; conv = []
    for a_ in a_cf[1:8]:
        h0, h1 = h1, a_ * h1 + h0; k0, k1 = k1, a_ * k1 + k0; conv.append((h1, k1))
    log("   convergents b/a: %s  -- not Fibonacci ratios; the golden ladder appears only where phi is in the arithmetic (Z[zeta5], LHV/AH)." % conv)
    out["square_hex"] = dict(res=res, ladder=lad, cross_check=cross, tan36_cf=a_cf, tan36_conv=conv)
    return res

# =====================================================================================================
# (d) prior art reproduced: LHV / KLV / ABPS discretised rotation and the Akiyama-Harriss omega^2 self-induction
# =====================================================================================================
SQ5 = math.sqrt(5.0)
OMEGA = (1 + SQ5) / 2

def _sign_qw(c, d):
    """exact sign of c + d*omega (integers), omega = (1 + sqrt5)/2:  sign of (2c + d) + d sqrt5."""
    u = 2 * c + d
    if u >= 0 and d >= 0: return 0 if (u == 0 and d == 0) else 1
    if u <= 0 and d <= 0: return -1
    # opposite signs: compare u^2 with 5 d^2
    if u > 0: return 1 if u * u > 5 * d * d else -1
    return 1 if 5 * d * d > u * u else -1

def _floor_qw(a, b, M):
    """exact floor((a + b omega)/M), integers, M > 0."""
    n = math.floor((a + b * OMEGA) / M)
    while _sign_qw(a - n * M, b) < 0: n -= 1
    while _sign_qw(a - (n + 1) * M, b) >= 0: n += 1
    return n

class AHMap:
    """Akiyama-Harriss piecewise isometry on the lozenge L = [0,1) + (-zeta^-1)[0,1), written in the coordinates x = s - t zeta^-1:
    T(s, t) = (t, {t/omega - s}).  (Their T(x) = x/zeta if Im(x/zeta) >= 0 else (x - 1)/zeta; zeta^-2 = zeta^-1/omega - 1 turns
    multiplication by zeta^-1 into (s, t) -> (t, t/omega - s).)  Points: s, t in (1/M) Z[omega], stored as integer pairs (a, b) = M (a/M + b/M omega)."""
    def __init__(self, M): self.M = M
    def frac(self, a, b):
        n = _floor_qw(a, b, self.M); return (a - n * self.M, b)
    def T(self, x):
        (sa, sb), (ta, tb) = x
        # t/omega = t (omega - 1): (a + b w)(w - 1) = (b - a) + a w
        ua, ub = (tb - ta) - sa, ta - sb
        return ((ta, tb), self.frac(ua, ub))
    def scale_down(self, x):           # multiply by omega^-2 = 2 - omega: (a + b w)(2 - w) = (2a - b) + (b - a) w
        return tuple(((2 * a - b), (b - a)) for a, b in x)
    def scale_up(self, x):             # multiply by omega^2 = omega + 1: (a + b w)(w + 1) = (a + b) + (a + 2b) w
        return tuple(((a + b), (a + 2 * b)) for a, b in x)
    def in_Lprime(self, x):            # both coordinates in [0, omega^-2) = [0, 2 - omega)
        M = self.M
        for a, b in x:
            if _sign_qw(a, b) < 0 or _sign_qw(2 * M - a, -M - b) <= 0: return False
        return True
    def in_L(self, x):
        M = self.M
        return all(_sign_qw(a, b) >= 0 and _sign_qw(M - a, -b) > 0 for a, b in x)
    def period(self, x, cap=2_000_000):
        y = self.T(x); n = 1
        while y != x:
            y = self.T(y); n += 1
            if n > cap: return None
        return n
    def first_return(self, y, cap=100):
        z = self.T(y); m = 1
        while not self.in_Lprime(z):
            z = self.T(z); m += 1
            if m > cap: return None, None
        return z, m

def floor_lambda(x, s, t):
    """exact floor(lambda x) for lambda = (s sqrt5 + t)/2, s, t in {-1, +1}, x integer (numpy int64 arrays ok)."""
    ax = np.abs(x)
    m0 = np.floor(SQ5 * ax).astype(np.int64)
    # correct m0 = floor(sqrt(5) |x|) exactly: m0^2 <= 5 x^2 < (m0 + 1)^2
    m0 = np.where(m0 * m0 > 5 * ax * ax, m0 - 1, m0); m0 = np.where((m0 + 1) * (m0 + 1) <= 5 * ax * ax, m0 + 1, m0)
    sx = np.sign(x) * s                                     # sign of s sqrt5 x
    m = np.where(sx > 0, m0, np.where(sx < 0, -m0 - 1, 0))  # floor(s sqrt5 x) (irrational unless x = 0)
    return np.floor_divide(m + t * x, 2)

LAMBDAS = {"1/5": (1, -1), "2/5": (-1, -1), "3/10": (-1, 1), "1/10": (1, 1)}   # lambda = 2 cos(2 pi nu) = (s sqrt5 + t)/2

def F_iter(x, y, st):
    s, t = st
    return floor_lambda(x, s, t) - y, x

def part_d(out, B=40, Bbig=300):
    log("\n" + "=" * 110)
    log("(d) PRIOR ART REPRODUCED: F(x, y) = (floor(lam x) - y, x), lam = 2 cos(2 pi nu) golden (LHV 1997, KLV 2002, ABPS 2008),")
    log("    and the Akiyama-Harriss (DCDS 33 (2013) 4375, arXiv 1102.4310) piecewise isometry with omega^2 self-induction")
    log("=" * 110)
    res = {}
    # ---- 1. integer maps: all orbits in a box periodic? periods ----
    rng = np.arange(-B, B + 1, dtype=np.int64)
    X0, Y0 = [v.ravel() for v in np.meshgrid(rng, rng, indexing="ij")]
    for nu, st in LAMBDAS.items():
        lam = (st[0] * SQ5 + st[1]) / 2
        # exactness check of floor_lambda against high-precision floats on a sample
        xs = np.arange(-5000, 5001, dtype=np.int64)
        fl = floor_lambda(xs, *st); ref = np.floor(lam * xs.astype(float))
        mism = int(np.sum(fl != ref))
        per = np.zeros(len(X0), dtype=np.int64)
        x, y = X0.copy(), Y0.copy(); alive = np.ones(len(X0), bool); n = 0
        while alive.any() and n < 200000:
            x, y = F_iter(x, y, st); n += 1
            back = alive & (x == X0) & (y == Y0)
            per[back] = n; alive &= ~back
        H = Counter(per.tolist())
        res[nu] = dict(lam=lam, floor_mismatch_vs_float=mism, n=len(X0), all_periodic=int((per > 0).sum()), max_period=int(per.max()),
                       top_periods=H.most_common(8), frac5=H.get(5, 0) / len(X0), frac10=H.get(10, 0) / len(X0))
        log("   nu = %-4s lam = %+.6f : |x|,|y| <= %d: %d/%d orbits periodic (max period %d); most common periods %s; floor check mismatches %d/10001"
            % (nu, lam, B, (per > 0).sum(), len(X0), per.max(), H.most_common(6), mism))
    # ---- 2. embedding: x_n = <omega a_n>, a = -x for lam = -omega (nu = 2/5) ----
    M1 = AHMap(1)
    st = LAMBDAS["2/5"]; bad = 0; nchk = 0
    for x0, y0 in [(3, 7), (-11, 5), (20, -13), (0, 1), (37, 2)]:
        x = np.array([x0]); y = np.array([y0]); seq = [int(y[0]), int(x[0])]      # (x_n, x_{n-1}) -> sequence ..., x_{n-1}, x_n
        for _ in range(60):
            x, y = F_iter(x, y, st); seq.append(int(x[0]))
        a = [-v for v in seq]
        S = [M1.frac(0, ai) for ai in a]                     # <omega a_n> as (c, d) with value c + d omega, M = 1
        for n_ in range(len(S) - 2):
            nchk += 1; bad += (M1.T((S[n_], S[n_ + 1])) != (S[n_ + 1], S[n_ + 2]))
    log("   embedding check (nu = 2/5, lam = -omega, a = -x):  (s_n, s_{n+1}) -> (s_{n+1}, s_{n+2}) with s_n = <omega a_n> is the AH map T(s,t) = (t, {t/omega - s}):"
        " %d/%d steps exact" % (nchk - bad, nchk))
    # ---- 3. self-induction  omega^2 That(omega^-2 x) = T(x) ----
    stats = Counter(); retm = Counter(); nok = 0; ntot = 0
    for M in (1, 2, 3, 7):
        A = AHMap(M)
        pts = set()
        for i in range(-6, 7):
            for j in range(-6, 7):
                for k in range(-6, 7):
                    for l in range(-6, 7):
                        pts.add((A.frac(i, j), A.frac(k, l)))
        for x in pts:
            y = A.scale_down(x)
            if not A.in_Lprime(y): stats["scaled point not in L'"] += 1; continue
            z, m = A.first_return(y)
            ntot += 1
            if z is None: stats["no return"] += 1; continue
            retm[m] += 1
            ok_ = (A.scale_up(z) == A.T(x)); nok += ok_
            p5 = (A.period(x, cap=10) == 5)
            stats[("m=%d" % m, "identity" if ok_ else "fails", "x in P0 (period 5)" if p5 else "period != 5")] += 1
            if m == 3:
                w = y; S_ = set(); Tg = set(); xx = x
                for _ in range(5):
                    S_.add(w); Tg.add(A.scale_down(xx)); w, _ = A.first_return(w); xx = A.T(xx)
                stats["m=3: That-orbit == omega^-2 (T-orbit) as SETS"] += (S_ == Tg)
    log("   self-induction (AH eq. (1)): omega^2 That(omega^-2 x) == T(x) exactly for %d/%d points x in (1/M) Z[zeta] cap L, M in {1,2,3,7};"
        " first-return times %s (AH: m in {1, 3, 6})" % (nok, ntot, dict(sorted(retm.items()))))
    for k_, v_ in sorted(stats.items(), key=str): log("      %-70s %d" % (k_, v_))
    log("   -> in our implementation (1) holds pointwise for every tested x outside the period-5 pentagon P0 (return times 1 and 6);")
    log("      for x in P0 the scaled point returns after m = 3 steps and That = T^3 there is a rotation by zeta^-3, not zeta^-1:")
    log("      same 5-point orbits as omega^-2 T omega^2 (as sets), traversed in pentagram instead of pentagon order.  AH state (1) for all")
    log("      x in L; their period argument does not need P0 (U is undefined there).  Recorded as a reading caveat, not as an error claim.")
    res["selfinduction"] = dict(ok=nok, n=ntot, return_times=dict(retm), breakdown={str(k_): v_ for k_, v_ in stats.items()})
    # Lebesgue measure of the period-5 set (P0) by exact Monte Carlo on (1/M) Z[omega]^2 points
    random.seed(99); Mbig = 1000003; Am = AHMap(Mbig); n5 = 0; n10 = 0; NMC = 20000
    for _ in range(NMC):
        x = (Am.frac(random.randrange(Mbig), random.randrange(Mbig)), Am.frac(random.randrange(Mbig), random.randrange(Mbig)))
        y = x
        for k_ in range(1, 11):
            y = Am.T(y)
            if y == x: break
        if y == x and k_ == 5: n5 += 1
        if y == x and k_ == 10: n10 += 1
    log("   Monte Carlo (exact arithmetic, %d random points of (1/%d) Z[omega]^2 in [0,1)^2): period-5 fraction %.4f +- %.4f, period-10 %.4f"
        % (NMC, Mbig, n5 / NMC, math.sqrt(n5 / NMC * (1 - n5 / NMC) / NMC), n10 / NMC))
    res["mc_area"] = dict(p5=n5 / NMC, p10=n10 / NMC, n=NMC)
    # ---- 4. period ladder under the renormalisation ----
    A = AHMap(1); grid = []
    for i in range(-8, 9):
        for j in range(-8, 9):
            for k in range(-8, 9):
                for l in range(-8, 9):
                    grid.append((A.frac(i, j), A.frac(k, l)))
    grid = list(set(grid))
    pers = Counter(); per_of = {}
    for x in grid:
        p_ = A.period(x, cap=200000); per_of[x] = p_; pers[p_] += 1
    log("   periods of T on %d points of Z[zeta] cap L: most common %s; aperiodic within cap: %d" % (len(grid), pers.most_common(10), pers.get(None, 0)))
    ladders = []
    seeds = []
    for target in (5, 10, 1):
        cand = [x for x, p_ in per_of.items() if p_ == target]
        if cand: seeds.append((target, cand[0]))
    for target, x in seeds:
        seq = []; y = x
        for k in range(7):
            p_ = A.period(y, cap=3_000_000); seq.append(p_)
            y = A.scale_down(y)
        ratios = [seq[i + 1] / seq[i] for i in range(len(seq) - 1) if seq[i] and seq[i + 1]]
        ladders.append(dict(seed_period=target, periods=seq, ratios=ratios))
        log("   period ladder pi(omega^-2k x), k = 0..6, seed period %d: %s ; ratios %s" % (target, seq, ["%.4f" % r for r in ratios]))
    log("   (omega^4 = %.6f = Kac bound on the mean return time to L' = omega^-2 L; the non-returning pentagons P0, P1, P2 make the actual mean smaller)" % OMEGA ** 4)
    res["periods_grid"] = pers.most_common(15); res["ladders"] = ladders
    # ---- 5. period-5 integer orbits as pentagram approximants: defect vs radius ----
    for nu in ("2/5", "1/5"):
        st = LAMBDAS[nu]; th = 2 * math.pi * float(Fraction_nu(nu))
        rngb = np.arange(-Bbig, Bbig + 1, dtype=np.int64)
        X0b, Y0b = [v.ravel() for v in np.meshgrid(rngb, rngb, indexing="ij")]
        x, y = X0b.copy(), Y0b.copy(); traj = [(x, y)]
        for _ in range(5):
            x, y = F_iter(x, y, st); traj.append((x, y))
        p5 = (traj[5][0] == X0b) & (traj[5][1] == Y0b) & ~((traj[1][0] == X0b) & (traj[1][1] == Y0b)) & ~((X0b == 0) & (Y0b == 0))
        idx = np.where(p5)[0]
        # complex coordinate z_n = x_n - e^{-i theta} x_{n-1} rotates by theta under the linear part
        E = cmath.exp(-1j * th)
        defs = []; rads = []
        for i in idx:
            zs = np.array([complex(traj[j][0][i]) - E * complex(traj[j][1][i]) for j in range(5)])
            f = pg.fourier_fit(zs); defs.append(f["rms_over_r"]); rads.append(f["radius"])
        defs = np.array(defs); rads = np.array(rads)
        frac = len(idx) / len(X0b)
        bins = [(0, 50), (50, 100), (100, 200), (200, 400), (400, 800)]
        rows = []
        for lo_, hi_ in bins:
            m = (rads >= lo_) & (rads < hi_)
            if m.sum(): rows.append((lo_, hi_, int(m.sum()), float(np.min(defs[m])), float(np.median(defs[m])), float(np.median(defs[m] * rads[m]))))
        sl = float(np.polyfit(np.log(rads[rads > 5]), np.log(defs[rads > 5]), 1)[0]) if (rads > 5).sum() > 10 else None
        res["int_p5_" + nu] = dict(frac=frac, n=int(len(idx)), bins=rows, slope=sl)
        log("   nu = %s: period-5 integer points in |x|,|y| <= %d: %d (density %.4f); pentagram{5/%d} defect (Fourier rms/r in z_n = x_n - e^{-i theta} x_{n-1}) by radius:"
            % (nu, Bbig, len(idx), frac, 2 if nu == "2/5" else 1))
        for lo_, hi_, n_, mn, md, mdr in rows:
            log("      r in [%3d, %3d): n %6d  min %.2e  median %.2e  median(defect * r) %.3f" % (lo_, hi_, n_, mn, md, mdr))
        log("      log defect vs log r slope %.3f  (bounded kicks => absolute defect O(1), relative defect O(1/r))" % sl)
    # AH period-5 area fraction vs integer density
    log("   (density of period-5 integer points should equal area(P0)/area(L) by Weyl equidistribution of (<omega a_n>, <omega a_n+1>);"
        " fraction of grid points of Z[zeta] cap L with period 5: %.4f, period 10: %.4f)" % (pers.get(5, 0) / len(grid), pers.get(10, 0) / len(grid)))
    out["lhv_ah"] = res
    return res

def Fraction_nu(nu):
    from fractions import Fraction
    a, b = nu.split("/"); return Fraction(int(a), int(b))

# =====================================================================================================
# figures and main
# =====================================================================================================
C_BLUE, C_ORANGE, C_AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, MUTED, SURF = "#0b0b0b", "#52514e", "#8f8d87", "#fcfcfb"

def _style(ax):
    ax.set_facecolor(SURF)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"): ax.spines[sp].set_color(MUTED)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(True, color="#e6e5e1", lw=0.6); ax.set_axisbelow(True)

def _poly(ax, zs, color, lw=1.6, ms=5, close=True, alpha=1.0, label=None):
    zz = list(zs) + ([zs[0]] if close else [])
    ax.plot([z.real for z in zz], [z.imag for z in zz], "-", color=color, lw=lw, alpha=alpha, label=label)
    ax.plot([z.real for z in zs], [z.imag for z in zs], "o", color=color, ms=ms, mec=SURF, mew=1.0, alpha=alpha)

def _minr(cyc): return min(abs(s1(tuple(cyc[0]))), abs(s2(tuple(cyc[0]))))

def fig_gallery(gallery, path):
    cands = [(g, c) for g in gallery for c in g["cls"] if c]
    picks = []
    o5 = sorted([(g, c) for g, c in cands if g["ord"] == 5], key=lambda t: -_minr(t[1]))
    o10 = sorted([(g, c) for g, c in cands if g["ord"] == 10], key=lambda t: -_minr(t[1]))
    if o5: picks.append(o5[0])
    # second ord-5 example with the other star assignment (pentagon in sigma1) if available
    first_h = UNIT_BY_NAME[o5[0][0]["h"]][1] if o5 else None
    for g, c in o5[1:]:
        if (UNIT_BY_NAME[g["h"]][1] in (Z1, Z4)) != (first_h in (Z1, Z4)): picks.append((g, c)); break
    if o10: picks.append(o10[0])
    fig, axes = plt.subplots(len(picks), 2, figsize=(8.0, 3.9 * len(picks)), facecolor=SURF)
    if len(picks) == 1: axes = np.array([axes])
    for row, (g, cl) in enumerate(picks):
        cyc = [tuple(z) for z in cl]; o = g["ord"]
        mates = [[mul(u, z) for z in cyc] for u in UNITS]
        for col, (emb, name) in enumerate(((s1, "sigma1"), (s2, "sigma2"))):
            ax = axes[row, col]; _style(ax); ax.grid(False)
            zs = [emb(z) for z in cyc]
            f = pg.fourier_fit(np.array(zs))
            R = max(abs(z) for z in zs)
            th = np.linspace(0, 2 * np.pi, 400); ax.plot(R * np.cos(th), R * np.sin(th), color="#e6e5e1", lw=0.8)
            seen = {frozenset(cyc)}
            for m in mates:
                key = frozenset(m)
                if key in seen: continue
                seen.add(key); _poly(ax, [emb(z) for z in m], MUTED, lw=0.6, ms=2.5, alpha=0.6)
            _poly(ax, zs, C_AQUA if o == 5 else C_BLUE, lw=1.8, ms=6)
            ax.plot([0], [0], "+", color=INK2, ms=6)
            ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
            for sp in ("left", "bottom"): ax.spines[sp].set_visible(False)
            ax.set_title("q = %d, h = %s, %s-plane: %s\nradius %.2f, Fourier rms/r = %.0e"
                         % (g["q"], g["h"].replace("z", "zeta"), name, star_name(len(cyc), f["w"]), abs(zs[0]), f["rms_over_r"] + 0.0),
                         fontsize=8.5, color=INK)
    fig.suptitle("Exact e_q = 1 cycles of T(z) = round(rho z) on Z[zeta5], both embeddings\n"
                 "bold: one cycle; grey: the rest of its class (mu_10 . cycle).  T(z) = h z exactly, so these are regular.",
                 fontsize=9.5, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig(path, dpi=140, facecolor=SURF); plt.close(fig)

def _hex_c(p): return eis_c(*p)

def fig_square_hex(outc, outd, gallery, path):
    res = outc["res"]
    fig = plt.figure(figsize=(12.5, 8.4), facecolor=SURF)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.05])
    # --- top row: three small polygons with visible defects vs the exact one
    def small_pick(kind, star):
        c = [r for r in res[kind] if r["best"] and r["star"] == star and r["best"]["r"] < 20]
        return max(c, key=lambda r: r["best"]["rms_over_r"]) if c else None
    tops = [("Zi", small_pick("Zi", "pentagon"), "Z[i]"), ("Zw", small_pick("Zw", "pentagram"), "Z[w]")]
    for k, (kind, rec, lab) in enumerate(tops):
        ax = fig.add_subplot(gs[0, k]); _style(ax); ax.grid(False)
        if rec is None: continue
        pts = rec["best"]["pts"]
        zs = [complex(*p) if kind == "Zi" else _hex_c(p) for p in pts]
        f = pg.fourier_fit(np.array(zs)); R = f["radius"] * 1.35
        # lattice background
        if kind == "Zi":
            g = [complex(a, b) for a in range(-int(R) - 1, int(R) + 2) for b in range(-int(R) - 1, int(R) + 2)]
        else:
            g = [_hex_c((a, b)) for a in range(-int(2 * R) - 2, int(2 * R) + 3) for b in range(-int(2 * R) - 2, int(2 * R) + 3)]
        g = [z for z in g if abs(z) <= R]
        ax.plot([z.real for z in g], [z.imag for z in g], ".", color="#d4d3cf", ms=3)
        fit = list(f["fit"])
        _poly(ax, fit, MUTED, lw=0.9, ms=0, alpha=0.9)
        _poly(ax, zs, C_BLUE if kind == "Zi" else C_ORANGE, lw=1.6, ms=6)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("%s, q = %d: best 5-cycle %s\nr = %.2f, defect rms/r = %.3f" % (lab, rec["q"], star_name(5, f["w"]), f["radius"], f["rms_over_r"]),
                     fontsize=8.5, color=INK)
        ax.text(0.5, -0.04, "grey: best-fit regular star; dots: the lattice", transform=ax.transAxes, ha="center", fontsize=7.5, color=INK2)
    ax = fig.add_subplot(gs[0, 2]); _style(ax); ax.grid(False)
    o5 = [(g, c) for g in gallery if g["ord"] == 5 for c in g["cls"] if c]
    if o5:
        g, c0 = max(o5, key=lambda t: _minr(t[1]))
        cyc = [tuple(z) for z in c0]; emb = s1
        zs = [emb(z) for z in cyc]; f = pg.fourier_fit(np.array(zs)); R = f["radius"] * 1.35
        # cut-and-project background: sigma1 images of lattice points whose sigma2 image is small
        A = box_points(6); e1, e2 = emb_np(A); m = (np.abs(e1) <= R) & (np.abs(e2) <= 1.2)
        ax.plot(e1[m].real, e1[m].imag, ".", color="#d4d3cf", ms=3)
        _poly(ax, zs, C_AQUA, lw=1.6, ms=6)
        ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("Z[zeta5], q = %d: e_q = 1 cycle %s (sigma1-plane)\nr = %.2f, defect = %.0e (exact)"
                     % (g["q"], star_name(5, f["w"]), f["radius"], f["rms_over_r"] + 0.0), fontsize=8.5, color=INK)
        ax.text(0.5, -0.04, "dots: sigma1(z) for lattice points with |sigma2(z)| <= 1.2 (cut and project)", transform=ax.transAxes, ha="center", fontsize=7.5, color=INK2)
    for k in range(3):
        for sp in ("left", "bottom"): fig.axes[k].spines[sp].set_visible(False)
    # --- bottom left: ladder
    ax = fig.add_subplot(gs[1, 0:2] if False else gs[1, 0]); _style(ax)
    for kind, col, lab in (("Zi", C_BLUE, "Z[i]"), ("Zw", C_ORANGE, "Z[w]")):
        xs = [r["delta5"] for r in res[kind] if r["best"] and r["complete"]]; ys = [r["best"]["rms_over_r"] for r in res[kind] if r["best"] and r["complete"]]
        L = outc["ladder"].get(kind)
        ax.loglog(xs, ys, "o", color=col, ms=6, mec=SURF, mew=1.0, label=("%s (fit slope %.2f)" % (lab, L["slope_defect"])) if L else lab)
        if L:
            xx = np.array([min(xs), max(xs)])
            ax.loglog(xx, np.exp(L["icpt"]) * xx ** L["slope_defect"], "-", color=col, lw=1.2, alpha=0.8)
    ax.set_xlabel("angle error delta5 = |(u rho)^5 - 1| of the prime", fontsize=8.5, color=INK2)
    ax.set_ylabel("defect of the best 5-cycle (rms / radius)", fontsize=8.5, color=INK2)
    ax.set_title("Approximant ladder: primes with rotation near 1/5, 2/5 turn", fontsize=9, color=INK)
    ax.legend(fontsize=8, frameon=False)
    # --- bottom right: defect vs radius incl. LHV and the exact Z[zeta5]
    ax = fig.add_subplot(gs[1, 1:3]); _style(ax)
    for kind, col, lab in (("Zi", C_BLUE, "Z[i] resonance: best 5-cycle of each prime"), ("Zw", C_ORANGE, "Z[w] resonance: best 5-cycle of each prime")):
        xs = [r["best"]["r"] for r in res[kind] if r["best"]]; ys = [r["best"]["rms_over_r"] for r in res[kind] if r["best"]]
        ax.loglog(xs, ys, "o", color=col, ms=6, mec=SURF, mew=1.0, label=lab)
    rows = outd.get("int_p5_2/5", {}).get("bins", [])
    if rows:
        rc = [math.sqrt(max(lo, 5) * hi) for lo, hi, *_ in rows]
        ax.loglog(rc, [r[4] for r in rows], "-", color=C_AQUA, lw=2, label="LHV/ABPS integer map, nu = 2/5: median of period-5 orbits")
        ax.loglog(rc, [r[3] for r in rows], "--", color=C_AQUA, lw=1.2, label="same: best orbit in radius bin")
    zr = sorted({round(max(abs(s1(tuple(c[0]))), abs(s2(tuple(c[0])))), 3) for g in gallery if g["ord"] == 5 for c in g["cls"] if c})
    if zr:
        ax.plot(zr, [2e-7] * len(zr), "v", color=C_AQUA, ms=7, mec=SURF, label="Z[zeta5] e_q = 1 pentagrams: defect exactly 0 (drawn at the axis floor)")
    ax.set_xlabel("radius of the 5-gon", fontsize=8.5, color=INK2); ax.set_ylabel("defect (rms / radius)", fontsize=8.5, color=INK2)
    ax.set_title("Pentagon / pentagram defect vs size: three regimes", fontsize=9, color=INK)
    ax.set_ylim(1.2e-7, 0.2)
    ax.legend(fontsize=7.5, frameon=False, loc="upper right")
    fig.tight_layout(); fig.savefig(path, dpi=140, facecolor=SURF); plt.close(fig)

def fig_tongue(outb, allrec, path):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), facecolor=SURF)
    ax = axs[0]; _style(ax)
    rows = outb["tongue"]["rows"]
    x = [r["exc"] for r in rows]; y = [r["obs"] for r in rows]
    ax.loglog(x, y, "o", color=C_AQUA, ms=7, mec=SURF, mew=1.0)
    for r in rows:
        if r["obs"] > 2.3 * r["exc"] or r["obs"] < 1.1 * r["exc"] or r["obs"] > 250: ax.annotate(str(r["q"]), (r["exc"], r["obs"]), fontsize=7, color=INK2, xytext=(4, -3), textcoords="offset points")
    lo, hi = min(x + y) * 0.8, max(x + y) * 1.2
    ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.9, ls="--"); ax.text(hi / 1.5, hi / 2.2, "obs = model", fontsize=8, color=INK2)
    ax.set_xlabel("two-plane tongue model (exclusion), classes", fontsize=8.5, color=INK2); ax.set_ylabel("observed classes (polydisc R = %.0f)" % outb["tongue"]["R"], fontsize=8.5, color=INK2)
    ax.set_title("Class counts per prime q: corr(log) = %.2f, median obs/model = %.2f" % (outb["tongue"]["corr_exc"], outb["tongue"]["median_ratio"]), fontsize=9, color=INK)
    ax = axs[1]; _style(ax)
    S = []; Y = []
    for q, rr in allrec.items():
        for c in rr["pd"]["classes"]:
            if c["e"] >= 2:
                for i in (1, 2):
                    if c["slip%d" % i] is not None: S.append(c["s%d" % i]); Y.append(abs(c["slip%d" % i]) + 1e-4)
    ax.loglog(S, Y, ".", color=C_BLUE, ms=3, alpha=0.5)
    ax.axhline(0.5, color=C_ORANGE, lw=1.2); ax.text(min(S) * 1.2, 0.6, "|slip| = 1/2: winding = round(e a') fails above", fontsize=8, color=INK2)
    ax.set_xlabel("drift statistic s = sqrt(e) kappa / r  (per plane)", fontsize=8.5, color=INK2); ax.set_ylabel("|winding - e a'| (turns, +1e-4)", fontsize=8.5, color=INK2)
    ax.set_title("Winding law vs accumulated kick phase (Z[zeta5], polydisc window)", fontsize=9, color=INK)
    fig.tight_layout(); fig.savefig(path, dpi=140, facecolor=SURF); plt.close(fig)

def fig_ah(outd, path, N=260, cap=700):
    s = (np.arange(N) + 0.5) / N; S, Tt = np.meshgrid(s, s, indexing="ij"); S = S.ravel(); Tt = Tt.ravel()
    x, y = S.copy(), Tt.copy(); per = np.zeros(len(S), int); alive = np.ones(len(S), bool)
    for n in range(1, cap + 1):
        x, y = y, np.mod(y / OMEGA - x, 1.0)
        back = alive & (np.abs(x - S) < 1e-9) & (np.abs(y - Tt) < 1e-9)
        per[back] = n; alive &= ~back
    zinv = cmath.exp(-2j * math.pi / 5)
    Z = S - Tt * zinv
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.8), facecolor=SURF)
    ax = axs[0]; _style(ax); ax.grid(False)
    lp = np.where(per > 0, np.log10(np.maximum(per, 1)), np.nan)
    sc = ax.scatter(Z.real[per > 0], Z.imag[per > 0], c=lp[per > 0], cmap="Blues", s=2.2, marker="s", linewidths=0, vmin=0, vmax=math.log10(cap))
    ax.scatter(Z.real[per == 0], Z.imag[per == 0], color="#e34948", s=2.2, marker="s", linewidths=0)
    corners = [0, 1, 1 - zinv, -zinv, 0]
    ax.plot([c.real for c in corners], [c.imag for c in corners], color=INK2, lw=0.8)
    w2 = OMEGA ** -2; cs = [c * w2 for c in corners]
    ax.plot([c.real for c in cs], [c.imag for c in cs], color=C_ORANGE, lw=1.6)
    ax.text(cs[1].real * 0.4, -0.06, "L' = omega^-2 L", color=C_ORANGE, fontsize=8)
    ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    for sp in ("left", "bottom"): ax.spines[sp].set_visible(False)
    cb = fig.colorbar(sc, ax=ax, fraction=0.04); cb.set_label("log10 period (red: no float return within %d steps)" % cap, fontsize=8, color=INK2); cb.ax.tick_params(labelsize=7)
    ax.set_title("Akiyama-Harriss map T(s,t) = (t, {t/omega - s}) on the lozenge L\n(float grid %dx%d; period 5 = pentagon P0, 10 = P1, P2)" % (N, N), fontsize=9, color=INK)
    ax = axs[1]; _style(ax)
    cols = {5: C_AQUA, 10: C_BLUE}
    for lad in outd["ladders"]:
        if lad["seed_period"] not in cols: continue
        k = np.arange(len(lad["periods"]))
        ax.semilogy(k, lad["periods"], "o-", color=cols[lad["seed_period"]], lw=2, ms=7, mec=SURF, label="seed period %d: %s" % (lad["seed_period"], lad["periods"][:5]))
    k = np.arange(7); ax.semilogy(k, 10 * 4.0 ** k, ":", color=MUTED, lw=1.2, label="10 * 4^k")
    ax.semilogy(k, 10 * (OMEGA ** 4) ** k, "--", color=MUTED, lw=1.0, label="10 * omega^4k (area scaling)")
    ax.set_xlabel("renormalisation level k (point omega^-2k x)", fontsize=8.5, color=INK2); ax.set_ylabel("T-period", fontsize=8.5, color=INK2)
    ax.set_title("Period ladder under the omega^2 self-induction (exact arithmetic in Z[omega])", fontsize=9, color=INK)
    ax.legend(fontsize=7.5, frameon=False)
    fig.tight_layout(); fig.savefig(path, dpi=140, facecolor=SURF); plt.close(fig)

def _jsonable(o):
    if isinstance(o, dict): return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_jsonable(v) for v in o]
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, complex): return [o.real, o.imag]
    if isinstance(o, np.ndarray): return o.tolist()
    return o

def figs_only():
    """re-draw the four figures from cyclotomic5.json (no recomputation)."""
    d = json.load(open(JS, encoding="utf-8"))
    allrec = {int(q): v for q, v in d["sweeps"].items()}
    fig_gallery(d["eq1_gallery"], os.path.join(HERE, "cyclotomic5_gallery.png"))
    fig_square_hex(d["square_hex"], d["lhv_ah"], d["eq1_gallery"], os.path.join(HERE, "cyclotomic5_square_hex_pentagons.png"))
    fig_tongue(d, allrec, os.path.join(HERE, "cyclotomic5_tongue.png"))
    fig_ah(d["lhv_ah"], os.path.join(HERE, "cyclotomic5_ah_selfsim.png"))
    print("figures redrawn from", JS)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--qmax", type=int, default=1000); ap.add_argument("--R", type=float, default=10.0)
    ap.add_argument("--figs-only", action="store_true", help="redraw figures from cyclotomic5.json")
    args = ap.parse_args()
    if args.figs_only:
        figs_only(); return
    T0 = time.time(); out = {}
    part_a(out)
    qs = [q for q in range(11, args.qmax + 1) if q % 5 == 1 and is_prime(q)]
    q15 = [q for q in qs if q <= 281]
    P = {q: setup_prime(q) for q in qs}
    log("\nsplit primes q = 1 mod 5, q <= %d: %d.  generator p (smallest trace norm), |s1 p|/|s2 p|, balanced associate phi^-k p, rotation angles a_i (turns),"
        " exact per-plane kick rms kappa_i over the q residues:" % (args.qmax, len(qs)))
    for q in qs:
        pr = P[q]
        log("   q=%-4d p=%-16s |s1 p|/|s2 p| = %.4f (balanced k=%+d: %.4f)  rho p == pbar exactly  a = (%.6f, %.6f)  kappa = (%.4f, %.4f)"
            % (q, fmt(pr["p"]), pr["ratio"], pr["kbal"], pr["ratio_bal"], pr["a1"], pr["a2"], pr["kappas"][0], pr["kappas"][1]))
    out["primes"] = {str(q): dict(p=P[q]["p"], conjs=P[q]["conjs"], pbal=P[q]["pbal"], kbal=P[q]["kbal"], r=P[q]["r"], a1=P[q]["a1"], a2=P[q]["a2"],
                                  kappas=P[q]["kappas"], ratio=P[q]["ratio"]) for q in qs}
    kappa = part_a_rounding(out, P)
    part_b_symmetry(out, P)
    part_b_collatz_identity(out, P, q15)
    allrec, pd = part_b(out, P, kappa, qs, R_pd=args.R, B_box=6)
    # torus-filling statistic: in 2D a cycle at radius r has e <~ 9 r points; on Z[zeta5] e can grow like r1 r2
    E = []; RR = []
    for q, rr in allrec.items():
        for c in rr["pd"]["classes"]:
            if c["e"] >= 20: E.append(c["e"]); RR.append(c["r1"] * c["r2"])
    if E:
        sl = float(np.polyfit(np.log(RR), np.log(E), 1)[0])
        log("   torus filling: classes with e >= 20 (polydisc): n = %d, log e vs log(r1 r2) slope %.2f, corr %.2f; max e/(r1 r2) = %.1f; max e/max(r1, r2) = %.1f"
            "  (in 2D a cycle at radius r lies in an annulus of O(r) points, so s = sqrt(e) kappa/r = O(r^-1/2): the Z[i] / Z[w] winding law"
            " (11065/11065, 828/828) sits in the small-s regime; stored Z[i] cycles of lattice_polygons.json have s <= 0.82, median 0.05)"
            % (len(E), sl, corr(np.log(RR), np.log(E)), max(e / r for e, r in zip(E, RR)),
               max(c["e"] / max(c["r1"], c["r2"]) for rr in allrec.values() for c in rr["pd"]["classes"] if c["e"] >= 20)))
        out["torus_filling"] = dict(n=len(E), slope=sl, corr=corr(np.log(RR), np.log(E)))
    part_b_analysis(out, P, allrec, kappa, args.R)
    gallery = part_b_eq1(out, P, qs)
    outc = part_c(out)
    outd = part_d(out)
    log("\n-- relation of (d) to (b) --")
    log("   LHV/KLV/ABPS: lattice Z^2, linear part an EXACT rational rotation (nu = 1/5, 2/5, 3/10, 1/10), irrational coefficient lam in Z[omega];")
    log("   the round-off variables (<omega a_n>, <omega a_n+1>) live in Z[zeta5] cap L (dense), the round-off dynamics is the piecewise rotation by")
    log("   zeta^-1 of AH, and boundedness comes from the Galois-conjugate plane (zeta -> zeta^2, omega -> -1/omega): the SAME two embeddings as (b).")
    log("   Ours: lattice Z[zeta5] itself (rank 4), rotation rho = pbar/p never a root of unity (its angles (a1, a2) are rationally independent")
    log("   of each other and of 1: pbar^k1 tau(pbar)^k2 ... has four distinct prime factors), zeta acts EXACTLY, so the 5-fold objects")
    log("   are exact (e_q = 1 cycles) and the approximation lives in the rotation, not in the lattice.  Classification: analogous (same field,")
    log("   same Minkowski/cut-and-project geometry, same role of the conjugate embedding), not an instance (different maps).  The LHV map is not")
    log("   a T_p and no T_p is an LHV map.  The golden ladder (omega^2 self-induction) is a property of the LHV/AH map; no such exact")
    log("   renormalisation was looked for or found for T_p.")
    # figures
    try:
        fig_gallery(gallery, os.path.join(HERE, "cyclotomic5_gallery.png"))
        fig_square_hex(out["square_hex"], out["lhv_ah"], gallery, os.path.join(HERE, "cyclotomic5_square_hex_pentagons.png"))
        fig_tongue(out, allrec, os.path.join(HERE, "cyclotomic5_tongue.png"))
        fig_ah(out["lhv_ah"], os.path.join(HERE, "cyclotomic5_ah_selfsim.png"))
        log("\nfigures: cyclotomic5_gallery.png, cyclotomic5_square_hex_pentagons.png, cyclotomic5_tongue.png, cyclotomic5_ah_selfsim.png")
    except Exception as ex:  # pragma: no cover
        import traceback; log("FIGURE ERROR: %r\n%s" % (ex, traceback.format_exc()))
    # compact per-prime sweep records
    keep = ("e", "eq", "h", "ordh", "ok", "hpred", "ncyc", "basin", "r1", "r2", "w1", "w2", "wp1", "wp2", "slip1", "slip2", "s1", "s2", "rms1", "rms2", "pdiv", "pts")
    out["sweeps"] = {str(q): {wn: dict(ncyc=rr[wn]["ncyc"], ncls=rr[wn]["ncls"], und=rr[wn]["und"], visited=rr[wn]["visited"], nstart=rr[wn]["nstart"],
                                        classes=[{k: c.get(k) for k in keep if k in c and (k != "pts" or c["e"] <= 20)} for c in rr[wn]["classes"]])
                              for wn in ("box", "pd")} | {"ties": rr["ties"]} for q, rr in allrec.items()}
    out["runtime_s"] = time.time() - T0
    with open(JS, "w", encoding="utf-8") as f: json.dump(_jsonable(out), f)
    log("\nwrote %s and %s  (%.1f s)" % (LOG, JS, time.time() - T0))

if __name__ == "__main__":
    main()
