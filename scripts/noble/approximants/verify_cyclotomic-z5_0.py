"""Skeptical verification of the 'cyclotomic-z5' claim (Z[zeta5] resonance rules, part (a)).

CLAIM under test:  (O = Z[zeta5], |s1|^2 + |s2|^2) is A4* with its quadratic form scaled by 5/2; the 10 roots of
unity are exactly its 10 minimal vectors; covolume sqrt(125)/4; the 5-candidate ('upper set') nearest-point decoder
make_T in cyclotomic5.py computes the exact Minkowski nearest point of O to rho z (rho = pbar/p), i.e. implements T.

Independent checks (nothing reused from cyclotomic5.py except make_T, the object under test):
  1. exact (sympy) Minkowski Gram of the power basis via explicit cos/sin of 2 pi k/5; det; covolume.
  2. dual lattice: inverse of (2/5) Gram = I + J; explicit isometry with A4 = {x in Z^5 : sum x = 0} via basis
     e0 - ei; root count with a PROVABLY sufficient box (Cauchy-Schwarz: x_i^2 <= N * (G^-1)_ii).
  3. minimal vectors of O: all z with Tr(z zbar) <= 4 enumerated in a provably sufficient box; compared with
     mu_10 built here from my own polynomial arithmetic mod Phi5.
  4. decoder vs EXACT rational brute force over a provably complete candidate set (nearest point is no farther
     than the coordinate-rounded point, so |a_i - t_i|^2 <= Tr(t - round t) * 2/5), all exact integers/Fractions:
       (i) every split prime q = 1 mod 5, q <= 1000, own generator search, rho = pbar/p checked as r p = q pbar,
           random z at three scales;
      (ii) the bare A4* decoder on ALL residues of (1/q) O for q = 2..9 (r = 1), where exact ties occur, checking
           that the returned point is a minimiser and comparing make_T's tie counter with the true count.
     (iii) exhaustive over the q residues of z mod p for every split q <= 1000 (tie-freeness of T on all of O).
  5. |sigma_i(rho)| = 1 in both planes; unit equivariance T(uz) = u T(z) on a sample.
Outputs: verify_cyclotomic-z5_0.log / .json (this directory).  Nothing here is about the Collatz conjecture or RH.
"""
from __future__ import annotations
import os, sys, json, math, cmath, random, itertools
from fractions import Fraction
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
LOG = os.path.join(HERE, "verify_cyclotomic-z5_0.log"); JS = os.path.join(HERE, "verify_cyclotomic-z5_0.json")
_f = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _f.write(s + "\n"); _f.flush()

out = {}

# ---------------- own arithmetic in Z[x]/(Phi5), power basis 1, x, x^2, x^3 ----------------
def red5(c):  # 5-vector (coeffs of 1..x^4 mod x^5-1) -> power basis (x^4 = -1-x-x^2-x^3)
    return tuple(c[i] - c[4] for i in range(4))
def pmul(a, b):
    c = [0] * 5
    for i in range(4):
        for j in range(4):
            c[(i + j) % 5] += a[i] * b[j]
    return red5(c)
def galois(a, k):  # x -> x^k
    c = [0] * 5
    for i in range(4): c[(i * k) % 5] += a[i]
    return red5(c)
def trn(a):  # Tr(a abar) exactly in the power basis: Tr(zeta^m) = 4 (m = 0 mod 5), -1 otherwise
    s = 0
    for i in range(4):
        for j in range(4):
            s += a[i] * a[j] * (4 if i == j else -1)
    return s
def emb(a, k):
    return sum(a[i] * cmath.exp(2j * math.pi * k * i / 5) for i in range(4))

# ---------------- 1. exact Gram ----------------
log("1. exact Minkowski Gram (sympy, sigma1: zeta->e^{2pi i/5}, sigma2: zeta->e^{4pi i/5})")
th = 2 * sp.pi / 5
def ex(k, i):  # exact complex number zeta^(k i) under sigma_k
    return sp.cos(th * k * i) + sp.I * sp.sin(th * k * i)
G = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        v = sum(sp.conjugate(ex(k, i)) * ex(k, j) for k in (1, 2))
        G[i, j] = sp.nsimplify(sp.simplify(sp.re(sp.expand_complex(v))))
log("   G = " + str(G.tolist()))
target = (5 * sp.eye(4) - sp.ones(4, 4)) / 2
okG = sp.simplify(G - target) == sp.zeros(4, 4)
detG = sp.simplify(G.det())
log("   G == (5I - J)/2 exactly: %s ; det = %s ; covolume sqrt(det) = %s (sqrt(125)/4 = %s)" % (okG, detG, sp.sqrt(detG), sp.sqrt(125) / 4))
mx = 0.0
for a in itertools.product(range(-3, 4), repeat=4):
    mx = max(mx, abs(abs(emb(a, 1)) ** 2 + abs(emb(a, 2)) ** 2 - trn(a) / 2))
log("   |s1|^2+|s2|^2 == Tr(z zbar)/2 on the box [-3,3]^4: max abs err %.2e" % mx)
out["gram_ok"] = bool(okG); out["det"] = str(detG)

# ---------------- 2. dual = A4 ----------------
log("\n2. dual lattice")
G5 = G * sp.Rational(2, 5); Gi = G5.inv()
log("   (2/5)G = I - J/5 ; inverse = " + str(Gi.tolist()) + " ; det(inverse) = %s ; det((2/5)G) = %s" % (Gi.det(), G5.det()))
B = sp.Matrix([[1 if c == 0 else (-1 if c == i else 0) for c in range(5)] for i in range(1, 5)])
log("   Gram of e0 - ei (i=1..4) in Z^5 (a basis of A4 = {sum x = 0}): " + str((B * B.T).tolist()) + "  == inverse: %s" % (B * B.T == Gi))
r_box = int(math.floor(math.sqrt(2 * 4 / 5)))   # x_i^2 <= 2 * ((I+J)^-1)_ii = 2 * 4/5
Gil = [[int(Gi[i, j]) for j in range(4)] for i in range(4)]
def qf(M, x): return sum(M[i][j] * x[i] * x[j] for i in range(4) for j in range(4))
roots = [x for x in itertools.product(range(-3, 4), repeat=4) if any(x) and qf(Gil, x) == 2]
roots_in_box = [x for x in roots if max(abs(v) for v in x) <= r_box]
minnorm = min(qf(Gil, x) for x in itertools.product(range(-3, 4), repeat=4) if any(x))
log("   norm-2 vectors on [-3,3]^4: %d (%d inside the provably complete box [-%d,%d]^4); min norm %d"
    % (len(roots), len(roots_in_box), r_box, r_box, minnorm))
out["A4_roots"] = len(roots); out["dual_is_A4_gram"] = bool(B * B.T == Gi)

# ---------------- 3. minimal vectors = mu_10 ----------------
log("\n3. minimal vectors of (O, Tr)")
zp = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (-1, -1, -1, -1)]
mu10 = set(zp) | set(tuple(-v for v in z) for z in zp)
def ppow(a, n):
    x = (1, 0, 0, 0)
    for _ in range(n): x = pmul(x, a)
    return x
allroots = all(ppow(u, 10) == (1, 0, 0, 0) for u in mu10)
vals = {}
for a in itertools.product(range(-4, 5), repeat=4):
    if any(a): vals.setdefault(trn(a), []).append(a)
srt = sorted(vals); m = srt[0]; mins = set(vals[m])
log("   min nonzero Tr(z zbar) on [-4,4]^4 = %d ; #minimal = %d ; set == mu_10: %s ; all u^10 = 1: %s ; next shell Tr = %d (#%d)"
    % (m, len(mins), mins == mu10, allroots, srt[1], len(vals[srt[1]])))
log("   (box [-1,1]^4 is provably complete for Tr <= 4, since a_i^2 <= Tr * ((5I-J)^-1)_ii = Tr * 2/5)")
out["n_min"] = len(mins); out["min_is_mu10"] = mins == mu10; out["min_tr"] = m

# ---------------- 4. decoder vs exact brute force ----------------
from cyclotomic5 import make_T  # object under test (module has a __main__ guard)
def exact_nearest(Y5, q):
    """All exact nearest points of O to the element with 5-vector Y5 / q (coeffs of 1..zeta^4); returns (set, cost)."""
    y = [Y5[i] - Y5[4] for i in range(4)]          # power-basis numerators
    t = [Fraction(v, q) for v in y]
    def cost(a):                                    # q^2 * Tr((a - t)(a - t)bar)
        d = [q * a[i] - y[i] for i in range(4)]
        return sum(d[i] * d[j] * (4 if i == j else -1) for i in range(4) for j in range(4))
    a0 = tuple(round(v) for v in t)
    rad2 = Fraction(cost(a0) * 2, 5 * q * q)       # |a_i - t_i|^2 <= Tr(a - t) * 2/5 <= Tr(a0 - t) * 2/5
    ranges = []
    for i in range(4):
        lo = math.floor(t[i]) - 2; hi = math.ceil(t[i]) + 2
        ranges.append([k for k in range(lo, hi + 1) if (k - t[i]) ** 2 <= rad2])
    best = None; arg = set()
    for a in itertools.product(*ranges):
        c = cost(a)
        if best is None or c < best: best = c; arg = {a}
        elif c == best: arg.add(a)
    return arg, best

def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))
def fieldnorm(a):
    x = pmul(pmul(a, galois(a, 2)), pmul(galois(a, 3), galois(a, 4)))
    assert x[1:] == (0, 0, 0), x
    return x[0]
qs = [q for q in range(11, 1001) if q % 5 == 1 and is_prime(q)]
log("\n4(i). make_T vs exact brute force, all %d split primes q <= 1000" % len(qs))
box = sorted(itertools.product(range(-5, 6), repeat=4), key=lambda a: (trn(a), a))
norms = {}
for a in box:
    if not any(a): continue
    n = fieldnorm(a)
    if n in qs and n not in norms: norms[n] = a
gens = {q: norms[q] for q in qs if q in norms}
missing = [q for q in qs if q not in gens]
log("   generators found for %d/%d primes (missing: %s)" % (len(gens), len(qs), missing))
random.seed(20261003)
tot = 0; bad = 0; ties_true = 0; ties_reported = 0; rho_ok = 0; modmax = 0.0; eqv_bad = 0; eqv_n = 0
for q, p in gens.items():
    pbar = galois(p, 4)
    r = pmul(pmul(pbar, pbar), pmul(galois(p, 2), galois(p, 3)))
    if pmul(r, p) == tuple(q * v for v in pbar): rho_ok += 1
    modmax = max(modmax, abs(abs(emb(r, 1) / q) - 1), abs(abs(emb(r, 2) / q) - 1))
    T, st = make_T(r, q)
    samples = [tuple(random.randint(-s, s) for _ in range(4)) for s in (3, 60, 10 ** 6) for _ in range(120)]
    for z in samples:
        c = [0] * 5
        for i in range(4):
            for j in range(4): c[(i + j) % 5] += r[i] * z[j]
        arg, _ = exact_nearest(c, q)
        got = T(z); tot += 1
        if len(arg) > 1: ties_true += 1
        if got not in arg: bad += 1
    ties_reported += st["ties"]
    for z in samples[:40]:
        for u in mu10:
            eqv_n += 1
            if T(pmul(u, z)) != pmul(u, T(z)): eqv_bad += 1
log("   r p == q pbar exactly: %d/%d ; max | |sigma_i(rho)| - 1 | = %.2e" % (rho_ok, len(gens), modmax))
log("   decoder output not an exact minimiser: %d / %d ; exact ties (true): %d ; ties reported by make_T: %d"
    % (bad, tot, ties_true, ties_reported))
log("   unit equivariance T(uz) == u T(z): %d failures / %d" % (eqv_bad, eqv_n))
out["split"] = dict(nprimes=len(gens), tot=tot, bad=bad, ties_true=ties_true, ties_rep=ties_reported, eqv_bad=eqv_bad, eqv_n=eqv_n,
                    rho_ok=rho_ok, modmax=modmax)

log("\n4(ii). bare A4* decoder (r = 1) on ALL residues z mod q, targets z/q, q = 2..9 (ties possible)")
gen = {}
for q in range(2, 10):
    T, st = make_T((1, 0, 0, 0), q)
    badq = 0; tq = 0; n = 0
    for z in itertools.product(range(q), repeat=4):
        arg, _ = exact_nearest(list(z) + [0], q)
        got = T(z); n += 1
        if got not in arg: badq += 1
        if len(arg) > 1: tq += 1
    log("   q=%d: %d residues, decoder output not a minimiser: %d ; true multi-minimiser targets %d ; make_T tie counter %d"
        % (q, n, badq, tq, st["ties"]))
    gen[q] = dict(n=n, bad=badq, ties_true=tq, ties_rep=st["ties"])
out["generic"] = gen

log("\n4(iii). EXHAUSTIVE over residues: rho z mod O depends only on z mod p (z -> z + p w shifts rho z by pbar w),")
log("        and O/p = Z/q is represented by the rational integers n = 0..q-1; so these q targets cover every z in O.")
ex_bad = 0; ex_ties = 0; ex_n = 0; tie_primes = []
for q, p in gens.items():
    pbar = galois(p, 4)
    r = pmul(pmul(pbar, pbar), pmul(galois(p, 2), galois(p, 3)))
    T, st = make_T(r, q)
    tq = 0
    for n in range(q):
        z = (n, 0, 0, 0)
        c = [r[0] * n, r[1] * n, r[2] * n, r[3] * n, 0]
        arg, _ = exact_nearest(c, q)
        ex_n += 1
        if T(z) not in arg: ex_bad += 1
        if len(arg) > 1: tq += 1
    ex_ties += tq
    if tq: tie_primes.append((q, tq))
log("   %d residue targets over 40 primes: decoder not a minimiser %d ; exact ties %d (primes with ties: %s)"
    % (ex_n, ex_bad, ex_ties, tie_primes))
out["exhaustive_residues"] = dict(n=ex_n, bad=ex_bad, ties=ex_ties, tie_primes=tie_primes)

json.dump(out, open(JS, "w"), indent=1, default=str)
log("\nwritten " + JS)
