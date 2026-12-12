"""verify_hurwitz-24cell_0.py -- independent check of hurwitz_rule.py section (a) (residues of the Hurwitz order H
at the prime pi = 1 + i).  Skeptical-verifier script, 2026-10-03; written from scratch (exact Fraction quaternions,
no code shared with hurwitz_rule.py).

Checks
  1. P = pi H is two-sided: pi u pi^-1 in H for all 24 units (=> pi H = H pi), left/right divisibility agree on a box;
     P^2 = 2H (pi^2 = 2i).  Also: z in P  <=>  N(z) even (box check).
  2. |H/P^k| and #coprime classes for k = 1..5 by greedy class enumeration over a box of Hurwitz integers
     (membership in P^k tested by k successive left divisions by pi), cross-checked with 4^k and 3*4^(k-1).
  3. #distinct unit residues mod P^k, k = 1..5; whether unit residues == coprime residues (as sets); whether there
     is ever a bijection.
  4. unit classes mod P (sizes, kernel = Q8, half-unit split by image w / w^2), mod 2H (pairs {u,-u}), mod P^3.
  5. H/P = F_4 table; (H/2H)^* order/element orders and unit image; (H/P^3)^* centre and a central involution
     outside the unit image (=> 2T x C2).
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_hurwitz-24cell_0.py
Outputs: verify_hurwitz-24cell_0.log / .json in this directory.
"""
import os, json, itertools
from fractions import Fraction as F
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(HERE, "verify_hurwitz-24cell_0.log"), "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); LOG.write(s + "\n")

def Q(a, b, c, d): return (F(a), F(b), F(c), F(d))
def mul(x, y):
    a, b, c, d = x; e, f, g, h = y
    return (a*e - b*f - c*g - d*h, a*f + b*e + c*h - d*g, a*g - b*h + c*e + d*f, a*h + b*g - c*f + d*e)
def add(x, y): return tuple(s + t for s, t in zip(x, y))
def sub(x, y): return tuple(s - t for s, t in zip(x, y))
def conj(x): return (x[0], -x[1], -x[2], -x[3])
def N(x): return sum(t * t for t in x)
def inv(x):
    n = N(x); return tuple(t / n for t in conj(x))
def in_H(x):
    if all(t.denominator == 1 for t in x): return True
    return all(t.denominator == 2 for t in x)   # all in Z + 1/2
ONE = Q(1, 0, 0, 0); ZERO = Q(0, 0, 0, 0)
PI = Q(1, 1, 0, 0); PIinv = inv(PI)
h = F(1, 2)
UNITS = [tuple(F(s) if i == j else F(0) for j in range(4)) for i in range(4) for s in (1, -1)] + \
        [tuple(s * h for s in sg) for sg in itertools.product((1, -1), repeat=4)]
assert len(UNITS) == 24 and all(N(u) == 1 for u in UNITS)
def name(u):
    if all(t.denominator == 1 for t in u):
        i = next(j for j in range(4) if u[j]); return ("" if u[i] > 0 else "-") + "1ijk"[i]
    return "(" + "".join(("+" if t > 0 else "-") + s for t, s in zip(u, "1ijk")) + ")/2"

def in_Pk(z, k, side="left"):
    for _ in range(k):
        z = mul(PIinv, z) if side == "left" else mul(z, PIinv)
        if not in_H(z): return False
    return True

res = {}
# ---- 1. two-sidedness
conjs = {name(u): mul(mul(PI, u), PIinv) for u in UNITS}
auto_ok = all(in_H(v) and N(v) == 1 for v in conjs.values())
box = []
for par in (0, 1):
    rng = [F(t) for t in range(-3, 4)] if par == 0 else [F(2 * t + 1, 2) for t in range(-4, 4)]
    box += [tuple(z) for z in itertools.product(rng, repeat=4)]
mism = sum(1 for z in box if in_Pk(z, 1, "left") != in_Pk(z, 1, "right"))
normpar = sum(1 for z in box if in_Pk(z, 1) != (N(z) % 2 == 0))
log("1. pi u pi^-1 in 2T for all 24 units: %s; i->%s j->%s k->%s" % (auto_ok, name(conjs['i']), name(conjs['j']), name(conjs['k'])))
log("   box of %d Hurwitz integers: left/right divisibility mismatches = %d; (z in P) != (N(z) even): %d" % (len(box), mism, normpar))
log("   pi^2 = %s  (= 2i, so P^2 = 2H)" % (tuple(str(t) for t in mul(PI, PI)),))
res["two_sided"] = dict(auto_ok=auto_ok, box=len(box), mismatches=mism, norm_parity_mismatch=normpar)

# ---- 2/3. residue classes by greedy enumeration on a complete system mod 8H (8H = P^6 is inside P^k for k <= 6)
def classes(points, k):
    reps = []
    for z in points:
        if not any(in_Pk(sub(z, r), k) for r in reps): reps.append(z)
    return reps
big = []
for par in (0, 1):
    rng = [F(t) for t in range(0, 4)] if par == 0 else [F(2 * t + 1, 2) for t in range(0, 4)]
    big += [tuple(z) for z in itertools.product(rng, repeat=4)]
log("2. enumeration set: %d points (coords in [0,4), integer and half-integer -> complete system mod 4H = P^4)" % len(big))
rows = []
for k in range(1, 6):
    if k <= 4:
        reps = classes(big, k); n_all = len(reps); n_cop = sum(1 for r in reps if not in_Pk(r, 1))
    else:
        n_all = n_cop = None
    ucls = []
    for u in UNITS:
        for c in ucls:
            if in_Pk(sub(u, c[0]), k): c.append(u); break
        else: ucls.append([u])
    nu = len(ucls)
    rows.append(dict(k=k, residues=n_all, coprime=n_cop, unit_residues=nu, sizes=dict(Counter(len(c) for c in ucls))))
    log("   k=%d |H/P^k| = %s  coprime = %s  unit residues = %d  class sizes %s" % (
        k, n_all, n_cop, nu, dict(Counter(len(c) for c in ucls))))
    if k == 1:
        log("   mod P classes: " + " | ".join("{" + ", ".join(name(u) for u in c) + "}" for c in ucls))
        res["mod_P_classes"] = [[name(u) for u in c] for c in ucls]
    if k == 2:
        pairs_ok = all(len(c) == 2 and add(c[0], c[1]) == ZERO for c in ucls)
        log("   mod 2H classes are exactly the pairs {u,-u}: %s" % pairs_ok); res["mod2H_pairs_u_minus_u"] = pairs_ok
# k = 5 by lifting the classes mod P^4 by representatives of P^4/P^5 = 4*{0,1,w,w^2}; check pairwise distinct
reps4 = classes(big, 4)
W = (h, h, h, h); W2 = (-h, h, h, h)
shifts = [ZERO] + [tuple(4 * t for t in s) for s in (ONE, W, W2)]
lift = [add(r, s) for r in reps4 for s in shifts]
distinct = True
for a in range(len(lift)):
    for b in range(a + 1, len(lift)):
        if in_Pk(sub(lift[a], lift[b]), 5): distinct = False; break
    if not distinct: break
ncop5 = sum(1 for z in lift if not in_Pk(z, 1))
log("   k=5 via lifting the %d classes mod P^4 by 4*{0,1,w,w^2}: %d lifts, pairwise distinct mod P^5: %s, coprime %d" % (
    len(reps4), len(lift), distinct, ncop5))
rows[4]["residues"] = len(lift) if distinct else None; rows[4]["coprime"] = ncop5
for r in rows:
    r["units_equal_coprime_as_sets"] = (r["unit_residues"] == r["coprime"])   # unit residues are coprime, so equal sizes <=> equal sets
    r["bijection_units_to_coprime"] = (r["unit_residues"] == 24 and r["coprime"] == 24)
    log("   k=%d: residues %s (4^k=%d), coprime %s (3*4^(k-1)=%d), unit residues %d, equal as sets %s, bijection %s" % (
        r["k"], r["residues"], 4 ** r["k"], r["coprime"], 3 * 4 ** (r["k"] - 1), r["unit_residues"],
        r["units_equal_coprime_as_sets"], r["bijection_units_to_coprime"]))
res["table"] = rows

# ---- 4. kernel and half-unit split; F4
kern = [name(u) for u in UNITS if in_Pk(sub(u, ONE), 1)]
img_w = [name(u) for u in UNITS if in_Pk(sub(u, W), 1)]; img_w2 = [name(u) for u in UNITS if in_Pk(sub(u, W2), 1)]
log("4. kernel of 2T -> (H/P)^*: %s ; #units with image w=(1+i+j+k)/2: %d ; image w2=(-1+i+j+k)/2: %d" % (kern, len(img_w), len(img_w2)))
res["kernel"] = kern; res["n_image_w"] = len(img_w); res["n_image_w2"] = len(img_w2)
cls = {"0": ZERO, "1": ONE, "w": W, "w2": W2}
def lab(z): return next(n for n, r in cls.items() if in_Pk(sub(z, r), 1))
f4 = dict(ww=lab(mul(W, W)), ww2=lab(mul(W, W2)), one_plus_w=lab(add(ONE, W)), one_plus_one=lab(add(ONE, ONE)),
          w_plus_w2=lab(add(W, W2)), w_cubed=lab(mul(mul(W, W), W)))
log("   F4: %s" % f4); res["F4"] = f4
def qorder(u):
    x, n = u, 1
    while x != ONE: x = mul(x, u); n += 1
    return n
log("   multiplicative orders in H: w=(1+i+j+k)/2 -> %d, w2=(-1+i+j+k)/2 -> %d" % (qorder(W), qorder(W2)))

# ---- 5. groups (H/2H)^* and (H/P^3)^*
def unit_group(k):
    reps = [r for r in classes(big, k) if not in_Pk(r, 1)]
    def idx(z): return next(i for i, r in enumerate(reps) if in_Pk(sub(z, r), k))
    n = len(reps); mt = [[idx(mul(reps[a], reps[b])) for b in range(n)] for a in range(n)]
    e = idx(ONE)
    def order(a):
        x, m = a, 1
        while x != e: x = mt[x][a]; m += 1
        return m
    ords = Counter(order(a) for a in range(n))
    centre = [a for a in range(n) if all(mt[a][b] == mt[b][a] for b in range(n))]
    uimg = {idx(u) for u in UNITS}
    out_inv = [a for a in centre if a not in uimg and order(a) == 2]
    return dict(order=n, element_orders=dict(sorted(ords.items())), centre=len(centre), unit_image=len(uimg),
                central_involutions_outside=len(out_inv))
for k in (2, 3):
    g = unit_group(k); res["group_k%d" % k] = g
    log("5. (H/P^%d)^*: %s" % (k, g))
LOG.close()
json.dump(res, open(os.path.join(HERE, "verify_hurwitz-24cell_0.json"), "w"), indent=1, default=str)
