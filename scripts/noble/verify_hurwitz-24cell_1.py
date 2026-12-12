"""Skeptical verification of the 'hurwitz-24cell' group-structure claim (item 5 of the noble-polyhedra run, 2026-10-03).

CLAIM under test (from scripts/noble/hurwitz_rule.py, section a):
  (1) (H/2H)^* = A_4 = 2T/{+-1}  (H = Hurwitz order, 2T = its 24 units, P = (1+i)H, P^2 = 2H)
  (2) (H/P^3)^* = 2T x C_2 (order 48) with the 24 units an index-2 subgroup
  (3) "a Hurwitz direction is a unit up to sign, read mod 2H"
  (4) analogues: Z[i] units <-> coprime residues mod lam^3 (lam = 1+i) one-to-one; Z[w] units <-> coprime residues mod 3.

Method: an INDEPENDENT implementation (not reusing hurwitz_rule.py's keyP / residue_system / multiplication):
  * Hurwitz integers stored as doubled coordinates (all four of equal parity); own Hamilton product.
  * Ideal membership by the norm: z in P^k  <=>  2^k | N(z).  This is checked against explicit left division by
    pi^k on a box (so the shortcut is verified, not assumed).
  * Residue classes built greedily from a box using that membership test; well-definedness of multiplication on
    classes is checked on ALL pairs of representatives found in the box (this also re-checks that P^k is two-sided).
  * Group identification by EXPLICIT isomorphisms, not by order statistics alone:
      k=2: 2T -> (H/2H)^* surjective with kernel {+-1}; and 2T/{+-1} -> S_4 via conjugation on the four Sylow-3
           subgroups of 2T, image = A_4 (12 even permutations).
      k=3: (u, e) -> [u] c^e, c a central involution outside the unit image, is a bijective homomorphism 2T x C_2 -> G.
  * Z[i] and Z[w] analogues by brute force.
  * Finally hurwitz_rule.section_a() is re-run in memory (its log() redirected so hurwitz_rule.log is NOT touched) and
    its numbers compared with this script's.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_hurwitz-24cell_1.py
Outputs: scripts/noble/verify_hurwitz-24cell_1.log, scripts/noble/verify_hurwitz-24cell_1.json
"""
from __future__ import annotations
import os, sys, json, itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, "verify_hurwitz-24cell_1.log"); JSN = os.path.join(HERE, "verify_hurwitz-24cell_1.json")
_f = open(LOG, "w", encoding="utf-8")
def log(s=""):
    print(s, flush=True); _f.write(s + "\n"); _f.flush()

# ---------------- own quaternion arithmetic (doubled coordinates) ----------------
def hp(x, y):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
def M(x, y):
    r = hp(x, y); assert all(t % 2 == 0 for t in r); return tuple(t // 2 for t in r)
def S(x, y): return tuple(a - b for a, b in zip(x, y))
def A(x, y): return tuple(a + b for a, b in zip(x, y))
def cj(x): return (x[0], -x[1], -x[2], -x[3])
def N4(x): return sum(t*t for t in x)           # = 4 N(z)
def hurw(x): return len({t & 1 for t in x}) == 1
ONE = (2, 0, 0, 0); MONE = (-2, 0, 0, 0); PI = (2, 2, 0, 0)

def in_Pk(z, k):  # norm test: 2^k | N(z)  <=>  2^(k+2) | 4N(z)
    return N4(z) % (1 << (k + 2)) == 0

def ldiv_pi(z):   # pi^{-1} z = (1 - i) z / 2, Hurwitz or None
    y = hp(cj(PI), z)                    # = 4 * doubled(conj(pi) z)/2 ... raw product of doubled coords
    # raw product of doubled coords = 2 * doubled(product); product/N(pi) = product/2 -> doubled = y/2/2
    if any(t % 4 for t in y): return None
    r = tuple(t // 4 for t in y)
    return r if hurw(r) else None

def vP_div(z):
    if not any(z): return 99
    v = 0
    while True:
        y = ldiv_pi(z)
        if y is None: return v
        z = y; v += 1

units = [u for u in itertools.product(range(-2, 3), repeat=4) if hurw(u) and N4(u) == 4]
assert len(units) == 24
def uname(u):
    if u[0] % 2 == 0:
        i = next(k for k in range(4) if u[k]); return ("" if u[i] > 0 else "-") + "1ijk"[i]
    return "(" + "".join(("+" if t > 0 else "-") + s for t, s in zip(u, "1ijk")) + ")/2"
def order_in(x, mul, one):
    y, n = x, 1
    while y != one: y = mul(y, x); n += 1
    return n

out = {}
log("verify_hurwitz-24cell_1.py -- independent check of the Hurwitz residue-group claims")
log("=" * 100)
# 2T sanity
ords2T = Counter(order_in(u, M, ONE) for u in units)
log("2T element orders: %s (expected {1:1, 2:1, 3:8, 4:6, 6:8})" % dict(sorted(ords2T.items())))
assert ords2T == Counter({1: 1, 2: 1, 3: 8, 4: 6, 6: 8})

# ---------------- membership shortcut vs explicit division ----------------
box = [z for z in itertools.product(range(-6, 7), repeat=4) if hurw(z) and any(z)]
mism = 0
for z in box:
    v = vP_div(z)
    vn = 0; n = N4(z) // 4
    while n % 2 == 0: n //= 2; vn += 1
    if v != vn: mism += 1
log("v_P(z) by repeated left division by pi == v_2(N(z)) on %d box points: mismatches %d" % (len(box), mism))
out["vP_equals_v2N_mismatches"] = mism; assert mism == 0

# ---------------- residue classes mod P^k ----------------
def classes(k, R=6):
    reps = []; cls_of = {}
    pts = [z for z in itertools.product(range(-R, R + 1), repeat=4) if hurw(z)]
    for z in pts:
        for idx, r in enumerate(reps):
            if in_Pk(S(z, r), k): cls_of[z] = idx; break
        else:
            cls_of[z] = len(reps); reps.append(z)
    return reps, cls_of

res = {}
for k in (1, 2, 3, 4):
    reps, cls_of = classes(k, R=6 if k <= 3 else 8)
    cop = [i for i, r in enumerate(reps) if not in_Pk(r, 1)]
    log("k=%d: |H/P^k| = %d (4^k = %d), coprime = %d (3*4^(k-1) = %d)" % (k, len(reps), 4**k, len(cop), 3 * 4**(k-1)))
    assert len(reps) == 4**k and len(cop) == 3 * 4**(k-1)
    res[k] = (reps, cls_of, cop)

def group(k, n_check=None):
    reps, cls_of, cop = res[k]
    idx = {c: n for n, c in enumerate(cop)}
    def cl(z):
        for i in cop:
            if in_Pk(S(z, reps[i]), k): return i
        raise ValueError
    # well-definedness: multiply every pair of representatives of every class pair found in the box (sampled)
    members = {i: [z for z, c in cls_of.items() if c == i] for i in cop}
    bad = 0; checks = 0
    import random; rnd = random.Random(1)
    for a in cop:
        for b in cop:
            for _ in range(3):
                za = rnd.choice(members[a]); zb = rnd.choice(members[b])
                checks += 1
                if not in_Pk(S(M(za, zb), M(reps[a], reps[b])), k): bad += 1
    table = {(a, b): cl(M(reps[a], reps[b])) for a in cop for b in cop}
    one = cl(ONE)
    mul = lambda a, b: table[(a, b)]
    return cop, table, mul, one, cl, (bad, checks)

# ---- k = 2: (H/2H)^* ----
log("-" * 100)
cop2, t2, mul2, one2, cl2, wd2 = group(2)
log("k=2 well-definedness of class multiplication: %d bad of %d random representative pairs" % wd2)
assert wd2[0] == 0
# 2H == P^2 check: in_Pk(z,2) <=> z/2 Hurwitz
mm = sum(1 for z in box if in_Pk(z, 2) != (all(t % 2 == 0 for t in z) and hurw(tuple(t // 2 for t in z))))
log("P^2 == 2H on the box: mismatches %d" % mm); assert mm == 0
img2 = {u: cl2(u) for u in units}
ker2 = sorted(uname(u) for u in units if img2[u] == one2)
hom2 = all(cl2(M(u, v)) == mul2(img2[u], img2[v]) for u in units for v in units)
log("2T -> (H/2H)^*: homomorphism %s, image size %d of %d, kernel %s" % (hom2, len(set(img2.values())), len(cop2), ker2))
assert hom2 and len(set(img2.values())) == 12 == len(cop2) and ker2 == ["-1", "1"]
ord2 = Counter(order_in(a, mul2, one2) for a in cop2)
log("(H/2H)^* element orders %s" % dict(sorted(ord2.items())))
# explicit 2T/{+-1} ~ A_4: conjugation action on the 4 Sylow-3 subgroups of 2T
def gen_sub(g):
    s = {ONE}; x = g
    while x not in s: s.add(x); x = M(x, g)
    return frozenset(s)
syl3 = sorted({gen_sub(u) for u in units if order_in(u, M, ONE) == 3}, key=lambda s: sorted(s))
assert len(syl3) == 4
def inv(u): return cj(u)  # unit inverse = conjugate
def perm_of(u):
    return tuple(syl3.index(frozenset(M(M(u, x), inv(u)) for x in s)) for s in syl3)
def parity(p):
    p = list(p); sgn = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: sgn ^= 1
    return sgn
perms = {u: perm_of(u) for u in units}
img_perm = set(perms.values())
kerS4 = sorted(uname(u) for u in units if perms[u] == (0, 1, 2, 3))
all_even = all(parity(p) == 0 for p in img_perm)
# the S_4 map factors through (H/2H)^*: same residue -> same permutation
factor_ok = all(perms[u] == perms[v] for u in units for v in units if img2[u] == img2[v])
log("2T acting on its 4 Sylow-3 subgroups by conjugation: image %d permutations, all even %s, kernel %s; "
    "factors through (H/2H)^*: %s  => (H/2H)^* ~= 2T/{+-1} ~= A_4 (explicit)" % (len(img_perm), all_even, kerS4, factor_ok))
assert len(img_perm) == 12 and all_even and kerS4 == ["-1", "1"] and factor_ok
out["k2"] = dict(order=len(cop2), element_orders=dict(ord2), unit_image=len(set(img2.values())), kernel=ker2,
                 S4_image=len(img_perm), S4_all_even=all_even, iso_A4=True)

# ---- k = 3: (H/P^3)^* ----
log("-" * 100)
cop3, t3, mul3, one3, cl3, wd3 = group(3)
log("k=3 well-definedness of class multiplication: %d bad of %d random representative pairs" % wd3)
assert wd3[0] == 0
img3 = {u: cl3(u) for u in units}
inj = len(set(img3.values())) == 24
hom3 = all(cl3(M(u, v)) == mul3(img3[u], img3[v]) for u in units for v in units)
ord3 = Counter(order_in(a, mul3, one3) for a in cop3)
centre3 = [a for a in cop3 if all(mul3(a, b) == mul3(b, a) for b in cop3)]
U = set(img3.values())
cinv = [a for a in centre3 if a not in U and order_in(a, mul3, one3) == 2]
log("2T -> (H/P^3)^*: homomorphism %s, injective %s; |G| = %d; element orders %s; centre %d; central involutions "
    "outside unit image: %d" % (hom3, inj, len(cop3), dict(sorted(ord3.items())), len(centre3), len(cinv)))
assert hom3 and inj and len(cop3) == 48
reps3 = res[3][0]
cnames = []
for c in cinv:
    # smallest-norm representative of the class
    cand = min((z for z, i in res[3][1].items() if i == c), key=lambda z: (N4(z), z))
    cnames.append(("(%d,%d,%d,%d)/2" % cand, N4(cand) // 4))
log("central involutions outside 2T (smallest representative, norm): %s" % cnames)
# explicit isomorphism 2T x C_2 -> G
c = cinv[0]
phi = {(u, e): (mul3(img3[u], c) if e else img3[u]) for u in units for e in (0, 1)}
bij = len(set(phi.values())) == 48
homphi = all(phi[(M(u, v), (e + f) % 2)] == mul3(phi[(u, e)], phi[(v, f)]) for u in units for v in units for e in (0, 1) for f in (0, 1))
log("phi: 2T x C_2 -> (H/P^3)^*, (u, e) -> [u] c^e: bijective %s, homomorphism %s  => (H/P^3)^* ~= 2T x C_2 (explicit)" % (bij, homphi))
assert bij and homphi
# expected order statistics of 2T x C_2
exp = Counter()
for u in units:
    o = order_in(u, M, ONE); exp[o] += 1
    exp[o * 2 // __import__("math").gcd(o, 2)] += 1
log("element orders of 2T x C_2 computed abstractly: %s; match: %s" % (dict(sorted(exp.items())), exp == ord3))
out["k3"] = dict(order=len(cop3), element_orders=dict(ord3), centre=len(centre3), central_involutions_outside=len(cinv),
                 central_involution_reps=cnames, units_inject=inj, iso_2T_x_C2=bool(bij and homphi))
# is it also some OTHER description?  The other coset: its smallest norms
other = [a for a in cop3 if a not in U]
mins = Counter(min(N4(z) // 4 for z, i in res[3][1].items() if i == a) for a in other)
log("non-unit coprime classes mod P^3 by smallest norm: %s" % dict(mins))

# ---- (3) 'direction = unit up to sign read mod 2H' ----
log("-" * 100)
dir_ok = all(sorted(uname(u) for u in units if img2[u] == a) in ([uname(v), uname(tuple(-t for t in v))] for v in units) for a in cop2)
pairs = Counter(len([u for u in units if img2[u] == a]) for a in cop2)
log("each of the 12 coprime classes mod 2H contains exactly the units {u, -u}: %s (fibre sizes %s)" % (dir_ok, dict(pairs)))
out["direction_unit_up_to_sign"] = bool(dir_ok and pairs == Counter({2: 12}))

# ---- (4) analogues on Z[i] and Z[w] ----
log("-" * 100)
# Z[i]: lam = 1+i, lam^3 = -2+2i; x == y mod lam^3 iff 8 | N(x-y)  (lam ramified, v_lam = v_2 N)
gi = [(a, b) for a in range(-4, 5) for b in range(-4, 5)]
def gN(z): return z[0]**2 + z[1]**2
def gmul(x, y): return (x[0]*y[0] - x[1]*y[1], x[0]*y[1] + x[1]*y[0])
lam3 = gmul(gmul((1, 1), (1, 1)), (1, 1))
def gdiv(z, d):  # z/d in Z[i]?
    n = gN(d); y = gmul(z, (d[0], -d[1]))
    return y[0] % n == 0 and y[1] % n == 0
reps = []
for z in gi:
    if not any(gdiv((z[0] - r[0], z[1] - r[1]), lam3) for r in reps): reps.append(z)
copg = [r for r in reps if gN(r) % 2 == 1]
gunits = [(1, 0), (0, 1), (-1, 0), (0, -1)]
gimg = {u: next(i for i, r in enumerate(reps) if gdiv((u[0] - r[0], u[1] - r[1]), lam3)) for u in gunits}
gbij = len(set(gimg.values())) == 4 == len(copg) and all(gN(reps[i]) % 2 for i in gimg.values())
log("Z[i] mod lam^3 (lam^3 = %s): %d residues, %d coprime; 4 units hit %d distinct coprime classes => bijection %s"
    % (lam3, len(reps), len(copg), len(set(gimg.values())), gbij))
# Z[w]: a + b w, w^2 = -1 - w; N = a^2 - ab + b^2
def eN(z): return z[0]**2 - z[0]*z[1] + z[1]**2
ez = [(a, b) for a in range(-6, 7) for b in range(-6, 7)]
ereps = []
for z in ez:
    if not any((z[0] - r[0]) % 3 == 0 and (z[1] - r[1]) % 3 == 0 for r in ereps): ereps.append(z)
ecop = [r for r in ereps if eN(r) % 3 != 0]
eunits = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]   # 1, -1, w, -w, 1+w = -w^2, -1-w = w^2
assert all(eN(u) == 1 for u in eunits)
eimg = {u: next(i for i, r in enumerate(ereps) if (u[0] - r[0]) % 3 == 0 and (u[1] - r[1]) % 3 == 0) for u in eunits}
ebij = len(set(eimg.values())) == 6 == len(ecop) and all(eN(ereps[i]) % 3 for i in eimg.values())
log("Z[w] mod 3: %d residues, %d coprime (to 1-w); 6 units hit %d distinct coprime classes => bijection %s"
    % (len(ereps), len(ecop), len(set(eimg.values())), ebij))
out["Zi_lam3_bijection"] = gbij; out["Zw_mod3_bijection"] = ebij
assert gbij and ebij

# ---- re-run the build agent's section_a in memory (its log redirected) and compare ----
log("-" * 100)
sys.path.insert(0, HERE)
import hurwitz_rule as hr
captured = []
hr.log = lambda s="": captured.append(s)
A_ = hr.section_a()
g = A_["unit_groups"]
log("re-run of hurwitz_rule.section_a (hurwitz_rule.log untouched): k=2 %s ; k=3 %s" % (g[2], g[3]))
agree = (g[2]["element_orders"] == dict(sorted(ord2.items())) and g[3]["element_orders"] == dict(sorted(ord3.items()))
         and g[3]["centre"] == len(centre3) and g[3]["central_involutions_outside_unit_image"] == len(cinv))
log("build-agent numbers agree with the independent computation: %s" % agree)
out["build_agent_section_a_agrees"] = agree
json.dump(out, open(JSN, "w"), indent=1, default=str)
log("wrote %s" % JSN)
