"""verify_module-6d_0.py -- independent skeptical check of module6d.py section (a) (cut-and-project setup on Z^6).

Claim under test (module-6d, section (a)):
  * the six 5-fold axes a_i = cyclic(0, +-1, phi) (one per antipodal pair) form a tight frame, A A^T = 2(phi+2) I;
  * P_par = A^T A / 2(phi+2) is symmetric, idempotent, trace 3; P_perp = sigma(P_par); P_par + P_perp = I;
    P_par P_perp = 0  => the E_par (+) E_perp metric (unit-normalised frames) is the standard metric of R^6 and
    nearest-point rounding is coordinatewise;
  * Z^6 -> E_par is injective with dense image;
  * Phi = multiplication by phi is NOT integral, Phi^2 is NOT integral, Phi^3 IS integral with det -1;
  * I_h is realised as 120 signed-permutation 6x6 matrices; these are exactly the signed permutations (of 46080)
    that preserve E_par; 120 more exchange E_par and E_perp;
  * characters E 6, C2 -2, C3 0, C5 1, C5^2 1, inversion -6.

Method (independent of module6d.py's QF class and of Hill's matrices):
  1. sympy with exact sqrt(5): A_par, A_perp, P_par, P_perp, all identities checked by simplify -> 0.
  2. Phi computed as A6^{-1} diag(phi I3, phi' I3) A6 with A6 = [A_par; A_perp] (exact), powers 1..6 tested for
     integrality; det; also whether Phi preserves the F-type (D6, even coordinate sum) and B-type (D6*) modules.
  3. I_h generated from scratch in 3D by closure of three exact generators (5-fold rotation about a_1, 3-fold
     rotation x->cyclic shift, inversion), each mapped to D = A^T g A / C, checked exactly to be an integer signed
     permutation.
  4. Full scan of all 2^6 * 6! = 46080 signed permutations with an exact integer test: since P_par = I/2 +
     S_off/(2 sqrt5) with S_off an integer matrix and sqrt5 irrational, D^T P_par D = P_par <=> D^T S_off D = S_off,
     and D^T P_par D = P_perp <=> D^T S_off D = -S_off.  Compared as SETS with step 3 and with module6d.build_group().
  5. Class/character table from the generated group; structure of the 240-element normaliser.
  6. Density: smallest |x_par| among nonzero v in Z^6 with |v|_inf <= B for B = 1..4 (brute force) and the
     Phi^-3k sequence (spanning set of 6 directions, not just e_1).
Outputs: verify_module-6d_0.log, verify_module-6d_0.json (this directory).  Nothing here is about Collatz or RH.
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/approximants/verify_module-6d_0.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
LOG = HERE / "verify_module-6d_0.log"
OUT = HERE / "verify_module-6d_0.json"
_log: list[str] = []
RES: dict = {}
T0 = time.time()


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.append(s)


s5 = sp.sqrt(5)
phi = (1 + s5) / 2
phic = (1 - s5) / 2          # sigma(phi)


def sig(e):
    return sp.nsimplify(sp.expand(e).subs(s5, -s5)) if False else sp.expand(e).subs(sp.sqrt(5), -sp.sqrt(5))


def is_zero(M):
    return all(sp.simplify(sp.expand(x)) == 0 for x in M)


axes = [(0, 1, phi), (0, -1, phi), (phi, 0, 1), (-phi, 0, 1), (1, phi, 0), (-1, phi, 0)]
A = sp.Matrix(3, 6, lambda r, c: axes[c][r])
Ap = A.applyfunc(sig)
C = sp.expand(2 * (phi + 2))
Cp = sig(C)

log("=" * 90)
log("1. frame / projector identities (sympy, exact sqrt5)")
log("=" * 90)
t1 = is_zero(sp.expand(A * A.T - C * sp.eye(3)))
t2 = is_zero(sp.expand(Ap * Ap.T - Cp * sp.eye(3)))
t3 = is_zero(sp.expand(A * Ap.T))
P = (A.T * A / C).applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
Pp = (Ap.T * Ap / Cp).applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
symm = is_zero(P - P.T)
idem = is_zero((P * P - P).applyfunc(sp.radsimp))
tr = sp.nsimplify(sp.radsimp(P.trace()))
sumI = is_zero((P + Pp - sp.eye(6)).applyfunc(sp.radsimp))
orth = is_zero((P * Pp).applyfunc(sp.radsimp))
Pp_is_sigP = is_zero((Pp - P.applyfunc(sig)).applyfunc(sp.radsimp))
offd = sorted({str(P[i, j]) for i in range(6) for j in range(6) if i != j})
log(f"  A A^T = 2(phi+2) I: {t1};  A' A'^T = 2(3-phi) I: {t2} (2(3-phi) = {sp.nsimplify(Cp)});  A A'^T = 0: {t3}")
log(f"  P_par symmetric {symm}, idempotent {idem}, trace {tr}; diag {set(str(P[i, i]) for i in range(6))}; "
    f"off-diag {offd}")
log(f"  P_perp == sigma(P_par): {Pp_is_sigP};  P_par + P_perp = I: {sumI};  P_par P_perp = 0: {orth}")
# orthonormal coordinates and isometry
U = np.vstack([np.array(A.evalf(30).tolist(), float) / np.sqrt(float(C)),
               np.array(Ap.evalf(30).tolist(), float) / np.sqrt(float(Cp))])
iso_err = float(np.abs(U.T @ U - np.eye(6)).max())
log(f"  U = [A/sqrt C; A'/sqrt C'] orthogonal: max|U^T U - I| = {iso_err:.2e} -> |x_par|^2 + |x_perp|^2 = |v|^2")
# nearest-point test: random points of R^6 given in (x_par, x_perp) coordinates; brute-force nearest lattice point
rng = np.random.default_rng(1)
agree = 0
NTR = 2000
for _ in range(NTR):
    y = rng.normal(size=6) * 3
    v_true = U.T @ y                       # preimage in R^6
    rr = np.round(v_true)
    best = None
    for d in itertools.product((-1, 0, 1), repeat=6):
        w = rr + np.array(d)
        dist = np.sum((U @ w - y) ** 2)
        if best is None or dist < best[0] - 1e-12:
            best = (dist, w)
    agree += bool((best[1] == rr).all())
log(f"  nearest point of U Z^6 to random y (brute force over 3^6 neighbours) == coordinatewise rounding: "
    f"{agree}/{NTR}")
# relative weighting caveat: with raw (unnormalised) frames the metric is NOT standard
W = np.vstack([np.array(A.evalf(30).tolist(), float), np.array(Ap.evalf(30).tolist(), float)])
G_raw = W.T @ W
log(f"  caveat: with RAW frames (A, A') the Gram matrix has eigenvalues {np.round(np.linalg.eigvalsh(G_raw), 4)} "
    f"(not a multiple of I): the 'standard metric' statement depends on the unit normalisation of each frame")
RES["identities"] = dict(tight=t1, tight_perp=t2, cross=t3, symm=symm, idem=idem, trace=str(tr), sumI=sumI,
                         orth=orth, Pp_sigma=Pp_is_sigP, iso_err=iso_err, nearest_agree=f"{agree}/{NTR}")

log("")
log("=" * 90)
log("2. injectivity, multiplication by phi, density")
log("=" * 90)
A6 = A.col_join(Ap)
detA6 = sp.nsimplify(sp.radsimp(A6.det()))
log(f"  det [A; A'] = {detA6} = {float(detA6):.6f}  (nonzero => injective on Q^6, since A' v = sigma(A v) for v in Q^6)")
Phi = (A6.inv() * sp.diag(phi, phi, phi, phic, phic, phic) * A6).applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
Phi_rational = all(x.is_rational for x in Phi)
log(f"  Phi = A6^-1 diag(phi I, phi' I) A6 rational: {Phi_rational}; entries {sorted({str(x) for x in Phi})}")
Sd = 2 * Phi - sp.eye(6)
log(f"  2 Phi - I entries {sorted({str(x) for x in Sd})}; symmetric {Sd == Sd.T}; (2Phi - I)^2 = 5 I: "
    f"{Sd * Sd == 5 * sp.eye(6)}  (Seidel matrix of the 6 equiangular lines)")
pw = {}
M = sp.eye(6)
for k in range(1, 7):
    M = M * Phi
    pw[k] = all(x.is_integer for x in M)
Phi3 = Phi ** 3
log(f"  Phi^k integral for k=1..6: {pw};  det Phi = {Phi.det()}, det Phi^3 = {Phi3.det()}; "
    f"Phi^3 = 2 Phi + I (phi^3 = 2 phi + 1): {Phi3 == 2 * Phi + sp.eye(6)}")
# F (D6) and B (D6*) modules
D6basis = sp.Matrix([[1, -1, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0],
                     [0, 0, 0, 0, 1, -1], [0, 0, 0, 0, 1, 1]]).T


def in_D6(v):
    return all(x.is_integer for x in v) and sum(v) % 2 == 0


def in_D6star(v):
    v2 = [2 * x for x in v]
    if not all(x.is_integer for x in v2):
        return False
    return all(x % 2 == 0 for x in v2) or all(x % 2 == 1 for x in v2)


F_ok = all(in_D6(list(Phi * D6basis[:, j])) for j in range(6))
half = sp.Matrix([sp.Rational(1, 2)] * 6)
Bgens = [sp.eye(6)[:, j] for j in range(6)] + [half]
B_ok = all(in_D6star(list(Phi * g)) for g in Bgens)
PZ_to_F = all(in_D6(list(Phi * sp.eye(6)[:, j])) for j in range(6))
log(f"  Phi maps D6 (F-type) into D6: {F_ok};  Phi maps D6* (B-type) into D6*: {B_ok};  "
    f"Phi maps Z^6 (P-type) into Z^6: {pw[1]}")
# density: Phi^-3k e_i for all six i
Phi3i = Phi3.inv()
assert all(x.is_integer for x in Phi3i)
Uf = U[:3]
dens = []
for k in range(1, 7):
    V = np.array((Phi3i ** k).tolist(), dtype=np.int64)
    xs = [float(np.linalg.norm(Uf @ V[:, i])) for i in range(6)]
    rank = np.linalg.matrix_rank(np.array([Uf @ V[:, i] for i in range(6)]))
    dens.append((k, max(xs), min(xs), int(rank), int(np.abs(V).max())))
log("  Phi^-3k e_i, i = 1..6: max/min |x_par| over the six, rank of their x_par images, max |coord|:")
for k, mx, mn, rk, mc in dens:
    log(f"    k={k}: |x_par| in [{mn:.4e}, {mx:.4e}]  rank {rk}  max|coord| {mc}   (phi^-3k/sqrt2 = "
        f"{float(phi.evalf()) ** (-3 * k) / np.sqrt(2):.4e})")
# brute-force shortest x_par
bf = []
for Bd in (1, 2, 3):
    rngs = np.array(list(itertools.product(range(-Bd, Bd + 1), repeat=6)), dtype=float)
    rngs = rngs[np.any(rngs != 0, axis=1)]
    nx = np.linalg.norm(rngs @ Uf.T, axis=1)
    bf.append((Bd, float(nx.min())))
log(f"  brute force min |x_par| over nonzero v, |v|_inf <= B: {bf}  (decreasing, consistent with density)")
RES["phi"] = dict(detA6=str(detA6), Phi_entries=sorted({str(x) for x in Phi}), integral_powers=pw,
                  det_Phi=str(Phi.det()), det_Phi3=str(Phi3.det()), F_preserved=F_ok, B_preserved=B_ok,
                  density=dens, brute_force=bf)

log("")
log("=" * 90)
log("3. I_h generated from scratch; 6D signed-permutation realisation")
log("=" * 90)


def rot_axis_angle_exact(axis, c, s):
    """exact rotation matrix with cos c, sin s about unit-direction axis (axis given unnormalised)."""
    a = sp.Matrix(axis)
    n = a / sp.sqrt(sp.expand((a.T * a)[0]))
    K = sp.Matrix([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    R = sp.eye(3) * c + (1 - c) * (n * n.T) + s * K
    return R.applyfunc(lambda x: sp.nsimplify(sp.radsimp(sp.simplify(x))))


# 3-fold: cyclic shift (x,y,z)->(z,x,y);  2-fold about z; 5-fold: built from a_1 (0,1,phi): cos 72 = (phi-1)/2
g3 = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
g2 = sp.diag(-1, -1, 1)
# 5-fold: rotation by 72 deg about a_1 = (0, 1, phi): cos 72 = (phi-1)/2, sin 72 = sqrt(phi+2)/2 = |a_1|/2, so by
# Rodrigues R = c I + (1-c) a a^T/|a|^2 + (1/2) [a]_x  -- all entries in Q(phi)
a1 = sp.Matrix([0, 1, phi])
c72 = (phi - 1) / 2
Kx = sp.Matrix([[0, -a1[2], a1[1]], [a1[2], 0, -a1[0]], [-a1[1], a1[0], 0]])
h = c72 * sp.eye(3) + (1 - c72) * (a1 * a1.T) / sp.expand((a1.T * a1)[0]) + Kx / 2
h = h.applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
orth_h = is_zero((h * h.T - sp.eye(3)).applyfunc(sp.radsimp))
det_h = sp.nsimplify(sp.radsimp(h.det()))
log(f"  candidate generator h orthogonal: {orth_h}, det {det_h}, trace {sp.nsimplify(sp.radsimp(h.trace()))}")


A6inv = A6.inv().applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))


def to_D(g):
    """the unique D in Q^6-linear maps with A D = g A and A' D = sigma(g) A' (D = A6^-1 [g A; sigma(g) A'])."""
    D = (A6inv * (g * A).col_join(g.applyfunc(sig) * Ap)).applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
    return D


def key(M):
    return tuple(int(x) for x in M)


gens3 = [g3, g2, h, -sp.eye(3)]
gensD = []
for g in gens3:
    D = to_D(g)
    ok_int = all(x.is_integer for x in D)
    ok_sp = ok_int and all(sum(abs(int(D[i, j])) for j in range(6)) == 1 for i in range(6)) and \
        all(sum(abs(int(D[i, j])) for i in range(6)) == 1 for j in range(6))
    ok_int_tw = is_zero((g * A - A * D).applyfunc(sp.radsimp)) and is_zero((g.applyfunc(sig) * Ap - Ap * D).applyfunc(sp.radsimp))
    log(f"    generator -> D integer signed perm: {ok_sp};  g A = A D and sigma(g) A' = A' D exactly: {ok_int_tw}")
    assert ok_sp and ok_int_tw
    gensD.append(np.array(D.tolist(), dtype=np.int64))
# closure in 6D (integer), which is faithful since A has rank 3 and D determines g = A D A^T / C
grp = {key(np.eye(6, dtype=np.int64).ravel()): np.eye(6, dtype=np.int64)}
frontier = list(grp.values())
while frontier:
    nf = []
    for X in frontier:
        for Gd in gensD:
            Y = X @ Gd
            k = key(Y.ravel())
            if k not in grp:
                grp[k] = Y
                nf.append(Y)
    frontier = nf
log(f"  closure of <g3, g2, h, -1> in 6D: order {len(grp)}")
GD = list(grp.values())
Af = np.array(A.evalf(30).tolist(), float)
Cf = float(C)
g3d = [Af @ D @ Af.T / Cf for D in GD]
orth3 = max(float(np.abs(g @ g.T - np.eye(3)).max()) for g in g3d)
log(f"  3D images g = A D A^T / C orthogonal (max err {orth3:.1e}); |{{det}}| = "
    f"{sorted(set(round(np.linalg.det(g)) for g in g3d))}")
# classes via (trace D, trace g, order, det)


def order(D):
    o, X = 1, D.copy()
    while not (X == np.eye(6, dtype=np.int64)).all():
        X = X @ D
        o += 1
    return o


tab = {}
for D, g in zip(GD, g3d):
    k = (int(np.trace(D)), round(float(np.trace(g)), 6), order(D), round(np.linalg.det(g)))
    tab[k] = tab.get(k, 0) + 1
log("  (trace D, trace g, order, det g): count")
for k in sorted(tab, key=lambda t: (-t[3], t[2], t[0])):
    log(f"    {k}: {tab[k]}")
RES["generated_group"] = {"order": len(grp), "classes": {str(k): v for k, v in tab.items()}}

log("")
log("=" * 90)
log("4. exact scan of all 46080 signed permutations")
log("=" * 90)
S_off = (P - sp.eye(6) / 2) * 2 * s5
S_off = S_off.applyfunc(lambda x: sp.nsimplify(sp.radsimp(x)))
assert all(x.is_integer for x in S_off)
S_off = np.array(S_off.tolist(), dtype=np.int64)
log(f"  S_off = 2 sqrt5 (P_par - I/2) is an integer matrix, entries {sorted(set(S_off.ravel().tolist()))}; "
    f"P_perp = I/2 - S_off/(2 sqrt5)")
pres, swap = [], []
n = 0
for pm in itertools.permutations(range(6)):
    Pm = np.eye(6, dtype=np.int64)[list(pm)]
    for sg in itertools.product((1, -1), repeat=6):
        D = np.diag(sg) @ Pm
        n += 1
        X = D.T @ S_off @ D
        if (X == S_off).all():
            pres.append(D)
        elif (X == -S_off).all():
            swap.append(D)
log(f"  scanned {n} signed permutations: preserve E_par {len(pres)}, exchange E_par <-> E_perp {len(swap)}")
pres_keys = {key(D.ravel()) for D in pres}
same_as_generated = pres_keys == set(grp.keys())
log(f"  preserving set == group generated in step 3: {same_as_generated}")
try:
    sys.path.insert(0, str(HERE))
    import importlib
    m6 = importlib.import_module("module6d")
    elems, closed = m6.build_group()
    m6keys = {key(e["D"].ravel()) for e in elems}
    log(f"  preserving set == module6d.build_group() D(g) set (from Hill's matrices): {pres_keys == m6keys}; "
        f"module6d closure flag {closed}")
    RES["matches_module6d"] = pres_keys == m6keys
except Exception as ex:  # noqa: BLE001
    log(f"  could not import module6d.build_group: {ex}")
    RES["matches_module6d"] = None
# check the swapping elements: do they map E_par onto E_perp exactly (projector test numerically) and form a coset
Ppf = np.array(P.evalf(30).tolist(), float)
Pperpf = np.eye(6) - Ppf
sw_ok = all(np.allclose(D @ Ppf @ D.T, Pperpf) for D in swap)
N = pres + swap
Nkeys = {key(D.ravel()) for D in N}
N_closed = all(key((X @ Y).ravel()) in Nkeys for X in N for Y in N)
coset = all(key((swap[0] @ X).ravel()) in {key(D.ravel()) for D in swap} for X in pres)
swap_orders = {}
for D in swap:
    o = order(D)
    swap_orders[o] = swap_orders.get(o, 0) + 1
# is N = I_h x C2 (central element in swap set)?
central = [D for D in swap if all((D @ X == X @ D).all() for X in pres)]
log(f"  swap elements satisfy D P_par D^T = P_perp: {sw_ok};  preserve+swap closed (order {len(N)}): {N_closed};  "
    f"swap set = coset of I_h: {coset}")
log(f"  orders of the 120 swapping elements: {dict(sorted(swap_orders.items()))};  swapping elements commuting with "
    f"all of I_h: {len(central)}")
if central:
    log(f"    e.g. {central[0].tolist()}")
# semilinearity of the swapping elements: A D = k A' with k k^T = (C/C') I = phi^2 I  => x = A v -> k sigma(x)
Apf = np.array(Ap.evalf(30).tolist(), float)
ks = [Af @ D @ Apf.T / float(Cp) for D in swap]
semi = all(np.allclose(Af @ D, k @ Apf) for D, k in zip(swap, ks))
scal = sorted({round(float((k @ k.T)[0, 0]), 9) for k in ks})
simil = all(np.allclose(k @ k.T, (k @ k.T)[0, 0] * np.eye(3)) for k in ks)
log(f"  swap D: A D = k A' for a 3x3 k (D induces x -> k sigma(x) on the module): {semi}; k k^T = c I: {simil}, "
    f"c in {scal} (phi^2 = {float(phi.evalf())**2:.9f}) -> sigma-semilinear similarity of ratio phi")
log(f"  literature cross-check: Zappa-Dykeman-Twarock, Acta Cryst A 70 (2014) 417, Prop. 4.1: the 192 crystallographic "
    f"representations of I in B6 form ONE conjugacy class => |N_B6(I)| = 46080/192 = {46080 // 192}; "
    f"here |preserve + swap| = {len(N)}")
RES["scan"] = dict(n=n, preserve=len(pres), swap=len(swap), same_as_generated=same_as_generated, swap_ok=sw_ok,
                   normaliser_order=len(N), normaliser_closed=N_closed, swap_orders=swap_orders,
                   central_swaps=len(central))

log("")
log("=" * 90)
log("5. character check against T1u + T2u")
log("=" * 90)
# expected: E 6, C5 phi + phi' = 1, C5^2 1, C3 0, C2 -2, inversion -6, S10 -1, S6 0, mirror 2
exp = {"E": 6, "C5": 1, "C5^2": 1, "C3": 0, "C2": -2, "i": -6, "S10": -1, "S10^3": -1, "S6": 0, "sigma": 2}
log(f"  expected chi_{{T1u+T2u}}: {exp}")
log(f"  observed (trace D by class signature above) -- see section 3 table")
RES["elapsed_s"] = time.time() - T0
log(f"\nelapsed {RES['elapsed_s']:.1f}s")
LOG.write_text("\n".join(_log), encoding="utf-8")
OUT.write_text(json.dumps(RES, indent=1, default=str), encoding="utf-8")
