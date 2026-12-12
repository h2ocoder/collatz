"""ITEM 3 (Z[i]) -- injectivity of the resonance map on the Gaussian integers and its exact characterisation.
Square-lattice twin of scripts/bounce/langlands_loop/injectivity_criterion.py + injectivity_rungs.py.

Resonance rule for a split prime p = A + Bi (q = N(p) = A^2 + B^2 = 1 mod 4, A > B > 0), mu = pbar:
    z -> (pbar z + c(z)) / p,   c(z) = smallest-norm representative of -pbar z (mod p)
                              = the element of that class inside the open Voronoi cell pH of pZ[i]
                                (H = unit square (-1/2,1/2)^2; q odd => no lattice point on the boundary),
i.e. z -> round(rho z) with rho = pbar/p, the Voronoi (nearest-point) rounding of a rotation by -2 arg p.

Collisions.  |rho(z - z')| = |z - z'| and each rounding error is < 1/sqrt2, so round(rho z) = round(rho z')
forces |z - z'| < sqrt2, i.e. z' = z + u with u a unit.  For such a pair
    round(rho(z+u)) = round(rho z)  <=>  c(z+u) - c(z) = -pbar u,
a property of the kick table over the q residue classes.  Writing y = c(z) in pH, c(z+u) is the Voronoi
representative of the class of y - pbar u, so the pair collides iff y - pbar u in pH, i.e. iff
    y in pH ∩ (pH + pbar u).
The four units are conjugate under the 4-fold symmetry of the square cell, so
    #collision pairs (z mod p, u) = 4 K,   K := #( Z[i] ∩ pH ∩ (pH + pbar) ).

Integer form.  Put (X, Y) = y pbar = (aA + bB, bA - aB) for y = a + bi: a lattice p-bar Z[i] of index q in Z^2
that projects ONTO Z in each coordinate (gcd(A,B) = 1), with Y = rbar X (mod q), rbar = A B^{-1} (mod q),
rbar^2 = -1.  Then
    y in pH         <=>  |X| < q/2  and  |Y| < q/2
    y + pbar in pH  <=>  |X + T_X| < q/2 and |Y + T_Y| < q/2,   (T_X, T_Y) = pbar^2 = (A^2 - B^2, -2AB).
So pH ∩ (pH + pbar) is an axis-parallel RECTANGLE (not a general parallelogram) in (X, Y) coordinates,
with exactly W_X = q - |A^2 - B^2| = 2 B^2 and W_Y = q - 2AB = (A - B)^2 integers per side:
    W = 2 dist(p, nearest 45-degree ray)^2,    D^2 := min(2 B^2, (A - B)^2) = 2 q sin^2(psi/2) = q (1 - cos psi),
psi = dist(-2 arg p, 90 Z) the folded rotation angle.  Above each integer of the thin strip there is exactly
one lattice point mod q, and the other strip is shorter than q, hence
    K <= D^2,   K even   (y -> -(y + pbar) is a fixed-point-free involution of the rectangle: pbar not in 2Z[i]).
Area / covolume estimate:  E = W_X W_Y / q = 2 B^2 (A - B)^2 / q.

This script
  1. checks the residue map (a, b) -> x = a + b r (mod q), r = -A B^{-1}, is a bijection Z[i]/(p) -> F_q
     (kernel contains p and ip), and validates the vectorised kick against gauss.small_rep (q <= 1000);
  2. computes the kick-table collision count (all four units, all q residues) for EVERY split prime
     5 <= q <= QMAX, vectorised in numpy; checks 4 | coll, equal counts per unit, K even, K <= D^2,
     and the identity K = #(Z[i] ∩ pH ∩ (pH + pbar)) by direct lattice enumeration for q <= 1000;
  3. the exact O(D^2) thin-strip count, cross-checked against the kick table for every prime;
  4. the candidate families F1 (A = B + 1, q = 2k^2+2k+1), F2 (Pell (A-B)^2 - 2B^2 = +-1), F3 (B = 1, q = k^2+1),
     the injective set up to QMAX (list, count, density), rung statistics (is K constant per rung?),
     K vs E, and the fraction of primes with K <= 4;
  5. figure injectivity_square.png, summary injectivity_square.json, log injectivity_square.log.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/injectivity_square.py [QMAX]
"""
import sys, os, math, json, time
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss import mul, add, sub, neg, conj, norm, UNITS, small_rep, gauss_rep, is_prime   # noqa: E402

QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
LOG = open(os.path.join(HERE, "injectivity_square.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.write(s + "\n"); LOG.flush()
t_start = time.time()

# ---------- primes ----------
def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

# ---------- residue map and kick table ----------
def sym(x, q):
    """symmetric residue in (-q/2, q/2) (q odd)."""
    return ((x + (q - 1) // 2) % q) - (q - 1) // 2

def residue_index(a, b, A, B, q):
    """x = a + b r (mod q), r = -A B^{-1}: the isomorphism Z[i]/(p) -> F_q (i -> r)."""
    r = (-A * pow(int(B), -1, int(q))) % q
    return (a + b * r) % q, r

def kick_XY(x, A, B, q):
    """(X, Y) = c(z) pbar for the class x of z: the class of -pbar z is t = -2A x (mod q) [pbar = A - Bi = A - Br = 2A],
    and the unique representative y of class t inside pH has y pbar = (sym(tA), sym(-tB))."""
    t = (-2 * A * x) % q
    return sym(t * A % q, q), sym((-t * B) % q, q)

def XY_to_y(X, Y, A, B, q):
    """y = (X + iY) / pbar = (X + iY) p / q."""
    a = X * A - Y * B; b = X * B + Y * A
    assert np.all(a % q == 0) and np.all(b % q == 0)
    return a // q, b // q

def collision_counts(A, B, q):
    """kick-table collision count for each of the four units u (ordered pairs (z mod p, u), z, z+u both coprime to p)."""
    x = np.arange(1, q, dtype=np.int64)
    X, Y = kick_XY(x, A, B, q)
    # class of the unit u = c + di is c + d r;  collision (x, u)  <=>  kick(x + u) - kick(x) = -pbar u
    #                                              <=>  (X, Y) - (pbar^2 u) in the open square (congruence is automatic)
    r = (-A * pow(int(B), -1, int(q))) % q
    pb2 = (A * A - B * B, -2 * A * B)                      # pbar^2 = (T_X, T_Y)
    out = {}
    for u in UNITS:
        ru = (u[0] + u[1] * r) % q
        x2 = (x + ru) % q
        valid = x2 != 0                                    # z + u must be coprime to p (else it is divided, not kicked)
        T = mul(pb2, u)                                    # pbar^2 u
        X2, Y2 = kick_XY(x2, A, B, q)
        hit = valid & (X2 == X - T[0]) & (Y2 == Y - T[1])
        # equivalent geometric form (no second kick evaluation): |X - T_X| < q/2 and |Y - T_Y| < q/2
        geo = valid & (2 * np.abs(X - T[0]) < q) & (2 * np.abs(Y - T[1]) < q)
        assert np.array_equal(hit, geo), (A, B, q, u)
        out[u] = int(hit.sum())
    return out

def thin_strip_count(A, B, q):
    """exact K = #{(X, Y) in pbar Z[i] : X in J_X, Y in J_Y} by enumerating the thin strip (O(D^2))."""
    TX, TY = A * A - B * B, -2 * A * B
    WX, WY = q - abs(TX), q - abs(TY)
    assert WX == 2 * B * B and WY == (A - B) ** 2
    # integer windows: X in (-q/2, q/2) ∩ (-q/2 - TX, q/2 - TX)
    loX = max(-(q - 1) // 2, -(q - 1) // 2 - TX); hiX = min((q - 1) // 2, (q - 1) // 2 - TX)
    loY = max(-(q - 1) // 2, -(q - 1) // 2 - TY); hiY = min((q - 1) // 2, (q - 1) // 2 - TY)
    assert hiX - loX + 1 == WX and hiY - loY + 1 == WY
    rbar = (A * pow(int(B), -1, int(q))) % q                # Y = rbar X (mod q)
    assert (rbar * rbar + 1) % q == 0
    if WX <= WY:
        xs = np.arange(loX, hiX + 1, dtype=np.int64)
        ys = loY + ((rbar * xs - loY) % q)                  # unique partner in [loY, loY + q)
        ok = ys <= hiY
    else:
        ys = np.arange(loY, hiY + 1, dtype=np.int64)
        xs = loX + (((-rbar) * ys - loX) % q)               # X = -rbar Y (mod q)  (rbar^{-1} = -rbar)
        ok = xs <= hiX
    return int(ok.sum()), min(WX, WY), WX, WY, (loX, hiX, loY, hiY)

def geometric_count(A, B, q):
    """direct enumeration: #{y in Z[i] : y in pH and y + pbar in pH} (open cells)."""
    R = int(math.sqrt(q)) + 3; cnt = 0; pts = []
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            X, Y = a * A + b * B, b * A - a * B
            if 2 * abs(X) < q and 2 * abs(Y) < q:
                X2, Y2 = X + (A * A - B * B), Y - 2 * A * B
                if 2 * abs(X2) < q and 2 * abs(Y2) < q: cnt += 1; pts.append((a, b))
    return cnt, pts

# ======================================================================================================
log(f"# injectivity_square.py  QMAX = {QMAX}   ({time.strftime('%Y-%m-%d %H:%M')})")
split = [int(q) for q in primes_upto(QMAX) if q % 4 == 1]
log(f"split primes 5 <= q <= {QMAX}: {len(split)}")

# ---------- 1. residue map bijection + kick validation (q <= 1000) ----------
small = [q for q in split if q <= 1000]
for q in small:
    A, B = gauss_rep(q); p = (A, B)
    r = (-A * pow(B, -1, q)) % q
    assert (r * r + 1) % q == 0 and (A + B * r) % q == 0 and (-B + A * r) % q == 0      # p and i p in the kernel
    # the q Voronoi representatives (one per class) have q distinct indices
    reps = {small_rep((a, b), p, q) for a in range(q) for b in range(q)} if q <= 200 else None
    if reps is not None:
        assert len(reps) == q
        idx = {(a + b * r) % q for (a, b) in reps}; assert len(idx) == q
    # vectorised kick == gauss.small_rep(-pbar z) for a representative z = (x, 0) of each class
    x = np.arange(1, q, dtype=np.int64); X, Y = kick_XY(x, A, B, q); ka, kb = XY_to_y(X, Y, A, B, q)
    negmu = neg(conj(p))
    for j in range(0, q - 1, max(1, (q - 1) // 60)):
        xx = int(x[j]); ref = small_rep(mul(negmu, (xx, 0)), p, q)
        assert ref == (int(ka[j]), int(kb[j])), (q, xx, ref, (ka[j], kb[j]))
    # and for z = (a, b) with b != 0: class x = a + b r
    for (a, b) in [(1, 1), (2, 3), (-5, 7), (B, -A + 1), (3, -2)]:
        xx = (a + b * r) % q
        if xx == 0: continue
        Xx, Yx = kick_XY(np.array([xx]), A, B, q); ya, yb = XY_to_y(Xx, Yx, A, B, q)
        assert small_rep(mul(negmu, (a, b)), p, q) == (int(ya[0]), int(yb[0])), (q, a, b)
log(f"[1] residue map (a,b) -> a + b r (mod q) is a bijection Z[i]/(p) -> F_q (kernel ∋ p, ip; {len([q for q in small if q <= 200])} primes fully enumerated);"
    f" vectorised kick == gauss.small_rep for all {len(small)} split primes <= 1000: OK")

# ---------- 2. kick-table collisions for every split prime ----------
rows = []
t0 = time.time()
for q in split:
    A, B = gauss_rep(q)
    cu = collision_counts(A, B, q)
    counts = list(cu.values()); coll = sum(counts)
    assert coll % 4 == 0 and len(set(counts)) == 1, (q, cu)
    K = coll // 4
    Kts, D2, WX, WY, win = thin_strip_count(A, B, q)
    assert Kts == K, (q, K, Kts)
    assert K % 2 == 0 and K <= D2, (q, K, D2)
    argp = math.atan2(B, A); alpha = (-2 * argp) % (2 * math.pi)
    psi = min(alpha % (math.pi / 2), math.pi / 2 - alpha % (math.pi / 2))                 # folded angle in [0, pi/4]
    assert abs(D2 - q * (1 - math.cos(psi))) < 1e-6 * q, (q, D2, q * (1 - math.cos(psi)))
    E = WX * WY / q
    theta4 = (-4 * argp / math.pi) % 1
    F1 = (A - B == 1); F3 = (B == 1); F2 = abs((A - B) ** 2 - 2 * B * B) == 1
    rung = ("AB", A - B) if WY <= WX else ("B", B)                                       # which strip is thin
    rows.append(dict(q=q, A=A, B=B, coll=coll, K=K, D2=D2, WX=WX, WY=WY, E=E, psi_deg=math.degrees(psi),
                     theta4=theta4, F1=F1, F2=F2, F3=F3, rung=rung))
log(f"[2] kick-table collision count for {len(split)} primes in {time.time() - t0:.1f}s: 4 | coll and equal per unit for all;"
    f" K even and K <= D^2 for all; O(D^2) thin-strip count == kick-table K for all; D^2 == q(1 - cos psi) for all")

# identity with the geometric lattice count for q <= 1000
bad = []
for r_ in rows:
    if r_['q'] > 1000: break
    g, pts = geometric_count(r_['A'], r_['B'], r_['q'])
    if g != r_['K']: bad.append((r_['q'], r_['K'], g))
log(f"[2b] K == #(Z[i] ∩ pH ∩ (pH + pbar)) by direct enumeration for the {len(small)} primes <= 1000:", "all equal" if not bad else f"MISMATCH {bad}")

# ---------- 3. table for small q ----------
log("\n[3] q, (A,B), K, D^2 = min(2B^2, (A-B)^2), W_X = 2B^2, W_Y = (A-B)^2, E = W_X W_Y / q, psi(deg), theta4, F1/F2/F3  (q <= 1000)")
log(f"{'q':>5} {'(A,B)':>10} {'K':>4} {'D2':>5} {'2B^2':>6} {'(A-B)^2':>8} {'E':>8} {'psi':>6} {'theta4':>7} F1 F2 F3")
for r_ in rows:
    if r_['q'] > 1000: break
    log(f"{r_['q']:>5} {str((r_['A'], r_['B'])):>10} {r_['K']:>4} {r_['D2']:>5} {r_['WX']:>6} {r_['WY']:>8} {r_['E']:8.2f} {r_['psi_deg']:6.2f} {r_['theta4']:7.4f}  {int(r_['F1'])}  {int(r_['F2'])}  {int(r_['F3'])}")

# ---------- 4. injective set, families, rungs ----------
inj = [r_ for r_ in rows if r_['K'] == 0]
f1 = [r_ for r_ in rows if r_['F1']]; f2 = [r_ for r_ in rows if r_['F2']]; f3 = [r_ for r_ in rows if r_['F3']]
log(f"\n[4] injective primes (K = 0) up to {QMAX}: {len(inj)} of {len(split)} split primes ({100 * len(inj) / len(split):.2f} %)")
log("    list:", [r_['q'] for r_ in inj])
log(f"    F1 (A = B+1, q = 2k^2+2k+1): {len(f1)} primes; injective among them: {sum(r_['K'] == 0 for r_ in f1)}; K values: {sorted(set(r_['K'] for r_ in f1))}")
log(f"    injective primes NOT in F1: {[r_['q'] for r_ in inj if not r_['F1']]}")
log(f"    => 'injective <=> A = B + 1 (D^2 = 1)' holds for {sum((r_['K'] == 0) == r_['F1'] for r_ in rows)}/{len(rows)} primes")
log(f"    F3 (B = 1, q = k^2+1): {len(f3)} primes; K values: {sorted(set((r_['K'], r_['q']) for r_ in f3))[:12]} ... ;"
    f" K == 2 for all with q >= 17: {all(r_['K'] == 2 for r_ in f3 if r_['q'] >= 17)}  (q = 5 is in F1, K = 0)")
log(f"    F2 (Pell (A-B)^2 - 2B^2 = +-1): {[(r_['q'], (r_['A'], r_['B']), r_['K'], round(r_['E'], 1), r_['D2']) for r_ in f2]}")
log(f"       K/q on F2: {[round(r_['K'] / r_['q'], 4) for r_ in f2]}  (area/q -> (3/2 - sqrt2) = {1.5 - math.sqrt(2):.4f}: rotation near 45 deg maximises the overlap)")
for lo, hi in [(5, 1000), (5, 10000), (5, 100000), (5, QMAX)]:
    sub_ = [r_ for r_ in rows if lo <= r_['q'] <= hi]; ni = sum(r_['K'] == 0 for r_ in sub_)
    log(f"    q <= {hi}: injective {ni} / {len(sub_)} = {100 * ni / len(sub_):.2f} %;  expected O(sqrt x / log x): sqrt(x)/log(x) = {math.sqrt(hi) / math.log(hi):.1f}, pi_split(x) ~ {len(sub_)}")
# cumulative count of injective primes vs sqrt(x)/log x
xs_inj = np.array([r_['q'] for r_ in inj], dtype=float)
# rungs
from collections import defaultdict
rungs = defaultdict(list)
for r_ in rows: rungs[(r_['rung'][0], r_['rung'][1], r_['D2'])].append(r_)
log("\n[4b] rungs D^2 (thin strip = (A-B)^2 with A-B = s, or 2B^2 with B = b): count, K values, constant?")
log(f"{'D2':>6} {'family':>14} {'n':>5} {'K values (count)':<40} {'const':>5} {'mean E':>7} {'min q':>7}")
rung_rows = []
for key in sorted(rungs, key=lambda k: (k[2], k[0])):
    rs = rungs[key]; Ks = sorted(set(r_['K'] for r_ in rs))
    from collections import Counter
    cnt = Counter(r_['K'] for r_ in rs)
    fam = f"A-B = {key[1]}" if key[0] == "AB" else f"B = {key[1]}"
    const = len(Ks) == 1
    if key[2] <= 200 or len(rs) >= 20:
        log(f"{key[2]:>6} {fam:>14} {len(rs):>5} {str(dict(sorted(cnt.items())))[:40]:<40} {str(const):>5} {np.mean([r_['E'] for r_ in rs]):7.2f} {min(r_['q'] for r_ in rs):>7}")
    rung_rows.append(dict(D2=key[2], family=fam, n=len(rs), K_counts={int(k): int(v) for k, v in sorted(cnt.items())}, const=const,
                          meanE=float(np.mean([r_['E'] for r_ in rs])), minq=min(r_['q'] for r_ in rs),
                          K_largeq=sorted({int(r_['K']) for r_ in rs if r_['q'] > 50 * key[2] ** 2})))
log("    (K_largeq: K values restricted to q > 50 D^4, i.e. far from the rung's small-q start -- eventual constancy)")
for rr in rung_rows:
    if rr['D2'] <= 100:
        log(f"    D^2 = {rr['D2']:>3} {rr['family']:>10}: K values for large q: {rr['K_largeq']}  (n = {rr['n']})")
# conjectured eventual constants: B = b rung -> K = 2 b^2 = D^2 (saturated thin strip); A - B = s rung -> K = s^2 - s = D^2 - s
log("")
log("[4c] eventual constant per rung vs the formulas K = 2b^2 (B = b) and K = s(s-1) (A - B = s): threshold q* = smallest q with K = formula for ALL larger q on the rung")
rung_formula = []
for key in sorted(rungs, key=lambda k: (k[2], k[0])):
    rs = sorted(rungs[key], key=lambda r_: r_['q']); fam, v = key[0], key[1]
    Kf = 2 * v * v if fam == "B" else v * (v - 1)
    # last index where K != Kf
    bad_idx = [i for i, r_ in enumerate(rs) if r_['K'] != Kf]
    qstar = rs[bad_idx[-1] + 1]['q'] if bad_idx and bad_idx[-1] + 1 < len(rs) else (rs[0]['q'] if not bad_idx else None)
    n_after = len(rs) - (bad_idx[-1] + 1 if bad_idx else 0)
    rung_formula.append(dict(D2=key[2], family=(fam, v), K_formula=Kf, n=len(rs), n_exceptions=len(bad_idx), q_star=qstar, n_after=n_after,
                             exceptions=[(r_['q'], r_['K']) for r_ in rs if r_['K'] != Kf][:8]))
    if key[2] <= 450:
        log(f"    D^2 = {key[2]:>4} {('B = ' if fam == 'B' else 'A-B = ') + str(v):>9}: K_formula = {Kf:>4}; n = {len(rs):>3}; exceptions (q, K) = {[(r_['q'], r_['K']) for r_ in rs if r_['K'] != Kf][:6]}{'...' if len(bad_idx) > 6 else ''};"
            f" K = formula for all q >= {qstar} ({n_after} primes)")

# ---------- 5. K vs E, fraction with K <= 4 ----------
Ks = np.array([r_['K'] for r_ in rows], dtype=float); Es = np.array([r_['E'] for r_ in rows]); D2s = np.array([r_['D2'] for r_ in rows], dtype=float)
qs = np.array([r_['q'] for r_ in rows], dtype=float)
corr = np.corrcoef(Ks, Es)[0, 1]
slope = np.sum(Ks * Es) / np.sum(Es * Es)
log(f"\n[5] K vs E = W_X W_Y / q over {len(rows)} primes: corr {corr:.4f}, LS slope through origin {slope:.4f}, mean K/E (E > 0) {np.mean(Ks[Es > 0] / Es[Es > 0]):.4f},"
    f" median |K - E| {np.median(np.abs(Ks - Es)):.3f}, max |K - E| {np.max(np.abs(Ks - Es)):.2f}, rms (K - E) {np.sqrt(np.mean((Ks - Es) ** 2)):.3f}")
log(f"    K/q: mean {np.mean(Ks / qs):.5f}, max {np.max(Ks / qs):.5f} (at q = {int(qs[np.argmax(Ks / qs)])}); E/q max = (3/2 - sqrt2) = {1.5 - math.sqrt(2):.5f}")
for thr in (0, 2, 4, 10, 100):
    log(f"    fraction with K <= {thr}: {np.mean(Ks <= thr):.4f} ({int(np.sum(Ks <= thr))} primes)")
log(f"    K == D^2 (thin strip saturated): {int(np.sum(Ks == D2s))} primes: {[int(q) for q in qs[Ks == D2s]][:30]}")
log(f"    hex comparison: hex had K <= D^2 - 1 (integer strip endpoints), here K <= D^2 (half-integer endpoints, W_X = 2B^2 integers exactly)")

# ---------- figure ----------
fig, ax = plt.subplots(2, 2, figsize=(13, 10))
a0 = ax[0, 0]
a0.scatter(Es, Ks, s=4, alpha=0.4, c="#1f77b4")
m_ = max(Es.max(), Ks.max()); a0.plot([0, m_], [0, m_], "k--", lw=0.8, label="K = E")
a0.set_xlabel("E = W_X W_Y / q (rectangle area / covolume)"); a0.set_ylabel("K (lattice points = collision pairs / 4)")
a0.set_title(f"K vs area estimate, {len(rows)} split primes <= {QMAX} (corr {corr:.4f})"); a0.legend(); a0.set_xscale("symlog"); a0.set_yscale("symlog")
a1 = ax[0, 1]
th = np.array([r_['theta4'] for r_ in rows]); a1.scatter(th, Ks / qs, s=3, alpha=0.4)
a1.set_xlabel("theta4 = {4 theta}"); a1.set_ylabel("K / q"); a1.set_title("K/q vs intrinsic rotation number (0, 1 = 45-degree-ray neighbours; 1/2 = rotation by 45 deg)")
a2 = ax[1, 0]
a2.scatter(qs, D2s, s=3, alpha=0.3, c=np.where(Ks == 0, "red", "#888888"))
a2.set_xscale("log"); a2.set_yscale("log"); a2.set_xlabel("q"); a2.set_ylabel("D^2 = min(2B^2, (A-B)^2)")
a2.set_title("rungs; red = injective (K = 0) -- all on D^2 = 1 (A = B + 1)")
a3 = ax[1, 1]
xx = np.sort(xs_inj); a3.step(xx, np.arange(1, len(xx) + 1), where="post", label="# injective primes <= x")
xg = np.logspace(math.log10(5), math.log10(QMAX), 200); a3.plot(xg, np.sqrt(xg / 2) / np.log(xg) * 2, "--", label="2 sqrt(x/2)/log x (Bunyakovsky scale)")
a3.set_xscale("log"); a3.set_xlabel("x"); a3.set_ylabel("count"); a3.legend(); a3.set_title("injective primes = primes 2k^2+2k+1 (count O(sqrt x / log x))")
plt.tight_layout(); plt.savefig(os.path.join(HERE, "injectivity_square.png"), dpi=130); plt.close()

# ---------- json ----------
summary = dict(QMAX=QMAX, n_split=len(split), n_injective=len(inj), injective_primes=[r_['q'] for r_ in inj],
               rule_injective_iff_F1_errors=int(sum((r_['K'] == 0) != r_['F1'] for r_ in rows)),
               F1_count=len(f1), F3_count=len(f3), F3_K_values=sorted(set(r_['K'] for r_ in f3 if r_['q'] >= 17)),
               F2=[dict(q=r_['q'], A=r_['A'], B=r_['B'], K=r_['K'], E=r_['E'], D2=r_['D2']) for r_ in f2],
               K_vs_E=dict(corr=float(corr), slope=float(slope), rms=float(np.sqrt(np.mean((Ks - Es) ** 2)))),
               frac_K_le=dict({str(t): float(np.mean(Ks <= t)) for t in (0, 2, 4, 10, 100)}),
               rungs=rung_rows[:60], rung_formula=rung_formula[:80],
               table_small=[dict(q=r_['q'], A=r_['A'], B=r_['B'], K=r_['K'], D2=r_['D2'], E=r_['E']) for r_ in rows if r_['q'] <= 1000],
               K_all=[int(r_['K']) for r_ in rows], q_all=[int(r_['q']) for r_ in rows], D2_all=[int(r_['D2']) for r_ in rows],
               runtime_s=time.time() - t_start)
json.dump(summary, open(os.path.join(HERE, "injectivity_square.json"), "w"), indent=1)
log(f"\nwrote injectivity_square.{{log,json,png}}  ({time.time() - t_start:.1f}s)")
