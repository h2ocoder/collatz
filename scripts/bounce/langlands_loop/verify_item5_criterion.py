"""Skeptic re-check of ITEM 5 (injectivity_criterion.py): independent implementation.

The build agent's identity  6 * #(Z[w] ∩ pH ∩ (pH + pbar)) = kick-table collision count  was computed with
the repo's small_rep and an F_q indexing of residue classes.  Here everything is recomputed WITHOUT small_rep
and WITHOUT the F_q trick:

  (1) direct digitised rotation: for every z = a + b w with 0 <= a, b < q (q^2 coordinates, each residue class
      mod p appearing exactly q times), image(z) = the nearest lattice point to rho z = pbar z / p, found by
      exact integer comparison of N(pbar z - p w) over the four floor/ceil candidates (ties flagged).
      Ordered colliding pairs (z, z+u), u a unit, with image(z) = image(z+u), both z, z+u coprime to p, are
      counted over the box; the box count must equal q * (per-class ordered count) of the build agent's table.
  (2) the geometric count via the six norm inequalities N(y) < N(y - p u) and N(y+pbar) < N(y+pbar - p u)
      (no trace formula), on a disc large enough to contain the closed Voronoi cell.
  (3) same for the CONJUGATE prime pbar and for another associate w p (the collision count must not depend on
      the representative), and the statement -pbar ∉ pH (class 0 never participates).
  (4) the unordered-pair semantics: ordered count = 2 x unordered colliding class pairs.
  (5) Pluta et al. families: injective <=> q = t^2+t+1 or q = 3t^2+3t+1, checked with the geometric count
      up to q <= 20000 (cheap).
  (6) algebraic no-tie lemma checked numerically: no lattice point on the Voronoi boundary of pZ[w].

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/verify_item5_criterion.py
"""
import sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

def is_prime(n): return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))
def norm(a, b): return a * a - a * b + b * b
def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)
def conj(z): return (z[0] - z[1], -z[1])
def eis_rep(q):
    for a in range(1, int(2 * q ** 0.5) + 2):
        for b in range(0, a + 1):
            if norm(a, b) == q: return (a, b)
    raise ValueError(q)

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]

def images_box(p):
    """images of all z in the box [0,q)^2 under exact nearest-point rounding of pbar z / p. Returns
    (imgA, imgB, coprime_mask, n_ties)."""
    q = norm(*p); pa, pb = p; pba, pbb = conj(p)
    A, B = np.meshgrid(np.arange(q, dtype=np.int64), np.arange(q, dtype=np.int64), indexing='ij')
    # t = pbar * z
    TA = pba * A - pbb * B
    TB = pba * B + pbb * A - pbb * B
    # t / p = t * conj(p) / q  -> rational coordinates (XA, XB)/q
    XA = TA * pba - TB * pbb
    XB = TA * pbb + TB * pba - TB * pbb
    coprime = ~((XA % q == 0) & (XB % q == 0))
    fa = np.floor_divide(XA, q); fb = np.floor_divide(XB, q)
    best = None; bestN = None; second = None
    for da in (0, 1):
        for db in (0, 1):
            wa = fa + da; wb = fb + db
            # r = t - p w
            RA = TA - (pa * wa - pb * wb)
            RB = TB - (pa * wb + pb * wa - pb * wb)
            N = RA * RA - RA * RB + RB * RB
            if best is None:
                best = (wa.copy(), wb.copy()); bestN = N.copy(); second = np.full_like(N, np.iinfo(np.int64).max)
            else:
                better = N < bestN
                tie_cand = np.where(better, bestN, N)
                second = np.minimum(second, tie_cand)
                best[0][better] = wa[better]; best[1][better] = wb[better]; bestN = np.where(better, N, bestN)
    ties = int(np.sum((second == bestN) & coprime))
    # sanity: the nearest point must be within the covering radius: N(r) <= q/3
    assert int(bestN[coprime].max()) * 3 <= q, (p, int(bestN[coprime].max()))
    return best[0], best[1], coprime, ties

def box_collisions(p):
    q = norm(*p)
    ia, ib, cop, ties = images_box(p)
    ordered = 0; unordered_pairs = set()
    for (ua, ub) in UNITS:
        ja = np.roll(ia, -ua, axis=0); ja = np.roll(ja, -ub, axis=1)
        jb = np.roll(ib, -ua, axis=0); jb = np.roll(jb, -ub, axis=1)
        copj = np.roll(np.roll(cop, -ua, axis=0), -ub, axis=1)
        # rolling wraps a, b mod q; the image of z+u where z+u leaves the box differs from the rolled value by
        # the image of a q-translate, which is pbar*(shift) exactly: correct for it.
        A, B = np.meshgrid(np.arange(q), np.arange(q), indexing='ij')
        wrapA = ((A + ua) // q); wrapB = ((B + ub) // q)          # -1, 0 or +1
        # image(z + q*(sa + sb w)) = image(z) + rho*q*(sa + sb w) = image(z) + pbar^2*(sa + sb w)   (q = p*pbar)
        c2a, c2b = mul(conj(p), conj(p))
        corrA = c2a * wrapA - c2b * wrapB
        corrB = c2a * wrapB + c2b * wrapA - c2b * wrapB
        eq = (ja + corrA == ia) & (jb + corrB == ib) & cop & copj
        ordered += int(eq.sum())
        for a, b in zip(*np.nonzero(eq)):
            z1 = (int(a), int(b)); z2 = ((int(a) + ua) % q, (int(b) + ub) % q)
            unordered_pairs.add(frozenset((z1, z2)))
    return ordered, len(unordered_pairs), ties

def in_open_cell(y, p, q):
    """y in open Voronoi cell of pZ[w]: N(y) < N(y - p u) for all six units u (exact integers)."""
    ny = norm(*y)
    for u in UNITS:
        pu = mul(p, u)
        if not ny < norm(y[0] - pu[0], y[1] - pu[1]): return False
    return True

def on_cell_boundary(y, p, q):
    ny = norm(*y)
    for u in UNITS:
        pu = mul(p, u)
        if ny == norm(y[0] - pu[0], y[1] - pu[1]): return True
    return False

def geometric_count(p):
    q = norm(*p); pb = conj(p)
    R = int(2 * math.sqrt(q / 3)) + 3
    cnt = 0; boundary = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if norm(a, b) > q / 3 + 1: continue        # closed cell has circumradius^2 = q/3
            if on_cell_boundary((a, b), p, q): boundary += 1
            if in_open_cell((a, b), p, q) and in_open_cell((a + pb[0], b + pb[1]), p, q): cnt += 1
    return cnt, boundary

def pluta_family(q):
    f1 = any(t * t + t + 1 == q for t in range(1, int(q ** 0.5) + 2))
    f2 = any(3 * t * t + 3 * t + 1 == q for t in range(1, int(q ** 0.5) + 2))
    return f1, f2

if __name__ == "__main__":
    t0 = time.time()
    table = {r['q']: r for r in json.load(open(os.path.join(HERE, 'injectivity_table_1000.json')))}
    QBOX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    split = [q for q in range(7, QBOX + 1) if q % 3 == 1 and is_prime(q)]
    print(f"(1)-(4) box check for {len(split)} split primes 7..{QBOX}")
    bad = []; n_ties = 0; n_bound = 0; conj_mismatch = []; assoc_mismatch = []; zero_participates = []
    print(f"{'q':>5} {'p':>9} {'box ordered':>11} {'/q':>5} {'table coll':>10} {'unordered':>9} {'geomK':>5} {'tableK':>6} {'conj':>5} {'w*p':>5}")
    for q in split:
        p = eis_rep(q)
        ordered, unord, ties = box_collisions(p)
        n_ties += ties
        assert ordered % q == 0, (q, ordered)
        per_class = ordered // q
        gK, bnd = geometric_count(p); n_bound += bnd
        # conjugate and another associate
        pc = conj(p); oc, _, _ = box_collisions(pc)
        pw = mul(p, (0, 1)); ow, _, _ = box_collisions(pw)
        tbl = table[q]
        ok = (per_class == tbl['coll']) and (gK == tbl['K']) and (6 * gK == per_class) and (unord * 2 == ordered)
        if not ok: bad.append(q)
        if oc != ordered: conj_mismatch.append(q)
        if ow != ordered: assoc_mismatch.append(q)
        # -pbar in pH ?  (class 0 participates iff yes)
        pb = conj(p)
        if in_open_cell((-pb[0], -pb[1]), p, q): zero_participates.append(q)
        print(f"{q:>5} {str(p):>9} {ordered:>11} {per_class:>5} {tbl['coll']:>10} {unord:>9} {gK:>5} {tbl['K']:>6} {oc // q:>5} {ow // q:>5}")
    print(f"\nbox (direct rounding) per-class ordered count == table coll AND geometric K == table K AND 6K == coll AND ordered == 2*unordered: "
          f"{'ALL OK' if not bad else 'FAIL at ' + str(bad)}")
    print(f"rounding ties among coprime z in the boxes: {n_ties};  lattice points on the Voronoi boundary of pZ[w]: {n_bound}")
    print(f"conjugate prime gives a different count at: {conj_mismatch or 'none'};  associate w*p differs at: {assoc_mismatch or 'none'}")
    print(f"primes where -pbar lies in pH (class 0 would participate): {zero_participates or 'none'}")
    noninj = [q for q in split if table[q]['coll'] > 0]; inj = [q for q in split if table[q]['coll'] == 0]
    known_non = [67, 79, 97, 103, 109, 139, 151, 163, 181, 193, 199, 223, 229, 277, 283, 313, 337, 349, 367, 373, 379]
    known_inj = [7, 13, 19, 31, 37, 43, 61, 73, 127, 157, 211, 241, 271, 307, 331, 397]
    print(f"known non-injective list (<400) reproduced: {all(q in noninj for q in known_non) and all(q not in inj for q in known_non)}; "
          f"known injective list reproduced: {all(q in inj for q in known_inj)}")
    print("injective <= 1000 from box count:", [q for q in split if box_collisions(eis_rep(q))[0] == 0] if QBOX <= 1000 else '(skipped)')
    # p379 README number
    o379, u379, _ = box_collisions(eis_rep(379))
    print(f"p379: box ordered count {o379} (README said '18192 colliding class pairs'); per class {o379 // 379}; unordered class pairs {o379 // 379 // 2}")

    # (5) Pluta families vs geometric count, larger range
    QG = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    t1 = time.time()
    split2 = [q for q in range(7, QG + 1) if q % 3 == 1 and is_prime(q)]
    errs = []; ninj = 0; nb = 0
    for q in split2:
        p = eis_rep(q); gK, bnd = geometric_count(p); nb += bnd
        f1, f2 = pluta_family(q)
        if (gK == 0) != (f1 or f2): errs.append((q, gK, f1, f2))
        ninj += (gK == 0)
    print(f"\n(5) geometric count vs Pluta et al. families for {len(split2)} split primes <= {QG}: errors {errs or 'none'}; "
          f"injective {ninj} ({100 * ninj / len(split2):.2f}%); boundary lattice points {nb}; {time.time() - t1:.1f} s")
    print(f"total {time.time() - t0:.1f} s")
