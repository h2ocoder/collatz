"""VERIFIER for ITEM 5 (injectivity-criterion build agent) -- independent brute-force re-derivation.

Nothing here uses the kick table (modulus_scan.small_rep), the strip machinery (injectivity_rungs.strips /
exact_count) or any cached table.  The resonance step is re-implemented from its definition as the hexagonal
Voronoi rounding of rho = pbar/p:

    R(z) = the w in Z[w] minimising N(pbar z - p w)   (= q |rho z - w|^2),

found by exhaustive search over a 4x4 block of candidates around the real quotient, with tie detection.

Checks, for every split prime q <= QB (default 30000) with representative p = a + b w, a >= b >= 0:
  1. C := #{(r, u) : r in 0..q-1 (a complete residue system mod p), u unit, R(r + u) = R(r)}  is divisible by 6;
     K_bf := C / 6.
  2. D2_num := 4 q sin^2(psi/2) with psi = dist(-2 arg p, 60 Z) is within 1e-6 of an integer D2 which is a
     square or three times a square, and equals min_k (2q - |tr((pbar w^k)^2)|)  (claimed integer form).
  3. K_bf <= D2 - 1 and K_bf even;  K_bf == 0  <=>  D2 in {1, 3}.
  4. K_bf equals injectivity_rungs.exact_count (the build agent's O(D^2) routine) for every prime.
  5. For a few primes: R restricted to a window is injective iff K_bf = 0, and every duplicate image in the
     window comes from an adjacent pair (no non-adjacent collisions), confirming that "K = 0" is actual injectivity.
  6. Counts: split primes <= 1000 and <= 200000 (claimed 80 and 8988).

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/verify_item5_injectivity.py [QB]
"""
import sys, os, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QB = int(sys.argv[1]) if len(sys.argv) > 1 else 30000

# ---- Eisenstein arithmetic on (a, b) = a + b w, w^2 = -1 - w ----
def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)
def conj(z): return (z[0] - z[1], -z[1])
def norm(z): return z[0] * z[0] - z[0] * z[1] + z[1] * z[1]
def tr(z): return 2 * z[0] - z[1]
UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
W = (0, 1); W2 = (-1, -1)

def sieve_split(N):
    s = np.ones(N + 1, dtype=bool); s[:2] = False
    for i in range(2, int(N ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(q) for q in np.nonzero(s)[0] if q % 3 == 1]

def rep(q):
    for b in range(0, int(math.sqrt(4 * q / 3)) + 2):
        s = 4 * q - 3 * b * b
        if s < 0: break
        r = math.isqrt(s)
        if r * r == s and (b + r) % 2 == 0:
            a = (b + r) // 2
            if a >= b: return (a, b)
    raise ValueError(q)

def round_hex(nc, nd, p, q):
    """Vectorised nearest lattice point to (nc + nd w)/p.  nc, nd: int64 arrays (coordinates of n = pbar z).
    Returns (wc, wd, ties) where ties counts entries whose minimum is attained twice."""
    a, b = p
    # n / p = n pbar / q ; pbar = (a - b, -b)
    pc, pd = a - b, -b
    mc = nc * pc - nd * pd                      # (n pbar) coordinates
    md = nc * pd + nd * pc - nd * pd
    c0 = np.floor_divide(mc, q); d0 = np.floor_divide(md, q)
    best = None; bestc = None; bestd = None; second = None
    for dc in (-1, 0, 1, 2):
        for dd in (-1, 0, 1, 2):
            wc = c0 + dc; wd = d0 + dd
            # residual n - p w
            rc = nc - (a * wc - b * wd)
            rd = nd - (a * wd + b * wc - b * wd)
            Nn = rc * rc - rc * rd + rd * rd
            if best is None:
                best = Nn.copy(); bestc = wc.copy(); bestd = wd.copy(); second = np.full_like(Nn, np.iinfo(np.int64).max)
            else:
                better = Nn < best
                tie = Nn == best
                second = np.where(better, best, np.where(tie, Nn, np.minimum(second, Nn)))
                best = np.where(better, Nn, best)
                bestc = np.where(better, wc, bestc); bestd = np.where(better, wd, bestd)
    ties = int(np.sum(second == best))
    return bestc, bestd, ties

def brute_K(p):
    q = norm(p); pb = conj(p)
    r = np.arange(q, dtype=np.int64)
    # z = r (rational integer), n = pbar z
    n0c = r * pb[0]; n0d = r * pb[1]
    Rc, Rd, t0 = round_hex(n0c, n0d, p, q)
    C = 0; ties = t0
    for u in UNITS:
        # z + u = (r + u0, u1); n = pbar (z + u) = n0 + pbar u
        pu = mul(pb, u)
        Rc2, Rd2, t = round_hex(n0c + pu[0], n0d + pu[1], p, q)
        ties += t
        C += int(np.sum((Rc2 == Rc) & (Rd2 == Rd)))
    return C, ties

def D2_data(p):
    q = norm(p); a, b = p
    argp = math.atan2(b * math.sqrt(3) / 2, a - b / 2)
    al = (-2 * argp) % (math.pi / 3)
    psi = min(al, math.pi / 3 - al)
    d2num = 4 * q * math.sin(psi / 2) ** 2
    pb = conj(p)
    Ws = []
    for Pk in (pb, mul(pb, W), mul(pb, W2)):
        Ws.append(2 * q - abs(tr(mul(Pk, Pk))))
    return d2num, min(Ws), Ws

def is_sq_or_3sq(n):
    r = math.isqrt(n)
    if r * r == n: return True
    if n % 3 == 0:
        r = math.isqrt(n // 3); return r * r == n // 3
    return False

def window_check(p, R=40):
    """distinct images and adjacency of collisions on a window."""
    q = norm(p); pb = conj(p)
    cs, ds = np.meshgrid(np.arange(-R, R + 1), np.arange(-R, R + 1), indexing='ij')
    zc = cs.ravel().astype(np.int64); zd = ds.ravel().astype(np.int64)
    nc = zc * pb[0] - zd * pb[1]; nd = zc * pb[1] + zd * pb[0] - zd * pb[1]
    Rc, Rd, t = round_hex(nc, nd, p, q)
    img = Rc * (10 ** 7) + Rd
    uniq, inv, cnt = np.unique(img, return_inverse=True, return_counts=True)
    dup_groups = [g for g in range(len(uniq)) if cnt[g] > 1]
    nonadj = 0; adjpairs = 0; maxmult = int(cnt.max())
    for g in dup_groups:
        idx = np.nonzero(inv == g)[0]
        for i in range(len(idx)):
            for j in range(i + 1, len(idx)):
                d = (int(zc[idx[i]] - zc[idx[j]]), int(zd[idx[i]] - zd[idx[j]]))
                if norm(d) == 1: adjpairs += 1
                else: nonadj += 1
    return len(zc), len(uniq), adjpairs, nonadj, maxmult, t

def main():
    t0 = time.time()
    sp1000 = sieve_split(1000); sp2e5 = sieve_split(200000)
    print(f"split primes 7..1000: {len(sp1000)}  (claimed 80);  7..200000: {len(sp2e5)}  (claimed 8988)")

    sys.path.insert(0, HERE)
    from injectivity_rungs import exact_count            # the build agent's O(D^2) routine (import only)

    split = sieve_split(QB)
    bad = dict(div6=0, d2int=0, d2form=0, sq=0, bound=0, parity=0, rule=0, agree=0, ties=0)
    rows = []
    for q in split:
        p = rep(q)
        C, ties = brute_K(p)
        if C % 6: bad['div6'] += 1
        K = C // 6
        d2num, d2int, Ws = D2_data(p)
        D2 = int(round(d2num))
        if abs(d2num - D2) > 1e-6: bad['d2int'] += 1
        if D2 != d2int: bad['d2form'] += 1
        if not all(is_sq_or_3sq(w) for w in Ws): bad['sq'] += 1
        if K > D2 - 1: bad['bound'] += 1
        if K % 2: bad['parity'] += 1
        if (K == 0) != (D2 in (1, 3)): bad['rule'] += 1
        Ka, D2a, _ = exact_count(p[0], p[1])
        if Ka != K or D2a != D2: bad['agree'] += 1
        if ties: bad['ties'] += 1
        rows.append((q, p, K, D2))
    print(f"\nbrute force over {len(split)} split primes q <= {QB}: {time.time() - t0:.1f} s")
    print("failures:", bad)
    inj = [r for r in rows if r[2] == 0]
    print(f"injective: {len(inj)};  D^2 values among injective: {sorted(set(r[3] for r in inj))};  "
          f"min D^2 among non-injective: {min(r[3] for r in rows if r[2] > 0)}")
    known_non = [67, 79, 97, 103, 109, 139, 151, 163, 181, 193, 199, 223, 229, 277, 283, 313, 337, 349, 367, 373, 379]
    known_inj = [7, 13, 19, 31, 37, 43, 61, 73, 127, 157, 211, 241, 271, 307, 331, 397]
    Kmap = {r[0]: r[2] for r in rows}
    print("known non-injective list all have K>0:", all(Kmap[q] > 0 for q in known_non),
          "; known injective list all have K=0:", all(Kmap[q] == 0 for q in known_inj))
    print("first 40 (q, K, D^2):", [(r[0], r[2], r[3]) for r in rows[:40]])
    # rung constancy claims
    for d in (4, 12, 16):
        Ks = sorted(set(r[2] for r in rows if r[3] == d))
        print(f"rung D^2 = {d}: K values seen = {Ks}  (n = {sum(1 for r in rows if r[3] == d)})")
    # tightness of K <= D^2 - 1 : max K / (D^2 - 1)
    ratio = max(r[2] / (r[3] - 1) for r in rows if r[3] > 1)
    print(f"max K / (D^2 - 1) over the scan: {ratio:.3f}  (bound is 1)")

    print("\nwindow check (R = 40):  N_in, N_distinct, adjacent dup pairs, NON-adjacent dup pairs, max multiplicity, ties")
    for q in (7, 13, 67, 109, 229, 397, 439, 991):
        p = rep(q)
        print(f"  q = {q:>4}, K = {Kmap[q]:>3}:", window_check(p))
    print(f"\ntotal {time.time() - t0:.1f} s")

if __name__ == "__main__":
    main()
