"""ITEM 5 (part 3) -- integer form of the collision criterion, the rung bound K <= D^2 - 1,
and the scan far beyond q = 1000.

Setting (see injectivity_criterion.py): for a split prime p = a + b w (q = N(p)) the resonance
step z -> (pbar z + c(z))/p is the Voronoi rounding of the rotation rho = pbar/p, and the number
of collision pairs is 6K with
    K = #{ y in Z[w] : y in pH and y + pbar in pH },   pH = open Voronoi cell of pZ[w].

Integer form.  Put X_k(y) = tr(y conj(u_k) pbar) in Z for u_k = 1, w, w^2 (X_0 + X_1 + X_2 = 0).
    y in pH          <=>  |X_k| < q            (k = 0, 1, 2)
    y + pbar in pH   <=>  |X_k + T_k| < q,     T_k = tr(P_k^2),  P_k = pbar w^k  (the associates of pbar).
For P = A + B w one has tr(P^2) = tr(P)^2 - 2q = 2q - 3B^2, so the k-th strip
    X_k in (-q, q) cap (-q - T_k, q - T_k)
has INTEGER width  W_k = 2q - |T_k| = min(3 B_k^2, tr(P_k)^2),
i.e. W_k = 4 d_k^2 where d_k is the distance from p to one of the six lines through 0 at 30-degree
spacing (d = |Im(P_k)| or |Re(P_k)|).  Hence W_k is a square or three times a square, and
    D^2 := min_k W_k = 4 q sin^2(psi/2),    psi = dist(arg rho, 60Z) = 2 dist(arg p, 30Z)
is the (integer) squared "distance to the nearest 30-degree ray" times 4.  The pairs (X_0, X_1)
form a lattice of index 3q in Z^2 (det = 3q) that projects ONTO Z in each coordinate, so above each
of the D^2 - 1 integers in the thin strip there is exactly one lattice point mod 3q, and
    K <= D^2 - 1,     K even  (the symmetry y -> -(y + pbar) has no fixed point since 2 is inert).
Consequences: cuban primes (D^2 = 1, an associate with tr = +-1) are injective -- PROVED;
a^2 - a + 1 primes (D^2 = 3, an associate with B = +-1) have K in {0, 2}; the 3s^2 + 1 primes
(D^2 = 4) have K in {0, 2}; and so on up the rungs D^2 in {1, 3, 4, 12, 16, 25, 27, 48, ...}.

This script
  1. self-tests the integer formulas against direct Eisenstein arithmetic;
  2. implements the exact O(D^2) count (enumerate the thin strip, one modular partner each) and
     checks it against the kick-table K of injectivity_table_1000.json for all 80 primes;
  3. scans every split prime q <= QMAX (default 200000): K, D^2, rung statistics, and tests
     "injective <=> D^2 in {1, 3}";
  4. pushes the two low rungs to large size: a^2 - a + 1 primes (a <= AMAX) and 3s^2 + 1 primes;
  5. figure injectivity_rungs.png; summary injectivity_rungs.json.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/injectivity_rungs.py [QMAX] [AMAX]
"""
import sys, os, math, json, time
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sympy import isprime

HERE = os.path.dirname(os.path.abspath(__file__))
QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
AMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
t_start = time.time()

# ---------- Eisenstein arithmetic, z = a + b w stored as (a, b) ----------
def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)
def conj(z): return (z[0] - z[1], -z[1])
def norm(z): return z[0] * z[0] - z[0] * z[1] + z[1] * z[1]
def tr(z): return 2 * z[0] - z[1]
W = (0, 1); W2 = (-1, -1)
UBAR = ((1, 0), W2, W)                                  # conj(1), conj(w), conj(w^2)

def eis_rep(q):
    """canonical representative (a, b) with a >= b >= 0 and a^2 - ab + b^2 = q."""
    for b in range(0, int(math.sqrt(4 * q / 3)) + 2):
        s = 4 * q - 3 * b * b
        if s < 0: break
        r = math.isqrt(s)
        if r * r == s and (b + r) % 2 == 0:
            a = (b + r) // 2
            if a >= b: return (a, b)
    raise ValueError(q)

def strips(a, b):
    """T_k, W_k, (lo_k, hi_k) for the three strips; returns lists indexed by k = 0, 1, 2."""
    q = norm((a, b)); pb = conj((a, b))
    P = [pb, mul(pb, W), mul(pb, W2)]
    T = [tr(mul(Pk, Pk)) for Pk in P]
    Wd = [2 * q - abs(Tk) for Tk in T]
    Wd2 = [min(3 * Pk[1] ** 2, tr(Pk) ** 2) for Pk in P]
    assert Wd == Wd2, (a, b, Wd, Wd2)
    lo = [max(-q, -q - Tk) for Tk in T]; hi = [min(q, q - Tk) for Tk in T]
    return q, T, Wd, lo, hi

def exact_count(a, b):
    """K = #{y in Z[w] : y in pH, y + pbar in pH} by enumerating the thin strip (O(D^2))."""
    q, T, Wd, lo, hi = strips(a, b)
    M = 3 * q
    g = (-(a + b) * pow(2 * a - b, -1, M)) % M       # X_1 = g X_0 (mod 3q)
    s = [1, g, (-(1 + g)) % M]                       # X_k = s_k X_0 (mod 3q)
    k0 = int(np.argmin(Wd))
    if Wd[k0] <= 1: return 0, Wd[k0], k0
    xs = np.arange(lo[k0] + 1, hi[k0], dtype=np.int64)        # the D^2 - 1 integers of the thin strip
    inv0 = pow(s[k0], -1, M)
    X = [None, None, None]; X[k0] = xs
    ok = np.ones(len(xs), dtype=bool)
    for j in range(3):
        if j == k0: continue
        m = (s[j] * inv0) % M
        Xj = (lo[j] + 1) + ((m * xs - (lo[j] + 1)) % M)        # unique partner in [lo_j+1, lo_j+3q)
        ok &= Xj <= hi[j] - 1
        X[j] = Xj
    # consistency: the three coordinates sum to zero exactly for every admissible point
    ssum = X[0] + X[1] + X[2]
    assert np.all(ssum[ok] == 0), (a, b)
    return int(ok.sum()), Wd[k0], k0

def psi_deg(a, b):
    argp = math.degrees(math.atan2(b * math.sqrt(3) / 2, a - b / 2))
    al = (-2 * argp) % 360
    return min(al % 60, 60 - al % 60)

def main():
    # ---------- 1. self-tests ----------
    rng = np.random.default_rng(5)
    for _ in range(2000):
        a, b = int(rng.integers(-50, 51)), int(rng.integers(-50, 51))
        c, d = int(rng.integers(-50, 51)), int(rng.integers(-50, 51))
        y = (c, d); pb = conj((a, b))
        direct = [tr(mul(mul(y, uk), pb)) for uk in UBAR]
        formula = [c * (2 * a - b) + d * (2 * b - a), c * (-a - b) + d * (2 * a - b), c * (2 * b - a) + d * (-a - b)]
        assert direct == formula, (a, b, c, d, direct, formula)
        assert sum(direct) == 0
        assert tr(mul(pb, pb)) == 2 * a * a - 2 * a * b - b * b
    print("self-test of the integer formulas X_k(y), tr(pbar^2): OK (2000 random cases)")

    # ---------- 2. validation against the kick-table counts for q <= 1000 ----------
    rows = json.load(open(os.path.join(HERE, "injectivity_table_1000.json")))
    bad = []; maxviol = 0
    for r in rows:
        K, D2, k0 = exact_count(r['a'], r['b'])
        if K != r['K']: bad.append((r['q'], r['K'], K))
        assert K % 2 == 0 and K <= D2 - 1, (r['q'], K, D2)
        # D^2 = 4 q sin^2(psi/2) exactly
        assert abs(D2 - 4 * r['q'] * math.sin(math.radians(psi_deg(r['a'], r['b'])) / 2) ** 2) < 1e-6, r['q']
    print(f"O(D^2) count vs kick-table K for the {len(rows)} split primes <= 1000:", "all equal" if not bad else f"MISMATCH {bad}")
    print("K even and K <= D^2 - 1 for all 80; D^2 == 4 q sin^2(psi/2) to 1e-6 for all 80")
    tab80 = [(r['q'], r['K'], exact_count(r['a'], r['b'])[1]) for r in rows]
    print("  q, K, D^2 for q <= 1000:")
    print("  " + "  ".join(f"{q}:{K}/{D2}" for q, K, D2 in tab80))
    inj80 = [(q, D2) for q, K, D2 in tab80 if K == 0]
    print(f"  injective (K=0): {inj80}")
    print(f"  min D^2 over non-injective: {min(D2 for q, K, D2 in tab80 if K > 0)};  max D^2 over injective: {max(D2 for q, D2 in inj80)}")
    print(f"  rule 'injective <=> D^2 <= 3' accuracy on the 80 primes: {sum((K == 0) == (D2 <= 3) for q, K, D2 in tab80)}/80")

    # ---------- 3. scan all split primes q <= QMAX ----------
    sieve = np.ones(QMAX + 1, dtype=bool); sieve[:2] = False
    for i in range(2, int(QMAX ** 0.5) + 1):
        if sieve[i]: sieve[i * i::i] = False
    split = [int(q) for q in np.nonzero(sieve)[0] if q % 3 == 1]
    t0 = time.time()
    scan = []
    for q in split:
        a, b = eis_rep(q)
        K, D2, k0 = exact_count(a, b)
        scan.append((q, a, b, K, D2))
    print(f"\nscan of {len(split)} split primes 7 <= q <= {QMAX}: {time.time() - t0:.1f} s")
    Q = np.array([s[0] for s in scan]); Kv = np.array([s[3] for s in scan]); D2v = np.array([s[4] for s in scan])
    inj = Kv == 0
    print(f"  injective: {inj.sum()}  ({inj.mean():.4%});  non-injective: {(~inj).sum()}")
    print(f"  bound K <= D^2 - 1 violated: {(Kv > D2v - 1).sum()};  odd K: {(Kv % 2 == 1).sum()}")
    print(f"  'injective <=> D^2 <= 3':  errors = {((inj) != (D2v <= 3)).sum()} / {len(scan)}")
    print(f"  injective primes with D^2 > 3: {[(int(q), int(d)) for q, d, i in zip(Q, D2v, inj) if i and d > 3]}")
    print(f"  non-injective primes with D^2 <= 3: {[(int(q), int(d)) for q, d, i in zip(Q, D2v, inj) if (not i) and d <= 3]}")
    print(f"  largest injective prime <= {QMAX}: {int(Q[inj].max())};  injective count by rung: D^2=1: {int(((D2v == 1) & inj).sum())}, D^2=3: {int(((D2v == 3) & inj).sum())}")
    print("  rung statistics (D^2 : primes, injective, K values seen, mean K, mean K / (D^2/3)):")
    rung_stats = {}
    for d in sorted(set(D2v.tolist())):
        m = D2v == d
        if m.sum() < 1: continue
        Ks = sorted(set(Kv[m].tolist()))
        rung_stats[int(d)] = dict(n=int(m.sum()), inj=int((m & inj).sum()), Kset=Ks[:12], meanK=float(Kv[m].mean()))
        if d <= 200 or m.sum() >= 30:
            print(f"    {d:>6}: n={m.sum():>5}  injective={int((m & inj).sum()):>4}  K in {Ks[:12]}{'...' if len(Ks) > 12 else ''}  meanK={Kv[m].mean():.3f}  meanK/(D^2/3)={Kv[m].mean() / (d / 3):.3f}")
    print(f"  overall mean K / (D^2/3) over primes with D^2 >= 12: {np.mean(Kv[D2v >= 12] / (D2v[D2v >= 12] / 3)):.4f}  (the two-strip area gives E ~ D^2/3 for near-ray primes)")
    print(f"  corr(K, D^2) = {np.corrcoef(Kv, D2v)[0, 1]:.4f}")

    # ---------- 4. the low rungs to large size ----------
    t0 = time.time()
    twin = []                                   # a^2 - a + 1 primes, representative (a, 1): D^2 = 3 (a >= 4)
    for a in range(4, AMAX + 1):
        q = a * a - a + 1
        if isprime(q):
            K, D2, k0 = exact_count(a, 1)
            twin.append((q, a, K, D2))
    Ks = [t[2] for t in twin]
    print(f"\nrung D^2 = 3 (q = a^2 - a + 1 prime, 4 <= a <= {AMAX}): {len(twin)} primes, largest q = {twin[-1][0] if twin else None};  K values: {sorted(set(Ks))};  all injective: {all(k == 0 for k in Ks)}  ({time.time() - t0:.1f} s)")
    assert all(d == 3 for _, _, _, d in twin)
    t0 = time.time()
    rung4 = []                                  # 3 s^2 + 1 primes, representative 2s + (s-1) w: D^2 = 4 (s >= 3)
    for s_ in range(3, AMAX + 1):
        q = 3 * s_ * s_ + 1
        if isprime(q):
            a, b = 2 * s_, s_ - 1
            assert norm((a, b)) == q
            K, D2, k0 = exact_count(a, b)
            rung4.append((q, s_, K, D2))
    K4 = [t[2] for t in rung4]
    print(f"rung D^2 = 4 (q = 3 s^2 + 1 prime, 3 <= s <= {AMAX}): {len(rung4)} primes;  D^2 values: {sorted(set(t[3] for t in rung4))};  K values: {sorted(set(K4))};  injective: {sum(k == 0 for k in K4)}  ({time.time() - t0:.1f} s)")
    if any(k == 0 for k in K4):
        print("   injective members (q, s):", [(t[0], t[1]) for t in rung4 if t[2] == 0][:20])
    # rung D^2 = 12 (b = 2): q = a^2 - 2a + 4
    rung12 = []
    for a in range(5, AMAX + 1):
        q = a * a - 2 * a + 4
        if isprime(q):
            K, D2, k0 = exact_count(a, 2)
            rung12.append((q, a, K, D2))
    K12 = [t[2] for t in rung12 if t[3] == 12]
    print(f"rung D^2 = 12 (q = a^2 - 2a + 4 prime, a <= {AMAX}, those with D^2 = 12): {len(K12)} primes;  K values: {sorted(set(K12))};  injective: {sum(k == 0 for k in K12)};  mean K = {np.mean(K12):.3f} (D^2/3 = 4)")
    # rung D^2 = 16 (tr = 4): P = a + (2a - 4) w, q = 3a^2 - 12a + 16... use (A, B) with 2A - B = 4: B = 2A - 4
    rung16 = []
    for A in range(3, AMAX + 1):
        B = 2 * A - 4
        q = norm((A, B))
        if q > 3 * AMAX * AMAX: break
        if isprime(q):
            K, D2, k0 = exact_count(A, B)
            rung16.append((q, A, K, D2))
    K16 = [t[2] for t in rung16 if t[3] == 16]
    print(f"rung D^2 = 16 (tr(P) = 4, those with D^2 = 16): {len(K16)} primes;  K values: {sorted(set(K16))};  injective: {sum(k == 0 for k in K16)};  mean K = {np.mean(K16) if K16 else float('nan'):.3f} (D^2/3 = 5.33)")

    # ---------- 5. figure + summary ----------
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    ax[0].scatter(Q[~inj], D2v[~inj], s=4, c="tab:red", alpha=0.35, label=f"non-injective ({(~inj).sum()})")
    ax[0].scatter(Q[inj], D2v[inj], s=16, c="tab:blue", marker="s", label=f"injective ({inj.sum()})")
    for d, lab in ((1, "D²=1 cuban"), (3, "D²=3  a²-a+1"), (4, "D²=4  3s²+1")):
        ax[0].axhline(d, color="k", lw=0.8, ls=":" if d < 4 else "--"); ax[0].text(QMAX * 0.55, d * 1.15, lab, fontsize=8)
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("q = N(p)"); ax[0].set_ylabel("D² = 4 q sin²(ψ/2)  (integer)")
    ax[0].set_title(f"Injective ⟺ D² ∈ {{1, 3}} for all split primes ≤ {QMAX}\n(D = 2·distance of p to the nearest 30° ray)"); ax[0].legend(fontsize=8, loc="upper left")
    dd = np.array(sorted(rung_stats)); fr = np.array([rung_stats[int(d)]['inj'] / rung_stats[int(d)]['n'] for d in dd]); nn = np.array([rung_stats[int(d)]['n'] for d in dd])
    sel = dd <= 400
    ax[1].bar(np.arange(sel.sum()), fr[sel], color="tab:blue")
    ax[1].set_xticks(np.arange(sel.sum())); ax[1].set_xticklabels([f"{int(d)}\n(n={n})" for d, n in zip(dd[sel], nn[sel])], fontsize=6, rotation=90)
    ax[1].set_xlabel("rung D²  (n = primes on the rung, q ≤ QMAX)"); ax[1].set_ylabel("fraction injective"); ax[1].set_title("Only the two lowest rungs are injective")
    ax[2].scatter(D2v, Kv, s=4, c="tab:gray", alpha=0.3, label="all primes")
    xx = np.linspace(1, D2v.max(), 200); ax[2].plot(xx, xx - 1, "k--", lw=1, label="K = D² − 1 (bound)"); ax[2].plot(xx, xx / 3, "k-", lw=1, label="K = D²/3 (area)")
    ax[2].set_xscale("log"); ax[2].set_yscale("symlog", linthresh=2); ax[2].set_xlabel("D²"); ax[2].set_ylabel("K = collisions / 6"); ax[2].set_title("Exact count vs the thin-strip width"); ax[2].legend(fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "injectivity_rungs.png"), dpi=130)
    summary = dict(QMAX=QMAX, AMAX=AMAX, n_split=len(scan), n_injective=int(inj.sum()), rule_errors=int(((inj) != (D2v <= 3)).sum()),
                   injective_primes=[int(q) for q in Q[inj]], largest_injective=int(Q[inj].max()),
                   twin_D2_3=dict(n=len(twin), largest_q=twin[-1][0] if twin else None, Kset=sorted(set(Ks))),
                   rung_D2_4=dict(n=len(rung4), Kset=sorted(set(K4)), injective=int(sum(k == 0 for k in K4))),
                   rung_D2_12=dict(n=len(K12), Kset=sorted(set(K12)), injective=int(sum(k == 0 for k in K12))),
                   rung_D2_16=dict(n=len(K16), Kset=sorted(set(K16)), injective=int(sum(k == 0 for k in K16))),
                   rung_stats={str(k): v for k, v in rung_stats.items() if k <= 400}, seconds=time.time() - t_start)
    json.dump(summary, open(os.path.join(HERE, "injectivity_rungs.json"), "w"), indent=1)
    print(f"\nsaved injectivity_rungs.png, injectivity_rungs.json   ({time.time() - t_start:.1f} s total)")


if __name__ == '__main__':
    main()
