"""Review check A: the four (d, c) rules against real orbits; exact first-merge counts by brute force on integers."""
import random, time, json, sys
import numpy as np
from numba import njit

def T(n):
    return (3 * n + 1) >> 1 if n & 1 else n >> 1

P3 = [1]
def p3(k):
    while len(P3) <= k:
        P3.append(P3[-1] * 3)
    return P3[k]

def rule_step(d, c, xpar, use):
    """The note's table, literally. Returns (d', c', roles_swapped)."""
    if c % 2 == 0:
        if xpar == 0:
            use[0] += 1
            return d, c // 2, False
        num = 3 * c + 1 - p3(d)
        assert num % 2 == 0
        use[1] += 1
        return d, num // 2, False
    if xpar == 0:
        num = 3 * c + 1
        assert num % 2 == 0
        use[2] += 1
        return d + 1, num // 2, False
    if d >= 1:
        num = c - p3(d - 1)
        assert num % 2 == 0
        use[3] += 1
        return d - 1, num // 2, False
    num = 1 - 3 * c
    assert num % 2 == 0
    use[4] += 1
    return 1, num // 2, True

out = {}
rnd = random.Random(20261205)
t0 = time.time()
use = [0, 0, 0, 0, 0]
nsteps = 0
npairs = 0
fail = 0
merged_seen = 0
for bits, count in ((3, 300), (6, 300), (10, 300), (16, 300), (24, 300), (32, 300), (64, 300), (128, 150), (256, 80), (512, 40), (1024, 20), (2048, 8)):
    for _ in range(count):
        m = rnd.getrandbits(bits - 1) | (1 << (bits - 1))
        for (x, y, d, c) in ((m, 3 * m, 1, 0), (m, 9 * m, 2, 0), (m, 27 * m, 3, 0), (m, 81 * m, 4, 0), (m, m + 1, 0, 1)):
            npairs += 1
            cap = 40 + 12 * bits          # runs past the end of the orbit, into the 1-2 cycle
            was_merged = False
            for j in range(cap):
                d, c, sw = rule_step(d, c, x & 1, use)
                x, y = T(x), T(y)
                if sw:
                    x, y = y, x
                nsteps += 1
                if y != p3(d) * x + c:
                    fail += 1
                if d == 0 and c == 0:
                    was_merged = True
                    assert x == y
                elif was_merged:
                    fail += 1            # absorbed state must be absorbing
            merged_seen += was_merged
out["rules"] = {"pairs": npairs, "steps_checked": nsteps, "failures": fail, "rule_use[c even x even, c even x odd, c odd x even, c odd x odd d>=1, c odd x odd d=0 (swap)]": use,
                "pairs_that_reached_(0,0)": merged_seen}
print("A1 four rules vs real orbits:", out["rules"], f"[{time.time()-t0:.1f}s]", flush=True)

# identities and first steps
ok3 = all(T(T(4 * t + 3)) == 9 * t + 8 and T(T(3 * (4 * t + 3))) == 9 * t + 7 for t in list(range(0, 20000)) + [rnd.getrandbits(300) for _ in range(2000)])
ok1 = all(T(T(4 * t + 1)) == 3 * t + 1 and T(T(3 * (4 * t + 1))) == 9 * (3 * t + 1) - 1 for t in list(range(0, 20000)) + [rnd.getrandbits(300) for _ in range(2000)])
o23 = [23]; o69 = [69]
for _ in range(5):
    o23.append(T(o23[-1])); o69.append(T(o69[-1]))
out["identities"] = {"m=4t+3: T2(m)=9t+8 and T2(3m)=9t+7": ok3, "m=4t+1: T2(m)=3t+1 and T2(3m)=9(3t+1)-1": ok1, "orbit23": o23, "orbit69": o69}
print("A identities:", out["identities"], flush=True)

@njit(cache=True)
def Tn(x):
    if x & 1:
        return (3 * x + 1) >> 1
    return x >> 1

@njit(cache=True)
def literal_counts(a, b, imax):
    """Pairs (m, a*m+b).  Class r mod 2^i counted as merged at step i iff T^i(m) == T^i(a*m+b) for the two
    representatives m = r + 2^i and m = r + 2*2^i (T^i is affine on the class, so two points decide it).
    Only classes whose parent had not merged are examined, so the counts are first merges."""
    first = np.zeros(imax + 1, np.int64)
    alive = np.zeros(1, np.int64)
    merged_res = np.full(8, -1, np.int64)
    nm = 0
    for i in range(1, imax + 1):
        nxt = np.empty(2 * alive.size, np.int64)
        cnt = 0
        for idx in range(alive.size):
            r0 = alive[idx]
            for bit in range(2):
                r = r0 + (bit << (i - 1))
                ok = True
                for t in range(1, 3):
                    m = r + (t << i)
                    x = m
                    y = a * m + b
                    for _ in range(i):
                        x = Tn(x)
                        y = Tn(y)
                    if x != y:
                        ok = False
                        break
                if ok:
                    first[i] += 1
                    if nm < 8:
                        merged_res[nm] = r + (i << 40)
                        nm += 1
                else:
                    nxt[cnt] = r
                    cnt += 1
        alive = nxt[:cnt].copy()
    return first, merged_res

@njit(cache=True)
def affine_counts(a, b, imax):
    """Same counts by depth-first search carrying T^i on the class exactly:
    T^i(r + 2^i t) = x + 3^ox t,   T^i(a (r + 2^i t) + b) = y + a 3^oy t.  Merged iff x == y and 3^ox == a 3^oy."""
    pw = np.ones(imax + 8, np.int64)
    for i in range(1, pw.size):
        pw[i] = 3 * pw[i - 1]
    first = np.zeros(imax + 1, np.int64)
    sx = np.zeros(imax + 1, np.int64); sox = np.zeros(imax + 1, np.int64)
    sy = np.zeros(imax + 1, np.int64); soy = np.zeros(imax + 1, np.int64)
    sp = np.zeros(imax + 1, np.int64)
    sx[0] = 0; sy[0] = b
    depth = 0
    nodes = 0
    while depth >= 0:
        if depth == imax or sp[depth] == 2:
            depth -= 1
            continue
        bit = sp[depth]
        sp[depth] += 1
        nodes += 1
        x = sx[depth] + pw[sox[depth]] * bit
        y = sy[depth] + a * pw[soy[depth]] * bit
        ox = sox[depth]; oy = soy[depth]
        if x & 1:
            x = (3 * x + 1) >> 1; ox += 1
        else:
            x >>= 1
        if y & 1:
            y = (3 * y + 1) >> 1; oy += 1
        else:
            y >>= 1
        if x == y and pw[ox] == a * pw[oy]:
            first[depth + 1] += 1
            continue
        depth += 1
        sx[depth] = x; sox[depth] = ox; sy[depth] = y; soy[depth] = oy; sp[depth] = 0
    return first, nodes

NOTE = {"3m": [0, 0, 0, 0, 1, 2, 4, 7, 11, 18, 30, 51, 88, 154, 273, 487],
        "9m": [0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 9, 22, 47, 94, 185, 367],
        "27m": [0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 9, 19, 39, 82, 176],
        "n+1": [0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19]}
JSON30 = {"3m": [0, 0, 0, 0, 1, 2, 4, 7, 11, 18, 30, 51, 88, 154, 273, 487, 878, 1600, 2936, 5430, 10125, 18996, 35816, 67867, 129118, 246489, 472046, 906320, 1744110, 3362973],
          "9m": [0, 0, 0, 0, 0, 0, 0, 0, 1, 3, 9, 22, 47, 94, 185, 367, 716, 1405, 2753, 5364, 10426, 20253, 39306, 76225, 147848, 286801, 556424, 1080248, 2097551, 4075385],
          "27m": [0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 9, 19, 39, 82, 176, 364, 759, 1554, 3146, 6344, 12723, 25370, 50465, 100094, 198226, 392189, 774385, 1528616, 3016169],
          "n+1": [0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, 34, 60, 106, 190, 341, 623, 1148, 2124, 3963, 7451, 14072, 26699, 50913, 97379, 186769, 359164, 692079, 1336125, 2583668]}
NOTE_PCT = {"3m": (12.1, 22.3, 28.5), "9m": (0.0, 3.7, 10.2), "27m": (0.0, 1.8, 5.9)}
LIT = int(sys.argv[1]) if len(sys.argv) > 1 else 24
DEEP = int(sys.argv[2]) if len(sys.argv) > 2 else 30
out["counts"] = {}
for name, a, b in (("3m", 3, 0), ("9m", 9, 0), ("27m", 27, 0), ("n+1", 1, 1)):
    t1 = time.time()
    fl, mres = literal_counts(a, b, LIT)
    t2 = time.time()
    fa, nodes = affine_counts(a, b, DEEP)
    t3 = time.time()
    fl = fl[1:].tolist(); fa = fa[1:].tolist()
    dens = np.cumsum(np.array(fa) / 2.0 ** np.arange(1, DEEP + 1))
    rec = {"literal_two_representatives_to_step": LIT, "literal_counts": fl,
           "affine_dfs_to_step": DEEP, "affine_counts": fa, "dfs_nodes": int(nodes),
           "literal_equals_affine_on_overlap": fl == fa[:LIT],
           "equals_note_table_(first %d)" % len(NOTE[name]): fa[:len(NOTE[name])] == NOTE[name],
           "equals_authors_json_to_30": fa == JSON30[name][:DEEP],
           "merged_within_8_16_30_percent": [round(100 * float(dens[k - 1]), 4) for k in (8, 16, 30) if k <= DEEP],
           "first_merging_classes_(residue, modulus 2^i)": [(int(v & ((1 << 40) - 1)), int(v >> 40)) for v in mres if v >= 0][:6]}
    if name in NOTE_PCT:
        rec["note_percent"] = NOTE_PCT[name]
    out["counts"][name] = rec
    print(f"A2 {name}: literal(to {LIT}) {t2-t1:.1f}s, affine DFS(to {DEEP}) {t3-t2:.1f}s, nodes {nodes:,}")
    for k, v in rec.items():
        print("     ", k, ":", v)
    sys.stdout.flush()
json.dump(out, open("a_rules_counts.json", "w"), indent=1)
print(f"total {time.time()-t0:.0f}s")
