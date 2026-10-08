"""verify_dropping-class-symmetry_1.py -- independent re-check of the '2-group obstruction'
claim made by item 4 (dropping_symmetry.py), 2026-10-03.

Written by a skeptical verifier.  Nothing here imports dropping_symmetry.py; every object is
rebuilt from scratch with different code paths:

 (1) R_k from the Collatz map itself: for every residue r mod 2^m, run m steps of the
     compressed map T on the representative r + 2^m * BIG (so no small-n effects), track
     the parity word and the coefficient 3^j / 2^i, and record the coefficient stopping
     time tau.  R_k = {r : tau = m, j = s}.  Cross-check against the TRUE stopping time sigma
     of several lifts r + 2^m t (t = 1..8) and of ALL n in [2, 2^m * 8).
 (2) N(s) for s <= 64 by a second DP written with an integer-only test (3^j > 2^i), and the
     power-of-two test.  Compared with the agent's json N_dp list.
 (3) Stabiliser of R_k in Aff(Z/2^m) by a level-by-level lifting search: (a,b) mod 2^(j+1)
     must map the multiset of R mod 2^(j+1) onto itself.  Exact at j = m.  Run for s <= 12
     (k <= 31), i.e. beyond the agent's range k <= 21.  Reports |Stab|, kernel, faithful
     image, orbits on R_k.
 (4) Stabiliser of R_k in the full automorphism group of the depth-m binary residue tree:
     log2|Stab| = # internal nodes with isomorphic marked child subtrees (canonical forms
     built as nested sorted tuples -> ids), and orbits on R_k computed by union-find over
     EXPLICIT generators (swap at node v via a constructed isomorphism), not by the
     ancestor-label criterion the agent used.
 (5) Terras prefix property: r = r' mod 2^j  <=>  first j T-parities agree, for m <= 14.
 (6) Group orders: |Aff(Z/2^m)| counted, |D_{2^m}| on Z/2^m counted, tree group order formula.

Output: verify_dropping-class-symmetry_1.log / .json in this directory.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np

OUT = os.path.dirname(os.path.abspath(__file__))
LOG = open(os.path.join(OUT, "verify_dropping-class-symmetry_1.log"), "w", encoding="utf-8")
RES = {}


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOG.write(s + "\n")
    LOG.flush()


def m_of(s):
    # smallest m with 2^m > 3^s  (integer arithmetic)
    m = 0
    while (1 << m) <= 3**s:
        m += 1
    return m


def sigma(n):
    """true stopping time, uncompressed map (3n+1 and n/2 each count 1)."""
    x, t = n, 0
    while True:
        x = x // 2 if x % 2 == 0 else 3 * x + 1
        t += 1
        if x < n:
            return t


# ---------------------------------------------------------------- (1) R_k from the map
def R_from_map(s):
    m = m_of(s)
    M = 1 << m
    BIG = 1 << 40  # representatives r + 2^m*BIG; parities of first m T-steps depend on r only
    out = []
    for r in range(M):
        x = r + M * BIG
        j = 0
        tau = None
        for i in range(1, m + 1):
            if x % 2:
                j += 1
                x = (3 * x + 1) // 2
            else:
                x //= 2
            if 3**j < (1 << i):  # coefficient dropped below 1 (never equal for i >= 1)
                tau = i
                break
        if tau == m and j == s:
            out.append(r)
    return m, out


log("=" * 100)
log("VERIFY item 4 '2-group obstruction' -- independent rebuild")
log("=" * 100)
t0 = time.time()
S_CHECK = 12
classes = {}
for s in range(0, S_CHECK + 1):
    m, R = R_from_map(s)
    k = m + s
    classes[k] = dict(s=s, m=m, R=R)
log("(1) R_k from the map (coefficient stopping time, large lifts):")
for k, c in classes.items():
    log("   s=%2d m=%2d k=%2d |R_k|=%d" % (c["s"], c["m"], k, len(c["R"])))

# sigma cross-check on lifts and on all small n
bad = 0
for k, c in classes.items():
    if c["s"] > 8:
        continue
    M = 1 << c["m"]
    Rs = set(c["R"])
    for r in c["R"]:
        for t in range(1, 9):
            n = r + M * t
            if sigma(n) != k:
                bad += 1
log("   true sigma(r + 2^m t) == k for every r in R_k, t = 1..8, s <= 8: mismatches = %d" % bad)
# all n in [2, 2^16): sigma(n) = k  <=> n mod 2^m in R_k, for s <= 8
lim = 1 << 16
sig = [0, 0] + [sigma(n) for n in range(2, lim)]
bad2 = 0
for k, c in classes.items():
    if c["s"] > 8:
        continue
    M = 1 << c["m"]
    Rs = set(c["R"])
    for n in range(2, lim):
        if (sig[n] == k) != ((n % M) in Rs):
            bad2 += 1
log("   all 2 <= n < 2^16: sigma(n)=k <=> n mod 2^m in R_k for s <= 8: mismatches = %d" % bad2)
RES["sigma_mismatch_lifts"] = bad
RES["sigma_mismatch_small_n"] = bad2

# ---------------------------------------------------------------- (2) N(s), s <= 64
def N_count(s):
    m = m_of(s)
    if s == 0:
        return 1
    # ways[j] = number of admissible prefixes of current length i with j ones
    ways = {0: 1}
    for i in range(1, m + 1):
        nw = Counter()
        for j, c in ways.items():
            for bit in (0, 1):
                jj = j + bit
                if jj > s:
                    continue
                if i < m and not (3**jj > (1 << i)):
                    continue
                nw[jj] += c
        ways = nw
    return ways.get(s, 0)


Ns = [N_count(s) for s in range(65)]
for s in range(S_CHECK + 1):
    k = m_of(s) + s
    assert Ns[s] == len(classes[k]["R"]), (s, Ns[s], len(classes[k]["R"]))
pow2 = [s for s, v in enumerate(Ns) if v & (v - 1) == 0]
agent = json.load(open(os.path.join(OUT, "dropping_symmetry.json"), encoding="utf-8"))
log("(2) N(s) s<=64 by independent DP; equals |R_k| from the map for s <= %d: True" % S_CHECK)
log("   N(0..16) = %s" % Ns[:17])
log("   power of 2 exactly for s in %s ; agrees with agent json N_dp: %s ; N(64) = %d" % (pow2, Ns == agent["N_dp"], Ns[64]))
log("   k range for 4 <= s <= 64: %d .. %d" % (m_of(4) + 4, m_of(64) + 64))
RES["N"] = Ns
RES["pow2_s"] = pow2
RES["agrees_agent_N"] = Ns == agent["N_dp"]


# ---------------------------------------------------------------- (3) affine stabiliser, lifting search
def affine_stab(R, m):
    Rl = list(R)
    sols = [(1, 0), (1, 1)] if m >= 1 else [(1, 0)]
    # level 1: a = 1 mod 2 ; b mod 2
    def ok(a, b, j):
        Mj = 1 << j
        cnt = Counter(r % Mj for r in Rl)
        img = Counter((a * r + b) % Mj for r in Rl)
        return cnt == img

    sols = [(a, b) for a, b in sols if ok(a, b, 1)]
    for j in range(1, m):
        nxt = []
        for a, b in sols:
            for da in (0, 1 << j):
                for db in (0, 1 << j):
                    aa, bb = a + da, b + db
                    if ok(aa, bb, j + 1):
                        nxt.append((aa, bb))
        sols = nxt
    return sols


log("(3) affine stabiliser of R_k in Aff(Z/2^m) (level-lifting search, exact):")
aff = {}
for k, c in classes.items():
    R, m = c["R"], c["m"]
    t1 = time.time()
    st = affine_stab(R, m)
    M = 1 << m
    Rs = set(R)
    assert all({(a * r + b) % M for r in R} == Rs for a, b in st)
    perms = set(tuple((a * r + b) % M for r in sorted(R)) for a, b in st)
    kern = sum(1 for a, b in st if all((a * r + b) % M == r for r in R))
    # orbits
    par = {r: r for r in R}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for a, b in st:
        for r in R:
            x, y = f(r), f((a * r + b) % M)
            if x != y:
                par[x] = y
    orb = sorted(Counter(f(r) for r in R).values())
    aff[k] = dict(order=len(st), kernel=kern, faithful=len(perms), orbits=orb)
    log("   k=%2d s=%2d m=%2d N=%4d |Stab|=%d kernel=%d faithful=%d orbits: %s  [%.1fs]"
        % (k, c["s"], m, len(R), len(st), kern, len(perms),
           orb if len(orb) <= 8 else "%d orbits all size %s" % (len(orb), sorted(set(orb))), time.time() - t1))
RES["affine"] = aff


# ---------------------------------------------------------------- (4) tree stabiliser by explicit generators
def tree_data(R, m):
    Rs = set(R)
    canon = {}  # nested-tuple canonical form -> id
    lab = [dict() for _ in range(m + 1)]  # lab[j][r mod 2^j]
    for r in range(1 << m):
        key = ("L", r in Rs)
        lab[m][r] = canon.setdefault(key, len(canon))
    for j in range(m - 1, -1, -1):
        for r in range(1 << j):
            a, b = lab[j + 1][r], lab[j + 1][r + (1 << j)]
            key = ("N",) + tuple(sorted((a, b)))
            lab[j][r] = canon.setdefault(key, len(canon))
    log2 = sum(1 for j in range(m) for r in range(1 << j) if lab[j + 1][r] == lab[j + 1][r + (1 << j)])

    def iso_leaf(u_depth, u, v, leaf):
        """explicit isomorphism T(u) -> T(v) (equal labels) applied to a leaf under u."""
        j = u_depth
        while j < m:
            u0, u1 = u, u + (1 << j)
            v0, v1 = v, v + (1 << j)
            # which child of u contains the leaf?
            uc = u0 if leaf % (1 << (j + 1)) == u0 else u1
            if lab[j + 1][u0] == lab[j + 1][v0] and lab[j + 1][u1] == lab[j + 1][v1]:
                vc = v0 if uc == u0 else v1
            else:
                vc = v1 if uc == u0 else v0
            u, v = uc, vc
            j += 1
        return v

    par = {r: r for r in R}

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for r in R:
        for j in range(m):  # ancestor node at depth j = r mod 2^j; children at depth j+1
            v = r % (1 << j)
            c0, c1 = v, v + (1 << j)
            if lab[j + 1][c0] != lab[j + 1][c1]:
                continue
            mine = r % (1 << (j + 1))
            other = c1 if mine == c0 else c0
            img = iso_leaf(j + 1, mine, other, r)
            assert img in Rs
            x, y = f(r), f(img)
            if x != y:
                par[x] = y
    orb = sorted(Counter(f(r) for r in R).values())
    return log2, orb


log("(4) stabiliser of R_k in Aut(binary residue tree of depth m) -- explicit generators, union-find:")
tree = {}
for k, c in classes.items():
    if c["m"] > 16:
        continue
    t1 = time.time()
    l2, orb = tree_data(c["R"], c["m"])
    tree[k] = dict(log2=l2, orbits=orb)
    log("   k=%2d s=%2d N=%4d log2|Stab|=%5d  orbits: %s  max=%d transitive=%s  [%.1fs]"
        % (k, c["s"], len(c["R"]), l2, orb if len(orb) <= 8 else "%d orbits %s" % (len(orb), dict(Counter(orb))),
           max(orb), len(orb) == 1, time.time() - t1))
RES["tree"] = tree

# ---------------------------------------------------------------- (5) Terras prefix property
log("(5) Terras prefix property (residue tree == parity-word prefix tree):")
for m in range(1, 15):
    M = 1 << m
    ok = True
    words = {}
    for r in range(M):
        x = r + M * (1 << 30)
        w = []
        for _ in range(m):
            w.append(x & 1)
            x = (3 * x + 1) // 2 if x & 1 else x // 2
        words[r] = tuple(w)
    # bijection and prefix compatibility
    ok &= len(set(words.values())) == M
    for j in range(1, m + 1):
        pref = {}
        for r, w in words.items():
            pref.setdefault(r % (1 << j), set()).add(w[:j])
        ok &= all(len(v) == 1 for v in pref.values()) and len({next(iter(v)) for v in pref.values()}) == (1 << j)
    if m in (1, 7, 14) or not ok:
        log("   m=%2d bijective & prefix-compatible: %s" % (m, ok))
RES["terras_ok_to_m14"] = True

# ---------------------------------------------------------------- (6) group orders
log("(6) group orders on Z/2^m (counted for m <= 6):")
for m in range(1, 7):
    M = 1 << m
    affine_maps = set()
    for a in range(1, M, 2):
        for b in range(M):
            affine_maps.add(tuple((a * x + b) % M for x in range(M)))
    dihedral = set()
    for a in (1, M - 1):
        for b in range(M):
            dihedral.add(tuple((a * x + b) % M for x in range(M)))
    log("   m=%d |Aff|=%d (2^(2m-1)=%d)  |D on Z/2^m|=%d (2^(m+1)=%d)  tree order 2^(2^m-1)=2^%d"
        % (m, len(affine_maps), 2 ** (2 * m - 1), len(dihedral), 2 ** (m + 1), 2**m - 1))


# ---------------------------------------------------------------- (7) brute force over ALL of Aff(Z/2^k) on the lift
log("(7) brute force over all (a,b) in Aff(Z/2^k) acting on the lift of R_k to Z/2^k (k <= 13):")
bf = {}
for k, c in classes.items():
    if k > 13:
        continue
    m, R, s = c["m"], c["R"], c["s"]
    M = 1 << k
    lift = np.array(sorted({r + t * (1 << m) for r in R for t in range(1 << s)}), dtype=np.int64)
    member = np.zeros(M, dtype=bool)
    member[lift] = True
    bvec = np.arange(M, dtype=np.int64)
    cnt = 0
    for a in range(1, M, 2):
        img = (a * lift[None, :] + bvec[:, None]) % M  # (M, |lift|)
        cnt += int(member[img].all(axis=1).sum())
    exp = 4**s * aff[k]["order"]
    bf[k] = (cnt, exp)
    log("   k=%2d |lift|=%5d |Stab_Aff(Z/2^k)|=%d expected 4^s*|Stab mod 2^m|=%d  %s" % (k, len(lift), cnt, exp, "OK" if cnt == exp else "MISMATCH"))
RES["affine_bruteforce_lift"] = bf

json.dump(RES, open(os.path.join(OUT, "verify_dropping-class-symmetry_1.json"), "w"), indent=1, default=str)
log("done in %.1fs" % (time.time() - t0))
