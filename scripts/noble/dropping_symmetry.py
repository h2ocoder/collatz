"""dropping_symmetry.py -- ITEM 4 of the noble-polyhedra investigation (2026-10-03).

QUESTION.  Noble polyhedra (Grunbaum 1994 'Polyhedra with hollow faces'; Hill 2026,
arXiv 2607.28711) are isohedral AND isogonal: a FINITE point group acts transitively
on the faces and on the vertices.  Do the integer dropping / stopping classes
Set_k = {n : stopping time sigma(n) = k} carry symmetry of that kind -- a finite
group acting transitively on the class, or on a geometric object attached to it --
or only translation / tree structure (a Z-action)?

WHAT IS COMPUTED (exact integer / Fraction arithmetic unless stated).

 (a) Terras enumeration.  For s = 0..S_MAX odd steps put m(s) = smallest m with
     2^m > 3^s and k = m + s  (= ceil(s log2 6), OEIS A122437).  The admissible
     compressed parity words ('T-words': length m, exactly s ones, prefix condition
     3^{s_i} >= 2^i for every i < m) are enumerated and mapped to their residues
     r mod 2^m by the Terras bijection.  |R_k| = N(s) (OEIS A100982).  Verified on
     every 2 <= n <= 2^20:  sigma(n) = k  <=>  n mod 2^m in R_k, and the orbital
     oddity of every member is s (so tau = sigma, Terras's coefficient-stopping-time
     equality, holds on that range; it is conjectural in general).
     Also: the uncompressed parity vectors (length k, 'f-words', 1 -> 10) of all
     members <= 2^20 are read off directly and compared with the enumerated set; the
     lifted statement 'n in Set_k iff n mod 2^k in R_k' is checked literally; the repo
     library (core.stopping_time / stopping_destination, dropping.orbital_oddity,
     stopping.stopping_modulus_for_class, dropping._dropping_modulus_count) is
     cross-checked; N(s) is recomputed by a DP for s <= 64 (power-of-2 test).
 (b) Symmetry.  Stabiliser of R_k in Aff(Z/2^m) = {x -> ax+b, a odd} (exact; the
     lift to Z/2^k is brute-forced for k <= 12 as a cross-check), in the full
     automorphism group of the binary residue tree (= all 2-adic isometries of Z_2
     mod 2^m; orbits by AHU canonical labels, exact), and in the hyperoctahedral
     group (signed coordinate permutations) for the T-words (B_m) and the f-words
     (B_k); exact backtracking, cross-checked by brute force over all coordinate
     permutations whenever the word length is <= 8.  Kernel / faithful image /
     orbits / transitivity for each.
 (c) The 0/1-polytopes conv(T-words) and conv(f-words): dimension, EXACT isometry
     group (automorphisms of the Hamming-distance-labelled complete graph),
     EXACT affine symmetry group (automorphisms of the Gram matrix of the
     homogenised vertices in the invariant form Q^{-1}, Q = sum v v^T: Bremner,
     Dutour Sikiric, Pasechnik, Rehn, Schuermann, LMS J. Comput. Math. 17 (2014)),
     and -- where qhull finishes -- facets, facet orbits and the COMBINATORIAL
     automorphism group (vertex-facet incidence graph).  The Hamming-distance
     <= 2 graph automorphism group (networkx VF2++) is reported as the proxy the
     task asked for; distance 1 never occurs (constant weight s).
 (d) Paper 2 geometry: stopping points of a Stopping Modulus, the coaxal pencil of
     Stopping Circles through 0 and F, the (k,s) rays of pencil points.  Which
     transformation groups act transitively (answer: Z-actions only; no finite
     group, and the conformal stabiliser of a modulus' circle family acts trivially).
 (e) Three candidate 'polyhedron class' constructions, each tested and labelled.

Outputs (this directory): dropping_symmetry.log, dropping_symmetry.json,
dropping_symmetry_pencil.png.   Usage:  python -X utf8 dropping_symmetry.py [S_MAX]
(default S_MAX = 8, i.e. every non-empty class k <= 21; the task's range k <= 16 is S_MAX = 6).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import sympy as sp

sys.path.insert(0, "C:/repos/collatz")
from collatz.core import stopping_destination, stopping_time  # noqa: E402
from collatz.dropping import _dropping_modulus_count, orbital_oddity  # noqa: E402
from collatz.geometry import pencil_ray_direction, stopping_pencil_point  # noqa: E402
from collatz.stopping import stopping_modulus_for_class  # noqa: E402

OUT = os.path.dirname(os.path.abspath(__file__))
LOGF = open(os.path.join(OUT, "dropping_symmetry.log"), "w", encoding="utf-8")
S_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
NMAX = 2**20
RESULTS: dict = {"S_MAX": S_MAX, "NMAX": NMAX, "classes": {}}


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    LOGF.write(s + "\n")
    LOGF.flush()


# ----------------------------------------------------------------------------
# (a) Terras enumeration
# ----------------------------------------------------------------------------
def T(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def m_of_s(s):
    m = 0
    while 2**m <= 3**s:
        m += 1
    return m


def admissible_T_words(s):
    """All length-m 0/1 words with s ones whose prefixes satisfy 3^{s_i} >= 2^i (i < m)."""
    m = m_of_s(s)
    if s == 0:
        return m, [(0,)]
    out = []

    def rec(prefix, ones):
        i = len(prefix)
        if i == m:
            if ones == s:
                out.append(tuple(prefix))
            return
        for bit in (1, 0):
            o = ones + bit
            if o > s or s - o > m - i - 1:
                continue
            if i + 1 < m and 3**o < 2 ** (i + 1):
                continue
            rec(prefix + [bit], o)

    rec([], 0)
    return m, out


def residue_of_T_word(w):
    """Terras bijection: the unique r mod 2^m whose first m T-parities are w."""
    r = 0
    for i in range(len(w)):
        x = r
        for _ in range(i):
            x = T(x)
        if (x % 2) != w[i]:
            r += 2**i
    return r


def T_word_of(n, m):
    w = []
    for _ in range(m):
        w.append(n % 2)
        n = T(n)
    return tuple(w)


def f_word(w):
    out = []
    for b in w:
        out += [1, 0] if b == 1 else [0]
    return tuple(out)


def stopping_data(nmax):
    """Vectorised: sigma(n), orbital oddity, destination for 2 <= n <= nmax (uncompressed map)."""
    n = np.arange(2, nmax + 1, dtype=np.int64)
    x = n.copy()
    sigma = np.zeros(len(n), dtype=np.int64)
    odd = np.zeros(len(n), dtype=np.int64)
    dest = np.zeros(len(n), dtype=np.int64)
    active = np.ones(len(n), dtype=bool)
    steps = 0
    while active.any():
        idx = np.nonzero(active)[0]
        xa = x[idx]
        is_odd = (xa & 1) == 1
        xa = np.where(is_odd, 3 * xa + 1, xa // 2)
        assert int(xa.max()) < 2**62
        odd[idx] += is_odd
        steps += 1
        x[idx] = xa
        dropped = xa < n[idx]
        sigma[idx[dropped]] = steps
        dest[idx[dropped]] = xa[dropped]
        active[idx[dropped]] = False
    return n, sigma, odd, dest


# ----------------------------------------------------------------------------
# generic permutation-group bookkeeping
# ----------------------------------------------------------------------------
def orbits_of_perms(N, perms):
    parent = list(range(N))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for p in perms:
        for i, j in enumerate(p):
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    groups = {}
    for i in range(N):
        groups.setdefault(find(i), []).append(i)
    return sorted(groups.values(), key=lambda g: (len(g), g))


def group_summary(N, induced_perms, total_elements):
    faithful = set(induced_perms)
    kernel = sum(1 for p in induced_perms if all(i == j for i, j in enumerate(p)))
    orbs = orbits_of_perms(N, faithful)
    return {
        "stabiliser_order": total_elements,
        "kernel_order": kernel,
        "faithful_order": len(faithful),
        "orbit_sizes": sorted(len(o) for o in orbs),
        "n_orbits": len(orbs),
        "transitive": len(orbs) == 1,
        "orbits": orbs,
    }


# ----------------------------------------------------------------------------
# (b1) affine stabiliser of R in Aff(Z/2^m)
# ----------------------------------------------------------------------------
def affine_stabilizer(R, m):
    M = 2**m
    Rarr = np.array(sorted(R), dtype=np.int64)
    Rset = frozenset(int(r) for r in Rarr)
    r0 = int(Rarr[0])
    idx = np.arange(M, dtype=np.int64)
    diffs = (Rarr[:, None] - Rarr[None, :]) % M
    Dcount = np.bincount(diffs.ravel(), minlength=M)  # multiset of differences
    elems = []
    for a in range(1, M, 2):
        if not np.array_equal(Dcount[(a * idx) % M], Dcount):
            continue
        aR = (a * Rarr) % M
        for b in {(r0 - a * int(r)) % M for r in Rarr}:
            img = (aR + b) % M
            if frozenset(int(v) for v in img) == Rset:
                elems.append((a, int(b)))
    return elems


def affine_induced(R, m, elems):
    M = 2**m
    Rs = sorted(R)
    pos = {r: i for i, r in enumerate(Rs)}
    return [tuple(pos[(a * r + b) % M] for r in Rs) for a, b in elems]


def affine_stabilizer_bruteforce_lift(R, m, k):
    """Brute force over all (a,b) in Aff(Z/2^k) for the full preimage of R under reduction mod 2^m."""
    M = 2**k
    Rl = np.array(sorted({r + j * 2**m for r in R for j in range(2 ** (k - m))}), dtype=np.int64)
    key = np.sort(Rl)
    b = np.arange(M, dtype=np.int64)
    count = 0
    for a in range(1, M, 2):
        img = (a * Rl[None, :] + b[:, None]) % M
        img.sort(axis=1)
        count += int(np.all(img == key[None, :], axis=1).sum())
    return count, len(Rl)


# ----------------------------------------------------------------------------
# (b2) hyperoctahedral stabiliser of a 0/1 matrix's row set
# ----------------------------------------------------------------------------
def signed_perm_stabilizer(M, cap=2_000_000):
    """All (pi, eps) in B_m with { row ^ eps permuted by pi } = rows(M)  (exact backtracking)."""
    M = np.asarray(M, dtype=np.int64)
    N, m = M.shape
    colsum = M.sum(axis=0)
    img = np.zeros((N, m), dtype=np.int64)
    pi = [-1] * m
    eps = [0] * m
    used = [False] * m
    elems = []
    capped = [False]

    def rows_match(targets):
        t = sorted(targets)
        w = 1 << np.arange(len(t), dtype=np.int64)
        return np.array_equal(np.sort(img[:, t] @ w), np.sort(M[:, t] @ w))

    def rec(j, targets):
        if len(elems) >= cap:
            capped[0] = True
            return
        if j == m:
            elems.append((tuple(pi), tuple(eps)))
            return
        for tgt in range(m):
            if used[tgt]:
                continue
            for e in (0, 1):
                col = M[:, j] ^ e
                if int(col.sum()) != int(colsum[tgt]):
                    continue
                img[:, tgt] = col
                pi[j], eps[j], used[tgt] = tgt, e, True
                if rows_match(targets + [tgt]):
                    rec(j + 1, targets + [tgt])
                used[tgt] = False
        pi[j] = -1

    rec(0, [])
    return elems, capped[0]


def signed_perm_induced(M, elems):
    M = np.asarray(M, dtype=np.int64)
    N, m = M.shape
    w = 1 << np.arange(m, dtype=np.int64)
    pos = {int(v): i for i, v in enumerate(M @ w)}
    out = []
    for pi, eps in elems:
        img = np.zeros_like(M)
        for j in range(m):
            img[:, pi[j]] = M[:, j] ^ eps[j]
        out.append(tuple(pos[int(v)] for v in img @ w))
    return out


# ----------------------------------------------------------------------------
# (c) exact isometry group of a finite point set from its distance matrix
#     (individualisation + colour refinement; every leaf is verified)
# ----------------------------------------------------------------------------
def refine_pair(Dm, cA, cB):
    N = len(cA)
    cA = cA.copy()
    cB = cB.copy()
    while True:
        K = int(max(cA.max(), cB.max())) + 1
        keyA = Dm * K + cA[None, :]
        keyB = Dm * K + cB[None, :]
        keyA.sort(axis=1)
        keyB.sort(axis=1)
        rows = np.concatenate(
            [np.concatenate([cA[:, None], keyA], axis=1), np.concatenate([cB[:, None], keyB], axis=1)], axis=0
        )
        _, inv = np.unique(rows, axis=0, return_inverse=True)
        inv = np.asarray(inv).ravel()
        nA, nB = inv[:N], inv[N:]
        nK = int(inv.max()) + 1
        if np.bincount(nA, minlength=nK).tolist() != np.bincount(nB, minlength=nK).tolist():
            return None
        if len(np.unique(nA)) == len(np.unique(cA)):
            return nA, nB
        cA, cB = nA, nB


def find_aut(Dm, cA, cB):
    """One automorphism of the labelled complete graph compatible with colourings (cA on the
    domain, cB on the codomain), or None.  Complete: backtracks over every candidate image."""
    r = refine_pair(Dm, cA, cB)
    if r is None:
        return None
    cA, cB = r
    N = len(cA)
    ncol = int(cA.max()) + 1
    if ncol == N:
        posB = np.empty(N, dtype=np.int64)
        posB[cB] = np.arange(N)
        sigma = posB[cA]
        if np.array_equal(Dm[np.ix_(sigma, sigma)], Dm):
            return sigma
        return None
    counts = np.bincount(cA, minlength=ncol)
    cls = int(np.argmin(np.where(counts > 1, counts, N + 1)))
    v = int(np.nonzero(cA == cls)[0][0])
    for u in np.nonzero(cB == cls)[0]:
        cA2, cB2 = cA.copy(), cB.copy()
        cA2[v] = ncol
        cB2[int(u)] = ncol
        s = find_aut(Dm, cA2, cB2)
        if s is not None:
            return s
    return None


def isometry_group(Dm, lower_orbits=None):
    """Exact order and vertex orbits of Aut(Dm).  lower_orbits: orbits of a known subgroup
    (used only to skip searches when they already coincide with the refinement classes)."""
    N = len(Dm)
    c0 = np.zeros(N, dtype=np.int64)
    cA0, _ = refine_pair(Dm, c0, c0)
    classes = [sorted(np.nonzero(cA0 == c)[0].tolist()) for c in np.unique(cA0)]
    classes.sort(key=lambda g: (len(g), g))
    searches = 0
    if lower_orbits is not None and sorted(map(sorted, lower_orbits)) == sorted(map(sorted, classes)):
        orbits = classes
    else:
        rep = -np.ones(N, dtype=np.int64)
        orbits = []
        for v in range(N):
            if rep[v] >= 0:
                continue
            orb = [v]
            rep[v] = v
            for u in np.nonzero(cA0 == cA0[v])[0]:
                u = int(u)
                if u <= v or rep[u] >= 0:
                    continue
                cA, cB = cA0.copy(), cA0.copy()
                fresh = int(cA0.max()) + 1
                cA[v] = fresh
                cB[u] = fresh
                searches += 1
                if find_aut(Dm, cA, cB) is not None:
                    orb.append(u)
                    rep[u] = v
            orbits.append(sorted(orb))
        orbits.sort(key=lambda g: (len(g), g))
    # order by a stabiliser chain
    order = 1
    cA = cA0.copy()
    base = []
    while True:
        r = refine_pair(Dm, cA, cA)
        cA = r[0]
        counts = np.bincount(cA)
        nontriv = np.nonzero(counts > 1)[0]
        if len(nontriv) == 0:
            break
        cls = int(nontriv[0])
        members = np.nonzero(cA == cls)[0]
        v = int(members[0])
        orb_size = 1
        fresh = int(cA.max()) + 1
        for u in members[1:]:
            cA2, cB2 = cA.copy(), cA.copy()
            cA2[v] = fresh
            cB2[int(u)] = fresh
            searches += 1
            if find_aut(Dm, cA2, cB2) is not None:
                orb_size += 1
        order *= orb_size
        base.append((v, orb_size))
        cA[v] = fresh
    return order, orbits, base, searches


def facet_data(Mrows):
    """Facets of conv(rows) via qhull in affine-hull coordinates.  Returns (dim, facets as
    vertex-index tuples) or (dim, None) if qhull is not applicable / fails."""
    from scipy.spatial import ConvexHull

    P = np.asarray(Mrows, dtype=float)
    P0 = P - P.mean(axis=0)
    U, S, Vt = np.linalg.svd(P0, full_matrices=False)
    dim = int((S > 1e-9).sum())
    if dim <= 1:
        return dim, None
    X = P0 @ Vt[:dim].T
    try:
        hull = ConvexHull(X, qhull_options="Qt")
    except Exception as e:  # noqa: BLE001
        return dim, None
    facets = {}
    for eq in hull.equations:
        key = tuple(np.round(eq / np.linalg.norm(eq[:-1]), 7))
        if key in facets:
            continue
        on = np.nonzero(np.abs(X @ eq[:-1] + eq[-1]) < 1e-7)[0]
        facets[key] = tuple(sorted(int(i) for i in on))
    return dim, sorted(set(facets.values()))


def facet_orbits(Dm, facets):
    """Orbits of Aut(Dm) on facets (each facet = vertex set); exact, by labelled search."""
    N = len(Dm)
    F = len(facets)
    rep = [-1] * F
    orbs = []
    sizes = {}
    for i in range(F):
        if rep[i] >= 0:
            continue
        orb = [i]
        rep[i] = i
        for j in range(i + 1, F):
            if rep[j] >= 0 or len(facets[j]) != len(facets[i]):
                continue
            cA = np.zeros(N, dtype=np.int64)
            cB = np.zeros(N, dtype=np.int64)
            cA[list(facets[i])] = 1
            cB[list(facets[j])] = 1
            if find_aut(Dm, cA, cB) is not None:
                orb.append(j)
                rep[j] = i
        orbs.append(orb)
    return orbs


# ----------------------------------------------------------------------------
# helpers added in run 2: DP count, necklaces, tree automorphisms, affine and
# combinatorial symmetry groups of a 0/1 point set, brute-force B_n check
# ----------------------------------------------------------------------------
def fmt_orbits(sizes):
    """Compact orbit-size list for the log."""
    sizes = sorted(sizes)
    if len(sizes) <= 8:
        return str(sizes)
    from collections import Counter
    return "%d orbits {%s}" % (len(sizes), ", ".join("%dx%d" % (c, v) for v, c in sorted(Counter(sizes).items())))


def N_dp(s):
    """N(s) = number of admissible T-words, by dynamic programming over (prefix length, ones)."""
    if s == 0:
        return 1
    m = m_of_s(s)
    cnt = {0: 1}
    for i in range(m):
        new = {}
        for o, c in cnt.items():
            for b in (0, 1):
                o2 = o + b
                if o2 > s or (i + 1 < m and 3**o2 < 2 ** (i + 1)):
                    continue
                new[o2] = new.get(o2, 0) + c
        cnt = new
    return cnt.get(s, 0)


def necklace_count(m, s):
    """Number of binary necklaces of length m with exactly s ones (Burnside)."""
    g = math.gcd(m, s)
    tot = 0
    for d in range(1, g + 1):
        if g % d == 0:
            tot += sum(1 for j in range(1, d + 1) if math.gcd(j, d) == 1) * math.comb(m // d, s // d)
    return tot // m


def tree_orbits_residues(R, m):
    """Orbits on R of its stabiliser in Aut(binary residue tree of depth m).
    Node at depth j = residue mod 2^j, children r and r + 2^j.  AHU canonical labels;
    leaves x, y are in one orbit iff their ancestors carry equal labels at every depth
    (proof: swap at the first differing ancestor, then recurse).  Also returns
    log2 |Stab| = number of internal nodes whose two child subtrees are isomorphic."""
    Rs = set(R)
    intern = {}
    lab = {}
    for r in range(2**m):
        lab[(m, r)] = intern.setdefault(("leaf", r in Rs), len(intern))
    for j in range(m - 1, -1, -1):
        for r in range(2**j):
            a, b = lab[(j + 1, r)], lab[(j + 1, r + 2**j)]
            lab[(j, r)] = intern.setdefault(("node", min(a, b), max(a, b)), len(intern))
    log2_order = sum(1 for j in range(m) for r in range(2**j) if lab[(j + 1, r)] == lab[(j + 1, r + 2**j)])
    keys = {}
    for r in sorted(Rs):
        keys.setdefault(tuple(lab[(j, r % 2**j)] for j in range(m + 1)), []).append(r)
    return sorted(keys.values(), key=lambda g: (len(g), g)), log2_order


def tree_orbits_words(words, m):
    """Same on the prefix tree of {0,1}^m with the admissible words marked."""
    W = set(words)
    intern = {}
    lab = {}
    for w in itertools.product((0, 1), repeat=m):
        lab[w] = intern.setdefault(("leaf", w in W), len(intern))
    for j in range(m - 1, -1, -1):
        for p in itertools.product((0, 1), repeat=j):
            a, b = lab[p + (0,)], lab[p + (1,)]
            lab[p] = intern.setdefault(("node", min(a, b), max(a, b)), len(intern))
    keys = {}
    for w in sorted(W):
        keys.setdefault(tuple(lab[w[:j]] for j in range(m + 1)), []).append(w)
    return sorted(keys.values(), key=lambda g: (len(g), g))


def affine_gram_labels(Mrows):
    """Integer-labelled N x N matrix whose automorphisms are exactly the permutations of the
    rows induced by AFFINE maps (Bremner-Dutour Sikiric-Pasechnik-Rehn-Schuermann 2014):
    homogenise v -> (1, v), restrict to a column basis B, Q = B^T B, label (i,j) by
    b_i^T adj(Q) b_j (exact integers).  Returns (labels, affine dimension)."""
    V = np.asarray(Mrows, dtype=np.int64)
    N = len(V)
    Vh = np.concatenate([np.ones((N, 1), dtype=np.int64), V], axis=1)
    cols = []
    for j in range(Vh.shape[1]):
        if np.linalg.matrix_rank(Vh[:, cols + [j]].astype(float)) == len(cols) + 1:
            cols.append(j)
    B = Vh[:, cols]
    adj = sp.Matrix(B.T.tolist()) * sp.Matrix(B.tolist())
    adj = np.array(adj.adjugate().tolist(), dtype=object)
    Bo = B.astype(object)
    G = Bo.dot(adj).dot(Bo.T)
    vals = {}
    L = np.zeros((N, N), dtype=np.int64)
    for i in range(N):
        for j in range(N):
            L[i, j] = vals.setdefault(int(G[i, j]), len(vals))
    return L, len(cols) - 1


def incidence_labels(N, facets):
    """Labelled matrix of the vertex-facet incidence graph (diagonal marks the side)."""
    F = len(facets)
    L = np.zeros((N + F, N + F), dtype=np.int64)
    L[np.arange(N), np.arange(N)] = 3
    for f, fac in enumerate(facets):
        L[N + f, N + f] = 4
        for v in fac:
            L[v, N + f] = L[N + f, v] = 1
    return L


def brute_hyperoctahedral(M):
    """|Stab| of the row set in B_n by brute force over ALL n! coordinate permutations
    (the flip vector is then forced by the image of row 0: N candidates)."""
    M = np.asarray(M, dtype=np.int64)
    N, n = M.shape
    w = 1 << np.arange(n, dtype=np.int64)
    key = np.sort(M @ w)
    cnt = 0
    for pi in itertools.permutations(range(n)):
        P = M[:, pi]
        for t in range(N):
            if np.array_equal(np.sort((P ^ (P[0] ^ M[t])) @ w), key):
                cnt += 1
    return cnt


def polytope_profile(words, name):
    """Exact symmetry data of conv(words) for a constant-weight 0/1 word set."""
    M = np.array(words, dtype=np.int64)
    N = len(M)
    out = {"encoding": name, "N": N, "length": int(M.shape[1])}
    Dm = (M[:, None, :] != M[None, :, :]).sum(axis=2).astype(np.int64)
    dim = int(np.linalg.matrix_rank((M - M.mean(axis=0)).astype(float), tol=1e-9)) if N > 1 else 0
    out["dim"] = dim
    out["hamming_distances"] = sorted(set(Dm[np.triu_indices(N, 1)].tolist())) if N > 1 else []
    o, orbs, _, _ = isometry_group(Dm)
    out["isometry"] = dict(order=o, vertex_orbit_sizes=sorted(len(x) for x in orbs), transitive=len(orbs) == 1)
    out["_isometry_orbits"] = orbs
    L, adim = affine_gram_labels(M)
    assert adim == dim
    o, orbs, _, _ = isometry_group(L)
    out["affine"] = dict(order=o, vertex_orbit_sizes=sorted(len(x) for x in orbs), transitive=len(orbs) == 1)
    # proxy requested by the task: graph on the vertices with edges at Hamming distance 1 or 2
    A2 = ((Dm >= 1) & (Dm <= 2)).astype(np.int64) + 2 * np.eye(N, dtype=np.int64)
    o, orbs, _, _ = isometry_group(A2)
    out["G12_proxy"] = dict(order=o, vertex_orbit_sizes=sorted(len(x) for x in orbs), transitive=len(orbs) == 1,
                            degrees=sorted(set(((Dm >= 1) & (Dm <= 2)).sum(axis=1).tolist())))
    if N <= 12:  # independent check of the proxy group order with networkx VF2++
        G2 = nx.Graph()
        G2.add_nodes_from(range(N))
        G2.add_edges_from((i, j) for i in range(N) for j in range(i + 1, N) if 1 <= Dm[i, j] <= 2)
        out["G12_proxy"]["vf2pp_order"] = sum(1 for _ in nx.vf2pp_all_isomorphisms(G2, G2))
    out["facets"] = None
    if N >= 3 and dim >= 2 and ((dim <= 8 and N <= 90) or (dim <= 14 and N <= dim + 30)):
        _, facets = facet_data(M)
        if facets is not None:
            fo_iso = facet_orbits(Dm, facets)
            fo_aff = facet_orbits(L, facets)
            IL = incidence_labels(N, facets)
            co, corbs, _, _ = isometry_group(IL)
            cv = [x for x in corbs if x[0] < N]
            cf = [x for x in corbs if x[0] >= N]
            # f-vector edge count via the combinatorial criterion: {u,v} is an edge iff the facets
            # containing both have intersection exactly {u,v}  (valid for any polytope)
            inc = [set(f for f, fac in enumerate(facets) if v in fac) for v in range(N)]
            edges = 0
            for u in range(N):
                for v in range(u + 1, N):
                    common = inc[u] & inc[v]
                    meet = set(range(N))
                    for f in common:
                        meet &= set(facets[f])
                    if common and meet == {u, v}:
                        edges += 1
            if dim == 2:
                edges = len(facets)
            out["facets"] = dict(n_facets=len(facets), facet_sizes=sorted(len(f) for f in facets), n_edges=edges,
                                 facet_orbits_isometry=sorted(len(x) for x in fo_iso), facet_orbits_affine=sorted(len(x) for x in fo_aff),
                                 combinatorial_order=co, combinatorial_vertex_orbits=sorted(len(x) for x in cv),
                                 combinatorial_facet_orbits=sorted(len(x) for x in cf),
                                 combinatorially_vertex_transitive=len(cv) == 1, combinatorially_facet_transitive=len(cf) == 1)
    return out


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
t0 = time.time()
log("=" * 100)
log("ITEM 4 -- symmetry of the integer dropping / stopping classes   (S_MAX = %d, NMAX = 2^%d)" % (S_MAX, int(math.log2(NMAX))))
log("=" * 100)

log("\n(a) Terras enumeration -------------------------------------------------------------")
n_all, sigma_all, odd_all, dest_all = stopping_data(NMAX)
log("stopping times computed for 2 <= n <= %d  (max sigma = %d, mean = %.4f over all n, %.4f over odd n; density-weighted limits in (a4))"
    % (NMAX, int(sigma_all.max()), float(sigma_all.mean()), float(sigma_all[n_all % 2 == 1].mean())))
spectrum = {}
classes = {}
A100982_known = [1, 1, 2, 3, 7, 12, 30, 85, 173, 476, 961, 2652, 8045, 17637, 51033, 108950]  # s = 1..16 (OEIS)
log("%3s %3s %3s %6s %8s %8s %10s   %s" % ("s", "m", "k", "N(s)", "A100982", "ceil", "members<=NMAX", "T-words (first 4)"))
for s in range(0, S_MAX + 1):
    m, words = admissible_T_words(s)
    k = m + s
    assert k == (1 if s == 0 else math.ceil(s * math.log2(6)))
    residues = [residue_of_T_word(w) for w in words]
    for w, r in zip(words, residues):  # bijection check
        assert T_word_of(r, m) == w and T_word_of(r + 2**m, m) == w
    assert len(set(residues)) == len(residues)
    spectrum[k] = s
    classes[k] = dict(s=s, m=m, words=words, residues=residues)
    Ns = len(words)
    members = n_all[sigma_all == k]
    inR = np.isin(n_all % (2**m), np.array(residues))
    fwd = int(((sigma_all == k) & ~inR).sum())  # sigma = k but residue not in R
    bwd = int((inR & (sigma_all != k)).sum())  # residue in R but sigma != k
    oddok = bool(np.all(odd_all[sigma_all == k] == s))
    classes[k]["verify"] = dict(members_le_NMAX=int(len(members)), exceptions_forward=fwd, exceptions_backward=bwd,
                                oddity_all_equal_s=oddok, residue_set_equal=bool(set((members % 2**m).tolist()) == set(residues)) if len(members) else None)
    known = A100982_known[s - 1] if 1 <= s <= 16 else None
    log("%3d %3d %3d %6d %8s %8d %10d   %s" % (s, m, k, Ns, known, math.ceil(s * math.log2(6)) if s else 1, len(members),
                                              " ".join("".join(map(str, w)) for w in words[:4])))
    if known is not None:
        assert Ns == known, (s, Ns, known)
    assert fwd == 0 and bwd == 0 and oddok, (k, fwd, bwd, oddok)
present = sorted(set(sigma_all.tolist()))
off_spectrum = [k for k in present if k not in spectrum and k <= max(spectrum)]
log("sigma values present for n <= NMAX that are <= %d and NOT in the spectrum: %s  (empty classes k = %s)"
    % (max(spectrum), off_spectrum, [k for k in range(1, max(spectrum) + 1) if k not in spectrum]))
log("ESTABLISHED on 2 <= n <= 2^20: sigma(n) = k  <=>  n mod 2^{k-s} in R_k for every k in the spectrum up to %d;"
    " orbital oddity constant (= s) in every class; |R_k| = N(s) = A100982(s); classes off the spectrum A122437 are empty."
    % max(spectrum))
log("NOTE: 'n in Set_k iff n mod 2^k in R_k' is the lift of this (R_k mod 2^k = N(s)*2^s residues); the natural modulus is 2^{k-s}.")
RESULTS["spectrum"] = {int(k): int(s) for k, s in spectrum.items()}
RESULTS["off_spectrum_sigma_values"] = off_spectrum
RESULTS["max_sigma_below_NMAX"] = int(sigma_all.max())

# (a2) the uncompressed parity vectors (length k) read directly off every member <= NMAX
KMAX = max(classes)
xb = n_all.copy()
fbits = np.zeros(len(n_all), dtype=np.int64)
for i in range(KMAX):
    fbits |= (xb & 1) << i
    xb = np.where((xb & 1) == 1, 3 * xb + 1, xb // 2)
    assert int(xb.max()) < 2**62
log("\n(a2) parity vectors v in {0,1}^k (uncompressed map, 'f-words') read off every member n <= 2^20, and the literal mod-2^k statement:")
log("%3s %3s %6s %10s %12s %14s %18s %22s" % ("k", "s", "N(s)", "distinct v", "= enumerated", "ones(v) == s", "lift |R mod 2^k|", "sigma=k <=> n%2^k in lift"))
for k in sorted(classes):
    c = classes[k]
    s, m = c["s"], c["m"]
    fset = {sum(b << i for i, b in enumerate(f_word(w))) for w in c["words"]}
    seen = set(np.unique(fbits[sigma_all == k] & ((1 << k) - 1)).tolist())
    lift = np.array(sorted({r + j * 2**m for r in c["residues"] for j in range(2**s)}), dtype=np.int64)
    lift_ok = bool(np.array_equal(np.isin(n_all % 2**k, lift), sigma_all == k))
    ones_ok = all(sum(f_word(w)) == s for w in c["words"])
    c["f_words_verify"] = dict(distinct_observed=len(seen), equals_enumerated=seen == fset, ones_equal_s=ones_ok,
                               lift_size=int(len(lift)), lift_equivalence_holds=lift_ok)
    log("%3d %3d %6d %10d %12s %14s %18d %22s" % (k, s, len(c["words"]), len(seen), seen == fset, ones_ok, len(lift), lift_ok))
    assert seen == fset and ones_ok and lift_ok
log("ESTABLISHED on 2 <= n <= 2^20: the stopping-time-k members realise exactly the N(s) enumerated parity vectors of length k, each with"
    " s ones (orbital oddity), and sigma(n) = k <=> n mod 2^k lies in the lifted set of N(s)*2^s residues.")

# (a3) repo library cross-check
rng = np.random.default_rng(20261003)
sample = list(range(2, 2**14 + 1)) + sorted(int(x) for x in rng.integers(2**14 + 1, NMAX + 1, size=3000))
bad = []
for n in sample:
    i = n - 2
    if (stopping_time(n), stopping_destination(n), orbital_oddity(n)) != (int(sigma_all[i]), int(dest_all[i]), int(odd_all[i])):
        bad.append(n)
log("\n(a3) repo library cross-check: collatz.core.stopping_time / stopping_destination and collatz.dropping.orbital_oddity agree with the"
    " vectorised computation on all 2 <= n <= 2^14 and 3000 random n <= 2^20: %s (%d mismatches)" % (not bad, len(bad)))
assert not bad
repo_mod = {}
for k in sorted(classes):
    m = classes[k]["m"]
    a1 = stopping_modulus_for_class(k)
    a2 = _dropping_modulus_count(k)
    big = 4 * 2**m + 2
    b1 = stopping_modulus_for_class(k, search_limit=big)
    repo_mod[int(k)] = dict(N=len(classes[k]["words"]), stopping_modulus_for_class_default=a1, dropping_modulus_count_default=a2,
                            stopping_modulus_for_class_limit_4x2m=b1)
log("    repo 'Stopping Modulus' count vs N(s): " + "; ".join(
    "k=%d: N=%d, stopping_modulus_for_class=%d (default limit) / %d (limit 4*2^m), _dropping_modulus_count=%d"
    % (k, v["N"], v["stopping_modulus_for_class_default"], v["stopping_modulus_for_class_limit_4x2m"], v["dropping_modulus_count_default"])
    for k, v in repo_mod.items()))
RESULTS["repo_modulus_functions"] = repo_mod
wrong_default = [k for k, v in repo_mod.items() if v["stopping_modulus_for_class_default"] != v["N"] or v["dropping_modulus_count_default"] != v["N"]]
right_big = all(v["stopping_modulus_for_class_limit_4x2m"] == v["N"] for v in repo_mod.values())
log("    -> with their DEFAULT search limits (max(500, 100k) resp. max(200, 50k)) both repo heuristics return a wrong modulus count for"
    " k in %s (the default limit covers fewer than 2 periods of 2^m, so the period search fails and falls back to 1); with limit 4*2^m stopping_modulus_for_class equals N(s)"
    " for every class: %s.  (Library defect, flagged; not edited here.)" % (wrong_default, right_big))
RESULTS["repo_modulus_default_wrong_for_k"] = wrong_default

# (a4) N(s) by DP, far beyond the enumerated range: is N(s) ever a power of 2?
A100982_ext = [N_dp(s) for s in range(0, 65)]
assert A100982_ext[1:17] == A100982_known
for s in range(0, S_MAX + 1):
    assert A100982_ext[s] == len(classes[[k for k in classes if classes[k]["s"] == s][0]]["words"])
pow2 = [s for s in range(65) if A100982_ext[s] & (A100982_ext[s] - 1) == 0]
log("\n(a4) N(s) recomputed by DP for s <= 64 (agrees with the enumeration for s <= %d and with OEIS A100982 for s <= 16).  N(s) is a power of 2"
    " exactly for s in %s; N(64) = %d." % (S_MAX, pow2, A100982_ext[64]))
RESULTS["N_dp"] = A100982_ext
RESULTS["N_power_of_two_s"] = pow2
mass = Fraction(0)
Ek = Fraction(0)
for s in range(0, 401):
    mm_ = m_of_s(s)
    dens = Fraction(N_dp(s), 2**mm_)
    mass += dens
    Ek += (mm_ + s) * dens
log("     Density-weighted mean stopping time sum_s k(s) N(s)/2^m(s) (s <= 400; captured mass 1 - %.2e) = %.6f over all n, and"
    " 2*E - 1 = %.6f over odd n -- the latter is Wagon's constant 9.47795... (OEIS A122790), i.e. Wagon's constant is the mean over ODD n."
    % (float(1 - mass), float(Ek), float(2 * Ek - 1)))
RESULTS["mean_stopping_time_density_all_n"] = float(Ek)
RESULTS["mean_stopping_time_density_odd_n"] = float(2 * Ek - 1)

# ----------------------------------------------------------------------------
log("\n(b) Symmetry inside Aff(Z/2^m) and inside the hyperoctahedral group ------------------------")
log("2-GROUP OBSTRUCTION (exact).  Every natural symmetry group of the residues mod 2^m is a 2-group: Aff(Z/2^m) (order 2^(2m-1)),")
log("its unit part (Z/2^m)^x, the dihedral group D_{2^m} of the regular 2^m-gon (order 2^(m+1)), and the full automorphism group of the")
log("binary residue tree = all 2-adic isometries mod 2^m (order 2^(2^m - 1)).  Orbits of a 2-group have 2-power size, so a transitive")
log("action of any of them on R_k forces N(s) = |R_k| to be a power of 2: by (a4) this happens only for s in %s, i.e. k in {1, 3, 6, 8}." % pow2)
log("For every class with 4 <= s <= 64 (k = %d .. %d) NO 2-adic / affine / dihedral / tree symmetry acts transitively on the residues." % (m_of_s(4) + 4, m_of_s(64) + 64))
hdr = "%3s %3s %5s | %8s %6s %7s %-22s %5s | %8s %6s %7s %-22s %5s %5s | %8s %6s %7s %-22s %5s"
log(hdr % ("k", "s", "N", "AffStab", "kern", "faith", "orbits(affine)", "trans", "B_m|T", "kern", "faith", "orbits(B_m,T-words)", "trans", "perm",
           "B_k|f", "kern", "faith", "orbits(B_k,f-words)", "trans"))
for k in sorted(classes):
    c = classes[k]
    s, m, words, R = c["s"], c["m"], c["words"], c["residues"]
    N = len(words)
    t1 = time.time()
    el = affine_stabilizer(R, m)
    aff = group_summary(N, affine_induced(R, m, el), len(el))
    aff["elements_sample"] = el[:16]
    aff["multiplicative_stabiliser_a_with_b0"] = sorted(a for a, b in el if b == 0)
    aff["dihedral_stabiliser"] = [(a, b) for a, b in el if a in (1, 2**m - 1)]
    dih_ind = affine_induced(R, m, aff["dihedral_stabiliser"])
    aff["dihedral_orbit_sizes"] = sorted(len(o) for o in orbits_of_perms(N, dih_ind))
    aff["translation_subgroup_order"] = sum(1 for a, b in el if a == 1)
    Mt = np.array(words, dtype=np.int64)
    elT, cappedT = signed_perm_stabilizer(Mt)
    hyT = group_summary(N, signed_perm_induced(Mt, elT), len(elT))
    hyT["pure_permutation_elements"] = sum(1 for pi, eps in elT if not any(eps))
    hyT["capped"] = cappedT
    Mf = np.array([f_word(w) for w in words], dtype=np.int64)
    elF, cappedF = signed_perm_stabilizer(Mf)
    hyF = group_summary(N, signed_perm_induced(Mf, elF), len(elF))
    hyF["pure_permutation_elements"] = sum(1 for pi, eps in elF if not any(eps))
    hyF["capped"] = cappedF
    # which adjacent transpositions of T-word positions preserve the set?
    wordset = set(words)
    adj = []
    for p in range(m - 1):
        ok = all(tuple(w[:p] + (w[p + 1], w[p]) + w[p + 2:]) in wordset for w in words)
        adj.append(ok)
    blocks = []
    cur = [0]
    for p in range(m - 1):
        if adj[p]:
            cur.append(p + 1)
        else:
            blocks.append(cur)
            cur = [p + 1]
    blocks.append(cur)
    block_group_order = 1
    nonconst_block_order = 1
    for b in blocks:
        block_group_order *= math.factorial(len(b))
        if any(len(set(Mt[:, p].tolist())) > 1 for p in b):  # block contains a non-constant column
            nonconst_block_order *= math.factorial(len(b))
    c["affine"] = aff
    c["hyperoct_T"] = hyT
    c["hyperoct_f"] = hyF
    c["T_adjacent_transpositions_preserving_set"] = adj
    c["T_blocks"] = blocks
    c["T_block_group_order"] = block_group_order
    c["T_nonconstant_block_group_order"] = nonconst_block_order
    c["block_hypothesis_holds"] = (block_group_order == hyT["pure_permutation_elements"]) and (nonconst_block_order == hyT["faithful_order"])
    log(hdr % (k, s, N, aff["stabiliser_order"], aff["kernel_order"], aff["faithful_order"], fmt_orbits(aff["orbit_sizes"]), aff["transitive"],
               hyT["stabiliser_order"], hyT["kernel_order"], hyT["faithful_order"], fmt_orbits(hyT["orbit_sizes"]), hyT["transitive"], hyT["pure_permutation_elements"],
               hyF["stabiliser_order"], hyF["kernel_order"], hyF["faithful_order"], fmt_orbits(hyF["orbit_sizes"]), hyF["transitive"]))
    log("      T-word blocks of adjacent interchangeable positions: %s -> prod of symmetric groups %d (= pure-permutation stabiliser %d: %s); "
        "non-constant blocks only: %d (= faithful B_m image %d: %s); a with aR=R: %s; dihedral (a=+-1) orbit sizes %s; translations fixing R: %d   [%.1fs]"
        % (blocks, block_group_order, hyT["pure_permutation_elements"], block_group_order == hyT["pure_permutation_elements"],
           nonconst_block_order, hyT["faithful_order"], nonconst_block_order == hyT["faithful_order"],
           aff["multiplicative_stabiliser_a_with_b0"][:8], fmt_orbits(aff["dihedral_orbit_sizes"]), aff["translation_subgroup_order"], time.time() - t1))

log("\n(b2) stabiliser of R_k in the FULL tree-automorphism group (all 2-adic isometries mod 2^m) -- the largest 'tree symmetry':")
for k in sorted(classes):
    c = classes[k]
    orbR, log2o = tree_orbits_residues(c["residues"], c["m"])
    orbW = tree_orbits_words(c["words"], c["m"])
    w2r = dict(zip(c["words"], c["residues"]))
    same = sorted(sorted(o) for o in orbR) == sorted(sorted(w2r[w] for w in o) for o in orbW)
    aff_orbs = c["affine"]["orbits"]
    Rs = sorted(c["residues"])
    aff_refines = all(any(set(Rs[i] for i in ao) <= set(o) for o in orbR) for ao in aff_orbs)
    c["tree"] = dict(log2_stabiliser_order=log2o, orbit_sizes=sorted(len(o) for o in orbR), transitive=len(orbR) == 1,
                     residue_tree_equals_word_tree=same, affine_orbits_refine_tree_orbits=aff_refines)
    log("   k=%2d s=%d N=%3d: log2|Stab| = %5d, orbit sizes on R_k %s, transitive %s | residue tree == parity-word prefix tree under Terras: %s;"
        " affine orbits inside tree orbits: %s" % (k, c["s"], len(c["words"]), log2o,
                                                  sorted(len(o) for o in orbR) if len(orbR) <= 14 else "%d orbits, max size %d" % (len(orbR), max(len(o) for o in orbR)),
                                                  len(orbR) == 1, same, aff_refines))
log("   The Terras map residue -> parity word is a tree isomorphism (r = r' mod 2^j iff the first j parities agree), confirmed above;"
    " so 'tree symmetry' of a class is the same on residues and on words, and it is transitive only for k <= 8.")

log("\n(b3) brute-force cross-check of the hyperoctahedral stabilisers: all n! coordinate permutations (flips forced), word length n <= 8:")
for k in sorted(classes):
    c = classes[k]
    for enc, rows, key in (("T", c["words"], "hyperoct_T"), ("f", [f_word(w) for w in c["words"]], "hyperoct_f")):
        n = len(rows[0])
        if n > 8:
            continue
        bf = brute_hyperoctahedral(rows)
        c[key]["bruteforce_order"] = bf
        log("   k=%2d %s-words (length %d): brute force |Stab_B%d| = %d, backtracking %d  %s"
            % (k, enc, n, n, bf, c[key]["stabiliser_order"], "OK" if bf == c[key]["stabiliser_order"] else "MISMATCH"))
        assert bf == c[key]["stabiliser_order"]
log("   LEMMA (exact, s >= 1): every admissible T-word starts with 1 (3^{s_1} >= 2 forces s_1 = 1) and ends with 0 (if it ended in 1,")
log("   3^{s-1} >= 2^{m-1} would give 3^s >= (3/2) 2^m > 2^m); every f-word starts with 10 and ends with 0.  So coordinates are never")
log("   all equivalent, and the B-stabiliser always has constant columns in its kernel.  What survives is a product of symmetric groups")
log("   on blocks of adjacent positions where the prefix condition never binds ('blocks' above; block product = pure-permutation")
log("   stabiliser and non-constant-block product = faithful image, for all classes: %s)."
    % all(classes[k]["block_hypothesis_holds"] for k in classes))
log("   B_m transitive on the T-words for k in %s; B_k transitive on the f-words (the literal parity vectors in {0,1}^k) for k in %s;"
    % ([k for k in sorted(classes) if classes[k]["hyperoct_T"]["transitive"]], [k for k in sorted(classes) if classes[k]["hyperoct_f"]["transitive"]]))
log("   faithful B_k image on the f-words, by k: %s."
    % {int(k): classes[k]["hyperoct_f"]["faithful_order"] for k in sorted(classes)})
RESULTS["hyperoct_transitive_T"] = [k for k in sorted(classes) if classes[k]["hyperoct_T"]["transitive"]]
RESULTS["hyperoct_transitive_f"] = [k for k in sorted(classes) if classes[k]["hyperoct_f"]["transitive"]]

log("\n(b) cross-check: brute force over ALL (a,b) in Aff(Z/2^k) on the lift of R_k to Z/2^k, k <= 12 (expect 4^s * |Stab mod 2^m|):")
for k in sorted(classes):
    if k > 12:
        continue
    c = classes[k]
    cnt, size = affine_stabilizer_bruteforce_lift(c["residues"], c["m"], k)
    expect = 4 ** c["s"] * c["affine"]["stabiliser_order"]
    c["affine"]["lift_mod_2k_bruteforce"] = dict(stabiliser_order=cnt, lifted_set_size=size, expected=expect, agrees=cnt == expect)
    log("   k=%2d: |R_k mod 2^k| = %3d, |Stab_{Aff(Z/2^k)}| = %6d, expected 4^%d * %d = %6d  %s"
        % (k, size, cnt, c["s"], c["affine"]["stabiliser_order"], expect, "OK" if cnt == expect else "MISMATCH"))

# ----------------------------------------------------------------------------
log("\n(c) The 0/1-polytopes conv(T-words) (in {0,1}^m) and conv(f-words) (the literal parity vectors, in {0,1}^k) --------------")
log("Groups (all exact): Isom = Euclidean symmetries of the vertex set (Hamming-labelled complete graph); Aff = affine symmetries")
log("(Bremner et al. 2014 invariant Gram matrix); Comb = automorphisms of the vertex-facet incidence graph (the face lattice);")
log("G12 = automorphisms of the graph with edges at Hamming distance 1 or 2 -- the PROXY the task asked for (distance 1 never occurs:")
log("constant weight s), not a polytope invariant.  Every 0/1 point is a vertex of its hull, so 'vertices' = the N(s) words.")
hdr_c = "%3s %3s %4s %2s %3s | %7s %-17s | %7s %-17s | %7s %-17s | %6s %5s %-14s %-17s %7s %5s %5s"
log(hdr_c % ("k", "s", "N", "en", "dim", "|Isom|", "v-orbits Isom", "|Aff|", "v-orbits Aff", "|G12|", "v-orbits G12",
             "facets", "edges", "facet sizes", "f-orbits Comb", "|Comb|", "VT", "FT"))
vt_iso = {"T": [], "f": []}
vt_aff = {"T": [], "f": []}
vt_comb = {"T": [], "f": []}


def short(xs):
    return str(xs) if len(xs) <= 5 else "%d orbits, max %d" % (len(xs), max(xs))


for k in sorted(classes):
    c = classes[k]
    c["polytopes"] = {}
    for enc, rows in (("T", c["words"]), ("f", [f_word(w) for w in c["words"]])):
        t1 = time.time()
        pr = polytope_profile(rows, enc)
        key = "hyperoct_T" if enc == "T" else "hyperoct_f"
        assert pr["isometry"]["order"] % c[key]["faithful_order"] == 0  # the B image is a subgroup of Isom
        assert pr["affine"]["order"] % pr["isometry"]["order"] == 0  # Isom is a subgroup of Aff
        if "vf2pp_order" in pr["G12_proxy"]:
            assert pr["G12_proxy"]["vf2pp_order"] == pr["G12_proxy"]["order"]
        fc = pr["facets"]
        known = fc is not None or pr["N"] <= 2
        comb_vt = fc["combinatorially_vertex_transitive"] if fc else True
        comb_ft = fc["combinatorially_facet_transitive"] if fc else True
        if pr["isometry"]["transitive"]:
            vt_iso[enc].append(k)
        if pr["affine"]["transitive"]:
            vt_aff[enc].append(k)
        if known and comb_vt:
            vt_comb[enc].append(k)
        if fc:
            assert fc["combinatorial_order"] % pr["affine"]["order"] == 0  # Aff is a subgroup of Comb
        log(hdr_c % (k, c["s"], pr["N"], enc, pr["dim"], pr["isometry"]["order"], short(pr["isometry"]["vertex_orbit_sizes"]),
                     pr["affine"]["order"], short(pr["affine"]["vertex_orbit_sizes"]), pr["G12_proxy"]["order"],
                     short(pr["G12_proxy"]["vertex_orbit_sizes"]),
                     fc["n_facets"] if fc else "-", fc["n_edges"] if fc else "-", (str(sorted(set(fc["facet_sizes"])))[:14]) if fc else "-",
                     short(fc["combinatorial_facet_orbits"]) if fc else "-", fc["combinatorial_order"] if fc else "-",
                     comb_vt if known else "?", comb_ft if known else "?"))
        pr["time_s"] = round(time.time() - t1, 2)
        c["polytopes"][enc] = pr
    # the T-polytope's isometry orbits are reused in (e)
    c["polytope"] = dict(dim=c["polytopes"]["T"]["dim"], vertex_orbits=c["polytopes"]["T"]["_isometry_orbits"],
                         vertex_transitive=c["polytopes"]["T"]["isometry"]["transitive"])
log("Vertex-transitive classes (k): Isom  T %s, f %s | Aff  T %s, f %s | Comb (face lattice; only where facets were computed)  T %s, f %s"
    % (vt_iso["T"], vt_iso["f"], vt_aff["T"], vt_aff["f"], vt_comb["T"], vt_comb["f"]))
log("('?' = facets not computed (dimension / size limits); VT/FT = combinatorially vertex- / facet-transitive.)")
small = {int(k): (c["polytopes"]["T"]["N"], c["polytopes"]["T"]["dim"]) for k, c in sorted(classes.items()) if c["polytopes"]["T"]["affine"]["transitive"] or c["polytopes"]["f"]["affine"]["transitive"]}
log("Classes with ANY vertex-transitive class polytope, (N, dim): %s.  These are a point (k = 1, 3, 6), a segment (k = 8) and a triangle"
    " (k = 11): equilateral in the T-encoding (Hamming distances %s), isosceles in the f-encoding (distances %s; Euclidean group Z/2, but"
    " affinely and combinatorially a triangle).  A point, a segment and an equilateral triangle are regular, hence trivially 'noble';"
    " no class with N(s) >= 7 (k >= 13) has a vertex-transitive polytope under any of the four groups (computed to k = %d)."
    % (small, classes[11]["polytopes"]["T"]["hamming_distances"] if 11 in classes else "-",
       classes[11]["polytopes"]["f"]["hamming_distances"] if 11 in classes else "-", max(classes)))
vt = vt_iso["T"]
RESULTS["vertex_transitive_classes"] = dict(isometry=vt_iso, affine=vt_aff, combinatorial=vt_comb, any_affine=sorted(small))

# ----------------------------------------------------------------------------
log("\n(d) Paper 2 geometry: stopping points, coaxal pencil, rays --------------------------------------")
log("Within a Stopping Modulus (k, s, C): d = m n + C with m = 3^s/2^(k-s); S(n) = (C,C) + n (m-1, m); F = C G(m) (repo: stopping_pencil_point).")
ray_angles = {}
geometry = {}
for k in sorted(classes):
    c = classes[k]
    s, m, words, R = c["s"], c["m"], c["words"], c["residues"]
    mu = Fraction(3**s, 2**m)
    G = pencil_ray_direction(k, s)
    phi = math.degrees(math.atan2(G[1], G[0]))
    ray_angles[k] = phi
    mods = []
    Delta = (3**s - 2**m, 3**s)  # integer step between consecutive stopping points of a modulus
    for w, rho in zip(words, R):
        # intercept C from the affine formula, exactly
        x = rho
        for _ in range(m):
            x = T(x)
        C = Fraction(x) - mu * rho
        nstar = C / (1 - mu) if mu != 1 else None
        # members <= NMAX of this modulus
        mem = n_all[(sigma_all == k) & (n_all % 2**m == rho)]
        first = int(mem[0]) if len(mem) else None
        ok_affine = bool(np.all(dest_all[(sigma_all == k) & (n_all % 2**m == rho)].astype(object) == np.array([mu * int(n) + C for n in mem], dtype=object))) if len(mem) else None
        # stopping points of the modulus: arithmetic progression with step Delta  (checked on all members <= NMAX)
        S0 = (int(dest_all[n_all == first][0]) - first, int(dest_all[n_all == first][0])) if first else None
        prog_ok = None
        if first:
            dd = dest_all[(sigma_all == k) & (n_all % 2**m == rho)]
            Sx, Sy = dd - mem, dd
            tt = (mem - first) // 2**m
            prog_ok = bool(np.all(Sx == S0[0] + tt * Delta[0]) and np.all(Sy == S0[1] + tt * Delta[1]) and np.all((mem - first) % 2**m == 0))
        # pencil point from the repo library (on the first member) vs C*G(m), and Thales check on 6 members
        F_lib = stopping_pencil_point(first) if first and first > 1 else None
        F_formula = (C * G[0], C * G[1])
        thales = None
        if first:
            thales = all(
                (F_formula[0] * (F_formula[0] - (Fraction(int(d)) - int(n))) + F_formula[1] * (F_formula[1] - int(d))) == 0
                for n, d in zip(mem[:6], dest_all[(sigma_all == k) & (n_all % 2**m == rho)][:6]))
        # inscribed angle at S(n) subtended by [0, F]: decreasing to 0 => conformal stabiliser of the pencil acts trivially on the family
        angles = []
        for n, d in zip(mem[:8], dest_all[(sigma_all == k) & (n_all % 2**m == rho)][:8]):
            Sx, Sy = float(d - n), float(d)
            ax, ay = -Sx, -Sy
            bx, by = float(F_formula[0]) - Sx, float(F_formula[1]) - Sy
            angles.append(math.degrees(math.atan2(ax * by - ay * bx, ax * bx + ay * by)))
        # exact pencil parameter: the triangle 0, F, S(n) has a right angle at F (F = foot of the perpendicular from 0 to L),
        # so the circle with diameter [0, S(n)] meets the chord [0, F] at the inscribed angle theta_n with
        # tan^2 theta_n = |F|^2 / |S(n) - F|^2.  S(n) - F = (n - n_F) (m - 1, m), n_F = -C (2m - 1) / (2m^2 - 2m + 1) <= 0.
        nF = -C * (2 * mu - 1) / (2 * mu * mu - 2 * mu + 1)
        F2 = F_formula[0] ** 2 + F_formula[1] ** 2
        tan2 = []
        for n, d in zip(mem[:12], dest_all[(sigma_all == k) & (n_all % 2**m == rho)][:12]):
            Sxe, Sye = Fraction(int(d) - int(n)), Fraction(int(d))
            den = (Sxe - F_formula[0]) ** 2 + (Sye - F_formula[1]) ** 2
            assert den == (int(n) - nF) ** 2 * ((mu - 1) ** 2 + mu**2)
            tan2.append(F2 / den)
        tan2_dec = all(tan2[i] > tan2[i + 1] for i in range(len(tan2) - 1)) if F2 > 0 else None
        mods.append(dict(word="".join(map(str, w)), residue=rho, C=str(C), C_times_2m=int(C * 2**m), n_star=str(nstar), first_member=first,
                         n_F=str(nF), first_member_exceeds_n_F=(first is not None and first > nF), tan2_theta_first=str(tan2[0]) if tan2 else None,
                         tan2_theta_strictly_decreasing_first_12=tan2_dec,
                         first_member_exceeds_n_star=(nstar is not None and first is not None and first > nstar),
                         affine_formula_holds_on_all_members=ok_affine, stopping_points_arith_progression=prog_ok, Delta=Delta,
                         F=(str(F_formula[0]), str(F_formula[1])), F_library_agrees=(F_lib == F_formula) if F_lib else None,
                         thales_F_on_first_6_circles=thales, inscribed_angles_deg_first_8=[round(a, 6) for a in angles],
                         inscribed_angles_strictly_decreasing=all(angles[i] > angles[i + 1] for i in range(len(angles) - 1)) if len(angles) > 1 else None))
    Cs = sorted(mm["C_times_2m"] for mm in mods)
    sym_C = all(Cs[0] + Cs[-1] - x in set(Cs) for x in Cs)  # is the intercept set symmetric under reflection on the ray?
    geometry[k] = dict(s=s, m=str(mu), G=(str(G[0]), str(G[1])), ray_angle_deg=phi, intercepts_C_times_2m=Cs, intercepts_reflection_symmetric=sym_C, moduli=mods)
    degenerate = all(mm["C_times_2m"] == 0 for mm in mods)
    log("k=%2d s=%2d m=%-9s ray angle %9.5f deg  intercepts C*2^m = %s%s  reflection-symmetric: %s  | checks: affine %s, progression %s, Thales %s, F==lib %s, angles positive & decreasing %s, exact tan^2(theta) decreasing %s, all members > n_F %s, first>n*: %s"
        % (k, s, mu, phi, Cs[:8], "..." if len(Cs) > 8 else "", sym_C,
           all(mm["affine_formula_holds_on_all_members"] for mm in mods), all(mm["stopping_points_arith_progression"] for mm in mods),
           all(mm["thales_F_on_first_6_circles"] for mm in mods), all(mm["F_library_agrees"] in (True, None) for mm in mods),
           "degenerate (C = 0, F = 0, parabolic pencil)" if degenerate else
           all(mm["inscribed_angles_strictly_decreasing"] in (True, None) and all(a > 0 for a in mm["inscribed_angles_deg_first_8"]) for mm in mods),
           "degenerate" if degenerate else all(mm["tan2_theta_strictly_decreasing_first_12"] for mm in mods),
           all(mm["first_member_exceeds_n_F"] for mm in mods),
           all(mm["first_member_exceeds_n_star"] for mm in mods)))
angs = sorted(v for kk, v in ray_angles.items() if kk > 1)
mid = angs[0] + angs[-1]
refl_sym = all(any(abs(mid - a - b) < 1e-9 for b in angs) for a in angs)
log("Ray arrangement (k >= 3, %d rays): angles in [%.5f, %.5f] deg (sector of width %.5f < 180: no rotation maps it to itself);"
    " reflection-symmetric about its bisector: %s" % (len(angs), angs[0], angs[-1], angs[-1] - angs[0], refl_sym))
# is phi(m) = arg G(m) monotone on (1/2, 1)?  (then the closure of the ray angles is exactly [0, 45] deg)
mm_grid = np.linspace(0.5, 1.0, 20001)[1:-1]
tt = (2 * mm_grid - 1) / (2 * mm_grid**2 - 2 * mm_grid + 1)
phi_grid = np.degrees(np.arctan2(1 - tt * mm_grid, 1 - tt * (mm_grid - 1)))
phi_monotone = bool(np.all(np.diff(phi_grid) < 0))
msym = sp.symbols("m", positive=True)
tsym = (2 * msym - 1) / (2 * msym**2 - 2 * msym + 1)
Gx = sp.factor(sp.simplify(1 - tsym * (msym - 1)))
Gy = sp.factor(sp.simplify(1 - tsym * msym))
tanphi = sp.factor(sp.simplify(Gy / Gx))
dtan = sp.simplify(sp.diff(tanphi, msym))
G_exact_ok = all(pencil_ray_direction(k, classes[k]["s"]) == (Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"]) / (2 * Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"]) ** 2 - 2 * Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"]) + 1),
                                                                 (1 - Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"])) / (2 * Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"]) ** 2 - 2 * Fraction(3 ** classes[k]["s"], 2 ** classes[k]["m"]) + 1))
                 for k in classes)
log("EXACT (sympy): G(m) = (%s, %s), i.e. the ray is the NORMAL (m, 1 - m) of the stopping-point line L (direction (m-1, m));"
    " tan phi = %s, d/dm = %s < 0.  Library pencil_ray_direction == (m, 1-m)/(2m^2-2m+1) for every class: %s."
    % (Gx, Gy, tanphi, dtan, G_exact_ok))
log("So phi = arctan(1/m - 1) = arctan(2^(k-s)/3^s - 1) decreases strictly from 45 deg (m -> 1/2) to 0 (m -> 1) [grid check: %s, %.4f -> %.4f deg];"
    " with m_s = 2^({s log2 3} - 1) equidistributed in (1/2, 1) (log2 3 irrational) the ray angles are dense in (0, 45) deg." % (phi_monotone, phi_grid[0], phi_grid[-1]))
assert G_exact_ok
log("k=1 (even n): m = 1/2, C = 0, F = 0: the pencil degenerates to circles mutually tangent at 0 (parabolic pencil); excluded from the ray count.")
RESULTS["geometry"] = geometry
RESULTS["ray_arrangement"] = dict(angles_deg=ray_angles, reflection_symmetric=refl_sym, rotation_symmetric=False, phi_monotone_on_grid=phi_monotone)
sym_int = [k for k in sorted(geometry) if k > 1 and geometry[k]["intercepts_reflection_symmetric"]]
log("""
Transitive groups on the three objects (exact statements, verified above):
 (o)  Cardinality: Set_k is infinite, so no finite group acts transitively on it, in any action whatsoever.  The question is only
      which INFINITE group does, and whether a finite group acts transitively on a finite object attached to the class.
 (i)  Stopping points of one modulus (residue rho mod 2^m): {S_0 + t*Delta : t = 0,1,2,...}, Delta = (3^s - 2^m, 3^s) in Z^2 -- a
      one-sided arithmetic progression on the line L (checked on every member <= 2^20).  It is an orbit of the translation SEMIGROUP
      t -> t+1; its Euclidean symmetry group is the 2-element group {id, reflection in L}, which fixes every point (so acts trivially).
      The two-sided extension (t in Z) has symmetry group D_inf x Z/2 (translations by Delta, point reflections, reflection in L),
      transitive through its infinite translation subgroup Z; every finite subgroup has orbits of size <= 2.
 (ii) Stopping Circles of one modulus: all pass through 0 and F (Thales; checked), a discrete subfamily of that elliptic pencil.
      The Mobius and anti-Mobius maps preserving the pencil permute {0, F}; after sending 0 -> 0, F -> infinity they become
      z -> lambda z or lambda/conj(z) etc., and act on the pencil parameter (angle of the image line, mod pi) through O(2).
      EXACT: the triangle 0, F, S(n) has a right angle at F, so the circle with diameter [0, S(n)] has parameter theta_n with
      tan^2 theta_n = |F|^2 / ((n - n_F)^2 |(m-1, m)|^2),  n_F = -C(2m-1)/(2m^2-2m+1) <= 0 < n  (checked for every modulus above).
      So theta_n decreases strictly to 0 as n runs through the modulus, and cot theta_n is an arithmetic progression in t.
      An element of O(2) preserving a subset of (0, pi/2) that accumulates only at 0 must fix 0 and cannot reflect, hence is the
      identity on the pencil: the conformal stabiliser of the family fixes EVERY circle of it (it contains the hyperbolic maps fixing
      0 and F and the reflection in the perpendicular bisector of [0, F], all acting trivially on the family).  The index shift
      t -> t+1 is the parabolic map cot theta -> cot theta + const of the pencil's projective line: transitive (Z-action), but not
      induced by any Mobius map of the plane preserving the pencil (those act by rotations/reflections of theta).
      k = 1 (even n, C = 0, F = 0): the circles all touch at 0 (parabolic pencil); after inversion they are parallel lines at
      positions proportional to 1/n, and again only the identity preserves the family.
 (iii) Rays: one ray per class, the normal direction (m, 1 - m) of L with m = 3^s/2^(k-s) = 2^({s log2 3} - 1) in (1/2, 1), angle
      phi = arctan(1/m - 1) in (0, 45) deg, dense as k -> infinity; every finite sub-arrangement lies in a sector of width < 45 deg, so
      no rotation preserves it, and reflection symmetry about its bisector fails for the computed arrangement (above).  Along one
      ray the pencil points sit at |F| = C / sqrt(2m^2 - 2m + 1), C 2^m = cycle-equation numerators (OEIS A226607; Lagarias 1990);
      that intercept set is reflection-symmetric for k in %s and no other computed class.
 Conclusion (established): in each of the three geometric incarnations the repo uses, a dropping class or modulus is an orbit of
 an infinite cyclic (translation / parabolic) action and its finite symmetry is trivial or acts trivially; never an orbit of a
 finite point group.  This is the opposite of a noble polyhedron's structure.""" % sym_int)

# ----------------------------------------------------------------------------
log("\n(e) What a 'polyhedron class' could honestly mean: three constructions, tested -----------------------")
constr = {}
log("(e1) A class as a vertex subset of the regular 2^m-gon (residues mod 2^m), with the cyclic group <a> of multiplication by a fixed")
log("     odd a acting.  For a in {-1, 3, 5}: is aR_k = R_k?  is R_k a union of <a>-orbits?  (|<a>-orbit meeting R_k| vs |its part in R_k|)")
e1 = {}
for k in sorted(classes):
    c = classes[k]
    m = c["m"]
    M = 2**m
    R = set(c["residues"])
    row = {}
    parts = []
    for a in (-1, 3, 5):
        a_ = a % M
        if a_ == 1:
            row[a] = dict(trivial=True)
            parts.append("a=%d: = 1 mod %d (trivial)" % (a, M))
            continue
        sets = []
        cur = frozenset(R)
        while cur not in sets:
            sets.append(cur)
            cur = frozenset((a_ * x) % M for x in cur)
        seen = set()
        meet = []
        for r in sorted(R):
            if r in seen:
                continue
            orb = set()
            x = r
            while x not in orb:
                orb.add(x)
                x = (a_ * x) % M
            seen |= orb
            meet.append((len(orb & R), len(orb)))
        union = all(i == o for i, o in meet)
        row[a] = dict(trivial=False, set_orbit_size=len(sets), invariant=len(sets) == 1, orbit_meets=meet, R_is_union_of_orbits=union)
        parts.append("a=%d: |orbit of the set| %d, aR=R %s, union of <a>-orbits %s, meets %s"
                     % (a, len(sets), len(sets) == 1, union, meet if len(meet) <= 4 else "%d orbits, all partial: %s" % (len(meet), all(i < o for i, o in meet))))
    e1[int(k)] = row
    log("     k=%2d N=%3d  %s" % (k, len(R), " | ".join(parts)))
inv_any = [k for k in sorted(e1) if any((not v.get("trivial")) and v["invariant"] for v in e1[k].values())]
log("     Classes with aR_k = R_k for some a != 1 mod 2^m in {-1, 3, 5}: %s.  The orbit {a^j R_k} of the SET is transitive by construction"
    " (a tautology, not a symmetry of the class).  With the 2-group obstruction of (b) [no affine, dihedral or tree symmetry is transitive"
    " once N(s) is not a power of 2, i.e. s >= 4 up to s = 64]:" % inv_any)
log("     VERDICT (e1): REFUTED as a source of transitive symmetry for every class with k >= 11; transitive only in the trivial cases N <= 2 (k <= 8).")
constr["e1_multiplication_on_2m_gon"] = dict(per_class=e1, classes_with_nontrivial_invariance=inv_any,
                                             dihedral=dict((int(k), dict(dihedral_order=len(classes[k]["affine"]["dihedral_stabiliser"]),
                                                                         orbit_sizes=classes[k]["affine"]["dihedral_orbit_sizes"])) for k in classes),
                                             verdict="refuted for k >= 11; trivial for k <= 8")

log("(e2) The parity-word set (T-words) under the cyclic shift of positions (Z/m acting on the m-cube):")
e2 = {}
for k in sorted(classes):
    c = classes[k]
    words, m, s = c["words"], c["m"], c["s"]
    wordset = set(words)
    closed = all(tuple(w[j:] + w[:j]) in wordset for w in words for j in range(m))
    necklaces = {}
    for w in words:
        shifts = {tuple(w[j:] + w[:j]) for j in range(m)}
        key = min(shifts)
        necklaces.setdefault(key, dict(size=len(shifts), admissible=0))
        necklaces[key]["admissible"] += 1
    max_per = max(v["admissible"] for v in necklaces.values())
    sizes = sorted(set(v["size"] for v in necklaces.values()))
    tot = necklace_count(m, s) if s > 0 else 1
    e2[int(k)] = dict(closed=closed, n_necklaces_hit=len(necklaces), max_admissible_per_necklace=max_per, necklace_sizes=sizes,
                      necklaces_total=tot)
    log("     k=%2d: closed under shift: %s; necklaces hit %d of %d (weight-%d necklaces of length %d); admissible words per necklace max %d; orbit sizes %s"
        % (k, closed, len(necklaces), tot, s, m, max_per, sizes))
eq_s = [s for s in range(1, 65) if A100982_ext[s] == necklace_count(m_of_s(s), s)]
log("     LEMMA (cycle-lemma type; exact): each necklace contains AT MOST ONE admissible word.  Proof: with steps +log2(3) - 1 (for 1) and")
log("     -1 (for 0), prefix sums P_i, total S = s log2 3 - m in (-1, 0); a rotation starting at j is admissible iff P_j < P_{j+i} for")
log("     0 < i < m (periodic extension P_{l+m} = P_l + S).  Two admissible starts j1 < j2 < j1 + m would give P_j1 < P_j2 < P_{j1+m} = P_j1 + S < P_j1.")
log("     Hence N(s) <= #necklaces = C(m,s)/m when gcd(m,s) = 1 -- this is Winkler's upper bound C(floor(s log2 3), s-1)/s quoted in OEIS")
log("     A100982 (prior art; Dvoretzky-Motzkin / Raney cycle lemma).  Equality N(s) = #necklaces (every necklace hit) for s <= 64 exactly at")
records = []
best = None
for s_ in range(1, 65):
    m_ = m_of_s(s_)
    if best is None or 2**m_ * 3 ** best[0] < 2 ** best[1] * 3**s_:  # m_ - s_ log2 3 is a new record minimum (exact integer test)
        records.append(s_)
        best = (s_, m_)
log("     s = %s (2^m/3^s there: %s)." % (eq_s, ["%.4f" % (2 ** m_of_s(s) / 3**s) for s in eq_s]))
log("     OBSERVATION (s <= 64, not proved here): these are exactly the s at which m - s log2 3 reaches a new record minimum, i.e. m/s"
    " is a best upper approximation of log2 3 (%s): equal to the equality set: %s."
    % (", ".join("%d/%d" % (m_of_s(x), x) for x in records), records == eq_s))
log("     VERDICT (e2): the class is never closed under the shift for s >= 1 (first bit 1, last bit 0): REFUTED as a symmetry.  The class"
    " is a partial transversal of the Z/m-orbits (one word per hit necklace): each necklace is a regular m-gon's worth of words on which"
    " Z/m acts simply transitively, but those orbits are not the class.")
constr["e2_cyclic_shift"] = dict(per_class=e2, equality_s_le_64=eq_s, record_upper_approximations_s_le_64=records, verdict="refuted")

log("(e3) The (k,s) rays (and pencil points) under a dihedral symmetry of the ray arrangement: rotation impossible (all rays in a sector"
    " of width < 45 deg), reflection about the bisector %s -> %s."
    % (refl_sym, "a regular star of rays is impossible: REFUTED" if not refl_sym else "see log"))
constr["e3_ray_dihedral"] = dict(reflection_symmetric=refl_sym, verdict="refuted")

log("(note) Orbit decomposition of conv(T-words) under its isometry group (each orbit spans a vertex-transitive polytope BY CONSTRUCTION --"
    " a tautology, listed only so the pieces are on record):")
e4 = {}
for k in sorted(classes):
    c = classes[k]
    words = c["words"]
    parts = []
    for orb in c["polytope"]["vertex_orbits"]:
        Mo = np.array([words[i] for i in orb], dtype=np.int64)
        dimo = int(np.linalg.matrix_rank((Mo - Mo.mean(axis=0)).astype(float), tol=1e-9)) if len(orb) > 1 else 0
        info = dict(size=len(orb), dim=dimo)
        # is the piece a Cartesian product, over the T-word column blocks of (b), of regular simplices?
        prods = []
        prod_ok = True
        for blk in c["T_blocks"]:
            proj = sorted({tuple(words[i][q] for q in blk) for i in orb})
            if len(proj) > 1:
                dd = {sum(a != b for a, b in zip(u, v)) for u, v in itertools.combinations(proj, 2)}
                prods.append(len(proj) - 1)
                prod_ok &= dd == {2}
        n_prod = 1
        for d_ in prods:
            n_prod *= d_ + 1
        if prod_ok and n_prod == len(orb):
            info["shape"] = " x ".join("Delta%d" % d_ for d_ in sorted(prods, reverse=True)) if prods else "point"
        else:
            info["shape"] = "not a block product of regular simplices"
        if len(orb) >= 3 and dimo >= 2:
            _, fac = facet_data(Mo)
            if fac is not None:
                Do = (Mo[:, None, :] != Mo[None, :, :]).sum(axis=2).astype(np.int64)
                fo = facet_orbits(Do, fac)
                info.update(n_facets=len(fac), facet_sizes=sorted(len(f) for f in fac), facet_orbit_sizes=sorted(len(x) for x in fo),
                            facet_transitive=len(fo) == 1, distances=sorted(set(Do[np.triu_indices(len(orb), 1)].tolist())))
        parts.append(info)
    e4[int(k)] = parts
    log("     k=%2d: %s" % (k, "; ".join(
        "(%s: %d vertices, dim %d%s)" % (p_["shape"], p_["size"], p_["dim"], (", %d facets of sizes %s, facet orbits %s, Hamming distances %s"
                                                               % (p_["n_facets"], sorted(set(p_["facet_sizes"])), p_["facet_orbit_sizes"], p_["distances"])) if "n_facets" in p_ else "")
        for p_ in parts[:6]) + (" ..." if len(parts) > 6 else "")))
constr["orbit_pieces_tautological"] = e4
dim3 = sorted({(p_["shape"], str(p_.get("facet_orbit_sizes"))) for k in e4 for p_ in e4[k] if p_["dim"] == 3})
noble_pieces = {}
for k in e4:
    for p_ in e4[k]:
        if p_.get("facet_transitive"):
            noble_pieces.setdefault("%s (dim %d)" % (p_["shape"], p_["dim"]), set()).add(int(k))
noble_pieces = {kk: sorted(v) for kk, v in noble_pieces.items()}
log("     Every piece is a product of regular simplices (block product structure of (b)): %s.  Pieces that are vertex- AND facet-transitive"
    " ('noble' in their own dimension), with the classes k containing them: %s.  3-dimensional pieces (shape, facet orbit sizes): %s"
    " -- none is facet-transitive, so no noble POLYHEDRON arises even as a piece (k <= %d)."
    % (all(p_["shape"] != "not a block product of regular simplices" for k in e4 for p_ in e4[k]), noble_pieces, dim3, max(classes)))
RESULTS["orbit_piece_summary"] = dict(noble_pieces=noble_pieces, three_dim_pieces=dim3)
RESULTS["constructions"] = constr

# ----------------------------------------------------------------------------
# figure: pencils for k <= 8 (left) and the ray arrangement for k <= 16 (right)
# ----------------------------------------------------------------------------
PAL = {3: "#2a78d6", 6: "#eb6834", 8: "#1baf7a"}
TXT, TXT2, SURF, GRID = "#0b0b0b", "#52514e", "#fcfcfb", "#e6e5e1"
fig, (axL, axR) = plt.subplots(1, 2, figsize=(13, 6.2), facecolor=SURF)
for ax in (axL, axR):
    ax.set_facecolor(SURF)
    for sp in ax.spines.values():
        sp.set_color(GRID)
    ax.tick_params(colors=TXT2, labelsize=8)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_aspect("equal")
axL.axhline(0, color=TXT2, lw=0.6)
axL.axvline(0, color=TXT2, lw=0.6)
for k in (3, 6, 8):
    c = classes[k]
    col = PAL[k]
    s, m = c["s"], c["m"]
    mu = Fraction(3**s, 2**m)
    for mi, (w, rho) in enumerate(zip(c["words"], c["residues"])):
        mem = n_all[(sigma_all == k) & (n_all % 2**m == rho)][:5]
        dd = dest_all[(sigma_all == k) & (n_all % 2**m == rho)][:5]
        Sx, Sy = (dd - mem).astype(float), dd.astype(float)
        C = float(geometry[k]["moduli"][mi]["C"].split("/")[0]) / float(geometry[k]["moduli"][mi]["C"].split("/")[1]) if "/" in geometry[k]["moduli"][mi]["C"] else float(geometry[k]["moduli"][mi]["C"])
        # stopping-point line L
        xs = np.linspace(-14, 2, 2)
        axL.plot(xs, [float(mu) * x / (float(mu) - 1) + C - C * float(mu) / (float(mu) - 1) for x in xs], color=col, lw=0.8, ls="--", alpha=0.7)
        axL.plot(Sx, Sy, "o", color=col, ms=5, mec=SURF, mew=0.8)
        for n, x, y in zip(mem, Sx, Sy):
            axL.annotate("n=%d" % n, (x, y), textcoords="offset points", xytext=(-4, 4), fontsize=7, color=TXT2, ha="right")
        for x, y in list(zip(Sx, Sy))[:3]:
            r = 0.5 * math.hypot(x, y)
            th = np.linspace(0, 2 * math.pi, 200)
            axL.plot(x / 2 + r * np.cos(th), y / 2 + r * np.sin(th), color=col, lw=0.9, alpha=0.55)
    G = pencil_ray_direction(k, s)
    axL.plot([0, 3 * float(G[0])], [0, 3 * float(G[1])], color=col, lw=1.0, ls=":", alpha=0.9)
    axL.plot([], [], color=col, lw=1.5, label="Stopping Class %d  (s=%d, m=%s, %d modul%s)" % (k, s, mu, len(c["words"]), "us" if len(c["words"]) == 1 else "i"))
axL.set_xlim(-14, 4)
axL.set_ylim(-3, 28)
axL.set_xlabel("x = d - n", color=TXT2)
axL.set_ylabel("y = d", color=TXT2)
axL.set_title("Stopping Points S(n), Stopping Circles (diameter [0, S(n)]) and pencil rays, k <= 8", color=TXT, fontsize=10)
axL.legend(loc="upper left", fontsize=7.5, frameon=False)
# inset near the origin: pencil points F on their rays
ins = axL.inset_axes([0.60, 0.50, 0.39, 0.24])
ins.set_facecolor("#f4f4f1")
ins.set_aspect("equal")
for k in (3, 6, 8):
    col = PAL[k]
    G = pencil_ray_direction(k, classes[k]["s"])
    ins.plot([0, 1.0 * float(G[0])], [0, 1.0 * float(G[1])], color=col, lw=0.9, ls=":")
    for j, mm in enumerate(geometry[k]["moduli"]):
        Fx, Fy = (float(Fraction(mm["F"][0])), float(Fraction(mm["F"][1])))
        ins.plot(Fx, Fy, "o", color=col, ms=5, mec=SURF, mew=0.8)
        ins.annotate("C=%s/%d" % (mm["C_times_2m"], 2 ** classes[k]["m"]), (Fx, Fy), textcoords="offset points",
                     xytext=(3, 4 if j % 2 == 0 else -9), fontsize=6, color=TXT2)
ins.set_xlim(-0.05, 1.1)
ins.set_ylim(-0.05, 0.45)
ins.tick_params(labelsize=6, colors=TXT2)
ins.set_title("zoom at 0: pencil points F = C G(m)", fontsize=7, color=TXT2)
# right: ray arrangement for every computed class, with the pencil points of all its moduli
axR.axhline(0, color=TXT2, lw=0.6)
axR.axvline(0, color=TXT2, lw=0.6)
allF = []
for k in sorted(classes):
    if k < 3:
        continue
    allF += [math.hypot(float(Fraction(mm["F"][0])), float(Fraction(mm["F"][1]))) for mm in geometry[k]["moduli"]]
Lray = 1.12 * max(allF)
for j, k in enumerate(sorted(kk for kk in classes if kk >= 3)):
    G = pencil_ray_direction(k, classes[k]["s"])
    g = (float(G[0]), float(G[1]))
    nrm = math.hypot(*g)
    col = PAL.get(k, TXT2)
    axR.plot([0, Lray * g[0] / nrm], [0, Lray * g[1] / nrm], color="#b9b8b2" if k not in PAL else col, lw=0.9, zorder=1)
    axR.annotate("k=%d, N=%d, %.2f deg" % (k, len(classes[k]["words"]), ray_angles[k]), (Lray * g[0] / nrm, Lray * g[1] / nrm),
                 textcoords="offset points", xytext=(4, -3), fontsize=7, color=TXT)
    pts = [(float(Fraction(mm["F"][0])), float(Fraction(mm["F"][1]))) for mm in geometry[k]["moduli"]]
    axR.plot([q[0] for q in pts], [q[1] for q in pts], "o", color=col, ms=4.2 if k in PAL else 3.2, mec=SURF, mew=0.6, zorder=3)
axR.set_xlim(-0.03 * Lray, 1.32 * Lray)
axR.set_ylim(-0.03 * Lray, 0.72 * Lray)
axR.set_xlabel("x", color=TXT2)
axR.set_ylabel("y", color=TXT2)
axR.set_title("One ray per class (normal (m, 1-m) of its stopping-point line), k <= %d;\n"
              "dots = pencil points F = C G(m) of the N(s) moduli.  Angles lie in (0, 45) deg: no rotation or\n"
              "reflection maps the arrangement to itself" % max(classes), color=TXT, fontsize=8.5)
fig.tight_layout()
figpath = os.path.join(OUT, "dropping_symmetry_pencil.png")
fig.savefig(figpath, dpi=150, facecolor=SURF)
log("\nfigure written:", figpath)

# ----------------------------------------------------------------------------
# JSON
# ----------------------------------------------------------------------------
def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, Fraction):
        return str(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return o


for k, c in classes.items():
    cc = dict(c)
    cc["words"] = ["".join(map(str, w)) for w in c["words"]]
    cc["affine"] = {kk: v for kk, v in c["affine"].items() if kk not in ("orbits",)}
    cc["affine"]["orbits"] = c["affine"]["orbits"] if len(c["words"]) <= 100 else "omitted"
    cc["hyperoct_T"] = {kk: v for kk, v in c["hyperoct_T"].items() if kk != "orbits"}
    cc["hyperoct_f"] = {kk: v for kk, v in c["hyperoct_f"].items() if kk != "orbits"}
    cc["polytope"] = {kk: v for kk, v in c["polytope"].items() if kk != "vertex_orbits"}
    cc["polytopes"] = {enc: {kk: v for kk, v in pr.items() if not kk.startswith("_")} for enc, pr in c["polytopes"].items()}
    RESULTS["classes"][int(k)] = cc
RESULTS["runtime_s"] = round(time.time() - t0, 1)
with open(os.path.join(OUT, "dropping_symmetry.json"), "w", encoding="utf-8") as fh:
    json.dump(jsonable(RESULTS), fh, indent=1)
log("json written; total runtime %.1fs" % (time.time() - t0))
LOGF.close()
