"""H3 - How far is Collatz from a Hilbert curve?  Counting states.

A Hilbert curve is a prefix-preserving bijection of 4-ary words (index digits
-> quadrant path) computed by a transducer with 4 states (the orientations).
The parity-vector map Q is a prefix-preserving bijection of binary words: an
automorphism of the binary tree.  Its 'section' at a node v of level k is the
map it induces on the subtree below v:

    Q(v + 2^k m) = Q_k(v) + 2^k * Q( T^k(v) + 3^s m ),   s = odd steps of v

so the section is Q composed with the affine map m -> 3^s m + T^k(v), and
its depth-d truncation is determined by the pair (3^s mod 2^d, T^k(v) mod 2^d).

Computed here
  1. sections of the Hilbert index -> quadrant-path map (expect 4)
  2. sections of x -> 3x (expect 3) and of Q at depth d (expect 2^(2d-2))
  3. brute-force check that section classes = pair classes
  4. the portrait of Q (which nodes swap their children): balance and correlations
  5. the 'Collatz-scrambled' curve: mean jump between consecutive cells against
     random tree automorphisms

Outputs: results/h03_*.png, results/h03_tree_automorphism.json
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
out = {}

# ------------------------------------------------------- 1. Hilbert sections
L, DD = 5, 3
MH = L + DD
d = np.arange(4 ** MH, dtype=np.int64)
x, y = hlib.hilbert_d2xy(MH, d)
z = np.zeros_like(d)                      # quadrant path = Morton code, MSB first
for i in range(MH):
    z |= (((x >> i) & 1) << (2 * i + 1)) | (((y >> i) & 1) << (2 * i))
hil = {}
for dd in range(1, DD + 1):
    tables = set()
    for lev in range(0, L + 1):
        shift_hi = 2 * (MH - lev)             # bits below the node
        shift_lo = 2 * (MH - lev - dd)
        for v in range(4 ** lev):
            idx = (v << shift_hi) + (np.arange(4 ** dd, dtype=np.int64) << shift_lo)
            sub = (z[idx] >> shift_lo) & (4 ** dd - 1)
            tables.add(sub.tobytes())
    hil[dd] = len(tables)
out["hilbert_sections_by_depth"] = hil

# ------------------------------------------------------- 2. sections of Q
@njit(cache=True, parallel=True)
def node_pairs(vs, k):
    """For nodes v (< 2^k, uint64): odd count s and T^k(v) mod 2^(64-k), by wrap-around."""
    n = vs.shape[0]
    s = np.zeros(n, dtype=np.int64)
    b = np.zeros(n, dtype=np.uint64)
    for i in prange(n):
        xx = vs[i]
        c = 0
        for _ in range(k):
            if xx & np.uint64(1):
                c += 1
                xx = (np.uint64(3) * xx + np.uint64(1)) >> np.uint64(1)
            else:
                xx = xx >> np.uint64(1)
        s[i] = c
        b[i] = xx
    return s, b


rng = np.random.default_rng(7)
KL = 48
vs = rng.integers(0, 1 << KL, size=40_000_000, dtype=np.uint64)
with hlib.Timer("node pairs at level 48"):
    s48, b48 = node_pairs(vs, KL)
pow3 = np.array([pow(3, int(e), 1 << 16) for e in range(KL + 1)], dtype=np.int64)
a48 = pow3[s48]
qsec = {}
for dd in range(1, 9):
    mask = (1 << dd) - 1
    key = (a48 & mask) * (1 << dd) + (b48.astype(np.int64) & mask)
    qsec[dd] = {"distinct_pairs_seen": int(np.unique(key).size),
                "2^(2d-2)": int(2 if dd == 1 else 2 ** (2 * dd - 2) * (2 if dd == 2 else 1))}
out["Q_sections_level48_sample4e7"] = qsec

# exhaustive at low levels: how the count grows with the level
grow = {}
for k in (4, 8, 12, 16, 20, 24):
    val, odd = hlib.tk_table(k)
    a = np.array([pow(3, int(e), 1 << 16) for e in range(k + 1)], dtype=np.int64)[odd]
    grow[k] = {}
    for dd in (1, 2, 3, 4, 5, 6):
        mask = (1 << dd) - 1
        grow[k][dd] = int(np.unique((a & mask) * (1 << dd) + (val & mask)).size)
    del val, odd
out["Q_sections_exhaustive_by_level"] = grow

# sections of x -> 3x : carry = floor(3 v / 2^k)
carry = set()
for k in range(0, 12):
    v = np.arange(1 << k, dtype=np.int64)
    carry |= set(np.unique((3 * v) >> k).tolist())
out["times3_sections"] = len(carry)

# ------------------------------------------------------- 3. brute-force check
KB, DB = 8, 4
Qf = hlib.q_table(KB + DB)
val, odd = hlib.tk_table(KB)
tab = {}
pair = {}
for v in range(1 << KB):
    m = np.arange(1 << DB, dtype=np.int64)
    sec = (Qf[v + (m << KB)] >> KB)
    tab[v] = sec.tobytes()
    pair[v] = (pow(3, int(odd[v]), 1 << DB), int(val[v]) & ((1 << DB) - 1))
same_tab = len(set(tab.values()))
same_pair = len(set(pair.values()))
consistent = all((tab[u] == tab[v]) == (pair[u] == pair[v])
                 for u in range(0, 1 << KB, 7) for v in range(1 << KB))
out["section_equals_pair_check"] = {"level": KB, "depth": DB, "distinct_tables": same_tab,
                                    "distinct_pairs": same_pair, "classes_coincide": bool(consistent)}
assert consistent and same_tab == same_pair

# ------------------------------------------------------- 4. portrait
@njit(cache=True, parallel=True)
def portrait_count(k):
    N = 1 << k
    c = 0
    for r in prange(N):
        xx = np.int64(r)
        for _ in range(k):
            if xx & 1:
                xx = (3 * xx + 1) >> 1
            else:
                xx >>= 1
        c += xx & 1
    return c


bal = {}
with hlib.Timer("portrait balance to level 28"):
    for k in range(1, 29):
        c = int(portrait_count(k))
        bal[k] = {"swaps": c, "z": float((c - 2 ** (k - 1)) / (0.5 * 2 ** (k / 2)))}
out["portrait_balance"] = bal
zs = np.array([bal[k]["z"] for k in range(8, 29)])
out["portrait_z_rms_levels_8_28"] = float(np.sqrt((zs ** 2).mean()))

k = 22
val, odd = hlib.tk_table(k)
p_parent = (val & 1).astype(np.float64)                 # swap bit of node v at level k
val1, _ = hlib.tk_table(k + 1)
p_c0 = (val1[: 1 << k] & 1).astype(np.float64)          # child v
p_c1 = (val1[1 << k:] & 1).astype(np.float64)           # child v + 2^k
out["portrait_correlations_level22"] = {
    "parent_child0": float(np.corrcoef(p_parent, p_c0)[0, 1]),
    "parent_child1": float(np.corrcoef(p_parent, p_c1)[0, 1]),
    "child0_child1": float(np.corrcoef(p_c0, p_c1)[0, 1]),
    "one_sigma": float(1 / np.sqrt(1 << k)),
}
del val, odd, val1

# ------------------------------------------------------- 5. scrambled curve
KC = 20
MC = KC // 2
NC = 1 << KC
Q = hlib.q_table(KC)
Phi = np.empty(NC, dtype=np.int64)
Phi[Q] = np.arange(NC)
t = np.arange(NC, dtype=np.int64)
rev = hlib.bitrev(t, KC).astype(np.int64)


def mean_jump(perm_msb):
    xx, yy = hlib.hilbert_d2xy(MC, perm_msb)
    dd_ = np.hypot(np.diff(xx), np.diff(yy))
    return float(dd_.mean()), float((dd_ == 1).mean())


def random_tree_automorphism(seed):
    r = np.random.default_rng(seed)
    outp = np.zeros(NC, dtype=np.int64)
    for i in range(KC):
        prefix = t >> (KC - i)
        flip = r.integers(0, 2, size=1 << i)
        bit = (t >> (KC - 1 - i)) & 1
        outp |= (bit ^ flip[prefix]) << (KC - 1 - i)
    return outp


curves = {
    "Hilbert (identity)": t,
    "parity address -> 2-adic cell (Phi)": rev[Phi[rev]],
    "2-adic address -> parity cell (Q)": rev[Q[rev]],
}
jumps = {name: dict(zip(("mean_jump_cells", "share_unit_steps"), mean_jump(p))) for name, p in curves.items()}
rj = np.array([mean_jump(random_tree_automorphism(sd)) for sd in range(20)])
jumps["random tree automorphism (20 draws)"] = {
    "mean_jump_cells": float(rj[:, 0].mean()), "sd": float(rj[:, 0].std()),
    "share_unit_steps": float(rj[:, 1].mean()), "share_sd": float(rj[:, 1].std())}
out["scrambled_curve_depth20"] = jumps

# ------------------------------------------------------- figures
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.3))
MS = 4
NS = 4 ** MS
ts = np.arange(NS, dtype=np.int64)
revs = hlib.bitrev(ts, 2 * MS).astype(np.int64)
Qs = hlib.q_table(2 * MS)
Phis = np.empty(NS, dtype=np.int64)
Phis[Qs] = np.arange(NS)
rnd = np.random.default_rng(1)


def rta_small():
    outp = np.zeros(NS, dtype=np.int64)
    for i in range(2 * MS):
        prefix = ts >> (2 * MS - i)
        flip = rnd.integers(0, 2, size=1 << i)
        bit = (ts >> (2 * MS - 1 - i)) & 1
        outp |= (bit ^ flip[prefix]) << (2 * MS - 1 - i)
    return outp


for ax, (name, perm) in zip(axes, [("Hilbert curve", ts),
                                   ("Collatz-scrambled: cells in parity order", revs[Phis[revs]]),
                                   ("A random tree automorphism", rta_small())]):
    xx, yy = hlib.hilbert_d2xy(MS, perm)
    for i in range(NS - 1):
        ax.plot(xx[i:i + 2], yy[i:i + 2], color=hstyle.SEQ(0.15 + 0.85 * i / NS), lw=1.3,
                solid_capstyle="round")
    ax.set_aspect("equal")
    hstyle.image_axes(ax, name)
fig.suptitle("256 cells visited in three orders (light to dark = start to end)",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h03_scrambled_curve.png")

# portraits as dyadic arrays
ROWS = 10
W = 1 << ROWS


def portrait_array(swap_fn):
    arr = np.zeros((ROWS, W))
    for kk in range(ROWS):
        v = np.arange(1 << kk, dtype=np.int64)
        sw = swap_fn(v, kk)
        a = hlib.bitrev(v, kk).astype(np.int64) if kk > 0 else v
        row = np.zeros(1 << kk)
        row[a] = sw
        arr[kk] = np.repeat(row, W >> kk)
    return arr


def swap_times3(v, kk):
    return ((3 * v) >> kk) & 1


def swap_Q(v, kk):
    xx = v.copy()
    for _ in range(kk):
        xx = np.where(xx & 1, (3 * xx + 1) >> 1, xx >> 1)
    return xx & 1


def swap_rand(v, kk):
    return np.random.default_rng(100 + kk).integers(0, 2, size=v.size)


fig, axes = plt.subplots(3, 1, figsize=(11.5, 5.4))
from matplotlib.colors import ListedColormap  # noqa: E402

cm = ListedColormap([hstyle.SEQ(0.0), hstyle.SEQ(0.85)])
for ax, (name, fn) in zip(axes, [("x -> 3x  (3 states)", swap_times3),
                                 ("parity-vector map Q  (4^(d-1) states at depth d)", swap_Q),
                                 ("random portrait", swap_rand)]):
    ax.imshow(portrait_array(fn), cmap=cm, aspect="auto", vmin=0, vmax=1)
    hstyle.image_axes(ax, name)
    ax.set_ylabel("level", color=hstyle.INK2)
fig.suptitle("Portraits: dark = this node swaps its two children (rows = tree levels 0-9)",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h03_portraits.png")

hlib.save_json("h03_tree_automorphism", out)
print("hilbert sections:", hil)
print("x3 sections:", out["times3_sections"])
print("Q sections (level 48 sample):", {k: v["distinct_pairs_seen"] for k, v in qsec.items()})
print("Q sections exhaustive:", grow)
print("section check:", out["section_equals_pair_check"])
print("portrait z (k=20..28):", [round(bal[k]["z"], 2) for k in range(20, 29)], "rms", out["portrait_z_rms_levels_8_28"])
print("portrait corr:", out["portrait_correlations_level22"])
print("jumps:", jumps)
