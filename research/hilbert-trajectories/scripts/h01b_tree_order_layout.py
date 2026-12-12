"""H1b - A fourth layout, in which a Collatz step is often short.

H1 measured three layouts and found that a step moves a cell about half the
square in each.  The independent review of this thread pointed out that this
does not show that no layout can do better, and built one that does (this
script is adapted from its counterexample):

    lay the residues mod 2^K along the Hilbert curve in depth-first preorder of
    the functional graph  r -> T(r) mod 2^K,  largest subtree last.

A residue then sits next to its image whenever it is the last child visited.
For a real integer the next residue is T(r) or T(r) + 2^(K-1) (one more bit
is needed), so about half of the true steps follow a graph edge.

Output: results/h01b_tree_order_layout.json, results/h01b_tree_order_layout.png
"""
from __future__ import annotations

import math
import random
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402

hstyle.apply()
K = 16
N = 1 << K
M = K // 2

f = [(r >> 1) if r % 2 == 0 else ((3 * r + 1) >> 1) % N for r in range(N)]
children = [[] for _ in range(N)]
for r in range(N):
    children[f[r]].append(r)
# cycle nodes of the functional graph
state = [0] * N
on_cycle = [False] * N
for r in range(N):
    path = []
    x = r
    while state[x] == 0:
        state[x] = 1
        path.append(x)
        x = f[x]
    if state[x] == 1:
        y = x
        while True:
            on_cycle[y] = True
            y = f[y]
            if y == x:
                break
    for p in path:
        state[p] = 2
# subtree sizes
size = [1] * N
order_nodes = []
stack = [r for r in range(N) if on_cycle[r]]
while stack:
    u = stack.pop()
    order_nodes.append(u)
    stack.extend(c for c in children[u] if not on_cycle[c])
for u in reversed(order_nodes):
    if not on_cycle[u]:
        size[f[u]] += size[u]
# preorder, the largest subtree visited last
pos = [0] * N
idx = 0
for root in [r for r in range(N) if on_cycle[r]]:
    st = [root]
    while st:
        u = st.pop()
        pos[u] = idx
        idx += 1
        st.extend(sorted((c for c in children[u] if not on_cycle[c]), key=lambda c: -size[c]))
assert idx == N
pos = np.array(pos, dtype=np.int64)
xt, yt = hlib.hilbert_d2xy(M, pos)
xn, yn = hlib.hilbert_d2xy(M, np.arange(N, dtype=np.int64))
xa, ya = hlib.hilbert_d2xy(M, hlib.bitrev(np.arange(N), K).astype(np.int64))
cells = {"natural": (xn, yn), "2-adic": (xa, ya), "tree order": (xt, yt)}

out = {"bits": K, "cycle_nodes_of_the_residue_graph": int(sum(on_cycle))}
fa = np.array(f)
for name, (cx, cy) in cells.items():
    d = np.hypot(cx - cx[fa], cy - cy[fa])
    out.setdefault("residue_map_r_to_T(r)", {})[name] = {
        "mean_jump_of_side": float(d.mean() / (1 << M)), "share_unit_steps": float((d == 1).mean())}
rnd = random.Random(3)
starts = [rnd.randrange(1 << 30, 1 << 40) for _ in range(2000)]
for name, (cx, cy) in cells.items():
    tot = cnt = unit = 0
    for n in starts:
        for _ in range(40):
            m = hlib.T(n)
            dd = math.hypot(cx[n % N] - cx[m % N], cy[n % N] - cy[m % N])
            tot += dd
            cnt += 1
            unit += dd == 1
            n = m
    out.setdefault("orbits_of_30_to_40_bit_integers", {})[name] = {
        "mean_jump_of_side": tot / cnt / (1 << M), "share_unit_steps": unit / cnt}
hlib.save_json("h01b_tree_order_layout", out)

# picture: dropping classes in tree order, with the orbit of 27
need = hlib.need_table(64)
tau, sodd = hlib.tau_sieve(N, need, 64)
decided = (tau > 0) & (tau <= K)
SMAX = int(sodd[decided].max())
cls = np.where(decided, sodd, SMAX + 1)
cmap = ListedColormap([hstyle.SEQ(i / SMAX) for i in range(SMAX + 1)] + [hstyle.ORANGE])
fig, axes = plt.subplots(1, 2, figsize=(10.6, 5.2))
orb = [27]
for _ in range(70):
    orb.append(hlib.T(orb[-1]))
res = np.array([v % N for v in orb])
for ax, name in zip(axes, ("2-adic", "tree order")):
    cx, cy = cells[name]
    img = np.zeros((1 << M, 1 << M), dtype=np.int64)
    img[cy, cx] = cls
    ax.imshow(img, cmap=cmap, vmin=-0.5, vmax=SMAX + 1.5, origin="lower", alpha=0.35)
    ax.plot(cx[res], cy[res], color=hstyle.INK, lw=0.8, alpha=0.7)
    ax.scatter(cx[res], cy[res], s=9, color=hstyle.INK, zorder=3, linewidths=0)
    o = out["orbits_of_30_to_40_bit_integers"][name]
    hstyle.image_axes(ax, f"{name}: a step moves {o['mean_jump_of_side']:.2f} of the side")
    ax.set_xlabel(f"{100 * o['share_unit_steps']:.0f}% of steps go to a neighbouring cell", color=hstyle.INK2)
fig.suptitle("The orbit of 27 (70 steps) on two layouts of the residues mod 2^16",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h01b_tree_order_layout.png")
print(out)
