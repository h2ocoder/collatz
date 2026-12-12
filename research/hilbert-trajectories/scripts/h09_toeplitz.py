"""H9 - Toeplitz structure, the Collatz dragon, and the integers that never drop.

A Toeplitz sequence is built by filling positions periodically, stage by
stage: every position ends up on some arithmetic progression along which the
sequence is constant.  The dropping time is such a sequence with periods 2^e:
tau is constant on n + 2^tau(n) Z.  The classic example of the construction
is the paperfolding sequence (stop at the lowest 1-bit, output the next bit),
whose turtle curve is the dragon curve.  Replacing its stopping rule by the
Collatz one gives a canonical binary sequence:

    g(n) = bit number tau(n) of n      (the first bit the drop did not use)

Computed here
  1. periodicity and exact balance of g; the stage-by-stage filling picture
  2. turtle curves of paperfolding and of g; growth of their diameter
  3. negative integers with infinite coefficient stopping time (the integer
     points of the never-dropping set), by exact cycle analysis

Outputs: results/h09_*.png, results/h09_toeplitz.json
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
out = {}
K = 22
N = 1 << K
JMAX = 400
need = hlib.need_table(JMAX)
tau, sodd = hlib.tau_sieve(N, need, JMAX)

n = np.arange(N, dtype=np.int64)
g = ((n >> tau) & 1).astype(np.int8)                 # Collatz paperfolding bit
# period 2^(tau+1): g(n + 2^(tau+1)) = g(n)
half = N >> 1
okp = tau[:half] + 1 <= K - 1
shift = n[:half][okp] + (np.int64(1) << (tau[:half][okp] + 1).astype(np.int64))
inb = shift < N
assert (g[shift[inb]] == g[:half][okp][inb]).all()
assert (tau[shift[inb]] == tau[:half][okp][inb]).all()
out["periodicity_checked"] = {"pairs": int(inb.sum()), "violations": 0}
out["share_of_ones_in_g_first_2^22"] = float(g.mean())

v2 = np.zeros(N, dtype=np.int64)
m = n.copy()
m[0] = 1
for _ in range(K):
    ev = (m & 1) == 0
    v2[ev] += 1
    m[ev] >>= 1
pf = ((n >> (v2 + 1)) & 1).astype(np.int8)            # regular paperfolding
pf[0] = 0


@njit(cache=True)
def turtle(bits):
    """Move one unit, then turn left (0) or right (1) by 90 degrees."""
    L = bits.shape[0]
    x = np.zeros(L + 1, dtype=np.int64)
    y = np.zeros(L + 1, dtype=np.int64)
    dx, dy = 1, 0
    for i in range(L):
        x[i + 1] = x[i] + dx
        y[i + 1] = y[i] + dy
        if bits[i] == 0:
            dx, dy = -dy, dx
        else:
            dx, dy = dy, -dx
    return x, y


curves = {}
growth = {}
rng = np.random.default_rng(0)
seqs = {"paperfolding": pf[1:], "Collatz g(n)": g[1:], "coin flips": rng.integers(0, 2, size=N - 1).astype(np.int8)}
for name, b in seqs.items():
    x, y = turtle(b)
    r2 = x.astype(np.float64) ** 2 + y.astype(np.float64) ** 2
    rmax = np.sqrt(np.maximum.accumulate(r2))
    ks = np.arange(6, K)
    vals = rmax[(1 << ks)]
    slope = np.polyfit(ks[4:], np.log2(vals[4:]), 1)[0]
    growth[name] = {"diameter_exponent": float(slope),
                    "max_distance_at_2^k": {str(int(k)): float(v) for k, v in zip(ks, vals)},
                    "distinct_points_visited_2^20": int(np.unique(x[: 1 << 20] * (1 << 22) + y[: 1 << 20]).size)}
    curves[name] = (x[: 1 << 14].copy(), y[: 1 << 14].copy())
out["turtle"] = growth

# ------------------------------------------------ integer points of the never-dropping set
CYC = {-1: (-1,), -5: (-5, -7, -10), -17: (-17, -25, -37, -55, -82, -41, -61, -91, -136, -68, -34)}
IN_CYCLE = {v: (root, len(c)) for root, c in CYC.items() for v in c}


def never_drops(nn):
    """Exact: does the coefficient 3^o / 2^j of nn stay > 1 for ever?  (negative nn)"""
    x = nn
    o = 0
    j = 0
    left = None
    while True:
        if left is None and x in IN_CYCLE:
            left = IN_CYCLE[x][1]          # one more full period decides it
        if left is not None:
            if left == 0:
                return True
            left -= 1
        if x & 1:
            o += 1
            x = (3 * x + 1) >> 1
        else:
            x >>= 1
        j += 1
        if 3 ** o < 2 ** j:
            return False
        if j > 5000:
            raise RuntimeError(f"no cycle reached from {nn}")


LIM = 1_000_000
members = [nn for nn in range(-1, -LIM - 1, -1) if (nn & 1) and never_drops(nn)]
out["never_dropping_negative_integers"] = {"searched_down_to": -LIM, "members": members,
                                           "count": len(members)}

# ------------------------------------------------ figures
fig, axes = plt.subplots(2, 1, figsize=(12.0, 4.6))
W = 128
P = 8
for ax, (title, depth_fn, val) in zip(axes, [
        ("Paperfolding: position n is filled at stage v2(n) + 2", lambda q: v2[1:W + 1] + 2, pf[1:W + 1]),
        ("Collatz g: position n is filled at stage tau(n) + 1", lambda q: tau[1:W + 1] + 1, g[1:W + 1])]):
    stage = depth_fn(0)
    arr = np.full((P, W), np.nan)
    for p in range(1, P + 1):
        fill = stage <= p
        arr[p - 1, fill] = val[fill]
    from matplotlib.colors import ListedColormap  # noqa: E402

    ax.imshow(arr, cmap=ListedColormap([hstyle.SEQ(0.1), hstyle.SEQ(0.9)]), aspect="auto", vmin=0, vmax=1)
    hstyle.image_axes(ax, title)
    ax.set_ylabel("stage", color=hstyle.INK2)
axes[1].set_xlabel("n = 1 … 128   (blank = not yet determined at this stage; light = 0, dark = 1)", color=hstyle.INK2)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h09_toeplitz_stages.png")

fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.6))
for ax, name in zip(axes, ["paperfolding", "Collatz g(n)", "coin flips"]):
    x, y = curves[name]
    seg = 16
    L = x.size - 1
    for a in range(0, L, L // seg):
        ax.plot(x[a:a + L // seg + 1], y[a:a + L // seg + 1], lw=0.5,
                color=hstyle.SEQ(0.15 + 0.85 * a / L))
    ax.set_aspect("equal")
    e = growth[name]["diameter_exponent"]
    hstyle.image_axes(ax, f"{name}: diameter ~ N^{e:.2f}")
fig.suptitle("Turtle curves, 16,384 steps: forward one, then left on 0 / right on 1",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h09_dragons.png")

hlib.save_json("h09_toeplitz", out)
print("periodicity pairs checked:", out["periodicity_checked"], "share of ones:", out["share_of_ones_in_g_first_2^22"])
print("turtle:", {k: (round(v["diameter_exponent"], 3), v["distinct_points_visited_2^20"]) for k, v in growth.items()})
print("never-dropping negatives down to", -LIM, ":", members)
