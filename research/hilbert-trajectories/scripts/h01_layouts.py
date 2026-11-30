"""H1 - Three layouts of the integers on a Hilbert curve.

Every residue r mod 2^20 gets one cell of a 1024 x 1024 Hilbert curve, in
three different orders:

  natural : Hilbert index = r                      (high bits are coarse)
  2-adic  : Hilbert index = bitrev(r)              (low bits are coarse)
  parity  : Hilbert index = bitrev(Q_20(r))        (first parities are coarse)

The colour is the same in all three: s = number of odd steps before the
coefficient 3^s/2^j first drops below 1 (the dropping class), or 'undecided'
if 20 bits are not enough to decide it.  Only the arrangement changes.

Outputs
  results/h01_layouts.png          the three layouts (+ zooms)
  results/h01_map_graphs.png       the map T drawn in the three coordinates
  results/h01_locality.png         variance explained by dyadic blocks
  results/h01_layouts.json         numbers
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

hstyle.apply()
K = 20            # bits
M = K // 2        # Hilbert order
N = 1 << K
JMAX = 400
need = hlib.need_table(JMAX)

tau, sodd = hlib.tau_sieve(N, need, JMAX)
decided = (tau > 0) & (tau <= K)
SMAX = int(sodd[decided].max())            # 12 at 20 bits
cls = np.where(decided, sodd, SMAX + 1).astype(np.int64)   # SMAX+1 = undecided

Q = hlib.q_table(K)
addr = {
    "natural": np.arange(N, dtype=np.int64),
    "2-adic": hlib.bitrev(np.arange(N), K).astype(np.int64),
    "parity": hlib.bitrev(Q, K).astype(np.int64),
}


def image(a):
    """cls laid out so that residue r sits at Hilbert index a[r]."""
    x, y = hlib.hilbert_d2xy(M, a)
    img = np.zeros((1 << M, 1 << M), dtype=np.int64)
    img[y, x] = cls
    return img


colors = [hstyle.SEQ(i / SMAX) for i in range(SMAX + 1)] + [hstyle.ORANGE]
cmap = ListedColormap(colors)

# ---------------------------------------------------------------- figure 1
fig, axes = plt.subplots(2, 3, figsize=(13.2, 9.4))
titles = {
    "natural": "Natural order: index = n",
    "2-adic": "2-adic order: index = bit-reversed n",
    "parity": "Parity order: index = parity vector of n",
}
imgs = {}
for c, name in enumerate(["natural", "2-adic", "parity"]):
    img = image(addr[name])
    imgs[name] = img
    ax = axes[0, c]
    ax.imshow(img, cmap=cmap, vmin=-0.5, vmax=SMAX + 1.5, origin="lower")
    hstyle.image_axes(ax, titles[name])
    ax = axes[1, c]
    if name == "natural":
        ax.imshow(img[:128, :128], cmap=cmap, vmin=-0.5, vmax=SMAX + 1.5, origin="lower")
        hstyle.image_axes(ax, "zoom: lower-left 1/64 of the square")
    else:
        half = 1 << (M - 1)
        ax.imshow(img[:half, half:], cmap=cmap, vmin=-0.5, vmax=SMAX + 1.5, origin="lower")
        hstyle.image_axes(ax, "zoom: lower-right quadrant (n = 3 mod 4)")
handles = [Patch(color=colors[i], label=f"s = {i}") for i in range(0, SMAX + 1)]
handles.append(Patch(color=hstyle.ORANGE, label="not decided by 20 bits"))
fig.legend(handles=handles, loc="lower center", ncol=7, bbox_to_anchor=(0.5, -0.035),
           title="odd steps before the first drop (dropping class)")
fig.suptitle("The same 1,048,576 residues mod 2^20, three ways onto one Hilbert curve",
             x=0.01, ha="left", fontweight="bold", fontsize=13)
fig.tight_layout(rect=(0, 0.03, 1, 0.97), h_pad=2.2)
hstyle.save(fig, hlib.RESULTS / "h01_layouts.png")

# ------------------------------------------------- locality: variance by blocks
f = np.minimum(cls, SMAX + 1).astype(np.float64)
rng = np.random.default_rng(0)
orders = dict(addr)
orders["shuffled"] = rng.permutation(N)
r2 = {}
for name, a in orders.items():
    arr = np.empty(N)
    arr[a] = f
    tot = arr.var()
    vals = []
    for b in range(0, K + 1):
        means = arr.reshape(1 << b, -1).mean(axis=1)
        vals.append(float(means.var() / tot))
    r2[name] = vals

# neighbour contrast in the image (4-neighbours), relative to random pairs
def contrast(img):
    g = np.minimum(img, SMAX + 1).astype(np.float64)
    d = (np.abs(np.diff(g, axis=0)).mean() + np.abs(np.diff(g, axis=1)).mean()) / 2
    return float(d)


perm = rng.permutation(N)
rand_pairs = float(np.abs(f[perm[: N // 2]] - f[perm[N // 2:]]).mean())
contr = {name: contrast(imgs[name]) / rand_pairs for name in imgs}
shuf_img = np.zeros((1 << M, 1 << M))
xs, ys = hlib.hilbert_d2xy(M, orders["shuffled"])
shuf_img[ys, xs] = cls
contr["shuffled"] = contrast(shuf_img) / rand_pairs

# fraction of residues decided by b bits (exact)
frac_decided = []
for b in range(1, K + 1):
    t = tau[: 1 << b]
    frac_decided.append(float(((t > 0) & (t <= b)).mean()))

fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2))
ax = axes[0]
style = {"natural": hstyle.BLUE, "2-adic": hstyle.ORANGE, "parity": hstyle.AQUA, "shuffled": hstyle.INK2}
for name in ["natural", "2-adic", "parity", "shuffled"]:
    ax.plot(range(K + 1), r2[name], color=style[name], label=name,
            lw=2.4 if name == "parity" else 1.6, ls="-",
            marker="o" if name in ("2-adic",) else None, ms=3.5)
ax.set_xlabel("leading bits of the Hilbert index that are known (coarse → fine)")
ax.set_ylabel("share of the variance of the class explained")
ax.set_title("How local is the dropping class in each layout?")
ax.legend(loc="center left")
ax.set_xticks(range(0, K + 1, 2))
ax.text(9.5, 0.62, "2-adic and parity coincide exactly:\nQ is a tree automorphism", color=hstyle.INK2, fontsize=8.5)
ax.text(9.5, 0.2, "natural order sits below the shuffled null:\nblocks of consecutive integers are more\nalike than chance (hyperuniform)", color=hstyle.INK2, fontsize=8.5)
ax = axes[1]
ax.plot(range(1, K + 1), [1 - v for v in frac_decided], color=hstyle.BLUE, marker="o", ms=3.5)
ax.set_yscale("log")
ax.set_xlabel("low bits of n known")
ax.set_ylabel("share of residues still undecided")
ax.set_title("Undecided share by bits known (exact)")
ax.set_xticks(range(2, K + 1, 2))
rate = 1 - (-(hlib.LOG3_2) * np.log2(hlib.LOG3_2) - (1 - hlib.LOG3_2) * np.log2(1 - hlib.LOG3_2))
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h01_locality.png")

# ------------------------------------------------- one orbit in three layouts
def orbit(n, steps):
    out = [n]
    for _ in range(steps):
        n = hlib.T(n)
        out.append(n)
    return out


# The map T itself, drawn in each coordinate (1-D addresses in [0,1)).
KG = 16
NG = 1 << KG
r = np.arange(NG, dtype=np.int64)
Tr = np.where(r % 2 == 0, r // 2, (3 * r + 1) // 2)
QG = hlib.q_table(KG)
QT = np.array([hlib.parity_vector(int(v), KG) for v in Tr[:NG]], dtype=np.int64) if False else None
fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.5))
# natural: n/N -> T(n)/N
ax = axes[0]
ev = r % 2 == 0
ax.plot(r[ev] / NG, Tr[ev] / NG, ",", color=hstyle.BLUE)
ax.plot(r[~ev] / NG, Tr[~ev] / NG, ",", color=hstyle.ORANGE)
ax.set_title("Natural order: slopes 1/2 and 3/2")
ax.set_xlabel("n / 2^16")
ax.set_ylabel("T(n) / 2^16")
# 2-adic: Monna(n) -> Monna(T(n)), T(n) known mod 2^(KG-1)
ax = axes[1]
xm = hlib.monna(r, KG)
ym = hlib.monna(Tr % (NG >> 1), KG - 1)
ax.plot(xm[ev], ym[ev], ",", color=hstyle.BLUE)
ax.plot(xm[~ev], ym[~ev], ",", color=hstyle.ORANGE)
ax.set_title("2-adic order: odd branch scrambled")
ax.set_xlabel("address of n (bits reversed)")
ax.set_ylabel("address of T(n)")
# parity: address of Q(n) -> address of Q(T n) = doubling map
ax = axes[2]
xp = hlib.monna(QG, KG)
yp = hlib.monna(QG >> 1, KG - 1)          # Q(T n) = shift of Q(n)
ax.plot(xp[ev], yp[ev], ",", color=hstyle.BLUE)
ax.plot(xp[~ev], yp[~ev], ",", color=hstyle.ORANGE)
ax.set_title("Parity order: the doubling map")
ax.set_xlabel("address of the parity vector of n")
ax.set_ylabel("address of the parity vector of T(n)")
from matplotlib.lines import Line2D  # noqa: E402
fig.legend(handles=[Line2D([], [], marker="s", ls="", color=hstyle.BLUE, label="n even"),
                    Line2D([], [], marker="s", ls="", color=hstyle.ORANGE, label="n odd")],
           loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.06))
fig.suptitle("One Collatz step T, drawn in the three coordinates (all residues mod 2^16)",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.95))
hstyle.save(fig, hlib.RESULTS / "h01_map_graphs.png")

# mean jump length of an orbit step in each layout (in units of the square side)
rng = np.random.default_rng(3)
starts = rng.integers(1 << 30, 1 << 40, size=400)
jumps = {k: [] for k in ["natural", "2-adic", "parity"]}
for s0 in starts:
    o = orbit(int(s0), 40)
    res = np.array([v % N for v in o], dtype=np.int64)
    pv = np.array([hlib.parity_vector(v, K) for v in o], dtype=np.int64)
    for name, a in (("natural", res), ("2-adic", hlib.bitrev(res, K).astype(np.int64)),
                    ("parity", hlib.bitrev(pv, K).astype(np.int64))):
        x, y = hlib.hilbert_d2xy(M, a)
        d = np.hypot(np.diff(x), np.diff(y)) / (1 << M)
        jumps[name].append(float(d.mean()))
jump_mean = {k: float(np.mean(v)) for k, v in jumps.items()}
# two uniform random points in the unit square are 0.5214 apart on average

hlib.save_json("h01_layouts", {
    "bits": K,
    "max_s_decided": SMAX,
    "undecided_share_at_20_bits": float(1 - decided.mean()),
    "share_decided_by_bits": {str(b + 1): v for b, v in enumerate(frac_decided)},
    "decided_12_bits_count": int(((tau[:4096] > 0) & (tau[:4096] <= 12)).sum()),
    "variance_explained_by_leading_bits": r2,
    "neighbour_contrast_relative_to_random_pairs": contr,
    "orbit_step_mean_jump_unit_square": jump_mean,
    "random_pair_distance_unit_square": 0.5214,
    "entropy_rate": rate,
})
print("undecided at 20 bits:", 1 - decided.mean())
print("decided by 12 bits:", ((tau[:4096] > 0) & (tau[:4096] <= 12)).sum(), "/ 4096")
print("R2 natural:", [round(v, 4) for v in r2["natural"][::4]])
print("R2 2-adic :", [round(v, 4) for v in r2["2-adic"][::4]])
print("R2 parity :", [round(v, 4) for v in r2["parity"][::4]])
print("R2 shuffle:", [round(v, 4) for v in r2["shuffled"][::4]])
print("neighbour contrast:", {k: round(v, 3) for k, v in contr.items()})
print("orbit jump:", {k: round(v, 3) for k, v in jump_mean.items()})
