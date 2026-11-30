"""H5 - Coalescence: a locality for neighbouring integers, and the pair chain.

Question: when do the orbits of n and n + delta merge at a step that does not
depend on how big n is?

If n runs over a residue class mod 2^i, then T^i(n) = (3^s n + C)/2^i and
T^i(n+delta) = (3^s' (n+delta) + C')/2^i.  They agree for the whole class iff
s = s' and the integers T^i(r), T^i(r+delta) agree for one representative.
Call that *structural* coalescence at step i.  (Asynchronous structural
coalescence is impossible: 3^a 2^b = 1 only for a = b = 0.)

The relative position of the two orbits is an affine map, not a number:
    y = 3^d x + c        (x, y the two iterates; d in Z, c in Z)
and it evolves as a Markov chain driven by the fair parity bits of x:

    d >= 1:  c even, x even -> (d,   c/2)
             c even, x odd  -> (d,   (3c + 1 - 3^d)/2)
             c odd,  x even -> (d+1, (3c + 1)/2)
             c odd,  x odd  -> (d-1, (c - 3^(d-1))/2)
    d = 0:   same formulas, with the roles of x and y swapped when x is odd
             and c is odd:  (1, (1 - 3c)/2)
    (0, 0) is absorbing: the orbits have merged.

Computed here
  1. exact first-coalescence histograms over residues mod 2^J (brute force)
  2. the same from the pair chain (must agree exactly)
  3. the chain pushed deeper with mass pruning: lower bounds and tail fit
  4. Monte Carlo on real integers: time of merging for (n, n+1)
  5. total-stopping-time agreement against delta, and against 2-adic closeness

Outputs: results/h05_*.png, results/h05_coalescence.json
"""
from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
out = {}


# ------------------------------------------------------------ 1. brute force
@njit(cache=True, parallel=True)
def first_coalescence_chunk(start, size, J, delta, res):
    """res[i] = first step i <= J with T^i(r) = T^i(r+delta) and equal odd counts, else 0."""
    for t in prange(size):
        x = np.int64(start + t)
        y = x + delta
        sx = 0
        sy = 0
        hit = 0
        for i in range(1, J + 1):
            if x & 1:
                x = (3 * x + 1) >> 1
                sx += 1
            else:
                x >>= 1
            if y & 1:
                y = (3 * y + 1) >> 1
                sy += 1
            else:
                y >>= 1
            if x == y and sx == sy:
                hit = i
                break
        res[t] = hit


def coalescence_hist(J, delta):
    chunk = 1 << min(J, 24)
    res = np.zeros(chunk, dtype=np.int8)
    hist = np.zeros(J + 1, dtype=np.int64)
    for start in range(0, 1 << J, chunk):
        first_coalescence_chunk(start, chunk, J, delta, res)
        hist += np.bincount(res, minlength=J + 1)
    return hist


J1 = 32
with hlib.Timer(f"delta=1 exhaustive mod 2^{J1}"):
    h1 = coalescence_hist(J1, 1)
# classes: residues mod 2^i that first coalesce at step i  = hist[i] / 2^(J-i)
classes1 = [int(h1[i] >> (J1 - i)) for i in range(J1 + 1)]
assert all(h1[i] % (1 << (J1 - i)) == 0 for i in range(1, J1 + 1))
dens1 = np.cumsum(h1[1:]) / 2.0 ** J1
out["delta1"] = {
    "J": J1,
    "new_coalescing_classes_mod_2^i": {str(i): classes1[i] for i in range(1, J1 + 1)},
    "density_within_j_steps": {str(j): float(dens1[j - 1]) for j in range(1, J1 + 1)},
}

J2 = 26
dens = {}
with hlib.Timer(f"delta=1..40 exhaustive mod 2^{J2}"):
    for delta in list(range(1, 41)) + [64, 128, 256, 1024]:
        hh = coalescence_hist(J2, delta)
        dens[delta] = (np.cumsum(hh[1:]) / 2.0 ** J2).tolist()
out["density_by_delta_J26"] = {str(d): v[-1] for d, v in dens.items()}


# ------------------------------------------------------------ 2. the pair chain
def step_state(d, c, p):
    """One step of the relative state (d >= 0; for d = 0, c >= 0)."""
    if c % 2 == 0:
        if p == 0:
            nd, nc = d, c // 2
        else:
            nd, nc = d, (3 * c + 1 - 3 ** d) // 2
    else:
        if p == 0:
            nd, nc = d + 1, (3 * c + 1) // 2
        else:
            if d == 0:
                nd, nc = 1, (1 - 3 * c) // 2          # roles swapped
            else:
                nd, nc = d - 1, (c - 3 ** (d - 1)) // 2
    if nd == 0 and nc < 0:
        nc = -nc
    return nd, nc


def chain_exact(delta, J):
    """Exact absorption probabilities by step, no pruning (dyadic floats are exact)."""
    cur = {(0, abs(delta)): 1.0}
    absorbed = [0.0]
    acc = 0.0
    for _ in range(J):
        nxt = defaultdict(float)
        for (d, c), m in cur.items():
            for p in (0, 1):
                nd, nc = step_state(d, c, p)
                if nd == 0 and nc == 0:
                    acc += m / 2
                else:
                    nxt[(nd, nc)] += m / 2
        cur = nxt
        absorbed.append(acc)
    return absorbed, len(cur)


JC = 22
chain_ok = {}
for delta in (1, 2, 3, 5, 7, 12):
    ab, nstates = chain_exact(delta, JC)
    brute = dens[delta][JC - 1]
    chain_ok[delta] = {"chain": ab[JC], "brute_force": brute, "equal": bool(ab[JC] == brute),
                       "live_states_at_22": nstates}
    assert ab[JC] == brute, (delta, ab[JC], brute)
out["chain_equals_brute_force_J22"] = chain_ok


# ------------------------------------------------------------ 3. deeper, pruned
def chain_pruned(delta, J, eps=2e-11, cap=600_000):
    cur = {(0, abs(delta)): 1.0}
    acc = 0.0
    lost = 0.0
    curve = [0.0]
    for _ in range(J):
        nxt = defaultdict(float)
        for (d, c), m in cur.items():
            for p in (0, 1):
                nd, nc = step_state(d, c, p)
                if nd == 0 and nc == 0:
                    acc += m / 2
                else:
                    nxt[(nd, nc)] += m / 2
        if len(nxt) > cap:
            items = sorted(nxt.items(), key=lambda kv: -kv[1])
            lost += sum(v for _, v in items[cap:])
            nxt = dict(items[:cap])
        small = [k for k, v in nxt.items() if v < eps]
        for k in small:
            lost += nxt.pop(k)
        cur = nxt
        curve.append(acc)
    return np.array(curve), lost, cur


with hlib.Timer("pair chain, delta=1, 120 steps (pruned)"):
    curve1, lost1, live1 = chain_pruned(1, 120)
inc = np.diff(curve1)
# geometric tail of the increments, fitted on steps 40..90
jj = np.arange(40, 91)
good = inc[jj - 1] > 0
slope, icpt = np.polyfit(jj[good], np.log2(inc[jj - 1][good]), 1)
ratio = 2.0 ** slope
tail_from_90 = inc[89] * ratio / (1 - ratio)
out["delta1_deep"] = {
    "lower_bound_within_60": float(curve1[60]),
    "lower_bound_within_120": float(curve1[120]),
    "pruned_mass_total": float(lost1),
    "increment_ratio_per_step_fit_40_90": float(ratio),
    "extrapolated_limit": float(curve1[90] + tail_from_90),
    "live_mass_by_d_at_120": {},
}
by_d = defaultdict(float)
for (d, c), m in live1.items():
    by_d[d] += m
out["delta1_deep"]["live_mass_by_d_at_120"] = {str(k): float(v) for k, v in sorted(by_d.items())[:12]}

# limits for other deltas (pruned chain, 70 steps)
lim = {}
with hlib.Timer("pair chain limits for delta = 1..24 and powers of 3"):
    for delta in list(range(1, 25)) + [27, 81, 243, 729, 2187, 6561]:
        cv, lost, _ = chain_pruned(delta, 70, eps=1e-9, cap=150_000)
        lim[delta] = {"within_70": float(cv[70]), "within_40": float(cv[40]), "pruned": float(lost)}
out["limit_estimates"] = lim


# ------------------------------------------------------------ 4. real integers
@njit(cache=True, parallel=True)
def merge_times(ns, delta, maxsteps):
    """For each n: first step at which the two orbits hold the same value while both are still running
    (0 if they never do before reaching 1, -1 on overflow), and the two total stopping times."""
    k = ns.shape[0]
    tm = np.zeros(k, dtype=np.int32)
    tot = np.zeros(k, dtype=np.int32)
    tot2 = np.zeros(k, dtype=np.int32)
    for a in prange(k):
        x = ns[a]
        y = x + delta
        m = 0
        tx = 0
        ty = 0
        for i in range(1, maxsteps + 1):
            if x != 1:
                x = (3 * x + 1) >> 1 if x & 1 else x >> 1
                tx = i
            if y != 1:
                y = (3 * y + 1) >> 1 if y & 1 else y >> 1
                ty = i
            if m == 0 and x == y and tx == i and ty == i:
                m = i
            if x == 1 and y == 1:
                break
            if x > (1 << 61) or y > (1 << 61):
                m = -1
                break
        tm[a] = m
        tot[a] = tx
        tot2[a] = ty
    return tm, tot, tot2


rng = np.random.default_rng(11)
mc = {}
for bits in (24, 32, 40):
    ns = rng.integers(1 << (bits - 1), 1 << bits, size=2_000_000, dtype=np.int64)
    tm, tot, tot2 = merge_times(ns, 1, 2000)
    okm = tm >= 0
    early = float(((tm > 0) & (tm <= 60)).mean())
    same_total = float((tot == tot2)[okm].mean())
    not_early = okm & ~((tm > 0) & (tm <= 60))
    mc[bits] = {
        "share_merged_within_60_steps": early,
        "share_with_equal_total_stopping_time": same_total,
        "of_pairs_not_merged_by_60_share_merging_before_reaching_1": float((tm[not_early] > 60).mean()),
        "median_total_stopping_time": float(np.median(tot)),
        "overflow": int((tm < 0).sum()),
    }
    if bits == 40:
        tm40, tot40 = tm.copy(), tot.copy()
out["monte_carlo_delta1"] = mc

# ------------------------------------------------------------ 5. total stopping time vs delta
ns = rng.integers(1 << 39, 1 << 40, size=400_000, dtype=np.int64)
same = {}
for delta in [1, 2, 3, 4, 5, 6, 7, 8, 12, 16, 24, 32, 48, 64, 128, 256, 1024, 4096, 1 << 16, 1 << 20, 1 << 30]:
    tm, tot, tot2 = merge_times(ns, delta, 2000)
    okm = tm >= 0
    same[delta] = {"equal_total_stopping_time": float((tot == tot2)[okm].mean()),
                   "merged_within_60": float(((tm > 0) & (tm <= 60)).mean()),
                   "mean_abs_difference": float(np.abs(tot - tot2)[okm].mean())}
out["total_stopping_time_agreement_40bit"] = same
# baseline: two unrelated 40-bit integers
a = rng.integers(1 << 39, 1 << 40, size=400_000, dtype=np.int64)
_, ta, _ = merge_times(a, 1, 2000)
_, tb, _ = merge_times(ns, 1, 2000)
out["baseline_unrelated_pairs"] = {"equal_total_stopping_time": float((ta == tb).mean()),
                                   "mean_abs_difference": float(np.abs(ta - tb).mean())}

# ------------------------------------------------------------ figures
fig, axes = plt.subplots(1, 3, figsize=(13.4, 4.2))
ax = axes[0]
j = np.arange(1, J1 + 1)
ax.plot(j, dens1, color=hstyle.BLUE, marker="o", ms=3)
ax.plot(np.arange(1, 121), curve1[1:], color=hstyle.BLUE, lw=1.0)
ax.axhline(out["delta1_deep"]["extrapolated_limit"], color=hstyle.INK2, lw=0.8)
ax.text(60, out["delta1_deep"]["extrapolated_limit"] + 0.008,
        f"limit ≈ {out['delta1_deep']['extrapolated_limit']:.4f}", color=hstyle.INK2, fontsize=8.5)
ax.set_xlabel("steps j")
ax.set_ylabel("share of n with n, n+1 merged by step j")
ax.set_title("n and n+1: merging that ignores the size of n")
ax.set_ylim(0, 0.6)
ax = axes[1]
ds = list(range(1, 41))
ax.bar(ds, [dens[d][-1] for d in ds], color=hstyle.BLUE, width=0.62)
ax.set_xlabel("distance δ")
ax.set_ylabel("share of n with n, n+δ merged within 26 steps")
ax.set_title("Locality profile: merging against distance")
ax = axes[2]
dl = [1, 2, 4, 8, 16, 32, 64, 128, 256, 1024, 4096, 1 << 16, 1 << 20, 1 << 30]
ax.plot(range(len(dl)), [same[d]["equal_total_stopping_time"] for d in dl], color=hstyle.BLUE, marker="o")
ax.axhline(out["baseline_unrelated_pairs"]["equal_total_stopping_time"], color=hstyle.INK2, lw=0.8)
ax.text(6.5, out["baseline_unrelated_pairs"]["equal_total_stopping_time"] + 0.012,
        "two unrelated 40-bit integers", color=hstyle.INK2, fontsize=8.5)
ax.set_xticks(range(len(dl)))
ax.set_xticklabels([f"2^{int(np.log2(d))}" for d in dl], rotation=60)
ax.set_xlabel("distance δ (a power of two: n and n+δ share log2 δ parity steps)")
ax.set_ylabel("share with equal total stopping time")
ax.set_title("2-adic closeness does not give a shared future")
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h05_coalescence.png")

fig, ax = plt.subplots(figsize=(6.6, 4.0))
tsel = tm40[tm40 > 0]
ax.hist(tsel, bins=np.arange(0, 420, 4), color=hstyle.BLUE)
ax.set_yscale("log")
ax.set_xlabel("step at which the orbits of n and n+1 merge, both still running (40-bit n)")
ax.set_ylabel("count of 2,000,000 samples")
ax.set_title("When n and n+1 merge")
ax.axvline(float(np.median(tot40)), color=hstyle.INK2, lw=0.8)
ax.text(float(np.median(tot40)) + 4, 2e5, "median total\nstopping time", color=hstyle.INK2, fontsize=8.5)
fig.tight_layout()
hstyle.save(fig, hlib.RESULTS / "h05_merge_times.png")

hlib.save_json("h05_coalescence", out)
print("classes δ=1:", classes1[:20])
print("density δ=1:", [round(float(dens1[k - 1]), 5) for k in (3, 8, 16, 24, 32)])
print("chain check:", chain_ok)
print("deep:", {k: v for k, v in out["delta1_deep"].items() if k != "live_mass_by_d_at_120"})
print("live mass by d:", out["delta1_deep"]["live_mass_by_d_at_120"])
print("limits:", {d: round(v["within_70"], 4) for d, v in lim.items()})
print("by δ (J=26):", {d: round(v[-1], 4) for d, v in list(dens.items())[:16]})
print("MC:", mc)
print("same total:", {d: round(v["equal_total_stopping_time"], 4) for d, v in same.items()})
print("baseline:", out["baseline_unrelated_pairs"])
