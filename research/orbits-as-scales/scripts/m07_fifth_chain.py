"""M7 - The fifth is a pair chain.

M3 found that m and 3m have the same total stopping time for a large share of m,
and that the share grows slowly with the size of m.  This script explains the
number.  The pair chain of the Hilbert thread (research/hilbert-trajectories,
"Coalescence and the Pair Chain") describes two orbits x, y by the state (d, c)
with  y = 3^d x + c.  Neighbours (n, n+1) start at (0, 1).  The pair (m, 3^a m)
starts at (a, 0), and follows the same four rules:

    c even, x even :  (d, c/2)
    c even, x odd  :  (d, (3c + 1 - 3^d)/2)
    c odd,  x even :  (d + 1, (3c + 1)/2)
    c odd,  x odd  :  (d - 1, (c - 3^(d-1))/2)     [d = 0: (1, (1 - 3c)/2), roles swapped]

The parity of x is a fair coin at every step (Terras), so the share of m whose
orbit has fallen into step with that of 3^a m within j steps is an absorption
probability of this chain.  No parameter is fitted anywhere below.

  A. Exact: first-merge counts over all parity words up to 30 steps, starts (a, 0), a = 1, 2, 3,
     and the neighbour start (0, 1) as a check against the Hilbert thread.
  B. The chain simulated with exact integer states: survival curves S_a(j), a = 1 ... 7.
  C. Real integers of 64 to 16384 bits: the share with sigma(3m) != sigma(m), against S_1(4.82 B).
     The chain of fifths at 64 bits (ratios 3, 9, ..., 2187) against S_a(308).
  D. The tail: S_1(j) sqrt(j) and the local exponent.

Output: results/m07_fifth_chain.json, results/m07_fifth_chain.png
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mlib  # noqa: E402
from mlib import MU  # noqa: E402

hstyle = mlib.hstyle
plt = hstyle.plt

HIL = mlib.ROOT.parent / "hilbert-trajectories" / "results"
I_EXACT = 30
GRID = [2, 3, 4, 6, 8, 12, 16, 20, 26, 32, 45, 60, 85, 116, 154, 231, 308, 463, 617, 925, 1234, 1850, 2467,
        3700, 4934, 7400, 9869, 14800, 19737, 29600, 39475, 59200, 78950]
SIZES = [64, 128, 256, 512, 1024, 2048, 4096, 8192, 16384]
SAMPLES = {64: 24000, 128: 20000, 256: 12000, 512: 8000, 1024: 6000, 2048: 4000, 4096: 3000, 8192: 2000, 16384: 1200}
JMAX1 = 78950                 # 16384 bits
WALK1 = 6000                  # per process, start (1, 0)
JMAXA = 2467                  # 512 bits
WALKA = 5000                  # per process, starts (a, 0), a = 2 ... 7


# ------------------------------------------------------------------ A exact enumeration
@njit(cache=True)
def first_merge_counts(d0, c0, depth_max):
    """Number of parity words of length i (i = 0..depth_max) whose pair chain, started at
    (d0, c0), is absorbed at (0, 0) for the first time at step i."""
    pow3 = np.ones(depth_max + d0 + 4, dtype=np.int64)
    for i in range(1, pow3.size):
        pow3[i] = 3 * pow3[i - 1]
    first = np.zeros(depth_max + 1, dtype=np.int64)
    sd = np.zeros(depth_max + 1, dtype=np.int64)
    sc = np.zeros(depth_max + 1, dtype=np.int64)
    sp = np.zeros(depth_max + 1, dtype=np.int64)
    sd[0] = d0
    sc[0] = c0
    depth = 0
    while depth >= 0:
        if depth == depth_max or sp[depth] == 2:
            depth -= 1
            continue
        p = sp[depth]
        sp[depth] += 1
        d = sd[depth]
        c = sc[depth]
        if c & 1 == 0:
            if p == 0:
                c >>= 1
            else:
                c = (3 * c + 1 - pow3[d]) >> 1
        else:
            if p == 0:
                d += 1
                c = (3 * c + 1) >> 1
            elif d == 0:
                d = 1
                c = (1 - 3 * c) >> 1
            else:
                d -= 1
                c = (c - pow3[d]) >> 1
        if d == 0:
            if c == 0:
                first[depth + 1] += 1
                continue
            if c < 0:
                c = -c
        depth += 1
        sd[depth] = d
        sc[depth] = c
        sp[depth] = 0
    return first


def brute_first_merge(mult, depth_max):
    """The same counts from integers: the residues m mod 2^i for which T^i(m) = T^i(mult m) for the
    whole class, first at step i.  Representatives carry 80 random high bits, so equality cannot be
    an accident of small numbers."""
    rnd = random.Random(7)
    first = [0] * (depth_max + 1)
    alive = [0]
    for i in range(1, depth_max + 1):
        nxt = []
        for r in alive:
            for r2 in (r, r + (1 << (i - 1))):
                m = r2 + (rnd.getrandbits(80) << i)
                x, y = m, mult * m
                for _ in range(i):
                    x = (3 * x + 1) >> 1 if x & 1 else x >> 1
                    y = (3 * y + 1) >> 1 if y & 1 else y >> 1
                if x == y:
                    first[i] += 1
                else:
                    nxt.append(r2)
        alive = nxt
    return first


# ------------------------------------------------------------------ B the chain, simulated
def chain_times(args):
    a, walkers, jmax, seed = args
    rnd = random.Random(seed)
    pow3 = [1]
    times = np.full(walkers, -1, dtype=np.int64)
    for w in range(walkers):
        d, c = a, 0
        bits = 0
        nb = 0
        for j in range(1, jmax + 1):
            if nb == 0:
                bits = rnd.getrandbits(60)
                nb = 60
            p = bits & 1
            bits >>= 1
            nb -= 1
            if c & 1 == 0:
                if p == 0:
                    c >>= 1
                else:
                    while d >= len(pow3):
                        pow3.append(3 * pow3[-1])
                    c = (3 * c + 1 - pow3[d]) >> 1
            else:
                if p == 0:
                    d += 1
                    c = (3 * c + 1) >> 1
                elif d == 0:
                    d = 1
                    c = (1 - 3 * c) >> 1
                else:
                    d -= 1
                    while d >= len(pow3):
                        pow3.append(3 * pow3[-1])
                    c = (c - pow3[d]) >> 1
            if d == 0:
                if c == 0:
                    times[w] = j
                    break
                if c < 0:
                    c = -c
    return a, times


def survival(times, grid):
    n = times.size
    out = {}
    for j in grid:
        s = float(((times < 0) | (times > j)).mean())
        out[j] = (s, math.sqrt(max(s * (1 - s), 1e-12) / n))
    return out


# ------------------------------------------------------------------ C real integers
def integer_pairs(args):
    bits, mult, count, seed = args
    rnd = random.Random(seed)
    same = 0
    early = 0
    for _ in range(count):
        m = rnd.getrandbits(bits - 1) | (1 << (bits - 1))
        x, y = m, mult * m
        j = 0
        while x != 1 and y != 1:
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
            y = (3 * y + 1) >> 1 if y & 1 else y >> 1
            j += 1
            if x == y:                    # same value at the same step: identical from here on
                same += 1
                if j <= 60:
                    early += 1
                break
    return bits, mult, count, same, early


if __name__ == "__main__":
    J = {}
    t0 = time.time()

    # ---- A
    ref = [0, 0, 1, 1, 2, 2, 3, 4, 6, 11, 19, 34, 60, 106, 190, 341, 623, 1148, 2124, 3963, 7451, 14072,
           26699, 50913, 97379, 186769, 359164, 692079, 1336125, 2583668]           # Hilbert thread, i = 1..30
    f0 = first_merge_counts(0, 1, I_EXACT)
    assert f0[1:].tolist() == ref, "neighbour start does not reproduce the Hilbert thread's counts"
    exact = {}
    for a in (1, 2, 3):
        f = first_merge_counts(a, 0, I_EXACT)
        dens = np.cumsum(f / 2.0 ** np.arange(I_EXACT + 1))
        exact[a] = {"first_merge_counts_i=1..%d" % I_EXACT: f[1:].tolist(),
                    "share_merged_within_i_steps": {str(i): float(dens[i]) for i in (2, 3, 4, 6, 8, 12, 16, 20, 26, 30)}}
        print(f"start ({a}, 0): first-merge counts {f[1:17].tolist()} ...  merged within 8/16/30 steps: "
              f"{dens[8]:.4f} {dens[16]:.4f} {dens[30]:.4f}")
    bf = brute_first_merge(3, 16)
    f1 = first_merge_counts(1, 0, 16)
    assert bf[1:] == f1[1:].tolist(), (bf, f1.tolist())
    bf9 = brute_first_merge(9, 14)
    assert bf9[1:] == first_merge_counts(2, 0, 14)[1:].tolist()
    print("chain = integers: first-merge counts of (m, 3m) to 16 steps and of (m, 9m) to 14 steps agree exactly")
    J["exact"] = exact
    J["exact_checks"] = {"neighbour_start_reproduces_hilbert_thread_to_step": I_EXACT,
                         "brute_force_3m_to_step": 16, "brute_force_9m_to_step": 14}
    # the route to neighbours: m = 3 mod 4  ->  T^2(m) = T^2(3m) + 1
    for t in range(200):
        m = 4 * t + 3
        x, y = m, 3 * m
        for _ in range(2):
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
            y = (3 * y + 1) >> 1 if y & 1 else y >> 1
        assert x == y + 1 == 9 * t + 8
    print(f"   [A done, {time.time() - t0:.0f} s]", flush=True)

    # ---- B
    jobs = [(1, WALK1, JMAX1, 11 + k) for k in range(4)]
    for a in range(2, 8):
        jobs += [(a, WALKA, JMAXA, 100 * a + k) for k in range(4)]
    with Pool(4) as pool:
        res = pool.map(chain_times, jobs, chunksize=1)
    surv = {}
    for a in range(1, 8):
        tms = np.concatenate([r[1] for r in res if r[0] == a])
        surv[a] = survival(tms, [j for j in GRID if j <= (JMAX1 if a == 1 else JMAXA)])
        surv[a]["n"] = int(tms.size)
    for a in (1, 2, 3):                       # the simulation reproduces the exact values
        f = first_merge_counts(a, 0, I_EXACT)
        dens = np.cumsum(f / 2.0 ** np.arange(I_EXACT + 1))
        for i in (8, 16, 26):
            s, se = surv[a][i]
            assert abs((1 - dens[i]) - s) < 5 * se + 1e-9, (a, i, 1 - dens[i], s, se)
    J["chain_survival"] = {str(a): {"walkers": surv[a]["n"],
                                    "not_merged_by_step": {str(j): surv[a][j][0] for j in surv[a] if j != "n"},
                                    "standard_error": {str(j): surv[a][j][1] for j in surv[a] if j != "n"}}
                           for a in surv}
    print("chain, start (1,0): not merged by step:",
          {j: round(surv[1][j][0], 4) for j in (8, 32, 116, 308, 617, 2467, 9869, 19737, 39475, 78950)})
    print(f"   [B done, {time.time() - t0:.0f} s]", flush=True)

    def chain_at(a, j):
        js = np.array(sorted(k for k in surv[a] if k != "n"), dtype=float)
        ss = np.array([surv[a][int(k)][0] for k in js])
        return float(np.exp(np.interp(math.log(j), np.log(js), np.log(ss))))

    # ---- C
    jobs = []
    for b in SIZES:
        per = SAMPLES[b] // 4
        jobs += [(b, 3, per, 1000 * b + k) for k in range(4)]
    for a in range(2, 8):
        jobs += [(64, 3 ** a, 5000, 77 * a + k) for k in range(4)]
    for b in (256, 512):
        for a in (2, 3):
            jobs += [(b, 3 ** a, 1500, 13 * b + 5 * a + k) for k in range(4)]
    jobs.sort(key=lambda t: -t[0])
    with Pool(4) as pool:
        res = pool.map(integer_pairs, jobs, chunksize=1)
    rows = []
    for b, mult in sorted({(r[0], r[1]) for r in res}):
        rr = [r for r in res if r[0] == b and r[1] == mult]
        n = sum(r[2] for r in rr)
        same = sum(r[3] for r in rr)
        early = sum(r[4] for r in rr)
        a = round(math.log(mult, 3))
        p = 1 - same / n
        rows.append({"bits": b, "ratio": mult, "fifths": a, "samples": n, "share_different": p,
                     "standard_error": math.sqrt(p * (1 - p) / n), "share_merged_within_60_steps": early / n,
                     "chain_at_4.82_bits": chain_at(a, MU * b), "chain_within_60_steps": 1 - chain_at(a, 60)})
    J["integers"] = rows
    print("real integers, share with sigma(3^a m) != sigma(m), against the chain at 4.82 x bits steps:")
    for r in rows:
        z = (r["share_different"] - r["chain_at_4.82_bits"]) / r["standard_error"]
        print(f"   {r['bits']:6d} bits  ratio 3^{r['fifths']}  n={r['samples']:6d}  measured {r['share_different']:.4f} "
              f"+- {r['standard_error']:.4f}   chain {r['chain_at_4.82_bits']:.4f}   ({z:+.1f} se)   "
              f"merged within 60 steps {r['share_merged_within_60_steps']:.4f} (chain {r['chain_within_60_steps']:.4f})")
    fifth = [r for r in rows if r["fifths"] == 1]
    J["max_abs_gap_fifth"] = max(abs(r["share_different"] - r["chain_at_4.82_bits"]) for r in fifth)
    print(f"   [C done, {time.time() - t0:.0f} s]", flush=True)

    # ---- D the tail
    js = np.array([j for j in GRID if j >= 116], dtype=float)
    ss = np.array([surv[1][int(j)][0] for j in js])
    tail = {"S_sqrt_j": {str(int(j)): float(s * math.sqrt(j)) for j, s in zip(js, ss)}}
    fits = {}
    for lo, hi in ((116, 2467), (2467, 19737), (9869, 78950), (19737, 78950)):
        sel = (js >= lo) & (js <= hi)
        slope = float(np.polyfit(np.log(js[sel]), np.log(ss[sel]), 1)[0])
        fits[f"{lo}-{hi}"] = {"bits": [round(lo / MU), round(hi / MU)], "exponent": slope}
    tail["local_exponents"] = fits
    tail["constant_S_sqrt_j_at_largest_steps"] = float(np.mean([s * math.sqrt(j) for j, s in zip(js, ss) if j >= 29600]))
    try:
        nb = json.loads((HIL / "h05b_pair_chain_tail_long.json").read_text())["survival_not_merged_by_step"]
        tail["neighbour_chain_S_sqrt_j"] = {k: v * math.sqrt(int(k)) for k, v in nb.items() if int(k) >= 1000}
        nbc = json.loads((HIL / "h05c_integer_check.json").read_text())
    except FileNotFoundError:
        nb, nbc = None, None
    J["tail"] = tail
    print("tail of the fifth's chain: S sqrt(j) =", {k: round(v, 2) for k, v in tail["S_sqrt_j"].items()})
    print("   local exponents:", {k: round(v["exponent"], 3) for k, v in fits.items()},
          " constant:", round(tail["constant_S_sqrt_j_at_largest_steps"], 2))
    J["seconds"] = time.time() - t0
    mlib.save_json("m07_fifth_chain", J)

    # ------------------------------------------------------------------ figure
    hstyle.apply()
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))

    ax = axes[0]
    jj = np.array([j for j in GRID if j >= 60], dtype=float)
    ax.plot(jj / MU, [surv[1][int(j)][0] for j in jj], "-", color=hstyle.INK2, lw=1.2,
            label="pair chain started at (1, 0), at 4.82 × bits steps")
    c1 = tail["constant_S_sqrt_j_at_largest_steps"]
    bb = np.array([1500.0, 30000.0])
    ax.plot(bb, c1 / np.sqrt(MU * bb), "--", color=hstyle.INK2, lw=0.9, label=f"{c1:.1f} / √steps")
    ax.errorbar([r["bits"] for r in fifth], [r["share_different"] for r in fifth],
                yerr=[2 * r["standard_error"] for r in fifth], fmt="o", color=hstyle.CAT[0], ms=5,
                label="random integers: m and 3m arrive at different times")
    if nbc:
        ax.plot([int(b) for b in nbc], [nbc[b]["share_different"] for b in nbc], "s", color=hstyle.CAT[1], ms=4,
                label="n and n+1, from the Hilbert thread")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(20, 30000)
    ax.set_ylim(0.04, 0.8)
    ax.set_yticks([0.05, 0.1, 0.2, 0.4, 0.6])
    ax.set_yticklabels(["0.05", "0.1", "0.2", "0.4", "0.6"])
    ax.minorticks_off()
    ax.set_xticks([32, 128, 512, 2048, 8192])
    ax.set_xticklabels(["32", "128", "512", "2048", "8192"])
    ax.set_xlabel("size of m in bits")
    ax.set_ylabel("share with different total stopping times")
    ax.set_title("The fifth, predicted with nothing fitted")
    ax.legend(loc="lower left", fontsize=8)

    ax = axes[1]
    six = sorted([r for r in rows if r["bits"] == 64], key=lambda r: r["fifths"])
    xs = np.arange(len(six))
    ax.bar(xs - 0.2, [1 - r["share_different"] for r in six], width=0.38, color=hstyle.CAT[0], label="64-bit integers")
    ax.bar(xs + 0.2, [1 - r["chain_at_4.82_bits"] for r in six], width=0.38, color=hstyle.INK2,
           label="pair chain started at (a, 0)")
    ax.set_xticks(xs)
    ax.set_xticklabels([str(r["ratio"]) for r in six])
    ax.set_xlabel("ratio of the two numbers (powers of 3)")
    ax.set_ylabel("share with equal total stopping time")
    ax.set_title("The whole chain of fifths, from one Markov chain")
    ax.legend(loc="upper right", fontsize=8)

    ax = axes[2]
    ax.plot(js / MU, ss * np.sqrt(js), "o-", color=hstyle.CAT[0], ms=4, lw=1.2, label="the fifth: start (1, 0)")
    if nb:
        nj = np.array(sorted(int(k) for k in nb if int(k) >= 116), dtype=float)
        ax.plot(nj / MU, [nb[str(int(k))] * math.sqrt(k) for k in nj], "s-", color=hstyle.CAT[1], ms=4, lw=1.0,
                label="neighbours: start (0, 1)")
    ax.set_xscale("log")
    ax.set_xlabel("size in bits (steps / 4.82)")
    ax.set_ylabel("unmerged share × √steps")
    ax.set_title("A square-root law only for very large numbers")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    hstyle.save(fig, mlib.RESULTS / "m07_fifth_chain.png")
    print(f"total {time.time() - t0:.0f} s")
