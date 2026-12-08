"""H5c - The pair chain's prediction, tested on real integers of growing size.

Prediction (H5b): the share of pairs (n, n+1) not yet merged after j steps is
S(j), with S(j) ~ 11.3 / sqrt(j) for large j.  A B-bit integer lasts about
4.82 B Terras steps, so the share of B-bit n whose total stopping time differs
from that of n+1 should be about S(4.82 B).

This script measures that share directly for random B-bit integers,
B = 64 ... 2048, with Python big integers.

Output: results/h05c_integer_check.json, results/h05c_integer_check.png
"""
from __future__ import annotations

import json
import random
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

SIZES = [64, 128, 256, 512, 1024, 2048]
SAMPLES = {64: 20000, 128: 20000, 256: 12000, 512: 8000, 1024: 6000, 2048: 4000}


def work(args):
    bits, count, seed = args
    rnd = random.Random(seed)
    same = 0
    met_sync = 0
    steps_total = 0
    for _ in range(count):
        n = rnd.getrandbits(bits - 1) | (1 << (bits - 1))
        x, y = n, n + 1
        tx = ty = 0
        j = 0
        sync = False
        while x != 1 or y != 1:
            j += 1
            if x != 1:
                x = (3 * x + 1) >> 1 if x & 1 else x >> 1
                tx = j
            if y != 1:
                y = (3 * y + 1) >> 1 if y & 1 else y >> 1
                ty = j
            if x == y and tx == j and ty == j:
                sync = True          # both still running and equal: identical from here on
                break
        if sync:
            met_sync += 1
            same += 1
        elif tx == ty:
            same += 1
        steps_total += j
    return bits, count, same, met_sync, steps_total


if __name__ == "__main__":
    jobs = []
    for b in SIZES:
        per = SAMPLES[b] // 4
        jobs += [(b, per, 1000 * b + k) for k in range(4)]
    with hlib.Timer("integer check"):
        with Pool(4) as pool:
            res = pool.map(work, jobs)
    chain = json.loads((hlib.RESULTS / "h05b_pair_chain_tail_long.json").read_text())["survival_not_merged_by_step"]
    cj = np.array(sorted(int(k) for k in chain))
    cs = np.array([chain[str(k)] for k in cj])
    out = {}
    for b in SIZES:
        rows = [r for r in res if r[0] == b]
        n = sum(r[1] for r in rows)
        same = sum(r[2] for r in rows)
        j_eff = 4.8187 * b                       # 1 / (1 - log2(3)/2) Terras steps per bit
        pred = float(np.exp(np.interp(np.log(j_eff), np.log(cj), np.log(cs))))
        p = same / n
        out[b] = {"samples": n, "share_equal_total_stopping_time": p,
                  "standard_error": float(np.sqrt(p * (1 - p) / n)),
                  "share_different": 1 - p,
                  "chain_prediction_for_share_different": pred,
                  "asymptote_11.3/sqrt(4.82B)": 11.3 / np.sqrt(j_eff)}
        print(b, out[b], flush=True)
    hlib.save_json("h05c_integer_check", out)

    hstyle.apply()
    fig, ax = plt.subplots(figsize=(6.6, 4.1))
    bs = np.array(SIZES, dtype=float)
    ax.plot(cj / 4.8187, cs, color=hstyle.INK2, lw=1.0, label="pair chain at 4.82 × bits steps")
    ax.errorbar(bs, [out[b]["share_different"] for b in SIZES],
                yerr=[2 * out[b]["standard_error"] for b in SIZES], fmt="o", color=hstyle.BLUE, ms=5,
                label="random integers: n and n+1 differ")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(40, 4000)
    ax.set_ylim(0.08, 0.6)
    ax.set_xlabel("size of n in bits")
    ax.set_ylabel("share with different total stopping times")
    ax.set_title("Bigger integers agree with their neighbour more often")
    ax.legend(loc="lower left")
    fig.tight_layout()
    hstyle.save(fig, hlib.RESULTS / "h05c_integer_check.png")
