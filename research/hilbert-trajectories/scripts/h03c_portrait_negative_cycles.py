"""H3c - Does the portrait bias of Q come from the negative cycles?

E_k = #{0 <= v < 2^k : T^k(v) even} - #{... odd} is positive for every k <= 34
(H3b).  The two lifts v and v - 2^k of a residue mod 2^k have opposite k-th
parity, so E_k = #{-2^k <= v < 0 : T^k(v) odd} - #{... even}: a statement
about negative integers.  Negative integers fall into the cycles through
-1 (odd), {-5, -7, -10} (2 odd of 3) and the 11-cycle through -17 (7 odd of
11).  This script splits the negative-side count into 'already in a cycle by
step k' and 'not yet'.

Output: results/h03c_portrait_negative_cycles.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402


@njit(parallel=True)
def neg_table(k):
    N = 1 << k
    val = np.empty(N, dtype=np.int64)
    for r in prange(N):
        x = np.int64(-(r + 1))            # v = -1 .. -2^k
        for _ in range(k):
            if x & 1:
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
        val[r] = x
    return val


E = {int(k): v["E"] for k, v in json.loads((hlib.RESULTS / "h03b_portrait_balance.json").read_text()).items()}
cyc5 = [-5, -7, -10]
cyc17 = [-17, -25, -37, -55, -82, -41, -61, -91, -136, -68, -34]
out = {}
for k in (8, 12, 16, 20, 22, 24, 26, 28):
    val = neg_table(k)
    odd = (val & 1) == 1
    total = int(odd.sum()) - int((~odd).sum())
    assert total == E[k], (k, total, E[k])
    at1 = val == -1
    in5 = np.isin(val, cyc5)
    in17 = np.isin(val, cyc17)
    e5 = int((in5 & odd).sum()) - int((in5 & ~odd).sum())
    e17 = int((in17 & odd).sum()) - int((in17 & ~odd).sum())
    absorbed = at1 | in5 | in17
    rest = int((odd & ~absorbed).sum()) - int((~odd & ~absorbed).sum())
    out[k] = {"E_k": E[k], "at_minus_1": int(at1.sum()), "in_minus5_cycle": int(in5.sum()),
              "minus5_cycle_odd_excess": e5, "in_minus17_cycle": int(in17.sum()),
              "minus17_cycle_odd_excess": e17, "excess_from_cycles": int(at1.sum()) + e5 + e17,
              "excess_from_integers_not_yet_in_a_cycle": rest,
              "one_sigma_fair_coin": 2 ** (k / 2),      # sd of (odd - even) for fair coins
              "absorbed_over_(4/3)^k": float(absorbed.sum() / (4 / 3) ** k)}
    print(k, out[k], flush=True)
# Where does the remainder sit?  (split suggested by the independent review)
CYC = set([-1] + cyc5 + cyc17)


def steps_to_cycle(x, cap=60):
    j = 0
    while x not in CYC and j < cap:
        x = x // 2 if x % 2 == 0 else (3 * x + 1) // 2
        j += 1
    return j if x in CYC else None


for k in (16, 20, 22):
    val = neg_table(k)
    vals, cnts = np.unique(val, return_counts=True)
    near = far = 0
    for t, c in zip(vals.tolist(), cnts.tolist()):
        if t in CYC:
            continue
        s = 1 if t % 2 else -1
        d_ = steps_to_cycle(t)
        if d_ is not None and d_ <= 6:
            near += s * c
        else:
            far += s * c
    out[k]["rest_within_6_steps_of_a_cycle"] = near
    out[k]["rest_further_out"] = far
    print(k, "rest split:", near, far, flush=True)
hlib.save_json("h03c_portrait_negative_cycles", out)
