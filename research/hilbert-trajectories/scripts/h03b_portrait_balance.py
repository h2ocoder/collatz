"""H3b - Portrait balance of the parity-vector map at deeper levels.

E_k = #{v < 2^k : T^k(v) even} - #{v < 2^k : T^k(v) odd}.
H3 found E_k > 0 at every level k <= 28.  This extends the exact count.
Output: results/h03b_portrait_balance.json
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402


@njit(cache=True, parallel=True)
def odd_count(k):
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


KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 34
res = {}
for k in range(1, KMAX + 1):
    t = time.time()
    c = int(odd_count(k))
    E = (1 << k) - 2 * c
    res[k] = {"odd": c, "E": E, "E_over_2^(k/2)": E / 2 ** (k / 2), "E_over_1.5^k": E / 1.5 ** k,
              "E_over_(4/3)^k": E / (4 / 3) ** k}
    print(k, E, round(E / 2 ** (k / 2), 3), round(E / 1.5 ** k, 4), f"{time.time() - t:.1f}s", flush=True)
    hlib.save_json("h03b_portrait_balance", res)
