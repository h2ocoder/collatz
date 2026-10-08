"""Complete census of qx+1 cycles with min |n| <= 10^7 for odd q = 3 .. 61 (both signs).

Uses the min-element trick: an odd m is the minimum-|n| element of a cycle iff the T_q orbit of m
returns to m without visiting any value of smaller absolute value.  (The minimum of any cycle is
odd, since an even element's half would be smaller.)  So every odd m with |m| <= M is iterated
until |T^j(m)| < |m| (not a cycle minimum), T^j(m) == m (cycle), or |T^j(m)| > VALUE_CAP (divergent).
This is vectorised with numpy int64 (safe: q * VALUE_CAP < 2^63).

Result: the exact list of cycles with min|n| <= M for each q, and the number of odd starts whose
orbit exceeds VALUE_CAP (a proxy for divergence from the cycle-minimum perspective).

Output: qx1_bigwindow.json

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_bigwindow.py
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
M = 10**7
VALUE_CAP = 10**14
STEP_CAP = 20000
QS = list(range(3, 62, 2))


def census(q: int, sign: int) -> tuple[list[int], int, int]:
    """Return (cycle minima, n_exceeded_cap, n_hit_step_cap) for odd starts of the given sign."""
    starts = np.arange(1, M + 1, 2, dtype=np.int64) * sign
    cur = starts.copy()
    alive = np.ones(len(starts), dtype=bool)
    is_cycle = np.zeros(len(starts), dtype=bool)
    exceeded = np.zeros(len(starts), dtype=bool)
    idx = np.arange(len(starts))
    steps = 0
    while alive.any() and steps < STEP_CAP:
        a = idx[alive]
        n = cur[a]
        odd = (n & 1) != 0
        nxt = np.where(odd, (q * n + 1) // 2, n // 2)   # floor division; exact for even n
        # for negative odd n, (q n + 1) is even, so // 2 is exact as well
        cur[a] = nxt
        s0 = starts[a]
        absn = np.abs(nxt)
        done_small = absn < np.abs(s0)
        done_cycle = nxt == s0
        done_big = absn > VALUE_CAP
        is_cycle[a[done_cycle]] = True
        exceeded[a[done_big]] = True
        alive[a[done_small | done_cycle | done_big]] = False
        steps += 1
    n_stepcap = int(alive.sum())
    return [int(x) for x in starts[is_cycle]], int(exceeded.sum()), n_stepcap


def cycle_record(q: int, m: int) -> dict:
    cyc = [m]
    n = m
    while True:
        n = n // 2 if n % 2 == 0 else (q * n + 1) // 2
        if n == m:
            break
        cyc.append(n)
    odd = [x for x in cyc if x % 2]
    return {"elements": cyc, "s": len(odd), "k": len(cyc), "min_abs": abs(m),
            "max_abs": max(abs(x) for x in cyc), "sign": 1 if m > 0 else -1}


def main() -> None:
    out = {"M": M, "value_cap": VALUE_CAP, "step_cap": STEP_CAP, "results": []}
    t0 = time.time()
    for q in QS:
        t1 = time.time()
        rec = {"q": q, "cycles": [], "exceeded_cap": {}, "step_cap_hits": {}}
        for sign in (1, -1):
            minima, n_exc, n_stepcap = census(q, sign)
            rec["exceeded_cap"][str(sign)] = n_exc
            rec["step_cap_hits"][str(sign)] = n_stepcap
            for m in minima:
                rec["cycles"].append(cycle_record(q, m))
        rec["cycles"].sort(key=lambda c: (c["sign"] < 0, c["min_abs"]))
        rec["n_cycles"] = len(rec["cycles"])
        out["results"].append(rec)
        mins = [(c["sign"] * c["min_abs"], c["s"], c["k"]) for c in rec["cycles"]]
        print(f"q={q:2d}: {rec['n_cycles']} cycles  (min, s, k) = {mins}  "
              f"cap-exceeded +{rec['exceeded_cap']['1']} -{rec['exceeded_cap']['-1']}  "
              f"stepcap {rec['step_cap_hits']}  [{time.time()-t1:.1f}s]", flush=True)
    with open(HERE / "qx1_bigwindow.json", "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"wrote {HERE / 'qx1_bigwindow.json'}  total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
