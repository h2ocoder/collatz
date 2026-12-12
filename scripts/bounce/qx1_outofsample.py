"""Out-of-sample test of the Crandall-Lagarias / tongue heuristic for NONTRIVIAL qx+1 cycles.

Scan odd q <= QMAX and every (s, sign) cell with 2 <= s <= SMAX; the heuristic expected number
of cycles in the cell is  lambda = L(k, s) / |2^k - q^s|  with k = ceil(s log2 q) (positive) or
floor (negative) and L the number of primitive necklaces (Lyndon words).  Cells with lambda >= LAM_MIN
are "predicted"; for every q carrying a predicted cell we run the exact min-element census of cycles
with min|n| <= M (numpy, as in qx1_bigwindow.py) and compare.  For calibration we also run the census
on a control sample of q with max cell lambda < LAM_CTRL.

Also prints the s = 2 cells with smallest |2^k - q^2|: these are generalised Ramanujan-Nagell
coincidences q^2 + D = 2^k (D = 7 gives q = 1, 3, 5, 11, 181), the exact arithmetic behind the
"period-2 tongue".

Output: qx1_outofsample.json

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_outofsample.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
QMAX = 2001
SMAX = 40
LAM_MIN = 0.3
LAM_CTRL = 0.02
M = 10**6
VALUE_CAP = 10**13          # q * cap must stay below 2^63 for q <= 2001
STEP_CAP = 20000
RNG = np.random.default_rng(7)


def mobius(n: int) -> int:
    if n == 1:
        return 1
    result, m, p = 1, n, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            result = -result
        p += 1
    if m > 1:
        result = -result
    return result


def lyndon(k: int, s: int) -> int:
    g = math.gcd(k, s)
    return sum(mobius(d) * math.comb(k // d, s // d) for d in range(1, g + 1) if g % d == 0) // k


def cells(q: int, smax: int = SMAX) -> list[dict]:
    x = math.log2(q)
    out = []
    for s in range(2, smax + 1):
        k0 = math.floor(s * x)
        for sign, k in ((1, k0 + 1), (-1, k0)):
            D = abs(2 ** k - q ** s)
            L = lyndon(k, s)
            lam = math.exp(math.log(L) - math.log(D)) if L > 0 else 0.0
            E = abs(k - s * x)
            out.append({"s": s, "k": k, "sign": sign, "D": D, "L": L, "lam": lam,
                        "H": s / (q * math.log(2) * E) if E > 0 else float("inf")})
    return out


def census(q: int, sign: int) -> list[int]:
    starts = np.arange(1, M + 1, 2, dtype=np.int64) * sign
    cur = starts.copy()
    alive = np.ones(len(starts), dtype=bool)
    is_cycle = np.zeros(len(starts), dtype=bool)
    idx = np.arange(len(starts))
    steps = 0
    while alive.any() and steps < STEP_CAP:
        a = idx[alive]
        n = cur[a]
        nxt = np.where((n & 1) != 0, (q * n + 1) // 2, n // 2)
        cur[a] = nxt
        s0 = starts[a]
        absn = np.abs(nxt)
        done = (absn < np.abs(s0)) | (nxt == s0) | (absn > VALUE_CAP)
        is_cycle[a[nxt == s0]] = True
        alive[a[done]] = False
        steps += 1
    return [int(v) for v in starts[is_cycle]]


def cycle_record(q: int, m: int) -> dict:
    cyc, n = [m], m
    while True:
        n = n // 2 if n % 2 == 0 else (q * n + 1) // 2
        if n == m:
            break
        cyc.append(n)
    odd = [v for v in cyc if v % 2]
    return {"min": m, "s": len(odd), "k": len(cyc), "max_abs": max(abs(v) for v in cyc),
            "elements": cyc if len(cyc) <= 40 else cyc[:40]}


def main() -> None:
    t0 = time.time()
    allq = list(range(3, QMAX + 1, 2))
    best = {}
    for q in allq:
        cs = cells(q)
        best[q] = max(cs, key=lambda c: c["lam"])
    predicted = [q for q in allq if best[q]["lam"] >= LAM_MIN]
    print(f"odd q <= {QMAX}, cells 2 <= s <= {SMAX}: q with a cell lambda >= {LAM_MIN}: {predicted}")
    for q in predicted:
        b = best[q]
        print(f"  q={q:5d}: s={b['s']} sign={b['sign']:+d} k={b['k']} D={b['D']} L={b['L']} lambda={b['lam']:.3f} "
              f"H<{b['H']:.1f}  sum lambda(s>=2) = {sum(c['lam'] for c in cells(q)):.3f}")
    # Ramanujan-Nagell view of s = 2
    print("\ns = 2 cells with |2^k - q^2| <= 100 (q <= QMAX):")
    for q in allq:
        for c in cells(q, 2):
            if c["D"] <= 100:
                print(f"  q={q:5d} sign={c['sign']:+d} k={c['k']} 2^k - q^2 = {c['sign']*c['D']:+d}  L={c['L']} lambda={c['lam']:.3f}")
    # control sample
    pool = [q for q in allq if best[q]["lam"] < LAM_CTRL and q > 61]
    control = sorted(RNG.choice(pool, size=min(12, len(pool)), replace=False).tolist())
    print(f"\ncontrol q (max cell lambda < {LAM_CTRL}): {control}")

    results = []
    for group, qlist in (("predicted", predicted), ("control", control)):
        for q in qlist:
            t1 = time.time()
            recs = []
            for sign in (1, -1):
                for m in census(q, sign):
                    recs.append(cycle_record(q, m))
            nontriv = [r for r in recs if r["s"] >= 2]
            lam_nt = sum(c["lam"] for c in cells(q))
            results.append({"q": q, "group": group, "lambda_nt": lam_nt, "best_cell": best[q],
                            "cycles": recs, "n_nontrivial": len(nontriv)})
            print(f"[{group}] q={q:5d}: lambda_nt={lam_nt:.3f} best cell (s={best[q]['s']}, {best[q]['sign']:+d}) "
                  f"lambda={best[q]['lam']:.3f}; census min|n|<={M}: {len(recs)} cycles, nontrivial {len(nontriv)}: "
                  f"{[(r['min'], r['s'], r['k']) for r in nontriv]}  [{time.time()-t1:.1f}s]", flush=True)
    json.dump({"QMAX": QMAX, "SMAX": SMAX, "LAM_MIN": LAM_MIN, "M": M, "results": results},
              open(HERE / "qx1_outofsample.json", "w", encoding="utf-8"), indent=1)
    print(f"\nwrote {HERE / 'qx1_outofsample.json'}  total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
