"""Enumerate cycles of the integer qx+1 maps for odd q = 3 .. 61.

Two forms of the map are run and cross-checked:

  T form        T_q(n) = n/2 (n even),  (q n + 1)/2 (n odd)       one halving per step
  accelerated   A_q(n) = (q n + 1) / 2^{v_2(q n + 1)} on odd n     all 2s divided at once
                (even starts are first reduced to their odd part)

Every start with 1 <= |n| <= WINDOW (both signs) is iterated until it (a) revisits a value
(a cycle), (b) reaches a value whose fate is already memoised, (c) exceeds VALUE_CAP in
absolute value, or (d) exceeds STEP_CAP steps.  (c) and (d) are recorded as "divergent".

Cycles are stored canonically (rotated to start at their minimum element), with
  s  = number of odd elements (= odd steps per period),
  k  = number of halvings per period (= period length in T form; sum of v_2(q n + 1) in A form),
  min|n|, max|n|, sign, and the number of window starts that reach the cycle (basin).

Because every cycle whose minimum element lies inside the window is reached from that element,
"cycles with min|n| <= M" for M <= WINDOW is a complete, window-independent enumeration
(up to the divergence cap).  Cycles with min|n| > WINDOW that happen to be reached from
below are reported separately ("extra").

Output: qx1_cycles.json (per-q summary and per-cycle records) in the same directory.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_cycles.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
WINDOW = 20000
VALUE_CAP = 10**14
STEP_CAP = 10**4
MEMO_MAX = 10**7          # memoise fates of values with |n| <= MEMO_MAX
QS = list(range(3, 62, 2))

DIVERGENT = -1            # fate code for divergence; cycles get ids >= 0


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def t_step(n: int, q: int) -> int:
    return n // 2 if n % 2 == 0 else (q * n + 1) // 2


def a_step(n: int, q: int) -> int:
    m = q * n + 1
    return m >> v2(m)


def canonical(cycle: list[int]) -> tuple[int, ...]:
    i = cycle.index(min(cycle))
    return tuple(cycle[i:] + cycle[:i])


def enumerate_cycles(q: int, form: str) -> dict:
    step = t_step if form == "T" else a_step
    memo: dict[int, int] = {}          # value -> fate (cycle id or DIVERGENT)
    cycles: list[dict] = []
    cycle_index: dict[tuple[int, ...], int] = {}
    n_div = 0
    n_starts = 0
    for n0 in list(range(1, WINDOW + 1)) + list(range(-1, -WINDOW - 1, -1)):
        n = n0
        if form == "A" and n % 2 == 0:
            n >>= v2(n)
        n_starts += 1
        path: list[int] = []
        seen: dict[int, int] = {}
        fate = None
        steps = 0
        while True:
            if n in memo:
                fate = memo[n]
                break
            if n in seen:
                cyc = path[seen[n]:]
                key = canonical(cyc)
                if key not in cycle_index:
                    cycle_index[key] = len(cycles)
                    odd = [x for x in key if x % 2]
                    if form == "T":
                        k = len(key)
                    else:
                        k = sum(v2(q * x + 1) for x in key)
                    cycles.append({
                        "elements": list(key),
                        "s": len(odd),
                        "k": k,
                        "period": len(key),
                        "min_abs": min(abs(x) for x in key),
                        "max_abs": max(abs(x) for x in key),
                        "sign": 1 if key[0] > 0 else -1,
                        "basin": 0,
                    })
                fate = cycle_index[key]
                break
            if abs(n) > VALUE_CAP or steps > STEP_CAP:
                fate = DIVERGENT
                break
            seen[n] = len(path)
            path.append(n)
            n = step(n, q)
            steps += 1
        for x in path:
            if abs(x) <= MEMO_MAX:
                memo[x] = fate
        if fate == DIVERGENT:
            n_div += 1
        else:
            cycles[fate]["basin"] += 1
    cycles.sort(key=lambda c: (c["sign"] < 0, c["min_abs"]))
    return {
        "q": q,
        "form": form,
        "n_starts": n_starts,
        "n_divergent": n_div,
        "div_fraction": n_div / n_starts,
        "cycles": cycles,
    }


def summarise(res: dict) -> dict:
    cyc = res["cycles"]
    def count(pred):
        return sum(1 for c in cyc if pred(c))
    return {
        "q": res["q"],
        "form": res["form"],
        "div_fraction": round(res["div_fraction"], 5),
        "n_cycles_all": len(cyc),
        "n_pos_all": count(lambda c: c["sign"] > 0),
        "n_neg_all": count(lambda c: c["sign"] < 0),
        "n_cycles_min_le_1000": count(lambda c: c["min_abs"] <= 1000),
        "n_cycles_min_le_window": count(lambda c: c["min_abs"] <= WINDOW),
        "n_extra_above_window": count(lambda c: c["min_abs"] > WINDOW),
        "n_nontrivial_min_le_window": count(lambda c: c["min_abs"] <= WINDOW and c["s"] > 1),
        "sk_pairs": sorted({(c["s"], c["k"]) for c in cyc}),
    }


def main() -> None:
    out = {"window": WINDOW, "value_cap": VALUE_CAP, "step_cap": STEP_CAP, "results": []}
    t0 = time.time()
    for q in QS:
        for form in ("T", "A"):
            t1 = time.time()
            res = enumerate_cycles(q, form)
            summ = summarise(res)
            res["summary"] = summ
            out["results"].append(res)
            print(f"q={q:2d} {form}: cycles all={summ['n_cycles_all']:3d} "
                  f"(pos {summ['n_pos_all']:3d}, neg {summ['n_neg_all']:3d}) "
                  f"min<=1000: {summ['n_cycles_min_le_1000']:3d}  "
                  f"extra>{WINDOW}: {summ['n_extra_above_window']}  "
                  f"div={summ['div_fraction']:.4f}  [{time.time()-t1:5.1f}s]", flush=True)
    # cross-check T vs A
    print("\nT vs A cross-check (cycle sets compared by odd elements):")
    byq: dict[int, dict] = {}
    for res in out["results"]:
        byq.setdefault(res["q"], {})[res["form"]] = res
    mismatches = 0
    for q, d in byq.items():
        tset = {tuple(sorted(x for x in c["elements"] if x % 2)) for c in d["T"]["cycles"]}
        aset = {tuple(sorted(c["elements"])) for c in d["A"]["cycles"]}
        tsk = sorted((c["s"], c["k"]) for c in d["T"]["cycles"])
        ask = sorted((c["s"], c["k"]) for c in d["A"]["cycles"])
        ok = tset == aset and tsk == ask
        if not ok:
            mismatches += 1
            print(f"  q={q}: MISMATCH  |T|={len(tset)} |A|={len(aset)}  T-A={tset-aset}  A-T={aset-tset}")
    print(f"  mismatching q: {mismatches} of {len(byq)}")
    with open(HERE / "qx1_cycles.json", "w", encoding="utf-8") as f:
        json.dump(out, f)
    print(f"\nwrote {HERE / 'qx1_cycles.json'}  total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
