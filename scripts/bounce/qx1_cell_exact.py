"""Exact, window-free cell census of qx+1 cycles via the parity-word formula, against the
first-moment heuristic and its size-corrected version.

For odd q = 3..61, both signs, and s = 2..SMAX odd steps per period, every cycle has
k = k_sign(s)  (k_+ = ceil(s log2 q) for positive cycles, k_- = floor(s log2 q) for negative),
because the closure identity  k - s log2 q = sum_i log2(1 + 1/(q n_i))  has |rhs| < 1.
A cycle with 2-adic valuation word (v_1..v_s), sum k, has first odd element

    n_1 = N(v) / D,   N(v) = sum_{i=0}^{s-1} q^{s-1-i} 2^{v_1+...+v_i},   D = 2^k - q^s,

and conversely every word with D | N(v) is a genuine cycle (2-adic uniqueness of the parity
vector).  Enumerating all C(k-1, s-1) compositions and testing D | N(v) is therefore an exact
census of ALL cycles with s <= SMAX, with no window and no divergence cap.

Per cell we report  D,  L = number of primitive words / s (Lyndon words),  the heuristic
lambda = L / |D|,  the corrected  lambda_c = #{primitive words with N(v) >= |D|} / (s |D|)
(a word with N(v) < |D| cannot give an integer n_1 >= 1, so counting it in lambda is a pure
over-prediction; for s = 1 this makes lambda_c = [|D| = 1], which is exact), and the exact count.
Aggregates: totals by sign, by q-group (3, 5, >= 7), and the cross-check of the exact cycle minima
against the orbit census qx1_bigwindow.json (cycles with min|n| <= 10^7).

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_cell_exact.py
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
SMAX = 6
QS = list(range(3, 62, 2))
LN2 = math.log(2)


def is_primitive(word: tuple[int, ...]) -> bool:
    s = len(word)
    for p in range(1, s):
        if s % p == 0 and word == word[p:] + word[:p]:
            return False
    return True


def cycle_min(q: int, n1: int) -> int:
    """Minimum element (by |.|) of the T-cycle through odd n1; sign carried."""
    m, n = n1, n1
    while True:
        t = q * n + 1
        n = t >> ((t & -t).bit_length() - 1)
        if n == n1:
            return m
        if abs(n) < abs(m):
            m = n


def cell(q: int, s: int, sign: int) -> dict:
    x = math.log2(q)
    k = math.floor(s * x) + (1 if sign > 0 else 0)
    D = 2 ** k - q ** s
    assert (D > 0) == (sign > 0)
    aD = abs(D)
    E = abs(k - s * x)
    H = s / (q * LN2 * E)
    pw2 = [2 ** c for c in range(k + 1)]
    pwq = [q ** e for e in range(s)]
    n_prim = n_ge = 0
    minima = set()
    for cuts in combinations(range(1, k), s - 1):
        word = tuple(b - a for a, b in zip((0,) + cuts, cuts + (k,)))
        if not is_primitive(word):
            continue
        n_prim += 1
        N = pwq[s - 1]
        for i, c in enumerate(cuts, start=1):
            N += pwq[s - 1 - i] * pw2[c]
        if N >= aD:
            n_ge += 1
        if N % aD == 0:
            n1 = N // D            # sign of D gives sign of the cycle
            minima.add(cycle_min(q, n1))
    L = n_prim // s
    return {"q": q, "s": s, "sign": sign, "k": k, "D": D, "E": E, "H": H, "L": L,
            "lam": L / aD, "lam_c": n_ge / (s * aD), "exact": len(minima),
            "minima": sorted(minima, key=abs)}


def main() -> None:
    t0 = time.time()
    rows = []
    for q in QS:
        for s in range(1, SMAX + 1):
            for sign in (1, -1):
                if s == 1:
                    x = math.log2(q)
                    k = math.floor(x) + (1 if sign > 0 else 0)
                    D = 2 ** k - q
                    rows.append({"q": q, "s": 1, "sign": sign, "k": k, "D": D, "E": abs(k - x),
                                 "H": 1 / (q * LN2 * abs(k - x)), "L": 1, "lam": 1 / abs(D),
                                 "lam_c": 1.0 if abs(D) == 1 else 0.0, "exact": 1 if abs(D) == 1 else 0,
                                 "minima": [1 if D == 1 else -1] if abs(D) == 1 else []})
                else:
                    rows.append(cell(q, s, sign))
        print(f"q={q:2d} done  [{time.time()-t0:.1f}s]", flush=True)

    def agg(sel, label):
        r = [x for x in rows if sel(x)]
        print(f"  {label:40s} cells={len(r):4d}  sum lambda={sum(x['lam'] for x in r):7.3f}  "
              f"sum lambda_c={sum(x['lam_c'] for x in r):7.3f}  exact={sum(x['exact'] for x in r):3d}")

    print(f"\nExact cell census, s <= {SMAX}, q = 3..61, both signs")
    agg(lambda x: True, "all cells (s >= 1)")
    agg(lambda x: x["s"] == 1, "s = 1 (exact by construction)")
    agg(lambda x: x["s"] >= 2, "nontrivial s >= 2")
    agg(lambda x: x["s"] >= 2 and x["q"] == 3, "  q = 3")
    agg(lambda x: x["s"] >= 2 and x["q"] == 5, "  q = 5")
    agg(lambda x: x["s"] >= 2 and x["q"] >= 7, "  q >= 7")
    agg(lambda x: x["s"] >= 2 and x["sign"] > 0, "  positive")
    agg(lambda x: x["s"] >= 2 and x["sign"] < 0, "  negative")
    agg(lambda x: x["s"] >= 2 and x["H"] < 1, "  H < 1 (no cycle possible)")
    agg(lambda x: x["s"] >= 2 and 1 <= x["H"] < 10, "  1 <= H < 10")
    agg(lambda x: x["s"] >= 2 and x["H"] >= 10, "  H >= 10")
    agg(lambda x: x["s"] >= 2 and x["H"] >= 1, "  H >= 1 only (lambda_H), all q")
    agg(lambda x: x["s"] >= 2 and x["H"] >= 1 and x["q"] >= 7, "  H >= 1 only (lambda_H), q >= 7")

    print("\nnontrivial cells with lambda >= 0.1 or exact > 0:")
    for x in rows:
        if x["s"] >= 2 and (x["lam"] >= 0.1 or x["exact"] > 0):
            print(f"  q={x['q']:2d} s={x['s']} sign={x['sign']:+d} k={x['k']:2d} D={x['D']:>8d} L={x['L']:5d} "
                  f"H<{x['H']:6.1f} lambda={x['lam']:.3f} lambda_c={x['lam_c']:.3f} exact={x['exact']} minima={x['minima']}")

    # Poisson tail probabilities for the nontrivial totals
    def pois_cdf(n, lam):
        return sum(math.exp(-lam) * lam ** i / math.factorial(i) for i in range(n + 1))
    nt = [x for x in rows if x["s"] >= 2]
    for label, sel in (("all q", lambda x: True), ("q >= 7", lambda x: x["q"] >= 7)):
        r = [x for x in nt if sel(x)]
        obs = sum(x["exact"] for x in r)
        for name in ("lam", "lam_c", "lam_H"):
            lam = sum(x["lam"] * (x["H"] >= 1) for x in r) if name == "lam_H" else sum(x[name] for x in r)
            print(f"  Poisson P(count <= {obs} | {name} sum {lam:.3f}) for {label}: {pois_cdf(obs, lam):.3f}")

    # cross-check with the orbit census
    big_path = HERE / "qx1_bigwindow.json"
    if big_path.exists():
        big = {r["q"]: r for r in json.load(open(big_path, encoding="utf-8"))["results"]}
        mism = 0
        for q in QS:
            census = sorted(c["sign"] * c["min_abs"] for c in big[q]["cycles"] if c["s"] <= SMAX)
            exact = sorted(m for x in rows if x["q"] == q for m in x["minima"])
            if census != exact:
                mism += 1
                print(f"  MISMATCH q={q}: census {census} vs exact {exact}")
        print(f"\ncross-check vs orbit census (cycles with s <= {SMAX}): mismatching q = {mism} of {len(QS)}")
    json.dump([{k: v for k, v in x.items()} for x in rows], open(HERE / "qx1_cell_exact.json", "w", encoding="utf-8"))
    print(f"wrote {HERE / 'qx1_cell_exact.json'}  total {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
