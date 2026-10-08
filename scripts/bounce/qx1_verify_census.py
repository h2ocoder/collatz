"""Independent verification of the qx+1 cycle census claimed by the 'qx1-tongues' probe
(qx1_cycles.py / qx1_bigwindow.py / qx1_cell_exact.py).

Three independent checks, all written from scratch (no code shared with the probe):

  A. numpy min-element census for odd |m| <= M_NP, both signs, q = 3..61, with the VALUE_CAP
     raised from 1e14 to 1.4e17 (the largest cap that keeps q*n+1 inside int64 for q = 61) and the
     step cap raised to 50000.  Reports every start that is still unresolved at the step cap
     (the probe had exactly one such start for q = 5, never identified) and the max excursion of
     every cycle found, so the sensitivity to the cap can be judged.

  B. pure-Python big-integer min-element census for odd |m| <= M_PY, both signs, with an
     effectively unbounded value cap (1e60) and step cap 2e5: checks that no orbit which the int64
     run would have killed at 1e14 ever returns to close a cycle.

  C. exact parity-word census (Lyndon/composition enumeration, n_1 = N(v)/(2^k - q^s)) extended
     beyond the probe's s <= 6 to every (q, s) cell with at most WORD_BUDGET compositions, using the
     *exact* admissible k range  k in [s log2 q + s log2(1 - 1/(q m_max)), s log2 q + s log2(1 + 1/q)]
     rather than the probe's single k = floor/ceil(s log2 q).  The s = 7 cycle at -17 for q = 3 is the
     test that the extension actually works.

Output: qx1_verify_census.log (this directory).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/qx1_verify_census.py
"""
from __future__ import annotations

import math
import sys
import time
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
QS = list(range(3, 62, 2))

M_NP = 10**7
CAP_NP = 14 * 10**16          # 61 * 1.4e17 = 8.54e18 < 2^63 - 1 = 9.22e18
STEP_NP = 50000

M_PY = 10**5
CAP_PY = 10**60
STEP_PY = 200000

WORD_BUDGET = 400_000      # compositions per (s, k) cell; keeps part C to a few minutes

PARTS = set(sys.argv[1]) if len(sys.argv) > 1 else {"A", "B", "C"}   # e.g. "AB" or "C"


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def t_cycle_from(q: int, m: int) -> list[int]:
    cyc = [m]
    n = m
    while True:
        n = n // 2 if n % 2 == 0 else (q * n + 1) // 2
        if n == m:
            return cyc
        cyc.append(n)


# ----------------------------------------------------------------------------- A: numpy census
def numpy_census(q: int, sign: int):
    starts = np.arange(1, M_NP + 1, 2, dtype=np.int64) * sign
    cur = starts.copy()
    alive = np.ones(len(starts), dtype=bool)
    is_cycle = np.zeros(len(starts), dtype=bool)
    exceeded = np.zeros(len(starts), dtype=bool)
    maxabs = np.abs(starts.copy())
    idx = np.arange(len(starts))
    steps = 0
    while alive.any() and steps < STEP_NP:
        a = idx[alive]
        n = cur[a]
        odd = (n & 1) != 0
        nxt = np.where(odd, (q * n + 1) // 2, n // 2)
        cur[a] = nxt
        s0 = starts[a]
        absn = np.abs(nxt)
        maxabs[a] = np.maximum(maxabs[a], absn)
        d_small = absn < np.abs(s0)
        d_cycle = nxt == s0
        d_big = absn > CAP_NP
        is_cycle[a[d_cycle]] = True
        exceeded[a[d_big]] = True
        alive[a[d_small | d_cycle | d_big]] = False
        steps += 1
    unresolved = [int(x) for x in starts[alive]]
    minima = [int(x) for x in starts[is_cycle]]
    exc = [int(maxabs[i]) for i in np.nonzero(is_cycle)[0]]
    return minima, exc, int(exceeded.sum()), unresolved


# ----------------------------------------------------------------------------- B: big-int census
def py_census(q: int, sign: int):
    minima = []
    maxexc = []
    n_exceeded = 0
    unresolved = []
    for m in range(1, M_PY + 1, 2):
        m = m * sign
        am = abs(m)
        n = m
        mx = am
        steps = 0
        while True:
            # accelerated odd step followed by all halvings; n is odd here
            t = q * n + 1
            at = abs(t)
            if at > mx:
                mx = at
            n = t >> v2(t)
            steps += 1
            an = abs(n)
            if an < am:
                break
            if n == m:
                minima.append(m)
                maxexc.append(mx)
                break
            if an > CAP_PY:
                n_exceeded += 1
                break
            if steps > STEP_PY:
                unresolved.append(m)
                break
    return minima, maxexc, n_exceeded, unresolved


# ----------------------------------------------------------------------------- C: exact words
def is_primitive(word):
    s = len(word)
    for p in range(1, s):
        if s % p == 0 and word == word[p:] + word[:p]:
            return False
    return True


def exact_cell(q: int, s: int, k: int):
    """All cycles (as cycle minima, sign carried) with s odd elements and k halvings."""
    D = 2**k - q**s
    if D == 0:
        return [], 0
    aD = abs(D)
    pw2 = [2**c for c in range(k + 1)]
    pwq = [q**e for e in range(s)]
    minima = set()
    n_words = 0
    if s == 1:
        n_words = 1
        if aD == 1:
            minima.add(1 if D > 0 else -1)
        elif (q) % aD == 0:            # n_1 = q^0 / D = 1/D : only |D| = 1 works
            pass
        return sorted(minima, key=abs), n_words
    for cuts in combinations(range(1, k), s - 1):
        word = tuple(b - a for a, b in zip((0,) + cuts, cuts + (k,)))
        if not is_primitive(word):
            continue
        n_words += 1
        N = pwq[s - 1]
        for i, c in enumerate(cuts, start=1):
            N += pwq[s - 1 - i] * pw2[c]
        if N % aD == 0:
            n1 = N // D
            if n1 == 0:
                continue
            cyc = t_cycle_from(q, n1)
            minima.add(min(cyc, key=abs))
    return sorted(minima, key=abs), n_words


def exact_census(q: int, smax_cap: int = 40):
    """Enumerate every (s, k) cell within budget.  For a cycle with min |n| = m >= 1 the closure
    identity gives  k - s log2 q = sum_i log2(1 + 1/(q n_i)),  so for positive cycles
    0 < k - s log2 q < s log2(1 + 1/q)  and for negative cycles  s log2(1 - 1/q) < k - s log2 q < 0
    (|n_i| >= 1).  We take every integer k in that open range."""
    x = math.log2(q)
    found = []
    cells = 0
    skipped = []
    for s in range(1, smax_cap + 1):
        # closed interval: the trivial 1-cycles (n = 1) attain the bound with equality, since
        # k - log2 q = log2(1 + 1/q) exactly when 2^k = q + 1 (and log2(1 - 1/q) when 2^k = q - 1).
        lo = s * x + s * math.log2(1 - 1 / q) - 1e-9
        hi = s * x + s * math.log2(1 + 1 / q) + 1e-9
        ks = [k for k in range(math.ceil(lo), math.floor(hi) + 1)]
        for k in ks:
            if k < s:
                continue
            nwords = comb(k - 1, s - 1)
            if nwords > WORD_BUDGET:
                skipped.append((s, k, nwords))
                continue
            cells += 1
            mins, _ = exact_cell(q, s, k)
            for m in mins:
                found.append((m, s, k))
    return found, cells, skipped


def main() -> None:
    log_path = HERE / f"qx1_verify_census_{''.join(sorted(PARTS))}.log"
    out = open(log_path, "w", encoding="utf-8")

    def P(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True)
        out.write(s + "\n")
        out.flush()

    t0 = time.time()
    claimed = {3: [(1, 1, 2), (-1, 1, 1), (-5, 2, 3), (-17, 7, 11)],
               5: [(1, 2, 5), (13, 3, 7), (17, 3, 7), (-1, 1, 2)],
               7: [(1, 1, 3)], 15: [(1, 1, 4)], 31: [(1, 1, 5)],
               9: [(-1, 1, 3)], 17: [(-1, 1, 4)], 33: [(-1, 1, 5)]}

    def srt(lst):
        return sorted(lst, key=lambda r: (r[0] < 0, abs(r[0])))

    if "C" in PARTS:
        P("=== C. exact parity-word census, all admissible k, cells with <= %d compositions ===" % WORD_BUDGET)
        exact_all = {}
        for q in QS:
            found, cells, skipped = exact_census(q)
            exact_all[q] = found
            smax_full = min([s for s, k, n in skipped], default=99) - 1
            P(f"q={q:2d}: cells={cells:3d} full-coverage s<={smax_full:2d}  cycles(min,s,k)={found}"
              f"  first skipped cell={skipped[0] if skipped else None}  [{time.time()-t0:.1f}s]")
        P(f"exact total cycles: {sum(len(v) for v in exact_all.values())}")
        mism = [q for q in QS if srt(exact_all[q]) != srt(claimed.get(q, []))]
        P(f"exact vs claimed: mismatching q = {mism}")
        for q in mism:
            P(f"  q={q}: exact={srt(exact_all[q])} claimed={srt(claimed.get(q, []))}")
        if PARTS == {"C"}:
            P(f"total {time.time()-t0:.1f}s")
            out.close()
            return

    P("\n=== B. pure-Python big-int min-element census, odd |m| <= %d, cap 1e60, stepcap %d ===" % (M_PY, STEP_PY))
    py_all = {}
    for q in QS:
        t1 = time.time()
        rec = []
        for sign in (1, -1):
            minima, maxexc, nexc, unres = py_census(q, sign)
            for m, mx in zip(minima, maxexc):
                cyc = t_cycle_from(q, m)
                rec.append((m, sum(1 for c in cyc if c % 2), len(cyc), mx))
            P(f"q={q:2d} sign={sign:+d}: cycles(min,s,k,maxexc)={[r for r in rec if (r[0] > 0) == (sign > 0)]}"
              f" exceeded1e60={nexc} unresolved={unres} [{time.time()-t1:.1f}s]")
        py_all[q] = sorted(rec, key=lambda r: (r[0] < 0, abs(r[0])))
    P(f"big-int total cycles: {sum(len(v) for v in py_all.values())}")

    P("\n=== A. numpy min-element census, odd |m| <= %d, cap %.1e, stepcap %d ===" % (M_NP, CAP_NP, STEP_NP))
    np_all = {}
    for q in QS:
        t1 = time.time()
        rec = []
        line = []
        for sign in (1, -1):
            minima, exc, nexc, unres = numpy_census(q, sign)
            for m, mx in zip(minima, exc):
                cyc = t_cycle_from(q, m)
                rec.append((m, sum(1 for c in cyc if c % 2), len(cyc), mx))
            line.append(f"sign{sign:+d}: exceeded={nexc} unresolved={unres}")
            for u in unres:
                # where did the unresolved start go?
                n = u
                seen = {}
                path = []
                while n not in seen and len(path) < 2000:
                    seen[n] = len(path)
                    path.append(n)
                    n = n // 2 if n % 2 == 0 else (q * n + 1) // 2
                if n in seen:
                    cyc = path[seen[n]:]
                    line.append(f"  unresolved {u} enters cycle with min {min(cyc, key=abs)} after {seen[n]} steps")
                else:
                    line.append(f"  unresolved {u}: no cycle within 2000 steps, |n| reached {max(abs(p) for p in path):.3e}")
        np_all[q] = sorted(rec, key=lambda r: (r[0] < 0, abs(r[0])))
        P(f"q={q:2d}: cycles(min,s,k,maxexc)={np_all[q]}  {' | '.join(line)}  [{time.time()-t1:.1f}s]")
    P(f"numpy total cycles: {sum(len(v) for v in np_all.values())}")

    P("\n=== cross-checks ===")
    mism = 0
    for q in QS:
        c = srt(claimed.get(q, []))
        a = srt([(m, s, k) for m, s, k, _ in np_all[q]])
        b = srt([(m, s, k) for m, s, k, _ in py_all[q]])
        ok = (c == a == b)
        if not ok:
            mism += 1
            P(f"  q={q}: claimed={c} numpy={a} bigint={b}")
    P(f"q with any disagreement between claimed / numpy(cap 1.4e17) / bigint(cap 1e60): {mism} of {len(QS)}")
    P(f"max excursion over all cycles found (numpy run): "
      f"{max((r[3], q, r[0]) for q in QS for r in np_all[q])}")
    P(f"total {time.time()-t0:.1f}s")
    out.close()


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
