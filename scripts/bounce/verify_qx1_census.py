"""Independent re-derivation of the qx+1 cycle census (verifier for the "qx1-tongues" probe).

Written from scratch, not importing the probe's code.  Four parts:

 1. EXACT parity-word census for s <= SMAX odd steps per period, odd q = 3..61, both signs.
    A T-cycle with odd-step valuation word (v_1..v_s), k = sum v_i, has first odd element
    n_1 = N(v) / (2^k - q^s),  N(v) = sum_i q^{s-1-i} 2^{v_1+..+v_i};  it is a genuine cycle iff
    that is a nonzero integer.  All k in the rigorous range s log2(q-1) <= k <= s log2(q+1)
    (from 2^k = prod(q + 1/n_i) with |n_i| >= 1) are enumerated, so this is exact for every
    s <= SMAX (SMAX = 8 for q <= 7, 6 for q >= 9) with no window or cap.

 2. ORBIT census by the cycle-minimum method (numpy int64, vectorised): odd |m| <= MMAX is a
    cycle minimum iff T^j(m) returns to m before any |T^j(m)| < |m|.  Orbits exceeding VCAP or
    STEPCAP are reported as undecided, with the undecided start values listed (the probe's log
    shows one such hit for q = 5 and does not say what it is).

 2b. CAP CONTROL: pure-Python big-int cycle-minimum census for odd |m| <= MSMALL with value cap
    10^30 instead of 10^14, to check that raising the cap changes nothing for small minima.

 3. CAP SENSITIVITY of the "divergence fraction" at |n| <= 20000 for q = 5 and 7: the probe's
    (value cap 1e14, step cap 1e4) against (1e30, 1e5) and (1e60, 1e6).

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_qx1_census.py
"""
from __future__ import annotations

import math
import sys
import time
from itertools import combinations

import numpy as np

QS = list(range(3, 62, 2))
SMAX = 8
MMAX = 10**6
VCAP = 10**14
STEPCAP = 20000
MSMALL = 10**4

CLAIMED = {
    3: [(1, 1, 2), (-1, 1, 1), (-5, 2, 3), (-17, 7, 11)],
    5: [(1, 2, 5), (13, 3, 7), (17, 3, 7), (-1, 1, 2)],
    7: [(1, 1, 3)], 15: [(1, 1, 4)], 31: [(1, 1, 5)],
    9: [(-1, 1, 3)], 17: [(-1, 1, 4)], 33: [(-1, 1, 5)],
}


def t_step(n: int, q: int) -> int:
    return n // 2 if n % 2 == 0 else (q * n + 1) // 2


def cycle_from(q: int, n1: int) -> tuple[int, int, int]:
    """(signed min element, s, k) of the T-cycle through n1 (n1 must lie on a cycle)."""
    cyc = [n1]
    n = t_step(n1, q)
    while n != n1:
        cyc.append(n)
        n = t_step(n, q)
        if len(cyc) > 10**6:
            raise RuntimeError("not a cycle")
    m = min(cyc, key=abs)
    return (m, sum(1 for x in cyc if x % 2), len(cyc))


def exact_census(q: int, smax: int) -> set[tuple[int, int, int]]:
    found: set[tuple[int, int, int]] = set()
    for s in range(1, smax + 1):
        qs = q**s
        # rigorous: 2^k = prod (q + 1/n_i); positive n_i => k <= s log2(q+1); negative => k >= s log2(q-1)
        kmin = max(1, math.floor(s * math.log2(q - 1)))
        kmax = math.ceil(s * math.log2(q + 1))
        for k in range(kmin, kmax + 1):
            D = 2**k - qs
            if D == 0:
                continue
            if s == 1:
                if abs(D) == 1:
                    found.add(cycle_from(q, 1 // D))
                continue
            for cuts in combinations(range(1, k), s - 1):
                N = q ** (s - 1)
                for i, c in enumerate(cuts, start=1):
                    N += q ** (s - 1 - i) * 2**c
                if N % D == 0:
                    found.add(cycle_from(q, N // D))
    return found


def orbit_census_np(q: int, sign: int) -> tuple[set, list[int]]:
    starts = np.arange(1, MMAX + 1, 2, dtype=np.int64) * sign
    cur = starts.copy()
    alive = np.ones(len(starts), dtype=bool)
    is_cyc = np.zeros(len(starts), dtype=bool)
    idx = np.arange(len(starts))
    for _ in range(STEPCAP):
        a = idx[alive]
        if len(a) == 0:
            break
        n = cur[a]
        nxt = np.where(n % 2 != 0, (q * n + 1) // 2, n // 2)
        cur[a] = nxt
        s0 = starts[a]
        small = np.abs(nxt) < np.abs(s0)
        cyc = nxt == s0
        big = np.abs(nxt) > VCAP
        is_cyc[a[cyc]] = True
        alive[a[small | cyc | big]] = False
    undecided = [int(x) for x in starts[alive]]
    found = {cycle_from(q, int(m)) for m in starts[is_cyc]}
    return found, undecided


def orbit_census_py(q: int, mmax: int, vcap: int, stepcap: int) -> tuple[set, list[int]]:
    found, und = set(), []
    for sign in (1, -1):
        for m in range(1, mmax + 1, 2):
            m0 = sign * m
            n = m0
            for _ in range(stepcap):
                n = t_step(n, q)
                if abs(n) < m or abs(n) > vcap:
                    break
                if n == m0:
                    found.add(cycle_from(q, m0))
                    break
            else:
                und.append(m0)
    return found, und


def divergence_fraction(q: int, window: int, vcap: int, scap: int) -> dict:
    conv = {1: 0, -1: 0}
    for sign in (1, -1):
        memo: dict[int, bool] = {}
        for n0 in range(1, window + 1):
            n = sign * n0
            path, seen, steps = [], set(), 0
            while True:
                if n in memo:
                    fate = memo[n]
                    break
                if n in seen:
                    fate = True
                    break
                if abs(n) > vcap or steps > scap:
                    fate = False
                    break
                seen.add(n)
                path.append(n)
                n = t_step(n, q)
                steps += 1
            for x in path:
                if abs(x) <= 10**7:
                    memo[x] = fate
            conv[sign] += fate
    return {"conv_pos": conv[1], "conv_neg": conv[-1],
            "div_frac": 1 - (conv[1] + conv[-1]) / (2 * window)}


def fmt(cs) -> list:
    return sorted(cs, key=lambda t: (t[0] < 0, abs(t[0])))


def main() -> None:
    t0 = time.time()
    print(f"== 1. exact parity-word census, s <= {SMAX} (q <= 7) / s <= 6 (q >= 9), q = 3..61, both signs ==", flush=True)
    exact = {q: exact_census(q, SMAX if q <= 7 else 6) for q in QS}
    for q in QS:
        if exact[q]:
            print(f"  q={q:2d}: {fmt(exact[q])}", flush=True)
    print(f"  total exact cycles (s <= {SMAX}): {sum(len(v) for v in exact.values())}   [{time.time()-t0:.1f}s]", flush=True)

    print(f"\n== 2. numpy cycle-minimum census, odd |m| <= {MMAX}, value cap {VCAP:.0e}, step cap {STEPCAP} ==", flush=True)
    orbit: dict[int, set] = {}
    for q in QS:
        t1 = time.time()
        found: set = set()
        und_all: list[int] = []
        for sign in (1, -1):
            f, und = orbit_census_np(q, sign)
            found |= f
            und_all += und
        orbit[q] = found
        if found or und_all:
            print(f"  q={q:2d}: {fmt(found)}  undecided starts={und_all[:10]}{' ...' if len(und_all) > 10 else ''}  [{time.time()-t1:.1f}s]", flush=True)
    print(f"  total orbit cycles: {sum(len(v) for v in orbit.values())}", flush=True)

    print("\n== comparison ==", flush=True)
    print(f"  exact(s<={SMAX}) vs orbit(min<=1e6): mismatching q = {[q for q in QS if exact[q] != orbit[q]]}", flush=True)
    claimed = {q: set(CLAIMED.get(q, [])) for q in QS}
    mism = [q for q in QS if claimed[q] != orbit[q]]
    print(f"  probe's claimed list vs my orbit census: mismatching q = {mism}", flush=True)
    for q in mism:
        print(f"    q={q}: claimed {fmt(claimed[q])}  mine {fmt(orbit[q])}", flush=True)
    print(f"  probe's claimed list vs my exact census: mismatching q = {[q for q in QS if claimed[q] != exact[q]]}", flush=True)

    print(f"\n== 2b. cap control: pure-Python census, odd |m| <= {MSMALL}, value cap 1e30, step cap 20000 ==", flush=True)
    t1 = time.time()
    diff = []
    for q in QS:
        f, und = orbit_census_py(q, MSMALL, 10**30, 20000)
        if f != {c for c in orbit[q] if abs(c[0]) <= MSMALL} or und:
            diff.append((q, fmt(f), und[:5]))
    print(f"  q where the 1e30-cap census (|m|<={MSMALL}) differs from the 1e14 one, or has undecided starts: {diff}  [{time.time()-t1:.1f}s]", flush=True)

    print("\n== 3. cap sensitivity of divergence fraction, |n| <= 20000 ==", flush=True)
    for q in (5, 7):
        for vcap, scap in ((10**14, 10**4), (10**30, 10**5), (10**60, 10**6)):
            t1 = time.time()
            r = divergence_fraction(q, 20000, vcap, scap)
            print(f"  q={q} vcap=1e{int(math.log10(vcap))} scap=1e{int(math.log10(scap))}: "
                  f"conv+={r['conv_pos']} conv-={r['conv_neg']} div_frac={r['div_frac']:.4f}  [{time.time()-t1:.1f}s]", flush=True)
    print(f"\ntotal {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    sys.setrecursionlimit(10000)
    main()
