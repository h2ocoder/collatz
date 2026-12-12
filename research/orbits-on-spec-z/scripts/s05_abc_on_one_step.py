"""S5. What the abc conjecture says about a single Collatz step.

An odd step is the equation  3n + 1 = 2^v m  (m odd): the three coprime numbers
a = 1, b = 3n, c = 3n + 1.  The abc conjecture bounds c by a power of the
radical rad(abc) = rad(3n) * 2 * rad(m).  The "quality" of the step is

    quality(n) = log(3n + 1) / log(rad(3n (3n + 1))) ,

and abc says quality > 1 + eps only finitely often.  A step of high quality is
one where n and its successor are both built from few, repeated primes.

Parts
  A  every odd n below N: the steps of highest quality; how many exceed 1.
  B  the pure 2-3 equation 2^e - 3^s (the cycle denominators): here abc is weaker
     than what Baker's method already gives, shown on the convergents of log2(3).
"""
from __future__ import annotations

import math
import time

import numpy as np
from numba import njit

import slib

N = 10 ** 8          # odd n < N, so 3n + 1 < 3 * 10^8


@njit(cache=True)
def radicals(limit):
    """rad[k] for k <= limit via a smallest-prime-factor sieve."""
    spf = np.zeros(limit + 1, dtype=np.int32)
    for i in range(2, limit + 1):
        if spf[i] == 0:
            for j in range(i, limit + 1, i):
                if spf[j] == 0:
                    spf[j] = i
    rad = np.ones(limit + 1, dtype=np.int64)
    for k in range(2, limit + 1):
        p = spf[k]
        r = k // p
        if r % p == 0:
            rad[k] = rad[r]
        else:
            rad[k] = rad[r] * p
    return rad


@njit(cache=True)
def scan(rad, n_max, thresh):
    out_n = []
    out_q = []
    hist = np.zeros(60, dtype=np.int64)       # quality in bins of 0.02 from 0 to 1.2
    for n in range(1, n_max, 2):
        c = 3 * n + 1
        r3n = rad[n] if n % 3 == 0 else 3 * rad[n]
        q = math.log(c) / math.log(r3n * rad[c])
        b = int(q / 0.02)
        if b < 60:
            hist[b] += 1
        if q > thresh:
            out_n.append(n)
            out_q.append(q)
    return out_n, out_q, hist


def factor_small(k):
    f = {}
    p = 2
    while p * p <= k:
        while k % p == 0:
            f[p] = f.get(p, 0) + 1
            k //= p
        p += 1
    if k > 1:
        f[k] = f.get(k, 0) + 1
    return f


def fmt(f):
    return " * ".join(f"{p}^{a}" if a > 1 else f"{p}" for p, a in sorted(f.items())) or "1"


def main():
    t0 = time.time()
    out = {}
    rad = radicals(3 * N + 1)
    ns, qs, hist = scan(rad, N, 0.9)
    order = np.argsort(qs)[::-1]
    top = []
    for i in order[:15]:
        n = int(ns[i])
        c = 3 * n + 1
        v = (c & -c).bit_length() - 1
        top.append({"n": n, "quality": float(qs[i]), "n_factored": fmt(factor_small(n)),
                    "3n+1_factored": fmt(factor_small(c)), "halvings_v": v, "next_odd_m": c >> v})
    above1 = sorted(int(ns[i]) for i in range(len(ns)) if qs[i] > 1.0)
    out["A_steps"] = {
        "odd_n_below": N,
        "steps_with_quality_above_1": above1,
        "steps_with_quality_above_0.9": len(ns),
        "top": top,
        "quality_histogram_bin_0.02": hist.tolist(),
    }
    print("A: quality > 1 at n =", above1, f"[{time.time() - t0:.1f}s]")
    for r in top:
        print("  ", r)

    # ---- B. 2^e - 3^s -----------------------------------------------------
    rows = []
    for e, s in ((2, 1), (3, 2), (5, 3), (8, 5), (19, 12), (27, 17), (46, 29), (65, 41), (84, 53), (485, 306)):
        d = abs(2 ** e - 3 ** s)
        big = max(2 ** e, 3 ** s)
        rows.append({
            "e": e, "s": s, "sign": 1 if 2 ** e > 3 ** s else -1,
            "bits_of_2^e_or_3^s": big.bit_length(),
            "bits_of_the_gap": d.bit_length(),
            "bits_lost": math.log2(big) - math.log2(d),
            "allowed_loss_under_abc_with_eps_0.1": 0.1 / 1.1 * math.log2(big),
            "13.3_log2_e_(Rhin-type bound, order of magnitude)": 13.3 * math.log2(e),
        })
    out["B_two_three_gap"] = rows
    for r in rows:
        print("B:", {k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()})
    out["seconds"] = time.time() - t0
    slib.save_json("s05_abc_on_one_step", out)


if __name__ == "__main__":
    main()
