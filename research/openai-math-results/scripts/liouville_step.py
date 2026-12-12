"""The Liouville function across k Collatz steps: measurement.

lambda(n) = (-1)^Omega(n), Omega = number of prime factors counted with repetition,
lambda(1) = 1, and (as in the Lean file) lambda(0) = 0.  The Terras map is T(n) = n/2 for even n
and (3n + 1)/2 for odd n.  The quantity measured is

    S_k(N) = sum over 1 <= n < N of lambda(n) * lambda(T^k(n)).

`lean/CollatzHopf/Collatz/Liouville.lean` proves, from a statement in OpenAI's December 2026
release that this repository has NOT rebuilt (family 007, two-point Chowla sums), that

    S_k(2^k M) = (-1)^k (M - 1) + o(M)            for each fixed k.

This script measures whether the numbers behave that way.  The four claims under test:

  1. (exact)  if 2^k divides n and n > 0 then lambda(n) lambda(T^k n) = (-1)^k.
  2. (exact)  for 0 < r < 2^k, with s = the number of odd steps among the first k steps from r
     and d = T^k(r):  T^k(2^k t + r) = 3^s t + d for every t >= 0, s >= 1, and
     2^k d - 3^s r > 0.
  3. (asymptotic, conditional)  S_k(N)/N -> (-1)^k / 2^k, and the sum over each residue class
     r != 0 mod 2^k is o(class size).
  4. The same main term for the mirror map 3x - 1 and the cousin 5x + 1.

What a finite computation can and cannot say.  Claims 1 and 2 are checked exactly on a finite
range.  Claim 3 is a limit: the script reports the deviation D = S_k - (-1)^k (M - 1) in units
of sqrt(N), next to the same statistic for a control in which lambda at the position T^k(n) is
replaced by a pseudo-random sign.  A deviation of the size of the control is what independent
signs would give.  It is evidence about the range computed, not a proof of the limit.

How lambda is computed
  * `liouville_sieve`: a segmented sieve.  Every prime power q = p^j with p <= sqrt(limit)
    multiplies the entries at the multiples of q by -p; afterwards the sign of an entry is
    (-1)^(number of prime factors <= sqrt(limit)) and its absolute value is the part of n made
    of those primes.  If that part is not n, one more prime (> sqrt(limit)) divides n and the
    sign flips once more.
  * `liouville_direct`: trial division in numpy, for the few values T^k(n) above the table.
  * `liouville_slow`: plain Python trial division, used only to check the other two.

Reference values used by the self-check (quoted from the literature, not fetched by this
script): L(x) = sum_{n <= x} lambda(n) has L(10^6) = -530, L(10^7) = -842, L(10^8) = -3884,
L(10^9) = -25216 (OEIS A090410), and the least n >= 2 with L(n) > 0 is 906150257
(Tanaka 1980, the first failure of Polya's conjecture).  A mismatch is reported, never adjusted.

The control.  eps_j(m) = +1 or -1 according to bit j of SplitMix64 at position m with a fixed
seed (`control_signs`): a fixed pseudo-random sign for every integer m, with no table.  The
control deviation is the sum of lambda(n) * eps_j(T^k n) over the n < N not divisible by 2^k,
the same set of n that D is a sum over.

Run (measured: 83 s on an idle machine, 411 s on the same machine when busy; peak memory
1.1 GB, almost all of it the lambda table to 2^30):

    python -X utf8 research/openai-math-results/scripts/liouville_step.py
"""
from __future__ import annotations

import argparse
import json
import platform
import sys
import time
from functools import lru_cache
from math import comb, isqrt, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results" / "liouville_step.json"

# name -> (a, c): odd n goes to (a n + c) / 2, even n to n / 2
MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}

SEED = 20261212
CHUNK = 1 << 20
SIEVE_BLOCK = 1 << 20
GOLDEN = 0x9E3779B97F4A7C15
MASK64 = (1 << 64) - 1

REFERENCE_SUMMATORY = {6: -530, 7: -842, 8: -3884, 9: -25216}
POLYA_FIRST_POSITIVE = 906150257


# ---------------------------------------------------------------------------
# exact integer arithmetic (plain Python)
# ---------------------------------------------------------------------------

def step(n: int, a: int = 3, c: int = 1) -> int:
    """One step: n/2 for even n, (a n + c)/2 for odd n."""
    return n // 2 if n % 2 == 0 else (a * n + c) // 2


def iterate(n: int, k: int, a: int = 3, c: int = 1) -> int:
    for _ in range(k):
        n = step(n, a, c)
    return n


def odd_steps(n: int, k: int, a: int = 3, c: int = 1) -> int:
    """The number of odd terms among n, T n, ..., T^(k-1) n."""
    count = 0
    for _ in range(k):
        count += n % 2
        n = step(n, a, c)
    return count


@lru_cache(maxsize=None)
def liouville_slow(n: int) -> int:
    """lambda(n) by trial division in plain Python; lambda(0) = 0."""
    if n == 0:
        return 0
    sign = 1
    p = 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            sign = -sign
        p += 1 if p == 2 else 2
    return -sign if n > 1 else sign


# ---------------------------------------------------------------------------
# lambda in numpy
# ---------------------------------------------------------------------------

def small_primes(limit: int) -> list[int]:
    """All primes <= limit."""
    if limit < 2:
        return []
    flags = np.ones(limit + 1, dtype=bool)
    flags[:2] = False
    for p in range(2, isqrt(limit) + 1):
        if flags[p]:
            flags[p * p::p] = False
    return np.flatnonzero(flags).tolist()


def liouville_sieve(limit: int, block: int = SIEVE_BLOCK) -> np.ndarray:
    """int8 array lam with lam[n] = lambda(n) for 0 <= n <= limit, lam[0] = 0."""
    lam = np.empty(limit + 1, dtype=np.int8)
    primes = small_primes(isqrt(limit))
    for lo in range(0, limit + 1, block):
        hi = min(lo + block, limit + 1)
        size = hi - lo
        smooth = np.ones(size, dtype=np.int64)
        for p in primes:
            if p * p >= hi:
                break
            q = p
            while q < hi:
                start = (-lo) % q
                if start < size:
                    smooth[start::q] *= -p
                q *= p
        sign = np.where(smooth > 0, 1, -1).astype(np.int8)
        np.abs(smooth, out=smooth)
        extra_prime = smooth != np.arange(lo, hi, dtype=np.int64)
        np.negative(sign, out=sign, where=extra_prime)
        lam[lo:hi] = sign
    lam[0] = 0
    return lam


def liouville_direct(values, primes: list[int] | None = None) -> np.ndarray:
    """lambda of each (positive) value by trial division; exact for any int64 input."""
    v = np.asarray(values, dtype=np.int64)
    if v.size == 0:
        return np.zeros(0, dtype=np.int8)
    if int(v.min()) < 1:
        raise ValueError("liouville_direct needs positive integers")
    top = isqrt(int(v.max()))
    if primes is None or (primes[-1] if primes else 0) < top:
        primes = small_primes(top)
    rest = v.copy()
    odd = np.zeros(v.shape, dtype=bool)          # parity of the number of prime factors found
    for p in primes:
        if p > top:
            break
        idx = np.flatnonzero(rest % p == 0)
        while idx.size:
            rest[idx] //= p
            odd[idx] = ~odd[idx]
            idx = idx[rest[idx] % p == 0]
    odd ^= rest > 1                              # what is left is 1 or a single prime
    return np.where(odd, -1, 1).astype(np.int8)


# ---------------------------------------------------------------------------
# the control signs
# ---------------------------------------------------------------------------

def splitmix64(m: int, seed: int = SEED) -> int:
    """SplitMix64 output at position m (plain Python reference for `control_signs`)."""
    z = (seed + m * GOLDEN) & MASK64
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
    return z ^ (z >> 31)


def splitmix64_array(values: np.ndarray, seed: int = SEED) -> np.ndarray:
    """`splitmix64` on an array of non-negative integers, as little-endian uint64."""
    z = values.astype("<u8")
    z *= np.uint64(GOLDEN)
    z += np.uint64(seed & MASK64)
    shifted = z >> np.uint64(30)
    z ^= shifted
    z *= np.uint64(0xBF58476D1CE4E5B9)
    np.right_shift(z, np.uint64(27), out=shifted)
    z ^= shifted
    z *= np.uint64(0x94D049BB133111EB)
    np.right_shift(z, np.uint64(31), out=shifted)
    z ^= shifted
    return z


def control_signs(values: np.ndarray, seed: int = SEED, count: int = 8) -> np.ndarray:
    """eps: int8 array of shape (len(values), count); column j is +1 where bit j of
    splitmix64(value, seed) is 0 and -1 where it is 1."""
    if not 1 <= count <= 64:
        raise ValueError("count must be between 1 and 64")
    z = splitmix64_array(np.asarray(values), seed)
    n_bytes = (count + 7) // 8
    low = np.ascontiguousarray(z.view(np.uint8).reshape(-1, 8)[:, :n_bytes])
    bits = np.unpackbits(low.reshape(-1), bitorder="little").reshape(-1, 8 * n_bytes)[:, :count]
    signs = bits.astype(np.int8)
    signs *= -2
    signs += 1
    return signs


def class_sums(values: np.ndarray, width: int) -> np.ndarray:
    """int64 array out with out[r] = the sum of values[i] over i = r mod width.
    `values` is a small-integer array whose length is a multiple of width."""
    if values.size % width:
        raise ValueError("length must be a multiple of the width")
    row = width
    while row < 4096 and values.size % (2 * row) == 0:
        row *= 2                                  # long rows: numpy sums them much faster
    folded = values.reshape(-1, row).sum(axis=0, dtype=np.int64)
    return folded.reshape(-1, width).sum(axis=0)


def control_class_sums(values: np.ndarray, lam_n: np.ndarray, width: int,
                       seed: int = SEED, count: int = 8) -> np.ndarray:
    """int64 array out of shape (width, count):

        out[r, j] = sum over i = r mod width of lam_n[i] * eps_j(values[i])

    with eps as in `control_signs`.  Same numbers as multiplying out `control_signs`, computed
    by counting: bit j of the hash, flipped where lam_n is -1, is set exactly where the product
    is -1."""
    if not 1 <= count <= 64:
        raise ValueError("count must be between 1 and 64")
    z = splitmix64_array(values, seed)
    as_bytes = z.view(np.uint8)
    flip = (lam_n < 0).view(np.uint8) * np.uint8(255)
    members = values.size // width
    out = np.empty((width, count), dtype=np.int64)
    for b in range((count + 7) // 8):
        negative = np.unpackbits(as_bytes[b::8] ^ flip, bitorder="little")
        counts = class_sums(negative, 8 * width).reshape(width, 8)
        cols = min(8, count - 8 * b)
        out[:, 8 * b:8 * b + cols] = members - 2 * counts[:, :cols]
    # a zero of lam_n (only lambda(0)) must contribute 0; the count above took it for +1
    for i in np.flatnonzero(lam_n == 0):
        out[i % width] -= control_signs(values[i:i + 1], seed, count)[0]
    return out


# ---------------------------------------------------------------------------
# the correlation sums
# ---------------------------------------------------------------------------

def step_array(x: np.ndarray, a: int, c: int, work=None) -> np.ndarray:
    """One step on a non-negative int64 array, in place.  `work` may hold two scratch arrays
    of the same shape."""
    y, odd = work if work is not None else (np.empty_like(x), np.empty_like(x))
    np.multiply(x, a - 1, out=y)
    y += c
    np.bitwise_and(x, 1, out=odd)
    y *= odd                                      # (a - 1) x + c for odd x, 0 for even x
    x += y
    x >>= 1
    return x


def growth_bound(a: int, k: int, n: int) -> int:
    """An upper bound for T^k(m) over 0 <= m < n, valid for the three maps in MAPS
    (for odd steps (a m + c)/2 with c <= a - 2: T(m) + 1 <= (a/2)(m + 1))."""
    return (a ** k * n) >> k


def expected_overflow(a: int, k: int, n: int, limit: int) -> float:
    """Estimate of the number of m < n with T^k(m) > limit.  A class modulo 2^k with s odd
    steps sends m to about a^s m / 2^k, and C(k, s) of the 2^k classes have s odd steps."""
    total = 0.0
    for s in range(k + 1):
        threshold = limit * 2 ** k / a ** s
        if n > threshold:
            total += comb(k, s) / 2 ** k * (n - threshold)
    return total


def choose_n(a: int, k: int, limit: int, n_max: int, n_min: int, cap: float) -> int:
    """The largest power of two N <= n_max for which at most about `cap` values T^k(n), n < N,
    fall above the table; never below n_min."""
    n = n_max
    while n > n_min and expected_overflow(a, k, n, limit) > cap:
        n //= 2
    return n


def measure(a: int, c: int, n_by_k: dict[int, int], lam: np.ndarray, *,
            checkpoints=(), seeds: int = 0, seed: int = SEED, chunk: int = CHUNK,
            primes: list[int] | None = None) -> dict[int, dict]:
    """For each k in n_by_k, with N = n_by_k[k] a multiple of 2^k:

      class_sums[r]   = sum of lambda(n) lambda(T^k n) over n < N with n = r mod 2^k
      checkpoints[N'] = the same array for n < N', for each N' in `checkpoints` that is a
                        multiple of 2^k and at most N
      control[r, j]   = sum of lambda(n) eps_j(T^k n) over the same n  (j < seeds)
      overflow        = how many T^k(n) were above the table and went to `liouville_direct`

    `lam` is the table from `liouville_sieve`; it must cover every n < N.  T is the map with
    odd step (a n + c)/2.
    """
    ks = sorted(n_by_k)
    if not ks:
        return {}
    limit = lam.size - 1
    n_top = max(n_by_k.values())
    if chunk % (1 << ks[-1]):
        raise ValueError("chunk must be a multiple of 2^k for every k")
    for k, n in n_by_k.items():
        if k < 0 or n <= 0 or n % (1 << k):
            raise ValueError("N must be a positive multiple of 2^k")
    if n_top - 1 > limit:
        raise ValueError("the lambda table must cover every n < N")
    worst = max(growth_bound(a, k, n) for k, n in n_by_k.items())
    if primes is None and worst > limit:
        primes = small_primes(isqrt(worst) + 1)

    out = {}
    marks = {}
    for k in ks:
        width = 1 << k
        out[k] = {"class_sums": np.zeros(width, dtype=np.int64),
                  "checkpoints": {},
                  "control": np.zeros((width, seeds), dtype=np.int64),
                  "overflow": 0}
        marks[k] = sorted(cp for cp in set(checkpoints) if 0 < cp <= n_by_k[k] and cp % width == 0)

    for lo in range(0, n_top, chunk):
        hi = min(lo + chunk, n_top)
        x = np.arange(lo, hi, dtype=np.int64)
        work = (np.empty_like(x), np.empty_like(x))
        lam_n = lam[lo:hi]
        done = 0
        for k in ks:
            if n_by_k[k] <= lo:
                continue
            for _ in range(k - done):
                step_array(x, a, c, work)
            done = k
            m = min(hi, n_by_k[k]) - lo
            xv = x[:m]
            above = (np.flatnonzero(xv > limit) if growth_bound(a, k, lo + m) > limit
                     else np.zeros(0, dtype=np.int64))
            if above.size:
                lam_x = lam[np.minimum(xv, limit)]
                lam_x[above] = liouville_direct(xv[above], primes)
                out[k]["overflow"] += int(above.size)
            else:
                lam_x = lam[xv]
            prod = lam_n[:m] * lam_x
            width = 1 << k
            row = out[k]
            for cp in marks[k]:
                if lo < cp <= lo + m:
                    row["checkpoints"][cp] = row["class_sums"] + class_sums(prod[:cp - lo], width)
            row["class_sums"] += class_sums(prod, width)
            if seeds:
                row["control"] += control_class_sums(xv, lam_n[:m], width, seed, seeds)
    return out


def correlation(a: int, c: int, k: int, n: int, lam: np.ndarray, **kwargs) -> int:
    """S_k(n) = sum over 1 <= m < n of lambda(m) lambda(T^k m), n a multiple of 2^k."""
    return int(measure(a, c, {k: n}, lam, **kwargs)[k]["class_sums"].sum())


def main_term(k: int, n: int) -> int:
    """(-1)^k (M - 1) with N = 2^k M: the exact contribution of the multiples of 2^k."""
    return (-1) ** k * (n // (1 << k) - 1)


# ---------------------------------------------------------------------------
# claims 1 and 2, exact
# ---------------------------------------------------------------------------

def verify_claim_1(k_max: int = 12, m_max: int = 1000, a: int = 3, c: int = 1) -> dict:
    """For 1 <= k <= k_max and 1 <= m <= m_max, n = 2^k m:  T^k(n) = m and
    lambda(n) lambda(T^k n) = (-1)^k.  Exact integers, lambda by trial division."""
    checked, failures = 0, []
    for k in range(1, k_max + 1):
        for m in range(1, m_max + 1):
            n = (1 << k) * m
            image = iterate(n, k, a, c)
            checked += 1
            if image != m or liouville_slow(n) * liouville_slow(image) != (-1) ** k:
                failures.append([k, n])
    return {"k_max": k_max, "m_max": m_max, "checked": checked,
            "failures": len(failures), "first_failures": failures[:10]}


def verify_claim_2(k_max: int = 12, t_max: int = 20, a: int = 3, c: int = 1) -> dict:
    """For 1 <= k <= k_max and 0 < r < 2^k, with s = odd_steps(r, k) and d = T^k(r):

      (form)   T^k(2^k t + r) = a^s t + d            for t = 0, ..., t_max
      (odd)    s >= 1
      (carry)  2^k d - a^s r has the sign of c       (> 0 for 3x + 1 and 5x + 1, < 0 for 3x - 1)

    Exact integers."""
    classes = checked = 0
    bad = {"form": [], "odd": [], "carry": []}
    for k in range(1, k_max + 1):
        for r in range(1, 1 << k):
            s = odd_steps(r, k, a, c)
            d = iterate(r, k, a, c)
            classes += 1
            if s < 1:
                bad["odd"].append([k, r])
            carry = (1 << k) * d - a ** s * r
            if carry * c <= 0:
                bad["carry"].append([k, r])
            for t in range(t_max + 1):
                checked += 1
                if iterate((1 << k) * t + r, k, a, c) != a ** s * t + d:
                    bad["form"].append([k, r, t])
    return {"k_max": k_max, "t_max": t_max, "classes": classes, "checked": checked,
            "carry_sign": "positive" if c > 0 else "negative",
            "failures": {key: len(val) for key, val in bad.items()},
            "first_failures": {key: val[:10] for key, val in bad.items()}}


# ---------------------------------------------------------------------------
# self-check of the sieve
# ---------------------------------------------------------------------------

def sieve_self_check(lam: np.ndarray, trial_limit: int = 100_000, samples: int = 20_000) -> dict:
    limit = lam.size - 1
    out = {"limit": limit}

    top = min(trial_limit, limit)
    wrong = [n for n in range(top + 1) if int(lam[n]) != liouville_slow(n)]
    out["trial_division"] = {"limit": top, "mismatches": len(wrong), "first_mismatches": wrong[:10]}

    summatory = {}
    for e, expected in REFERENCE_SUMMATORY.items():
        if 10 ** e <= limit:
            got = int(lam[1:10 ** e + 1].sum(dtype=np.int64))
            summatory[f"1e{e}"] = {"computed": got, "expected": expected, "ok": got == expected}
    out["summatory"] = summatory

    # least n >= 2 with L(n) > 0
    running, first = 0, None
    block = 1 << 22
    for lo in range(0, limit + 1, block):
        partial = np.cumsum(lam[lo:lo + block], dtype=np.int32)
        partial += running
        running = int(partial[-1])
        hits = np.flatnonzero(partial > 0)
        if lo == 0:
            hits = hits[hits >= 2]
        if hits.size:
            first = lo + int(hits[0])
            break
    polya = {"first_n_at_least_2_with_L_positive": first, "expected": POLYA_FIRST_POSITIVE,
             "searched_to": limit}
    if limit >= POLYA_FIRST_POSITIVE:
        polya["ok"] = first == POLYA_FIRST_POSITIVE
    else:
        polya["ok"] = first is None
        polya["note"] = "table ends before the expected first positive value; none should appear"
    out["polya"] = polya

    rng = np.random.default_rng(SEED)
    values = rng.integers(max(1, limit // 2), limit + 1, size=samples)
    differ = int(np.count_nonzero(lam[values] != liouville_direct(values)))
    out["sieve_against_trial_division_at_random_large_n"] = {
        "samples": samples, "range": [max(1, limit // 2), limit], "mismatches": differ}

    out["ok"] = (not wrong and differ == 0 and polya["ok"]
                 and all(entry["ok"] for entry in summatory.values()))
    return out


# ---------------------------------------------------------------------------
# the report
# ---------------------------------------------------------------------------

def summarise_row(name: str, k: int, n: int, result: dict, seeds: int) -> dict:
    width = 1 << k
    m = n // width
    sums = result["class_sums"]
    s_total = int(sums.sum())
    main = main_term(k, n)
    dev = s_total - main
    row = {
        "map": name, "k": k, "log2_N": n.bit_length() - 1, "N": n, "M": m,
        "S": s_total, "main_term": main, "D": dev,
        "D_over_sqrt_N": dev / sqrt(n),
        "S_over_N": s_total / n, "prediction": (-1) ** k / width,
        "abs_error": abs(s_total / n - (-1) ** k / width),
        "zero_class_sum": int(sums[0]),
        "zero_class_is_exactly_main_term": int(sums[0]) == main,
        "values_above_table": result["overflow"],
    }
    z = sums[1:] / sqrt(m)                       # the classes r != 0 each have M members
    worst = int(np.argmax(np.abs(z))) + 1
    row["nonzero_classes"] = {
        "count": width - 1, "size_each": m,
        "rms_sum_over_sqrt_size": float(np.sqrt(np.mean(z ** 2))),
        "max_abs_sum_over_sqrt_size": float(np.abs(z).max()),
        "max_at_r": worst,
        "max_abs_ratio": float(np.abs(sums[1:]).max() / m),
    }
    row["checkpoints"] = []
    for cp in sorted(result["checkpoints"]):
        cp_sum = int(result["checkpoints"][cp].sum())
        cp_dev = cp_sum - main_term(k, cp)
        row["checkpoints"].append({
            "log2_N": cp.bit_length() - 1, "N": cp, "S": cp_sum, "main_term": main_term(k, cp),
            "D": cp_dev, "D_over_sqrt_N": cp_dev / sqrt(cp), "S_over_N": cp_sum / cp})
    if seeds:
        control = result["control"]
        dev_c = control[1:].sum(axis=0)          # the same n as D: not divisible by 2^k
        scaled = dev_c / sqrt(n)
        zc = control[1:] / sqrt(m)
        row["control"] = {
            "seeds": seeds,
            "D_over_sqrt_N": [float(v) for v in scaled],
            "mean_abs_D_over_sqrt_N": float(np.mean(np.abs(scaled))),
            "rms_D_over_sqrt_N": float(np.sqrt(np.mean(scaled ** 2))),
            "max_abs_D_over_sqrt_N": float(np.abs(scaled).max()),
            "expected_rms_for_independent_signs": sqrt(1 - 1 / width),
            "classes_rms_sum_over_sqrt_size": float(np.sqrt(np.mean(zc ** 2))),
            "classes_max_abs_sum_over_sqrt_size": float(np.abs(zc).max()),
            "zero_class_sum_over_sqrt_size": [float(v) for v in control[0] / sqrt(max(m - 1, 1))],
        }
    return row


def class_rows(name: str, k: int, n: int, result: dict, seeds: int) -> list[dict]:
    a, c = MAPS[name]
    width = 1 << k
    m = n // width
    rows = []
    for r in range(width):
        size = m - 1 if r == 0 else m            # n = 0 is not in the sum
        total = int(result["class_sums"][r])
        s = odd_steps(r, k, a, c)
        d = iterate(r, k, a, c)
        entry = {
            "map": name, "k": k, "r": r, "odd_steps": s, "image_of_r": d,
            "form": f"{width}t+{r} -> {a ** s}t+{d}",
            "N": n, "size": size, "sum": total, "ratio": total / size,
            "sum_over_sqrt_size": total / sqrt(size),
            "sum_at_checkpoints": {str(cp.bit_length() - 1): int(arr[r])
                                   for cp, arr in sorted(result["checkpoints"].items())},
        }
        if seeds:
            zc = result["control"][r] / sqrt(size)
            entry["control_sum_over_sqrt_size"] = [float(v) for v in zc]
            entry["control_rms_sum_over_sqrt_size"] = float(np.sqrt(np.mean(zc ** 2)))
        rows.append(entry)
    return rows


def print_tables(report: dict) -> None:
    check = report["sieve_check"]
    print("sieve self-check (table to %d)" % check["limit"])
    td = check["trial_division"]
    print("  against plain trial division, n <= %d: %d mismatches" % (td["limit"], td["mismatches"]))
    for key, entry in check["summatory"].items():
        flag = "ok" if entry["ok"] else "*** MISMATCH ***"
        print("  L(%s) = %d   expected %d   %s" % (key, entry["computed"], entry["expected"], flag))
    polya = check["polya"]
    print("  least n >= 2 with L(n) > 0: %s   expected %d   %s"
          % (polya["first_n_at_least_2_with_L_positive"], polya["expected"],
             "ok" if polya["ok"] else "*** MISMATCH ***"))
    rnd = check["sieve_against_trial_division_at_random_large_n"]
    print("  sieve against numpy trial division at %d random n in [%d, %d]: %d mismatches"
          % (rnd["samples"], rnd["range"][0], rnd["range"][1], rnd["mismatches"]))
    if not check["ok"]:
        print("  *** THE SIEVE SELF-CHECK FAILED: do not use the numbers below ***")

    print()
    print("claims 1 and 2, exact integers")
    for name, entry in report["claims"].items():
        one, two = entry["claim_1"], entry["claim_2"]
        print("  %-5s claim 1: k <= %d, m <= %d: %d checked, %d failures"
              % (name, one["k_max"], one["m_max"], one["checked"], one["failures"]))
        print("        claim 2: k <= %d, t <= %d: %d classes, %d values; failures form %d, "
              "odd step %d, carry sign (%s) %d"
              % (two["k_max"], two["t_max"], two["classes"], two["checked"],
                 two["failures"]["form"], two["failures"]["odd"], two["carry_sign"],
                 two["failures"]["carry"]))

    print()
    print("S_k(N) = sum_{1<=n<N} lambda(n) lambda(T^k n);  main = (-1)^k (M-1), N = 2^k M;  D = S - main")
    header = ("%-5s %2s %5s %10s %10s %8s %8s %11s %11s %9s | %8s %8s %8s"
              % ("map", "k", "log2N", "S", "main", "D", "D/sqrtN", "S/N", "(-1)^k/2^k", "above",
                 "ctl mean", "ctl rms", "ctl max"))
    print(header)
    for row in report["rows"]:
        ctl = row.get("control")
        tail = ("%8.3f %8.3f %8.3f" % (ctl["mean_abs_D_over_sqrt_N"], ctl["rms_D_over_sqrt_N"],
                                       ctl["max_abs_D_over_sqrt_N"])) if ctl else ""
        flag = "" if row["zero_class_is_exactly_main_term"] else "  *** class 0 is not the main term ***"
        print("%-5s %2d %5d %10d %10d %8d %8.3f %11.7f %11.7f %9d | %s%s"
              % (row["map"], row["k"], row["log2_N"], row["S"], row["main_term"], row["D"],
                 row["D_over_sqrt_N"], row["S_over_N"], row["prediction"],
                 row["values_above_table"], tail, flag))
    print("  ('above' = values T^k(n) above the table, done by trial division;"
          " ctl = |D|/sqrtN for the control, over %d seeds)" % report["meta"]["control_seeds"])

    print()
    print("D/sqrtN at intermediate N (columns: log2 N)")
    for row in report["rows"]:
        cells = " ".join("%d:%+.2f" % (cp["log2_N"], cp["D_over_sqrt_N"]) for cp in row["checkpoints"])
        print("  %-5s k=%d  %s" % (row["map"], row["k"], cells))

    print()
    print("classes r mod 2^k, k <= 3   (size = members with 1 <= n < N)")
    print("%-5s %2s %2s %-18s %9s %9s %11s %9s %9s"
          % ("map", "k", "r", "form", "size", "sum", "sum/size", "sum/sqrt", "ctl rms"))
    for entry in report["classes"]:
        print("%-5s %2d %2d %-18s %9d %9d %+11.7f %+9.3f %9s"
              % (entry["map"], entry["k"], entry["r"], entry["form"], entry["size"], entry["sum"],
                 entry["ratio"], entry["sum_over_sqrt_size"],
                 "%.3f" % entry["control_rms_sum_over_sqrt_size"]
                 if "control_rms_sum_over_sqrt_size" in entry else ""))

    print()
    summary = report["summary"]
    for name, entry in summary["by_map"].items():
        print("  %-5s rms D/sqrtN over k: lambda %.3f, control %.3f;  max |D|/sqrtN: lambda %.3f, control %.3f;"
              "  rms over all classes r != 0 of sum/sqrt(size): lambda %.3f, control %.3f"
              % (name, entry["rms_D_over_sqrt_N"], entry["control_rms_D_over_sqrt_N"],
                 entry["max_abs_D_over_sqrt_N"], entry["control_max_abs_D_over_sqrt_N"],
                 entry["classes_rms_sum_over_sqrt_size"], entry["control_classes_rms_sum_over_sqrt_size"]))
    print("  largest |S/N - (-1)^k/2^k| over all rows: %.3e" % summary["max_abs_error"])


def peak_memory_mb() -> float | None:
    """Peak resident memory of this process in MiB, if the platform will say."""
    try:
        import psutil
        peak = getattr(psutil.Process().memory_info(), "peak_wset", None)   # Windows
        if peak:
            return round(peak / 2 ** 20, 1)
    except ImportError:
        pass
    try:
        import resource
        return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)   # Linux: KiB
    except ImportError:
        return None


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--limit-log2", type=int, default=30, help="lambda table covers [0, 2^this]")
    parser.add_argument("--n-max-log2", type=int, default=26, help="largest N is 2^this")
    parser.add_argument("--n-min-log2", type=int, default=22, help="no row uses N below 2^this")
    parser.add_argument("--first-checkpoint-log2", type=int, default=16)
    parser.add_argument("--k-max", type=int, default=8)
    parser.add_argument("--class-k-max", type=int, default=3, help="per-class rows for k up to this")
    parser.add_argument("--seeds", type=int, default=16, help="number of control sign sequences")
    parser.add_argument("--overflow-cap", type=float, default=150_000,
                        help="most values allowed above the table before N is halved")
    parser.add_argument("--claims-k-max", type=int, default=12)
    parser.add_argument("--out", type=Path, default=RESULTS)
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    t_start = time.perf_counter()
    limit = 1 << args.limit_log2
    n_max, n_min = 1 << args.n_max_log2, 1 << args.n_min_log2
    timings = {}

    t0 = time.perf_counter()
    lam = liouville_sieve(limit)
    timings["sieve_seconds"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    check = sieve_self_check(lam)
    timings["sieve_check_seconds"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    claims = {name: {"claim_1": verify_claim_1(args.claims_k_max, a=a, c=c),
                     "claim_2": verify_claim_2(args.claims_k_max, a=a, c=c)}
              for name, (a, c) in MAPS.items()}
    timings["claims_seconds"] = time.perf_counter() - t0

    rows, classes = [], []
    summary = {"by_map": {}}
    for name, (a, c) in MAPS.items():
        t0 = time.perf_counter()
        n_by_k = {k: choose_n(a, k, limit, n_max, n_min, args.overflow_cap)
                  for k in range(1, args.k_max + 1)}
        marks = [1 << e for e in range(args.first_checkpoint_log2, args.n_max_log2 + 1)]
        results = measure(a, c, n_by_k, lam, checkpoints=marks, seeds=args.seeds)
        map_rows = [summarise_row(name, k, n_by_k[k], results[k], args.seeds) for k in sorted(n_by_k)]
        rows.extend(map_rows)
        for k in sorted(n_by_k):
            if k <= args.class_k_max:
                classes.extend(class_rows(name, k, n_by_k[k], results[k], args.seeds))
        devs = np.array([row["D_over_sqrt_N"] for row in map_rows])
        z_all = np.concatenate([results[k]["class_sums"][1:] / sqrt(n_by_k[k] >> k) for k in n_by_k])
        entry = {
            "rms_D_over_sqrt_N": float(np.sqrt(np.mean(devs ** 2))),
            "max_abs_D_over_sqrt_N": float(np.abs(devs).max()),
            "classes_rms_sum_over_sqrt_size": float(np.sqrt(np.mean(z_all ** 2))),
            "classes_counted": int(z_all.size),
        }
        if args.seeds:
            ctl = np.array([row["control"]["D_over_sqrt_N"] for row in map_rows])
            zc_all = np.concatenate([(results[k]["control"][1:] / sqrt(n_by_k[k] >> k)).ravel()
                                     for k in n_by_k])
            entry.update({
                "control_rms_D_over_sqrt_N": float(np.sqrt(np.mean(ctl ** 2))),
                "control_mean_abs_D_over_sqrt_N": float(np.mean(np.abs(ctl))),
                "control_max_abs_D_over_sqrt_N": float(np.abs(ctl).max()),
                "control_classes_rms_sum_over_sqrt_size": float(np.sqrt(np.mean(zc_all ** 2))),
            })
        summary["by_map"][name] = entry
        timings[f"measure_{name}_seconds"] = time.perf_counter() - t0
    summary["max_abs_error"] = max(row["abs_error"] for row in rows)
    summary["all_zero_classes_exact"] = all(row["zero_class_is_exactly_main_term"] for row in rows)
    timings["total_seconds"] = time.perf_counter() - t_start

    report = {
        "meta": {
            "script": "research/openai-math-results/scripts/liouville_step.py",
            "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
            "python": platform.python_version(), "numpy": np.__version__,
            "peak_memory_mb": peak_memory_mb(),
            "lambda_table_limit": limit, "n_max": n_max, "n_min": n_min, "k_max": args.k_max,
            "overflow_cap": args.overflow_cap, "chunk": CHUNK,
            "control_seeds": args.seeds, "control_seed": SEED,
            "control": "eps_j(m) = +1/-1 by bit j of SplitMix64(seed + m*gamma); "
                       "control D = sum of lambda(n) eps_j(T^k n) over n < N not divisible by 2^k",
            "definition": "S_k(N) = sum_{1 <= n < N} lambda(n) lambda(T^k n); N = 2^k M; "
                          "main_term = (-1)^k (M - 1); D = S - main_term",
            "maps": {name: f"odd n -> ({a}n{c:+d})/2, even n -> n/2" for name, (a, c) in MAPS.items()},
        },
        "sieve_check": check,
        "claims": claims,
        "rows": rows,
        "classes": classes,
        "summary": summary,
        "timings": {key: round(val, 2) for key, val in timings.items()},
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=1), encoding="utf-8")

    print_tables(report)
    print()
    print("timings (s):", ", ".join(f"{key.replace('_seconds', '')} {val:.1f}" for key, val in timings.items()))
    print("peak memory (MiB):", report["meta"]["peak_memory_mb"])
    print("wrote", args.out)
    failed = (not check["ok"] or not summary["all_zero_classes_exact"]
              or any(entry["claim_1"]["failures"] or any(entry["claim_2"]["failures"].values())
                     for entry in claims.values()))
    if failed:
        print("*** AT LEAST ONE EXACT CHECK FAILED: see above ***")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
