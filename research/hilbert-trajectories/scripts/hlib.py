"""Shared library for the Hilbert-trajectories research thread.

Conventions (used by every script in this folder)
--------------------------------------------------
* T is the Terras ("shortened") map:  T(n) = n/2 (n even), (3n+1)/2 (n odd).
  One odd Terras step = two Collatz steps, so a dropping time of j Terras
  steps with s odd steps is the repo's Collatz dropping time k = j + s.
* Parity vector Q_k(n) = (n, T n, ..., T^{k-1} n) mod 2, stored as an integer
  P = sum_i p_i 2^i  (bit i = parity at step i).  Q_k is a bijection of
  Z/2^k (Terras 1976, Everett 1977) and Q_k(n) mod 2^j depends only on
  n mod 2^j: it is a 2-adic isometry / automorphism of the binary tree.
* Coefficient stopping time tau(n) (Terras): least j >= 1 with 3^{o_j} < 2^j,
  o_j = number of odd steps among the first j.  It is a function of the
  parity vector alone.  "Dropping" in this thread means tau unless a script
  says it is checking the true stopping time sigma (first j with T^j n < n).
* Layouts.  A depth-k "2-adic address" of residue r mod 2^k is bitrev_k(r):
  bit 0 of r becomes the most significant bit, so 2-adic balls are dyadic
  intervals.  For k = 2m the address is then placed on the order-m Hilbert
  curve, so 2-adic balls of radius 2^-2i are squares of side 2^-i.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from numba import njit, prange

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

LOG2_3 = math.log2(3.0)
LOG3_2 = 1.0 / LOG2_3


# ---------------------------------------------------------------------------
# small utilities
# ---------------------------------------------------------------------------

def save_json(name: str, obj) -> Path:
    """Write results/<name>.json (numpy scalars/arrays converted)."""
    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        return o
    p = RESULTS / f"{name}.json"
    p.write_text(json.dumps(conv(obj), indent=1))
    return p


class Timer:
    def __init__(self, label=""):
        self.label = label

    def __enter__(self):
        self.t = time.time()
        return self

    def __exit__(self, *a):
        print(f"[{self.label}] {time.time() - self.t:.2f}s", flush=True)


# ---------------------------------------------------------------------------
# space-filling curves (vectorised, numpy)
# ---------------------------------------------------------------------------

def bitrev(x, nbits: int):
    """Reverse the low `nbits` bits of x (array or int)."""
    x = np.asarray(x, dtype=np.uint64)
    out = np.zeros_like(x)
    for i in range(nbits):
        out |= ((x >> np.uint64(i)) & np.uint64(1)) << np.uint64(nbits - 1 - i)
    return out


def hilbert_d2xy(order: int, d):
    """Hilbert index d in [0, 4^order) -> (x, y) in [0, 2^order)^2."""
    t = np.asarray(d, dtype=np.int64).copy()
    x = np.zeros_like(t)
    y = np.zeros_like(t)
    s = 1
    for _ in range(order):
        rx = (t >> 1) & 1
        ry = (t ^ rx) & 1
        # rotate the sub-square built so far
        flip = (ry == 0) & (rx == 1)
        x = np.where(flip, s - 1 - x, x)
        y = np.where(flip, s - 1 - y, y)
        swap = ry == 0
        x, y = np.where(swap, y, x), np.where(swap, x, y)
        x = x + s * rx
        y = y + s * ry
        t >>= 2
        s *= 2
    return x, y


def hilbert_xy2d(order: int, x, y):
    """Inverse of hilbert_d2xy."""
    x = np.asarray(x, dtype=np.int64).copy()
    y = np.asarray(y, dtype=np.int64).copy()
    d = np.zeros_like(x)
    s = 1 << (order - 1)
    while s > 0:
        rx = ((x & s) > 0).astype(np.int64)
        ry = ((y & s) > 0).astype(np.int64)
        d += s * s * ((3 * rx) ^ ry)
        # rotate
        flip = (ry == 0) & (rx == 1)
        x = np.where(flip, s - 1 - (x & (s - 1)), x & (s - 1))
        y = np.where(flip, s - 1 - (y & (s - 1)), y & (s - 1))
        swap = ry == 0
        x, y = np.where(swap, y, x), np.where(swap, x, y)
        s >>= 1
    return d


def morton_d2xy(order: int, d):
    """Z-order (Lebesgue) curve: de-interleave bits. x = odd bits, y = even bits."""
    d = np.asarray(d, dtype=np.int64)
    x = np.zeros_like(d)
    y = np.zeros_like(d)
    for i in range(order):
        y |= ((d >> (2 * i)) & 1) << i
        x |= ((d >> (2 * i + 1)) & 1) << i
    return x, y


def peano_d2xy(order: int, d):
    """Peano curve: index d in [0, 9^order) -> (x, y) in [0, 3^order)^2.

    Peano's 1890 formula on ternary digits t_1 t_2 ... t_{2m} (most
    significant first):  x_i = k^{t_2+t_4+...+t_{2i-2}}(t_{2i-1}),
    y_i = k^{t_1+t_3+...+t_{2i-1}}(t_{2i}),  k(t) = 2 - t.
    """
    d = np.asarray(d, dtype=np.int64)
    digs = []
    t = d.copy()
    for _ in range(2 * order):
        digs.append(t % 3)
        t //= 3
    digs = digs[::-1]  # most significant first: digs[0] = t_1
    x = np.zeros_like(d)
    y = np.zeros_like(d)
    sum_odd = np.zeros_like(d)   # t_1 + t_3 + ...
    sum_even = np.zeros_like(d)  # t_2 + t_4 + ...
    for i in range(order):
        a = digs[2 * i]       # t_{2i+1}
        b = digs[2 * i + 1]   # t_{2i+2}
        xi = np.where(sum_even % 2 == 0, a, 2 - a)
        sum_odd = sum_odd + a
        yi = np.where(sum_odd % 2 == 0, b, 2 - b)
        sum_even = sum_even + b
        x = x * 3 + xi
        y = y * 3 + yi
    return x, y


def digitrev(x, ndig: int, base: int):
    """Reverse the low `ndig` base-`base` digits of x."""
    x = np.asarray(x, dtype=np.int64).copy()
    out = np.zeros_like(x)
    for _ in range(ndig):
        out = out * base + x % base
        x //= base
    return out


def monna(x, nbits: int, base: int = 2):
    """Monna / radical-inverse map Z_p -> [0,1): digits reversed about the point."""
    return digitrev(x, nbits, base) / float(base ** nbits)


# ---------------------------------------------------------------------------
# Terras map, parity vectors, the conjugacy
# ---------------------------------------------------------------------------

def T(n: int) -> int:
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def parity_vector(n: int, k: int) -> int:
    """Q_k(n) as an integer (bit i = parity of T^i(n)). Exact, any integer n."""
    P = 0
    for i in range(k):
        if n & 1:
            P |= 1 << i
            n = (3 * n + 1) >> 1
        else:
            n >>= 1
    return P


def phi_closed_form(P: int, k: int) -> int:
    """Inverse of Q_k by Bernstein's formula: for P = sum 2^{d_i},
    Phi(P) = - sum_i 3^{-(i+1)} 2^{d_i}  (mod 2^k)."""
    mod = 1 << k
    inv3 = pow(3, -1, mod)
    acc = 0
    w = inv3
    for d in range(k):
        if (P >> d) & 1:
            acc = (acc + w * (1 << d)) % mod
            w = (w * inv3) % mod
    return (-acc) % mod


@njit(cache=True, parallel=True)
def q_table(k):
    """Q_k as a permutation table of Z/2^k (uint32/uint64 safe for k <= 30)."""
    N = 1 << k
    out = np.empty(N, dtype=np.int64)
    for r in prange(N):
        x = np.int64(r)
        P = 0
        for i in range(k):
            if x & 1:
                P |= 1 << i
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
        out[r] = P
    return out


@njit(cache=True, parallel=True)
def tk_table(k):
    """For every r < 2^k: (T^k(r), number of odd steps among the first k)."""
    N = 1 << k
    val = np.empty(N, dtype=np.int64)
    odd = np.empty(N, dtype=np.int32)
    for r in prange(N):
        x = np.int64(r)
        s = 0
        for i in range(k):
            if x & 1:
                s += 1
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
        val[r] = x
        odd[r] = s
    return val, odd


def need_table(jmax: int) -> np.ndarray:
    """need[j] = least o with 3^o > 2^j (exact big-int).  Survive at step j
    (coefficient still > 1) iff odd-count o_j >= need[j]."""
    need = np.zeros(jmax + 1, dtype=np.int32)
    o = 0
    for j in range(jmax + 1):
        while 3 ** o <= 2 ** j:
            o += 1
        need[j] = o
    need[0] = 0  # empty prefix: coefficient = 1, treated as surviving
    return need


@njit(cache=True, parallel=True)
def tau_sieve(N, need, jmax):
    """Coefficient stopping time tau(n) and odd count s(n) at the drop, n < N.

    tau = 0 marks 'not dropped within jmax steps'.  Uses int64 orbit values
    with an overflow guard (returns tau = -1 if the orbit exceeds 2^61).
    """
    tau = np.zeros(N, dtype=np.int32)
    sodd = np.zeros(N, dtype=np.int32)
    for n in prange(N):
        x = np.int64(n)
        o = 0
        for j in range(1, jmax + 1):
            if x & 1:
                o += 1
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
            if o < need[j]:
                tau[n] = j
                sodd[n] = o
                break
            if x > (1 << 61):
                tau[n] = -1
                break
    return tau, sodd


@njit(cache=True, parallel=True)
def sigma_sieve(N, jmax):
    """True stopping time sigma(n) (first j with T^j(n) < n), n >= 2, Terras steps."""
    sig = np.zeros(N, dtype=np.int32)
    for n in prange(2, N):
        x = np.int64(n)
        for j in range(1, jmax + 1):
            if x & 1:
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
            if x < n:
                sig[n] = j
                break
            if x > (1 << 61):
                sig[n] = -1
                break
    return sig


@njit(cache=True, parallel=True)
def total_stop_sieve(N, jmax):
    """Total stopping time (Terras steps to reach 1) for 1 <= n < N."""
    tot = np.zeros(N, dtype=np.int32)
    for n in prange(2, N):
        x = np.int64(n)
        j = 0
        while x != 1 and j < jmax:
            if x & 1:
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
            j += 1
            if x > (1 << 61):
                j = -1
                break
        tot[n] = j
    return tot


def tau_exact(n: int, jmax: int = 100000):
    """Exact coefficient stopping time for any integer n (Python ints).
    Returns (tau, s) or (None, None) if not dropped within jmax."""
    o = 0
    p3 = 1
    for j in range(1, jmax + 1):
        if n & 1:
            o += 1
            p3 *= 3
            n = (3 * n + 1) >> 1
        else:
            n >>= 1
        if p3 < (1 << j):
            return j, o
    return None, None
