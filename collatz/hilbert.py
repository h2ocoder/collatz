"""Hilbert-curve layouts of the integers, parity vectors, and the pair chain.

Small, dependency-light versions of the tools developed in
research/hilbert-trajectories (see its 00 Index.md).  Everything here uses the
Terras map

    T(n) = n/2 (n even),  (3n+1)/2 (n odd),

so one odd step counts as one step.  A dropping time of j Terras steps with s
odd steps is the Collatz-step dropping time j + s of `collatz.core`.

Three things are provided:

* the Hilbert curve as a map between an index and a cell (`hilbert_d2xy`,
  `hilbert_xy2d`) and three ways of laying the residues mod 2^k along it
  (`layout_index`, `layout_xy`): natural order, 2-adic order (bits reversed)
  and parity order (the parity vector as the address);
* the parity-vector map Q_k and its inverse by Bernstein's formula
  (`parity_vector`, `parity_vector_inverse`), and Terras's coefficient
  stopping time (`coefficient_stopping_time`);
* the pair chain: the relative position of the orbits of n and n + delta is
  an affine map y = 3^d x + c, and (d, c) evolves by `pair_step`.
"""
from __future__ import annotations

from fractions import Fraction

import pandas as pd

LAYOUTS = ("natural", "2-adic", "parity")


def terras_step(n: int) -> int:
    """One Terras step.  Defined for every integer (negative ones included)."""
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


# ---------------------------------------------------------------------------
# Hilbert curve
# ---------------------------------------------------------------------------

def hilbert_d2xy(order: int, d: int) -> tuple[int, int]:
    """Cell (x, y) of index d on the Hilbert curve of the given order.

    The curve fills a 2^order x 2^order grid; 0 <= d < 4^order.
    Example: [hilbert_d2xy(1, d) for d in range(4)] == [(0,0), (0,1), (1,1), (1,0)]
    """
    if not 0 <= d < 4 ** order:
        raise ValueError("d out of range")
    x = y = 0
    s = 1
    for _ in range(order):
        rx = (d >> 1) & 1
        ry = (d ^ rx) & 1
        if ry == 0:
            if rx == 1:
                x, y = s - 1 - x, s - 1 - y
            x, y = y, x
        x += s * rx
        y += s * ry
        d >>= 2
        s <<= 1
    return x, y


def hilbert_xy2d(order: int, x: int, y: int) -> int:
    """Inverse of `hilbert_d2xy`."""
    d = 0
    s = 1 << (order - 1)
    while s > 0:
        rx = 1 if x & s else 0
        ry = 1 if y & s else 0
        d += s * s * ((3 * rx) ^ ry)
        x &= s - 1
        y &= s - 1
        if ry == 0:
            if rx == 1:
                x, y = s - 1 - x, s - 1 - y
            x, y = y, x
        s >>= 1
    return d


def bit_reverse(v: int, k: int) -> int:
    """Reverse the low k bits of v."""
    r = 0
    for i in range(k):
        r = (r << 1) | ((v >> i) & 1)
    return r


# ---------------------------------------------------------------------------
# Parity vectors
# ---------------------------------------------------------------------------

def parity_vector(n: int, k: int) -> int:
    """Q_k(n): the first k parities of the Terras orbit of n, as an integer
    whose bit i is the parity of T^i(n).

    Q_k is a bijection of Z/2^k (Terras 1976, Everett 1977) and Q_k(n) mod 2^j
    depends only on n mod 2^j.
    Example: parity_vector(3, 4) == 0b0011   (3 -> 5 -> 8 -> 4: odd, odd, even, even)
    """
    p = 0
    for i in range(k):
        if n & 1:
            p |= 1 << i
            n = (3 * n + 1) >> 1
        else:
            n >>= 1
    return p


def parity_vector_inverse(p: int, k: int) -> int:
    """The residue mod 2^k whose parity vector is p (Bernstein 1994):
    for p = sum 2^(d_i),  n = - sum_i 3^-(i+1) 2^(d_i)  (mod 2^k)."""
    mod = 1 << k
    inv3 = pow(3, -1, mod) if k > 0 else 0
    acc, w = 0, inv3
    for d in range(k):
        if (p >> d) & 1:
            acc = (acc + w * (1 << d)) % mod
            w = (w * inv3) % mod
    return (-acc) % mod


def coefficient_stopping_time(n: int, max_steps: int = 100_000):
    """Terras's coefficient stopping time: the least j >= 1 with 3^o < 2^j,
    where o counts odd steps among the first j.  Returns (j, o), or
    (None, None) if the coefficient stays above 1 for max_steps steps.

    It depends only on the parity vector, so it is defined for every integer
    and is constant on n + 2^j Z.  For 2 <= n < 2^24 it equals the true
    stopping time (first j with T^j(n) < n); whether it always does is
    Terras's coefficient stopping time conjecture.
    Example: coefficient_stopping_time(27) == (59, 37);
             coefficient_stopping_time(-1) == (None, None) for any max_steps.
    """
    o = 0
    p3 = 1
    for j in range(1, max_steps + 1):
        if n & 1:
            o += 1
            p3 *= 3
            n = (3 * n + 1) >> 1
        else:
            n >>= 1
        if p3 < (1 << j):
            return j, o
    return None, None


# ---------------------------------------------------------------------------
# Layouts
# ---------------------------------------------------------------------------

def layout_index(n: int, k: int, layout: str = "2-adic") -> int:
    """Hilbert index of the residue n mod 2^k under one of three layouts.

    natural : the residue itself (high bits are coarse)
    2-adic  : the residue with its k bits reversed (low bits are coarse)
    parity  : the parity vector Q_k(n) with its bits reversed
    """
    r = n % (1 << k)
    if layout == "natural":
        return r
    if layout == "2-adic":
        return bit_reverse(r, k)
    if layout == "parity":
        return bit_reverse(parity_vector(r, k), k)
    raise ValueError(f"layout must be one of {LAYOUTS}")


def layout_xy(n: int, k: int, layout: str = "2-adic") -> tuple[int, int]:
    """Cell of n mod 2^k on the Hilbert curve of order k/2 (k must be even)."""
    if k % 2:
        raise ValueError("k must be even")
    return hilbert_d2xy(k // 2, layout_index(n, k, layout))


def classify_range(start: int, end: int, k: int = 16) -> pd.DataFrame:
    """Hilbert-layout data for every integer in [start, end).

    Columns: n, tau (coefficient stopping time, Terras steps), odd_steps,
    decided (tau <= k: the class is fixed by the low k bits), parity_vector
    (first k parities as an integer), and the Hilbert index of n mod 2^k in
    the natural, 2-adic and parity layouts.
    """
    rows = []
    for n in range(start, end):
        tau, odd = coefficient_stopping_time(n)
        rows.append({
            "n": n,
            "tau": tau,
            "odd_steps": odd,
            "decided": tau is not None and tau <= k,
            "parity_vector": parity_vector(n, k),
            "idx_natural": layout_index(n, k, "natural"),
            "idx_2adic": layout_index(n, k, "2-adic"),
            "idx_parity": layout_index(n, k, "parity"),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# The pair chain
# ---------------------------------------------------------------------------

def pair_step(d: int, c: int, x_odd: bool) -> tuple[int, int]:
    """One step of the relative state of two orbits.

    The two iterates satisfy y = 3^d x + c with d >= 0 (and c >= 0 when d = 0;
    the orbits swap names when needed).  Given the parity of x the new state is

        c even, x even -> (d,   c/2)
        c even, x odd  -> (d,   (3c + 1 - 3^d)/2)
        c odd,  x even -> (d+1, (3c + 1)/2)
        c odd,  x odd  -> (d-1, (c - 3^(d-1))/2)     [d = 0: (1, (1 - 3c)/2)]

    (0, 0) is absorbing: the orbits have merged.
    """
    if d < 0 or (d == 0 and c < 0):
        raise ValueError("state must have d >= 0, and c >= 0 when d = 0")
    if c % 2 == 0:
        nd, nc = (d, c // 2) if not x_odd else (d, (3 * c + 1 - 3 ** d) // 2)
    elif not x_odd:
        nd, nc = d + 1, (3 * c + 1) // 2
    elif d == 0:
        nd, nc = 1, (1 - 3 * c) // 2
    else:
        nd, nc = d - 1, (c - 3 ** (d - 1)) // 2
    if nd == 0 and nc < 0:
        nc = -nc
    return nd, nc


def pair_states(n: int, delta: int, steps: int) -> list[tuple[int, int]]:
    """Relative states (d, c) of the orbits of n and n + delta, computed from
    the two orbits themselves: step 0 is (0, |delta|).

    Example: pair_states(1004, 1, 3) == [(0, 1), (1, 2), (1, 1), (0, 0)]
    """
    x, y = n, n + delta
    sx = sy = 0
    out = []
    for _ in range(steps + 1):
        d = sy - sx
        if d > 0:
            out.append((d, y - 3 ** d * x))
        elif d < 0:
            out.append((-d, x - 3 ** (-d) * y))
        else:
            out.append((0, abs(y - x)))
        sx += x & 1
        sy += y & 1
        x, y = terras_step(x), terras_step(y)
    return out


def pair_merge_probability(delta: int, steps: int) -> list[Fraction]:
    """Exact probability that the pair chain started at (0, |delta|) has been
    absorbed at (0, 0) within j steps, for j = 0..steps.

    Entry j is the natural density of integers n for which the orbits of n
    and n + delta coincide at step j for a whole residue class mod 2^j.
    The state space grows with j, so keep steps below about 24.
    Example: pair_merge_probability(1, 5)[3:] == [1/8, 3/16, 1/4]
    """
    cur = {(0, abs(delta)): Fraction(1)}
    absorbed = Fraction(0)
    out = [Fraction(1) if delta == 0 else Fraction(0)]
    half = Fraction(1, 2)
    for _ in range(steps):
        nxt: dict[tuple[int, int], Fraction] = {}
        for (d, c), m in cur.items():
            if (d, c) == (0, 0):
                absorbed += m
                continue
            for x_odd in (False, True):
                s = pair_step(d, c, x_odd)
                if s == (0, 0):
                    absorbed += m * half
                else:
                    nxt[s] = nxt.get(s, Fraction(0)) + m * half
        cur = nxt
        out.append(absorbed)
    return out
