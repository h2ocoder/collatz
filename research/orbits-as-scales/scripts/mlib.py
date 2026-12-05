"""Shared helpers for the orbits-as-scales thread.

Conventions (same as research/hilbert-trajectories/scripts/hlib.py)
--------------------------------------------------------------------
* T is the Terras map: T(n) = n/2 (n even), (3n+1)/2 (n odd).
* theta = log2(3).  In pitch (log2) an even step is one octave down and an
  odd step is one perfect fifth up, sharpened by log2(1 + 1/(3n)).
* sigma(n)  = number of Terras steps from n to 1 ("total stopping time").
  O(n), E(n) = how many of those steps are odd / even.
  D(n) = O(n) - E(n)  ("parity imbalance of the rest of the orbit").
  Exactly:  sigma(n) - mu*log2(n) = (mu - 1) * D(n) - mu * (detuning),
  mu = 1/(1 - theta/2), so D is the residual of the total stopping time
  about its trend, up to the (tiny) accumulated +1 detuning.
* A cell (k, s): parity words with k Terras steps, s of them odd.
  Interval of the cell 3^s/2^k; D(k, s) = 2^k - 3^s.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from numba import njit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# reuse the plotting style and curve helpers of the Hilbert thread
sys.path.insert(0, str(ROOT.parent / "hilbert-trajectories" / "scripts"))
import hstyle  # noqa: E402

THETA = math.log2(3.0)
MU = 1.0 / (1.0 - THETA / 2.0)          # Terras steps per bit, 4.8188...


def save_json(name: str, obj) -> Path:
    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        return o
    p = RESULTS / f"{name}.json"
    p.write_text(json.dumps(conv(obj), indent=1))
    print(f"wrote {p}", flush=True)
    return p


@njit(cache=True)
def stop_tables(N):
    """sigma[n], odd[n] for 1 <= n < N (Terras steps to 1 and how many are odd).

    Sequential with memo: follow n until it falls below n, then look up.
    """
    sig = np.zeros(N, dtype=np.int16)
    odd = np.zeros(N, dtype=np.int16)
    for n in range(2, N):
        x = np.int64(n)
        j = 0
        o = 0
        while x >= n:
            if x & 1:
                x = (3 * x + 1) >> 1
                o += 1
            else:
                x >>= 1
            j += 1
        sig[n] = j + sig[x]
        odd[n] = o + odd[x]
    return sig, odd


@njit(cache=True)
def _mix(x, seed):
    """splitmix64-style hash -> +1 / -1 (a fixed random sign for every integer)."""
    z = np.uint64(x) + np.uint64(seed) * np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    z = z ^ (z >> np.uint64(31))
    return 1 if (z >> np.uint64(63)) == 0 else -1


@njit(cache=True)
def surrogate_table(N, seed):
    """S[n] = sum over the orbit of n (n included, 1 excluded) of a random sign
    eps(x) attached to each integer x.  Two orbits share exactly the signs of
    their common tail, so Cov(S[m], S[m']) = length of the shared tail.
    """
    S = np.zeros(N, dtype=np.int16)
    for n in range(2, N):
        x = np.int64(n)
        acc = 0
        while x >= n:
            acc += _mix(x, seed)
            if x & 1:
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
        S[n] = acc + S[x]
    return S


def terras_orbit(n: int, stop: int = 1, cap: int = 10 ** 6):
    """Python-int Terras orbit from n down to `stop` (inclusive)."""
    out = [n]
    while n != stop and len(out) < cap:
        n = (3 * n + 1) // 2 if n & 1 else n // 2
        out.append(n)
    return out


# ---------------------------------------------------------------------------
# cached tables (the sieve to 2^28 takes about a minute; several scripts use it)
# ---------------------------------------------------------------------------

def _cache_dir() -> Path:
    import tempfile
    d = Path(tempfile.gettempdir()) / "collatz_orbits_as_scales_cache"
    d.mkdir(exist_ok=True)
    return d


def load_tables(nbits: int):
    """(sigma, odd) for n < 2^nbits, cached as .npy in the temp directory."""
    f = _cache_dir() / f"stop_{nbits}.npz"
    if f.exists():
        z = np.load(f)
        return z["sig"], z["odd"]
    sig, odd = stop_tables(1 << nbits)
    np.savez(f, sig=sig, odd=odd)
    return sig, odd


def load_surrogate(nbits: int, seed: int):
    f = _cache_dir() / f"surr_{nbits}_{seed}.npy"
    if f.exists():
        return np.load(f)
    S = surrogate_table(1 << nbits, seed)
    np.save(f, S)
    return S


def pearson(a, b) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    a = a - a.mean()
    b = b - b.mean()
    return float((a * b).mean() / math.sqrt((a * a).mean() * (b * b).mean()))


@njit(cache=True)
def minus_tables(N):
    """The map 3x-1 on positive integers (the mirror of 3x+1 on negatives).

    Returns steps[n] and odd[n] until the orbit first meets one of the three
    known cycles, and end[n] = the cycle element met there.
    """
    sg = np.zeros(N, dtype=np.int16)
    od = np.zeros(N, dtype=np.int16)
    en = np.zeros(N, dtype=np.int32)
    incyc = np.zeros(N, dtype=np.uint8)
    for c in (1, 5, 7, 10, 17, 25, 37, 55, 82, 41, 61, 91, 136, 68, 34):
        incyc[c] = 1
        en[c] = c
    for n in range(2, N):
        if incyc[n]:
            continue
        x = np.int64(n)
        j = 0
        o = 0
        while x >= n:
            if x & 1:
                x = (3 * x - 1) >> 1
                o += 1
            else:
                x >>= 1
            j += 1
        sg[n] = j + sg[x]
        od[n] = o + od[x]
        en[n] = en[x]
    return sg, od, en
