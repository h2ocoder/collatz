"""Shared helpers for the orbits-on-spec-z thread.

Conventions (same as the hilbert-trajectories and orbits-as-scales threads)
---------------------------------------------------------------------------
* T is the Terras map: T(n) = n/2 (n even), (3n+1)/2 (n odd).
* A parity word w is a tuple of 0/1, read left to right in time; 1 = odd step.
  e = len(w) Terras steps, s = number of odd steps.  In 3x+1 steps the same
  stretch of orbit has k = e + s steps, which is the repo's dropping class.
* T_w(x) = (3^s x + c_w) / 2^e  is the affine map of the word.
  r_w = the residue mod 2^e of the integers that follow w   (the point 2),
  d_w = c_w / 2^e mod 3^s, the residue of where they land    (the point 3),
  3^s / 2^e = the factor by which they change size           (the point at infinity).
* A dropping word: every proper prefix has 3^(odd so far) > 2^(steps so far),
  and the whole word has 3^s < 2^e.  These are the first-drop words of large n.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

sys.path.insert(0, str(ROOT.parent / "hilbert-trajectories" / "scripts"))
import hstyle  # noqa: E402,F401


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


def terras(n: int) -> int:
    return (3 * n + 1) // 2 if n & 1 else n // 2


def word_of(n: int, e: int) -> tuple:
    """The first e parities of the Terras orbit of n."""
    w = []
    for _ in range(e):
        w.append(n & 1)
        n = terras(n)
    return tuple(w)


def word_data(w) -> dict:
    """Exact data of a parity word: e, s, c_w, r_w mod 2^e, d_w mod 3^s."""
    e = len(w)
    s = sum(w)
    # T_w(x) = (a x + c) / 2^e, built step by step with integer a = 3^(odd so far), c
    a, c = 1, 0
    for j, bit in enumerate(w):
        if bit:
            a, c = 3 * a, 3 * c + (1 << j)
    M2, M3 = 1 << e, 3 ** s
    r = (-c * pow(a, -1, M2)) % M2 if e else 0
    d = (c * pow(M2, -1, M3)) % M3 if s else 0
    return {"e": e, "s": s, "c": c, "r": r, "d": d}


def dropping_words(s_max: int, e_max: int | None = None):
    """Yield every dropping word with at most s_max odd steps, as a tuple of 0/1.

    Depth-first over prefixes that stay above the start: 3^odd > 2^steps.
    With e_max, only words of at most e_max Terras steps (the search is pruned,
    so the cost is bounded by the number of such prefixes).
    """
    yield (0,)                      # the even numbers: one halving
    stack = [([1], 1, 1)]           # (prefix, steps, odd)
    while stack:
        w, e, s = stack.pop()
        if e_max is not None and e + 1 > e_max:
            continue
        # append an even step
        if 3 ** s < (1 << (e + 1)):
            yield tuple(w + [0])    # dropped
        else:
            stack.append((w + [0], e + 1, s))
        # append an odd step (the walk stays above, never drops on an odd step)
        if s + 1 <= s_max:
            stack.append((w + [1], e + 1, s + 1))


def is_dropping_time(n: int, e: int) -> bool:
    """True if the Terras orbit of n first falls below n after exactly e steps."""
    x = n
    for j in range(1, e + 1):
        x = terras(x)
        if x < n:
            return j == e
    return False
