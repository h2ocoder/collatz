"""Fast, cached Hecke angles theta6 for split Eisenstein primes, plus the tongue-model count grid.

Reproduces hecke_bias.rep / hecke_bias.theta6 exactly (same representative convention: the
solution (a, b) of a^2 - ab + b^2 = p with smallest a >= 0 and -a <= b <= a, ties by smallest b)
but ~300x faster, by solving 4p - 3a^2 = s^2 with a vectorised scan instead of a double loop.

theta6(p) = {6 * arg(pbar/p) / 2pi} = {-12 arg(p) / 2pi}  -- independent of the unit, but flips to
1 - theta6 under p -> pbar.  The model count c(theta6) (hecke_bias.model_count) is symmetric under
that flip, so c is convention-free; raw theta6 is not.  Callers that need a convention-free angle
should fold: phi6 = min(theta6, 1 - theta6) in [0, 1/2].

Usage:
    from hex_prime_angles import load_angles, load_model_grid
    P, T = load_angles(400000)          # split primes <= X (numpy int64), theta6 (float64)
    grid, cg, chat = load_model_grid()  # 4096-point grid of model_count, and its FFT / G
Caches: hex_prime_angles_<X>.npz, hex_model_grid.npz in this directory.
"""
import os, sys, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from hecke_bias import primes_upto, rep, theta6 as theta6_ref, model_count  # noqa: E402

UNITS = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]


def emul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def fast_rep(p):
    """Same output as hecke_bias.rep(p) for a split prime p."""
    amax = math.isqrt(4 * p // 3) + 1
    a = np.arange(1, amax + 1, dtype=np.int64)
    s2 = 4 * p - 3 * a * a
    ok = s2 >= 0
    a = a[ok]; s2 = s2[ok]
    s = np.rint(np.sqrt(s2.astype(np.float64))).astype(np.int64)
    hit = (s * s == s2) & ((a - s) % 2 == 0)
    if not hit.any():
        raise ValueError("no representation for %d" % p)
    a0 = int(a[hit][0]); s0 = int(s[hit][0]); b0 = (a0 + s0) // 2
    z = (a0, b0)
    assert a0 * a0 - a0 * b0 + b0 * b0 == p
    cands = []
    for w in (z, (z[0] - z[1], -z[1])):          # z and its conjugate
        for u in UNITS:
            cands.append(emul(u, w))
    good = [(x, y) for (x, y) in cands if x >= 0 and -x <= y <= x]
    good.sort(key=lambda t: (t[0], t[1]))
    return good[0]


def theta6_from_rep(A, B):
    """Vectorised theta6: A, B integer arrays."""
    x = A - B / 2.0; y = B * (math.sqrt(3) / 2.0)
    return (-12.0 * np.arctan2(y, x) / (2 * math.pi)) % 1.0


def load_angles(X, verify=200):
    path = os.path.join(HERE, "hex_prime_angles_%d.npz" % X)
    if os.path.exists(path):
        d = np.load(path); return d["P"], d["T"]
    P = np.array([p for p in primes_upto(X) if p % 3 == 1], dtype=np.int64)
    reps = [fast_rep(int(p)) for p in P]
    A = np.array([r[0] for r in reps], dtype=np.int64); B = np.array([r[1] for r in reps], dtype=np.int64)
    assert np.all(A * A - A * B + B * B == P)
    if verify:
        for p, r in zip(P[:verify], reps[:verify]):
            r0 = rep(int(p)); assert tuple(r) == tuple(r0), (p, r, r0)
        tref = np.array([theta6_ref(r) for r in reps[:verify]])
        assert np.allclose(tref, theta6_from_rep(A[:verify], B[:verify]), atol=1e-12)
    T = theta6_from_rep(A, B)
    np.savez(path, P=P, T=T, A=A, B=B)
    return P, T


def load_model_grid(G=4096):
    path = os.path.join(HERE, "hex_model_grid.npz")
    if os.path.exists(path):
        d = np.load(path)
        if len(d["grid"]) == G: return d["grid"], d["cg"], d["chat"]
    grid = (np.arange(G) + 0.5) / G
    cg = np.array([model_count(t) for t in grid])
    chat = np.fft.fft(cg) / G
    np.savez(path, grid=grid, cg=cg, chat=chat)
    return grid, cg, chat


def c_of(T, grid, cg):
    return np.interp(T, grid, cg, period=1.0)


if __name__ == "__main__":
    import time
    for X in (400000, 4000000):
        t = time.time(); P, T = load_angles(X); print("X=%d: %d split primes, %.1fs" % (X, len(P), time.time() - t))
    t = time.time(); grid, cg, chat = load_model_grid(); print("model grid: c0 = %.2f, %.1fs" % (chat[0].real, time.time() - t))
