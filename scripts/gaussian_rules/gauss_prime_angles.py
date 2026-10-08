"""Cached Gaussian-prime angles: the square-lattice twin of scripts/bounce/hex_prime_angles.py.

For every rational prime q = 1 mod 4 up to X, ONE representative p = A + Bi with A > B > 0 (wedge
arg p in (0, 45 deg)), found by Hermite-Serret.  The other seven associates/conjugates are u p, u pbar.
    theta(p)  = arg(pbar/p)/2pi = (-2 arg p / 2pi) mod 1          (rotation number of the resonance map)
    theta4(p) = {4 theta} = (-4 arg p / pi) mod 1                   (intrinsic rotation number mod units)
With arg p in (0, pi/4): theta4 = 1 - 4 arg(p)/pi, so theta4 -> 0 at the 45-degree (1+i) ray and -> 1 at
the unit ray.  theta4(pbar) = 1 - theta4(p).  Fold with phi4 = min(theta4, 1 - theta4) for convention-free
statistics.  Hecke: e^{2 pi i m theta4} = e^{-8 i m arg p} = conj chi_{2m}(p) for chi_m((alpha)) = (alpha/|alpha|)^{4m}.

Usage:
    from gauss_prime_angles import load_angles
    P, T, A, B = load_angles(4000000)
Cache: gauss_prime_angles_<X>.npz in this directory (fields P, T, A, B; int64 / float64).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/gauss_prime_angles.py [X]
"""
import os, sys, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss import gauss_rep  # noqa: E402


def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


def build(X):
    P = [int(q) for q in primes_upto(X) if q % 4 == 1]
    A = np.empty(len(P), dtype=np.int64); B = np.empty(len(P), dtype=np.int64)
    for j, q in enumerate(P):
        a, b = gauss_rep(q); A[j] = a; B[j] = b
    P = np.array(P, dtype=np.int64)
    assert np.all(A * A + B * B == P) and np.all(A > B) and np.all(B > 0)
    T = (-4.0 * np.arctan2(B.astype(np.float64), A.astype(np.float64)) / math.pi) % 1.0
    return P, T, A, B


def load_angles(X=4000000):
    f = os.path.join(HERE, "gauss_prime_angles_%d.npz" % X)
    if not os.path.exists(f):
        P, T, A, B = build(X); np.savez(f, P=P, T=T, A=A, B=B)
    d = np.load(f)
    return d["P"], d["T"], d["A"], d["B"]


if __name__ == "__main__":
    X = int(sys.argv[1]) if len(sys.argv) > 1 else 4000000
    t0 = time.time(); P, T, A, B = load_angles(X); dt = time.time() - t0
    print("split Gaussian primes <= %d: %d  (%.1fs)" % (X, len(P), dt))
    print("first: " + ", ".join("%d=(%d,%d) t4=%.4f" % (p, a, b, t) for p, a, b, t in zip(P[:6], A[:6], B[:6], T[:6])))
    # equidistribution and exclusion ladder
    n = len(T); xs = np.sort(T); ks = max(np.max(np.arange(1, n + 1) / n - xs), np.max(xs - np.arange(n) / n))
    print("KS sqrt(N) D_N = %.3f (iid ~0.87);  Weyl sqrt(N)|S_m|, m=1..6: %s" % (
        math.sqrt(n) * ks, " ".join("%.2f" % (abs(np.exp(2j * math.pi * m * T).mean()) * math.sqrt(n)) for m in range(1, 7))))
    low = T * np.sqrt(P); high = (1 - T) * np.sqrt(P)
    print("exclusion zone: min theta4*sqrt(q) = %.4f (predicted 2 sqrt2/pi = %.4f on q = 2k^2+2k+1, i.e. A = B+1: %d such primes),"
          % (low.min(), 2 * math.sqrt(2) / math.pi, int(np.sum(A == B + 1))))
    print("                min (1-theta4)*sqrt(q) = %.4f (predicted 4/pi = %.4f on q = k^2+1, i.e. B = 1: %d such primes)"
          % (high.min(), 4 / math.pi, int(np.sum(B == 1))))
    # distance of the representative to the 45-degree ray is |A-B|/sqrt2, to the unit ray is B: ladder check
    d45 = np.abs(A - B); print("distances to the 45-deg ray: |A-B| takes values %s ... (all odd: %s)" % (sorted(set(d45[:2000].tolist()))[:8], bool(np.all(d45 % 2 == 1))))
