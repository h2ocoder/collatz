"""Does the Chamberland interval half-width correlate with anything arithmetic?

width(n) = largest delta such that every real in (n-delta, n+delta) has the same
dropping time as n, under Chamberland's continuous extension.

Expected (geometric, uninteresting): width shrinks with n because f''(n) ~ (2n+1)pi^2/4,
and shrinks with the dropping time k because the orbit has more steps to survive.

Question: after removing those two, is there anything ARITHMETIC left -- the intercept
c = r(w), the odd-step count s, the residue class, the contraction ratio d/n?
"""

import math
import sys
from mpmath import mp, mpf, cos, pi, isfinite

mp.dps = 30
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 100
BIS = 46


def f(x):
    return (4 * x + 1 - (2 * x + 1) * cos(pi * x)) / 4


def real_dtime(x, K=250):
    x0 = x
    y = x
    for k in range(1, K + 1):
        y = f(y)
        if not isfinite(y) or y > mpf(10) ** 15 or y < -(mpf(10) ** 15):
            return None
        if y < x0:
            return k
    return None


def int_drop(n):
    x, k, s = n, 0, 0
    while True:
        if x % 2 == 0:
            x //= 2
        else:
            x = (3 * x + 1) // 2
            s += 1
        k += 1
        if x < n:
            return k, s, x
        if k > 5000:
            return None


def halfwidth(n, kn):
    lo, hi = mpf(0), mpf("0.5")
    for _ in range(BIS):
        mid = (lo + hi) / 2
        if real_dtime(mpf(n) + mid) == kn and real_dtime(mpf(n) - mid) == kn:
            lo = mid
        else:
            hi = mid
    return float(lo)


rows = []
for n in range(3, NMAX + 1):
    r = int_drop(n)
    if r is None:
        continue
    k, s, d = r
    q, p = 2 ** (k - s), 3 ** s
    c = d * q - p * n                       # the intercept / numen numerator
    w = halfwidth(n, k)
    if w <= 0:
        continue
    rows.append(dict(n=n, k=k, s=s, d=d, c=c, ratio=d / n,
                     lw=math.log2(w), ln=math.log2(n), bits=n.bit_length(),
                     m4=n % 4, m8=n % 8, ws=(k - s) - s * math.log2(3)))
print(f"{len(rows)} integers measured, n = 3..{NMAX}\n")


def pearson(u, v):
    m = len(u)
    mu, mv = sum(u) / m, sum(v) / m
    su = math.sqrt(sum((x - mu) ** 2 for x in u)) or 1e-30
    sv = math.sqrt(sum((y - mv) ** 2 for y in v)) or 1e-30
    return sum((x - mu) * (y - mv) for x, y in zip(u, v)) / (su * sv)


def spearman(u, v):
    ru = {x: i for i, x in enumerate(sorted(range(len(u)), key=lambda j: u[j]))}
    rv = {x: i for i, x in enumerate(sorted(range(len(v)), key=lambda j: v[j]))}
    return pearson([ru[i] for i in range(len(u))], [rv[i] for i in range(len(v))])


lw = [r["lw"] for r in rows]
print(f"{'quantity':>26} {'Pearson r':>11} {'Spearman':>10}")
for key, lab in [("ln", "log2 n"), ("k", "dropping time k"), ("s", "odd steps s"),
                 ("bits", "bit length"), ("ratio", "d/n contraction ratio"),
                 ("ws", "waste (k-s)-s log2 3"), ("m4", "n mod 4"), ("m8", "n mod 8")]:
    v = [r[key] for r in rows]
    print(f"{lab:>26} {pearson(lw, v):>11.4f} {spearman(lw, v):>10.4f}")
v = [math.log2(abs(r["c"]) + 1) for r in rows]
print(f"{'log2|intercept c|':>26} {pearson(lw, v):>11.4f} {spearman(lw, v):>10.4f}")

# ---- remove the two expected effects, then look again
print("\nAfter regressing out log2 n and k (least squares), residual correlations:")
X = [(1.0, r["ln"], float(r["k"])) for r in rows]
y = lw
# normal equations for 3 params
import itertools
A = [[sum(X[i][a] * X[i][b] for i in range(len(X))) for b in range(3)] for a in range(3)]
B = [sum(X[i][a] * y[i] for i in range(len(X))) for a in range(3)]
for i in range(3):
    p_ = max(range(i, 3), key=lambda r_: abs(A[r_][i]))
    A[i], A[p_] = A[p_], A[i]; B[i], B[p_] = B[p_], B[i]
    for r_ in range(3):
        if r_ != i and A[r_][i]:
            fct = A[r_][i] / A[i][i]
            A[r_] = [A[r_][c_] - fct * A[i][c_] for c_ in range(3)]
            B[r_] -= fct * B[i]
beta = [B[i] / A[i][i] for i in range(3)]
resid = [y[i] - (beta[0] + beta[1] * X[i][1] + beta[2] * X[i][2]) for i in range(len(y))]
ss = sum((v_ - sum(y) / len(y)) ** 2 for v_ in y)
print(f"  fit: log2 w = {beta[0]:.3f} + {beta[1]:.3f}*log2 n + {beta[2]:.4f}*k"
      f"   R^2 = {1 - sum(r_*r_ for r_ in resid)/ss:.4f}")
print(f"  residual sd = {math.sqrt(sum(r_*r_ for r_ in resid)/len(resid)):.3f} bits\n")
print(f"{'quantity':>26} {'Pearson r':>11} {'Spearman':>10}")
for key, lab in [("s", "odd steps s"), ("ratio", "d/n contraction ratio"),
                 ("ws", "waste"), ("m4", "n mod 4"), ("m8", "n mod 8"), ("d", "destination d")]:
    v = [float(r[key]) for r in rows]
    print(f"{lab:>26} {pearson(resid, v):>11.4f} {spearman(resid, v):>10.4f}")
v = [math.log2(abs(r["c"]) + 1) for r in rows]
print(f"{'log2|intercept c|':>26} {pearson(resid, v):>11.4f} {spearman(resid, v):>10.4f}")
