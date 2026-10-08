"""Probe 2: continued fraction of log2 3, convergents, the repo's 'slow sets', and the exact
bounce-back (cycle) condition.

  * CF of alpha = log2 3 via mpmath (80 digits), convergents p/q with side (above/below alpha)
    and Dirichlet quality q*|q alpha - p|.
  * Slow sets: beta(s) = ceil(s alpha) - s alpha (bits destroyed per drop, repo's Bit
    Destruction Bound).  Lists the record minima of beta and of ||s alpha|| for s <= 60 and
    checks the repo's table rows s = 5, 17, 29, 41, 53.
  * Bounce-back condition.  A Syracuse cycle through odd n_0..n_{s-1} with k halvings in total
    satisfies  prod_i (1 + 1/(3 n_i)) = 2^k / 3^s  exactly, i.e. the sum of the kicks
    sum_i log2(1 + 1/(3 n_i)) = k - s log2 3.  Checked on the four known integer cycles
    (1), (-1), (-5,-7), (-17,...); identifies k/s with convergents / semiconvergents.
  * Eliahou-type bound: given every cycle element exceeds M, k - s alpha < s log2(1 + 1/(3M)),
    which forces s to be large.  Reproduces the M = 2^40 computation (Eliahou 1993) by a direct
    scan and gives the rigorous interval bound for M = 2^68 (Barina 2020 verification).
"""
import os, math
import numpy as np
from mpmath import mp, mpf, log, floor, ceil, nint

mp.dps = 80
OUT = os.path.dirname(os.path.abspath(__file__))
ALPHA = log(3) / log(2)
ALPHA_F = float(ALPHA)


def cf_expansion(x, nterms):
    a = []; r = x
    for _ in range(nterms):
        q = int(floor(r)); a.append(q)
        r = r - q
        if r == 0:
            break
        r = 1 / r
    return a


def convergents(a):
    p0, q0, p1, q1 = 1, 0, a[0], 1
    out = [(p1, q1)]
    for ai in a[1:]:
        p0, p1 = p1, ai * p1 + p0
        q0, q1 = q1, ai * q1 + q0
        out.append((p1, q1))
    return out


a = cf_expansion(ALPHA, 40)
print("=== continued fraction of log2 3 (mpmath, 80 digits) ===")
print("  log2 3 = %s" % mp.nstr(ALPHA, 40))
print("  partial quotients:", a)
conv = convergents(a)
print("\n  %3s %14s %14s %6s %12s %10s" % ("i", "p", "q", "side", "q|q a - p|", "p/q"))
for i, (p, q) in enumerate(conv[:24]):
    err = q * ALPHA - p
    print("  %3d %14d %14d %6s %12.5f %10.7f" % (i, p, q, "below" if err > 0 else "ABOVE", abs(q * err), p / q))
print("  (ABOVE = p/q > log2 3, i.e. 2^p > 3^q: the side a POSITIVE cycle needs.)")
assert conv[1] == (2, 1), conv[1]
print("  trivial cycle 1 -> 4 -> 2 -> 1: s=1 odd step, k=2 halvings -> k/s = 2/1 = convergent #1 (ABOVE). OK")

# ---------------------------------------------------------------- slow sets
print("\n=== slow sets: beta(s) = ceil(s a) - s a   (bits destroyed per drop) ===")
rows = []
for s in range(1, 61):
    sa = s * ALPHA
    beta = float(ceil(sa) - sa)
    dist = float(abs(sa - nint(sa)))
    rows.append((s, float(sa), beta, dist))
rec_beta, best = [], 2.0
for s, sa, beta, dist in rows:
    if beta < best:
        best = beta; rec_beta.append(s)
rec_dist, best = [], 2.0
for s, sa, beta, dist in rows:
    if dist < best:
        best = dist; rec_dist.append(s)
print("  record minima of beta(s)   (s <= 60):", rec_beta)
print("  record minima of ||s a||   (s <= 60):", rec_dist)
# extend the beta records past 60 so the wrong s = 53 row of docs/Conjectures/Bit Destruction Bound.md can be replaced
best, rec_long = 2.0, []
for s in range(1, 401):
    beta = float(ceil(s * ALPHA) - s * ALPHA)
    if beta < best:
        best = beta; rec_long.append((s, float(s * ALPHA), beta, int(ceil(s * ALPHA)), s + int(ceil(s * ALPHA))))
print("  record minima of beta(s) for s <= 400 (s, s*log2 3, beta, k = ceil(s a), Set index s + k):")
for s, sa, beta, kk, idx in rec_long:
    print("    s=%3d  %9.4f  beta=%.5f  k/s=%d/%d  Set_%d" % (s, sa, beta, kk, s, idx))
print("  repo table rows:")
print("  %4s %12s %10s %10s %s" % ("s", "s*log2 3", "beta", "||s a||", "k/s = ceil(s a)/s"))
for s in (5, 17, 29, 41, 53):
    s_, sa, beta, dist = rows[s - 1]
    kk = int(ceil(s * ALPHA))
    print("  %4d %12.5f %10.5f %10.5f %d/%d = %.6f (%s)" % (s, sa, beta, dist, kk, s, kk / s, "above" if kk / s > ALPHA_F else "below"))
print("  53 * log2 3 = %s  -> the repo table's '83.983, beta 0.003' is wrong: it is 84.003, beta(53) = 0.997." % mp.nstr(53 * ALPHA, 12))
print("  s = 53 is a record for ||s a|| (84/53 is a convergent from BELOW) but the slowest drop, not the fastest.")
print("  5, 17, 29, 41 = 5 + 12j: 12 a - 19 = %+.5f, so beta drops by that amount every +12 until it crosses zero at 53." % float(12 * ALPHA - 19))
print("  k/s for the slow sets: 8/5 (convergent), 27/17, 46/29 (semiconvergents between 8/5 and 65/41), 65/41 (convergent) -- all ABOVE log2 3.")

# ---------------------------------------------------------------- cycle condition on known cycles
print("\n=== bounce-back condition: prod (1 + 1/(3 n_i)) = 2^k / 3^s  on the known integer cycles ===")


def syracuse_cycle(n0):
    """odd elements and total halvings of the cycle through odd n0 (n0 must be periodic)."""
    elems, ks, n = [], [], n0
    while True:
        elems.append(n); m = 3 * n + 1; k = 0
        while m % 2 == 0:
            m //= 2; k += 1
        ks.append(k); n = m
        if n == n0:
            break
    return elems, sum(ks)


from fractions import Fraction
for n0 in (1, -1, -5, -17):
    elems, k = syracuse_cycle(n0); s = len(elems)
    prod = Fraction(1)
    for e in elems:
        prod *= Fraction(3 * e + 1, 3 * e)
    kick_sum = sum(math.log2(1 + 1 / (3 * e)) for e in elems)
    ratio = Fraction(2 ** k, 3 ** s)
    side = "above" if k / s > ALPHA_F else "below"
    is_conv = (k, s) in conv
    print("  n0=%4d: s=%d k=%2d  prod=%s  2^k/3^s=%s  equal=%s ; sum eps=%.6f = k - s a=%.6f ; k/s=%d/%d %s, convergent=%s, 2^k-3^s=%d"
          % (n0, s, k, prod, ratio, prod == ratio, kick_sum, k - s * ALPHA_F, k, s, side, is_conv, 2 ** k - 3 ** s))
print("  11/7 is the mediant of 3/2 and 8/5 (a semiconvergent), not a convergent.")
print("  Exact statement: a cycle with s odd steps and k halvings exists iff the kicks sum to the Diophantine")
print("  defect, sum_i log2(1 + 1/(3 n_i)) = k - s log2 3.  Since 0 < eps_i <= log2(1 + 1/(3 n_min)),")
print("     0 < k - s log2 3 < s * log2(1 + 1/(3 n_min))      (positive cycles; reversed sign for negative).")

# ---------------------------------------------------------------- Eliahou-type bound
print("\n=== minimal s for a positive cycle with all elements > M ===")


def eps_of(M):
    return log(1 + mpf(1) / (3 * M)) / log(2)


def interval_lower_bound(M):
    """Rigorous: for q_i <= s < q_{i+1}, ||s a|| >= ||q_i a|| and beta(s) >= ||s a||; need beta(s) < s eps."""
    eps = eps_of(M)
    cands = []
    for i in range(1, len(conv) - 1):
        p, q = conv[i]; qn = conv[i + 1][1]
        d = abs(q * ALPHA - p)
        smin = max(q, int(ceil(d / eps)))
        if smin < qn:
            cands.append((smin, i, q, qn))
    return min(cands), eps


def semiconvergent_upper_bound(M, limit=10 ** 14):
    """First s among upper semiconvergents (p_{i-1} + j p_i)/(q_{i-1} + j q_i) with beta(s) < s eps."""
    eps = eps_of(M)
    hits = []
    for i in range(1, len(conv) - 1):
        (p0, q0), (p1, q1) = conv[i - 1], conv[i]
        for j in range(0, a[i + 1] + 1):
            p, q = p0 + j * p1, q0 + j * q1
            if q == 0 or q > limit:
                continue
            if mpf(p) / q <= ALPHA:
                continue
            beta = p - q * ALPHA
            if beta < q * eps:
                hits.append((q, p))
    return min(hits) if hits else None


for label, M in (("2^40 (Eliahou 1993 setting)", 2 ** 40), ("2^68 (Barina 2020 verification)", 2 ** 68)):
    (smin, i, q, qn), eps = interval_lower_bound(M)
    ub = semiconvergent_upper_bound(M)
    print("  M = %s: eps_M = %s" % (label, mp.nstr(eps, 6)))
    print("    rigorous lower bound s >= %d  (interval [q_%d=%d, q_%d=%d))" % (smin, i, q, i + 1, qn))
    if ub:
        kk = ub[1]
        print("    first upper semiconvergent satisfying it: s = %d, k = %d  (k/s = %.12f)" % (ub[0], kk, kk / ub[0]))
    # brute-force confirmation when feasible
    if ub and ub[0] <= 3 * 10 ** 7:
        smax = ub[0] + 1
        sgrid = np.arange(1, smax, dtype=np.float64)
        sa = sgrid * ALPHA_F
        beta = np.ceil(sa) - sa
        thr = sgrid * float(eps)
        cand = np.nonzero(beta < thr + 1e-7)[0] + 1       # generous margin, recheck exactly
        exact = [int(s) for s in cand if (ceil(s * ALPHA) - s * ALPHA) < s * eps]
        print("    direct scan s < %d (float64 prefilter + exact recheck): minimal s = %s, k = %s"
              % (smax, exact[0] if exact else None, int(ceil(exact[0] * ALPHA)) if exact else None))
        if exact:
            print("    -> every positive cycle avoiding [1, %s] has >= %d odd steps and >= %d halvings (T-period >= %d)."
                  % (label.split()[0], exact[0], int(ceil(exact[0] * ALPHA)), int(ceil(exact[0] * ALPHA))))
    else:
        print("    (scan infeasible; lower bound is rigorous given the convergent list, upper bound is a witness)")
