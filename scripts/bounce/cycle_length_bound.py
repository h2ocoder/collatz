"""Exact minimal number of odd steps s in a positive Collatz cycle all of whose elements exceed M.

From the bounce-back identity  sum_i log2(1 + 1/(3 n_i)) = k - s log2 3  and 0 < eps_i <= log2(1 + 1/(3M)):
    0 < ceil(s a) - s a < s * eps_M,      a = log2 3,  eps_M = log2(1 + 1/(3M)).
Any solution s <= S has ||s a|| < L := S eps_M, so (s, s a - m) is a point of the lattice
Lambda = {(s, s a - m) : s, m in Z} inside the box [1, S] x (-L, 0).  The box has area S L (a handful of
lattice points), so we enumerate it EXACTLY: Gauss-reduce Lambda in box-scaled coordinates (mpmath, 60
digits), bound the coefficients, test every candidate with exact mpf arithmetic.  S is the first upper
semiconvergent of a that satisfies the condition (a witness, so the minimum is <= S).

Checks: M = 2^40 reproduces Eliahou 1993 (10781274 odd steps, T-period 17087915) and agrees with the
direct scan in log2_3_convergents.py.  Then M = 2^68 (Barina, J. Supercomputing 2021) and
M = 2075 * 2^60 (Barina project page, 2025).  Also lists every solution s <= S, which exhibits the
Eliahou-type structure (solutions are sums of a few convergent denominators).
"""
from mpmath import mp, mpf, log, floor, ceil, sqrt

mp.dps = 60
ALPHA = log(3) / log(2)


def cf_expansion(x, nterms):
    a = []; r = x
    for _ in range(nterms):
        q = int(floor(r)); a.append(q); r = r - q
        if r == 0:
            break
        r = 1 / r
    return a


def convergents(a):
    p0, q0, p1, q1 = 1, 0, a[0], 1
    out = [(p1, q1)]
    for ai in a[1:]:
        p0, p1 = p1, ai * p1 + p0; q0, q1 = q1, ai * q1 + q0; out.append((p1, q1))
    return out


A = cf_expansion(ALPHA, 45); CONV = convergents(A)


def beta(s):
    sa = s * ALPHA
    return ceil(sa) - sa


def witness(eps, limit=10 ** 16):
    hits = []
    for i in range(1, len(CONV) - 1):
        (p0, q0), (p1, q1) = CONV[i - 1], CONV[i]
        for j in range(0, A[i + 1] + 1):
            p, q = p0 + j * p1, q0 + j * q1
            if q == 0 or q > limit or mpf(p) / q <= ALPHA:
                continue
            if p - q * ALPHA < q * eps:
                hits.append((q, p))
    return min(hits)


def gauss_reduce(b1, b2):
    """Lagrange/Gauss reduction; vectors carry integer coefficient pairs (s, m)."""
    def nrm(v): return v[0][0] ** 2 + v[0][1] ** 2
    def dot(u, v): return u[0][0] * v[0][0] + u[0][1] * v[0][1]
    def sub(u, v, t): return ((u[0][0] - t * v[0][0], u[0][1] - t * v[0][1]), (u[1][0] - t * v[1][0], u[1][1] - t * v[1][1]))
    if nrm(b1) > nrm(b2):
        b1, b2 = b2, b1
    while True:
        t = int(floor(dot(b1, b2) / nrm(b1) + mpf('0.5')))
        b2 = sub(b2, b1, t)
        if nrm(b2) >= nrm(b1):
            return b1, b2
        b1, b2 = b2, b1


def all_solutions(M):
    eps = log(1 + mpf(1) / (3 * M)) / log(2)
    S, kS = witness(eps)
    L = S * eps
    # scaled lattice: s -> s/S, y = s a - m -> y/L.  Basis B1 = (1/S, a/L) [s=1, m=0], B2 = (0, -1/L) [s=0, m=1]
    B1 = ((mpf(1) / S, ALPHA / L), (1, 0)); B2 = ((mpf(0), -mpf(1) / L), (0, 1))
    r1, r2 = gauss_reduce(B1, B2)
    n1 = sqrt(r1[0][0] ** 2 + r1[0][1] ** 2); n2 = sqrt(r2[0][0] ** 2 + r2[0][1] ** 2)
    X = int(ceil(2 / n1)) + 1; Y = int(ceil(2 / n2)) + 1          # |v| <= sqrt2 in the box, reduced basis => |x| <= 2/|r1|
    sols = []
    for x in range(-X, X + 1):
        for y in range(-Y, Y + 1):
            s = x * r1[1][0] + y * r2[1][0]; m = x * r1[1][1] + y * r2[1][1]
            if not (1 <= s <= S):
                continue
            yv = s * ALPHA - m                                       # exact
            if -L < yv < 0 and (m - s * ALPHA) < s * eps:
                sols.append((int(s), int(m)))
    sols.sort()
    return eps, S, kS, L, sols, (X, Y), S * L


if __name__ == "__main__":
    qs = [q for _, q in CONV]
    for label, M in (("2^40  (Eliahou 1993 setting)", 2 ** 40), ("2^68  (Barina 2021)", 2 ** 68), ("2075*2^60 ~ 2^71.02 (Barina project page, 2025)", 2075 * 2 ** 60)):
        eps, S, kS, L, sols, (X, Y), area = all_solutions(M)
        print("M = %s" % label)
        print("  eps_M = %s ; witness S = %d (k = %d) ; L = S eps = %s ; box area S*L = %.2f ; coefficient box %dx%d"
              % (mp.nstr(eps, 6), S, kS, mp.nstr(L, 6), float(area), 2 * X + 1, 2 * Y + 1))
        if not sols:
            print("  no solutions <= S (impossible: S is a witness) -- check"); continue
        s0, m0 = sols[0]
        print("  EXACT minimal s = %d, k = %d  (T-period k, total odd+even steps k+s = %d)" % (s0, m0, s0 + m0))
        print("  all solutions s <= S: %s" % ", ".join("%d" % s for s, _ in sols))
        # express each solution in convergent denominators
        for s, m in sols:
            rest, parts = s, []
            for q in reversed(qs):
                if q <= rest and q > 0:
                    c = rest // q
                    if c:
                        parts.append("%d*q%d" % (c, qs.index(q)) if c > 1 else "q%d" % qs.index(q)); rest -= c * q
                if rest == 0:
                    break
            print("    s = %d = %s ; beta(s) = %s < s eps = %s" % (s, " + ".join(parts), mp.nstr(beta(s), 4), mp.nstr(s * eps, 4)))
