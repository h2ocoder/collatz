"""
vivaldi_framing_check.py -- verifier for the 'billiards-vivaldi' probe's framing claims.

For split Eisenstein primes p = a + b w and each of the six associates mu = u*conj(p):
  * rho = mu/p = u*conj(p)^2/N(p); alpha = tr(rho) = t/N(p) with t = tr(u conj(p)^2).
    Check |t| < 2 N(p) (so alpha is in Vivaldi's window |q| < 2p) and gcd(t, N(p)) = 1
    (so the denominator really is the prime N(p), not something smaller).
  * alpha^2 - 4 = -3 * (B/N(p))^2 where u conj(p)^2 = A + B w: the field Q(sqrt(alpha^2-4))
    is Q(sqrt(-3)) for every associate -- a tautology, since rho is in Q(w) and non-real.
  * The order Z[u conj(p)^2] = Z[A + B w] has index |B| in Z[w].  Report |B| for all six
    associates: if the index depends on the associate, 'the order Z[conj(p)^2] of index |B|'
    is not an intrinsic invariant of the map (the six associates induce the same map on
    Z[w]/units).
  * Z[rho] itself: rho is not an algebraic integer (min poly N(p) x^2 - t x + N(p)), so
    Z[rho] is not an order and is not finitely generated over Z -- just as Z[q/p] is not
    for Vivaldi's rational alpha.  'Vivaldi's Z[lambda]' is the quadratic-unit case
    (lambda = 2cos 2 pi theta an algebraic integer), a different regime.
"""
from math import gcd

def norm(a, b): return a*a - a*b + b*b
def mul(x, y):
    a, b = x; c, d = y
    return (a*c - b*d, a*d + b*c - b*d)
def conj(x):
    a, b = x
    return (a - b, -b)
def tr(x): return 2*x[0] - x[1]          # tr(A + Bw) = 2A - B

UNITS = [(1,0), (1,1), (0,1), (-1,0), (-1,-1), (0,-1)]   # 1, -w^2, w, -1, w^2, -w  (all six)

print(f"{'p':>8} {'N(p)':>5} | per associate u*conj(p)^2 = A+Bw :  t=tr, |t|<2N, gcd(t,N), index |B|, disc t^2-4N^2 = -3 B^2")
for p in [(3,1), (4,1), (5,2), (7,3), (10,3), (6,1), (7,1), (7,5)]:
    n = norm(*p)
    pb2 = mul(conj(p), conj(p))
    rows = []
    for u in UNITS:
        x = mul(u, pb2); A, B = x
        t = tr(x)
        assert t*t - 4*n*n == -3*B*B, (p, u, t, B)
        rows.append((t, abs(t) < 2*n, gcd(abs(t), n), abs(B)))
    idx = sorted(set(r[3] for r in rows))
    print(f"{str(p):>8} {n:>5} | " + "; ".join(f"t={r[0]:>4} ok={r[1]} g={r[2]} |B|={r[3]:>3}" for r in rows)
          + f"   -> distinct indices across associates: {idx}")
