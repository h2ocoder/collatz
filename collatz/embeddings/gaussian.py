"""Gaussian embedding: z(n) = n + d(n)*i in Z[i].

Embeds each integer n > 1 as a Gaussian integer using its dropping
destination d = dropping_destination(n) as the imaginary component.

Companion lens to the Eisenstein factorization (docs/Conjectures/Eisenstein
Factorization.md). The two embeddings expose dual structure:

- Z[omega]: 3 ramifies (3 = pi*pi_bar), 2 inert. Eisenstein lens makes the
  *3-side* deterministic (-30 deg / Syracuse step) and the 2-side noisy.
- Z[i]:     2 ramifies (2 = -i*(1+i)^2), 3 inert. Gaussian lens makes the
  *2-side* (halving) act as a Gaussian unit-multiplier and the 3-side carry
  the angular signature.

Two key identities (both verified against the existing library):

1. **Orbital-triple is the square of the Gaussian vector.**
   z(n)^2 = (n^2 - d^2) + (2nd)*i = a + b*i where (a, b, c) = orbital_triple(n),
   c = n^2 + d^2 = |z(n)|^2. So Paper 1's Pythagorean triple is literally
   the squared Gaussian embedding -- the Gaussian vector is the "square
   root" of the orbital triple.

2. **Each affine subgroup of Set_k is a discrete ray in Z[i].**
   Within a subgroup with parity word giving (k, s), the Affine Orbit
   Structure theorem gives dest(n) = m*n + C with m = 3^s / 2^(k-s). Hence
   z(n) = n*(1 + m*i) + C*i. All subgroup members lie on a line through
   C*i with direction (1, m). The asymptotic angle arctan(m) is quantized
   by (k, s) -- a discrete set of allowed Gaussian-ray angles.
"""

import math
from fractions import Fraction

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity


def gaussian_embed(n: int) -> complex:
    """Embed n as the Gaussian integer z(n) = n + d(n)*i.

    d(n) = dropping_destination(n) -- the first orbit value < n.

    Example: gaussian_embed(3) = 3+2j (since dest(3) = 2)
    Example: gaussian_embed(27) = 27+23j (since dest(27) = 23)
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    return complex(n, dropping_destination(n))


def gaussian_norm(n: int) -> int:
    """|z(n)|^2 = n^2 + d^2 -- the squared Gaussian norm.

    Equals c, the hypotenuse of orbital_triple(n) (Paper 1).

    Example: gaussian_norm(3) = 13 (= c of triple (5,12,13))
    Example: gaussian_norm(27) = 27^2 + 23^2 = 1258
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    return n * n + d * d


def gaussian_angle(n: int) -> float:
    """Angle of z(n) in radians: arctan(d/n).

    Always in (0, pi/4) for n > 1 (since d < n).

    Asymptotically equals subgroup_ray_angle(k, s) for n in a subgroup
    with parameters (k, s). Finite-n deviation is O(C/n) where C is the
    subgroup intercept.
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    return math.atan2(d, n)


def subgroup_ray_slope(n: int) -> Fraction:
    """The exact slope m = 3^s / 2^(k-s) of n's subgroup ray in Z[i].

    All members of the same subgroup lie on a line z = (1 + m*i)*x + C*i
    where x runs over the residue class. The slope m is universal across
    Set_k members with the same orbital_oddity s.

    See Affine Orbit Structure (docs/Conjectures/Affine Orbit Structure.md).
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    k = dropping_time(n)
    s = orbital_oddity(n)
    return Fraction(3 ** s, 2 ** (k - s))


def subgroup_ray_intercept(n: int) -> Fraction:
    """The exact intercept C such that dest(n) = m*n + C within n's subgroup.

    z(n) - n*(1 + m*i) = C*i, so C is the imaginary intercept of the
    subgroup ray when projected to Z[i].
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    m = subgroup_ray_slope(n)
    d = dropping_destination(n)
    return Fraction(d) - m * n


def subgroup_ray_angle(n: int) -> float:
    """Asymptotic angle of n's subgroup ray: arctan(3^s / 2^(k-s)) radians.

    Quantized by (k, s). Examples (degrees):
        Set_3 (s=1): arctan(3/4)  ~ 36.87  -- the 3-4-5 angle!
        Set_6 (s=2): arctan(9/16) ~ 29.36
        Set_8 (s=3): arctan(27/32)~ 40.16
    """
    return math.atan(float(subgroup_ray_slope(n)))


def orbital_triple_via_gaussian(n: int) -> tuple[int, int, int]:
    """Return (a, b, c) computed by squaring the Gaussian vector.

    z(n)^2 = (n^2 - d^2) + (2nd)*i = a + b*i, |z(n)|^2 = c = n^2 + d^2.
    Identical to collatz.geometry.orbital_triple(n); included here to make
    the Gaussian-as-square-root identity explicit.
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    a = n * n - d * d
    b = 2 * n * d
    c = n * n + d * d
    return (a, b, c)


def is_perfect_square(m: int) -> bool:
    """True iff m is a non-negative perfect square."""
    if m < 0:
        return False
    r = math.isqrt(m)
    return r * r == m


def is_pythagorean(n: int) -> bool:
    """True iff |z(n)|^2 = n^2 + d^2 is a perfect square.

    Equivalent to (n, d) being the legs of a Pythagorean triple. Rare,
    since d/n is constrained near 3^s/2^(k-s) by subgroup affine law and
    Pythagorean ratios are sparse in that family.
    """
    return is_perfect_square(gaussian_norm(n))
