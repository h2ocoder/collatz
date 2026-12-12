"""Hopf fibration lens on the Gaussian embedding z(n) = n + d(n)*i.

The Hopf map h: S^3 -> S^2, with S^3 = {(z1, z2) in C^2 : |z1|^2 + |z2|^2 = 1},

    h(z1, z2) = (2 * z1 * conj(z2), |z1|^2 - |z2|^2)   in  C x R  ~=  R^3.

Put z(n) = n + d*i on the *real slice* of S^3 as (z1, z2) = (n, d)/sqrt(c),
c = n^2 + d^2. Then h gives (2nd, 0, n^2 - d^2)/c -- Paper 1's orbital
triple divided by its own hypotenuse. So orbital_triple(n) IS the Hopf map
evaluated at the Gaussian embedding, unnormalised. (Classical: the Hopf map
on real points is the Pythagorean / spinor double-angle parametrisation.)

Fibres. The fibre through (z1, z2) is {e^{i*theta} (z1, z2)}: a great
circle, fixed by the ratio z1/z2 = n/d alone. Distinct ratios give disjoint
fibres, and any two distinct Hopf fibres are linked exactly once. Within an
affine subgroup (k, s) the Affine Orbit Structure theorem gives
d/n -> 3^s / 2^(k-s), so every subgroup converges onto ONE fibre: (k, s)
indexes the fibres.

Two honest limits (notebook 20 verifies both numerically):
  * the linking number is 1 for EVERY pair -- a constant, so it carries no
    arithmetic information;
  * d < n puts every base point on an arc of the real locus R u {oo} of
    CP^1. An arc is contractible, so the bundle restricted to the dropping
    data is trivial and the Hopf invariant never enters.

The "phase along the fibre" therefore needs a *choice* of lift. We use the
multiplicative phase frac(log2 n) -- the same circle the Sturmian /
three-distance analysis lives on -- and then the dropping map's holonomy is
frac(log2(d/n)) -> frac(s * log2 3): rotation by s steps of log2 3. That is
a re-expression of the affine law, not new information.
"""

import math
from fractions import Fraction

import numpy as np
import pandas as pd

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity

LOG2_3 = math.log2(3)


def hopf_map(z1: complex, z2: complex) -> tuple[float, float, float]:
    """Hopf map h(z1, z2) = (2 z1 conj(z2), |z1|^2 - |z2|^2) as (x, y, z) in R^3.

    For (z1, z2) on S^3 the result lies on S^2.
    """
    w = 2 * complex(z1) * complex(z2).conjugate()
    return (w.real, w.imag, abs(z1) ** 2 - abs(z2) ** 2)


def hopf_image(n: int) -> tuple[Fraction, Fraction, Fraction]:
    """Exact point of S^2 that n lands on: (2nd/c, 0, (n^2 - d^2)/c), c = n^2 + d^2.

    Multiplying by c recovers (b, 0, a) where (a, b, c) = orbital_triple(n).
    The y-coordinate is identically 0: every integer sits on the meridian
    great circle y = 0 (the real locus of CP^1).

    Example: hopf_image(3) = (12/13, 0, 5/13)
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    c = n * n + d * d
    return (Fraction(2 * n * d, c), Fraction(0), Fraction(n * n - d * d, c))


def hopf_base(n: int) -> Fraction:
    """Affine coordinate z1/z2 = n/d of n's fibre in the base CP^1 = C u {oo}.

    Two integers lie on the same Hopf fibre iff hopf_base agrees.
    Always > 1 because d < n.

    Example: hopf_base(3) = 3/2
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    return Fraction(n, dropping_destination(n))


def genus_fiber_base(k: int, s: int) -> Fraction:
    """Base point 2^(k-s) / 3^s that the whole (k, s) subgroup converges onto.

    Reciprocal of subgroup_ray_slope: d/n -> 3^s/2^(k-s), so n/d -> 2^(k-s)/3^s.

    Example: genus_fiber_base(3, 1) = 4/3   (Set_3, the 3-4-5 fibre)
    """
    return Fraction(2 ** (k - s), 3**s)


def hopf_point(n: int, phase: float = 0.0) -> tuple[complex, complex]:
    """Lift of n to S^3: e^{i*phase} * (n, d) / sqrt(n^2 + d^2).

    phase = 0 is the real slice. hopf_map(*hopf_point(n, phase)) is
    independent of phase -- that is what "fibre" means.
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    r = math.sqrt(n * n + d * d)
    u = complex(math.cos(phase), math.sin(phase))
    return (u * n / r, u * d / r)


def hopf_fiber(base, num: int = 512) -> np.ndarray:
    """Sample the Hopf fibre over base point z1/z2 = base as (num, 4) real points.

    Columns are (Re z1, Im z1, Re z2, Im z2). `base` may be a Fraction, float
    or complex; pass hopf_base(n) for an integer's fibre or
    genus_fiber_base(k, s) for a subgroup's asymptotic fibre.
    """
    b = complex(base)
    r = math.sqrt(1.0 + abs(b) ** 2)
    z1, z2 = b / r, 1.0 / r
    theta = np.linspace(0.0, 2.0 * math.pi, num, endpoint=False)
    u = np.exp(1j * theta)
    w1, w2 = u * z1, u * z2
    return np.stack([w1.real, w1.imag, w2.real, w2.imag], axis=1)


def to_clifford_frame(points: np.ndarray) -> np.ndarray:
    """Apply the unitary (z1, z2) -> ((z1 - i z2), (z1 + i z2)) / sqrt(2).

    It carries the meridian y = 0 of S^2 (real ratios, where every integer
    lives) onto the equator, so the torus swept by the dropping fibres becomes
    the standard Clifford torus |z1| = |z2| = 1/sqrt(2). Unitary maps preserve
    fibres and linking; after `stereographic` the fibres are the Villarceau
    circles of a torus of revolution.
    """
    z1 = points[:, 0] + 1j * points[:, 1]
    z2 = points[:, 2] + 1j * points[:, 3]
    w1 = (z1 - 1j * z2) / math.sqrt(2)
    w2 = (z1 + 1j * z2) / math.sqrt(2)
    return np.stack([w1.real, w1.imag, w2.real, w2.imag], axis=1)


def stereographic(points: np.ndarray) -> np.ndarray:
    """S^3 subset R^4 -> R^3 from the pole (0, 0, 0, 1), i.e. (z1, z2) = (0, i).

    That pole lies on the fibre over base 0. No dropping fibre has base 0
    (n/d > 1) and, in the Clifford frame, |z1| = 1/sqrt(2) != 0, so every
    fibre we draw projects to a bounded circle.
    """
    x, y, z, w = points.T
    return np.stack([x, y, z], axis=1) / (1.0 - w)[:, None]


def linking_number(curve1: np.ndarray, curve2: np.ndarray) -> float:
    """Gauss linking integral of two closed polygonal curves in R^3 (midpoint rule).

    Curves are (N, 3) arrays; the closing segment last -> first is implied.
    Returns a float near an integer for disjoint curves; the sign depends on
    orientation.
    """
    r = np.asarray(curve1, dtype=float)
    s = np.asarray(curve2, dtype=float)
    dr = np.roll(r, -1, axis=0) - r
    ds = np.roll(s, -1, axis=0) - s
    rm = r + 0.5 * dr
    sm = s + 0.5 * ds
    diff = rm[:, None, :] - sm[None, :, :]  # (N, M, 3)
    cross = np.cross(dr[:, None, :], ds[None, :, :])  # (N, M, 3)
    num = np.einsum("ijk,ijk->ij", diff, cross)
    den = np.linalg.norm(diff, axis=2) ** 3
    return float((num / den).sum() / (4.0 * math.pi))


def fiber_phase(n: int) -> float:
    """frac(log2 n) in [0, 1): the multiplicative phase used as the fibre lift.

    This is a CHOICE. The real slice (phase 0 for every n) is the canonical
    section over the real arc, and it is trivial; the multiplicative circle
    is the one the Sturmian / three-distance analysis already uses.
    """
    if n <= 0:
        raise ValueError("n must be > 0")
    return math.log2(n) % 1.0


def dropping_holonomy(n: int) -> float:
    """Phase change over one dropping step: frac(log2(d/n)) = fiber_phase(d) - fiber_phase(n) mod 1.

    Converges to genus_rotation_number(k, s) within a subgroup, with
    correction log2(1 + C/(m n)) ~ C/(m n ln 2), C the subgroup intercept.
    """
    if n <= 1:
        raise ValueError("n must be > 1")
    d = dropping_destination(n)
    return math.log2(d / n) % 1.0


def genus_rotation_number(k: int, s: int) -> float:
    """frac(s * log2 3): the asymptotic holonomy on the (k, s) fibre.

    log2(3^s / 2^(k-s)) = s*log2(3) - (k - s), whose fractional part does not
    depend on k. Only the number of odd steps s sets the rotation.
    """
    return (s * LOG2_3) % 1.0


def hopf_table(start: int, end: int) -> pd.DataFrame:
    """Batch Hopf data for n in [start, end), n > 1.

    Columns: n, d, k, s, base (n/d), slope (d/n), asymptotic_slope
    (3^s/2^(k-s)), intercept (C with d = m n + C), holonomy, rotation_number,
    residual (holonomy - rotation_number wrapped to (-1/2, 1/2]).
    """
    rows = []
    for n in range(max(start, 2), end):
        d = dropping_destination(n)
        k = dropping_time(n)
        s = orbital_oddity(n)
        m = Fraction(3**s, 2 ** (k - s))
        hol = math.log2(d / n) % 1.0
        rot = (s * LOG2_3) % 1.0
        res = ((hol - rot + 0.5) % 1.0) - 0.5
        rows.append(
            {
                "n": n,
                "d": d,
                "k": k,
                "s": s,
                "base": n / d,
                "slope": d / n,
                "asymptotic_slope": float(m),
                "intercept": float(Fraction(d) - m * n),
                "holonomy": hol,
                "rotation_number": rot,
                "residual": res,
            }
        )
    return pd.DataFrame(rows)
