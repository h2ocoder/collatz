"""Tests for collatz.embeddings.hopf -- the Hopf fibration lens."""

import math
from fractions import Fraction

import numpy as np
import pytest

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity
from collatz.embeddings.hopf import (
    dropping_holonomy,
    fiber_phase,
    genus_fiber_base,
    genus_rotation_number,
    hopf_base,
    hopf_fiber,
    hopf_image,
    hopf_map,
    hopf_point,
    hopf_table,
    linking_number,
    stereographic,
    to_clifford_frame,
)
from collatz.geometry import orbital_triple

ODD = list(range(3, 400, 2))


# ---- Identity: Hopf map == orbital triple / hypotenuse -------------------


@pytest.mark.parametrize("n", ODD)
def test_hopf_image_is_normalised_orbital_triple(n):
    a, b, c = orbital_triple(n)
    x, y, z = hopf_image(n)
    assert (x * c, y * c, z * c) == (b, 0, a)


@pytest.mark.parametrize("n", ODD[:40])
def test_hopf_image_on_unit_sphere_exactly(n):
    x, y, z = hopf_image(n)
    assert x * x + y * y + z * z == Fraction(1)


@pytest.mark.parametrize("n", [3, 7, 27, 97, 255])
def test_hopf_point_lies_on_S3_and_maps_to_hopf_image(n):
    for phase in (0.0, 0.7, 2.9):
        z1, z2 = hopf_point(n, phase)
        assert abs(abs(z1) ** 2 + abs(z2) ** 2 - 1) < 1e-12
        got = hopf_map(z1, z2)
        want = tuple(float(t) for t in hopf_image(n))
        assert np.allclose(got, want, atol=1e-12)


def test_hopf_image_examples():
    assert hopf_image(3) == (Fraction(12, 13), 0, Fraction(5, 13))
    assert hopf_base(3) == Fraction(3, 2)
    assert genus_fiber_base(3, 1) == Fraction(4, 3)


# ---- Fibres --------------------------------------------------------------


def test_fiber_is_constant_under_hopf_map():
    pts = hopf_fiber(hopf_base(27), num=64)
    imgs = [hopf_map(p[0] + 1j * p[1], p[2] + 1j * p[3]) for p in pts]
    assert np.allclose(imgs, imgs[0], atol=1e-12)
    assert np.allclose(np.linalg.norm(pts, axis=1), 1.0)


def test_same_base_same_fiber_distinct_base_distinct_fiber():
    # n = 3 (d = 2) and any n with d/n = 2/3 share a fibre.
    assert hopf_base(3) == Fraction(3, 2)
    # Subgroup asymptotic fibres are distinct for distinct (k, s).
    bases = {genus_fiber_base(k, s) for k, s in [(3, 1), (6, 2), (8, 3), (11, 4), (13, 5)]}
    assert len(bases) == 5


def test_clifford_frame_is_unitary_and_puts_real_ratios_on_clifford_torus():
    pts = hopf_fiber(genus_fiber_base(3, 1), num=128)
    cl = to_clifford_frame(pts)
    assert np.allclose(np.linalg.norm(cl, axis=1), 1.0)
    z1 = np.abs(cl[:, 0] + 1j * cl[:, 1])
    z2 = np.abs(cl[:, 2] + 1j * cl[:, 3])
    assert np.allclose(z1, 1 / math.sqrt(2))
    assert np.allclose(z2, 1 / math.sqrt(2))


def test_stereographic_of_fiber_is_a_round_circle():
    circ = stereographic(to_clifford_frame(hopf_fiber(genus_fiber_base(6, 2), num=256)))
    # Coplanar ...
    _, sv, _ = np.linalg.svd(circ - circ.mean(axis=0))
    assert sv[2] < 1e-9 * sv[0]
    # ... and equidistant from the circumcentre of three of its points. (The
    # sample is uniform in theta on S^3, not along the projected circle, so
    # the centroid is NOT the centre -- use the circumcentre instead.)
    a, b, c = circ[0], circ[len(circ) // 3], circ[2 * len(circ) // 3]
    ab, ac = b - a, c - a
    nrm = np.cross(ab, ac)
    centre = a + (np.cross(nrm, ab) * (ac @ ac) + np.cross(ac, nrm) * (ab @ ab)) / (2 * (nrm @ nrm))
    r = np.linalg.norm(circ - centre, axis=1)
    assert np.allclose(r, r[0], rtol=1e-9)


def _proj(base, num=720):
    return stereographic(to_clifford_frame(hopf_fiber(base, num=num)))


def test_distinct_dropping_fibers_are_linked_exactly_once():
    pairs = [((3, 1), (6, 2)), ((3, 1), (13, 5)), ((8, 3), (11, 4)), ((13, 5), (8, 3))]
    for g1, g2 in pairs:
        lk = linking_number(_proj(genus_fiber_base(*g1)), _proj(genus_fiber_base(*g2)))
        assert abs(abs(lk) - 1.0) < 0.02, (g1, g2, lk)


def test_linking_number_controls():
    t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
    unit_xy = np.stack([np.cos(t), np.sin(t), 0 * t], axis=1)
    far_xy = unit_xy + np.array([5.0, 0.0, 0.0])
    through_xz = np.stack([1 + np.cos(t), 0 * t, np.sin(t)], axis=1)
    assert abs(linking_number(unit_xy, far_xy)) < 0.02
    assert abs(abs(linking_number(unit_xy, through_xz)) - 1.0) < 0.02


# ---- Holonomy / rotation number -----------------------------------------


def test_fiber_phase_and_holonomy_consistency():
    for n in (5, 27, 97, 641):
        d = dropping_destination(n)
        assert abs(((fiber_phase(d) - fiber_phase(n)) % 1.0) - dropping_holonomy(n)) < 1e-12


def test_rotation_number_depends_only_on_s():
    assert genus_rotation_number(3, 1) == genus_rotation_number(11, 1)
    assert abs(genus_rotation_number(6, 2) - (2 * math.log2(3)) % 1) < 1e-15


def test_holonomy_residual_is_intercept_over_n():
    """residual = log2(1 + C/(m n)) ~ C/(m n ln 2): decays like 1/n within a subgroup."""
    df = hopf_table(3, 3000)
    df = df[df.n % 2 == 1]
    # Pick the most populous (k, s, intercept) subgroup and check n * residual is ~ constant.
    grp = df.groupby(["k", "s", "intercept"]).size().idxmax()
    sub = df.set_index(["k", "s", "intercept"]).loc[grp].reset_index()
    sub = sub[sub.n > 200]
    predicted = sub.intercept / (sub.asymptotic_slope * sub.n * math.log(2))
    assert np.allclose(sub.residual, predicted, atol=2e-4)


def test_hopf_table_columns_and_invariants():
    df = hopf_table(2, 200)
    assert list(df.columns) == [
        "n", "d", "k", "s", "base", "slope", "asymptotic_slope",
        "intercept", "holonomy", "rotation_number", "residual",
    ]
    assert (df.base > 1).all()
    assert ((df.residual > -0.5) & (df.residual <= 0.5)).all()
    row = df[df.n == 27].iloc[0]
    assert row.k == dropping_time(27) and row.s == orbital_oddity(27)
