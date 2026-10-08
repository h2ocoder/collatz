"""Tests for Paper 2 Stopping Circle helpers in collatz.geometry."""

from fractions import Fraction

import pytest

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity
from collatz.geometry import pencil_ray_direction, stopping_circle_paper2, stopping_pencil_point
from collatz.stopping import stopping_point


def test_pencil_points_lie_on_the_class_ray():
    """F = C * G(m) exactly, for every affine subgroup below 4000."""
    assert pencil_ray_direction(3, 1) == (Fraction(6, 5), Fraction(2, 5))
    for n in range(3, 4000, 2):
        k, s = dropping_time(n), orbital_oddity(n)
        m = Fraction(3**s, 2 ** (k - s))
        C = Fraction(dropping_destination(n)) - m * n
        gx, gy = pencil_ray_direction(k, s)
        F = stopping_pencil_point(n)
        assert F == (C * gx, C * gy)
        assert F[0] ** 2 + F[1] ** 2 == C * C / (2 * m * m - 2 * m + 1)


def test_table7_of_paper2():
    # (x + .5)^2 + (y - 2)^2 = 4.25 ; (x + 1)^2 + (y - 3.5)^2 = 13.25 ; ...
    assert stopping_circle_paper2(5) == ((Fraction(-1, 2), Fraction(2)), Fraction(17, 4))
    assert stopping_circle_paper2(9) == ((Fraction(-1), Fraction(7, 2)), Fraction(53, 4))
    assert stopping_circle_paper2(13) == ((Fraction(-3, 2), Fraction(5)), Fraction(109, 4))


@pytest.mark.parametrize("n", range(3, 300, 2))
def test_circle_passes_through_the_four_paper_points(n):
    (cx, cy), r2 = stopping_circle_paper2(n)
    sx, sy = stopping_point(n)
    for px, py in [(0, 0), (sx, sy), (0, sy), (sx, 0)]:
        assert (px - cx) ** 2 + (py - cy) ** 2 == r2


def test_class3_pencil_point():
    assert stopping_pencil_point(5) == (Fraction(3, 10), Fraction(1, 10))
    for n in (9, 13, 17, 21, 25, 29, 33):
        assert stopping_pencil_point(n) == (Fraction(3, 10), Fraction(1, 10))


@pytest.mark.parametrize("n", range(3, 1500, 2))
def test_pencil_point_lies_on_its_circle_exactly(n):
    (cx, cy), r2 = stopping_circle_paper2(n)
    fx, fy = stopping_pencil_point(n)
    assert (fx - cx) ** 2 + (fy - cy) ** 2 == r2


def test_pencil_point_is_constant_on_each_affine_subgroup():
    seen = {}
    for n in range(3, 3000, 2):
        k, s = dropping_time(n), orbital_oddity(n)
        m = Fraction(3**s, 2 ** (k - s))
        C = Fraction(dropping_destination(n)) - m * n
        F = stopping_pencil_point(n)
        assert seen.setdefault((k, s, C), F) == F
    assert len(seen) > 20
