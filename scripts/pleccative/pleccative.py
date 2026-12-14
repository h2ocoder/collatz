"""Pleccative numbers (a third sign beside + and -) and the Collatz map.

"Pleccative numbers" are an internet invention of late November / early December 2026: a
number line with a third branch, written |1, |2, |3, ...  Michael Penn's video "what if there
was a third sign?" (10 December 2026) is about them.  This script checks, by direct
computation, every numerical statement of `docs/Explorations/Pleccative Numbers.md`.

Two arithmetics are in play, and they must not be confused.

  M  The arithmetic the explainers of the meme agree on ("bigger wins").  A number is a sign
     (+, -, |) and a size.  Same sign: sizes add.  Different signs: the larger wins and
     shrinks by the smaller; equal sizes cancel.  Signs multiply in a cycle of length three:
     - x - = |,  - x | = +,  | x | = -.  This is the three-sign case of the "multisign algebra"
     of Aliaga-Rojas, Landero-Sepulveda and Inostroza-Ponta (arXiv 2512.05421).

  E  The associative version.  Put the three signs at the three cube roots of unity
     1, w, w^2 (w = e^(2 pi i / 3)) and add as complex numbers.  The only cancellation is
     1 + w + w^2 = 0: one of each sign.  With whole-number sizes these are the Eisenstein
     integers Z[w].  (Known: T. Golden's "polysign numbers" P3; Eisenstein 1844.)

Claims checked (the labels are the ones used in the note):

  P1  M: addition is commutative, not associative; every non-zero number has exactly two
      opposites; multiplication is commutative, associative and distributes over addition.
  P2  E: the sign table of M is the multiplication table of 1, w, w^2.  Every Eisenstein
      integer is p + m w + b w^2 with p, m, b >= 0 and at least one of them 0, in exactly one
      way.  The ordinary negative of n is n w + n w^2.
  P3  E: modulo 2 an Eisenstein integer is 0 or exactly one of the three signs.  In the form
      p + m w + b w^2 it is even exactly when p, m, b have the same parity, and otherwise its
      class is the sign whose size has the odd-one-out parity.
  P4  M: the Collatz rule never changes the sign of a number.  With "+ 1" it is 3x + 1 on the
      + ray and 3x - 1 on the other two rays.
  P5  E: the rule T(z) = z/2 (z even), (3z + u)/2 (z = u mod 2, u a sign) commutes with
      multiplication by a sign and with the swap of w and w^2; negation turns it into the rule
      with 3z - u; each line Z u is invariant and T is the integer Collatz map on it.  A census
      of the starting points of norm at most R^2 records where each one ends.
  P6  The three-sign Liouville function L3(n) = w^Omega(n): the average of
      L3(n) * conj(L3(T^k n)) is compared with w^k / 2^k.
  P7  Modulo a prime p = 1 mod 3 (where w exists) the one-step operator of the three-sign rule
      commutes with multiplication by w; negation exchanges it with the operator of 3z - u.

Nothing here is a proof about the Collatz conjecture.  Run:

    python -X utf8 scripts/pleccative/pleccative.py
"""
from __future__ import annotations

import argparse
import cmath
import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SIGN_NAMES = ("+", "-", "|")
W = cmath.exp(2j * cmath.pi / 3)

# ---------------------------------------------------------------------------------------------
# M: the meme's arithmetic.  A number is (sign, size) with sign in {0, 1, 2}; zero is (0, 0).
# ---------------------------------------------------------------------------------------------

Meme = tuple[int, int]
MZERO: Meme = (0, 0)


def m_norm(x: Meme) -> Meme:
    return MZERO if x[1] == 0 else x


def m_add(x: Meme, y: Meme) -> Meme:
    (s, a), (t, b) = x, y
    if a == 0:
        return m_norm(y)
    if b == 0:
        return m_norm(x)
    if s == t:
        return (s, a + b)
    if a > b:
        return (s, a - b)
    if b > a:
        return (t, b - a)
    return MZERO


def m_mul(x: Meme, y: Meme) -> Meme:
    return m_norm(((x[0] + y[0]) % 3, x[1] * y[1]))


def m_show(x: Meme) -> str:
    return "0" if x[1] == 0 else f"{SIGN_NAMES[x[0]]}{x[1]}"


def meme_arithmetic_facts(size: int) -> dict:
    elems = [MZERO] + [(s, a) for s in range(3) for a in range(1, size + 1)]
    triples = list(itertools.product(elems, repeat=3))
    not_assoc = [(x, y, z) for x, y, z in triples
                 if m_add(m_add(x, y), z) != m_add(x, m_add(y, z))]
    all_three_signs = [t for t in not_assoc if len({t[0][0], t[1][0], t[2][0]}) == 3]
    opposites = {x: [y for y in elems if m_add(x, y) == MZERO] for x in elems if x != MZERO}
    return {
        "sizes_up_to": size,
        "elements": len(elems),
        "addition_commutative": all(m_add(x, y) == m_add(y, x)
                                    for x, y in itertools.product(elems, repeat=2)),
        "triples": len(triples),
        "triples_where_grouping_matters": len(not_assoc),
        "of_which_use_all_three_signs": len(all_three_signs),
        "every_nonzero_has_exactly_two_opposites": all(len(v) == 2 for v in opposites.values()),
        "multiplication_commutative": all(m_mul(x, y) == m_mul(y, x)
                                          for x, y in itertools.product(elems, repeat=2)),
        "multiplication_associative": all(
            m_mul(m_mul(x, y), z) == m_mul(x, m_mul(y, z)) for x, y, z in triples),
        "distributive": all(
            m_mul(x, m_add(y, z)) == m_add(m_mul(x, y), m_mul(x, z)) for x, y, z in triples),
        "examples": {
            "(-3 + 5) + |4": m_show(m_add(m_add((1, 3), (0, 5)), (2, 4))),
            "-3 + (5 + |4)": m_show(m_add((1, 3), m_add((0, 5), (2, 4)))),
            "(5 + -3) + |2": m_show(m_add(m_add((0, 5), (1, 3)), (2, 2))),
            "5 + (-3 + |2)": m_show(m_add((0, 5), m_add((1, 3), (2, 2)))),
            "|3 + 4": m_show(m_add((2, 3), (0, 4))),
            "(1 + -1) + |1": m_show(m_add(m_add((0, 1), (1, 1)), (2, 1))),
            "1 + (-1 + |1)": m_show(m_add((0, 1), m_add((1, 1), (2, 1)))),
        },
        "sign_table": {f"{SIGN_NAMES[s]} x {SIGN_NAMES[t]}": SIGN_NAMES[(s + t) % 3]
                       for s in range(3) for t in range(s, 3)},
    }


# ---------------------------------------------------------------------------------------------
# E: Eisenstein integers.  z = (a, b) means a + b w, with w^2 = -1 - w.
# ---------------------------------------------------------------------------------------------

Eis = tuple[int, int]
SIGNS: tuple[Eis, ...] = ((1, 0), (0, 1), (-1, -1))          # 1, w, w^2


def e_add(x: Eis, y: Eis) -> Eis:
    return (x[0] + y[0], x[1] + y[1])


def e_mul(x: Eis, y: Eis) -> Eis:
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def e_neg(x: Eis) -> Eis:
    return (-x[0], -x[1])


def e_scale(n: int, x: Eis) -> Eis:
    return (n * x[0], n * x[1])


def e_norm(x: Eis) -> int:
    a, b = x
    return a * a - a * b + b * b


def e_rot(x: Eis) -> Eis:
    """Multiplication by w."""
    return (-x[1], x[0] - x[1])


def e_swap(x: Eis) -> Eis:
    """The swap of w and w^2 (complex conjugation)."""
    return (x[0] - x[1], -x[1])


def e_complex(x: Eis) -> complex:
    return x[0] + x[1] * W


def from_triple(p: int, m: int, b: int) -> Eis:
    """p of the sign +, m of the sign -, b of the sign |:  p + m w + b w^2."""
    return (p - b, m - b)


def to_triple(z: Eis) -> tuple[int, int, int]:
    """The sizes (p, m, b) >= 0 with smallest entry 0 and p + m w + b w^2 = z."""
    a, b = z
    low = min(a, b, 0)
    return (a - low, b - low, -low)


def parity_sign(z: Eis) -> Eis | None:
    """None if 2 divides z, otherwise the sign u with z = u mod 2."""
    cls = (z[0] % 2, z[1] % 2)
    return {(0, 0): None, (1, 0): SIGNS[0], (0, 1): SIGNS[1], (1, 1): SIGNS[2]}[cls]


def eisenstein_facts(box: int) -> dict:
    pts = [(a, b) for a in range(-box, box + 1) for b in range(-box, box + 1)]
    sign_table_ok = all(e_mul(SIGNS[s], SIGNS[t]) == SIGNS[(s + t) % 3]
                        for s in range(3) for t in range(3))
    one_of_each = e_add(e_add(SIGNS[0], SIGNS[1]), SIGNS[2])
    triples_ok = True
    for z in pts:
        p, m, b = to_triple(z)
        triples_ok = triples_ok and min(p, m, b) == 0 and from_triple(p, m, b) == z
    # uniqueness: every triple with a zero entry is the triple of its value
    unique = all(to_triple(from_triple(p, m, b)) == (p, m, b)
                 for p, m, b in itertools.product(range(box + 1), repeat=3)
                 if min(p, m, b) == 0)
    negatives = all(to_triple((-n, 0)) == (0, n, n) for n in range(1, box + 1))
    parity_ok = True
    for z in pts:
        p, m, b = to_triple(z)
        u = parity_sign(z)
        par = (p % 2, m % 2, b % 2)
        if u is None:
            parity_ok = parity_ok and len(set(par)) == 1
        else:
            odd_one_out = [i for i in range(3) if par.count(par[i]) == 1]
            parity_ok = parity_ok and len(odd_one_out) == 1 and SIGNS[odd_one_out[0]] == u
            diff = (z[0] - u[0], z[1] - u[1])
            parity_ok = parity_ok and diff[0] % 2 == 0 and diff[1] % 2 == 0
    # the true sum of sizes on two different rays is never on a ray
    off_ray = all(sorted(to_triple(e_add(e_scale(x, SIGNS[s]), e_scale(y, SIGNS[t]))))[1] > 0
                  for s, t in ((0, 1), (0, 2), (1, 2))
                  for x in range(1, box + 1) for y in range(1, box + 1))
    return {
        "box": box,
        "sign_table_is_cube_roots_of_unity": sign_table_ok,
        "one_of_each_sign": list(one_of_each),
        "every_point_has_a_two_sign_form": triples_ok,
        "two_sign_form_is_unique": unique,
        "negative_n_is_n_of_each_other_sign": negatives,
        "parity_is_zero_or_one_sign_and_is_the_odd_one_out": parity_ok,
        "sum_on_two_rays_is_never_on_a_ray": off_ray,
        "example_|3_plus_4": list(to_triple(e_add(e_scale(3, SIGNS[2]), e_scale(4, SIGNS[0])))),
    }


# ---------------------------------------------------------------------------------------------
# P4: Collatz in the meme's arithmetic
# ---------------------------------------------------------------------------------------------

def m_collatz(x: Meme, own_unit: bool = False) -> Meme:
    """x/2 if the size is even, else (3x + 1)/2, the + 1 being +1 (or the unit of x's sign)."""
    s, a = x
    if a % 2 == 0:
        return m_norm((s, a // 2))
    one = (s, 1) if own_unit else (0, 1)
    t, c = m_add(m_mul((0, 3), x), one)
    assert c % 2 == 0
    return (t, c // 2)


def int_step(n: int, a: int = 3, b: int = 1) -> int:
    return n // 2 if n % 2 == 0 else (a * n + b) // 2


def meme_collatz_facts(limit: int) -> dict:
    ok_sign = ok_plus = ok_other = ok_own = True
    for a in range(1, limit + 1):
        for s in range(3):
            t, c = m_collatz((s, a))
            ok_sign = ok_sign and t == s
            if s == 0:
                ok_plus = ok_plus and c == int_step(a, 3, 1)
            else:
                ok_other = ok_other and c == int_step(a, 3, -1)
            ok_own = ok_own and m_collatz((s, a), own_unit=True) == (s, int_step(a, 3, 1))
    cycles = {}
    for start in (5, 17):
        x, seen = (2, start), []
        while x not in seen:
            seen.append(x)
            x = m_collatz(x)
        cycles[f"|{start}"] = {"returns_to_start": x == (2, start), "length": len(seen)}
    # every size on the bar ray ends in one of the three known loops of 3x - 1
    reach = 9000
    known = {1: "1", 5: "5", 17: "17"}
    ends = {}
    for a in range(1, reach + 1):
        x = a
        while x not in ends and not (x in known and x <= a):
            if x < a:
                break
            x = int_step(x, 3, -1)
        ends[a] = ends[x] if x in ends else known[x]
    tally = {name: sum(1 for v in ends.values() if v == name) for name in known.values()}
    return {"limit": limit, "sign_never_changes": ok_sign, "plus_ray_is_3x+1": ok_plus,
            "other_rays_are_3x-1": ok_other, "own_unit_rule_is_3x+1_on_every_ray": ok_own,
            "cycles_on_the_bar_ray": cycles,
            "bar_ray_sizes_checked": reach, "bar_ray_ends_in_the_loop_through": tally}


# ---------------------------------------------------------------------------------------------
# P5: Collatz on the Eisenstein integers
# ---------------------------------------------------------------------------------------------

def e_step(z: Eis, sign: int = 1, mult: int = 3) -> Eis:
    """z/2 if 2 divides z, else (mult * z + sign * u)/2 with u the sign of z modulo 2."""
    u = parity_sign(z)
    if u is None:
        return (z[0] // 2, z[1] // 2)
    return ((mult * z[0] + sign * u[0]) // 2, (mult * z[1] + sign * u[1]) // 2)


def pair_step(m: int, b: int) -> tuple[int, int]:
    """The same rule on a number that uses two signs, m of one and b of the other (m, b >= 0).

    Both even: halve both.  One odd: triple both, add 1 to the odd one, halve.  Both odd: triple
    both, take 1 from each, halve."""
    if m % 2 == 0 and b % 2 == 0:
        return (m // 2, b // 2)
    if m % 2 == 1 and b % 2 == 1:
        return ((3 * m - 1) // 2, (3 * b - 1) // 2)
    return ((3 * m + m % 2) // 2, (3 * b + b % 2) // 2)


def on_a_sign_line(z: Eis) -> bool:
    return z[1] == 0 or z[0] == 0 or z[0] == z[1]


def symmetry_facts(box: int, line: int) -> dict:
    pts = [(a, b) for a in range(-box, box + 1) for b in range(-box, box + 1)]
    lines_ok = all(e_step(e_scale(n, u)) == e_scale(int_step(n), u)
                   for u in SIGNS for n in range(-line, line + 1))
    mirror_line = all(e_step(e_scale(-n, u)) == e_scale(-int_step(n, 3, -1), u)
                      for u in SIGNS for n in range(1, line + 1))
    pair_ok = True
    for m in range(box * 4):
        for b in range(box * 4):
            image = pair_step(m, b)
            for i, j in ((1, 2), (2, 0), (0, 1)):      # the three pairs of signs
                t0, t1 = [0, 0, 0], [0, 0, 0]
                t0[i], t0[j] = m, b
                t1[i], t1[j] = image
                pair_ok = pair_ok and to_triple(e_step(from_triple(*t0))) == tuple(t1)
    cousin_ok = all(e_step(e_rot(z), mult=5) == e_rot(e_step(z, mult=5)) for z in pts) and all(
        e_step(e_scale(n, u), mult=5) == e_scale(int_step(n, 5, 1), u)
        for u in SIGNS for n in range(-line, line + 1))
    return {
        "box": box,
        "pair_rule_matches_and_no_orbit_changes_its_two_signs": pair_ok,
        "pair_rule_checked_up_to": box * 4 - 1,
        "five_z_plus_u_rule_has_the_same_symmetry_and_is_5x+1_on_the_lines": cousin_ok,
        "commutes_with_a_sign": all(e_step(e_rot(z)) == e_rot(e_step(z)) for z in pts),
        "commutes_with_the_swap": all(e_step(e_swap(z)) == e_swap(e_step(z)) for z in pts),
        "commutes_with_negation": all(e_step(e_neg(z)) == e_neg(e_step(z)) for z in pts),
        "points_where_negation_fails": sum(e_step(e_neg(z)) != e_neg(e_step(z)) for z in pts),
        "odd_points": sum(parity_sign(z) is not None for z in pts),
        "negation_gives_the_minus_rule": all(
            e_neg(e_step(e_neg(z))) == e_step(z, sign=-1) for z in pts),
        "sign_lines_carry_the_integer_map": lines_ok,
        "opposite_rays_carry_3x-1": mirror_line,
        "line_checked_up_to": line,
    }


def canonical_cycle(cycle: list[Eis]) -> tuple[Eis, ...]:
    """A cycle up to its starting point and up to the three signs and the swap."""
    best = None
    for swap in (False, True):
        pts = [e_swap(z) for z in cycle] if swap else list(cycle)
        for _ in range(3):
            pts = [e_rot(z) for z in pts]
            k = min(range(len(pts)), key=lambda i: (e_norm(pts[i]), pts[i]))
            cand = tuple(pts[k:] + pts[:k])
            if best is None or cand < best:
                best = cand
    return best


def cycle_data(cycle: tuple[Eis, ...]) -> dict:
    """Steps k, odd steps s, the gap 2^k - 3^s, and the carries of a cycle.

    Going once round the cycle from z gives (3^s z + c) / 2^k = z with
    c = sum over the odd steps of 3^(odd steps after it) * 2^(steps before it) * (its sign),
    so z = c / (2^k - 3^s).  Writing c = A + B w + C w^2 with A, B, C >= 0 collected sign by
    sign, z is an Eisenstein integer exactly when A = B = C modulo 2^k - 3^s."""
    k = len(cycle)
    odd = [(i, SIGNS.index(parity_sign(z))) for i, z in enumerate(cycle)
           if parity_sign(z) is not None]
    s = len(odd)
    carries = [0, 0, 0]
    for j, (i, sign) in enumerate(odd):
        carries[sign] += 3 ** (s - 1 - j) * 2 ** i
    gap = 2 ** k - 3 ** s
    z = cycle[0]
    c = from_triple(*carries)
    return {
        "steps": k, "odd_steps": s, "gap": gap,
        "odd_steps_by_sign": [sum(1 for _, sg in odd if sg == t) for t in range(3)],
        "fixed_point_formula_holds": c == (gap * z[0], gap * z[1]),
        "carries_congruent_mod_gap": len({a % abs(gap) for a in carries}) == 1,
        "largest_size": math.sqrt(max(e_norm(p) for p in cycle)),
    }


def cycle_bound(k: int, s: int) -> float:
    """A cycle with k steps and s odd steps has an odd element of size at most this.

    Round the cycle, 2^k / 3^s = product over the odd steps of (1 + u / (3 z)), so
    |k log 2 - s log 3| <= s * (-log(1 - 1/(3m))) <= s / (3m - 1), m the least size of an odd
    element."""
    gap = abs(k * math.log(2) - s * math.log(3))
    return (s / gap + 1) / 3


def uncovered_pairs(radius: int, max_steps: int) -> list[list]:
    """The (k, s) with k <= max_steps whose bound exceeds the radius of the census."""
    out = []
    for k in range(1, max_steps + 1):
        for s in range(1, k + 1):
            bound = cycle_bound(k, s)
            if bound > radius:
                out.append([k, s, round(bound, 1)])
    return out


def census(radius: int, cap_digits: int, max_steps: int, box: bool = False) -> dict:
    """Where every starting point of norm <= radius^2 ends (with `box`: every point with both
    coordinates between -radius and radius)."""
    cap = 10 ** cap_digits
    fate: dict[Eis, object] = {(0, 0): "zero"}
    cycles: dict[tuple, dict] = {}
    counts = {"on_line": {}, "off_line": {}}
    starts = [(a, b) for a in range(-2 * radius, 2 * radius + 1)
              for b in range(-2 * radius, 2 * radius + 1)
              if 0 < e_norm((a, b)) <= radius * radius]
    if box:
        starts = [(a, b) for a in range(-radius, radius + 1)
                  for b in range(-radius, radius + 1) if (a, b) != (0, 0)]
    for z0 in starts:
        path, index, z = [], {}, z0
        while True:
            if z in fate:
                res = fate[z]
                break
            if z in index:
                key = canonical_cycle(path[index[z]:])
                if key not in cycles:
                    cycles[key] = {"length": len(key), "least_norm": e_norm(key[0]),
                                   "a_point": list(key[0]),
                                   "two_sign_form": list(to_triple(key[0])),
                                   "on_a_sign_line": all(on_a_sign_line(p) for p in key),
                                   "starts": 0, **cycle_data(list(path[index[z]:]))}
                res = key
                break
            if e_norm(z) > cap:
                res = "left"
                break
            if len(path) > max_steps:
                res = "undecided"
                break
            index[z] = len(path)
            path.append(z)
            z = e_step(z)
        for p in path:
            fate[p] = res
    for z0 in starts:
        res = fate[z0]
        where = "on_line" if on_a_sign_line(z0) else "off_line"
        if res in ("left", "undecided"):
            label = res
        else:
            cycles[res]["starts"] += 1
            label = "cycle_on_a_line" if cycles[res]["on_a_sign_line"] else "cycle_off_the_lines"
        counts[where][label] = counts[where].get(label, 0) + 1
    listed = sorted(cycles.values(), key=lambda c: (c["least_norm"], c["length"]))
    off = counts["off_line"]
    kinds: dict[str, int] = {}
    for c in listed:
        key = f"{c['steps']} steps, {c['odd_steps']} odd, " + (
            "on a sign line" if c["on_a_sign_line"] else "off the lines")
        kinds[key] = kinds.get(key, 0) + 1
    return {
        "radius": radius, "starts": len(starts), "left_means_norm_above_10^": cap_digits,
        "points_visited": len(fate),
        "counts": counts,
        "fraction_of_all_starts_that_left": sum(
            counts[w].get("left", 0) for w in counts) / len(starts),
        "undecided": sum(counts[w].get("undecided", 0) for w in counts),
        "off_line_fraction_that_left": off.get("left", 0) / max(1, sum(off.values())),
        "cycle_kinds": kinds,
        "every_cycle_satisfies_the_carry_rule": all(
            c["fixed_point_formula_holds"] and c["carries_congruent_mod_gap"] for c in listed),
        "bounds": {"8,5": cycle_bound(8, 5), "19,12": cycle_bound(19, 12),
                   "27,17": cycle_bound(27, 17), "46,29": cycle_bound(46, 29),
                   "65,41": cycle_bound(65, 41), "84,53": cycle_bound(84, 53)},
        "pairs_up_to_200_steps_not_covered": uncovered_pairs(radius, 200),
        "cycles_up_to_signs_and_swap": listed,
    }


def coin_flip_estimates() -> dict:
    """If the carries of the patterns with k steps and s odd steps were random modulo the gap
    2^k - 3^s: how many loops one would expect.  Three signs: C(k, s) 3^s patterns, two
    conditions.  Ordinary integers: C(k, s) patterns, one condition.  Only meaningful when the
    gap is small compared with 2^k."""
    out = {}
    for k, s in ((3, 2), (5, 3), (8, 5), (11, 7), (13, 8), (19, 12), (27, 17), (46, 29),
                 (65, 41), (84, 53), (485, 306)):
        gap = 2 ** k - 3 ** s
        out[f"{k},{s}"] = {
            "gap": gap,
            "three_signs": float(Fraction(math.comb(k, s) * 3 ** s, gap * gap * k)),
            "integers": float(Fraction(math.comb(k, s), abs(gap) * k)),
            "bound_on_least_odd_size": cycle_bound(k, s)}
    return out


def poisson_tail(mean: float, at_least: int) -> float:
    """The chance that a Poisson count with the given mean is `at_least` or more."""
    return 1.0 - sum(math.exp(-mean) * mean ** i / math.factorial(i) for i in range(at_least))


def integer_patterns_that_close(k: int, s: int) -> int:
    """How many patterns of s odd steps among k have an integer carry divisible by the gap."""
    gap = abs(2 ** k - 3 ** s)
    return sum(1 for pos in itertools.combinations(range(k), s)
               if sum(3 ** (s - 1 - j) * 2 ** i for j, i in enumerate(pos)) % gap == 0)


def closing_patterns(k: int, s: int, modulus: int | None = None) -> dict:
    """Exactly how many three-sign patterns (which s of the k steps are odd, and of which kind)
    have their three carries congruent modulo `modulus` (default: the gap |2^k - 3^s|, and then
    these are the patterns that close into a loop).

    Meet in the middle.  The carry is the sum over the odd steps of
    3^(odd steps after it) * 2^(steps before it) * (its sign).  Split the k positions in two.
    In the first half the power of 3 is 3^(s - 1 - odd steps before it), which needs only the
    total s.  In the second half it is 3^(odd steps after it), which needs nothing else.  A
    pattern is recorded as (A - C, B - C) modulo the modulus, A, B, C the carries of the three
    signs; the two halves must add up to (0, 0)."""
    mod = abs(2 ** k - 3 ** s) if modulus is None else modulus
    half = k // 2

    def enumerate_half(positions: list[int], weight) -> dict[int, np.ndarray]:
        states = {0: np.zeros(1, dtype=np.int64)}          # odd steps so far -> keys dA*mod+dB
        for i in positions:
            new: dict[int, list[np.ndarray]] = {}
            for j, keys in states.items():
                new.setdefault(j, []).append(keys)          # an even step
                if j == s:
                    continue                                # no odd step left to place
                w = weight(i, j) % mod
                da, db = keys // mod, keys % mod
                moves = (((da + w) % mod) * mod + db,                       # sign +
                         da * mod + (db + w) % mod,                         # sign -
                         ((da - w) % mod) * mod + (db - w) % mod)           # sign |
                new.setdefault(j + 1, []).extend(moves)
            states = {j: np.concatenate(v) for j, v in new.items()}
        return states

    first = enumerate_half(list(range(half)),
                           lambda i, j: pow(3, s - 1 - j, mod) * pow(2, i, mod))
    second = enumerate_half(list(range(k - 1, half - 1, -1)),
                            lambda i, j: pow(3, j, mod) * pow(2, i, mod))
    total = closing = 0
    for j, keys in first.items():
        other = second.get(s - j)
        if other is None:
            continue
        total += len(keys) * len(other)
        values, counts = np.unique(keys, return_counts=True)
        need = ((-(other // mod)) % mod) * mod + (-(other % mod)) % mod
        idx = np.searchsorted(values, need)
        idx[idx == len(values)] = 0
        closing += int(counts[idx][values[idx] == need].sum())
    assert total == math.comb(k, s) * 3 ** s
    return {"patterns": total, "modulus": mod, "agree": closing,
            "expected_if_uniform": total / mod ** 2}


def np_step(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """`e_step` on arrays of int64 (exact while |a|, |b| < 3 * 10^18)."""
    pa, pb = a & 1, b & 1
    odd = (pa | pb) == 1
    ua = np.where(pb == 1, np.where(pa == 1, -1, 0), 1)       # sign unit: 1, w or w^2
    ub = np.where(pb == 1, np.where(pa == 1, -1, 1), 0)
    return (np.where(odd, 3 * a + ua, a) >> 1, np.where(odd, 3 * b + ub, b) >> 1)


def class_size(key: tuple[Eis, ...]) -> int:
    """How many different cycles the three signs and the swap make out of one."""
    images = set()
    for swap in (False, True):
        pts = [e_swap(z) for z in key] if swap else list(key)
        for _ in range(3):
            pts = [e_rot(z) for z in pts]
            images.add(frozenset(pts))
    return len(images)


def complete_up_to(radius: int, cap: int, max_steps: int = 200) -> int:
    """The largest K such that a census of the given radius finds every cycle with <= K steps.

    Two things are needed for each k <= K.  The cycle must have a point in the window:
    `cycle_bound(k, s) <= radius` for every s.  And it must not be mistaken for an escape: from
    a point of size r, k steps reach size at most 1.5^k (r + 1), and a coordinate is at most
    2/sqrt(3) times the size."""
    best = 0
    for k in range(1, max_steps + 1):
        if 2 / math.sqrt(3) * 1.5 ** k * (radius + 1) > cap:
            break
        if any(cycle_bound(k, s) > radius for s in range(1, k + 1)):
            break
        best = k
    return best


def census_fast(radius: int, cap: int = 3 * 10 ** 18, burn: int = 3000, max_period: int = 700,
                rows_per_chunk: int = 400) -> dict:
    """The census of `census`, in numpy, for large windows.

    A start "left" when |a| or |b| exceeded `cap` (3 * cap + 1 still fits in an int64).
    Everything else must return to its own position within `max_period` steps after `burn`
    steps, or it is counted as undecided."""
    left = {"on_line": 0, "off_line": 0}
    undecided = 0
    starts = 0
    minima: dict[tuple[int, int, bool], int] = {}
    for lo in range(-2 * radius, 2 * radius + 1, rows_per_chunk):
        rows = np.arange(lo, min(lo + rows_per_chunk, 2 * radius + 1), dtype=np.int64)
        cols = np.arange(-2 * radius, 2 * radius + 1, dtype=np.int64)
        a, b = np.meshgrid(rows, cols, indexing="ij")
        a, b = a.ravel(), b.ravel()
        norm = a * a - a * b + b * b
        keep = (norm > 0) & (norm <= radius * radius)
        a, b = a[keep], b[keep]
        starts += len(a)
        line = (b == 0) | (a == 0) | (a == b)
        for _ in range(burn):
            if len(a) == 0:
                break
            a, b = np_step(a, b)
            gone = (np.abs(a) > cap) | (np.abs(b) > cap)
            if gone.any():
                left["on_line"] += int((gone & line).sum())
                left["off_line"] += int((gone & ~line).sum())
                a, b, line = a[~gone], b[~gone], line[~gone]
        if len(a) == 0:
            continue
        a0, b0 = a.copy(), b.copy()
        period = np.zeros(len(a), dtype=np.int64)

        def size2(x: np.ndarray, y: np.ndarray) -> np.ndarray:
            xf, yf = x.astype(np.float64), y.astype(np.float64)
            return xf * xf - xf * yf + yf * yf      # only used to pick a representative

        best_n = size2(a, b)
        best_a, best_b = a.copy(), b.copy()
        for step in range(1, max_period + 1):
            a, b = np_step(a, b)
            assert int(np.abs(a).max()) <= cap and int(np.abs(b).max()) <= cap
            back = (a == a0) & (b == b0) & (period == 0)
            period[back] = step
            n = size2(a, b)
            better = (n < best_n) | ((n == best_n) & ((a < best_a) | ((a == best_a) & (b < best_b))))
            best_n = np.where(better, n, best_n)
            best_a = np.where(better, a, best_a)
            best_b = np.where(better, b, best_b)
        undecided += int((period == 0).sum())
        ok = period > 0
        for x, y, on in zip(best_a[ok].tolist(), best_b[ok].tolist(), line[ok].tolist()):
            minima[(x, y, on)] = minima.get((x, y, on), 0) + 1
    cycles: dict[tuple, dict] = {}
    counts = {"on_line": {"left": left["on_line"]}, "off_line": {"left": left["off_line"]}}
    for (x, y, on), count in minima.items():
        cyc, z = [], (x, y)
        while True:
            cyc.append(z)
            z = e_step(z)
            if z == (x, y):
                break
        key = canonical_cycle(cyc)
        if key not in cycles:
            cycles[key] = {"least_norm": e_norm(key[0]), "a_point": list(key[0]),
                           "two_sign_form": list(to_triple(key[0])),
                           "on_a_sign_line": all(on_a_sign_line(q) for q in key),
                           "cycles_in_its_class": class_size(key),
                           "starts": 0, **cycle_data(list(key))}
        cycles[key]["starts"] += count
        where = "on_line" if on else "off_line"
        label = ("cycle_on_a_line" if cycles[key]["on_a_sign_line"]
                 else "cycle_off_the_lines")
        counts[where][label] = counts[where].get(label, 0) + count
    listed = sorted(cycles.values(), key=lambda c: (c["steps"], c["least_norm"]))
    kinds: dict[str, dict] = {}
    for c in listed:
        key = f"{c['steps']},{c['odd_steps']}," + ("line" if c["on_a_sign_line"] else "off")
        entry = kinds.setdefault(key, {"steps": c["steps"], "odd_steps": c["odd_steps"],
                                       "gap": c["gap"], "on_a_sign_line": c["on_a_sign_line"],
                                       "classes": 0, "cycles": 0,
                                       "bound_on_least_odd_size": cycle_bound(
                                           c["steps"], c["odd_steps"])})
        entry["classes"] += 1
        entry["cycles"] += c["cycles_in_its_class"]
    complete = complete_up_to(radius, cap)
    for entry in kinds.values():
        k, s, gap = entry["steps"], entry["odd_steps"], entry["gap"]
        entry["words"] = math.comb(k, s) * 3 ** s
        entry["cycles_expected_if_carries_were_random"] = entry["words"] / (gap * gap * k)
        entry["complete"] = k <= complete
    off = counts["off_line"]
    empty = {}
    for k, s in ((5, 3), (13, 8), (27, 17), (46, 29), (65, 41)):
        gap = 2 ** k - 3 ** s
        if k <= complete and not any(c["steps"] == k and c["odd_steps"] == s for c in listed):
            empty[f"{k},{s}"] = {
                "cycles": 0, "integer_estimate": math.comb(k, s) / (abs(gap) * k),
                "cycles_expected_if_carries_were_random":
                    math.comb(k, s) * 3 ** s / (gap * gap * k)}
    return {
        "radius": radius, "starts": starts, "left_means_a_coordinate_above": cap,
        "undecided": undecided,
        "every_cycle_with_at_most_this_many_steps_is_listed": complete,
        "kinds_checked_and_empty": empty,
        "counts": counts,
        "off_line_fraction_that_left": off.get("left", 0) / max(1, sum(off.values())),
        "kinds": kinds,
        "every_cycle_satisfies_the_carry_rule": all(
            c["fixed_point_formula_holds"] and c["carries_congruent_mod_gap"] for c in listed),
        "pairs_up_to_200_steps_not_covered": uncovered_pairs(radius, 200),
        "cycles_up_to_signs_and_swap": listed,
    }


def drift(samples: int, steps: int, seed: int) -> dict:
    """Along orbits of large random starting points: how often each parity class occurs, and
    the mean growth of log|z| per step."""
    rng = np.random.default_rng(seed)
    classes = {"even": 0, "+": 0, "-": 0, "|": 0}
    even_after_odd = odd_steps = 0
    growth = 0.0
    total = 0
    for _ in range(samples):
        z = (int(rng.integers(10 ** 9, 10 ** 10)), int(rng.integers(10 ** 9, 10 ** 10)))
        start = 0.5 * math.log(e_norm(z))
        prev_odd = False
        for _ in range(steps):
            u = parity_sign(z)
            name = "even" if u is None else SIGN_NAMES[SIGNS.index(u)]
            classes[name] += 1
            if prev_odd:
                odd_steps += 1
                even_after_odd += u is None
            prev_odd = u is not None
            z = e_step(z)
            total += 1
        growth += 0.5 * math.log(e_norm(z)) - start
    return {
        "samples": samples, "steps_each": steps,
        "class_frequencies": {k: v / total for k, v in classes.items()},
        "even_right_after_an_odd_step": even_after_odd / odd_steps,
        "mean_growth_of_log_size_per_step": growth / total,
        "predicted_growth_if_classes_are_equally_likely":
            0.75 * math.log(1.5) - 0.25 * math.log(2),
        "same_for_the_integer_map": 0.5 * math.log(1.5) - 0.5 * math.log(2),
    }


# ---------------------------------------------------------------------------------------------
# P6: the three-sign Liouville function
# ---------------------------------------------------------------------------------------------

def big_omega_mod3(limit: int) -> np.ndarray:
    """Omega(n) mod 3 for 0 <= n <= limit (Omega = number of prime factors with repetition).
    Entry 0 is unused."""
    rest = np.arange(limit + 1, dtype=np.int64)
    omega = np.zeros(limit + 1, dtype=np.int8)
    root = math.isqrt(limit)
    sieve = np.ones(root + 1, dtype=bool)
    sieve[:2] = False
    for p in range(2, root + 1):
        if not sieve[p]:
            continue
        sieve[p * p::p] = False
        q = p
        while q <= limit:
            omega[q::q] += 1
            rest[q::q] //= p
            q *= p
    omega += (rest > 1).astype(np.int8)
    omega %= 3
    return omega


def omega_slow(n: int) -> int:
    count, p = 0, 2
    while p * p <= n:
        while n % p == 0:
            n //= p
            count += 1
        p += 1
    return count + (n > 1)


def liouville3(log2_n: int, ks: dict[str, int], seed: int) -> dict:
    n_max = 2 ** log2_n
    maps = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}
    reach = 0
    for name, (a, b) in maps.items():
        reach = max(reach, int(n_max * (a / 2) ** ks[name]) + 2 ** 10)
    omega = big_omega_mod3(reach)
    roots = np.array([1, W, W * W])
    lam = roots[omega]
    rng = np.random.default_rng(seed)
    noise = roots[rng.integers(0, 3, size=reach + 1)]
    n = np.arange(1, n_max, dtype=np.int64)
    out = {"N": n_max, "table_up_to": reach, "maps": {}}
    for name, (a, b) in maps.items():
        rows = []
        x = n.copy()
        for k in range(1, ks[name] + 1):
            x = np.where(x & 1 == 1, a * x + b, x) >> 1
            assert int(x.max()) <= reach and int(x.min()) >= 1
            prod = lam[n] * np.conj(lam[x])
            mean = complex(prod.sum()) / n_max
            target = W ** k / 2 ** k
            divisible = n % 2 ** k == 0
            exact = bool(np.allclose(prod[divisible], W ** k))
            rest_sum = complex(prod[~divisible].sum())
            control = complex((lam[n][~divisible] * np.conj(noise[x][~divisible])).sum())
            rows.append({
                "k": k,
                "mean": [mean.real, mean.imag],
                "target_w^k_over_2^k": [target.real, target.imag],
                "distance": abs(mean - target),
                "multiples_of_2^k_give_exactly_w^k": exact,
                "rest_over_sqrt_N": abs(rest_sum) / math.sqrt(n_max),
                "control_over_sqrt_N": abs(control) / math.sqrt(n_max),
            })
        out["maps"][name] = rows
    # how fast the average approaches its target, and the average of L3 itself
    trend = []
    x = np.where(n & 1 == 1, 3 * n + 1, n) >> 1
    running = np.cumsum(lam[n] * np.conj(lam[x]))
    own = np.cumsum(lam[n])
    for l in range(12, log2_n + 1, 2):
        size = 2 ** l
        dist = abs(complex(running[size - 2]) / size - W / 2)
        mean3 = abs(complex(own[size - 2])) / size
        trend.append({"log2_N": l, "distance_k1_3x+1": dist,
                      "distance_times_sqrt_N": dist * math.sqrt(size),
                      "distance_times_log_N_cubed": dist * math.log(size) ** 3,
                      "mean_of_L3": mean3,
                      "mean_of_L3_times_log_N_to_1.5": mean3 * math.log(size) ** 1.5})
    out["trend"] = trend
    # without the conjugate there is no main term
    x = np.where(n & 1 == 1, 3 * n + 1, n) >> 1
    plain = complex((lam[n] * lam[x]).sum()) / n_max
    out["without_conjugate_k1_3x+1"] = [plain.real, plain.imag]
    out["omega_check"] = all(int(omega[m]) == omega_slow(m) % 3
                             for m in list(range(1, 3000)) + [reach - 7, reach - 1, reach])
    return out


# ---------------------------------------------------------------------------------------------
# P7: one step modulo a prime where w exists
# ---------------------------------------------------------------------------------------------

def cube_root_of_unity(p: int) -> int:
    for g in range(2, p):
        r = pow(g, (p - 1) // 3, p)
        if r != 1:
            return r
    raise ValueError(p)


def step_operator(p: int, units: list[int], sign: int = 1, mult: int = 3) -> np.ndarray:
    """(K f)(x) = average of f(x/2) and f((mult*x + sign*u)/2) over the listed units u."""
    half = pow(2, -1, p)
    k = np.zeros((p, p))
    weight = 1.0 / (1 + len(units))
    for x in range(p):
        k[x, x * half % p] += weight
        for u in units:
            k[x, (mult * x + sign * u) * half % p] += weight
    return k


def second_modulus(k: np.ndarray) -> float:
    vals = np.sort(np.abs(np.linalg.eigvals(k)))
    return float(vals[-2])


def mod_p_facts(limit: int) -> dict:
    primes = [p for p in range(7, limit) if p % 3 == 1
              and all(p % q for q in range(2, math.isqrt(p) + 1))]
    rows = []
    commute = mirror = integer_not = True
    for p in primes:
        r = cube_root_of_unity(p)
        units = [1, r, r * r % p]
        k3 = step_operator(p, units)
        k3_minus = step_operator(p, units, sign=-1)
        k1 = step_operator(p, [1])
        k1_minus = step_operator(p, [1], sign=-1)
        rot = np.zeros((p, p))
        neg = np.zeros((p, p))
        for x in range(p):
            rot[x, r * x % p] = 1          # (rot f)(x) = f(r x)
            neg[x, -x % p] = 1
        commute = commute and np.allclose(k3 @ rot, rot @ k3)
        mirror = (mirror and np.allclose(neg @ k3 @ neg, k3_minus)
                  and np.allclose(neg @ k1 @ neg, k1_minus))
        integer_not = integer_not and not np.allclose(k1 @ neg, neg @ k1)
        order3 = next(e for e in range(1, p) if pow(3, e, p) == 1)
        order5 = next(e for e in range(1, p) if pow(5, e, p) == 1)
        mods5 = np.abs(np.linalg.eigvals(step_operator(p, [1], mult=5)))
        mods_minus = np.abs(np.linalg.eigvals(k1_minus))
        mods1 = np.abs(np.linalg.eigvals(k1))
        mods3 = np.abs(np.linalg.eigvals(k3))
        rows.append({"p": p, "three_sign": second_modulus(k3), "integer": second_modulus(k1),
                     "order_of_3_is_even": order3 % 2 == 0,
                     "order_of_5_is_even": order5 % 2 == 0,
                     "cousin_has_modulus_one_half": bool(np.any(np.abs(mods5 - 0.5) < 1e-8)),
                     "mirror_has_modulus_one_half":
                         bool(np.any(np.abs(mods_minus - 0.5) < 1e-8)),
                     "integer_has_modulus_one_half": bool(np.any(np.abs(mods1 - 0.5) < 1e-8)),
                     "three_sign_has_modulus_one_half": bool(np.any(np.abs(mods3 - 0.5) < 1e-8)),
                     "three_sign_has_modulus_one_quarter":
                         bool(np.any(np.abs(mods3 - 0.25) < 1e-8))})
    return {
        "primes": len(primes), "largest_prime": primes[-1],
        "three_sign_operator_commutes_with_w": bool(commute),
        "negation_exchanges_plus_and_minus_rules": bool(mirror),
        "integer_operator_never_commutes_with_negation": bool(integer_not),
        "integer_has_modulus_one_half_whenever_3_has_even_order": all(
            r["integer_has_modulus_one_half"] for r in rows if r["order_of_3_is_even"]),
        "primes_where_3_has_even_order": sum(r["order_of_3_is_even"] for r in rows),
        "primes_where_integer_has_modulus_one_half": sum(
            r["integer_has_modulus_one_half"] for r in rows),
        "primes_where_mirror_has_modulus_one_half": sum(
            r["mirror_has_modulus_one_half"] for r in rows),
        "primes_where_5_has_even_order": sum(r["order_of_5_is_even"] for r in rows),
        "primes_where_5_has_even_order_and_cousin_has_modulus_one_half": sum(
            r["order_of_5_is_even"] and r["cousin_has_modulus_one_half"] for r in rows),
        "primes_where_cousin_has_modulus_one_half": sum(
            r["cousin_has_modulus_one_half"] for r in rows),
        "primes_with_three_sign_modulus_one_quarter": [
            r["p"] for r in rows if r["three_sign_has_modulus_one_quarter"]],
        "primes_where_three_sign_has_modulus_one_half": sum(
            r["three_sign_has_modulus_one_half"] for r in rows),
        "primes_where_three_sign_has_modulus_one_quarter": sum(
            r["three_sign_has_modulus_one_quarter"] for r in rows),
        "median_second_modulus_three_sign": float(np.median([r["three_sign"] for r in rows])),
        "median_second_modulus_integer": float(np.median([r["integer"] for r in rows])),
        "rows": rows,
    }


# ---------------------------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--radius", type=int, default=1400,
                        help="radius of the fast census (default 1400, about 4 minutes)")
    parser.add_argument("--exact-radius", type=int, default=60,
                        help="radius of the exact (big-integer) census used as a cross-check")
    parser.add_argument("--log2-n", type=int, default=22)
    parser.add_argument("--mod-p-limit", type=int, default=400)
    parser.add_argument("--out", default=str(HERE / "results.json"))
    args = parser.parse_args()

    result = {
        "P1_meme_arithmetic": meme_arithmetic_facts(6),
        "P2_P3_eisenstein": eisenstein_facts(12),
        "P4_meme_collatz": meme_collatz_facts(5000),
        "P5_symmetry": symmetry_facts(40, 5000),
        "P5_census_exact": census(args.exact_radius, 40, 6000),
        "P5_census_box": census(60, 40, 6000, box=True),
        "P5_estimates": coin_flip_estimates(),
        "P5_integer_patterns_that_close": {"8,5": integer_patterns_that_close(8, 5),
                                           "19,12": integer_patterns_that_close(19, 12)},
        "P5_closing_patterns": {
            "8,5": closing_patterns(8, 5),
            "11,7": closing_patterns(11, 7),
            "19,12": closing_patterns(19, 12),
            "19,12 modulo 23": closing_patterns(19, 12, 23),
            "19,12 modulo 311": closing_patterns(19, 12, 311)},
        "P5_census": census_fast(args.radius),
        "P5_drift": drift(200, 3000, 1),
        "P6_liouville3": liouville3(args.log2_n, {"3x+1": 4, "3x-1": 4, "5x+1": 2}, 7),
        "P7_mod_p": mod_p_facts(args.mod_p_limit),
    }
    # loops between the rays come in families of six; if families turned up independently at
    # the coin-flip rate, how often would there be as many as were found at (19, 12)?
    families = result["P5_census"]["kinds"].get("19,12,off", {}).get("classes", 0)
    expected = result["P5_estimates"]["19,12"]["three_signs"] / 6
    result["P5_chance_at_the_pythagorean_comma"] = {
        "families_found": families, "families_expected": expected,
        "chance_of_that_many_or_more": poisson_tail(expected, families)}
    out = Path(args.out)
    out.write_text(json.dumps(result, indent=1), encoding="utf-8")

    for key in ("P1_meme_arithmetic", "P2_P3_eisenstein", "P4_meme_collatz", "P5_symmetry",
                "P5_drift"):
        print(key, json.dumps(result[key]))
    x = result["P5_census_exact"]
    print("P5_census_exact", {k: x[k] for k in ("radius", "starts", "counts", "cycle_kinds")})
    x = result["P5_census_box"]
    print("P5_census_box", {k: x[k] for k in ("radius", "starts", "counts",
                                              "fraction_of_all_starts_that_left")})
    for key in ("P5_estimates", "P5_integer_patterns_that_close", "P5_closing_patterns",
                "P5_chance_at_the_pythagorean_comma"):
        print(key, json.dumps(result[key]))
    c = result["P5_census"]
    print("P5_census", {k: v for k, v in c.items()
                        if k not in ("cycles_up_to_signs_and_swap", "kinds")})
    for name, kind in c["kinds"].items():
        print("  kind", name, kind)
    for cyc in c["cycles_up_to_signs_and_swap"]:
        print("  cycle", {k: cyc[k] for k in ("steps", "odd_steps", "a_point", "least_norm",
                                             "on_a_sign_line", "odd_steps_by_sign",
                                             "cycles_in_its_class", "largest_size",
                                             "starts")})
    for name, rows in result["P6_liouville3"]["maps"].items():
        for row in rows:
            print("P6", name, {k: (round(v, 5) if isinstance(v, float) else
                                   [round(t, 5) for t in v] if isinstance(v, list) else v)
                               for k, v in row.items()})
    for row in result["P6_liouville3"]["trend"]:
        print("P6 trend", {k: round(v, 5) for k, v in row.items()})
    print("P6 without conjugate", result["P6_liouville3"]["without_conjugate_k1_3x+1"],
          "omega check", result["P6_liouville3"]["omega_check"])
    print("P7", {k: v for k, v in result["P7_mod_p"].items() if k != "rows"})
    print("wrote", out)


if __name__ == "__main__":
    main()
