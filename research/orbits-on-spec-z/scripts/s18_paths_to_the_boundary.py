"""S18: a Collatz orbit as a path to the boundary.

Note: research/orbits-on-spec-z/Paths to the Boundary.md

The page "Paths to the boundary" (a proposed solution to Problem 1 of Kaczynski's 1967
dissertation) draws nested arches over nested intervals of a line and a path that crosses
them on its way down to a point of the line.  This script builds the same picture from the
Collatz map and checks the statements the note makes about it.

The picture.  Level k of the tree has 2^k arches.  An arch is the set of numbers whose first
k steps have a given pattern of odd and even.  Going down one level means learning one more
step.  A number n traces one path; the path ends at the point of the boundary whose binary
digits are the parities of the whole orbit.  Call that point the end of n.

  A  The map "number -> first k parities" is a symmetry of the binary tree: one-to-one on
     residues modulo 2^k and compatible with every coarser level.  Three maps, k up to 12.
  B  One step of the map is one zoom: the end of T(n) is the end of n with its first digit
     removed.
  C  Ends as fractions.  If the orbit of n enters a loop, the end is P - 2^j W / (2^e - 1),
     with P the first j parities read as a binary number and W the loop's e parities.  For
     3x + 1 on 1..20000 every end is a whole number divided by 3.  For 3x - 1 the ends are
     whole numbers, sevenths and 2047ths.  For 5x + 1 most orbits leave every bound we set.
  D  The mirror: the end of n under 3x - 1 is the end of -n under 3x + 1.
  E  At any finite level nothing is decided: the numbers 0 .. 2^k - 1 land one in each arch.
  F  The figure.

Run from the repo root:  python research/orbits-on-spec-z/scripts/s18_paths_to_the_boundary.py
(it also runs from the vault folder).
"""
from __future__ import annotations

from collections import Counter
from fractions import Fraction

import slib
from slib import hstyle

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.transforms import offset_copy

MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}
K_TREE = 12
N_ENDS = 20000
SIZE_CAP = 10 ** 30          # an orbit that passes this is recorded as "not decided"
K_CHECK = 64


def step(n: int, a: int, b: int) -> int:
    return n // 2 if n % 2 == 0 else (a * n + b) // 2


def parities(n: int, k: int, a: int, b: int) -> list[int]:
    out = []
    for _ in range(k):
        out.append(n % 2)
        n = step(n, a, b)
    return out


def end_mod(n: int, k: int, a: int, b: int) -> int:
    """The first k parities of n read as a binary number, first step in the units place."""
    return sum(bit << i for i, bit in enumerate(parities(n, k, a, b)))


# ---------------------------------------------------------------------------------------------
# A, B, E
# ---------------------------------------------------------------------------------------------

def is_tree_symmetry(k: int, a: int, b: int) -> bool:
    """One-to-one on residues modulo 2^k, and the first j parities depend only on n mod 2^j."""
    ends = [end_mod(r, k, a, b) for r in range(2 ** k)]
    if sorted(ends) != list(range(2 ** k)):
        return False
    for j in range(1, k):
        low = 2 ** j
        if any(ends[r] % low != ends[r % low] % low for r in range(2 ** k)):
            return False
    return True


def keeps_distances(k: int, a: int, b: int) -> bool:
    """Two residues agree to exactly j binary digits if and only if their ends do."""
    ends = np.array([end_mod(r, k, a, b) for r in range(2 ** k)], dtype=np.int64)
    r = np.arange(2 ** k, dtype=np.int64)
    diff_in = r[:, None] ^ r[None, :]
    diff_out = ends[:, None] ^ ends[None, :]
    # lowest set bit of each difference (0 stays 0)
    return bool(np.array_equal(diff_in & -diff_in, diff_out & -diff_out))


def step_is_a_zoom(k: int, a: int, b: int, span: int) -> bool:
    return all(end_mod(step(n, a, b), k, a, b) == end_mod(n, k + 1, a, b) >> 1
               for n in range(-span, span + 1))


# ---------------------------------------------------------------------------------------------
# C, D: ends as fractions
# ---------------------------------------------------------------------------------------------

def end_of(n: int, a: int, b: int) -> tuple[Fraction, int, int] | None:
    """(end, steps before the loop, length of the loop), or None if the orbit passes SIZE_CAP.

    A fixed point counts as a loop of length one.
    """
    seen: dict[int, int] = {}
    bits: list[int] = []
    x = n
    while x not in seen:
        if abs(x) > SIZE_CAP:
            return None
        seen[x] = len(bits)
        bits.append(x % 2)
        x = step(x, a, b)
    j = seen[x]
    e = len(bits) - j
    head = sum(bit << i for i, bit in enumerate(bits[:j]))
    loop = sum(bit << i for i, bit in enumerate(bits[j:]))
    return Fraction(head) - Fraction((1 << j) * loop, (1 << e) - 1), j, e


def agrees_with_digits(end: Fraction, n: int, a: int, b: int, k: int = K_CHECK) -> bool:
    """Does the fraction, read as a 2-adic number, have the first k parities of n as digits?"""
    modulus = 1 << k
    value = end.numerator * pow(end.denominator, -1, modulus) % modulus
    return value == end_mod(n, k, a, b)


def as_real(bits: list[int]) -> float:
    """Place the end on the line from 0 to 1: first parity in the halves place, and so on."""
    return sum(bit / 2 ** (i + 1) for i, bit in enumerate(bits))


def on_the_line(n: int, j: int, e: int, a: int, b: int) -> Fraction:
    """The exact place on the line from 0 to 1 of an orbit that enters a loop of length e
    after j steps: its parities read as binary digits after the point."""
    bits = parities(n, j + e, a, b)
    head = sum(Fraction(bit, 2 ** (i + 1)) for i, bit in enumerate(bits[:j]))
    loop = sum(Fraction(bit, 2 ** (i + 1)) for i, bit in enumerate(bits[j:]))
    return head + loop / (2 ** j) / (1 - Fraction(1, 2 ** e))


def no_two_land_together(a: int, b: int, reach: int) -> int:
    """Do the whole numbers -reach .. reach with a decided end land on different points of the
    line?  Returns how many were placed.  (Two different patterns can land on one point only as
    w0111... and w1000..., and a pattern that ends in all zeros belongs to the number 0 alone.)"""
    placed: dict[Fraction, int] = {}
    for n in range(-reach, reach + 1):
        found = end_of(n, a, b)
        if found is None:
            continue
        x = on_the_line(n, found[1], found[2], a, b)
        assert x not in placed, (a, b, n, placed[x])
        placed[x] = n
    return len(placed)


def survey(a: int, b: int, numbers) -> dict:
    by_denominator: Counter = Counter()
    undecided = 0
    for n in numbers:
        found = end_of(n, a, b)
        if found is None:
            undecided += 1
            continue
        end = found[0]
        assert agrees_with_digits(end, n, a, b), (n, a, b)
        by_denominator[end.denominator] += 1
    return {"by_denominator": dict(sorted(by_denominator.items())), "not_decided": undecided}


# ---------------------------------------------------------------------------------------------
# F: the figure
# ---------------------------------------------------------------------------------------------

def path_points(bits: list[int], levels: int) -> tuple[list[float], list[float]]:
    """The tops of the arches the path passes, level 0 to `levels`, then the end itself."""
    xs, ys = [], []
    for k in range(levels + 1):
        left = sum(bit / 2 ** (i + 1) for i, bit in enumerate(bits[:k]))
        xs.append(left + 1 / 2 ** (k + 1))
        ys.append(1 / 2 ** (k + 1))
    xs.append(as_real(bits))
    ys.append(0.0)
    return xs, ys


def figure(paths: list[dict]) -> str:
    hstyle.apply()
    fig, ax = plt.subplots(figsize=(10.5, 6.0))
    theta = np.linspace(0, np.pi, 80)
    for k in range(0, 8):
        radius = 1 / 2 ** (k + 1)
        for m in range(2 ** k):
            centre = (m + 0.5) / 2 ** k
            ax.plot(centre + radius * np.cos(theta), radius * np.sin(theta),
                    color=hstyle.AXIS, linewidth=0.8, zorder=1)
    ax.plot([0, 1], [0, 0], color=hstyle.INK2, linewidth=1.0, zorder=2)

    colours = [hstyle.BLUE, hstyle.ORANGE, hstyle.AQUA]
    # the paths of 1 and 27 share their first arch: draw them side by side, 0.8 pt each way
    shifts = [(-0.8, -0.8), (0.8, 0.8), (0.0, 0.0)]
    for item, colour, (dx, dy) in zip(paths, colours, shifts):
        drop = -0.045
        xs, ys = path_points(item["bits"], 12)
        beside = offset_copy(ax.transData, fig=fig, x=dx, y=dy, units="points")
        ax.plot(xs, ys, color=colour, linewidth=2.0, zorder=3, label=item["legend"],
                solid_joinstyle="round", transform=beside)
        ax.plot([xs[-1]], [0], marker="o", markersize=9, color=colour,
                markeredgecolor=hstyle.SURFACE, markeredgewidth=2, zorder=4, linestyle="none")
        ax.annotate(item["label"], xy=(xs[-1], 0), xytext=(xs[-1], drop), ha="center", va="top",
                    fontsize=9, color=hstyle.INK,
                    arrowprops={"arrowstyle": "-", "color": hstyle.AXIS, "linewidth": 0.8})

    ax.text(0.232, 0.262, "first step even", ha="right", va="bottom", fontsize=9, color=hstyle.INK2)
    ax.text(0.768, 0.262, "first step odd", ha="left", va="bottom", fontsize=9, color=hstyle.INK2)
    ax.text(0, 1.165, "A Collatz orbit as a path to the boundary: one arch for each step",
            transform=ax.transAxes, fontsize=11, fontweight="bold", color=hstyle.INK, va="bottom")
    ax.text(0, 1.02, "An arch at level k holds the numbers whose first k steps have the same "
            "pattern of odd and even.\nGoing down, left is an even step and right is an odd step. "
            "A path lands where its pattern,\nread as binary digits after the point, falls on the line "
            "from 0 to 1.",
            transform=ax.transAxes, fontsize=9, color=hstyle.INK2, va="bottom")
    ax.text(-0.012, 0, "0", ha="right", va="center", fontsize=9, color=hstyle.INK2)
    ax.text(1.012, 0, "1", ha="left", va="center", fontsize=9, color=hstyle.INK2)
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.085, 0.52)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), handlelength=1.6)
    out = slib.RESULTS / "s18_paths_to_the_boundary.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out.name


# ---------------------------------------------------------------------------------------------

def main() -> None:
    out: dict = {}

    # A, B, E
    part_a = {}
    for name, (a, b) in MAPS.items():
        for k in range(1, K_TREE + 1):
            assert is_tree_symmetry(k, a, b), (name, k)
        assert keeps_distances(10, a, b), name
        assert step_is_a_zoom(20, a, b, 2000), name
        part_a[name] = f"a symmetry of the tree at every level up to {K_TREE}"
    out["A_tree_symmetry"] = part_a
    out["A_ordered_pairs_of_residues_checked_for_distance"] = {
        "for_each_map": 4 ** 10, "maps": len(MAPS), "level": 10, "self_pairs_included": True}
    out["B_step_is_a_zoom"] = "end of T(n) = end of n without its first digit, |n| <= 2000, 20 digits"

    # C: ends of the positive numbers
    part_c = {name: survey(a, b, range(1, N_ENDS + 1)) for name, (a, b) in MAPS.items()}
    assert part_c["3x+1"] == {"by_denominator": {3: N_ENDS}, "not_decided": 0}
    assert set(part_c["3x-1"]["by_denominator"]) == {1, 7, 2047}
    assert part_c["3x-1"]["not_decided"] == 0
    assert set(part_c["5x+1"]["by_denominator"]) == {31, 127}
    out["C_ends_of_1_to_20000"] = part_c

    examples = {}
    for label, n, (a, b) in (("1 under 3x+1", 1, MAPS["3x+1"]), ("2 under 3x+1", 2, MAPS["3x+1"]),
                             ("3 under 3x+1", 3, MAPS["3x+1"]), ("27 under 3x+1", 27, MAPS["3x+1"]),
                             ("1 under 3x-1", 1, MAPS["3x-1"]), ("5 under 3x-1", 5, MAPS["3x-1"]),
                             ("10 under 3x-1", 10, MAPS["3x-1"]),
                             ("17 under 3x-1", 17, MAPS["3x-1"]), ("1 under 5x+1", 1, MAPS["5x+1"]),
                             ("13 under 5x+1", 13, MAPS["5x+1"]), ("7 under 5x+1", 7, MAPS["5x+1"])):
        found = end_of(n, a, b)
        if found is None:
            examples[label] = "not decided: the orbit passes 10^30"
            continue
        end, j, e = found
        examples[label] = {"end": str(end), "steps_before_the_loop": j, "loop_length": e,
                           "on_the_line_0_to_1": round(as_real(parities(n, 200, a, b)), 6)}
    assert examples["1 under 3x+1"]["end"] == "-1/3"
    assert examples["2 under 3x+1"]["end"] == "-2/3"
    assert examples["3 under 3x+1"]["end"] == "-23/3"
    assert examples["1 under 3x-1"]["end"] == "-1"
    assert examples["5 under 3x-1"]["end"] == "-3/7"
    assert examples["10 under 3x-1"]["end"] == "-6/7"
    assert examples["7 under 5x+1"] == "not decided: the orbit passes 10^30"
    assert abs(examples["1 under 3x+1"]["on_the_line_0_to_1"] - 2 / 3) < 1e-6
    assert abs(examples["5 under 3x-1"]["on_the_line_0_to_1"] - 6 / 7) < 1e-6
    assert abs(as_real(parities(10, 200, 3, -1)) - 3 / 7) < 1e-9
    out["C_examples"] = examples

    # ends with denominator 3 are exactly the orbits that reach 1 -> 2 -> 1 (3x + 1, |n| <= 3000)
    for n in range(-3000, 3001):
        end, j, e = end_of(n, 3, 1)
        x = n
        for _ in range(j):
            x = step(x, 3, 1)
        assert (end.denominator == 3) == (x in (1, 2)), n
    out["C_denominator_3_iff_reaches_1"] = "checked for |n| <= 3000"

    # on the line from 0 to 1 two patterns can coincide (0111... and 1000... are both 1/2),
    # but no two whole numbers do
    assert Fraction(1, 4) / (1 - Fraction(1, 2)) == Fraction(1, 2)      # 0.0111... = 0.1000...
    assert on_the_line(1, 0, 2, 3, 1) == Fraction(2, 3)
    assert on_the_line(10, 0, 3, 3, -1) == Fraction(3, 7)
    out["C_whole_numbers_placed_on_the_line_all_different"] = {
        name: no_two_land_together(a, b, 3000) for name, (a, b) in MAPS.items()}

    # D: the mirror
    for n in range(1, N_ENDS + 1):
        assert end_of(n, 3, -1)[0] == end_of(-n, 3, 1)[0], n
    negative = survey(3, 1, range(-N_ENDS, 0))
    assert negative == part_c["3x-1"]
    out["D_mirror"] = {"end of n under 3x-1 equals end of -n under 3x+1": f"n = 1..{N_ENDS}",
                       "ends_of_-1_to_-20000_under_3x+1": negative}

    # E: one number in each arch
    part_e = {}
    for name, (a, b) in MAPS.items():
        for k in (4, 8, 12):
            assert sorted(end_mod(n, k, a, b) for n in range(2 ** k)) == list(range(2 ** k))
        part_e[name] = "the numbers 0 .. 2^k - 1 land one in each arch, k = 4, 8, 12"
    out["E_no_finite_level_decides"] = part_e

    # F: the figure
    paths = []
    for legend, label, n, (a, b) in (
            ("1 under 3x + 1", "1 lands at 2/3", 1, MAPS["3x+1"]),
            ("27 under 3x + 1", None, 27, MAPS["3x+1"]),
            ("10 under 3x − 1", "10 (under 3x − 1) lands at 3/7", 10, MAPS["3x-1"])):
        bits = parities(n, 200, a, b)
        if label is None:
            label = f"27 lands at about {as_real(bits):.4f}"
        paths.append({"legend": legend, "label": label, "bits": bits})
    out["F_figure"] = figure(paths)
    out["F_end_of_27_on_the_line"] = round(as_real(paths[1]["bits"]), 6)

    path = slib.save_json("s18_paths_to_the_boundary", out)
    print(f"all checks passed; wrote {path.name} and {out['F_figure']}")
    for name in MAPS:
        print(f"  {name}: {part_c[name]}")
    print("  examples:", {k: (v if isinstance(v, str) else v["end"]) for k, v in examples.items()})


if __name__ == "__main__":
    main()
