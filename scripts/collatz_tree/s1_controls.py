"""SCRUM-106 S1, second part: how much does the answer depend on the control?

s1_kinship.py compares the tree distance from a to a relative (5a, a + 729, ...)
with the distance from a to a matched stranger. For the strong relations
(2a, 4a + 1, a + 1, 3a) the choice of stranger does not matter. For the weak
ones it does, so this script asks the question three ways, in three windows:

  wide stranger    same remainder mod 96 as the relative, within 5% of its size
  tight stranger   same remainder mod 96 as the relative, within 0.1% of its size
                   (never fewer than two steps of 96 either way, so up to 0.2% for
                   a + 729 and a + 1024 in the first window)
  null row         one wide stranger against another: the test should find nothing

Each comparison is paired (the same a is in both pairs) and reports two things:
the difference in the depth of the merge point (how much road the two share with
a) and the difference in tree distance. Merge depth is the sharper of the two:
tree distance is minus twice the merge depth plus the other number's own depth,
and that last part is noise here. z is the difference over its standard error.
The two strangers are also compared with each other.

For a + 729 and a + 1024 neither stranger controls for nearness: the tight one
lies anywhere from a few dozen to a few thousand away from a. So those two get a
third stranger, at the same distance from a: the relative plus or minus 96 or 192.
It keeps the remainder mod 96, but only the last 5 or 6 bits of a (not 10) and
only its remainder mod 3 (not mod 729). In the first window the tight stranger is
this same stranger, drawn a second time. Because the question it answers is a
small one, it is also run on a second, separate sample of a.

Slow: about eleven minutes.

Run: python -X utf8 scripts/collatz_tree/s1_controls.py
Writes research/collatz-tree-and-orbit-properties/results/s1_controls.json
"""

import numpy as np

import common

from collatz.tree import coalescence, depth

SAMPLE = 50_000
WINDOWS = [(100_000, 200_000), (1_000_000, 2_000_000), (3_000_000, 4_000_000)]
RELATIONS = {
    "5a": lambda a: 5 * a,
    "7a": lambda a: 7 * a,
    "11a": lambda a: 11 * a,
    "13a": lambda a: 13 * a,
    "a + 729": lambda a: a + 729,
    "a + 1024": lambda a: a + 1024,
}
WIDE, TIGHT = 1920, 96_000        # the stranger is b + 96 r with |r| <= b / this, so within 5% or 0.1% of b
OFFSETS = ("a + 729", "a + 1024")
NEAR_STEPS = (-2, -1, 1, 2)       # the same-distance stranger is b + 96 r for one of these r


def stranger(b, rng, divisor):
    reach = max(2, b // divisor)
    while True:
        r = int(rng.integers(-reach, reach + 1))
        if r != 0 and b + 96 * r > 0:
            return b + 96 * r


def compare(first, second):
    """Paired mean difference and its z, for tree distance and for merge depth. Inputs: lists of (i, j)."""
    first, second = np.array(first, dtype=float), np.array(second, dtype=float)
    distance = first.sum(axis=1) - second.sum(axis=1)
    merge_depth = second[:, 0] - first[:, 0]          # fewer steps from a to the merge point = a deeper merge point
    out = {}
    for name, v in (("distance", distance), ("merge_depth", merge_depth)):
        out[name] = float(v.mean())
        out[name + "_z"] = float(v.mean() / (v.std() / np.sqrt(len(v))))
    return out


def main():
    rows = []
    for w, (lo, hi) in enumerate(WINDOWS):
        rng = np.random.default_rng(2000 + w)
        starts = rng.choice(np.arange(lo, hi), size=SAMPLE, replace=False).tolist()
        kept = {}
        for name, f in RELATIONS.items():
            related, wide, tight = [], [], []
            for a in starts:
                b = f(a)
                related.append(coalescence(a, b)[1:])
                wide.append(coalescence(a, stranger(b, rng, WIDE))[1:])
                tight.append(coalescence(a, stranger(b, rng, TIGHT))[1:])
            row = {"window": [lo, hi], "relation": name,
                   "against_wide_stranger": compare(related, wide),
                   "against_tight_stranger": compare(related, tight),
                   "wide_stranger_against_tight_stranger": compare(wide, tight)}
            rows.append(row)
            kept[name] = (row, related)
            print(f"[{lo:>9,},{hi:>9,}) {name:<9} vs wide: distance {row['against_wide_stranger']['distance']:+6.2f} "
                  f"(z {row['against_wide_stranger']['distance_z']:+5.1f}), merge depth "
                  f"{row['against_wide_stranger']['merge_depth']:+5.2f} (z {row['against_wide_stranger']['merge_depth_z']:+5.1f})"
                  f"   vs tight: distance {row['against_tight_stranger']['distance']:+6.2f} "
                  f"(z {row['against_tight_stranger']['distance_z']:+5.1f}), merge depth "
                  f"{row['against_tight_stranger']['merge_depth']:+5.2f} (z {row['against_tight_stranger']['merge_depth_z']:+5.1f})",
                  flush=True)
        one, two = [], []
        for a in starts:
            one.append(coalescence(a, stranger(5 * a, rng, WIDE))[1:])
            two.append(coalescence(a, stranger(5 * a, rng, WIDE))[1:])
        row = {"window": [lo, hi], "relation": "null: two wide strangers of 5a", "against_wide_stranger": compare(one, two)}
        rows.append(row)
        print(f"[{lo:>9,},{hi:>9,}) null      distance {row['against_wide_stranger']['distance']:+6.2f} "
              f"(z {row['against_wide_stranger']['distance_z']:+5.1f}), merge depth "
              f"{row['against_wide_stranger']['merge_depth']:+5.2f} (z {row['against_wide_stranger']['merge_depth_z']:+5.1f})",
              flush=True)
        near_rng = np.random.default_rng(3000 + w)        # its own stream, so the rows above do not move
        for name in OFFSETS:
            row, related = kept[name]
            near = [coalescence(a, RELATIONS[name](a) + 96 * int(near_rng.choice(NEAR_STEPS)))[1:] for a in starts]
            row["against_stranger_at_the_same_distance"] = compare(related, near)
            print(f"[{lo:>9,},{hi:>9,}) {name:<9} vs a stranger at the same distance: merge depth "
                  f"{row['against_stranger_at_the_same_distance']['merge_depth']:+5.2f} "
                  f"(z {row['against_stranger_at_the_same_distance']['merge_depth_z']:+5.1f})", flush=True)
        again_rng = np.random.default_rng(4000 + w)       # the same control on a second, separate sample of a
        fresh = again_rng.choice(np.arange(lo, hi), size=SAMPLE, replace=False).tolist()
        for name in OFFSETS:
            row, f = kept[name][0], RELATIONS[name]
            related = [coalescence(a, f(a))[1:] for a in fresh]
            met = [coalescence(a, f(a) + 96 * int(again_rng.choice(NEAR_STEPS))) for a in fresh]
            row["against_stranger_at_the_same_distance_second_sample"] = compare(related, [m[1:] for m in met])
            row["mean_road_shared_with_that_stranger"] = float(np.mean([depth(m[0]) for m in met]))
            row["mean_steps_from_a_to_where_they_meet"] = float(np.mean([m[1] for m in met]))
            print(f"[{lo:>9,},{hi:>9,}) {name:<9} second sample: merge depth "
                  f"{row['against_stranger_at_the_same_distance_second_sample']['merge_depth']:+5.2f} "
                  f"(z {row['against_stranger_at_the_same_distance_second_sample']['merge_depth_z']:+5.1f}); "
                  f"road shared with the stranger {row['mean_road_shared_with_that_stranger']:.1f} levels, "
                  f"{row['mean_steps_from_a_to_where_they_meet']:.1f} steps from a", flush=True)
    common.save_json("s1_controls", {"sample_per_window": SAMPLE, "wide_stranger_within": "5%",
                                     "tight_stranger_within": "0.1%",
                                     "same_distance_stranger": "the relative plus or minus 96 or 192", "rows": rows})


if __name__ == "__main__":
    main()
