"""SCRUM-106 S1, second part: how much does the answer depend on the control?

s1_kinship.py compares the tree distance from a to a relative (5a, a + 729, ...)
with the distance from a to a matched stranger. For the strong relations
(2a, 4a + 1, a + 1, 3a) the choice of stranger does not matter. For the weak
ones it does, so this script asks the question three ways, in three windows:

  wide stranger    same remainder mod 96 as the relative, within 5% of its size
  tight stranger   same remainder mod 96 as the relative, within 0.1% of its size
  null row         one wide stranger against another: the test should find nothing

Each comparison is paired (the same a is in both pairs) and reports two things:
the difference in tree distance, and the difference in the depth of the merge
point (how much road the two share). z is the difference over its standard error.

Slow: about seven minutes.

Run: python -X utf8 scripts/collatz_tree/s1_controls.py
Writes research/collatz-tree-and-orbit-properties/results/s1_controls.json
"""

import numpy as np

import common

from collatz.tree import coalescence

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
        for name, f in RELATIONS.items():
            related, wide, tight = [], [], []
            for a in starts:
                b = f(a)
                related.append(coalescence(a, b)[1:])
                wide.append(coalescence(a, stranger(b, rng, WIDE))[1:])
                tight.append(coalescence(a, stranger(b, rng, TIGHT))[1:])
            row = {"window": [lo, hi], "relation": name,
                   "against_wide_stranger": compare(related, wide),
                   "against_tight_stranger": compare(related, tight)}
            rows.append(row)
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
    common.save_json("s1_controls", {"sample_per_window": SAMPLE, "wide_stranger_within": "5%",
                                     "tight_stranger_within": "0.1%", "rows": rows})


if __name__ == "__main__":
    main()
