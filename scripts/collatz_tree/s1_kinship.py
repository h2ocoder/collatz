"""SCRUM-106 S1: kinship. Which numbers are close in the tree, and does arithmetic predict it?

Two orbits that meet stay together. For a pair (a, b):
  merge point   = the first value both orbits reach
  kinship       = depth of the merge point (how much of the road to 1 they share)
  tree distance = steps from a to the merge point + steps from b to it

Questions:
1. What does the kinship table of 1..256 look like in counting order and in tree order?
2. For b made from a by arithmetic (a + 1, 2a, 3a, 4a + 1, 5a, 7a, a + 1024, a + 729)
   is b closer to a in the tree than a matched stranger b'? The stranger has the same
   remainder mod 96 as b and lies within 5% of it.
3. Neighbours: how often do n and n + 1 have the same number of steps, and how quickly do they merge?

Run: python -X utf8 scripts/collatz_tree/s1_kinship.py
Writes research/collatz-tree-and-orbit-properties/results/s1_kinship.json
       .../figures/kinship_table.png
"""

import numpy as np

import common
from common import INK, INK_2, SEQUENTIAL, plt

from collatz.core import orbit
from collatz.tree import coalescence, depth_table, kinship_table

RNG = np.random.default_rng(106)
LO, HI = 100_000, 200_000
SAMPLE = 10_000

RELATIONS = {
    "a + 1 (neighbour)": lambda a: a + 1,
    "2a": lambda a: 2 * a,
    "3a": lambda a: 3 * a,
    "4a + 1 (a odd: its sibling in the odd tree)": lambda a: 4 * a + 1,
    "5a": lambda a: 5 * a,
    "7a": lambda a: 7 * a,
    "a + 1024 (same last 10 bits)": lambda a: a + 1024,
    "a + 729 (same remainder mod 729)": lambda a: a + 729,
}


def stranger(b):
    """Same remainder mod 96 as b, within 5% of it, otherwise arbitrary."""
    reach = max(2, b // 1920)
    while True:
        r = int(RNG.integers(-reach, reach + 1))
        if r != 0 and b + 96 * r > 0:
            return b + 96 * r


def pair_stats(pairs):
    dist, shared, quick = [], [], []
    for a, b in pairs:
        merge, i, j = coalescence(a, b)
        dist.append(i + j)
        da, db = len(orbit(a)) - 1, len(orbit(b)) - 1
        shared.append((da - i) / max(da, db))
        quick.append(i <= 10 and j <= 10)
    dist = np.array(dist)
    return {
        "pairs": len(pairs),
        "median_tree_distance": float(np.median(dist)),
        "mean_tree_distance": float(dist.mean()),
        "standard_error": float(dist.std() / np.sqrt(len(dist))),
        "share_merged_within_10_steps": float(np.mean(quick)),
        "mean_share_of_road_shared": float(np.mean(shared)),
    }


def relations():
    out = {}
    starts = RNG.choice(np.arange(LO, HI), size=SAMPLE, replace=False).tolist()
    for name, f in RELATIONS.items():
        pool = [a for a in starts if a % 2 == 1] if name.startswith("4a + 1") else starts
        related = pair_stats([(a, f(a)) for a in pool])
        control = pair_stats([(a, stranger(f(a))) for a in pool])
        z = (related["mean_tree_distance"] - control["mean_tree_distance"]) / np.hypot(
            related["standard_error"], control["standard_error"])
        out[name] = {"related": related, "matched_stranger": control, "z_of_mean_distance": float(z)}
        print(f"   {name:<46} median distance {related['median_tree_distance']:>6.1f} vs stranger "
              f"{control['median_tree_distance']:>6.1f}  (z = {z:+.1f}), merged within 10 steps: "
              f"{related['share_merged_within_10_steps']:.3f} vs {control['share_merged_within_10_steps']:.3f}")
    return out


def neighbours(limit=2_000_000):
    d = depth_table(limit + 1)
    n = np.arange(limit // 2, limit)
    same = float((d[n] == d[n + 1]).mean())
    other = RNG.integers(limit // 2, limit, size=len(n))
    same_random = float((d[n] == d[other]).mean())
    by_mod8 = {str(r): float((d[n[n % 8 == r]] == d[n[n % 8 == r] + 1]).mean()) for r in range(8)}
    sample = RNG.choice(n, size=20_000, replace=False).tolist()
    steps = np.array([max(coalescence(a, a + 1)[1:]) for a in sample])
    merged_by = {str(j): float((steps <= j).mean()) for j in (3, 5, 8, 12, 20, 40, 80)}
    # runs of consecutive numbers with one step count
    change = np.flatnonzero(np.diff(d[limit // 2: limit]) != 0)
    runs = np.diff(np.concatenate(([-1], change, [limit - limit // 2 - 1])))
    return {
        "range": [limit // 2, limit],
        "share_of_n_with_same_steps_as_n_plus_1": same,
        "share_with_same_steps_as_a_random_number": same_random,
        "by_n_mod_8": by_mod8,
        "share_of_neighbours_merged_within_j_steps": merged_by,
        "longest_run_of_equal_step_counts": int(runs.max()),
        "mean_run_length": float(runs.mean()),
    }


def tree_order(numbers):
    """Numbers sorted so that every branch of the tree is a contiguous block (depth-first order)."""
    return sorted(numbers, key=lambda n: orbit(n)[::-1])


def fig_table(size=256):
    numbers = list(range(1, size + 1))
    table = kinship_table(numbers)
    order = tree_order(numbers)
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 6.3), gridspec_kw={"wspace": 0.12})
    vmax = float(table.to_numpy().max())
    for ax, idx, title in (
        (axes[0], numbers, "Counting order: 1, 2, 3, …"),
        (axes[1], order, "Tree order: each branch kept together"),
    ):
        im = ax.imshow(table.loc[idx, idx].to_numpy(), cmap=SEQUENTIAL, vmin=0, vmax=vmax, interpolation="nearest")
        ax.set_title(title, fontsize=10.5)
        ax.grid(False)
        ticks = list(range(0, size, 32))
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        ax.set_xticklabels([str(idx[t]) for t in ticks], fontsize=8)
        ax.set_yticklabels([str(idx[t]) for t in ticks], fontsize=8)
        ax.tick_params(length=2)
    long_road = [i for i, m in enumerate(order) if table.loc[m, 27] >= 100]
    axes[1].annotate("numbers that join the\nlong orbit of 27", xy=(long_road[0], (long_road[0] + long_road[-1]) / 2),
                     xytext=(long_road[0] - 118, (long_road[0] + long_road[-1]) / 2 + 6), fontsize=9, color=INK,
                     va="center", arrowprops=dict(arrowstyle="-", color=INK_2, linewidth=0.8))
    bar = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02)
    bar.set_label("steps of the road to 1 that the two numbers share", color=INK_2)
    bar.outline.set_visible(False)
    fig.suptitle(f"Kinship of the numbers 1 to {size}: the same table in two orders",
                 x=0.01, ha="left", fontsize=12, fontweight="semibold", y=0.97)
    common.save_fig(fig, "kinship_table")
    # the long-orbit family: who shares the most road
    t = table.to_numpy().copy()
    np.fill_diagonal(t, -1)
    best = np.dstack(np.unravel_index(np.argsort(-t, axis=None)[:40:2], t.shape))[0]
    return {
        "size": size,
        "largest_kinship": int(t.max()),
        "closest_pairs_by_shared_road": [[int(a) + 1, int(b) + 1, int(t[a, b])] for a, b in best[:10]],
        "tree_order_first_32": order[:32],
    }


def main():
    common.style()
    print("S1 relations (tree distance against a matched stranger):")
    rel = relations()
    nb = neighbours()
    print("S1 neighbours:", {k: v for k, v in nb.items() if not isinstance(v, dict)})
    print("   merged within j steps:", nb["share_of_neighbours_merged_within_j_steps"])
    print("   same steps by n mod 8:", {k: round(v, 3) for k, v in nb["by_n_mod_8"].items()})
    table = fig_table()
    print("S1 table: closest pairs", table["closest_pairs_by_shared_road"][:5])
    common.save_json("s1_kinship", {"window": [LO, HI], "sample": SAMPLE, "relations": rel, "neighbours": nb,
                                    "table": table})


if __name__ == "__main__":
    main()
