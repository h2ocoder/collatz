"""SCRUM-106 S2: seeds. The smallest set of starting numbers whose orbits cover 1..N.

One quantity organises everything. For each n let

    L(n) = the smallest number other than n whose orbit passes through n
           (the lowest point of the tree above n)

Then
    n is pure (OEIS A061641: on the orbit of no smaller number)  <=>  L(n) > n
    n is a seed for N (on the orbit of no other number up to N)   <=>  L(n) > N

L(n) <= 2n always, so the seeds for N all lie in (N/2, N].

Run: python -X utf8 scripts/collatz_tree/s2_seeds.py [M]      (default 4,000,000)
Writes research/collatz-tree-and-orbit-properties/results/s2_seeds.json
       .../figures/lowest_ancestor.png
"""

import sys
from collections import Counter
from fractions import Fraction

import numpy as np
from matplotlib.patches import Patch

import common
from common import BLUE, INK, MUTED, plt

from collatz.tree import lowest_ancestor, seeds


def main():
    limit = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4_000_000
    common.style()
    low = lowest_ancestor(limit)
    n = np.arange(limit + 1)
    assert low[1] == 2 and low[3] == 6 and low[5] == 3 and low[7] == 9
    assert (low[1:] <= 2 * n[1:]).all()

    # seeds at many N from the one table, checked against the direct definition
    direct = {N: len(seeds(N)) for N in (1_000, 10_000, 100_000)}
    density = []
    for N in (1_000, 10_000, 100_000, 250_000, 500_000, 1_000_000, 2_000_000, 3_000_000, 4_000_000):
        if N > limit:
            continue
        count = int((low[1:N + 1] > N).sum())
        if N in direct:
            assert count == direct[N], (N, count, direct[N])
        density.append({"N": N, "seeds": count, "density": count / N, "minus_one_sixth": count / N - 1 / 6})
    print("S2 seed density:", [(d["N"], round(d["density"], 5)) for d in density])

    # the density at every N, not only the round ones: n is a seed for exactly the N with n <= N < L(n),
    # which is no N at all unless L(n) > n
    ever = low[1:] > n[1:]
    change = np.zeros(limit + 2, dtype=np.int64)
    np.add.at(change, n[1:][ever], 1)
    np.add.at(change, np.minimum(low[1:][ever], limit + 1), -1)
    every = np.cumsum(change)[:limit + 1] / np.maximum(n, 1)
    assert all(abs(every[d["N"]] - d["density"]) < 1e-12 for d in density)
    density_range = {}
    for start in (1_000, 10_000, 100_000, 1_000_000):
        if start < limit:
            part = every[start:]
            density_range[f"from_{start}"] = {"lowest": float(part.min()), "lowest_at_N": int(start + part.argmin()),
                                              "highest": float(part.max()), "highest_at_N": int(start + part.argmax())}
    print("S2 density over every N:", {k: (round(v["lowest"], 5), round(v["highest"], 5)) for k, v in density_range.items()})

    # the proved structure, at every small N (the one exception is N = 2, where the cut loop 1 -> 4 -> 2 leaves 2 uncovered)
    exceptions = []
    for N in range(1, 3001):
        s = n[1:N + 1][low[1:N + 1] > N]
        threes = s % 3 == 0
        ok = (bool((2 * s > N).all())
              and int(threes.sum()) == N // 3 - (N // 2) // 3
              and bool((s[~threes] % 6 == 1).all()) and bool((4 * s[~threes] > 3 * N).all()))
        if not ok:
            exceptions.append(N)
    print("S2 proved structure fails at N =", exceptions)

    # structure of the seeds at the largest N
    N = limit
    is_seed = low[1:N + 1] > N
    s = n[1:N + 1][is_seed]
    mod6 = dict(sorted(Counter((s % 6).tolist()).items()))
    multiples_of_3_upper_half = int(((n[1:N + 1] % 3 == 0) & (n[1:N + 1] > N // 2)).sum())
    seeds_multiple_of_3 = int((s % 3 == 0).sum())
    others = s[s % 3 != 0]
    structure = {
        "N": N,
        "seeds_by_remainder_mod_6": {str(k): v for k, v in mod6.items()},
        "all_seeds_above_N_over_2": bool((s > N // 2).all()),
        "multiples_of_3_in_upper_half": multiples_of_3_upper_half,
        "seeds_that_are_multiples_of_3": seeds_multiple_of_3,
        "every_multiple_of_3_in_upper_half_is_a_seed": multiples_of_3_upper_half == seeds_multiple_of_3,
        "other_seeds": int(len(others)),
        "other_seeds_all_1_mod_6": bool((others % 6 == 1).all()),
        "other_seeds_all_above_3N_over_4": bool((others > (3 * N + 1) // 4).all()),
        "share_of_1_mod_6_above_3N_over_4_that_are_seeds": float(
            len(others) / ((n[1:N + 1] % 6 == 1) & (n[1:N + 1] > (3 * N + 1) // 4)).sum()),
        "other_seeds_by_remainder_mod_18": {str(k): v for k, v in sorted(Counter((others % 18).tolist()).items())},
    }
    print("S2 structure:", {k: v for k, v in structure.items() if not isinstance(v, dict)})

    # pure numbers and the ratio L(n) / n
    half = n[limit // 2: limit + 1]            # large n only, so that L(n)/n is close to its limit 2^a / 3^b
    ratio = low[limit // 2: limit + 1] / half
    pure_density = float((low[1:limit + 1] > n[1:limit + 1]).mean())
    atoms = Counter()
    for r in ratio.tolist():
        atoms[Fraction(r).limit_denominator(2200)] += 1
    top = [(f, c / len(ratio)) for f, c in atoms.most_common(400)]
    # snap to the nearest 2^a / 3^b
    grid = sorted({Fraction(2 ** a, 3 ** b) for a in range(0, 12) for b in range(0, 8)})
    snapped = Counter()
    for f, share in top:
        nearest = min(grid, key=lambda g: abs(float(g) - float(f)))
        if abs(float(nearest) - float(f)) < 2e-3 * float(nearest):
            snapped[nearest] += share
    atoms_out = [{"ratio": str(f), "value": float(f), "share": sh}
                 for f, sh in sorted(snapped.items(), key=lambda kv: -kv[1])[:14]]
    seed_density_from_ratio = float(np.clip(1 - 1 / ratio, 0, None).mean())
    # the step "density = average of max(0, 1 - n/L)" needs L(n)/n to be spread the same way at every size
    quarter = low[limit // 4: limit // 2] / n[limit // 4: limit // 2]
    seed_density_from_ratio_lower_band = float(np.clip(1 - 1 / quarter, 0, None).mean())
    print(f"S2 pure density {pure_density:.5f} (OEIS A061641: 1/2.311 = {1 / 2.311:.5f}); "
          f"seed density from the ratio {seed_density_from_ratio:.5f} "
          f"(band below: {seed_density_from_ratio_lower_band:.5f})")
    print("S2 atoms of L(n)/n:", [(a["ratio"], round(a["share"], 4)) for a in atoms_out[:10]])

    # figure: where the lowest ancestor sits
    shown = sorted(atoms_out[:10], key=lambda a: a["value"])
    fig, ax = plt.subplots(figsize=(8.2, 4.3))
    xs = range(len(shown))
    colours = [BLUE if a["value"] > 1 else MUTED for a in shown]
    ax.bar(xs, [100 * a["share"] for a in shown], color=colours, width=0.62)
    for x, a in zip(xs, shown):
        ax.annotate(f"{100 * a['share']:.1f}%", (x, 100 * a["share"]), xytext=(0, 4), textcoords="offset points",
                    ha="center", fontsize=8.5, color=INK)
    ax.set_xticks(list(xs))
    ax.set_xticklabels([a["ratio"] for a in shown])
    ax.set_xlabel("L(n) / n: the smallest other number whose orbit passes through n, as a multiple of n")
    ax.set_ylabel("percent of numbers")
    ax.grid(axis="x", visible=False)
    ax.legend(handles=[Patch(color=BLUE, label="above 1: n is pure (no smaller number reaches it)"),
                       Patch(color=MUTED, label="below 1: a smaller number's orbit passes through n")],
              loc="upper center")
    ax.set_title("How far down the tree above n reaches (ten most common values)")
    common.save_fig(fig, "lowest_ancestor")

    common.save_json("s2_seeds", {
        "M": limit,
        "seed_density": density,
        "seed_density_over_every_N": density_range,
        "structure": structure,
        "proved_bounds": {"lower": "1/6", "upper": "5/24", "lower_value": 1 / 6, "upper_value": 5 / 24},
        "pure_density": pure_density,
        "oeis_A061641_constant": {"a(n)/n": 2.311, "density": 1 / 2.311},
        "seed_density_from_ratio_formula": seed_density_from_ratio,
        "seed_density_from_ratio_formula_on_the_band_below": seed_density_from_ratio_lower_band,
        "small_N_where_the_proved_structure_fails": exceptions,
        "atoms_of_L_over_n": atoms_out,
    })


if __name__ == "__main__":
    main()
