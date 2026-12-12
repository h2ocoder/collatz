"""SCRUM-106 T4: watersheds and the trunk. How much of 1..N drains through each node.

For every node a, traffic(a) = number of starts s <= N whose orbit passes
through a. Three questions:

1. The trunk. Every orbit ends through an odd number (4^j - 1)/3: 5, 21, 85,
   341, ... What share takes each entrance, and is the share stable in N?
2. Why that order. The entrance's remainder mod 3 decides whether it has odd
   children at all and how small the first one is.
3. The general law. For nodes a well below N, does a * traffic(a) / N depend
   on a only through its remainder by powers of 3?

Run: python -X utf8 scripts/collatz_tree/t4_watersheds.py [N]     (default 10^7)
Writes research/collatz-tree-and-orbit-properties/results/t4_watersheds.json
       .../figures/watersheds.png, watershed_by_residue.png
"""

import sys

import numpy as np

import common
from common import BLUE, INK, ORANGE, SEQUENTIAL, plt

from collatz.tree import children, odd_children, traffic

ENTRANCES = [(4 ** j - 1) // 3 for j in range(2, 12)]  # 5, 21, 85, 341, ...


def trunk(limits):
    rows = []
    for limit in limits:
        small, big = traffic(limit, return_big=True)
        get = lambda a: int(small[a]) if a <= limit else big.get(a, 0)  # noqa: E731
        powers_of_two = limit.bit_length()  # 1, 2, 4, ... have no odd entrance
        row = {"N": limit, "no_entrance_powers_of_two": powers_of_two}
        total = powers_of_two
        for e in ENTRANCES:
            row[str(e)] = get(e) / limit
            total += get(e)
        row["covered"] = total / limit
        rows.append(row)
        print(f"   N={limit:>10,}: " + "  ".join(f"{e}: {row[str(e)]:.5f}" for e in ENTRANCES[:7]))
    return rows


def entrance_anatomy():
    out = []
    for e in ENTRANCES[:8]:
        kids = odd_children(e, count=3)
        out.append({
            "entrance": e,
            "mod_3": e % 3,
            "first_odd_children": kids,
            "first_child_over_entrance": (kids[0] / e) if kids else None,
        })
    return out


def _class_means(res, values, mod):
    sums = np.zeros(mod)
    counts = np.zeros(mod)
    np.add.at(sums, res, values)
    np.add.at(counts, res, 1)
    with np.errstate(invalid="ignore"):
        means = sums / counts
    means[counts == 0] = values.mean()
    return means


def _explained(a, logw, mod, train):
    """Share of the spread of log watershed explained by a mod `mod`: in sample, and on held-out nodes."""
    res = a % mod
    in_sample = 1 - float(((logw - _class_means(res, logw, mod)[res]) ** 2).mean()) / float(logw.var())
    means = _class_means(res[train], logw[train], mod)
    test = ~train
    held_out = 1 - float(((logw[test] - means[res[test]]) ** 2).mean()) / float(logw[test].var())
    return in_sample, held_out


def residue_law(limit, lo=1001, hi=40001):
    """a * traffic(a) / N for odd a in [lo, hi), against a mod 3^k.

    Odd nodes only: in the plain map an even node's branches also depend on
    its parity pattern (modulus 2 * 3^j, see T3), while for odd a the
    remainder mod 3^k is the whole story of the k levels above.
    Half the nodes fit the class averages; the other half score them.
    """
    small = traffic(limit)
    a = np.arange(lo, hi, 2)
    w = a * small[a] / limit            # scaled watershed
    out = {"N": limit, "odd_a_range": [lo, hi], "multiples_of_3_mean": float(w[a % 3 == 0].mean())}
    # with the multiples of 3 left in, a mod 3 does most of the work on its own: they have no odd numbers above them
    split_all = np.random.default_rng(107).random(len(a)) < 0.5
    out["with_multiples_of_3_held_out"] = {str(m): _explained(a, np.log(w), m, split_all)[1] for m in (3, 729)}
    keep = a % 3 != 0
    a, w = a[keep], w[keep]
    logw = np.log(w)
    out["nodes"] = int(len(a))
    out["mean_scaled_watershed"] = float(w.mean())
    out["median_scaled_watershed"] = float(np.median(w))
    rng = np.random.default_rng(106)
    train = rng.random(len(a)) < 0.5
    shuffled = rng.permutation(logw)
    ladder = []
    for k in range(1, 7):
        mod = 3 ** k
        ins, held = _explained(a, logw, mod, train)
        _, held_shuffled = _explained(a, shuffled, mod, train)
        ladder.append({"k": k, "modulus": mod, "explained_in_sample": ins, "explained_held_out": held,
                       "shuffled_control_held_out": held_shuffled})
    out["variance_ladder"] = ladder
    # the same on the raw scale, where a few very large watersheds carry most of the spread
    out["raw_scale_held_out_mod_729"] = [
        _explained(a, w, 729, np.random.default_rng(seed).random(len(a)) < 0.5)[1] for seed in range(40)]
    # remainders that should not matter: powers of 2, 5 and 7 of about the same size as 729
    out["other_moduli_held_out"] = {str(m): _explained(a, logw, m, train)[1] for m in (512, 625, 343)}
    for mod in (3, 9):
        out[f"median_by_a_mod_{mod}"] = {
            str(r): float(np.median(w[a % mod == r])) for r in range(mod) if r % 3
        }
    return out, a, w


def fig_watersheds(limit=1_000_000, max_depth=12):
    small, big = traffic(limit, return_big=True)
    share = lambda a: (int(small[a]) if a <= limit else big.get(a, 0)) / limit  # noqa: E731
    kids = {}
    frontier = [1]
    for _ in range(max_depth):
        nxt = []
        for a in frontier:
            kids[a] = children(a)
            nxt.extend(kids[a])
        frontier = nxt
    pos = common.tidy_layout(kids, 1)
    fig, ax = plt.subplots(figsize=(11.5, 7.6))
    edges = sorted(((share(c), a, c) for a, ch in kids.items() for c in ch))
    for s, a, c in edges:
        (x0, y0), (x1, y1) = pos[a], pos[c]
        ax.plot([x0, x1], [y0, y1], color=SEQUENTIAL(0.25 + 0.75 * s ** 0.35), linewidth=0.5 + 11 * s ** 0.5,
                solid_capstyle="round", zorder=1 + s)
    for n, (x, y) in pos.items():
        s = share(n)
        if s >= 0.01 or n in (21, 3):
            label = f"{n:,}   {100 * s:.1f}%" if s >= 0.001 else f"{n:,}   {100 * s:.3f}%"
            ax.annotate(label, (x, y), xytext=(9 + 6 * s ** 0.5, 0), textcoords="offset points",
                        fontsize=8, color=INK, va="center", zorder=5)
    ax.set_ylabel("level (steps to reach 1)")
    ax.set_xticks([])
    ax.set_yticks(range(0, max_depth + 1, 2))
    ax.set_xlim(right=max(x for x, _ in pos.values()) + 2.2)
    ax.grid(axis="x", visible=False)
    ax.spines["bottom"].set_visible(False)
    ax.set_title(f"Where the numbers 1 to {limit:,} come down: line width shows the share passing through")
    common.save_fig(fig, "watersheds")


def fig_residue(a, w):
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    classes = [1, 2, 4, 5, 7, 8]
    data = [w[a % 9 == r] for r in classes]
    for i, (r, v) in enumerate(zip(classes, data)):
        colour = ORANGE if r % 3 == 2 else BLUE
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.plot([i, i], [q1, q3], color=colour, linewidth=6, solid_capstyle="butt", alpha=0.35)
        ax.scatter([i], [med], s=42, color=colour, edgecolor="white", linewidth=1.2, zorder=3)
        ax.annotate(f"{med:.2f}", (i, med), xytext=(9, 0), textcoords="offset points", fontsize=8.5,
                    color=INK, va="center")
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels([str(r) for r in classes])
    ax.set_xlabel("remainder of the odd node a when divided by 9")
    ax.set_ylabel("a × (share of numbers passing through a)")
    ax.set_ylim(bottom=0)
    ax.grid(axis="x", visible=False)
    ax.scatter([], [], s=42, color=ORANGE, label="a ≡ 2 (mod 3): first odd child is about 2a / 3")
    ax.scatter([], [], s=42, color=BLUE, label="a ≡ 1 (mod 3): first odd child is about 4a / 3")
    ax.legend(loc="upper left")
    ax.set_title("Watershed of an odd node by its remainder mod 9 (median and middle half)")
    common.save_fig(fig, "watershed_by_residue")


def main():
    limit = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10_000_000
    common.style()
    limits = [x for x in (10_000, 100_000, 1_000_000, 10_000_000) if x <= limit]
    print("T4 trunk: share of 1..N entering through each odd entrance")
    trunk_rows = trunk(limits)
    anatomy = entrance_anatomy()
    law, a, w = residue_law(limits[-1])
    print("T4 residue law (odd a): share of the spread of log(a*traffic/N) explained by a mod 3^k, held out:",
          [round(r["explained_held_out"], 3) for r in law["variance_ladder"]])
    print("   shuffled control, held out:", [round(r["shuffled_control_held_out"], 3) for r in law["variance_ladder"]])
    raw = law["raw_scale_held_out_mod_729"]
    print(f"   raw scale, a mod 729, {len(raw)} splits: lowest {min(raw):.3f}, mean {np.mean(raw):.3f}, highest {max(raw):.3f}")
    print("   multiples of 3 left in:", {k: round(v, 3) for k, v in law["with_multiples_of_3_held_out"].items()})
    print("   other moduli (512, 625, 343):", {k: round(v, 3) for k, v in law["other_moduli_held_out"].items()})
    print("   median scaled watershed by a mod 3:", {k: round(v, 2) for k, v in law["median_by_a_mod_3"].items()})
    print("   median scaled watershed by a mod 9:", {k: round(v, 2) for k, v in law["median_by_a_mod_9"].items()})
    fig_watersheds(min(limit, 1_000_000))
    fig_residue(a, w)
    common.save_json("t4_watersheds", {"trunk": trunk_rows, "entrance_anatomy": anatomy, "residue_law": law})


if __name__ == "__main__":
    main()
