"""SCRUM-106 T1 and T2: the Collatz tree and the odd tree, built and drawn.

T1. Level sizes of the tree against OEIS A005186 and the growth constant
    (3 + sqrt 21)/6 (Merlini-Sala 1999, heuristic).
T2. The odd tree: leaves, siblings, the address of a number, tree signature.

Run: python -X utf8 scripts/collatz_tree/t1_tree.py
Writes research/collatz-tree-and-orbit-properties/results/t1_tree.json
       .../figures/tree_levels.png, tree_silhouette.png, level_sizes.png, odd_tree.png
"""

from math import sqrt

import common
from common import AQUA, AXIS, BLUE, INK, INK_2, MUTED, ORANGE, plt

from collatz.core import alpha_sequence, syracuse_step, total_stopping_time
from collatz.tree import (
    children,
    from_address,
    level_sizes,
    levels,
    odd_children,
    signature_table,
    tree_address,
    tree_signature,
)

A005186 = [
    1, 1, 1, 1, 1, 2, 2, 4, 4, 6, 6, 8, 10, 14, 18, 24, 29, 36, 44, 58, 72, 91, 113, 143, 179, 227,
    287, 366, 460, 578, 732, 926, 1174, 1489, 1879, 2365, 2988, 3780, 4788, 6049, 7628,
]
GROWTH = (3 + sqrt(21)) / 6


def kids_to_depth(max_depth):
    kids = {}
    frontier = [1]
    for _ in range(max_depth):
        nxt = []
        for a in frontier:
            kids[a] = children(a)
            nxt.extend(kids[a])
        frontier = nxt
    return kids


def t1_levels(max_depth=60):
    sizes = level_sizes(max_depth)
    assert sizes[: len(A005186)] == A005186, "level sizes disagree with OEIS A005186"
    ratios = [sizes[d] / sizes[d - 1] for d in range(1, max_depth + 1)]
    # the ratio oscillates with period 2 at first; average pairs to see the trend
    geo = [(sizes[d] / sizes[d - 10]) ** 0.1 for d in range(10, max_depth + 1)]
    smallest = {}
    largest_odd = {}
    for d, members in levels(40):
        smallest[d] = members[0]
        odd = [m for m in members if m % 2]
        largest_odd[d] = max(odd) if odd else None
    out = {
        "max_depth": max_depth,
        "sizes": sizes,
        "matches_A005186_through": len(A005186) - 1,
        "growth_constant": GROWTH,
        "ratio_last_5": ratios[-5:],
        "ten_level_geometric_ratio": {d: round(g, 6) for d, g in zip(range(10, max_depth + 1), geo) if d % 10 == 0},
        "smallest_member_by_level": smallest,
        "total_nodes": sum(sizes),
    }
    print(f"T1 levels 0..{max_depth}: A005186 reproduced through level {len(A005186) - 1}")
    print(f"   ten-level geometric ratio at {max_depth}: {geo[-1]:.5f}   constant {GROWTH:.5f}")
    return out, sizes


def fig_level_sizes(sizes):
    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    d = list(range(len(sizes)))
    anchor = len(sizes) - 1
    ref = [sizes[anchor] * GROWTH ** (x - anchor) for x in d]
    ax.plot(d, ref, color=MUTED, linewidth=1.2)
    ax.plot(d, sizes, color=BLUE, marker="o", markersize=4, linewidth=0)
    ax.set_yscale("log")
    ax.set_xlabel("level (steps to reach 1)")
    ax.set_ylabel("numbers on the level")
    ax.set_title("How many numbers sit on each level of the Collatz tree")
    ax.annotate(
        f"each level is about {GROWTH:.4f} times the last",
        xy=(d[-14], ref[-14]), xytext=(d[-40], ref[-9]), color=INK_2, fontsize=9,
        arrowprops=dict(arrowstyle="-", color=AXIS, linewidth=0.8),
    )
    ax.annotate(f"{sizes[-1]:,} numbers at level {anchor}", xy=(anchor, sizes[-1]), xytext=(0, -46),
                textcoords="offset points", ha="right", va="top", fontsize=9, color=INK,
                arrowprops=dict(arrowstyle="-", color=AXIS, linewidth=0.8, shrinkB=5))
    common.save_fig(fig, "level_sizes")


def fig_tree_levels(max_depth=16):
    kids = kids_to_depth(max_depth)
    pos = common.tidy_layout(kids, 1)
    width = max(x for x, _ in pos.values()) + 1
    fig, ax = plt.subplots(figsize=(max(9, width * 0.6), 9.6))
    for a, ch in kids.items():
        for c in ch:
            (x0, y0), (x1, y1) = pos[a], pos[c]
            ax.plot([x0, x1], [y0, y1], color=AXIS, linewidth=1.0, zorder=1)
    for parity, colour, label in ((0, BLUE, "even: reached by doubling"), (1, ORANGE, "odd: reached by (n − 1) / 3")):
        pts = [(x, y) for n, (x, y) in pos.items() if n % 2 == parity]
        ax.scatter([p[0] for p in pts], [p[1] for p in pts], s=34, color=colour, edgecolor="white",
                   linewidth=1.2, zorder=2, label=label)
    for n, (x, y) in pos.items():
        if y == max_depth:
            ax.annotate(f"{n:,}", (x, y), xytext=(0, 6), textcoords="offset points", fontsize=7.4,
                        color=INK, ha="center", va="bottom", rotation=90, zorder=3)
        else:
            ax.annotate(f"{n:,}", (x, y), xytext=(5, 0), textcoords="offset points", fontsize=7.4,
                        color=INK, va="center", zorder=3)
    ax.set_ylabel("level (steps to reach 1)")
    ax.set_yticks(range(0, max_depth + 1, 2))
    ax.set_ylim(-0.6, max_depth + 1.5)
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    ax.spines["bottom"].set_visible(False)
    ax.set_xlim(-0.8, width + 1.4)
    ax.set_title(f"The Collatz tree, levels 0 to {max_depth}: each line is one step of the map, read downwards")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.2))
    common.save_fig(fig, "tree_levels")
    return len(pos)


def fig_tree_silhouette(max_depth=30):
    kids = kids_to_depth(max_depth)
    pos = common.tidy_layout(kids, 1)
    fig, ax = plt.subplots(figsize=(11, 5.6))
    for a, ch in kids.items():
        for c in ch:
            (x0, y0), (x1, y1) = pos[a], pos[c]
            ax.plot([x0, x1], [y0, y1], color=ORANGE if c % 2 else BLUE, linewidth=0.7,
                    alpha=0.9, solid_capstyle="round", zorder=2 if c % 2 else 1)
    ax.plot([], [], color=BLUE, linewidth=1.6, label="doubling step (to an even number)")
    ax.plot([], [], color=ORANGE, linewidth=1.6, label="(n − 1) / 3 step (to an odd number)")
    ax.set_ylabel("level (steps to reach 1)")
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    ax.spines["bottom"].set_visible(False)
    ax.set_title(f"Shape of the Collatz tree to level {max_depth} ({len(pos):,} numbers)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.3))
    common.save_fig(fig, "tree_silhouette")


def odd_tree_below(bound):
    """The part of the odd tree joined to 1 through odd numbers below `bound`."""
    kids = {}
    frontier = [1]
    while frontier:
        nxt = []
        for m in frontier:
            kids[m] = odd_children(m, below=bound)
            nxt.extend(kids[m])
        frontier = nxt
    return kids


def t2_odd_tree(bound=100_000):
    kids = odd_tree_below(bound)
    nodes = list(kids)
    leaves = [m for m in nodes if m % 3 == 0]
    assert all(kids[m] == [] for m in leaves)
    assert all(kids[m] or m % 3 == 0 or (4 * m - 1) // 3 >= bound for m in nodes)
    # siblings: 4a + 1
    sib_ok = all(b == 4 * a + 1 for m in nodes for a, b in zip(kids[m], kids[m][1:]))
    # address round trip and agreement with the alpha sequence
    round_trip = all(from_address(*tree_address(n)) == n for n in range(1, 20001))
    alpha_ok = all(tree_address(n)[0] == tuple(reversed(alpha_sequence(n))) for n in range(1, 20001, 2))
    # share of odd numbers below the bound that are joined to 1 without leaving the bound
    odd_total = bound // 2
    sig = signature_table(1 << 16)
    widest = sig.groupby("depth")["rank"].max().idxmax()
    examples = {str(n): {"address": list(tree_address(n)[0]), "tail": tree_address(n)[1],
                         "signature": list(tree_signature(n))} for n in (3, 7, 12, 27, 31, 97, 871)}
    out = {
        "bound": bound,
        "odd_numbers_below_bound": odd_total,
        "joined_to_1_staying_below_bound": len(nodes),
        "share_joined": len(nodes) / odd_total,
        "leaves_are_multiples_of_3": True,
        "leaf_share_of_joined": len(leaves) / len(nodes),
        "siblings_are_4a_plus_1": sib_ok,
        "address_round_trip_1_to_20000": round_trip,
        "address_equals_reversed_alpha_sequence": alpha_ok,
        "busiest_level_among_n_below_65536": int(widest),
        "examples": examples,
    }
    print(f"T2 odd tree below {bound}: {len(nodes)} of {odd_total} odd numbers joined to 1 without leaving the bound")
    print(f"   leaves {len(leaves)} ({len(leaves) / len(nodes):.4f} of joined); siblings 4a+1: {sib_ok}; address round trip: {round_trip}")
    return out


def fig_odd_tree(bound=128):
    kids = odd_tree_below(bound)
    pos = common.tidy_layout(kids, 1)
    width = max(x for x, _ in pos.values()) + 1
    fig, ax = plt.subplots(figsize=(max(9, width * 0.42), 7.4))
    for m, ch in kids.items():
        for c in ch:
            (x0, y0), (x1, y1) = pos[m], pos[c]
            ax.plot([x0, x1], [y0, y1], color=AXIS, linewidth=1.0, zorder=1)
            k = (3 * c + 1).bit_length() - (syracuse_step(c)).bit_length()
            ax.annotate(str(k), ((x0 + x1) / 2, (y0 + y1) / 2), fontsize=6.5, color=INK_2,
                        ha="center", va="center", zorder=2,
                        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none"))
    inner = [(x, y) for m, (x, y) in pos.items() if m % 3]
    leaf = [(x, y) for m, (x, y) in pos.items() if m % 3 == 0]
    ax.scatter([p[0] for p in inner], [p[1] for p in inner], s=40, color=ORANGE, edgecolor="white",
               linewidth=1.2, zorder=3, label="odd number with odd numbers leading to it")
    ax.scatter([p[0] for p in leaf], [p[1] for p in leaf], s=40, facecolor="white", edgecolor=AQUA,
               linewidth=1.6, zorder=3, label="multiple of 3: no odd number leads here")
    for m, (x, y) in pos.items():
        ax.annotate(str(m), (x, y), xytext=(6, 0), textcoords="offset points", fontsize=7.8,
                    color=INK, ha="left", va="center", zorder=4)
    ax.set_ylabel("odd steps to reach 1")
    ax.set_yticks(range(0, max(d for _, d in pos.values()) + 1))
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    ax.spines["bottom"].set_visible(False)
    ax.set_title(f"The odd tree below {bound}: each line is one odd step, labelled with its number of halvings")
    ax.legend(loc="upper right")
    common.save_fig(fig, "odd_tree")
    return len(pos)


def main():
    common.style()
    levels_out, sizes = t1_levels(60)
    fig_level_sizes(sizes)
    labelled = fig_tree_levels(16)
    fig_tree_silhouette(30)
    odd_out = t2_odd_tree(100_000)
    drawn_odd = fig_odd_tree(128)
    assert total_stopping_time(27) == tree_signature(27)[0] == 111
    common.save_json("t1_tree", {"T1_levels": levels_out, "T2_odd_tree": odd_out,
                                 "figures": {"tree_levels_nodes": labelled, "odd_tree_nodes": drawn_odd}})


if __name__ == "__main__":
    main()
