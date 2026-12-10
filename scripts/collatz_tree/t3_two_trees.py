"""SCRUM-106 T3: two trees. What n's last bits fix below it, what its residue mod 3^k fixes above it.

Forward (Terras 1976): the first k steps of the halved map T below n depend
only on n mod 2^k, and every one of the 2^k up/down patterns occurs once.

Backward (Applegate-Lagarias 1995): the pattern of branches in the k levels
above a depends only on a mod 3^k (halved map). The average number of
branches is exactly (4/3)^k.

Run: python -X utf8 scripts/collatz_tree/t3_two_trees.py
Writes research/collatz-tree-and-orbit-properties/results/t3_two_trees.json
       .../figures/two_trees.png
"""

from collections import Counter
from fractions import Fraction

import common
from common import AXIS, BLUE, INK, INK_2, ORANGE, plt

from collatz.tree import shape_above, shape_leaves


def t_step(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2


def parity_word(n, k):
    word = []
    for _ in range(k):
        word.append(n % 2)
        n = t_step(n)
    return tuple(word)


def forward(max_k=14):
    """n mod 2^k fixes the first k parities, and all 2^k words occur exactly once."""
    rows = []
    for k in range(1, max_k + 1):
        mod = 1 << k
        words = {}
        fixed = True
        for r in range(1, mod + 1):
            w = parity_word(r, k)
            # three more members of the class must give the same word
            fixed &= all(parity_word(r + j * mod, k) == w for j in (1, 2, 5))
            words[r % mod] = w
        rows.append({"k": k, "fixed_by_n_mod_2^k": fixed, "distinct_words": len(set(words.values())),
                     "all_words_occur_once": len(set(words.values())) == mod})
    # and one bit fewer is not enough
    k = 6
    too_few = len({(r % (1 << (k - 1)), parity_word(r, k)) for r in range(1, 1 << (k + 1))}) > (1 << (k - 1))
    return rows, too_few


def backward_halved(max_k=10):
    rows = []
    for k in range(1, max_k + 1):
        mod = 3 ** k
        reps = 3 if k <= 8 else 1
        shapes = {}
        fixed = True
        for a in range(1, mod + 1):
            s = shape_above(a, k, halved=True)
            if reps > 1:
                fixed &= all(shape_above(a + j * mod, k, halved=True) == s for j in range(1, reps))
            shapes[a % mod] = s
        leaves = [shape_leaves(s) for s in shapes.values()]
        not3 = [shape_leaves(s) for r, s in shapes.items() if r % 3]
        rows.append({
            "k": k,
            "fixed_by_a_mod_3^k": fixed if reps > 1 else "not re-tested at this k",
            "distinct_shapes": len(set(shapes.values())),
            "mean_branches": str(Fraction(sum(leaves), mod)),
            "equals_(4/3)^k": Fraction(sum(leaves), mod) == Fraction(4, 3) ** k,
            "min_branches": min(leaves),
            "max_branches": max(leaves),
            "min_branches_a_not_multiple_of_3": min(not3),
            "branch_histogram": dict(sorted(Counter(leaves).items())),
        })
    k = 4
    too_few = len({(a % 3 ** (k - 1), shape_above(a, k, halved=True)) for a in range(1, 3 ** (k + 1))}) > 3 ** (k - 1)
    return rows, too_few


def backward_plain(max_k=10):
    """Plain map: which modulus 2 * 3^j fixes the k levels above a?"""
    rows = []
    for k in range(1, max_k + 1):
        need = None
        for j in range(0, k + 1):
            mod = 2 * 3 ** j
            seen = {}
            ok = True
            for a in range(1, 4 * mod + 1):
                s = shape_above(a, k)
                if seen.setdefault(a % mod, s) != s:
                    ok = False
                    break
            if ok:
                need = j
                break
        rows.append({"k": k, "smallest_j_with_2*3^j_enough": need, "ceil(k/2)": (k + 1) // 2})
    return rows


def draw_shape(ax, shape, x=0.0, y=0, width=1.0):
    """Draw a nested-tuple shape with its base at (x, y)."""
    if shape == ("leaf",):
        ax.scatter([x], [y], s=16, color=INK, zorder=3)
        return
    n = len(shape)
    xs = [x] if n == 1 else [x - width / 2, x + width / 2]
    for i, (child, cx) in enumerate(zip(shape, xs)):
        ax.plot([x, cx], [y, y + 1], color=BLUE if i == 0 else ORANGE, linewidth=1.8, zorder=2)
        draw_shape(ax, child, cx, y + 1, width / 2)
    ax.scatter([x], [y], s=16, color=INK, zorder=3)


def figure():
    fig = plt.figure(figsize=(11, 5.6))
    fig.suptitle("Two trees: the last bits of n fix the steps below it; its remainder mod 9 fixes the branches above it",
                 x=0.01, ha="left", fontsize=12, fontweight="semibold")
    # top row: the 8 residues mod 8 and their first three halved steps
    for r in range(8):
        ax = fig.add_axes([0.03 + r * 0.121, 0.52, 0.105, 0.25])
        n = r if r else 8
        word = parity_word(n, 3)
        y = [0.0]
        for bit in word:
            y.append(y[-1] + (0.585 if bit else -1.0))
        for i, bit in enumerate(word):
            ax.plot([i, i + 1], [y[i], y[i + 1]], color=ORANGE if bit else BLUE, linewidth=2)
        ax.scatter(range(4), y, s=14, color=INK, zorder=3)
        ax.set_xlim(-0.3, 3.3)
        ax.set_ylim(-3.3, 2.1)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.set_title(f"n ≡ {r} (mod 8)\n…{r:03b}", fontsize=8.5, fontweight="normal", color=INK_2, loc="center")
    fig.text(0.03, 0.895, "Below n: three steps of the halved map. Orange = odd step, (3n + 1) / 2. Blue = even step, n / 2.",
             fontsize=9, color=INK_2)
    # bottom row: the 9 residues mod 9 and the two levels above
    for r in range(9):
        ax = fig.add_axes([0.03 + r * 0.1075, 0.05, 0.095, 0.27])
        a = r if r else 9
        draw_shape(ax, shape_above(a, 2, halved=True))
        ax.set_xlim(-0.95, 0.95)
        ax.set_ylim(-0.3, 2.3)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.set_title(f"a ≡ {r} (mod 9)", fontsize=8.5, fontweight="normal", color=INK_2, loc="center")
    fig.text(0.03, 0.415, "Above a: two levels of the tree. Blue = doubling, 2a. Orange = the other branch, (2a − 1) / 3, present when a ≡ 2 (mod 3).",
             fontsize=9, color=INK_2)
    fig.lines.append(plt.Line2D([0.03, 0.985], [0.475, 0.475], transform=fig.transFigure, color=AXIS, linewidth=0.8))
    common.save_fig(fig, "two_trees")


def main():
    common.style()
    fwd, fwd_too_few = forward(14)
    assert all(r["fixed_by_n_mod_2^k"] and r["all_words_occur_once"] for r in fwd)
    print("T3 forward: n mod 2^k fixes the first k steps, every pattern occurs once, k = 1..14")
    back, back_too_few = backward_halved(10)
    assert all(r["equals_(4/3)^k"] for r in back)
    print("T3 backward (halved map): shapes by k:", [r["distinct_shapes"] for r in back])
    print("   branches above a, k levels up: min/max",
          [(r["min_branches"], r["max_branches"]) for r in back])
    plain = backward_plain(10)
    print("T3 backward (plain map): smallest j with modulus 2*3^j:", [r["smallest_j_with_2*3^j_enough"] for r in plain])
    figure()
    common.save_json("t3_two_trees", {
        "forward": fwd,
        "forward_one_bit_fewer_is_not_enough": fwd_too_few,
        "backward_halved_map": back,
        "backward_one_power_of_3_fewer_is_not_enough": back_too_few,
        "backward_plain_map": plain,
    })


if __name__ == "__main__":
    main()
