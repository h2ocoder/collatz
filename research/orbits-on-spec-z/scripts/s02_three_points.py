"""S2. A dropping class seen from the three points 2, 3 and infinity.

Every parity word w is an affine map with coefficients in Z[1/6]:

    T_w(x) = (3^s x + c_w) / 2^e .

Such a map acts on three spaces at once:
  * the tree of 2-adic balls: T_w^{-1} carries the root Z_2 to the ball
    r_w + 2^e Z_2, the vertex e levels down that the class occupies;
  * the tree of 3-adic balls: T_w carries the root Z_3 to the ball
    d_w + 3^s Z_3, the vertex s levels down where the class lands;
  * the upper half-plane: T_w carries i to z_w = (c_w + 3^s i) / 2^e.

Parts
  A  exact check of the three coordinates on integer members of every dropping
     word with at most S_MAX odd steps.
  B  the ledger: bits read at 2 = trits written at 3 + size lost at infinity.
  C  the point 2: the classes are disjoint balls (an antichain); measure covered.
  D  the point 3: whether two dropping words with the same s land in the same
     3-adic ball (never, for s <= 15; see the lemma in the note), how the balls
     of different s overlap, and the landing density on the 3-adic units.
  E  figure.
"""
from __future__ import annotations

import math
import time
from collections import Counter, defaultdict
from fractions import Fraction

import numpy as np

import slib
from slib import hstyle

plt = hstyle.plt
hstyle.apply()

S_MAX = 15
L3 = 11            # 3-adic level at which the landing density is tabulated


def radical_inverse(r: int, base: int, digits: int) -> float:
    """Position of the ball r + base^digits Z_base on [0, 1): digits reversed about the point."""
    x = 0.0
    f = 1.0 / base
    for _ in range(digits):
        x += (r % base) * f
        r //= base
        f /= base
    return x


def main():
    t0 = time.time()
    out = {}
    words = list(slib.dropping_words(S_MAX))
    data = [slib.word_data(w) for w in words]
    by_s = Counter(d["s"] for d in data)
    out["words"] = {"s_max": S_MAX, "total": len(words), "count_by_s": dict(sorted(by_s.items()))}
    print(out["words"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- A. exact check on members ------------------------------------------
    fails = Counter()
    cases = 0
    for w, d in zip(words, data):
        e, s, c, r, dd = d["e"], d["s"], d["c"], d["r"], d["d"]
        for t in (1, 2, 3):
            n = r + (t << e)
            cases += 1
            x = n
            ok_word = True
            for j in range(e):
                if (x & 1) != w[j]:
                    ok_word = False
                    break
                x = slib.terras(x)
            if not ok_word:
                fails["word"] += 1
                continue
            if x * (1 << e) != 3 ** s * n + c:
                fails["affine"] += 1
            if s and x % 3 ** s != dd:
                fails["three_adic_landing"] += 1
            if not slib.is_dropping_time(n, e):
                fails["first_drop_at_e"] += 1
    out["A_member_check"] = {"cases": cases, "failures": dict(fails)}
    print("A:", out["A_member_check"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- B. the ledger --------------------------------------------------------
    th = math.log2(3)
    ledger = []
    for s in range(1, S_MAX + 1):
        e = math.floor(s * th) + 1
        ledger.append({"s": s, "bits_read_at_2": e, "trits_written_at_3_in_bits": s * th,
                       "bits_lost_at_infinity": e - s * th, "class_k": e + s, "words": by_s[s]})
    out["B_ledger"] = ledger

    # ---- C. the point 2 -------------------------------------------------------
    # antichain: no dropping word is a prefix of another  <=>  the balls are disjoint
    wordset = set(words)
    prefix_hits = 0
    for w in words:
        for j in range(1, len(w)):
            if w[:j] in wordset:
                prefix_hits += 1
    covered = sum(Fraction(1, 1 << d["e"]) for d in data)
    out["C_point_2"] = {
        "words_that_extend_another_word": prefix_hits,
        "measure_of_Z2_covered": float(covered),
        "measure_of_Z2_not_yet_dropped": float(1 - covered),
    }
    print("C:", out["C_point_2"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- D. the point 3 -------------------------------------------------------
    land = defaultdict(list)
    for w, d in zip(words, data):
        if d["s"]:
            land[(d["s"], d["d"])].append(w)
    coll = {}
    for s in range(1, S_MAX + 1):
        groups = [len(v) for (ss, _), v in land.items() if ss == s]
        n_words = by_s[s]
        cs = [d["c"] for d in data if d["s"] == s]
        coll[s] = {
            "words": n_words,
            "smallest_c_over_3^s": min(cs) / 3 ** s,
            "largest_c_over_3^s": max(cs) / 3 ** s,
            "spread_of_c_over_3^s": (max(cs) - min(cs)) / 3 ** s,
            "bound_on_spread_from_the_lemma": (s - 2) / 3 - (4 / 9 - (2 / 3) ** s) if s >= 3 else 0.0,
            "distinct_landing_balls": len(groups),
            "words_sharing_a_ball": sum(g for g in groups if g > 1),
            "largest_group": max(groups),
            "colliding_pairs_if_residues_were_random": n_words * (n_words - 1) / 2 / (2 * 3 ** (s - 1)),
            "colliding_pairs": sum(g * (g - 1) // 2 for g in groups),
        }
    out["D_point_3_collisions"] = coll
    # the same question for every stay-above word (all prefixes above the start), length <= J
    J = 20
    groups = defaultdict(set)
    n_stay = 0
    clashes = 0
    stack = [(1, 1, 1)]                      # (length, odd, c)
    while stack:
        j, s, c = stack.pop()
        n_stay += 1
        key = (j, s)
        r = c % 3 ** s
        if r in groups[key]:
            clashes += 1
        groups[key].add(r)
        if j == J:
            continue
        if 3 ** s > 1 << (j + 1):
            stack.append((j + 1, s, c))
        stack.append((j + 1, s + 1, 3 * c + (1 << j)))
    out["D_stay_above_words"] = {"max_length": J, "words": n_stay, "pairs_landing_in_the_same_ball": clashes}
    sum_measure = sum(Fraction(by_s[s], 3 ** s) for s in range(1, S_MAX + 1))
    # landing density at level 3^L3:  mass of odd Z_2 (Haar, total 1/2) pushed to residues mod 3^L3
    M = 3 ** L3
    dens = np.zeros(M, dtype=np.float64)
    mult = np.zeros(M, dtype=np.int32)
    for d in data:
        s, e, dd = d["s"], d["e"], d["d"]
        if not s:
            continue
        w2 = 2.0 ** (-e)
        if s >= L3:
            dens[dd % M] += w2
            mult[dd % M] += 1
        else:
            step = 3 ** s
            dens[dd::step] += w2 / (M // step)
            mult[dd::step] += 1
    units = np.arange(M) % 3 != 0
    total = dens.sum()
    rel = dens[units] * (units.sum() / total)          # density relative to uniform on the units
    out["D_point_3_landing"] = {
        "sum_of_ball_measures_s_le_S_MAX": float(sum_measure),
        "level": L3,
        "mass_on_multiples_of_3": float(dens[~units].sum()),
        "mass_total_(odd_numbers_that_drop_with_s_le_S_MAX)": float(total),
        "units_mod_3^L_not_reached": int((mult[units] == 0).sum()),
        "relative_density_on_units_min_median_max": [float(rel.min()), float(np.median(rel)), float(rel.max())],
        "mass_by_residue_mod_3": [float(dens[i::3].sum()) for i in range(3)],
        "mass_by_residue_mod_9": [float(dens[i::9].sum()) for i in range(9)],
        "mean_number_of_words_over_a_unit": float(mult[units].mean()),
    }
    print("D:", {s: (c["words"], c["distinct_landing_balls"], c["colliding_pairs"]) for s, c in coll.items()},
          out["D_point_3_landing"], f"[{time.time() - t0:.1f}s]", flush=True)

    # ---- E. figure ------------------------------------------------------------
    S_FIG = 9
    cmap = hstyle.seq_listed(S_FIG, 0.15, 1.0)
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
    ax = axs[0]
    for d in data:
        s, e = d["s"], d["e"]
        if 1 <= s <= S_FIG:
            x = radical_inverse(d["r"], 2, e)
            ax.add_patch(plt.Rectangle((x, s - 0.4), 2.0 ** (-e), 0.8, facecolor=cmap(s - 1), edgecolor=cmap(s - 1), lw=0.5))
    ax.set_xlim(0.5, 1)
    ax.set_ylim(0.4, S_FIG + 0.6)
    ax.set_yticks(range(1, S_FIG + 1))
    ax.set_xlabel("position in Z₂, bits reversed\n(odd numbers are the right half, shown)")
    ax.set_ylabel("odd steps s")
    ax.set_title("At the point 2: which bits were read")
    ax.grid(False)

    ax = axs[1]
    for d in data:
        s = d["s"]
        if 1 <= s <= S_FIG:
            x = radical_inverse(d["d"], 3, s)
            ax.add_patch(plt.Rectangle((x, s - 0.4), 3.0 ** (-s), 0.8, facecolor=cmap(s - 1), edgecolor=cmap(s - 1), lw=0.5))
    ax.set_xlim(0, 1)
    ax.set_ylim(0.4, S_FIG + 0.6)
    ax.set_yticks(range(1, S_FIG + 1))
    ax.set_xlabel("position in Z₃, trits reversed\n(the left third is the multiples of 3)")
    ax.set_title("At the point 3: which trits were written")
    ax.grid(False)

    ax = axs[2]
    xs = [d["c"] / 2 ** d["e"] for d in data if 1 <= d["s"] <= S_FIG]
    ys = [3 ** d["s"] / 2 ** d["e"] for d in data if 1 <= d["s"] <= S_FIG]
    cc = [cmap(d["s"] - 1) for d in data if 1 <= d["s"] <= S_FIG]
    ax.scatter(xs, ys, s=10, c=cc, linewidths=0)
    ax.set_xscale("log")
    ax.set_xticks([0.25, 0.5, 1, 2])
    ax.set_xticklabels(["0.25", "0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_ylim(0.45, 1.02)
    ax.axhline(1, color=hstyle.AXIS, lw=1)
    ax.axhline(0.5, color=hstyle.AXIS, lw=1)
    ax.set_xlabel("real part c/2^e (the shift)")
    ax.set_ylabel("height 3^s/2^e (the change of size)")
    ax.set_title("At infinity: where the map sends i")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0.5, S_FIG + 0.5))
    cb = fig.colorbar(sm, ax=axs, fraction=0.015, pad=0.01, ticks=range(1, S_FIG + 1))
    cb.set_label("odd steps s")
    hstyle.save(fig, slib.RESULTS / "s02_three_points.png")

    out["seconds"] = time.time() - t0
    slib.save_json("s02_three_points", out)


if __name__ == "__main__":
    main()
