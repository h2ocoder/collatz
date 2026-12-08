"""M6 - Looking for 1/137 honestly.

alpha^-1 = 137.035999177(21) (CODATA 2022).  Any large enough family of "natural" numbers
contains near-misses of any target, so every search here is paired with the same search for
thousands of control targets, and a hit only counts if it beats the controls.

  A. Exact Collatz probabilities (class densities a_s/2^k, shares not yet dropped) against alpha.
  B. Closed forms (p/q) * b1^e1 * b2^e2 in the constants of the problem against alpha^-1.
  C. "Integer plus a comma": N + m*c, with N the length of a comma loop in Collatz steps.
     This is where 137 = 84 + 53 (Mercator's comma) lives, and where the best near-miss is.
  D. The integer 137 itself: structural facts.
  E. What does weaken with scale: the unmerged ("dark") share of the fifth, and the share not yet dropped.
"""
from __future__ import annotations

import json
import math
import time
from itertools import product

import numpy as np

import mlib
from mlib import THETA

hstyle = mlib.hstyle
import matplotlib.pyplot as plt  # noqa: E402

t0 = time.time()
J: dict = {}
AINV = 137.035999177
ALPHA = 1 / AINV
rng = np.random.default_rng(137)
R = mlib.RESULTS
m01 = json.load(open(R / "m01_dictionary.json"))
m03 = json.load(open(R / "m03_consonance.json"))
m04 = json.load(open(R / "m04_comma_comb.json"))


def best_miss(values, targets):
    """For each target the smallest relative distance |v/t - 1| over the family, and which v."""
    v = np.sort(np.asarray(values, dtype=float))
    t = np.atleast_1d(np.asarray(targets, dtype=float))
    i = np.clip(np.searchsorted(v, t), 1, len(v) - 1)
    lo, hi = v[i - 1], v[i]
    use_hi = np.abs(hi - t) < np.abs(lo - t)
    near = np.where(use_hi, hi, lo)
    return np.abs(near / t - 1), near


def verdict(name, labelled, target, lo, hi, n_ctl=20000):
    vals = np.array([v for _, v in labelled])
    miss, near = best_miss(vals, [target])
    ctl = np.exp(rng.uniform(math.log(lo), math.log(hi), n_ctl))
    cm, _ = best_miss(vals, ctl)
    frac = float(np.mean(cm <= miss[0]))
    lab = min(labelled, key=lambda lv: abs(lv[1] / target - 1))
    inside = int(np.sum((vals > lo) & (vals < hi)))
    out = {"family": name, "size": len(labelled), "members_in_control_range": inside, "best": lab[0], "value": lab[1],
           "relative_miss": float(miss[0]), "controls_doing_as_well": frac, "control_median_miss": float(np.median(cm))}
    print(f"{name}: {len(labelled)} members ({inside} in range). Best: {lab[0]} = {lab[1]:.9g}, off by {miss[0]:.2e}. "
          f"Controls doing at least as well: {100 * frac:.1f}%  (median control miss {np.median(cm):.2e})")
    return out


# ---------------------------------------------------------------- A exact probabilities
famA = [(f"share of integers in dropping class s={r['s']} ({r['contours']}/2^{r['k']})", r["density"]) for r in m01["classes"]]
u = m01["undecided_fraction"]
seen = set()
for k, x in enumerate(u):
    if k and x not in seen:
        seen.add(x)
        famA.append((f"share not yet dropped after {k} steps", x))
J["A"] = verdict("A exact probabilities vs alpha", famA, ALPHA, 1 / 400, 1 / 50)
near = sorted(famA, key=lambda lv: abs(lv[1] / ALPHA - 1))[:4]
J["A"]["nearest_four"] = [{"what": l, "one_in": 1 / v, "relative_miss": abs(v / ALPHA - 1)} for l, v in near]
for l, v in near:
    print(f"      {l}: 1/{1 / v:.3f}  (off by {100 * abs(v / ALPHA - 1):.2f}%)")

# measured, size-dependent comb probabilities (27-bit integers) - listed, not counted as constants
comb = [(f"P(stopping times differ by {r['k']} steps) [measured at 27 bits]", p) for r in m04["comma_table"]
        for p in (r["P_plus"], r["P_minus"]) if p > 0]
nearc = sorted(comb, key=lambda lv: abs(lv[1] / ALPHA - 1))[:2]
J["A_measured_comb"] = [{"what": l, "value": v, "one_in": 1 / v} for l, v in nearc]

# ---------------------------------------------------------------- B closed forms
base = {"theta": THETA, "log3(2)": 1 / THETA, "ln2": math.log(2), "ln3": math.log(3), "fifth": THETA - 1, "2-theta": 2 - THETA,
        "mu": mlib.MU, "log6(2)": math.log(2) / math.log(6), "delta_max": 0.3255500693946284, "Res_max": 2 ** 0.3255500693946284,
        "gamma": m01["undecided_decay"]["theory_bits_per_step"]}
famB = []
names = list(base)
for i, a in enumerate(names):
    for b in names[i:]:
        for ea, eb in product((-2, -1, 0, 1, 2), repeat=2):
            if a == b and eb != 0:
                continue
            if ea == 0 and eb == 0:
                continue
            core = base[a] ** ea * base[b] ** eb
            for p in range(1, 13):
                for q in range(1, 13):
                    if math.gcd(p, q) == 1:
                        famB.append((f"({p}/{q}) {a}^{ea} {b}^{eb}", p / q * core))
J["B"] = verdict("B closed forms vs 1/alpha", famB, AINV, 50, 400)

# ---------------------------------------------------------------- C integer + comma
ladder = [(2, 1), (3, 2), (5, 3), (8, 5), (11, 7), (19, 12), (27, 17), (46, 29), (65, 41), (84, 53), (485, 306), (1054, 665)]
commas = {f"|{k} - {s} theta|": abs(k - s * THETA) for k, s in ladder}
steps = {k + s: (k, s) for k, s in ladder}
famC = []
for N, (k, s) in steps.items():
    for cname, c in commas.items():
        for m in range(1, 25):
            famC.append((f"{N} + {m} * {cname}", N + m * c))
famC137 = [(l, v) for l, v in famC if l.startswith("137 + ")]
bestC = min(famC137, key=lambda lv: abs(lv[1] - AINV))
tol = abs(bestC[1] - AINV)
vals137 = np.array([v for _, v in famC137])


def chance(lo, hi, n=400000):
    """Share of random targets in [lo, hi) that some member 137 + m*c matches at least as well as it matches 1/alpha."""
    t = rng.uniform(lo, hi, n)
    cm, _ = best_miss(vals137, t)
    return float(np.mean(cm * t <= tol))


second = 137 + 12 * (53 * THETA - 84)
J["C"] = {"family": "137 + m * comma, m = 1..24, comma in the ladder of 12 cells", "size": len(famC137),
          "best": bestC[0], "value": bestC[1], "target": AINV, "absolute_miss": tol, "relative_miss": tol / AINV,
          "codata_uncertainty": 2.1e-8, "miss_in_units_of_uncertainty": tol / 2.1e-8,
          "chance_for_random_fraction_in_0_1": chance(137, 138), "chance_for_random_fraction_in_0_0.1": chance(137, 137.1),
          "chance_any_real_in_50_400_is_within_0.04_above_a_ladder_loop_length": 3 * 0.04 / 350,
          "second_best_noticed": {"formula": "137 + 12 * (53 theta - 84)", "value": second, "relative_miss": abs(second - AINV) / AINV,
                                  "miss_in_units_of_uncertainty": abs(second - AINV) / 2.1e-8}}
c_ = J["C"]
print(f"C: best {c_['best']} = {c_['value']:.7f} vs {AINV}: off by {tol:.2e} ({tol / AINV:.2e} relative), "
      f"{c_['miss_in_units_of_uncertainty']:.0f} times the measurement uncertainty")
print(f"   a random fractional part is matched this well by one of the {len(famC137)} members: "
      f"{100 * c_['chance_for_random_fraction_in_0_1']:.1f}% (uniform on [0,1)), {100 * c_['chance_for_random_fraction_in_0_0.1']:.1f}% (uniform on [0,0.1))")
print(f"   also noticed: 137 + 12*(53 theta - 84) = {second:.7f}, off by {abs(second - AINV) / AINV:.2e}")

# ---------------------------------------------------------------- D the integer 137
facts = {}
facts["mercator"] = {"k": 84, "s": 53, "collatz_steps": 137, "ratio_3^53_over_2^84": 3.0 ** 53 / 2.0 ** 84,
                     "cents": 1200 * (53 * THETA - 84)}
loops = sorted(((abs(k - s * THETA), k, s) for k in range(1, 486) for s in range(0, k + 1)))
facts["best_loop_under_791_collatz_steps"] = [{"k": k, "s": s, "collatz_steps": k + s, "cents": 1200 * c}
                                              for c, k, s in loops if k + s < 791][:1]
row = next(r for r in m04["comma_table"] if r["k"] == 84)
rank = 1 + sum(1 for r in m04["comma_table"] if r["k"] > 0 and r["P_plus"] > row["P_plus"])
facts["difference_of_137_collatz_steps"] = {"P_each_sign_at_27_bits": [row["P_plus"], row["P_minus"]], "rank_among_nonzero_differences": rank}
other = [(k, s) for k in range(1, 137) for s in range(0, k + 1) if k + s == 137 and abs(k - s * THETA) < 0.3255500694]
facts["comma_cells_with_137_collatz_steps"] = other
c7 = next(r for r in m01["classes"] if r["s"] == 7)
c10 = next(r for r in m01["classes"] if r["s"] == 10)
facts["class_densities"] = {"s=7": f"30/4096 = 1/{c7['one_in']:.2f}", "s=10": f"476/65536 = 1/{c10['one_in']:.2f}"}
J["D"] = facts
print("137 as a loop:", facts["mercator"], "| best loop under 791 steps:", facts["best_loop_under_791_collatz_steps"])
print("difference of 137 Collatz steps between same-size integers:", facts["difference_of_137_collatz_steps"],
      "| comma cells with 137 steps:", other)

# ---------------------------------------------------------------- E what weakens with scale
big = m03["size_bigint"]
bits = np.array([r["bits"] for r in big], dtype=float)
unm = np.array([1 - r["p_equal3"] for r in big])
sl, ic = np.polyfit(np.log(bits), np.log(unm), 1)
sl_hi = np.polyfit(np.log(bits[bits >= 128]), np.log(unm[bits >= 128]), 1)[0]
corr3 = np.array([r["corr3"] for r in big])
per_doubling = np.polyfit(np.log2(bits), corr3, 1)[0]
J["E"] = {"bits": bits.tolist(), "unmerged_share_of_the_fifth": unm.tolist(), "exponent_24_to_512_bits": float(sl),
          "exponent_128_to_512_bits": float(sl_hi), "pair_chain_asymptotic_exponent": -0.5,
          "corr_fifth": corr3.tolist(), "corr_gain_per_doubling_of_bits": float(per_doubling),
          "undecided_share_theory_bits_per_step": m01["undecided_decay"]["theory_bits_per_step"],
          "undecided_half_life_steps": 1 / m01["undecided_decay"]["theory_bits_per_step"],
          "undecided_crosses_alpha_between": [k for k in range(1, 139) if u[k] > ALPHA >= u[k + 1]],
          "undecided_values_around": {str(k): 1 / u[k] for k in (35, 36, 37, 38)}}
print(f"unmerged share of the fifth pair: {dict(zip(bits.astype(int).tolist(), np.round(unm, 3).tolist()))}")
print(f"   power-law exponent {sl:.3f} over 24-512 bits, {sl_hi:.3f} over 128-512 (pair chain predicts -0.5 eventually); "
      f"correlation of the fifth gains {per_doubling:.3f} per doubling of the bit length")
print("   share not yet dropped passes 1/137.036 between steps", J["E"]["undecided_crosses_alpha_between"], J["E"]["undecided_values_around"])

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2))
ax = axes[0]
for (name, vals, target, ctl), col in zip(
        [("exact probabilities", np.array([v for _, v in famA]), ALPHA, np.exp(rng.uniform(math.log(1 / 400), math.log(1 / 50), 20000))),
         ("closed forms", np.array([v for _, v in famB]), AINV, np.exp(rng.uniform(math.log(50), math.log(400), 20000))),
         ("137 + m x comma", vals137, AINV, rng.uniform(137, 137.1, 20000))],
        hstyle.CAT):
    cm, _ = best_miss(vals, ctl)
    cm = np.sort(np.maximum(cm, 1e-12))
    ax.loglog(cm, (np.arange(cm.size) + 1) / cm.size, "-", color=col, lw=1.4, label=name)
    mine, _ = best_miss(vals, [target])
    ax.plot([mine[0]], [np.mean(cm <= mine[0])], "o", color=col, ms=8, mec=hstyle.INK, mew=0.8)
ax.axhline(0.05, color=hstyle.INK2, lw=0.8, ls="--")
ax.annotate("1 control in 20", (0.98, 0.05), xycoords=("axes fraction", "data"), textcoords="offset points", xytext=(0, 4),
            ha="right", fontsize=8, color=hstyle.INK2)
ax.set_xlabel("best relative miss of the family")
ax.set_ylabel("share of control targets matched at least this well")
ax.set_title("1/137 against 20,000 control targets (dots = 1/137)")
ax.legend(fontsize=8, loc="upper left")

ax = axes[1]
ks = [r["k"] for r in m04["comma_table"] if 0 < r["k"] <= 130]
ps = [r["P_plus"] for r in m04["comma_table"] if 0 < r["k"] <= 130]
st = [r["collatz_steps"] for r in m04["comma_table"] if 0 < r["k"] <= 130]
cols = [hstyle.CAT[1] if s_ == 137 else hstyle.CAT[0] for s_ in st]
ax.bar(st, ps, width=1.6, color=cols)
ax.annotate("137 = 84 halvings + 53 triplings\n(Mercator's comma, 3.6 cents)", (137, row["P_plus"]), textcoords="offset points", xytext=(8, 26),
            fontsize=8.5, color=hstyle.INK, arrowprops=dict(arrowstyle="-", color=hstyle.INK2, lw=0.7))
ax.annotate("31 (Pythagorean comma)", (31, max(ps)), textcoords="offset points", xytext=(6, 0), fontsize=8, color=hstyle.INK)
ax.set_xlabel("difference in the number of Collatz steps to reach 1")
ax.set_ylabel("probability (27-bit integers of the same size)")
ax.set_title("Where the integer 137 does appear")

ax = axes[2]
ax.loglog(bits, unm, "o-", color=hstyle.CAT[0], ms=5, lw=1.2, label="unmerged share of the pair (m, 3m)")
ax.loglog(bits, math.exp(ic) * bits ** sl, "--", color=hstyle.INK2, lw=0.9, label=f"power law, exponent {sl:.2f}")
ax.loglog(bits, unm[-1] * (bits / bits[-1]) ** -0.5, ":", color=hstyle.CAT[1], lw=1.2, label="slope -1/2 (pair chain, asymptotic)")
ax.set_ylim(0.2, 0.8)
ax.set_xticks([32, 64, 128, 256, 512])
ax.set_xticklabels(["32", "64", "128", "256", "512"])
ax.set_yticks([0.25, 0.3, 0.4, 0.5, 0.6, 0.7])
ax.set_yticklabels(["0.25", "0.3", "0.4", "0.5", "0.6", "0.7"])
ax.minorticks_off()
ax.set_xlabel("size of m (bits)")
ax.set_ylabel("share of pairs that never share a value before 1")
ax.set_title("What weakens with scale")
ax.legend(fontsize=8, loc="lower left")
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m06_alpha_search.png")
mlib.save_json("m06_alpha_search", J)
print(f"done in {time.time() - t0:.0f}s")
