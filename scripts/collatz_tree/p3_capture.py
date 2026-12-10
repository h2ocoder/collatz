"""SCRUM-106 P3: what a simple description of n captures about its orbit.

The orbit is a function of n, so "captured" has to mean: how much of the
uncertainty about an orbit property disappears once you are told one simple
fact about n (its last k bits, its remainder mod 9, whether it is prime, its
number of divisors, ...).

Measure: mutual information, as a share of the property's entropy, minus the
same quantity after shuffling the property (the control). Two panels:

  A. every n in the window, one descriptor at a time
  B. odd n only, and only what the descriptor adds once n mod 96 is known
     (n mod 96 = the last five bits and the remainder mod 3). This removes the
     trivial route by which a multiplicative fact about n can "know" the
     orbit: through the power of 2 in n.

Also: how much of the spread of three properties the last k bits explain
(held out: half the numbers fit the class averages, the other half score them).

The matrix works on binned values, and subtracting the shuffled value
over-corrects a little (consecutive integers spread their remainders more
evenly than a shuffle does), so a "0" cell cannot rule out a very small
effect. `partial_test` is the sharper check for the factorisation rows: no
bins, odd n, n mod 96 and the size of n held fixed.

Run: python -X utf8 scripts/collatz_tree/p3_capture.py [exponent]   (default 20: n in [2^20, 2^21))
Writes research/collatz-tree-and-orbit-properties/results/p3_capture.json
       .../figures/capture_matrix.png, capture_bits.png
"""

import sys

import numpy as np

import common
from common import AQUA, BLUE, INK, INK_2, ORANGE, SEQUENTIAL, plt

from collatz.properties import n_table, orbit_table

SHUFFLES = 3
RNG = np.random.default_rng(106)


def entropy(counts):
    p = counts[counts > 0] / counts.sum()
    return float(-(p * np.log2(p)).sum())


def encode(values, categorical=False, bins=32, max_levels=64):
    """Integer codes 0..levels-1: the values themselves when few, else quantile bins."""
    v = np.asarray(values)
    uniq, inv = np.unique(v, return_inverse=True)
    if categorical or len(uniq) <= max_levels:
        return inv.astype(np.int64), len(uniq)
    edges = np.unique(np.quantile(v, np.linspace(0, 1, bins + 1)[1:-1]))
    return np.searchsorted(edges, v, side="right").astype(np.int64), len(edges) + 1


def joint_entropy(*coded):
    code = np.zeros(len(coded[0][0]), dtype=np.int64)
    size = 1
    for c, levels in coded:
        code = code * levels + c
        size *= levels
    if size <= 1 << 26:
        return entropy(np.bincount(code, minlength=size))
    return entropy(np.unique(code, return_counts=True)[1])


def mutual_information(x, y, given=None):
    """I(X;Y) in bits, or I(X;Y | C) when `given` is passed. Arguments are (codes, levels)."""
    if given is None:
        return joint_entropy(x) + joint_entropy(y) - joint_entropy(x, y)
    return (joint_entropy(x, given) + joint_entropy(y, given)
            - joint_entropy(x, y, given) - joint_entropy(given))


def shuffled(y, given=None):
    """Shuffle the property; within each class of `given` when it is passed."""
    codes, levels = y
    if given is None:
        return RNG.permutation(codes), levels
    c = given[0]
    blocks = np.argsort(c, kind="stable")
    mixed = np.lexsort((RNG.random(len(c)), c))
    out = np.empty_like(codes)
    out[blocks] = codes[mixed]
    return out, levels


def capture(xs, ys, given=None):
    """rows x columns matrix of (share captured, control noise), as fractions of H(Y) or H(Y|C)."""
    share = np.zeros((len(xs), len(ys)))
    noise = np.zeros_like(share)
    for j, y in enumerate(ys.values()):
        h = joint_entropy(y) if given is None else joint_entropy(y, given) - joint_entropy(given)
        fakes = [shuffled(y, given) for _ in range(SHUFFLES)]
        for i, x in enumerate(xs.values()):
            real = mutual_information(x, y, given)
            null = [mutual_information(x, f, given) for f in fakes]
            share[i, j] = (real - np.mean(null)) / h
            noise[i, j] = (max(null) - min(null)) / h
    return share, noise


def held_out_r2(classes, y, train):
    """Share of the spread of y explained by the class average, scored on numbers not used to fit it."""
    levels = int(classes.max()) + 1
    sums = np.bincount(classes[train], weights=y[train], minlength=levels)
    counts = np.bincount(classes[train], minlength=levels)
    means = np.where(counts > 0, sums / np.maximum(counts, 1), y[train].mean())
    test = ~train
    return 1 - float(((y[test] - means[classes[test]]) ** 2).mean() / y[test].var())


def descriptors(n, nt):
    lo = int(n[0])
    d = {}
    for k in (1, 2, 3, 4, 6, 8, 10, 12):
        d["last bit (odd or even)" if k == 1 else f"last {k} bits"] = encode(n % (1 << k), categorical=True)
    d["number of 1 bits"] = encode(nt["popcount"])
    d["trailing 1 bits"] = encode(nt["trailing_ones"])
    d["factors of 2 in n"] = encode(nt["v2"])
    for k in (1, 2, 3, 4, 5):
        d[f"remainder mod {3 ** k}"] = encode(n % 3 ** k, categorical=True)
    d["base-3 digit sum"] = encode(nt["digit_sum_3"])
    d["factors of 3 in n"] = encode(nt["v3"])
    d["decimal digit sum"] = encode(nt["digit_sum_10"])
    base7 = np.zeros(len(n), dtype=np.int64)
    rest = n.copy()
    while rest.any():
        base7 += rest % 7
        rest //= 7
    d["base-7 digit sum (a base the map never uses)"] = encode(base7)
    d["size (16 slices of the window)"] = encode((n - lo) * 16 // len(n), categorical=True)
    d["prime or not"] = encode(nt["is_prime"].astype(int))
    d["distinct prime factors ω"] = encode(nt["omega"])
    d["prime factors with repeats Ω"] = encode(nt["big_omega"])
    d["number of divisors τ"] = encode(nt["tau"], bins=24)
    # rounded: for a prime, σ(n)/n = 1 + 1/n, and ranking those would smuggle in the size of n
    d["divisor sum σ(n) / n"] = encode(np.round(nt["sigma"] / n, 3))
    d["totient φ(n) / n"] = encode(np.round(nt["phi"] / n, 3))
    d["Möbius μ"] = encode(nt["mobius"])
    d["squarefree or not"] = encode(nt["squarefree"].astype(int))
    d["radical / n"] = encode(np.round(nt["radical"] / n, 3))
    d["largest prime factor (as a power of n)"] = encode(
        np.round(np.log(nt["largest_prime_factor"].to_numpy(dtype=float)) / np.log(n), 2))
    return d


def orbit_columns(n, ot):
    entry = ot["entry_odd"].to_numpy()
    entry = np.where(np.isin(entry, (5, 85, 341)), entry, 0)
    return {
        "total steps": encode(ot["total_steps"], bins=16, max_levels=16),
        "dropping time": encode(ot["dropping_time"], bins=16, max_levels=16),
        # rounded: for many odd n the peak is 3n + 1, and ranking 3 + 1/n would smuggle in the size of n
        "peak / n": encode(np.round(np.log2(ot["peak"] / n), 3), bins=16, max_levels=16),
        "orbit sum / n": encode(np.log2(ot["orbit_sum"] / n), bins=16, max_levels=16),
        "entry odd (5, 85, 341, other)": encode(entry),
        "record highs": encode(ot["records"], bins=16, max_levels=16),
        "longest halving run": encode(ot["max_alpha"], bins=16, max_levels=16),
    }


def partial_test(n, nt, ot, slices=64):
    """Does a fact about the factors of n go with an orbit property, once n mod 96 and the size of n are fixed?

    Odd n only. Strata: n mod 96 crossed with `slices` slices of size. Inside
    each stratum the mean is subtracted from the fact and from the property,
    and what is left is correlated. Nothing is binned. If there is no
    relation, z is a standard normal number: 52 of them should mostly lie
    within 2 and essentially never pass 4. (The number of odd steps is left
    out: inside one size slice it moves in lockstep with the total steps.)
    """
    odd = n % 2 == 1
    m = n[odd].astype(float)
    key = (n[odd] % 96) * slices + np.minimum((np.log2(m / m[0]) * slices).astype(np.int64), slices - 1)
    _, stratum = np.unique(key, return_inverse=True)
    k = int(stratum.max()) + 1
    counts = np.bincount(stratum, minlength=k)
    dof = len(m) - k

    def left_over(values):
        v = np.asarray(values, dtype=float)[odd]
        return v - (np.bincount(stratum, weights=v, minlength=k) / counts)[stratum]

    whole = n.astype(float)
    facts = {
        "prime or not": nt["is_prime"],
        "distinct prime factors ω": nt["omega"],
        "prime factors with repeats Ω": nt["big_omega"],
        "number of divisors τ (log)": np.log(nt["tau"].to_numpy(dtype=float)),
        "divisor sum σ(n) / n": nt["sigma"].to_numpy(dtype=float) / whole,
        "totient φ(n) / n": nt["phi"].to_numpy(dtype=float) / whole,
        "Möbius μ": nt["mobius"],
        "squarefree or not": nt["squarefree"],
        "radical / n (log)": np.log(nt["radical"].to_numpy(dtype=float) / whole),
        "largest prime factor (as a power of n)": np.log(nt["largest_prime_factor"].to_numpy(dtype=float)) / np.log(whole),
        "5 divides n": n % 5 == 0,
        "7 divides n": n % 7 == 0,
        "11 divides n": n % 11 == 0,
    }
    properties = {
        "total steps": ot["total_steps"],
        "dropping time": ot["dropping_time"],
        "peak / n (log)": np.log2(ot["peak"].to_numpy(dtype=float) / whole),
        "record highs": ot["records"],
    }
    ys = {name: left_over(v) for name, v in properties.items()}
    z = {}
    for fact, v in facts.items():
        x = left_over(v)
        z[fact] = {name: float((x * y).sum() / np.sqrt((x * x).sum() * (y * y).sum()) * np.sqrt(dof))
                   for name, y in ys.items()}
    # the plainest version: how many more steps does a prime take than a composite of the same stratum?
    x, y = left_over(nt["is_prime"]), ys["total steps"]
    gap = float((x * y).sum() / (x * x).sum())
    gap_error = float(np.sqrt((y * y).sum() / dof / (x * x).sum()))
    # can the test see anything? plant a small effect and look for it
    planted = ys["total steps"] + 1.0 * x
    seen = float((x * planted).sum() / np.sqrt((x * x).sum() * (planted * planted).sum()) * np.sqrt(dof))
    return {
        "odd_numbers": int(len(m)), "strata": k, "z": z,
        "largest_absolute_z": max(abs(v) for row in z.values() for v in row.values()),
        "cells": len(facts) * len(properties),
        "prime_minus_composite_total_steps": gap, "standard_error": gap_error,
        "z_if_primes_took_one_step_more": seen,
    }


def fig_matrix(rows, cols, share_a, share_b, noise_a, noise_b, window):
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 10.2), gridspec_kw={"wspace": 0.04})
    vmax = 100.0
    for ax, share, noise, title in (
        (axes[0], share_a, noise_a, "A. Every number: what one fact about n tells you"),
        (axes[1], share_b, noise_b, "B. Odd numbers: what it adds once n mod 96 is known"),
    ):
        pct = 100 * share
        shown = np.ma.masked_invalid(pct)
        ax.imshow(np.sqrt(np.clip(shown, 0, vmax) / vmax), cmap=SEQUENTIAL, vmin=0, vmax=1, aspect="auto")
        for i in range(pct.shape[0]):
            for j in range(pct.shape[1]):
                if np.isnan(pct[i, j]):
                    ax.text(j, i, "–", ha="center", va="center", fontsize=8, color=INK_2)
                    continue
                floor = max(0.05, 300 * noise[i, j])
                label = "0" if pct[i, j] < floor else (f"{pct[i, j]:.0f}" if pct[i, j] >= 10 else f"{pct[i, j]:.1f}")
                ax.text(j, i, label, ha="center", va="center", fontsize=8,
                        color="white" if pct[i, j] > 30 else INK)
        ax.set_xticks(range(len(cols)))
        ax.set_xticklabels(cols, rotation=35, ha="right")
        ax.set_title(title, fontsize=11)
        ax.grid(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=0)
        # white gaps between cells
        ax.set_xticks(np.arange(-0.5, len(cols)), minor=True)
        ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
        ax.grid(which="minor", color="white", linewidth=2)
        ax.tick_params(which="minor", length=0)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels(rows)
    axes[1].set_yticks([])
    fig.suptitle(f"Share of the uncertainty about an orbit property removed by one fact about n (percent), n from {window[0]:,} to {window[1]:,}",
                 x=0.01, ha="left", fontsize=12, fontweight="semibold", y=0.955)
    fig.text(0.01, 0.912, "0 = no more than the shuffled control (cells below it are drawn as 0 too). – = the fact is already contained in n mod 96. Darker = more.\n"
             "Orbit properties are grouped before measuring; the dropping time into six groups (1, 3, 6, 8, 11 to 16, 19 or more).",
             fontsize=9, color=INK_2)
    common.save_fig(fig, "capture_matrix")


def fig_bits(curve, exact):
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ks = [r["bits"] for r in curve]
    series = (("dropping time", BLUE), ("total steps", ORANGE), ("peak / n", AQUA))
    for name, colour in series:
        ys = [100 * r[name] for r in curve]
        ax.plot(ks, ys, color=colour, marker="o", markersize=4.5, markeredgecolor="white", markeredgewidth=0.8,
                label=name)
        nudge = {"dropping time": 7, "peak / n": -7}.get(name, 0)
        ax.annotate(f"{ys[-1]:.0f}%", (ks[-1], ys[-1]), xytext=(8, nudge), textcoords="offset points",
                    fontsize=9, color=INK, va="center")
    ax.plot(ks, [100 * e for e in exact], color=INK_2, linewidth=1.2, linestyle=(0, (4, 3)),
            label="numbers whose dropping time is fixed exactly")
    ax.annotate(f"{100 * exact[-1]:.0f}%", (ks[-1], 100 * exact[-1]), xytext=(8, 0),
                textcoords="offset points", fontsize=9, color=INK, va="center")
    ax.set_xlabel("number of last bits of n that you are told")
    ax.set_ylabel("percent of the spread explained (held out)")
    ax.set_xticks(ks)
    ax.set_ylim(0, 104)
    ax.set_xlim(right=ks[-1] + 1.2)
    ax.grid(axis="x", visible=False)
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.42))
    ax.set_title("How much the last bits of n say about its orbit")
    common.save_fig(fig, "capture_bits")


def main():
    exponent = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    lo, hi = 1 << exponent, (1 << (exponent + 1)) - 1
    common.style()
    ot = orbit_table(hi, start=lo).reset_index(drop=True)
    nt = n_table(hi)
    nt = nt[nt["n"] >= lo].reset_index(drop=True)
    n = ot["n"].to_numpy()
    assert (nt["n"].to_numpy() == n).all()
    print(f"P3 window: n from {lo:,} to {hi:,} ({len(n):,} numbers)")

    xs = descriptors(n, nt)
    ys = orbit_columns(n, ot)
    xs_a = dict(xs)
    xs_a["dropping time (its dropping class)"] = ys["dropping time"]
    rows = list(xs_a)
    cols = list(ys)

    # A: all n, one fact at a time
    share_a, noise_a = capture(xs_a, ys)
    share_a[rows.index("dropping time (its dropping class)"), cols.index("dropping time")] = np.nan

    # B: odd n, beyond n mod 96
    odd = n % 2 == 1
    take = lambda coded: encode(coded[0][odd], categorical=True)  # noqa: E731
    given = encode(n[odd] % 96, categorical=True)
    contained = {"last bit (odd or even)", "last 2 bits", "last 3 bits", "last 4 bits", "factors of 2 in n",
                 "remainder mod 3"}
    rows_b = [r for r in rows if r not in contained]
    share_b_small, noise_b_small = capture({r: take(xs_a[r]) for r in rows_b}, {c: take(ys[c]) for c in cols}, given)
    share_b = np.full_like(share_a, np.nan)
    noise_b = np.zeros_like(share_a)
    for i, r in enumerate(rows_b):
        share_b[rows.index(r)] = share_b_small[i]
        noise_b[rows.index(r)] = noise_b_small[i]
    share_b[rows.index("dropping time (its dropping class)"), cols.index("dropping time")] = np.nan

    fig_matrix(rows, cols, share_a, share_b, noise_a, noise_b, (lo, hi))

    # C (numbers only): the same, once n mod 96 AND the size slice are known
    size_odd = take(xs["size (16 slices of the window)"])
    given_c = (given[0] * size_odd[1] + size_odd[0], given[1] * size_odd[1])
    # (the 10 and 12 bit rows are left out: with 768 classes already fixed there are too few numbers per cell)
    rows_c = [r for r in rows_b if not r.startswith("size") and r not in ("last 10 bits", "last 12 bits")]
    share_c, noise_c = capture({r: take(xs_a[r]) for r in rows_c}, {c: take(ys[c]) for c in cols}, given_c)

    # size against the exact step count: the product ledger says total = odd + ceil(odd * log2(3) + log2(n)),
    # so at a given size only some step counts are possible at all
    total = ot["total_steps"].to_numpy()
    slices = np.minimum((np.log2(n / lo) * 64).astype(np.int64), 63)
    exact_y = encode(total, categorical=True)
    exact_x = (slices, 64)
    real = mutual_information(exact_x, exact_y)
    null = np.mean([mutual_information(exact_x, shuffled(exact_y)) for _ in range(SHUFFLES)])
    def occupied(values):
        """Of the step counts between the 5th and 95th percentile, the share that occur at all."""
        q05, q95 = np.percentile(values, [5, 95]).astype(int)
        seen = np.unique(values[(values >= q05) & (values <= q95)])
        return len(seen) / (q95 - q05 + 1)

    possible = [occupied(total[slices == sl]) for sl in range(64)]
    max_log2_stretch = float(ot["log2_stretch"].max())
    bits_x = encode(n % 256, categorical=True)
    bits_real = mutual_information(bits_x, exact_y)
    bits_null = np.mean([mutual_information(bits_x, shuffled(exact_y)) for _ in range(SHUFFLES)])
    size_block = {
        "slices": 64,
        "information_from_last_8_bits_bits": bits_real - bits_null,
        "entropy_of_exact_total_steps_bits": joint_entropy(exact_y),
        "information_from_size_bits": real - null,
        "share_percent": 100 * (real - null) / joint_entropy(exact_y),
        "step_counts_that_occur_in_a_slice_share_of_its_central_range": float(np.mean(possible)),
        "step_counts_that_occur_in_the_whole_window_share_of_its_central_range": occupied(total),
        "largest_log2_stretch_in_window": max_log2_stretch,
        "ledger_prediction_for_one_exact_size": max_log2_stretch / (1 + np.log2(3)),
    }

    # the size figure depends on how finely size is cut: show the whole ladder
    size_ladder = []
    for count in (4, 16, 64, 256, 1024):
        x = (np.minimum((np.log2(n / lo) * count).astype(np.int64), count - 1), count)
        plain = mutual_information(x, exact_y)
        got = plain - np.mean([mutual_information(x, shuffled(exact_y)) for _ in range(SHUFFLES)])
        size_ladder.append({"slices": count, "bits": float(got),
                            "share_percent": 100 * float(got) / joint_entropy(exact_y),
                            "share_percent_without_the_control": 100 * float(plain) / joint_entropy(exact_y)})
    size_block["by_number_of_slices"] = size_ladder

    # the dropping time itself, not the coarse version the matrix uses
    drop_y = encode(ot["dropping_time"], categorical=True)
    # two figures per k: with the shuffled control subtracted (which over-corrects here: the result is not even
    # increasing in k) and without it (which leans high). The truth is between them, close to the second.
    exact_drop = {"values": drop_y[1], "entropy_bits": joint_entropy(drop_y), "share_percent_by_last_k_bits": {},
                  "share_percent_without_the_control": {}}
    for k in (8, 10, 12):
        x = encode(n % (1 << k), categorical=True)
        plain = mutual_information(x, drop_y)
        got = plain - np.mean([mutual_information(x, shuffled(drop_y)) for _ in range(SHUFFLES)])
        exact_drop["share_percent_by_last_k_bits"][str(k)] = 100 * float(got) / exact_drop["entropy_bits"]
        exact_drop["share_percent_without_the_control"][str(k)] = 100 * float(plain) / exact_drop["entropy_bits"]
    levels = {c: int(len(np.unique(ys[c][0]))) for c in cols}      # groups actually in use

    sharper = partial_test(n, nt, ot)

    # the bits curve, held out
    train = RNG.random(len(n)) < 0.5
    numeric = {
        "dropping time": ot["dropping_time"].to_numpy(dtype=float),
        "total steps": ot["total_steps"].to_numpy(dtype=float),
        "peak / n": np.log2(ot["peak"] / n).to_numpy(dtype=float),
    }
    curve, exact = [], []
    drop = ot["dropping_time"].to_numpy()
    for k in range(0, 13):
        classes = n % (1 << k)
        row = {"bits": k}
        for name, y in numeric.items():
            row[name] = max(0.0, held_out_r2(classes, y, train))
        curve.append(row)
        lo_d = np.full(1 << k, np.iinfo(np.int64).max)
        hi_d = np.zeros(1 << k, dtype=np.int64)
        np.minimum.at(lo_d, classes, drop)
        np.maximum.at(hi_d, classes, drop)
        exact.append(float((lo_d[classes] == hi_d[classes]).mean()))
    ternary = []
    for k in range(0, 8):
        classes = n % 3 ** k
        row = {"power_of_3": k}
        for name, y in numeric.items():
            row[name] = held_out_r2(classes, y, train)
        ternary.append(row)
    fig_bits(curve, exact)

    # magnitude across scales: how much of total steps is the size of n?
    wide = orbit_table(hi)
    slope, intercept = np.polyfit(np.log2(wide["n"]), wide["total_steps"], 1)
    resid = wide["total_steps"] - (slope * np.log2(wide["n"]) + intercept)
    magnitude = {"range": [1, hi], "steps_per_doubling_of_n": float(slope),
                 "share_of_spread_explained_by_log_n": float(1 - resid.var() / wide["total_steps"].var())}

    def table(share, noise):
        return {r: {c: {"percent": None if np.isnan(share[i, j]) else round(100 * float(share[i, j]), 3),
                        "control_spread_percent": round(100 * float(noise[i, j]), 3)}
                    for j, c in enumerate(cols)} for i, r in enumerate(rows)}

    print("P3 panel A, total steps:", {r: round(100 * share_a[i, 0], 2) for i, r in enumerate(rows)})
    print("P3 panel B, total steps:", {r: (None if np.isnan(share_b[i, 0]) else round(100 * share_b[i, 0], 2))
                                         for i, r in enumerate(rows)})
    print("P3 bits curve:", [(r["bits"], round(r["dropping time"], 3), round(r["total steps"], 3), round(r["peak / n"], 3))
                             for r in curve])
    print("P3 dropping time fixed exactly by last k bits:", [round(e, 3) for e in exact])
    print("P3 powers of 3 (held out):", [(r["power_of_3"], round(r["total steps"], 4)) for r in ternary])
    print("P3 magnitude:", magnitude)
    print("P3 size against the exact step count:", {k: round(v, 4) for k, v in size_block.items() if not isinstance(v, list)})
    print("P3 panel C (given n mod 96 and size), total steps:",
          {r: round(100 * share_c[i, 0], 2) for i, r in enumerate(rows_c)})
    print("P3 panel C, largest entry per row:", {r: round(100 * float(share_c[i].max()), 2) for i, r in enumerate(rows_c)})
    print("P3 size by number of slices (with control, without):",
          [(r["slices"], round(r["share_percent"], 1), round(r["share_percent_without_the_control"], 1)) for r in size_ladder])
    print("P3 exact dropping time:", exact_drop)
    print("P3 levels each column was binned to:", levels)
    print("P3 lowest cells (percent): A", round(100 * float(np.nanmin(share_a)), 2),
          "B", round(100 * float(np.nanmin(share_b)), 2), "C", round(100 * float(share_c.min()), 2))
    print(f"P3 sharper test: {sharper['cells']} cells, largest |z| {sharper['largest_absolute_z']:.2f}; "
          f"prime minus composite total steps {sharper['prime_minus_composite_total_steps']:+.3f} "
          f"± {sharper['standard_error']:.3f}; z if primes took one step more {sharper['z_if_primes_took_one_step_more']:.1f}")
    for fact, row in sharper["z"].items():
        print(f"   {fact:<42}", "  ".join(f"{v:+.2f}" for v in row.values()))
    common.save_json("p3_capture", {
        "window": [lo, hi],
        "measure": "100 * (I(X;Y) - mean shuffled I) / H(Y); panel B conditions on n mod 96 and uses odd n only",
        "shuffles": SHUFFLES,
        "panel_A_all_n": table(share_a, noise_a),
        "panel_B_odd_n_beyond_mod_96": table(share_b, noise_b),
        "panel_C_odd_n_beyond_mod_96_and_size": {
            r: {c: {"percent": round(100 * float(share_c[i, j]), 3),
                    "control_spread_percent": round(100 * float(noise_c[i, j]), 3)}
                for j, c in enumerate(cols)} for i, r in enumerate(rows_c)},
        "size_against_exact_total_steps": size_block,
        "exact_dropping_time": exact_drop,
        "levels_each_orbit_column_was_binned_to": levels,
        "lowest_cell_percent": {"A": 100 * float(np.nanmin(share_a)), "B": 100 * float(np.nanmin(share_b)),
                                "C": 100 * float(share_c.min())},
        "sharper_test_no_bins_given_mod_96_and_size": sharper,
        "last_bits_curve_held_out": curve,
        "share_with_dropping_time_fixed_exactly_by_last_k_bits": exact,
        "powers_of_3_held_out": ternary,
        "magnitude_across_scales": magnitude,
    })


if __name__ == "__main__":
    main()
