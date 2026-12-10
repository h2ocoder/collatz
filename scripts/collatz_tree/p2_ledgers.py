"""SCRUM-106 P2: orbit ledgers. Which totals of an orbit are fixed by the others.

Two exact identities (both elementary telescoping):

    sum ledger      even_sum = 4 * odd_sum + 2 * odd_steps - 6 + 2n
    product ledger  2^even_steps = 3^odd_steps * n * stretch,
                    stretch = product of (1 + 1/(3x)) over the odd x > 1 on the orbit

and one observation that rides on the second: when stretch < 2,

    even_steps = ceil(odd_steps * log2(3) + log2(n))

so the length of the orbit is fixed by n and its number of odd steps.

Run: python -X utf8 scripts/collatz_tree/p2_ledgers.py [N]     (default 10^6)
Writes research/collatz-tree-and-orbit-properties/results/p2_ledgers.json
"""

import math
import sys
from fractions import Fraction

import numpy as np

import common

from collatz.properties import orbit_properties, orbit_table, product_ledger


def main():
    limit = int(float(sys.argv[1])) if len(sys.argv) > 1 else 1_000_000
    df = orbit_table(limit)
    n = df["n"].to_numpy()

    # sum ledger, exact in integers, every n
    residual = df["even_sum"] - (4 * df["odd_sum"] + 2 * df["odd_steps"] - 6 + 2 * df["n"])
    sum_ok = bool((residual == 0).all())
    assert sum_ok
    print(f"P2 sum ledger: holds for every n <= {limit:,}")

    # product ledger, exact in rationals on a prefix, and the stretch against its definition
    exact_upto = 20_000
    assert all(product_ledger(k) == 0 for k in range(1, exact_upto + 1))
    print(f"P2 product ledger: exact for every n <= {exact_upto:,}")

    # stretch: how big does it get?
    ls = df["log2_stretch"].to_numpy()
    top = df.loc[df["log2_stretch"].nlargest(8).index, ["n", "odd_steps", "log2_stretch"]]
    top_exact = [{"n": int(r.n), "odd_steps": int(r.odd_steps), "stretch": str(orbit_properties(int(r.n))["stretch"].limit_denominator(10**6)),
                  "log2_stretch": float(r.log2_stretch)} for r in top.itertuples()]
    # Rozier's cap (recorded in the Lean attack, SCRUM-103): stretch^3 <= 2 * odd_steps + 1
    cap_ok = bool((3 * ls <= np.log2(2 * df["odd_steps"].to_numpy() + 1) + 1e-9).all())
    below_one_bit = bool((ls < 1).all())
    print(f"P2 stretch: max log2 = {ls.max():.4f} at n = {int(n[ls.argmax()])}; below 1 bit everywhere: {below_one_bit}; "
          f"Rozier cap stretch^3 <= 2s+1 holds: {cap_ok}")

    # the ceiling corollary, checked in exact integer arithmetic:
    # even = ceil(odd*log2(3) + log2(n))  <=>  2^(even-1) < 3^odd * n <= 2^even
    def ceiling_holds(k):
        p = orbit_properties(k)
        prod = 3 ** p["odd_steps"] * k
        return (1 << p["even_steps"]) >= prod and (p["even_steps"] == 0 or (1 << (p["even_steps"] - 1)) < prod)

    exact_ceiling_upto = 200_000
    ceiling_exact = all(ceiling_holds(k) for k in range(1, exact_ceiling_upto + 1))
    predicted = np.ceil(df["odd_steps"].to_numpy() * math.log2(3) + np.log2(n) - 1e-12).astype(np.int64)
    ceiling_float = bool((predicted == df["even_steps"].to_numpy()).all())
    print(f"P2 ceiling corollary: exact for n <= {exact_ceiling_upto:,}: {ceiling_exact}; "
          f"floating check to {limit:,}: {ceiling_float}")

    # how many totals are free once n is known?
    # columns: total, odd, even, orbit_sum, odd_sum, even_sum ; relations: total = odd + even,
    # orbit_sum = odd_sum + even_sum, even_sum = 4 odd_sum + 2 odd - 6 + 2n, even = ceil(odd log2 3 + log2 n)
    recon = df["odd_steps"] + predicted
    total_from_odd = bool((recon.to_numpy() == df["total_steps"].to_numpy()).all())
    sum_from_two = bool(((5 * df["odd_sum"] + 2 * df["odd_steps"] - 6 + 2 * df["n"]) == df["orbit_sum"]).all())

    # how tightly do the two free totals track each other and n?
    lo = df[df["n"] >= limit // 2]
    corr = {
        "spearman_odd_steps_vs_log_odd_sum_ratio": float(
            lo["odd_steps"].corr(np.log2(lo["odd_sum"] / lo["n"]), method="spearman")),
        "spearman_odd_steps_vs_log_peak_ratio": float(
            lo["odd_steps"].corr(np.log2(lo["peak"] / lo["n"]), method="spearman")),
        "spearman_log_odd_sum_ratio_vs_log_peak_ratio": float(
            np.log2(lo["odd_sum"] / lo["n"]).corr(np.log2(lo["peak"] / lo["n"]), method="spearman")),
    }
    print("P2 totals: total_steps rebuilt from (n, odd_steps):", total_from_odd,
          "| orbit_sum rebuilt from (n, odd_steps, odd_sum):", sum_from_two)
    print("   rank correlations in the top half:", {k: round(v, 3) for k, v in corr.items()})

    examples = []
    for k in (3, 7, 27, 97, 871, 6171):
        p = orbit_properties(k)
        examples.append({
            "n": k, "odd_steps": p["odd_steps"], "even_steps": p["even_steps"], "odd_sum": p["odd_sum"],
            "even_sum": p["even_sum"], "orbit_sum": p["orbit_sum"],
            "4*odd_sum+2*odd_steps-6+2n": 4 * p["odd_sum"] + 2 * p["odd_steps"] - 6 + 2 * k,
            "stretch": float(p["stretch"]),
            "ceil(odd*log2(3)+log2(n))": math.ceil(p["odd_steps"] * math.log2(3) + math.log2(k)),
        })
    assert Fraction(2) ** 5 == Fraction(3) ** 2 * 3 * orbit_properties(3)["stretch"]

    common.save_json("p2_ledgers", {
        "N": limit,
        "sum_ledger_holds_for_all_n": sum_ok,
        "product_ledger_exact_upto": exact_upto,
        "stretch": {
            "max_log2": float(ls.max()),
            "argmax_n": int(n[ls.argmax()]),
            "mean_log2": float(ls.mean()),
            "below_one_bit_for_all_n": below_one_bit,
            "rozier_cap_holds": cap_ok,
            "largest": top_exact,
        },
        "ceiling_corollary": {"exact_upto": exact_ceiling_upto, "exact_holds": ceiling_exact,
                              "floating_check_holds_to_N": ceiling_float},
        "total_steps_rebuilt_from_n_and_odd_steps": total_from_odd,
        "orbit_sum_rebuilt_from_n_odd_steps_odd_sum": sum_from_two,
        "rank_correlations_top_half": corr,
        "examples": examples,
    })


if __name__ == "__main__":
    main()
