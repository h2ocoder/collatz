"""
verify_prime_locality_pooled.py — pool the window correlations from the three DISJOINT ranges
([W,1e7) from verify_prime_locality.py 'reproduce'; [1e7,1e8) from its 'replicate'; [1e8,2e8) from
verify_prime_locality_scales.py 'B_out_of_sample') with Fisher-z weights (n-3), per statistic and window
width.  Reports pooled r, 95% CI, z, two-sided p, and the sign pattern across ranges.  Reads the two JSON
files; no heavy computation.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_pooled.py
Output: verify_prime_locality_pooled.json (same directory) and stdout.
"""
import json
import os

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
V = json.load(open(os.path.join(HERE, "verify_prime_locality_results.json")))
S = json.load(open(os.path.join(HERE, "verify_prime_locality_scales_results.json")))

STATS = ("mean_tot_res", "mean_st", "frac_tot_gt_p95", "frac_totres_gt_p95")
OUT = {}
print(f"{'W':>6s} {'stat':20s} {'r per range (n)':52s} {'pooled r':>9s} {'95% CI':>18s} {'z':>6s} {'p':>7s}  signs")
for W in (10 ** 4, 10 ** 5, 10 ** 6):
    for stat in STATS:
        rows = []
        if f"W{W}" in V["reproduce"]:
            d = V["reproduce"][f"W{W}"]
            rows.append(("[W,1e7)", d["pairs"][f"{stat}~dpi_li"]["pearson"], d["n_windows"]))
        d = V["replicate"][f"W{W}"]
        rows.append(("[1e7,1e8)", d["pairs"][f"{stat}~dpi_li"]["pearson"], d["n_windows"]))
        d = S["B_out_of_sample"][f"W{W}"][stat]
        rows.append(("[1e8,2e8)", d["pearson"], d["n"]))
        zs = np.array([np.arctanh(r) for _, r, _ in rows])
        ws = np.array([n - 3 for _, _, n in rows], float)
        zbar = (ws * zs).sum() / ws.sum()
        se = 1 / np.sqrt(ws.sum())
        rp = float(np.tanh(zbar))
        ci = [float(np.tanh(zbar - 1.96 * se)), float(np.tanh(zbar + 1.96 * se))]
        z = float(zbar / se)
        p = float(2 * stats.norm.sf(abs(z)))
        signs = "".join("-" if r < 0 else "+" for _, r, _ in rows)
        OUT[f"W{W}:{stat}"] = dict(ranges=[dict(range=a, r=b, n=c) for a, b, c in rows], pooled_r=rp, ci=ci, z=z, p=p, signs=signs,
                                   n_total=int(sum(n for _, _, n in rows)))
        per = "  ".join(f"{r:+.3f}({n})" for _, r, n in rows)
        print(f"{W:>6.0e} {stat:20s} {per:52s} {rp:+9.4f} [{ci[0]:+.4f},{ci[1]:+.4f}] {z:+6.2f} {p:7.3f}  {signs}")

# how surprising is the sign pattern?  12 (W,stat) combos, 3 or 2 ranges each; count all-negative patterns
allneg = [k for k, v in OUT.items() if set(v["signs"]) == {"-"}]
print(f"\nall-negative sign patterns: {len(allneg)} of {len(OUT)}: {allneg}")
print("smallest pooled p:", min(OUT.items(), key=lambda kv: kv[1]["p"])[0], f"{min(v['p'] for v in OUT.values()):.4f}",
      f"(Bonferroni x{len(OUT)} = {min(v['p'] for v in OUT.values()) * len(OUT):.3f})")
# effect-size bound at W=1e4 for the headline
h = OUT["W10000:mean_tot_res"]
print(f"headline bound, W=1e4, {h['n_total']} windows over three disjoint ranges to 2e8: r = {h['pooled_r']:+.4f} "
      f"[{h['ci'][0]:+.4f},{h['ci'][1]:+.4f}]  => |r| >= {max(abs(h['ci'][0]), abs(h['ci'][1])):.3f} excluded at 95%")
with open(os.path.join(HERE, "verify_prime_locality_pooled.json"), "w") as f:
    json.dump(OUT, f, indent=1)
