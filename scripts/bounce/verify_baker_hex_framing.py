"""Verifier for the 'baker-hex' probe (steiner_hex.py / steiner_hex_runs.py): re-reads
steiner_hex_cycles.json and recomputes the summary numbers quoted in the probe's CLAIM,
plus two things the claim did not report:
  * where exactly the per-step first-order bound 2*sum(delta_j) fails (minN, e, delta),
  * whether the argument-defect bound survives in its RIGOROUS form e*arcsin(delta)
    (the claim's 'e*delta' is first order only).
No new cycles are enumerated; this is a framing/accuracy check of the probe's own data.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_baker_hex_framing.py
"""
import json, math, os
rows = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "steiner_hex_cycles.json")))
n = len(rows); print("cycles:", n, " distinct (p,mu,e,k,minN):", len({(a["p"], a["mu"], a["e"], a["k"], a["minN"]) for a in rows}))
print("exact identity all:", all(a["exact_ok"] for a in rows), " |Lam-|r||<1e-9 all:", all(abs(a["Lam"] - abs(a["r"])) < 1e-9 for a in rows))
print("cycle-level first-order violations:", sum(a["Lam"] > a["bound1"] + 1e-12 for a in rows), " rigorous:", sum(a["Lam"] > a["bound_rig"] + 1e-12 for a in rows))
vs = [a for a in rows if a["Lam"] > a["bound_step"] + 1e-12]
print("per-step first-order violations:", len(vs), " minN set:", sorted({a["minN"] for a in vs}), " e set:", sorted({a["e"] for a in vs}),
      " max delta among violators: %.3f  max delta overall: %.3f" % (max(a["delta"] for a in vs), max(a["delta"] for a in rows)))
print("per-step rigorous violations:", sum(a["Lam"] > a["bound_step_rig"] + 1e-12 for a in rows))
print("arg defect vs first-order e*delta: violations", sum(abs(a["argdef"]) > a["e"] * a["delta"] + 1e-12 for a in rows),
      " max ratio %.3f" % max(abs(a["argdef"]) / (a["e"] * a["delta"]) for a in rows))
print("arg defect vs rigorous e*arcsin(delta): violations", sum(abs(a["argdef"]) > a["e"] * math.asin(a["delta"]) + 1e-12 for a in rows if a["delta"] < 1), " (delta>=1 cases:", sum(a["delta"] >= 1 for a in rows), ")")
r = sorted(a["Lam"] / a["bound1"] for a in rows); print("ratio Lam/first-order: median %.3f max %.3f" % (r[n // 2], r[-1]))
big = sorted(a["Lam"] / a["bound1"] for a in rows if a["minN"] >= 100); print("minN>=100: %d cycles, ratio median %.3f max %.3f" % (len(big), big[len(big) // 2], big[-1]))
print("cycles with minN<=3: %d (minN==1: %d) of %d  -- the regime where the kick bound is nearly vacuous" % (sum(a["minN"] <= 3 for a in rows), sum(a["minN"] == 1 for a in rows), n))
