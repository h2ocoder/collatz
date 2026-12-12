"""hex_angle_conservation.py -- does the Family-A orbit conserve its angle modulo 30 degrees?

Mechanism proposed for the angular structure of T found in hex_factorisation_fate_diag2/3.py: the expansion
z -> 2z + u changes the direction of z by O(1/|z|) and a division by pi rotates by exactly -30 degrees, so the angle
of z modulo 30 degrees should be carried along the orbit until the orbit is small, and T should then depend on
that angle through the final approach to the 18-cycle (which lies on the twelve-ray star).

Check, R = 400, Family A mu = 2, rho = 1: for every unit class with N(z) >= 2000, the angle of z mod 30 (folded to
[0, 15] by conjugation, which is a symmetry of the rule) against the same quantity for the first orbit point with
N < N_cut (N_cut = 2000, 500, 100), and against the number of further steps from there to the cycle.  Reported:
circular correlation (Pearson on the folded angles), the median |difference|, and eta^2 of the remaining steps on
1-degree bins of the start angle vs of the arrival angle.
"""
import sys, os, math, json
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import make_rule, norm, to_complex
import hex_factorisation_fate as H

R = 400
step = make_rule((2, 0), (1, 0))
z = (1, 0); cyc = [z]
while True:
    z = step(z)
    if z == (1, 0): break
    cyc.append(z)
T, PK = H.sweep_T(step, cyc, R)
def fold(zc):
    th = math.degrees(math.atan2(zc.imag, zc.real)) % 30.0
    return min(th, 30.0 - th)
res = {}
pts = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and norm((a, b)) >= 2000 and norm((a, b)) <= 3 * R * R // 4]
rng = np.random.default_rng(1); sel = rng.choice(len(pts), 20000, replace=False); pts = [pts[i] for i in sel]
for Ncut in (2000, 500, 100):
    a0 = []; a1 = []; rest = []
    for z0 in pts:
        z = z0; k = 0
        while norm(z) >= Ncut: z = step(z); k += 1
        a0.append(fold(to_complex(z0))); a1.append(fold(to_complex(z))); rest.append(T[z])
    a0 = np.array(a0); a1 = np.array(a1); rest = np.array(rest, float)
    d = np.abs(a0 - a1)
    b0 = np.minimum((a0 // 1.0).astype(int), 14); b1 = np.minimum((a1 // 1.0).astype(int), 14)
    e0 = H.eta2(rest, b0); e1 = H.eta2(rest, b1); base = 14 / (len(rest) - 1)
    res[str(Ncut)] = dict(n=len(pts), corr_folded_angles=float(H.corr(a0, a1)), median_abs_diff_deg=float(np.median(d)), frac_within_1deg=float((d < 1).mean()),
                          eta2_rest_on_start_angle=float(e0), eta2_rest_on_arrival_angle=float(e1), eta2_baseline=float(base), mean_rest=float(rest.mean()))
    print("N_cut %5d: corr(start angle, arrival angle) = %.3f, median |diff| = %.2f deg, within 1 deg: %.1f%%; remaining steps mean %.1f: eta2 on start angle %.4f, on arrival angle %.4f (baseline %.4f)"
          % (Ncut, res[str(Ncut)]["corr_folded_angles"], res[str(Ncut)]["median_abs_diff_deg"], 100 * res[str(Ncut)]["frac_within_1deg"], rest.mean(), e0, e1, base))
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hex_angle_conservation.json"), "w"), indent=1)
