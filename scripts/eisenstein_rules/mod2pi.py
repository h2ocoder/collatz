"""Mod-2pi rules on Z[w].  N(2pi) = 12; Z[w]/2pi = F_4 x F_3 (CRT).
Residue classes: 0 | +-2 | pi*{1,w,w2} | six units   (1+2+3+6 = 12).

Rule (policy p, multiplier mu, rotation rho):
    2 | z and pi | z :  z -> z/(2pi)   [policy "both"]   or z/2 ["2first"] or z/pi ["pifirst"]
    2 | z only       :  z -> z/2
    pi | z only      :  z -> z/pi
    coprime          :  z -> mu z + rho u,   u = the unit with z = u (mod 2pi)

Forced contraction after expansion is set by (v_2, v_pi) of (mu + rho), each 0 or 1
since mod 2pi only fixes z to one level in each prime.
"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import (mul, add, neg, norm, fmt, canonical, to_complex, UNITS, UNIT_NAME,
                     PI, PIBAR, pi_divides, div_pi, run_orbit)
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
TWO_PI = mul((2, 0), PI)          # 2 - 2w

def two_divides(z): return z[0] % 2 == 0 and z[1] % 2 == 0
def div2(z): return (z[0] // 2, z[1] // 2)

def mod2pi_key(z):
    """(z mod 2, z mod pi) -- a CRT label of the class mod 2pi."""
    return ((z[0] % 2, z[1] % 2), (z[0] + z[1]) % 3)

UNIT_BY_KEY = {mod2pi_key(u): u for u in UNITS}
assert len(UNIT_BY_KEY) == 6

def make_rule(mu, rho, policy="both"):
    def step(z):
        d2, dp = two_divides(z), pi_divides(z)
        if d2 and dp:
            if policy == "both": return div_pi(div2(z))
            if policy == "2first": return div2(z)
            return div_pi(z)
        if d2: return div2(z)
        if dp: return div_pi(z)
        u = UNIT_BY_KEY[mod2pi_key(z)]
        return add(mul(mu, z), mul(rho, u))
    return step

def tier(mu, rho):
    s = add(mu, rho)
    if s == (0, 0): return (9, 9)
    return (int(two_divides(s)), int(pi_divides(s)))

def deep(step, R, cap=10 ** 15, maxlen=20000):
    fate = {}; cycles = {}; basin = Counter(); nexp = 0; ncon = 0; drift = []
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate: continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate: res = fate[z]; break
                if z in seen: res = cycles.setdefault(canonical(path[seen[z]:]), len(cycles)); break
                if norm(z) > cap or len(path) > maxlen: res = "div"; break
                seen[z] = len(path); path.append(z)
                if two_divides(z) or pi_divides(z): ncon += 1
                else: nexp += 1
                z = step(z)
            for p in path: fate[p] = res
            basin[res] += 1
            if path: drift.append((math.log(max(norm(z), 1)) - math.log(norm(z0))) / len(path))
    return dict(fate=fate, cycles={v: k for k, v in cycles.items()}, basin=basin,
                con_per_exp=ncon / max(nexp, 1), drift=sum(drift) / max(len(drift), 1))

def report(name, mu, rho, policy, R=40, show=5):
    r = deep(make_rule(mu, rho, policy), R)
    tot = sum(r["basin"].values()); dv = r["basin"]["div"] / tot
    print("%-8s mu=%-7s N=%3d rho=%-3s tier(v2,vpi)=%s  converge %5.1f%%  #cycles %3d  con/exp %.2f  drift %+.3f"
          % (policy, fmt(mu), norm(mu), UNIT_NAME[rho], tier(mu, rho), 100 * (1 - dv), len(r["cycles"]),
             r["con_per_exp"], r["drift"]))
    for cid, cyc in sorted(r["cycles"].items(), key=lambda kv: -r["basin"][kv[0]])[:show]:
        print("      len %3d basin %6.2f%% minN %4d  %s" % (len(cyc), 100 * r["basin"][cid] / tot, norm(cyc[0]),
                                                           " ".join(fmt(z) for z in cyc[:9])))
    return r

if __name__ == "__main__":
    # ---- A. tier sweep for mu = 2-w (N=7, the smallest non-unit coprime to 2pi) and mu = 2, 3 ----
    print("=== A. The four tiers (policy both) ===")
    for mu in [(2, -1), (2, 0), (3, 0), (0, 2), (2, 1)]:
        for rho in UNITS:
            report("both", mu, rho, "both", R=25, show=0)
        print()

    # ---- B. critical scan within the fully-forced tier (1,1): mu = -rho mod 2pi ----
    print("=== B. Critical scan, tier (1,1): one representative mu per norm, all three policies ===")
    cands = {}
    for a in range(-9, 10):
        for b in range(-9, 10):
            mu = (a, b)
            if mu == (0, 0) or norm(mu) == 1: continue
            for rho in UNITS:
                if tier(mu, rho) == (1, 1):
                    cands.setdefault(norm(mu), (mu, rho))
    SCAN = {}
    for N in sorted(cands):
        if N > 130: break
        mu, rho = cands[N]
        for policy in ("both", "2first", "pifirst"):
            SCAN[(N, policy)] = report(policy, mu, rho, policy, R=35, show=3 if policy == "both" else 0)
        print()

    # ---- C. plot: convergence vs N(mu) per policy ----
    fig, ax = plt.subplots(figsize=(9, 5))
    for policy, mk in (("both", "o-"), ("2first", "s--"), ("pifirst", "^:")):
        Ns = sorted(N for (N, p) in SCAN if p == policy)
        conv = [1 - SCAN[(N, policy)]["basin"]["div"] / sum(SCAN[(N, policy)]["basin"].values()) for N in Ns]
        ax.plot(Ns, conv, mk, label=policy)
    ax.set_xlabel("N(mu)"); ax.set_ylabel("fraction converging"); ax.set_xscale("log")
    ax.set_title("mod-2pi rules, tier (1,1): convergence vs multiplier norm"); ax.legend()
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "mod2pi_scan.png"), dpi=130); plt.close()

    # ---- D. basins + orbits for N=7 and the largest fully-convergent N ----
    conv_N = [N for (N, p) in SCAN if p == "both" and SCAN[(N, p)]["basin"]["div"] == 0]
    picks = [7, max(conv_N)] if conv_N else [7]
    fig, axes = plt.subplots(2, len(picks), figsize=(7 * len(picks), 13), squeeze=False)
    for col, N in enumerate(picks):
        mu, rho = cands[N]; step = make_rule(mu, rho, "both"); r = SCAN[(N, "both")]
        ax = axes[0][col]; R = 60; xs = []; ys = []; cs = []
        fate = deep(step, R)["fate"]
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                z = (a, b)
                if z == (0, 0): continue
                c = to_complex(z); xs.append(c.real); ys.append(c.imag); f = fate[z]; cs.append(-1 if f == "div" else f)
        ax.scatter(xs, ys, c=cs, s=6, cmap="tab20", marker="h"); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        ax.set_title("mod-2pi basins: mu=%s (N=%d) rho=%s, %d cycles" % (fmt(mu), N, UNIT_NAME[rho], len(r["cycles"])))
        ax = axes[1][col]
        for z0, c in zip([(97, 31), (-53, 71), (41, -89)], ["C0", "C1", "C2"]):
            _, _, n, orbit = run_orbit(step, z0)
            pts = [to_complex(z) for z in orbit[:n + 1]]
            ax.plot([p.real for p in pts], [p.imag for p in pts], "-", color=c, lw=0.7); ax.plot(pts[0].real, pts[0].imag, "o", color=c)
        ax.plot(0, 0, "k+", ms=10); ax.set_aspect("equal"); ax.set_title("orbits")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "mod2pi_basins.png"), dpi=120); plt.close()
    print("plots written")
