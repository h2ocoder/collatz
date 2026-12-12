"""Theory check, critical-norm scan, deep cycle search and plots for the
pi-contraction rule family on Z[w].  See explore.py for the rule."""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import *
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from collections import Counter

OUT = os.path.dirname(os.path.abspath(__file__))


def pi_adic(z):
    """v_pi(z) -- how many times pi divides z (z != 0)."""
    v = 0
    while pi_divides(z):
        z = div_pi(z); v += 1
    return v


def collatz_rho(mu):
    """The unique unit rho with 3 | mu + rho  (exists iff pi does not divide mu)."""
    for rho in UNITS:
        s = add(mu, rho)
        if s[0] % 3 == 0 and s[1] % 3 == 0:
            return rho
    return None


# ---------------- A. the three tiers, explained ----------------
print("=== A. Tier theory: class of (mu + rho) decides everything ===")
print("  z = u (mod 3)  =>  mu z + rho u = (mu+rho) u  (mod 3)")
print("  v_pi(mu+rho) = 2 : step lands in 3Z[w] -> >=2 contractions, then random extras (Collatz-like)")
print("  v_pi(mu+rho) = 1 : exactly ONE contraction follows, never more (provable)")
print("  v_pi(mu+rho) = 0 : no contraction follows; pure growth")
MUS = {"2": (2, 0), "2w": (0, 2), "-2": (-2, 0), "2-w": (2, -1), "pi": PI}
print()
print("%6s %4s %12s %21s %9s" % ("mu", "rho", "v_pi(mu+rho)", "predicted drift/step", "observed"))
for name, mu in MUS.items():
    for rho in UNITS:
        s = add(mu, rho)
        v = pi_adic(s) if s != (0, 0) else 99
        if v == 1:
            pred = (math.log(norm(mu)) - math.log(3)) / 2
        elif v == 0:
            pred = math.log(norm(mu))
        else:
            pred = (math.log(norm(mu)) - 2.5 * math.log(3)) / 3.5   # 2 forced + geometric extras
        r = analyse(mu, rho, R=20, verbose=False)
        print("%6s %4s %12d %+21.3f %+9.3f" % (name, UNIT_NAME[rho], v, pred, r["mean_drift"]))

# ---------------- B. critical-norm scan ----------------
print()
print("=== B. Critical scan: Collatz-like rho for each mu, varying N(mu) ===")
print("  heuristic: contracting iff N(mu) < 3^2.5 = %.2f" % 3 ** 2.5)
cands = []
for a in range(-7, 8):
    for b in range(-7, 8):
        mu = (a, b)
        if mu == (0, 0) or pi_divides(mu) or norm(mu) <= 1:
            continue
        cands.append(mu)
by_norm = {}
for mu in sorted(cands, key=lambda m: (norm(m), m)):
    by_norm.setdefault(norm(mu), mu)


def divisions_per_expansion(step, R):
    exp = 0; divs = 0
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0):
                continue
            for _ in range(60):
                if pi_divides(z):
                    divs += 1
                else:
                    exp += 1
                z = step(z)
                if norm(z) > 10 ** 14 or z == (0, 0):
                    break
    return divs / max(exp, 1)


scan = []
print("%6s %8s %4s %7s %8s %6s %7s %9s %5s" % ("N(mu)", "mu", "rho", "cycle", "diverge", "undec", "drift", "divs/exp", "#cyc"))
for N in sorted(by_norm):
    if N > 40:
        break
    mu = by_norm[N]; rho = collatz_rho(mu)
    r = analyse(mu, rho, R=30, verbose=False)
    dpe = divisions_per_expansion(make_rule(mu, rho), 30)
    tot = sum(r["fates"].values()); f = r["fates"]
    scan.append((N, f["cycle"] / tot, r["mean_drift"], dpe))
    print("%6d %8s %4s %6.1f%% %7.1f%% %5.1f%% %+7.3f %9.3f %5d" % (
        N, fmt(mu), UNIT_NAME[rho], 100 * f["cycle"] / tot, 100 * f["diverge"] / tot,
        100 * f["undecided"] / tot, r["mean_drift"], dpe, len(r["cycles"])))


# ---------------- C. deep cycle search ----------------
def deep_search(mu, rho, R, cap=10 ** 15):
    step = make_rule(mu, rho)
    fate = {}            # z -> cycle id or "div"
    cycles = {}          # canonical cycle -> id
    basin = Counter()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z0 = (a, b)
            if z0 == (0, 0) or z0 in fate:
                continue
            path = []; seen = {}; z = z0; res = None
            while True:
                if z in fate:
                    res = fate[z]; break
                if z in seen:
                    cyc = canonical(path[seen[z]:])
                    res = cycles.setdefault(cyc, len(cycles)); break
                if norm(z) > cap:
                    res = "div"; break
                seen[z] = len(path); path.append(z); z = step(z)
            for p in path:
                fate[p] = res
            basin[res] += 1
    return fate, {v: k for k, v in cycles.items()}, basin


print()
print("=== C. Deep cycle search (R=150) ===")
DEEP = {}
for name, mu in {"2": (2, 0), "2-w": (2, -1), "2w": (0, 2)}.items():
    rho = collatz_rho(mu)
    fate, cycles, basin = deep_search(mu, rho, R=150)
    DEEP[name] = (mu, rho, fate, cycles)
    tot = sum(basin.values())
    print()
    print("  mu = %s, rho = %s: %d cycles, diverge %.2f%%, starts %d" % (
        fmt(mu), UNIT_NAME[rho], len(cycles), 100 * basin["div"] / tot, tot))
    for cid, cyc in cycles.items():
        print("    len %2d basin %6.2f%% minnorm %3d: %s%s" % (
            len(cyc), 100 * basin[cid] / tot, norm(cyc[0]),
            " ".join(fmt(z) for z in cyc[:10]), " ..." if len(cyc) > 10 else ""))

# ---------------- D. plots ----------------
# D1: basin maps
fig, axes = plt.subplots(1, 3, figsize=(18, 6))
for ax, (name, (mu, rho, fate, cycles)) in zip(axes, DEEP.items()):
    R = 60
    xs, ys, cs = [], [], []
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            z = (a, b)
            if z == (0, 0):
                continue
            c = to_complex(z); xs.append(c.real); ys.append(c.imag)
            f = fate[z]; cs.append(-1 if f == "div" else f)
    ax.scatter(xs, ys, c=cs, s=6, cmap="tab20", marker="h")
    ax.set_aspect("equal")
    ax.set_title("basins: mu=%s, rho=%s  (%d cycles)" % (fmt(mu), UNIT_NAME[rho], len(cycles)))
    ax.set_xticks([]); ax.set_yticks([])
plt.tight_layout(); plt.savefig(os.path.join(OUT, "basins.png"), dpi=130); plt.close()

# D2: orbit traces -- lattice jumping
fig, axes = plt.subplots(1, 3, figsize=(18, 6))
starts = [(97, 31), (-53, 71), (41, -89)]
for ax, (name, (mu, rho, fate, cycles)) in zip(axes, DEEP.items()):
    step = make_rule(mu, rho)
    for z0, col in zip(starts, ["C0", "C1", "C2"]):
        _, _, n, orbit = run_orbit(step, z0)
        pts = [to_complex(z) for z in orbit[:n + 1]]
        ax.plot([p.real for p in pts], [p.imag for p in pts], "-", color=col, lw=0.7, alpha=0.8)
        ax.plot(pts[0].real, pts[0].imag, "o", color=col, ms=5)
    ax.plot(0, 0, "k+", ms=10); ax.set_aspect("equal")
    ax.set_title("orbits: mu=%s, rho=%s" % (fmt(mu), UNIT_NAME[rho]))
plt.tight_layout(); plt.savefig(os.path.join(OUT, "orbits.png"), dpi=130); plt.close()

# D3: stopping-time landscape for the N=7 rule
mu, rho, fate, cycles = DEEP["2-w"]
step = make_rule(mu, rho); cyc_pts = {z for c in cycles.values() for z in c}
R = 60; xs, ys, ts = [], [], []
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        z = (a, b)
        if z == (0, 0):
            continue
        t = 0
        while z not in cyc_pts and t < 5000:
            z = step(z); t += 1
        c = to_complex((a, b)); xs.append(c.real); ys.append(c.imag); ts.append(t)
fig, ax = plt.subplots(figsize=(8, 7))
sc = ax.scatter(xs, ys, c=ts, s=8, cmap="magma", marker="h"); plt.colorbar(sc, label="steps to cycle")
ax.set_aspect("equal"); ax.set_title("total stopping time, mu=%s, rho=%s" % (fmt(mu), UNIT_NAME[rho]))
ax.set_xticks([]); ax.set_yticks([])
plt.tight_layout(); plt.savefig(os.path.join(OUT, "stopping_time.png"), dpi=130); plt.close()
print()
print("max stopping time in window: %d  mean: %.1f" % (max(ts), sum(ts) / len(ts)))

# D4: critical scan
Ns = [s[0] for s in scan]; conv = [s[1] for s in scan]; dr = [s[2] for s in scan]
fig, ax1 = plt.subplots(figsize=(8, 5))
ax1.plot(Ns, conv, "o-", label="fraction converging"); ax1.set_xlabel("N(mu)"); ax1.set_ylabel("fraction converging")
ax1.axvline(3 ** 2.5, color="gray", ls="--", label="3^2.5 heuristic threshold")
ax2 = ax1.twinx(); ax2.plot(Ns, dr, "s--", color="C3", label="drift / step"); ax2.axhline(0, color="C3", lw=0.5)
ax2.set_ylabel("mean log-norm drift per step")
ax1.legend(loc="center right"); ax1.set_title("Collatz-like rules on Z[w]: contraction vs multiplier norm")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "critical_scan.png"), dpi=130); plt.close()
print("plots written to", OUT)
