"""3D views of the lattice rules.
Panel 1  funnel:  (x, y, log N) along orbits of the convergent mod-3 rule (mu=2) descending to the 18-cycle.
Panel 2  terraces: resonance p31 — several cycles as level loops at constant log N (one division per expansion).
Panel 3  helix:   resonance p31 — (x, y, cumulative angle/2pi) along a quotient cycle; pitch = theta per expansion,
                  holonomy = vertical offset after one quotient period (k/6 of a turn).
"""
import sys, os, math, cmath
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, to_complex, UNITS, run_orbit, pi_divides
from explore import make_rule as make_rule_A
from modulus_scan2 import Prime, Modulus, make_rule
from cycles import sweep_cycles
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa

OUT = os.path.dirname(os.path.abspath(__file__))
def conj(z): return (z[0] - z[1], -z[1])
def xyz_logN(orbit):
    pts = [to_complex(z) for z in orbit]
    return [p.real for p in pts], [p.imag for p in pts], [math.log(max(norm(z), 1)) for z in orbit]

fig = plt.figure(figsize=(21, 7))

# ---- Panel 1: funnel ----
ax = fig.add_subplot(1, 3, 1, projection="3d")
step = make_rule_A((2, 0), (1, 0))
for z0, col in [((97, 31), "C0"), ((-53, 71), "C1"), ((41, -89), "C2"), ((120, -40), "C3")]:
    _, cyc, n, orbit = run_orbit(step, z0)
    xs, ys, zs = xyz_logN(orbit[:n + 1])
    ax.plot(xs, ys, zs, "-", color=col, lw=1.1, alpha=.9)
    ax.scatter(xs[0], ys[0], zs[0], color=col, s=25)
_, cyc, _, _ = run_orbit(step, (1, 0))
xs, ys, zs = xyz_logN(list(cyc) + [cyc[0]])
ax.plot(xs, ys, zs, "k-", lw=2.5, label="18-cycle (floor)")
ax.set_title("Funnel: mod-3 rule, μ = 2\norbits descend in log N to the 18-cycle", fontsize=11)
ax.set_xlabel("Re z"); ax.set_ylabel("Im z"); ax.set_zlabel("log N(z)"); ax.legend(loc="upper left", fontsize=8)
ax.view_init(elev=22, azim=-55)

# ---- Panel 2: terraces at resonance ----
ax = fig.add_subplot(1, 3, 2, projection="3d")
rep = (6, 1); p = Prime("p31", rep); M = Modulus("p31", [p]); mu = conj(rep); stepR = make_rule(M, mu)
cycs, _ = sweep_cycles(M, mu, R=40)
def expansion_points(c): return [z for z in c["cyc"] if M.coprime(z)]
# spread of radii: pick one class per radius band
seen = set(); picked = []
for c in sorted(cycs, key=lambda c: c["minN"]):
    if c["cls"] in seen: continue
    seen.add(c["cls"]); r = math.sqrt(c["minN"])
    if all(abs(r - math.sqrt(q["minN"])) > 4 for q in picked): picked.append(c)
    if len(picked) >= 9: break
for c in picked:
    pts = expansion_points(c); pts = pts + pts[:1]
    xs, ys, zs = xyz_logN(pts)
    ax.plot(xs, ys, zs, "-", lw=1.3, alpha=.95, label="e=%d" % c["e"])
ax.set_title("Terraces: resonance N(μ)=N(p)=31\nexpansion points of 9 cycles — level loops (log N constant to within one kick)", fontsize=11)
ax.set_xlabel("Re z"); ax.set_ylabel("Im z"); ax.set_zlabel("log N(z)"); ax.legend(fontsize=7, loc="upper left", ncol=2)
ax.view_init(elev=14, azim=-60)

# ---- Panel 3: helix with holonomy ----
ax = fig.add_subplot(1, 3, 3, projection="3d")
rho = to_complex(mu) / to_complex(rep); theta = (cmath.phase(rho) / (2 * math.pi)) % 1
def unit_mult(z, w):
    for h in UNITS:
        if mul(h, z) == w: return h
ORD = {(1, 0): 1, (-1, 0): 2, (0, 1): 3, (-1, -1): 3, (0, -1): 6, (1, 1): 6}
def quotient_data(c):
    z0 = c["cyc"][0]; z = z0; eq = 0
    for _ in range(len(c["cyc"])):
        if M.coprime(z): eq += 1
        z = stepR(z); h = unit_mult(z0, z)
        if h is not None: return eq, h
seen = set(); choice = None
for c in sorted(cycs, key=lambda c: -c["minN"]):
    if c["cls"] in seen: continue
    seen.add(c["cls"]); eq, h = quotient_data(c)
    if ORD[h] >= 3 and 2 <= eq <= 20 and c["minN"] > 50: choice = (c, eq, h); break
if choice is None:   # fall back: any nontrivial holonomy
    seen = set()
    for c in sorted(cycs, key=lambda c: -c["minN"]):
        if c["cls"] in seen: continue
        seen.add(c["cls"]); eq, h = quotient_data(c)
        if ORD[h] > 1 and eq >= 2: choice = (c, eq, h); break
c, eq, h = choice
exp_pts = expansion_points(c); exp_pts = exp_pts + exp_pts[:1]
ang = 0.0; angs = [0.0]
for a_, b_ in zip(exp_pts, exp_pts[1:]):
    d = cmath.phase(to_complex(b_)) - cmath.phase(to_complex(a_)); d = (d + math.pi) % (2 * math.pi) - math.pi
    ang += d / (2 * math.pi); angs.append(ang)
xs = [to_complex(z).real for z in exp_pts]; ys = [to_complex(z).imag for z in exp_pts]
ax.plot(xs, ys, angs, "-", lw=1.1, color="C3", alpha=.9)
ax.scatter(xs, ys, angs, s=6, color="C3")
# quotient-period marks: every eq expansions the orbit is a unit multiple of the start -> same radius, stacked
for j in range(0, len(exp_pts), eq):
    ax.scatter([xs[j]], [ys[j]], [angs[j]], s=60, color="k", zorder=5)
ax.plot([xs[j] for j in range(0, len(exp_pts), eq)], [ys[j] for j in range(0, len(exp_pts), eq)], [angs[j] for j in range(0, len(exp_pts), eq)], "k:", lw=0.8)
pitch = (theta - 1) if angs[-1] < 0 else theta
r0 = abs(to_complex(exp_pts[0])); ph0 = cmath.phase(to_complex(exp_pts[0]))
t = [i / 10 for i in range(10 * (len(exp_pts) - 1) + 1)]
ax.plot([r0 * math.cos(ph0 + 2 * math.pi * pitch * s_) for s_ in t], [r0 * math.sin(ph0 + 2 * math.pi * pitch * s_) for s_ in t], [pitch * s_ for s_ in t], "k--", lw=0.6, alpha=.6, label="pure rotation, pitch θ−1 = %.4f" % pitch)
hol = angs[eq]
ax.set_title("Helix: resonance p31, quotient period e_q=%d, holonomy order %d\nz = cumulative turns; black dots every e_q expansions: same point up to a unit,\nstacked by the holonomy %.3f turn ≈ %d/6; full period %d expansions, %d turns"
             % (eq, ORD[h], hol, round(6 * hol), c["e"], round(angs[-1])), fontsize=9.5)
ax.set_xlabel("Re z"); ax.set_ylabel("Im z"); ax.set_zlabel("turns"); ax.legend(fontsize=8, loc="upper left")
ax.view_init(elev=18, azim=-50)
print("helix cycle: e_q=%d h=%s full e=%d minN=%d turns=%.3f holonomy turns=%.4f" % (eq, h, c["e"], c["minN"], angs[-1], hol))

plt.tight_layout(); plt.savefig(os.path.join(OUT, "plot3d.png"), dpi=120)
print("cycle used for helix: e=%d full period %d minN %d, total turns %.4f, 6*turns=%.3f, theta=%.4f" % (c["e"], c["len"], c["minN"], angs[-1], 6 * angs[-1], theta))
print("wrote plot3d.png")
