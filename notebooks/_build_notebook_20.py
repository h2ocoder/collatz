"""Build notebooks/20-hopf-fibration.ipynb.

Run from the repo root: .venv/Scripts/python.exe notebooks/_build_notebook_20.py
Then execute: .venv/Scripts/python.exe -m jupyter nbconvert --to notebook --execute --inplace notebooks/20-hopf-fibration.ipynb
"""
import json
from pathlib import Path

OUT = Path(__file__).parent / "20-hopf-fibration.ipynb"


def md(text: str) -> dict:
    return {"cell_type": "markdown", "metadata": {}, "source": text.splitlines(keepends=True)}


def code(text: str) -> dict:
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": text.splitlines(keepends=True),
    }


cells = []

cells.append(md("""# 20 - Hopf fibration: orbital triples are Hopf images, dropping genera are fibres

The **Hopf fibration** is the map $h: S^3 \\to S^2$ with

$$S^3 = \\{(z_1, z_2) \\in \\mathbb{C}^2 : |z_1|^2 + |z_2|^2 = 1\\}, \\qquad
h(z_1, z_2) = \\bigl(2 z_1 \\bar z_2,\\; |z_1|^2 - |z_2|^2\\bigr) \\in \\mathbb{C} \\times \\mathbb{R} \\cong \\mathbb{R}^3 .$$

Its fibres $h^{-1}(p) = \\{e^{i\\theta}(z_1, z_2)\\}$ are great circles. They are pairwise
**disjoint**, they **fill** $S^3$, and any two of them are **linked exactly once**
(the Hopf link). The fibre through $(z_1, z_2)$ is determined by the ratio $z_1/z_2 \\in \\mathbb{CP}^1$.

**Claim (verified below).** Put the Gaussian embedding $z(n) = n + d\\,i$ (notebook 19) on the
real slice of $S^3$ as $(z_1, z_2) = (n, d)/\\sqrt{n^2 + d^2}$. Then

$$h(z_1, z_2) = \\frac{(2nd,\\; 0,\\; n^2 - d^2)}{n^2 + d^2}$$

is Paper 1's **orbital triple divided by its own hypotenuse**. `orbital_triple(n)` *is* the Hopf
map at $z(n)$, unnormalised. (This is the classical fact that the Hopf map on real points is the
Pythagorean / spinor double-angle parametrisation -- a bridge to standing literature, not a new claim.)

**Consequences.**
1. Each $n$ gets a canonical Hopf fibre, fixed by $n/d$. Distinct ratios give disjoint circles,
   every pair linked once.
2. By the Affine Orbit Structure theorem $d/n \\to 3^s/2^{k-s}$ within a subgroup, so every
   $(k, s)$ subgroup converges onto **one** fibre: the dropping data indexes the fibres.

**Three honest limits, all checked here.**
- Paper 2's *Stopping Circles* are **not** these fibres: they all pass through the origin
  (section 6 shows they are coaxal pencils, the opposite of a fibration).
- The linking number is $1$ for **every** pair. A constant carries no arithmetic information.
- Since $d < n$, every base point lies on an arc of the real locus $\\mathbb{R} \\cup \\{\\infty\\} \\subset \\mathbb{CP}^1$.
  An arc is contractible, so the bundle restricted to the dropping data is **trivial** -- the Hopf
  invariant never enters.
"""))

cells.append(code("""import math
from fractions import Fraction

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from collatz.dropping import dropping_destination, dropping_time, orbital_oddity
from collatz.geometry import orbital_triple, stopping_circle_paper2, stopping_pencil_point
from collatz.stopping import stopping_point
from collatz.embeddings.hopf import (
    LOG2_3,
    dropping_holonomy,
    fiber_phase,
    genus_fiber_base,
    genus_rotation_number,
    hopf_base,
    hopf_fiber,
    hopf_image,
    hopf_map,
    hopf_point,
    hopf_table,
    linking_number,
    stereographic,
    to_clifford_frame,
)

plt.rcParams["figure.dpi"] = 110
"""))

cells.append(md("""## 1. The identity: Hopf map = orbital triple / hypotenuse

Exact check with `Fraction` for every odd $n < 20001$, then a floating-point check that the
*actual* Hopf map applied to the lift at a random phase agrees -- the image must not depend on
where along the fibre we sit.
"""))

cells.append(code("""N = 20001
bad = 0
for n in range(3, N, 2):
    a, b, c = orbital_triple(n)
    x, y, z = hopf_image(n)
    if (x * c, y * c, z * c) != (b, 0, a):
        bad += 1
print(f"odd n in [3, {N}): exact mismatches between c*hopf_image(n) and (b, 0, a) = {bad}")

rng = np.random.default_rng(0)
err = 0.0
for n in rng.integers(3, 10**6, 200):
    want = np.array([float(t) for t in hopf_image(int(n))])
    for ph in rng.uniform(0, 2 * np.pi, 3):
        got = np.array(hopf_map(*hopf_point(int(n), ph)))
        err = max(err, np.abs(got - want).max())
print(f"max |hopf_map(hopf_point(n, phase)) - hopf_image(n)| over random n < 1e6, random phase: {err:.2e}")

print()
for n in (3, 5, 7, 27):
    print(f"n={n:2d}  orbital_triple={orbital_triple(n)}  hopf_image={tuple(str(t) for t in hopf_image(n))}  base n/d={hopf_base(n)}")
"""))

cells.append(md("""## 2. Where the integers land on $S^2$

The $y$-coordinate of `hopf_image` is identically $0$: **every integer sits on the meridian
$y = 0$**, the real locus of $\\mathbb{CP}^1$. And $d < n$ confines them to the arc
$0 < d/n < 1$ of that meridian. The base points cluster at the quantised slopes
$3^s/2^{k-s}$ -- one cluster per $(k, s)$.
"""))

cells.append(code("""df = hopf_table(3, 6000)
df = df[df.n % 2 == 1].reset_index(drop=True)
print(f"{len(df)} odd n; {df[['k', 's']].drop_duplicates().shape[0]} distinct (k, s) classes")

# Is s a function of k in this range?  (Orbital Oddity Conjecture)
s_per_k = df.groupby("k").s.nunique()
print("classes k with more than one s value:", int((s_per_k > 1).sum()), "of", len(s_per_k))

fig = plt.figure(figsize=(12, 5))
ax = fig.add_subplot(1, 2, 1, projection="3d")
u, v = np.mgrid[0 : 2 * np.pi : 40j, 0 : np.pi : 20j]
ax.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color="0.85", linewidth=0.4)
X = 2 * df.n * df.d / (df.n**2 + df.d**2)
Z = (df.n**2 - df.d**2) / (df.n**2 + df.d**2)
sc = ax.scatter(X, np.zeros_like(X), Z, c=df.k, cmap="viridis", s=6)
ax.set_title("hopf_image(n): all on the meridian y = 0")
ax.set_box_aspect((1, 1, 1))
fig.colorbar(sc, ax=ax, shrink=0.6, label="dropping time k")

ax2 = fig.add_subplot(1, 2, 2)
ax2.hist(df.slope, bins=400, color="0.4")
top = df.groupby(["k", "s"]).size().sort_values(ascending=False).head(8)
for (k, s), cnt in top.items():
    m = 3**s / 2 ** (k - s)
    ax2.axvline(m, color="C3", lw=0.8)
    ax2.text(m, ax2.get_ylim()[1] * 0.9, f"({k},{s})", rotation=90, fontsize=7, color="C3", va="top")
ax2.set_xlabel("d / n   (fibre coordinate; asymptotes 3^s / 2^(k-s) in red)")
ax2.set_ylabel("count")
ax2.set_title("base points cluster at the quantised slopes")
plt.tight_layout()
plt.savefig("hopf_base_points.png", bbox_inches="tight")
plt.show()
"""))

cells.append(md("""## 3. The fibres: one great circle per $(k, s)$, pairwise linked once

We apply the unitary $(z_1, z_2) \\mapsto (z_1 - i z_2,\\; z_1 + i z_2)/\\sqrt2$, which carries the
meridian $y=0$ to the equator; the torus swept by all real-ratio fibres becomes the **Clifford
torus** $|z_1| = |z_2| = 1/\\sqrt2$. Stereographic projection from $(0,0,0,1)$ then shows it as a
torus of revolution and the fibres as its **Villarceau circles**. Unitary maps and stereographic
projection preserve fibres and linking numbers.

The grey circles are fibres over the whole real locus (the torus). The coloured circles are the
asymptotic fibres of the most populous $(k, s)$ subgroups. Below the figure: the Gauss linking
integral for every pair -- all $\\pm 1$ -- and a control pair of unlinked circles.
"""))

cells.append(code("""classes = list(df.groupby(["k", "s"]).size().sort_values(ascending=False).head(6).index)

fig = plt.figure(figsize=(9, 8))
ax = fig.add_subplot(projection="3d")
for t in np.linspace(-np.pi / 2, np.pi / 2, 37)[1:-1]:
    circ = stereographic(to_clifford_frame(hopf_fiber(math.tan(t), num=240)))
    ax.plot(*circ.T, color="0.82", lw=0.5)
fibres = {}
for i, (k, s) in enumerate(classes):
    circ = stereographic(to_clifford_frame(hopf_fiber(genus_fiber_base(k, s), num=720)))
    fibres[(k, s)] = circ
    ax.plot(*circ.T, color=f"C{i}", lw=2.2, label=f"(k,s)=({k},{s})  d/n -> {3**s}/{2**(k-s)}")
ax.set_box_aspect((1, 1, 0.6))
ax.set_title("Hopf fibres of the dropping genera on the Clifford torus (stereographic)")
ax.legend(fontsize=8, loc="upper left")
plt.savefig("hopf_fibers_villarceau.png", bbox_inches="tight")
plt.show()

keys = list(fibres)
lk = pd.DataFrame(index=[str(k) for k in keys], columns=[str(k) for k in keys], dtype=float)
for a in keys:
    for b in keys:
        lk.loc[str(a), str(b)] = np.nan if a == b else round(linking_number(fibres[a], fibres[b]), 3)
print("Gauss linking numbers between genus fibres:")
display(lk)

t = np.linspace(0, 2 * np.pi, 400, endpoint=False)
unit_xy = np.stack([np.cos(t), np.sin(t), 0 * t], axis=1)
print("control -- two disjoint coplanar circles:", round(linking_number(unit_xy, unit_xy + [5, 0, 0]), 3))
"""))

cells.append(md("""**Read-off.** Every off-diagonal entry is $\\pm 1$ (sign = orientation) and the control is $0$.
That is the Hopf link, exactly as advertised -- and exactly as *uninformative*: the same number for
every pair, whatever the arithmetic of the two genera.
"""))

cells.append(md("""## 4. Convergence onto the fibre within a subgroup

$d = m n + C$ with $m = 3^s/2^{k-s}$ exactly, so $d/n = m + C/n$: each affine subgroup (each
intercept $C$) approaches its fibre like $1/n$, and $n\\,|d/n - m| = |C|$ is **piecewise constant**
-- the horizontal levels are the Dropping Moduli.
"""))

cells.append(code("""fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, (k, s) in zip(axes, classes[:3]):
    sub = df[(df.k == k) & (df.s == s)]
    m = 3**s / 2 ** (k - s)
    ax.scatter(sub.n, sub.n * (sub.slope - m), s=5, c=sub.intercept, cmap="tab20")
    ax.set_xscale("log")
    ax.set_title(f"(k,s)=({k},{s}):  n*(d/n - {3**s}/{2**(k-s)}) = C")
    ax.set_xlabel("n")
    ax.set_ylabel("intercept C")
plt.tight_layout()
plt.savefig("hopf_slope_convergence.png", bbox_inches="tight")
plt.show()

print("distinct intercepts per (k, s):")
print(df.groupby(["k", "s"]).intercept.nunique().loc[classes].to_string())
"""))

cells.append(md("""## 5. Phase along the fibre: holonomy of the dropping step

The real slice gives every $n$ phase $0$ -- a trivial section, which exists because the base
points fill a contractible arc. To ask about *motion along* the fibre we must **choose** a lift.
We use the multiplicative phase $\\varphi(n) = \\{\\log_2 n\\}$ (the same circle the Sturmian /
three-distance analysis lives on). The dropping step $n \\mapsto d$ then rotates the phase by

$$\\{\\log_2(d/n)\\} = \\{\\log_2 m + \\log_2(1 + C/(mn))\\} \\;\\longrightarrow\\; \\{s \\log_2 3\\}.$$

So the **rotation number of the $(k,s)$ fibre is $\\{s\\log_2 3\\}$**: $s$ steps of the irrational
rotation by $\\log_2 3$, with finite-$n$ correction $\\approx C/(m n \\ln 2)$. This is the affine law
re-expressed on the circle, not new information -- but it is where the Hopf picture touches the
rotation-by-$\\log_2 3$ machinery.
"""))

cells.append(code("""rot = pd.DataFrame({"(k,s)": [str(c) for c in classes],
                    "rotation number {s log2 3}": [genus_rotation_number(*c) for c in classes]})
print(rot.to_string(index=False))

fig, ax = plt.subplots(figsize=(8, 4))
sub = df[df.n > 100]
ax.scatter(sub.n, sub.residual * sub.n, s=4, c=sub.intercept, cmap="tab20", label="n * (holonomy - rotation number)")
pred = sub.intercept / (sub.asymptotic_slope * math.log(2))
ax.scatter(sub.n, pred, s=1, color="k", alpha=0.3, label="C / (m ln 2)")
ax.set_xscale("log")
ax.set_xlabel("n")
ax.set_ylabel("n * residual")
ax.set_title("holonomy residual is the intercept: n*(hol - rot) -> C/(m ln 2)")
ax.legend(fontsize=8)
plt.savefig("hopf_holonomy.png", bbox_inches="tight")
plt.show()
print("max |n*residual - C/(m ln 2)| for n > 100:", float((sub.residual * sub.n - pred).abs().max()))
"""))

cells.append(md("""## 6. Paper 2's Stopping Circles: pencils, not fibres

$\\text{StoppingCircle}_n$ is the circle through $(0,0)$, $S(n) = (d-n, d)$, $(0, d)$ and $(d-n, 0)$
-- i.e. the circle with **diameter** $[0, S(n)]$: centre $S/2$, radius $|S|/2$.

Within a Stopping Modulus, $d = mn + C$ makes $S(n) = ((m-1)n + C,\\; mn + C)$ affine in $n$, so the
stopping points are collinear on a line $L$. Thales: a point $P$ lies on the circle with diameter
$[0, S]$ iff $P \\cdot (P - S) = 0$. Take $F$ = foot of the perpendicular from the origin to $L$;
then $F \\cdot (S - F) = 0$ for **every** $S \\in L$. Hence

> **every Stopping Circle of a Stopping Modulus passes through the origin *and* a second fixed
> point $F$**: the family is a coaxal (elliptic) pencil.

For Stopping Class 3 ($m = 3/4$, $C = 1/4$) the line is $3x + y = 1$ and $F = (3/10, 1/10)$.
That is the "strong relationship" seen in Figure 7 of the paper. It is the opposite of a Hopf
fibration -- these circles all meet, twice -- but it is the exact geometry of their overlap.

`stopping_circle_paper2(n)` and `stopping_pencil_point(n)` compute these exactly.
"""))

cells.append(code("""# Exact check: F depends only on the subgroup (m, C), and lies on every circle of it.
rows = []
for n in range(3, 3000, 2):
    (cx, cy), r2 = stopping_circle_paper2(n)
    F = stopping_pencil_point(n)
    on_circle = (F[0] - cx) ** 2 + (F[1] - cy) ** 2 == r2
    k, s = dropping_time(n), orbital_oddity(n)
    m = Fraction(3**s, 2 ** (k - s))
    C = Fraction(dropping_destination(n)) - m * n
    rows.append({"n": n, "k": k, "s": s, "C": C, "F": F, "on_circle": on_circle, "radius": math.sqrt(r2)})
sc = pd.DataFrame(rows)
print("F on its own circle, exactly:", sc.on_circle.all())
print("distinct F per subgroup (k, s, C) -- should all be 1:", sc.groupby(["k", "s", "C"]).F.nunique().max())
print("Stopping Class 3 pencil point F =", stopping_pencil_point(5))

fig, axes = plt.subplots(1, 2, figsize=(13, 6))
ax = axes[0]
theta = np.linspace(0, 2 * np.pi, 400)
for n in [5, 9, 13, 17, 21, 25, 29, 33]:
    (cx, cy), r2 = stopping_circle_paper2(n)
    r = math.sqrt(r2)
    ax.plot(float(cx) + r * np.cos(theta), float(cy) + r * np.sin(theta), lw=1, label=f"n={n}")
    S = stopping_point(n)
    ax.plot(*S, "k.", ms=4)
F = stopping_pencil_point(5)
ax.plot(0, 0, "ro"); ax.plot(float(F[0]), float(F[1]), "ro")
ax.annotate("origin", (0, 0), xytext=(-3, -2), fontsize=8)
ax.annotate(f"F = ({F[0]}, {F[1]})", (float(F[0]), float(F[1])), xytext=(1, -1.5), fontsize=8)
xs = np.linspace(-12, 2, 10); ax.plot(xs, 1 - 3 * xs, "k--", lw=0.6, label="3x + y = 1")
ax.set_aspect("equal"); ax.set_xlim(-14, 8); ax.set_ylim(-4, 26)
ax.set_title("Stopping Class 3: a coaxal pencil through 0 and F")
ax.legend(fontsize=7, ncol=2)

# Circle space: a circle = point (cx, cy, r).  Through-the-origin circles lie ON the cone r = |c|.
ax = axes[1]
ax.remove(); ax = fig.add_subplot(1, 2, 2, projection="3d")
big = sc[sc.n < 400]
cxs = np.array([float(stopping_circle_paper2(n)[0][0]) for n in big.n])
cys = np.array([float(stopping_circle_paper2(n)[0][1]) for n in big.n])
p = ax.scatter(cxs, cys, big.radius, c=big.k, cmap="viridis", s=8)
uu, rr = np.meshgrid(np.linspace(0, 2 * np.pi, 40), np.linspace(0, big.radius.max(), 10))
ax.plot_wireframe(rr * np.cos(uu), rr * np.sin(uu), rr, color="0.85", lw=0.4)
ax.set_xlabel("centre x"); ax.set_ylabel("centre y"); ax.set_zlabel("radius")
ax.set_title("circle space (cx, cy, r): all Stopping Circles on the cone r = |centre|")
fig.colorbar(p, ax=ax, shrink=0.5, label="stopping time k")
plt.tight_layout()
plt.savefig("stopping_circle_pencil.png", bbox_inches="tight")
plt.show()
"""))

cells.append(md("""**Circle space.** A circle in the plane is a point $(c_x, c_y, r)$ (the cyclographic /
Laguerre model; the Möbius-invariant version is a point of de Sitter space in $\\mathbb{R}^{3,1}$).
Two circles intersect iff $|r_1 - r_2| \\le |c_1 - c_2| \\le r_1 + r_2$. Because every Stopping
Circle passes through the origin, all of them lie **on the light cone** $r = |c|$ of the origin, and
each Stopping Modulus traces one branch of a hyperbola on that cone (the vertical plane over $L$ cut
with the cone). That is the honest "location in hyperspace" of these circles: a discrete set on a
cone, sliced into conics by the moduli -- not a set of disjoint linked fibres.

Note also that $S(n) = (d - n, d)$ and $z(n) = (n, d)$ are the same lattice point in two bases
($\\begin{pmatrix}-1 & 1\\\\ 0 & 1\\end{pmatrix}$, unimodular): Paper 2's Stopping Point is Paper 1's
Gaussian vector after a shear. Radii: $|S|^2 = (n-d)^2 + d^2$ versus $|z|^2 = n^2 + d^2$.
"""))

cells.append(md("""## 7. Pythagorean lifts: when is the real-slice lift a *rational* point of $S^3$?

$(n, d)/\\sqrt{c}$ is rational iff $c = n^2 + d^2$ is a perfect square, i.e. $(n, d(n))$ is a
Pythagorean leg pair. Notebook 19 found none below 20000 and called them sparse. In fact, within a
subgroup with $p = 3^s$, $q = 2^{k-s}$, $c = Cq$ and $D = p^2 + q^2$,

$$n^2 + d^2 = \\square \\iff X^2 - D Y^2 = -(cq)^2, \\qquad X = Dn + pc,$$

a Pell-type equation whose solutions are unit-orbits; the class condition is periodic along each
orbit, so every class has **either none or infinitely many** Pythagorean lifts. $D$ is a square only
for $\\text{Set}_3$ (the 3-4-5 fibre: $3^2 + 4^2 = 5^2$), and that class is provably empty. Solving the
Pell equations (`scripts/pythagorean_lifts/rational_lift_decide.py`) exhibits the smallest lift:

> $n = 241{,}145{,}955 \\in \\text{Set}_6$, $d = (9n+5)/16 = 135{,}644{,}600$, $n^2 + d^2 = 276{,}678{,}205^2$.

Below: exact verification of that example, the two hand congruences (odd $n$ needs $4 \\mid d$ and
$3 \\mid n$), and a brute-force confirmation that nothing smaller exists below $3\\cdot10^6$ (the
full search to $3\\cdot10^8$ was run offline: one hit).
"""))

cells.append(code("""n = 241145955
d = dropping_destination(n)
c = n * n + d * d
r = math.isqrt(c)
print(f"n = {n}, d = {d}, (9n+5)/16 = {(9*n+5)//16}, k = {dropping_time(n)}, s = {orbital_oddity(n)}")
print(f"n^2 + d^2 = {c} = {r}^2 ? {r*r == c}")
print(f"orbital triple {orbital_triple(n)}; hypotenuse is a perfect square: {math.isqrt(orbital_triple(n)[2])**2 == orbital_triple(n)[2]}")
print(f"hopf_base(n) = n/d = {hopf_base(n)} = {float(hopf_base(n)):.6f}; Set_6 asymptote 16/9 = {16/9:.6f}")

def dest_fast(x):
    y = x
    while y >= x:
        y = y // 2 if y % 2 == 0 else 3 * y + 1
    return y

hits = []
for m in range(3, 3_000_000, 2):
    dm = dest_fast(m)
    if dm % 4 != 0 or m % 3 != 0:   # necessary congruences
        continue
    cc = m * m + dm * dm
    rr = math.isqrt(cc)
    if rr * rr == cc:
        hits.append(m)
print("Pythagorean lifts among odd n < 3e6:", hits)
print("Set_3 has none: 25n^2 + 6n + 1 = y^2 has no solution with n >= 1 (see Lean: set3_no_lift)")
"""))

cells.append(md("""## 8. What stands

1. **Identity (exact).** `orbital_triple(n)` is the Hopf map at the Gaussian lift of $n$, times
   the hypotenuse. Classical (Hopf map on real points = Pythagorean parametrisation); new only in
   that it is now wired to the dropping data.
2. **Fibres indexed by genus (exact + asymptotic).** The fibre of $n$ is fixed by $n/d$; each
   $(k, s)$ subgroup converges onto the fibre over $2^{k-s}/3^s$, at rate $C/n$ with the Dropping
   Modulus as the level. Distinct genera, disjoint circles, every pair linked once.
3. **Linking carries no information.** It is $1$ for every pair.
4. **The bundle is trivial where the arithmetic lives.** Base points fill a contractible arc of
   the real meridian; a global section exists; the Hopf invariant is invisible from dropping data.
5. **Holonomy = affine law.** With the multiplicative lift, one dropping step rotates the fibre
   phase by $\\{s \\log_2 3\\}$ + $C/(mn\\ln 2)$. This is the Sturmian rotation, re-expressed.
6. **Stopping Circles are pencils.** Each Stopping Modulus is a coaxal pencil through $0$ and a
   fixed $F$; in circle space they sit on the light cone of the origin. The opposite of a fibration.

**Open (the only place new information could sit):** a genuinely *complex* lift -- a canonical
second Gaussian coordinate so that base points leave the real meridian. Then the arc is no longer
contractible, sections can fail to exist, and the Hopf invariant could obstruct something.
Candidates: $(z_1, z_2) = (z(n), z(d))$ (two-step embedding), or Eisenstein + Gaussian lenses paired.
"""))

nb = {
    "cells": cells,
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.12"},
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

OUT.write_text(json.dumps(nb, indent=1), encoding="utf-8")
print(f"Wrote {OUT}")
