"""Probe 4 figure: Syracuse orbits on the log-circle as helices.

Left: 3-D helix (cos 2 pi x_i, sin 2 pi x_i, step i) for n0 = 27 with the pure rotation by
log2 3 overlaid; the two are visually indistinguishable because the kick is O(1/n).
Middle: cumulative kick  Theta_i - i log2 3 = sum_{j<i} log2(1 + 1/(3 n_j))  for several n0
-- the only thing that distinguishes the orbit from a rigid rotation on the circle; it is tiny
until the orbit reaches small n, and the trivial cycle closes exactly when it equals
k - s log2 3 = 2 - log2 3 = log2(4/3).
Right: the radial coordinate log2 n_i, where all the Collatz content lives (drift -0.415
bits per odd step on average).
Writes bounce_helix.png.
"""
import os, math
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
ALPHA = math.log2(3)


def syracuse_orbit(n):
    """odd elements of the Syracuse orbit from odd n down to 1 (inclusive), with halving counts."""
    xs, ks = [n], []
    while n != 1:
        m = 3 * n + 1; k = 0
        while m % 2 == 0:
            m //= 2; k += 1
        n = m; xs.append(n); ks.append(k)
    return xs, ks


starts = [27, 97, 871, 6171, 77031]
fig = plt.figure(figsize=(17, 5.2))
ax3 = fig.add_subplot(1, 3, 1, projection="3d")
xs, ks = syracuse_orbit(27)
steps = np.arange(len(xs))
ang = np.log2(np.array(xs, dtype=float))              # unwrapped: cumulative rotation incl. halvings? no -- use pure angle
# cumulative rotation Theta_i = sum_{j<i} (alpha + eps_j); the halvings only move the radius
eps = np.array([math.log2(1 + 1 / (3 * n)) for n in xs[:-1]])
Theta = np.concatenate([[0.0], np.cumsum(ALPHA + eps)]) + (math.log2(27) % 1.0)
pure = (math.log2(27) % 1.0) + ALPHA * steps
# continuous helix: interpolate the unwrapped angle between odd steps (rotation by alpha + eps per step)
tt = np.linspace(0, len(xs) - 1, 40 * (len(xs) - 1) + 1)
Theta_c = np.interp(tt, steps, Theta); pure_c = np.interp(tt, steps, pure)
ax3.plot(np.cos(2 * np.pi * Theta_c), np.sin(2 * np.pi * Theta_c), tt, "b-", lw=1.2, label="Syracuse orbit of 27 (angle = log2 n mod 1)")
ax3.plot(np.cos(2 * np.pi * pure_c), np.sin(2 * np.pi * pure_c), tt, "r--", lw=0.8, alpha=.8, label="pure rotation by log2 3")
ax3.scatter(np.cos(2 * np.pi * Theta), np.sin(2 * np.pi * Theta), steps, c=np.log2(np.array(xs, float)), cmap="viridis", s=12)
ax3.set_zlabel("odd step i"); ax3.set_title("n0 = 27: helix on the log2-circle\n(colour = log2 n; pure rotation dashed, overlapping)", fontsize=9)
ax3.legend(fontsize=7, loc="upper left")
ax3.view_init(elev=22, azim=-60)

ax = fig.add_subplot(1, 3, 2)
for n0 in starts:
    xs, ks = syracuse_orbit(n0)
    eps = np.array([math.log2(1 + 1 / (3 * n)) for n in xs[:-1]])
    cum = np.concatenate([[0.0], np.cumsum(eps)])
    ax.plot(np.arange(len(cum)), cum, "-", lw=1.2, label="n0 = %d (%d odd steps, total %.4f)" % (n0, len(xs) - 1, cum[-1]))
ax.axhline(2 - ALPHA, color="k", ls=":", lw=1, label="log2(4/3) = 2 - log2 3: closes the trivial cycle in one step")
ax.set_xlabel("odd step i"); ax.set_ylabel("cumulative kick  Theta_i - i log2 3  (turns)")
ax.set_title("accumulated deviation from rigid rotation\n(kick = log2(1 + 1/(3n)): negligible until n is small)", fontsize=9); ax.legend(fontsize=7)

ax = fig.add_subplot(1, 3, 3)
for n0 in starts:
    xs, ks = syracuse_orbit(n0)
    ax.plot(np.arange(len(xs)), np.log2(np.array(xs, float)), "-", lw=1.1, label="n0 = %d" % n0)
smax = max(len(syracuse_orbit(n0)[0]) for n0 in starts)
ii = np.arange(smax)
ax.plot(ii, math.log2(77031) + (ALPHA - 2) * ii, "k--", lw=1, label="mean drift log2(3/4) per odd step")
ax.set_ylim(bottom=-1)
ax.set_xlabel("odd step i"); ax.set_ylabel("radius  log2 n_i")
ax.set_title("the radial coordinate: where the Collatz content is\n(angle rotates rigidly; radius random-walks down at -0.415 bits/step)", fontsize=9); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "bounce_helix.png"), dpi=125)
print("wrote", os.path.join(OUT, "bounce_helix.png"))
for n0 in starts:
    xs, ks = syracuse_orbit(n0)
    eps = [math.log2(1 + 1 / (3 * n)) for n in xs[:-1]]
    print("  n0=%6d: %3d odd steps, %3d halvings, total kick %.5f turns, max log2 n = %.2f, mean drift %.4f bits/odd step"
          % (n0, len(xs) - 1, sum(ks), sum(eps), math.log2(max(xs)), (0 - math.log2(n0)) / (len(xs) - 1)))
