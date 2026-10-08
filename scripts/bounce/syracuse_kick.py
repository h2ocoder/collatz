"""Probe 1: the Syracuse map as a perturbed rotation on the log-circle ("bouncy ball").

S(n) = (3n+1)/2^k on odd n.  With x = log2(n) mod 1 (the log-circle):

    x' = x + log2(3) + eps(n)   (mod 1),      eps(n) = log2(1 + 1/(3n)) > 0.

This is an exact identity (the 2^k is an integer shift of log2 and drops out mod 1), so
the circle part of the dynamics is a rigid rotation by alpha = log2 3 plus a one-sided
kick of size ~ 1/(3 n ln 2).  All the Collatz content is in the radial coordinate
log2(n) (integer part), which moves by alpha + eps(n) - k.

This script, on all odd n < 10^6:
  * checks the identity numerically (max |measured - predicted| kick),
  * measures the kick distribution: mean, rms, max, and the scaling exponent of the
    binned mean kick vs n (expected -1),
  * measures the "lattice-unit" kick 1/2^k (the +1 after the halvings): mean 1/3,
    rms sqrt(1/7) = 0.378 -- to compare with the Eisenstein resonance kick c/p,
    kappa_rms = 0.35-0.38 (scripts/eisenstein_rules/README.md),
  * measures the radial drift log2(S(n)/n): mean k -> 2, mean drift -> log2(3/4),
and writes kick_distribution.png.
"""
import os, math
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
N = 10**6
ALPHA = math.log2(3)

n = np.arange(1, N, 2, dtype=np.int64)
t = 3 * n + 1
k = np.zeros_like(n)
while True:
    even = (t & 1) == 0
    if not even.any():
        break
    t[even] >>= 1
    k[even] += 1
S = t                                            # S(n), odd
nf = n.astype(float)

x = np.log2(nf) % 1.0
xp = np.log2(S.astype(float)) % 1.0
meas = (xp - x - ALPHA) % 1.0
meas = np.where(meas > 0.5, meas - 1.0, meas)    # centred measured kick
eps = np.log2(1.0 + 1.0 / (3.0 * nf))            # predicted kick
print("=== identity check: x' - x - log2 3 (mod 1) vs log2(1 + 1/(3n)), odd n < 1e6 ===")
print("  max |measured - predicted| = %.3e   (float64 noise level)" % np.max(np.abs(meas - eps)))
print("  all measured kicks positive: %s" % bool((meas > 0).all()))

print("\n=== kick distribution over odd n < 1e6 ===")
print("  mean eps = %.4e   rms eps = %.4e   max eps = %.4f (at n=1: log2(4/3))   min eps = %.3e"
      % (eps.mean(), math.sqrt((eps ** 2).mean()), eps.max(), eps.min()))
# analytic mean: (1/(2 ln2)) * sum_{odd n<N} 1/(3n) * (2/N) ~ (ln N + gamma + ln 2)/(2 * 3 ln 2) * (2/N)/... just compare to the Riemann-sum proxy
proxy = (1.0 / (3.0 * nf * math.log(2))).mean()
print("  mean of 1/(3 n ln 2) over the same n = %.4e  (ratio eps/proxy = %.4f; <1 because log2(1+u) < u/ln2)" % (proxy, eps.mean() / proxy))

# scaling exponent: binned mean kick vs n (log bins)
edges = np.logspace(1, 6, 11)
centres, means = [], []
for a, b in zip(edges[:-1], edges[1:]):
    sel = (nf >= a) & (nf < b)
    if sel.sum() < 10:
        continue
    centres.append(math.sqrt(a * b)); means.append(eps[sel].mean())
centres = np.array(centres); means = np.array(means)
slope, icpt = np.polyfit(np.log(centres), np.log(means), 1)
print("  scaling: binned mean eps ~ n^%.4f  (expected -1; exact kick is 1/(3 n ln 2) + O(1/n^2))" % slope)
print("  n * eps(n) * 3 ln 2  ->  at n=1: %.4f, n=101: %.5f, n=10^5+1: %.7f  (-> 1)"
      % (eps[0] * 3 * math.log(2), eps[50] * 101 * 3 * math.log(2), eps[50000] * 100001 * 3 * math.log(2)))

print("\n=== lattice-unit kick 1/2^k and drift ===")
kick_lat = 2.0 ** (-k.astype(float))
print("  P(k=j) for j=1..6: %s   (geometric 2^-j)" % ", ".join("%.4f" % ((k == j).mean()) for j in range(1, 7)))
print("  mean k = %.5f (theory 2)" % k.mean())
print("  mean kick 1/2^k = %.5f (theory 1/3),  rms = %.5f (theory sqrt(1/7) = %.5f)"
      % (kick_lat.mean(), math.sqrt((kick_lat ** 2).mean()), math.sqrt(1 / 7)))
drift = np.log2(S.astype(float) / nf)
print("  radial drift log2(S(n)/n): mean = %.5f  (theory log2 3 - 2 = %.5f; + mean eps = %.5f)"
      % (drift.mean(), ALPHA - 2, ALPHA - 2 + eps.mean()))
print("  multiplier 3/2^k: geometric mean = %.5f (= 2^drift; Eisenstein resonance |mu/p| = 1 exactly)" % (2 ** (drift - eps).mean()))
print("  kick sign: Collatz eps > 0 always (one-sided, angle creeps forward); Eisenstein c(-z) = -c(z) (mean zero).")

# ---- figure
fig, axes = plt.subplots(1, 3, figsize=(16, 4.6))
ax = axes[0]
sub = np.random.default_rng(0).choice(len(n), 20000, replace=False)
ax.loglog(nf[sub], eps[sub], ".", ms=1.5, alpha=.4, label="measured kick  x' - x - log2 3  (mod 1)")
nn = np.logspace(0, 6, 200)
ax.loglog(nn, 1 / (3 * nn * math.log(2)), "r-", lw=1, label="1/(3 n ln 2)")
ax.loglog(centres, means, "ks", ms=4, label="binned mean, slope %.3f" % slope)
ax.set_xlabel("odd n"); ax.set_ylabel("kick (turns of the log2-circle)"); ax.set_title("Syracuse kick vs n"); ax.legend(fontsize=8)
ax = axes[1]
ax.hist(k, bins=np.arange(0.5, 21.5, 1), density=True, alpha=.6, label="P(k) over odd n < 1e6")
ax.plot(np.arange(1, 21), 2.0 ** -np.arange(1, 21), "r.", label="2^-k")
ax.set_yscale("log"); ax.set_xlabel("k = halvings after 3n+1"); ax.set_ylabel("probability"); ax.set_title("radial step: mean k = %.3f, drift %.3f bits" % (k.mean(), drift.mean())); ax.legend(fontsize=8)
ax = axes[2]
vals = kick_lat
ax.hist(vals, bins=np.logspace(-6, 0, 40), density=True, alpha=.6)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("lattice kick 1/2^k"); ax.set_ylabel("density")
ax.set_title("kick in integer units: mean %.3f, rms %.3f\n(Eisenstein c/p: rms 0.35-0.38, README)" % (vals.mean(), math.sqrt((vals ** 2).mean())))
plt.tight_layout(); plt.savefig(os.path.join(OUT, "kick_distribution.png"), dpi=120)
print("\nwrote", os.path.join(OUT, "kick_distribution.png"))
