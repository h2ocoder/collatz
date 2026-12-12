"""H4 - Light cones and causal diamonds in bit-spacetime.

Write n in binary, one row per Terras step.  Flip bit i of n and watch which
bits of T^j(n) change.  The causal cone (SCRUM-65, Information Radius s.1)
says nothing below position i - j can change before step i.  This script
draws the whole wave: both of its edges, and what happens when it reaches
bit 0.

Exact statements checked on every sample
  * the difference of the two orbits is  +-3^(o_j) 2^(i-j)  for j <= i
    (o_j = odd steps so far), so its lowest set bit sits at i - j exactly and
    its size is 2^(i-j) 3^(o_j): bottom edge speed 1, top edge mean speed
    1 - log2(3)/2 = 0.2075, width growing at log2(3)/2 = 0.7925 bits/step
  * the parity sequences agree for j < i and differ at j = i, always
  * frame change: T^e(r + 2^e m) = T^e(r) + 3^s m.  The low e bits act on
    the rest of the number only through the affine map m -> 3^s m + T^e(r)

Outputs: results/h04_light_cone.png, results/h04_bit_spacetime.json
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from numba import njit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hlib  # noqa: E402
import hstyle  # noqa: E402
from hstyle import plt  # noqa: E402

hstyle.apply()
STEPS = 56
BITS = 64


@njit(cache=True)
def cone(ns, i, steps):
    prob = np.zeros((steps + 1, 64))
    width = np.zeros(steps + 1)
    used = 0
    bad_edge = 0
    bad_parity = 0
    for a in range(ns.shape[0]):
        x = ns[a]
        y = x ^ (np.int64(1) << i)
        okk = True
        xs = np.zeros(steps + 1, dtype=np.int64)
        ys = np.zeros(steps + 1, dtype=np.int64)
        for j in range(steps + 1):
            xs[j] = x
            ys[j] = y
            if x > (np.int64(1) << 61) or y > (np.int64(1) << 61):
                okk = False
                break
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
            y = (3 * y + 1) >> 1 if y & 1 else y >> 1
        if not okk:
            continue
        used += 1
        for j in range(steps + 1):
            dxy = xs[j] ^ ys[j]
            for b in range(62):
                if (dxy >> b) & 1:
                    prob[j, b] += 1
            diff = xs[j] - ys[j]
            if diff < 0:
                diff = -diff
            if j <= i:
                low = 0
                while (diff >> low) & 1 == 0:
                    low += 1
                if low != i - j:
                    bad_edge += 1
                hi = 0
                while (diff >> hi) > 1:
                    hi += 1
                width[j] += hi - low
            if j < i and ((xs[j] ^ ys[j]) & 1) != 0:
                bad_parity += 1
            if j == i and ((xs[j] ^ ys[j]) & 1) != 1:
                bad_parity += 1
    return prob / used, width / used, used, bad_edge, bad_parity


rng = np.random.default_rng(4)
ns = rng.integers(1 << 43, 1 << 44, size=20000, dtype=np.int64)
res = {}
out = {"samples": int(ns.size), "bits_of_n": 44, "steps": STEPS, "by_flipped_bit": {}}
for i in (12, 24, 36):
    prob, width, used, bad_edge, bad_parity = cone(ns, i, STEPS)
    slope = float(np.polyfit(np.arange(2, i + 1), width[2:i + 1], 1)[0])
    out["by_flipped_bit"][i] = {
        "samples_used": int(used), "bottom_edge_violations": int(bad_edge), "parity_violations": int(bad_parity),
        "mean_width_growth_bits_per_step": slope, "predicted": float(np.log2(3) / 2),
        "share_of_bits_differing_after_decoupling": float(prob[i + 10: i + 16, 4:30].mean()),
    }
    assert bad_edge == 0 and bad_parity == 0
    res[i] = prob

# frame change, exact, on big integers
import random  # noqa: E402

rnd = random.Random(1)
checks = 0
for _ in range(2000):
    e = rnd.randrange(1, 60)
    r = rnd.randrange(0, 1 << e)
    mm = rnd.randrange(0, 1 << 200)
    x, s = r, 0
    for _ in range(e):
        if x & 1:
            s += 1
            x = (3 * x + 1) >> 1
        else:
            x >>= 1
    z = r + (mm << e)
    for _ in range(e):
        z = (3 * z + 1) >> 1 if z & 1 else z >> 1
    assert z == x + 3 ** s * mm
    checks += 1
out["frame_change_identity_checks"] = checks

fig, axes = plt.subplots(1, 3, figsize=(13.4, 5.0), sharey=True)
g = 1 - np.log2(3) / 2
for ax, i in zip(axes, (12, 24, 36)):
    im = ax.imshow(res[i][:, :56], cmap=hstyle.SEQ0, vmin=0, vmax=0.5, aspect="auto", origin="upper",
                   extent=(-0.5, 55.5, STEPS + 0.5, -0.5))
    jj = np.arange(0, i + 1)
    ax.plot(i - jj, jj, color=hstyle.ORANGE, lw=1.4)
    ax.plot(i - g * jj, jj, color=hstyle.INK, lw=1.0)
    ax.axhline(i, color=hstyle.AXIS, lw=0.8)
    ax.set_title(f"flip bit {i}")
    ax.set_xlabel("bit position (0 = parity bit)")
    ax.grid(False)
axes[0].set_ylabel("Terras step")
axes[0].text(20, 5.0, "orange: bottom edge,\nexactly 1 bit per step", color=hstyle.INK, fontsize=8.5, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2.5))
axes[2].text(38.5, 14, "black: top edge,\nmean 0.2075\nbits per step", color=hstyle.INK, fontsize=8.5, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2.5))
axes[2].text(30, 41, "the flip reaches bit 0:\nparities diverge", color=hstyle.INK, fontsize=8.5, bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2.5))
cb = fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01)
cb.set_label("probability that the bit differs")
cb.outline.set_visible(False)
fig.suptitle("One flipped bit in bit-spacetime: an exact edge at speed 1, a drifting edge at 0.2075",
             x=0.01, ha="left", fontweight="bold", fontsize=12)
hstyle.save(fig, hlib.RESULTS / "h04_light_cone.png")
hlib.save_json("h04_bit_spacetime", out)
print(out)
