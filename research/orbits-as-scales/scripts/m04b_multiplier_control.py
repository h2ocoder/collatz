"""M4b - Multiplier control for the comma comb: the map 5x+1.

T5(n) = (5n+1)/2 for odd n, n/2 for even n.  An odd step is now a pure major third
(5/4, plus an octave) instead of a fifth.  For the n that reach 1,
        k - o*log2(5) - log2(n) = delta5(n) >= 0,
so the same argument gives a comb built on the commas of log2(5): the best small one
is 2^7 / 5^3 = 128/125, the diesis by which three major thirds miss the octave.
If the comb of m04 belongs to the multiplier, total stopping times of same-size
integers under 5x+1 should differ by 0, 7, 14, 21, ... and never by 19.
Most orbits of 5x+1 appear to diverge; only those that reach 1 are used.

Every difference is tabulated.  (A first version stopped at 120 steps and so
overstated every probability by a fifth: 17% of pairs differ by more than that.
An independent review caught it.)
"""
from __future__ import annotations

import math
import time

import numpy as np
from numba import njit

import mlib

t0 = time.time()
L5 = math.log2(5.0)


@njit(cache=True)
def five_tables(N, cap):
    k = np.full(N, -1, dtype=np.int32)
    o = np.zeros(N, dtype=np.int32)
    k[1] = 0
    for n in range(2, N):
        x = np.int64(n)
        j = 0
        oo = 0
        ok = True
        while x != 1:
            if x < n and k[x] >= 0:
                break
            if x < n and k[x] == -2:
                ok = False
                break
            if x & 1:
                if x > cap:
                    ok = False
                    break
                x = (5 * x + 1) >> 1
                oo += 1
            else:
                x >>= 1
            j += 1
            if j > 20000:
                ok = False
                break
        if ok:
            k[n] = j + k[x]
            o[n] = oo + o[x]
        else:
            k[n] = -2
    return k, o


NB = 24
N = 1 << NB
k, o = five_tables(N, np.int64(1) << 59)
reach = k >= 0
J = {"NB": NB, "share_reaching_1": float(reach[2:].mean()),
     "share_reaching_1_top_octave": float(reach[N // 2:].mean())}
n = np.arange(N, dtype=np.float64)
idx = np.nonzero(reach)[0]
idx = idx[idx >= 2]
delta = k[idx] - o[idx] * L5 - np.log2(n[idx])
J["delta5_min"] = float(delta.min())
J["delta5_max"] = float(delta.max())
J["delta5_argmax"] = int(idx[np.argmax(delta)])
dmax = float(delta.max())
print(f"5x+1 below 2^{NB}: {100 * J['share_reaching_1']:.2f}% reach 1 ({100 * J['share_reaching_1_top_octave']:.2f}% in the top octave); "
      f"detuning in [{delta.min():.4f}, {dmax:.4f}] octaves, largest at n = {J['delta5_argmax']}")

# same-size pairs: windows of relative width 2^-6 in the top two octaves
diff = {}
pairs = 0
lo = N // 4
edges = np.round(lo * 2 ** (np.arange(0, 2 * 64 + 1) / 64)).astype(np.int64)
for a, b in zip(edges[:-1], edges[1:]):
    kk = k[a:b]
    kk = kk[kk >= 0]
    if kk.size < 2:
        continue
    h = np.bincount(kk)
    ac = np.correlate(h.astype(np.float64), h.astype(np.float64), mode="full")
    mid = h.size - 1
    for d in range(0, h.size):
        diff[d] = diff.get(d, 0.0) + ac[mid + d] - (kk.size if d == 0 else 0)
    pairs += kk.size * (kk.size - 1)
tot = diff[0] + 2 * sum(v for d, v in diff.items() if d)
assert abs(tot - pairs) < 0.5, (tot, pairs)          # every ordered pair is counted once
P = {d: v / tot for d, v in diff.items()}
# two integers of one window differ in size by at most 1/64 octave, which widens the tolerance by that much
commas = {}
for s in range(0, int(max(diff) / L5) + 3):
    kk_ = round(s * L5)
    if abs(kk_ - s * L5) < dmax + 1 / 64:
        commas[kk_] = s
top = sorted(((p, d) for d, p in P.items() if d), reverse=True)[:14]
J["P_equal"] = P[0]
J["top_differences"] = [{"k": d, "thirds": commas.get(d), "P_each_sign": p, "is_comma_number": d in commas} for p, d in top]
J["mass_on_comma_numbers"] = P[0] + 2 * sum(p for d, p in P.items() if d and d in commas)
J["mass_on_other_differences"] = 2 * sum(p for d, p in P.items() if d and d not in commas)
J["P_19"] = P.get(19, 0.0)
J["P_137"] = P.get(137, 0.0)
J["pairs"] = int(pairs)
J["largest_difference"] = int(max(d for d, v in diff.items() if v > 0))
J["mass_on_differences_of_120_or_more"] = 2 * sum(p for d, p in P.items() if d >= 120)
J["comma_137"] = {"thirds": 59, "137_minus_59_log2_5": 137 - 59 * L5}
J["comma_numbers_below_60"] = sorted(d for d in commas if d < 60)
print(f"P(equal) = {P[0]:.4f}; commonest differences (k, major thirds, P): "
      f"{[(d, commas.get(d), round(p, 4)) for p, d in top]}")
print(f"comma numbers of log2(5) allowed by the detuning range: {J['comma_numbers_below_60']}")
print(f"mass on them: {J['mass_on_comma_numbers']:.5f}; on all other differences: {J['mass_on_other_differences']:.6f}; P(19) = {J['P_19']:.6f}")
print(f"{J['pairs']} ordered pairs; largest difference {J['largest_difference']}; mass on differences of 120 or more: "
      f"{J['mass_on_differences_of_120_or_more']:.4f}; P(137) = {J['P_137']:.4f} each sign "
      f"(5^59 is close to 2^137: 59 major thirds fall {1200 * J['comma_137']['137_minus_59_log2_5']:.1f} cents short of 19 octaves)")
mlib.save_json("m04b_multiplier_control", J)
print(f"done in {time.time() - t0:.0f}s")
