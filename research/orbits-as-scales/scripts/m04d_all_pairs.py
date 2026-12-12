"""M4d - The comb, checked on every pair (not on sampled windows).

For a < b that both reach 1, with sigma = Terras steps and O = odd steps,

    sigma(a) - sigma(b) - (O(a) - O(b)) * log2(3) = log2(a/b) + delta(a) - delta(b),

and 0 <= delta <= DMAX = delta(993) = 0.32555 (Roosendaal's bound, verified here
below 2^28).  So the signed difference k = sigma(a) - sigma(b) must satisfy, for
some integer s,

    -DMAX - log2(b/a)  <=  k - s*log2(3)  <=  DMAX - log2(b/a).

If the two sizes are equal this is |k - s*log2(3)| <= DMAX: the comma numbers.
A difference in size shifts the window down by that difference.  For all pairs
with b <= r*a together, the union of the windows is

    -DMAX - log2(r)  <=  k - s*log2(3)  <=  DMAX,                        (*)

and (*) is what this script tests, because the histogram keeps only k.  That no
pair violates (*) follows from the bound on delta; the scan's own content is
which allowed differences occur, and how often.

A. Every pair a < b < 2^28 with b <= 1.001*a and with b <= 1.01*a is tabulated
   (3.6e13 and 3.6e14 pairs).  Reported: violations of (*) (there must be none)
   and the differences that are not equal-size comma numbers, which (*) lets in
   once the sizes differ enough.
B. The gap in the detuning: which integers have 0.0146 < delta < 0.0931.

An earlier version of the note claimed that integers within 1% of each other
never differ by 6 steps.  That was wrong: 32217481 (82 steps) and
32538624 = 993 * 2^15 (76 steps) differ in size by 0.997%.  An independent review
found the pair; this script is the exhaustive check that replaced the claim.
About four minutes on four cores.
"""
from __future__ import annotations

import math
import time

import numpy as np
from numba import njit, prange

import mlib

TH = mlib.THETA
NB = 28
t0 = time.time()
sig16, odd16 = mlib.load_tables(NB)
sig = np.ascontiguousarray(sig16).astype(np.int32)
N = sig.size
VMAX = int(sig.max()) + 1
DMAX = float(sig[993] - odd16[993] * TH - math.log2(993))
J = {"NB": NB, "delta_max": DMAX}


@njit(parallel=True, nogil=True)
def scan(sig, bounds, rnum, rden, VMAX):
    """hist[k + VMAX] = number of pairs a < b, b*rden <= a*rnum, lo <= b < hi, with sigma(a) - sigma(b) = k."""
    nch = bounds.size - 1
    out = np.zeros((nch, 2 * VMAX + 1), dtype=np.int64)
    for c in prange(nch):
        lo, hi = bounds[c], bounds[c + 1]
        cnt = np.zeros(VMAX, dtype=np.int64)
        a0 = (lo * rden + rnum - 1) // rnum
        vmin = VMAX
        vmax = -1
        for a in range(a0, lo):
            v = sig[a]
            cnt[v] += 1
            if v < vmin:
                vmin = v
            if v > vmax:
                vmax = v
        h = out[c]
        for b in range(lo, hi):
            while a0 * rnum < b * rden:
                cnt[sig[a0]] -= 1
                a0 += 1
            sb = sig[b]
            for v in range(vmin, vmax + 1):
                cv = cnt[v]
                if cv:
                    h[v - sb + VMAX] += cv
            cnt[sb] += 1
            if sb < vmin:
                vmin = sb
            if sb > vmax:
                vmax = sb
    return out


def nearest(k):
    """(s, k - s*theta) for the s that brings k - s*theta closest to the allowed band."""
    best = None
    for s in (math.floor(k / TH), math.floor(k / TH) + 1):
        x = k - s * TH
        # distance outside [-DMAX, DMAX]; on the low side the size difference can pay for it
        need = max(0.0, -DMAX - x) if x <= DMAX else math.inf
        if best is None or need < best[2]:
            best = (s, x, need)
    return best


LO = 2                      # every b from 2 up: nothing is left out
bounds = np.unique(np.round(LO * 2 ** (np.arange(0, (NB - 1) * 16 + 1) / 16)).astype(np.int64))
bounds[-1] = N
assert bounds[0] == LO
J["pairs_start_at_b"] = LO
for name, rnum, rden in (("1.001", 1001, 1000), ("1.01", 101, 100)):
    H = scan(sig, bounds, rnum, rden, VMAX).sum(axis=0)
    lam = math.log2(rnum / rden)
    ks = [int(k) for k in np.nonzero(H)[0] - VMAX]
    violations, extra = [], []
    for k in ks:
        s, x, need = nearest(k)
        if need > lam:
            violations.append(k)
        elif need > 0:
            extra.append({"k": k, "fifths": s, "k_minus_s_log2_3": x, "pairs": int(H[k + VMAX]),
                          "needs_size_ratio_above": 2 ** need})
    allowed_unused = [k for k in range(-VMAX, VMAX + 1)
                      if 0 < nearest(k)[2] <= lam and H[k + VMAX] == 0 and abs(k) <= max(abs(q) for q in ks)]
    small = {str(k): int(H[k + VMAX] + H[-k + VMAX]) for k in range(1, 19)}
    J[f"ratio_{name}"] = {
        "pairs": int(H.sum()), "distinct_signed_differences": len(ks),
        "violations_of_the_bound": violations,
        "differences_that_are_not_equal_size_commas": extra,
        "allowed_by_the_wider_tolerance_but_absent": allowed_unused,
        "pair_counts_for_differences_1_to_18": small,
        "absent_among_1_to_18": [int(k) for k, v in small.items() if v == 0],
    }
    print(f"size ratio <= {name}: {H.sum():.4g} pairs below 2^{NB}; {len(ks)} distinct signed differences; "
          f"violations of the bound: {violations}", flush=True)
    print("   not equal-size comma numbers (sigma(smaller) - sigma(larger), pairs, needs ratio above): "
          + "; ".join(f"{e['k']}: {e['pairs']:,} ({e['needs_size_ratio_above']:.5f})" for e in extra), flush=True)
    print(f"   absent among 1..18: {J[f'ratio_{name}']['absent_among_1_to_18']}; allowed by the wider tolerance but absent: {allowed_unused}"
          f"   [{time.time() - t0:.0f}s]", flush=True)

# the difference 6: every pair has b = 993 * 2^j
six = []
for j in range(0, NB):
    b = 993 << j
    if b >= N:
        break
    lo = -(-b * 100 // 101)
    hit = np.nonzero(sig[lo:b] == sig[b] + 6)[0]
    if hit.size:
        six.append({"j": j, "b": b, "pairs": int(hit.size), "smallest_a": int(lo + hit[0]), "largest_a": int(lo + hit[-1])})
a, b = six[0]["largest_a"], six[0]["b"]
J["difference_6"] = {
    "pairs_with_b_993_times_power_of_2": int(sum(e["pairs"] for e in six)),
    "pairs_in_all": int(J["ratio_1.01"]["pair_counts_for_differences_1_to_18"]["6"]),
    "by_j": six,
    "smallest_example": {"a": a, "sigma_a": int(sig[a]), "odd_a": int(odd16[a]), "b": b, "sigma_b": int(sig[b]),
                         "odd_b": int(odd16[b]), "b_over_a": b / a,
                         "delta_a": float(sig[a] - odd16[a] * TH - math.log2(a)),
                         "delta_b": float(sig[b] - odd16[b] * TH - math.log2(b))},
    "needs_size_ratio_above": 2 ** (4 * TH - 6 - DMAX),
}
print(f"difference 6: {J['difference_6']['pairs_in_all']} pairs within 1%, {J['difference_6']['pairs_with_b_993_times_power_of_2']} of them with b = 993*2^j; "
      f"smallest b: a = {a} ({int(sig[a])} steps), b = {b} = 993*2^{six[0]['j']} ({int(sig[b])} steps), b/a = {b / a:.6f}; "
      f"needs b/a > {J['difference_6']['needs_size_ratio_above']:.6f}")

# ---------------------------------------------------------------- B the gap in the detuning
n = np.arange(1, N, dtype=np.int64)
d = sig[1:].astype(np.float64) - odd16[1:].astype(np.float64) * TH - np.log2(n.astype(np.float64))
J["delta_max_checked"] = {"max": float(d.max()), "argmax": int(n[np.argmax(d)]), "min": float(d.min())}
inside = n[(d > 0.0146) & (d < 0.0931)]
op = inside.copy()
while True:
    ev = (op & 1) == 0
    if not ev.any():
        break
    op[ev] >>= 1
u, c = np.unique(op, return_counts=True)
top = d[N // 2 - 1:]
J["detuning_gap"] = {
    "integers_with_delta_between_0.0146_and_0.0931": int(inside.size),
    "their_odd_parts": {int(x): {"count": int(y), "delta": float(d[int(x) - 1])} for x, y in zip(u, c)},
    "top_octave_share_below_0.0146": float((top < 0.0146).mean()),
    "top_octave_smallest_delta_above_0.05": float(top[top > 0.05].min()),
    "top_octave_largest_delta_below_0.05": float(top[top < 0.05].max()),
}
print(f"detuning: max {d.max():.6f} at n = {int(n[np.argmax(d)])}; integers below 2^{NB} with 0.0146 < delta < 0.0931: {inside.size}, "
      f"odd parts {[(int(x), int(y), round(float(d[int(x) - 1]), 5)) for x, y in zip(u, c)]}; "
      f"top octave: {100 * J['detuning_gap']['top_octave_share_below_0.0146']:.2f}% below 0.0146, the rest above {J['detuning_gap']['top_octave_smallest_delta_above_0.05']:.5f}")
mlib.save_json("m04d_all_pairs", J)
print(f"done in {time.time() - t0:.0f}s")
