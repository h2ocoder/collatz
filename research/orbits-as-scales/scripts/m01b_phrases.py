"""M1b - An orbit is a chain of phrases, and every phrase is a dropping word.

Cut an orbit at its record lows: n = v0 > v1 > v2 > ... > 1, where v(i+1) is the
first value below v(i).  The stretch from v(i) to v(i+1) is a *phrase*.  Its parity
word stays above its first note until its last step, so it is a dropping word, and
its class is the number of fifths (odd steps) in it.

  A. (exhaustive, v < 2^26)  The phrase that starts at v is a dropping word in the
     sense of words: every proper prefix has 3^o > 2^j and the whole has 3^s < 2^k.
     (This is Terras's coefficient-stopping-time statement; Known.)
  B. For a random start the phrases are independent, and class s has probability
     d(s) / 2^k(s), with d(s) the number of dropping words of class s (OEIS A100982)
     and k(s) = ceil(s*log2(3)) (k(0) = 1).  Tested on the first 100 phrases of
     4000 random 2000-bit integers.
  C. The mean length of a phrase (3.4927 steps), the mean landing depth, and the
     number of phrases an orbit needs.
  D. Examples: 27 is one phrase of class 37 and then six short ones.
"""
from __future__ import annotations

import math
import random
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from numba import njit  # noqa: E402

import mlib  # noqa: E402
from mlib import THETA, hstyle  # noqa: E402

t0 = time.time()
J: dict = {}
SMAX = 400
POW3 = [3 ** i for i in range(SMAX + 2)]
KL = [1] + [POW3[i].bit_length() for i in range(1, SMAX + 1)]      # k(s); class 0 is the lone halving


def dropping_counts(smax):
    """d(s): words with s odd steps that stay above their start until the last step (lattice-path count)."""
    kmax = KL[smax]
    row = [0] * (smax + 1)
    row[0] = 1
    d = [0] * (smax + 1)
    need = {KL[s] - 1: s for s in range(1, smax + 1)}
    for j in range(1, kmax):
        new = [0] * (smax + 1)
        p2 = 1 << j
        for o in range(1, min(j, smax) + 1):
            if POW3[o] > p2:
                new[o] = row[o] + row[o - 1]
        row = new
        if j in need:
            d[need[j]] = row[need[j]]
    d[0] = 1
    return d


d = dropping_counts(SMAX)
prob = [d[s] / 2.0 ** KL[s] for s in range(SMAX + 1)]
J["class_probabilities_0_to_12"] = prob[:13]
J["sum_of_probabilities_to_400"] = float(sum(prob))
mean_len = sum(KL[s] * prob[s] for s in range(SMAX + 1))
mean_depth = sum((KL[s] - s * THETA) * prob[s] for s in range(SMAX + 1))
sd_len = math.sqrt(sum(KL[s] ** 2 * prob[s] for s in range(SMAX + 1)) - mean_len ** 2)
J["mean_phrase_length_steps"] = mean_len
J["sd_of_phrase_length_steps"] = sd_len
J["mean_landing_depth_octaves"] = mean_depth
J["drift_octaves_per_step"] = (THETA - 2) / 2
print(f"class probabilities d(s)/2^k(s), s = 0..8: {[round(p, 5) for p in prob[:9]]}; they sum to {sum(prob):.6f} (s <= {SMAX})")
print(f"mean phrase length {mean_len:.4f} steps; mean landing depth {mean_depth:.4f} octaves = {1200 * mean_depth:.0f} cents "
      f"(Wald: {mean_len:.4f} x {-(THETA - 2) / 2:.4f} = {mean_len * (2 - THETA) / 2:.4f})")


# ---------------------------------------------------------------- A. every phrase is a dropping word
@njit(cache=True)
def check_first_phrases(N, theta):
    """For 2 <= v < N: follow v until it first falls below v; check the word criterion along the way.
    Returns (number of failures, longest phrase, its start, largest class)."""
    bad = 0
    longest = 0
    arg = 0
    smax = 0
    for v in range(2, N):
        x = np.int64(v)
        j = 0
        o = 0
        ok = True
        while True:
            if x & 1:
                if x > (np.int64(1) << 61):
                    ok = False
                    break
                x = (3 * x + 1) >> 1
                o += 1
            else:
                x >>= 1
            j += 1
            h = o * theta - j
            if x < v:
                if not (h < -1e-9):
                    ok = False
                break
            if not (h > 1e-9):                 # still at or above v although the word has gone below
                ok = False
                break
        if not ok:
            bad += 1
        if j > longest:
            longest = j
            arg = v
        if o > smax:
            smax = o
    return bad, longest, arg, smax


NA = 1 << 26
bad, longest, arg, smax_seen = check_first_phrases(NA, THETA)
J["A_exhaustive"] = {"v_below": NA, "phrases_that_are_not_dropping_words": int(bad), "longest_phrase_steps": int(longest),
                     "longest_phrase_starts_at": int(arg), "largest_class": int(smax_seen)}
print(f"A. every v from 2 to 2^26: phrases that are not dropping words: {bad}; longest phrase {longest} steps (class {smax_seen}) at v = {arg}")
assert bad == 0


# ---------------------------------------------------------------- phrases of one orbit (exact integers)
VIOLATIONS = [0]


def phrases(n, limit=None):
    """[(class, steps)] for the successive phrases of the orbit of n down to 1 (or the first `limit` of them).
    Each phrase is cut by VALUE (first note below the phrase's first note) and then checked, exactly,
    against the WORD criterion (3^o > 2^j at every earlier step, 3^s < 2^k at the end)."""
    out = []
    v = n
    x = n
    j = o = 0
    while v > 1 and (limit is None or len(out) < limit):
        if x & 1:
            x = (3 * x + 1) >> 1
            o += 1
        else:
            x >>= 1
        j += 1
        word_above = POW3[o] > (1 << j)
        if x < v:
            if word_above:
                VIOLATIONS[0] += 1
            out.append((o, j))
            v = x
            j = o = 0
        elif not word_above:
            VIOLATIONS[0] += 1
    return out


ph27 = phrases(27)
J["phrases_of_27"] = ph27
assert all(KL[c] == k for c, k in ph27)
print(f"D. 27: phrases (class, steps) = {ph27}; {sum(k for _, k in ph27)} steps, {sum(c for c, _ in ph27)} of them odd")
for n in (7, 97, 703, 871, 6171, 837799):
    p = phrases(n)
    J[f"phrases_of_{n}"] = p
    print(f"   {n}: classes {[c for c, _ in p]}")

# ---------------------------------------------------------------- B. the law of the phrases
rng = random.Random(20261205)
BITS, M, FIRST = 2000, 4000, 100
counts = np.zeros(SMAX + 1, dtype=np.int64)
pairs_x, pairs_y = [], []
lens = []
for _ in range(M):
    n = rng.getrandbits(BITS) | (1 << (BITS - 1))
    p = phrases(n, FIRST)
    cl = [c for c, _ in p]
    for c, k in p:
        counts[c] += 1
        lens.append(k)
    pairs_x += cl[:-1]
    pairs_y += cl[1:]
tot = int(counts.sum())
assert VIOLATIONS[0] == 0, VIOLATIONS
obs = counts / tot
rows = []
chi2 = 0.0
dof = 0
for s in range(0, 13):
    e = tot * prob[s]
    chi2 += (counts[s] - e) ** 2 / e
    dof += 1
    rows.append({"class": s, "observed": float(obs[s]), "predicted": prob[s], "count": int(counts[s]),
                 "z": float((counts[s] - e) / math.sqrt(e * (1 - prob[s])))})
e_tail = tot * (1 - sum(prob[:13]))
c_tail = int(counts[13:].sum())
chi2 += (c_tail - e_tail) ** 2 / e_tail
px, py = np.array(pairs_x, dtype=float), np.array(pairs_y, dtype=float)
corr = float(np.corrcoef(px, py)[0, 1])
# a sharper test of independence: is "next phrase is a lone halving" independent of the class of this one?
zero_after = {}
for a, b in zip(pairs_x, pairs_y):
    g = min(a, 5)
    u = zero_after.setdefault(g, [0, 0])
    u[0] += 1
    u[1] += (b == 0)
J["B_law"] = {"bits": BITS, "integers": M, "phrases_each": FIRST, "phrases": tot, "rows": rows,
              "chi_square": chi2, "degrees_of_freedom": dof, "tail_class_13_up": {"observed": c_tail / tot, "predicted": e_tail / tot},
              "correlation_of_consecutive_classes": corr, "se_of_that_correlation": 1 / math.sqrt(len(pairs_x)),
              "mean_phrase_length_observed": float(np.mean(lens)), "mean_phrase_length_predicted": mean_len,
              "se_of_observed_mean_length": sd_len / math.sqrt(tot),
              "share_followed_by_a_lone_halving_by_class": {str(g) if g < 5 else "5+": v[1] / v[0] for g, v in sorted(zero_after.items())}}
print(f"B. {tot} phrases from {M} random {BITS}-bit integers (first {FIRST} each): chi-square {chi2:.1f} on {dof} degrees of freedom; "
      f"largest |z| {max(abs(r['z']) for r in rows):.2f}")
print("   class: observed | predicted  " + "; ".join(f"{r['class']}: {r['observed']:.4f} | {r['predicted']:.4f}" for r in rows[:8]))
print(f"   correlation of consecutive classes {corr:+.4f} (se {1 / math.sqrt(len(pairs_x)):.4f}); mean phrase length {np.mean(lens):.4f} "
      f"(predicted {mean_len:.4f}, se {sd_len / math.sqrt(tot):.4f}); share followed by a lone halving, by class of the phrase before: "
      f"{ {k_: round(v, 4) for k_, v in J['B_law']['share_followed_by_a_lone_halving_by_class'].items()} }")


# ---------------------------------------------------------------- C. how many phrases an orbit needs
@njit(cache=True)
def count_phrases(lo, hi, step):
    m = (hi - lo + step - 1) // step
    out = np.zeros(m, dtype=np.int32)
    steps = np.zeros(m, dtype=np.int32)
    i = 0
    for n in range(lo, hi, step):
        x = np.int64(n)
        v = x
        c = 0
        j = 0
        while x > 1:
            if x & 1:
                if x > (np.int64(1) << 61):       # would overflow: drop this orbit
                    c = -1
                    break
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
            j += 1
            if x < v:
                v = x
                c += 1
        out[i] = c
        steps[i] = j
        i += 1
    return out, steps


sizes = []
for nb in (16, 20, 24, 28, 32, 36, 40):
    lo, hi = 1 << nb, 1 << (nb + 1)
    step = max(1, (hi - lo) // 200000) | 1
    c, st = count_phrases(lo, hi, step)
    keep = c >= 0
    c, st = c[keep], st[keep]
    sizes.append({"bits": nb + 1, "mean_log2_n": nb + 0.5573, "orbits": int(c.size), "dropped_for_overflow": int((~keep).sum()),
                  "mean_phrases": float(c.mean()), "mean_steps": float(st.mean()), "steps_per_phrase": float(st.mean() / c.mean())})
slope = (sizes[-1]["mean_phrases"] - sizes[0]["mean_phrases"]) / (sizes[-1]["mean_log2_n"] - sizes[0]["mean_log2_n"])
J["C_phrases_per_orbit"] = {"predicted_phrases_per_bit": 1 / mean_depth, "measured_slope_phrases_per_bit": slope, "by_size": sizes}
print(f"C. phrases per extra bit of n: predicted 1/{mean_depth:.4f} = {1 / mean_depth:.4f}; measured slope from {sizes[0]['bits']} to {sizes[-1]['bits']} bits: {slope:.4f}; "
      + "; ".join(f"{s_['bits']} bits: {s_['mean_phrases']:.2f} phrases, {s_['mean_steps']:.1f} steps" for s_ in sizes))

# ---------------------------------------------------------------- figure
hstyle.apply()
fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))

ax = axes[0]
xs, x = [27], 27
while x != 1:
    x = (3 * x + 1) // 2 if x & 1 else x // 2
    xs.append(x)
ys = np.log2(np.array(xs, dtype=float))
ax.plot(np.arange(len(xs)), ys, color=hstyle.CAT[0], lw=1.3)
pos = 0
cuts = [0]
for c, k in ph27:
    pos += k
    cuts.append(pos)
ax.plot(cuts, ys[cuts], "o", color=hstyle.CAT[1], ms=5.5, mec="white", mew=0.8, zorder=4, label="new lowest note: a phrase ends")
for a, b in zip(cuts[:-1], cuts[1:]):
    ax.hlines(ys[a], a, b, color=hstyle.AXIS, lw=0.8)
ax.annotate("one phrase of class 37\n(59 steps, 37 fifths)", (1, 11.3), fontsize=8.5, color=hstyle.INK, ha="left")
ax.annotate("then classes\n3, 0, 0, 1, 0, 0", (57, 2.2), fontsize=8.5, color=hstyle.INK, ha="right")
ax.set_xlabel("step")
ax.set_ylabel("pitch of the note: log₂ of the number (octaves)")
ax.set_title("The orbit of 27, cut at its new lows")
ax.legend(fontsize=8, loc="lower left")

ax = axes[1]
ss = np.arange(0, 21)
ax.bar(ss, [prob[s] for s in ss], color=hstyle.CAT[0], width=0.7, label="predicted: d(s) / 2^k(s)")
ax.plot(ss, [max(obs[s], 1e-7) for s in ss], "o", color=hstyle.CAT[1], ms=5, mec="white", mew=0.7, label=f"observed, {tot:,} phrases of 2000-bit integers")
ax.set_yscale("log")
ax.set_xticks(ss[::2])
ax.set_xlabel("class of the phrase (number of fifths)")
ax.set_ylabel("share of phrases")
ax.set_title("How often each scale is played")
ax.legend(fontsize=8, loc="upper right")

ax = axes[2]
cls = np.arange(0, 13)
depth = np.array([1200 * (KL[s] - s * THETA) for s in cls])
ax.bar(cls, depth, color=hstyle.CAT[0], width=0.7)
names = {0: "octave", 1: "fourth", 2: "minor 7th", 3: "minor 3rd", 4: "minor 6th", 5: "limma", 6: "dim. 5th", 7: "dim. octave",
         12: "octave less a comma"}
for s, nm in names.items():
    ax.annotate(nm, (s, depth[s] + 18), ha="center", va="bottom", fontsize=7.5, color=hstyle.INK, rotation=90)
ax.set_ylim(0, 1900)
ax.set_xticks(cls)
ax.set_xlabel("class of the phrase")
ax.set_ylabel("how far below its first note the phrase lands (cents)")
ax.set_title("Each scale lands a fixed interval lower")
fig.tight_layout()
hstyle.save(fig, mlib.RESULTS / "m01b_phrases.png")

mlib.save_json("m01b_phrases", J)
print(f"done in {time.time() - t0:.0f}s")
