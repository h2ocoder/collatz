"""Review: own sigma / odd-count tables to 2^28 (direct from the definition), comparison with the authors' cache,
and check F: every pair a < b < 2^28 within ratio 1.001 and 1.01 (own scan)."""
import numpy as np, math, time, json, random, sys
from numba import njit, prange

TH = math.log2(3.0)
NB = 28
N = 1 << NB
t0 = time.time()

@njit(parallel=True, cache=True)
def build(nbits, base_bits):
    N = 1 << nbits
    sig = np.zeros(N, np.int16)
    odd = np.zeros(N, np.int16)
    for n in range(2, 1 << base_bits):          # straight from the definition, to 1
        x = n; j = 0; o = 0
        while x != 1:
            if x & 1:
                x = (3 * x + 1) >> 1; o += 1
            else:
                x >>= 1
            j += 1
        sig[n] = j; odd[n] = o
    for k in range(base_bits, nbits):           # octave by octave; look-ups only below the octave
        lo = 1 << k
        for n in prange(lo, 2 * lo):
            x = n; j = 0; o = 0
            while x >= lo:
                if x & 1:
                    x = (3 * x + 1) >> 1; o += 1
                else:
                    x >>= 1
                j += 1
            sig[n] = j + sig[x]; odd[n] = o + odd[x]
    return sig, odd

sig, odd = build(NB, 12)
print(f"own tables built [{time.time()-t0:.0f}s]; max sigma {int(sig.max())} at n={int(sig.argmax())}", flush=True)
np.save("my_sig.npy", sig); np.save("my_odd.npy", odd)
out = {}
# direct spot check (pure Python, no memo)
rnd = random.Random(99)
bad = 0
samples = [rnd.randrange(1, N) for _ in range(6000)] + [993, 27, 1, 2, N - 1]
for n in samples:
    x = n; j = 0; o = 0
    while x != 1:
        if x & 1:
            x = (3 * x + 1) // 2; o += 1
        else:
            x //= 2
        j += 1
    if sig[n] != j or odd[n] != o:
        bad += 1
z = np.load("/tmp/collatz_orbits_as_scales_cache/stop_28.npz")
csig, codd = z["sig"], z["odd"]
bad_cache = sum(1 for n in samples if int(csig[n]) != int(sig[n]) or int(codd[n]) != int(odd[n]))
eq = bool(np.array_equal(sig, csig) and np.array_equal(odd, codd))
out["tables"] = {"spot_check_n": len(samples), "own_table_vs_pure_python_mismatches": bad, "authors_cache_vs_own_on_samples_mismatches": bad_cache,
                 "authors_cache_identical_to_own_table_for_all_n_below_2^28": eq}
print("tables:", out["tables"], f"[{time.time()-t0:.0f}s]", flush=True)
del csig, codd, z

DMAX = float(sig[993] - odd[993] * TH - math.log2(993))
dmaxfound = -1.0; arg = 0; dminfound = 9.0; argmin = 0
for lo in range(1, N, 1 << 24):
    idx = np.arange(lo, min(N, lo + (1 << 24)), dtype=np.int64)
    d = sig[idx] - odd[idx] * TH - np.log2(idx)
    i = int(d.argmax())
    if d[i] > dmaxfound:
        dmaxfound, arg = float(d[i]), int(idx[i])
    i = int(d.argmin())
    if d[i] < dminfound:
        dminfound, argmin = float(d[i]), int(idx[i])
out["delta"] = {"DMAX=delta(993)": DMAX, "max_found": dmaxfound, "argmax": arg, "min_found": dminfound, "argmin": argmin}
print("delta:", out["delta"], flush=True)

@njit(parallel=True, cache=True)
def scan(sig, N, rnum, rden, VMAX, nch):
    """out[k + VMAX] = number of pairs a < b < N with b*rden <= a*rnum and sigma(a) - sigma(b) = k."""
    out = np.zeros((nch, 2 * VMAX + 1), np.int64)
    tot = np.zeros(nch, np.int64)
    for c in prange(nch):
        lo = 2 + (N - 2) * c // nch
        hi = 2 + (N - 2) * (c + 1) // nch
        cnt = np.zeros(VMAX, np.int64)
        a0 = (lo * rden + rnum - 1) // rnum
        vmin = VMAX; vmax = -1
        for a in range(a0, lo):
            cnt[sig[a]] += 1
        for a in range(a0, hi):
            v = sig[a]
            if v < vmin: vmin = v
            if v > vmax: vmax = v
        h = out[c]
        npair = 0
        for b in range(lo, hi):
            while a0 * rnum < b * rden:
                cnt[sig[a0]] -= 1
                a0 += 1
            sb = sig[b]
            base = VMAX - sb
            for v in range(vmin, vmax + 1):
                h[base + v] += cnt[v]
            npair += b - a0
            cnt[sb] += 1
        tot[c] = npair
    return out, tot

@njit(cache=True)
def list_pairs(sig, N, rnum, rden, VMAX, kabs, maxout):
    res = np.zeros((maxout, 2), np.int64)
    nres = 0
    cnt = np.zeros(VMAX, np.int64)
    a0 = 2
    for b in range(2, N):
        while a0 * rnum < b * rden:
            cnt[sig[a0]] -= 1
            a0 += 1
        sb = sig[b]
        for sgn in (-1, 1):
            v = sb + sgn * kabs
            if v >= 0 and v < VMAX and cnt[v] > 0:
                for a in range(a0, b):
                    if sig[a] == v and nres < maxout:
                        res[nres, 0] = a; res[nres, 1] = b; nres += 1
        cnt[sb] += 1
    return res[:nres]

def classify(k, lam):
    """own test: 'comma' = some integer s with |k - s*theta| <= DMAX; 'size' = some s with -DMAX-lam <= k - s*theta <= DMAX; else 'violation'."""
    best = "violation"; info = None
    s0 = round(k / TH)
    for s in (s0 - 1, s0, s0 + 1):
        x = k - s * TH
        if abs(x) <= DMAX:
            return "comma", (s, x, 0.0)
        if -DMAX - lam <= x <= DMAX:
            best = "size"; info = (s, x, -DMAX - x)
    return best, info

VMAX = int(sig.max()) + 1
AUTH = {"1.001": {"pairs": 35992669997124, "distinct": 393, "extra": {155: 17412}},
        "1.01": {"pairs": 356720628346280, "distinct": 409,
                 "extra": {-330: 6417391, -246: 123582664, -162: 953268095, -78: 4850131216, 6: 221, 155: 727489527, 239: 5185240}}}
AUTH_SMALL = {"1.001": {3: 551486204892, 5: 207249530931, 8: 1788722889651, 11: 1301291543881, 13: 17145972137, 14: 297620701488, 16: 1179106948784},
              "1.01": {3: 5480862504068, 5: 3474586466097, 6: 221, 8: 18208033878584, 11: 15191658842861, 13: 994549707402, 14: 3219528620882, 16: 10632716282515}}
for name, rnum, rden in (("1.001", 1001, 1000), ("1.01", 101, 100)):
    t1 = time.time()
    H, tot = scan(sig, N, rnum, rden, VMAX, 512)
    H = H.sum(axis=0)
    lam = math.log2(rnum / rden)
    ks = [int(k) for k in np.nonzero(H)[0] - VMAX]
    viol, extra = [], {}
    for k in ks:
        cl, info = classify(k, lam)
        if cl == "violation":
            viol.append(k)
        elif cl == "size":
            extra[k] = {"pairs": int(H[k + VMAX]), "fifths": info[0], "k_minus_s_theta": info[1], "needs_ratio_above": 2 ** info[2]}
    small = {k: int(H[k + VMAX] + H[-k + VMAX]) for k in range(1, 19)}
    rec = {"pairs": int(H.sum()), "pairs_by_direct_count": int(tot.sum()), "distinct_signed_differences": len(ks),
           "violations": viol, "non_comma_differences": extra,
           "pair_counts_|k|=1..18": small, "absent_among_1..18": [k for k, v in small.items() if v == 0],
           "largest_|k|": max(abs(k) for k in ks),
           "matches_authors_pairs": int(H.sum()) == AUTH[name]["pairs"], "matches_authors_distinct": len(ks) == AUTH[name]["distinct"],
           "matches_authors_extra_counts": {k: v["pairs"] for k, v in extra.items()} == AUTH[name]["extra"],
           "matches_authors_small_counts": {k: v for k, v in small.items() if v} == AUTH_SMALL[name]}
    out["ratio_" + name] = rec
    print(f"ratio {name} [{time.time()-t1:.0f}s]:")
    for kk, vv in rec.items():
        print("    ", kk, ":", vv)
    sys.stdout.flush()

six = list_pairs(sig, N, 101, 100, VMAX, 6, 100000)
bs = sorted(set(int(b) for b in six[:, 1]))
def odd_part(n):
    while n % 2 == 0:
        n //= 2
    return n
out["difference_6"] = {"pairs": int(six.shape[0]), "all_have_sigma(a)-sigma(b)=+6": bool(all(int(sig[a]) - int(sig[b]) == 6 for a, b in six)),
                       "distinct_b": bs, "odd_parts_of_b": sorted(set(odd_part(b) for b in bs)),
                       "pairs_per_b": {b: int((six[:, 1] == b).sum()) for b in bs},
                       "smallest_pair": [int(six[0, 0]), int(six[0, 1])] if six.shape[0] else None,
                       "smallest_pair_sigma": [int(sig[six[0, 0]]), int(sig[six[0, 1]])] if six.shape[0] else None,
                       "smallest_pair_ratio": float(six[0, 1] / six[0, 0]) if six.shape[0] else None,
                       "max_delta_of_a": float(max(sig[a] - odd[a] * TH - math.log2(a) for a, b in six)) if six.shape[0] else None,
                       "min_ratio_b/a": float(min(b / a for a, b in six)) if six.shape[0] else None}
print("difference 6:", out["difference_6"])
out["thresholds"] = {"155: 98*theta-155": 98 * TH - 155, "155 needs ratio": 2 ** (98 * TH - 155 - DMAX),
                     "6: 4*theta-6": 4 * TH - 6, "6 needs ratio": 2 ** (4 * TH - 6 - DMAX)}
print("thresholds:", out["thresholds"])
json.dump(out, open("t_tables_pairs.json", "w"), indent=1, default=str)
print(f"total {time.time()-t0:.0f}s")
