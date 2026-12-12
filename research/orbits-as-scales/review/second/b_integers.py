"""Review check B: real integers.  B-bit m = uniform on [2^(B-1), 2^B) (top bit set; the same convention as the authors' script).
'different' is decided two ways: (i) the orbits of m and mult*m never hold the same value at the same step before one reaches 1;
(ii) straight from the definition, sigma(m) != sigma(mult*m), on a subsample (all samples at 64 bits, ratio 3)."""
import random, math, sys, time, json
import numpy as np
from multiprocessing import Pool

def sig_full(n):
    j = 0
    while n != 1:
        if n & 1:
            n = (3 * n + 1) >> 1; j += 1
        else:
            tz = (n & -n).bit_length() - 1
            n >>= tz; j += tz
    return j

def job(args):
    bits, mult, count, seed, nfull, store = args
    rnd = random.Random(seed)
    ndiff = 0; early = 0; mism = 0; nf = 0; ndiff_def = 0
    s1 = 0.0; s2 = 0.0; l1 = 0.0
    arr = np.zeros((count, 3), np.int32) if store else None
    for i in range(count):
        m = rnd.getrandbits(bits - 1) | (1 << (bits - 1))
        x = m; y = mult * m; j = 0; tau = 0
        while x != 1 and y != 1:
            x = (3 * x + 1) >> 1 if x & 1 else x >> 1
            y = (3 * y + 1) >> 1 if y & 1 else y >> 1
            j += 1
            if x == y:
                tau = j
                break
        if tau == 0:
            ndiff += 1
        elif tau <= 60:
            early += 1
        if i < nfull:
            sx = sig_full(m); sy = sig_full(mult * m)
            nf += 1
            if sx != sy:
                ndiff_def += 1
            if (sx != sy) != (tau == 0):
                mism += 1
            s1 += sx; s2 += sx * sx; l1 += math.log2(m)
            if store:
                arr[i, 0] = tau; arr[i, 1] = sx; arr[i, 2] = sy
    return (bits, mult), (count, ndiff, early, nf, ndiff_def, mism, s1, s2, l1), arr

if __name__ == "__main__":
    t0 = time.time()
    cfg = [  # bits, mult, total, chunk, nfull per chunk, store
        (64, 3, 400000, 5000, 5000, True),
        (64, 9, 200000, 10000, 500, False), (64, 27, 200000, 10000, 500, False), (64, 81, 200000, 10000, 500, False),
        (64, 243, 60000, 10000, 0, False), (64, 729, 60000, 10000, 0, False), (64, 2187, 60000, 10000, 0, False),
        (128, 3, 100000, 5000, 500, False),
        (256, 3, 60000, 3000, 250, False), (256, 9, 20000, 2000, 0, False), (256, 27, 20000, 2000, 0, False),
        (512, 3, 30000, 1500, 150, False), (512, 9, 20000, 1000, 0, False), (512, 27, 20000, 1000, 0, False),
        (1024, 3, 20000, 1000, 0, False), (2048, 3, 12000, 500, 0, False), (4096, 3, 8000, 250, 0, False),
        (8192, 3, 4000, 100, 0, False), (16384, 3, 2500, 50, 0, False)]
    jobs = []
    seed = 31337
    for bits, mult, total, chunk, nfull, store in cfg:
        for k in range(total // chunk):
            seed += 1
            jobs.append((bits, mult, chunk, seed, nfull, store))
    jobs.sort(key=lambda t: -t[0] * t[2])
    agg = {}; arrs = []
    with Pool(4) as pool:
        for key, st, arr in pool.imap_unordered(job, jobs, chunksize=1):
            a = agg.setdefault(key, [0] * 9)
            for i in range(9):
                a[i] += st[i]
            if arr is not None:
                arrs.append(arr)
    np.save("b_int64_ratio3.npy", np.concatenate(arrs))
    NOTE = {(64, 3): 0.487, (128, 3): 0.405, (256, 3): 0.326, (512, 3): 0.243, (1024, 3): 0.195, (2048, 3): 0.138, (4096, 3): 0.099,
            (8192, 3): 0.062, (16384, 3): 0.049, (64, 9): 1 - 0.390, (64, 27): 1 - 0.338, (64, 81): 1 - 0.289, (64, 243): 1 - 0.261,
            (64, 729): 1 - 0.229, (64, 2187): 1 - 0.206, (256, 9): 0.4082, (256, 27): 0.4362, (512, 9): 0.3218, (512, 27): 0.3338}
    CHAIN = {(64, 3): 0.479, (128, 3): 0.399, (256, 3): 0.322, (512, 3): 0.250, (1024, 3): 0.186, (2048, 3): 0.136, (4096, 3): 0.099,
             (8192, 3): 0.069, (16384, 3): 0.050, (64, 9): 1 - 0.399, (64, 27): 1 - 0.352, (64, 81): 1 - 0.300, (64, 243): 1 - 0.270,
             (64, 729): 1 - 0.232, (64, 2187): 1 - 0.204, (256, 9): 0.3995, (256, 27): 0.4332, (512, 9): 0.30615, (512, 27): 0.3347}
    out = {}
    print("bits ratio  samples  share_different (se)   note   z(note)  note's_chain | merged<=60 (se) | sigma-def subsample: n, share diff, mismatches | mean sigma(m), sd, mean log2 m")
    for key in sorted(agg):
        n, ndiff, early, nf, ndd, mism, s1, s2, l1 = agg[key]
        p = ndiff / n; se = math.sqrt(p * (1 - p) / n)
        e = early / n; ese = math.sqrt(e * (1 - e) / n)
        rec = {"samples": n, "share_different": p, "se": se, "note": NOTE.get(key), "note_chain": CHAIN.get(key),
               "merged_within_60": e, "merged_within_60_se": ese, "definition_subsample": nf,
               "definition_share_different": (ndd / nf if nf else None), "definition_vs_merge_mismatches": mism,
               "mean_sigma_m": (s1 / nf if nf else None), "sd_sigma_m": (math.sqrt(s2 / nf - (s1 / nf) ** 2) if nf else None),
               "mean_log2_m": (l1 / nf if nf else None)}
        out["%d_%d" % key] = rec
        z = (NOTE[key] - p) / se
        print(f"{key[0]:6d} {key[1]:5d} {n:8d}  {p:.4f} ({se:.4f})   {NOTE[key]:.4f}  {z:+5.1f}   {CHAIN[key]:.4f} | {e:.4f} ({ese:.4f}) | "
              f"{nf}, {('%.4f' % (ndd / nf)) if nf else '-'}, {mism} | {('%.2f' % (s1 / nf)) if nf else '-'}, "
              f"{('%.2f' % math.sqrt(s2 / nf - (s1 / nf) ** 2)) if nf else '-'}, {('%.3f' % (l1 / nf)) if nf else '-'}")
    tot_e = sum(agg[k][2] for k in agg if k[1] == 3 and k[0] >= 128); tot_n = sum(agg[k][0] for k in agg if k[1] == 3 and k[0] >= 128)
    pe = tot_e / tot_n
    out["merged_within_60_ratio3_sizes>=128_pooled"] = {"n": tot_n, "share": pe, "se": math.sqrt(pe * (1 - pe) / tot_n)}
    print("merged within 60 steps, ratio 3, all sizes >= 128 bits pooled:", out["merged_within_60_ratio3_sizes>=128_pooled"])
    json.dump(out, open("b_integers.json", "w"), indent=1)
    print(f"total {time.time()-t0:.0f}s")
