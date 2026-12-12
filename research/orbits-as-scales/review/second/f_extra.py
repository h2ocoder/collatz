"""Review: extra checks (long validation of the block walker, sanity of the long run, small sizes, binned route for the
other references, more 128/256-bit integers)."""
import random, math, sys, time, json
import numpy as np
from numba import njit
from multiprocessing import Pool
import c_chain as cc
import b_integers as bi
import e_tail_bias as et

TH = math.log2(3.0); PER = 2 - TH; MU = 2 / PER
KAP = (4.0, 3.0, 2.0, 1.0, 0.72, 0.0)

def run(task):
    if task[0] == "int":
        key, st, _ = bi.job(task[1])
        return ("int",) + key, st
    key, r = et.coupled2(task[1])
    tau = r[:, 0]
    return ("cpl",) + key, [int(r.shape[0])] + [int(((tau == 0) | (tau > r[:, 2 + i])).sum()) for i in range(len(KAP))]

@njit(cache=True)
def sig_pair(ms, mult):
    out = np.zeros((ms.size, 2), np.int64)
    lim = np.int64(1) << 61
    for i in range(ms.size):
        for which in range(2):
            x = ms[i] * (mult if which else 1)
            j = 0
            while x != 1:
                if x & 1:
                    if x > lim:
                        j = -1
                        break
                    x = (3 * x + 1) >> 1
                else:
                    x >>= 1
                j += 1
            out[i, which] = j
    return out

def sig_py(n):
    j = 0
    while n != 1:
        n = (3 * n + 1) >> 1 if n & 1 else n >> 1
        j += 1
    return j

if __name__ == "__main__":
    t0 = time.time()
    out = {}
    # 1. long validation: plain vs block to 60,000 steps (covers large d and E > 0)
    bad = 0; surv = 0; dmax = 0
    for seed in range(100000, 100400):
        r1 = cc.plain_walk(1, 0, 60000, random.Random(seed))
        r2 = cc.block_walk(1, 0, 60000, random.Random(seed))
        bad += r1 != r2
        surv += r1[0] == 0
        dmax = max(dmax, r1[1])
    out["validation_60000"] = {"walks": 400, "mismatches": bad, "unmerged_at_60000": surv, "largest_final_d": dmax}
    print("validation plain vs block, 60000 steps:", out["validation_60000"], f"[{time.time()-t0:.0f}s]", flush=True)
    # 2. sanity of the long run against exact values, and the step count at which the chain equals the integers
    tl = np.load("c_long_315800.npy"); sh = np.load("c_short.npz")["plain_1_620"]
    tt = np.where(tl == 0, 10 ** 9, tl); ts = np.where(sh == 0, 10 ** 9, sh)
    ex = {8: 1 - 0.12109375, 16: 1 - 0.2231597900390625, 30: 1 - 0.2852070862427354}
    san = {}
    for j, e in ex.items():
        s = float((tt > j).mean()); se = math.sqrt(s * (1 - s) / tt.size)
        san[j] = {"long_run_S": round(s, 5), "exact": round(e, 5), "z": round((s - e) / se, 2)}
    out["long_run_vs_exact"] = san
    print("long run vs exact:", san)
    JF = 1300
    cl = np.cumsum(np.bincount(np.minimum(tt, JF + 1), minlength=JF + 2))[:JF + 1]
    cs = np.cumsum(np.bincount(np.minimum(ts, 621), minlength=JF + 2))[:JF + 1]
    Sp = 1 - cl / tt.size
    Sp[:621] = 1 - (cl[:621] + cs[:621]) / (tt.size + ts.size)
    def Sat(x):
        return float(np.interp(x, np.arange(JF + 1), Sp))
    def jstar(p):
        return float(np.interp(-p, -Sp[20:], np.arange(20, JF + 1)))
    BI = json.load(open("b_integers.json"))
    js = {}
    for name, key in (("64 bits ratio 3", "64_3"),):
        p = BI[key]["share_different"]; se = BI[key]["se"]
        js[name] = {"integers": p, "chain_equals_integers_at_step": round(jstar(p), 1), "range_for_+-1se": [round(jstar(p + se), 1), round(jstar(p - se), 1)],
                    "4.82*B": round(MU * 64, 1)}
    out["jstar"] = js
    print("step count at which the chain equals the integers:", js)
    # 3. small sizes: exhaustive from the table (B <= 26), sampled above
    sig = np.load("my_sig.npy")
    small = {}
    for B in range(6, 27):
        m = np.arange(1 << (B - 1), 1 << B, dtype=np.int64)
        p = float((sig[m] != sig[3 * m]).mean())
        small[B] = {"integers_share_different (exhaustive)": round(p, 4), "chain_S(4.82B)": round(Sat(MU * B), 4), "chain_overestimates_agreeing_share_by": round(p - Sat(MU * B), 4)}
    rng = np.random.default_rng(11)
    for B in (32, 40, 48, 56):
        ms = rng.integers(1 << (B - 1), 1 << B, size=1000000, dtype=np.int64)
        r = sig_pair(ms, 3)
        flag = np.nonzero((r[:, 0] < 0) | (r[:, 1] < 0))[0]
        for i in flag:
            r[i, 0] = sig_py(int(ms[i])); r[i, 1] = sig_py(3 * int(ms[i]))
        p = float((r[:, 0] != r[:, 1]).mean())
        small[B] = {"integers_share_different (10^6 samples)": round(p, 4), "se": round(math.sqrt(p * (1 - p) / 1e6), 4), "chain_S(4.82B)": round(Sat(MU * B), 4),
                    "chain_overestimates_agreeing_share_by": round(p - Sat(MU * B), 4), "big_int_fallbacks": int(flag.size),
                    "chain_equals_integers_at_step": round(jstar(p), 1), "4.82B": round(MU * B, 1)}
    out["small_sizes"] = small
    for B, v in small.items():
        print("  B =", B, v)
    sys.stdout.flush()
    # 4. binned route (authors' algorithm, my histogram, bins 0.00025) for the other two references
    odd = np.load("my_odd.npy")
    DMAX = float(sig[993] - odd[993] * TH - math.log2(993))
    KMAX = 700; ND, DOFF = 400, 150; BW = 0.00025; NBIN = 1360
    wins = []
    for w in range(64):
        a = int(round((1 << 27) * 2.0 ** (w / 64))); b = int(a * (1 + 2.0 ** -10))
        wins.append((math.log2(a), math.log2(b), np.bincount(sig[a:b].astype(np.int64), minlength=KMAX)[:KMAX] / (b - a)))
    def pair_stat(pl):
        acc = np.zeros(KMAX)
        for p in pl:
            acc += np.correlate(p, p, mode="full")[KMAX - 1:]
        return acc / len(pl)
    Pm = pair_stat([w[2] for w in wins])
    core = [round(s * TH) for s in range(0, 61) if abs(round(s * TH) - s * TH) < DMAX and Pm[round(s * TH)] > 0.004]
    def hist(La, Lb):
        lo = int(math.ceil(2 ** La)); hi = int(math.floor(2 ** Lb))
        H = np.zeros(ND * NBIN)
        for a in range(lo, hi, 1 << 23):
            e = min(hi, a + (1 << 23))
            idx = np.arange(a, e, dtype=np.int64)
            o = odd[a:e].astype(np.int64); k = sig[a:e].astype(np.int64)
            d = k - o * TH - np.log2(idx)
            db = np.minimum((d / BW).astype(np.int64), NBIN - 1)
            H += np.bincount((2 * o - k + DOFF) * NBIN + db, weights=1.0 / idx, minlength=ND * NBIN)
        return (H / H.sum()).reshape(ND, NBIN)
    def model(Hn):
        cum = np.concatenate([np.zeros((ND, 1)), np.cumsum(Hn, axis=1)], axis=1)
        edges = np.arange(NBIN + 1) * BW; top = NBIN * BW
        ps = []
        for (L0, L1, _) in wins:
            p = np.zeros(KMAX)
            for k in range(KMAX):
                tot = 0.0
                for o in range(max(0, math.ceil((k - L1 - top) / TH)), math.floor((k - L0) / TH) + 1):
                    Di = 2 * o - k + DOFF
                    if 0 <= Di < ND:
                        lo_ = max(k - o * TH - L1, 0.0); hi_ = min(k - o * TH - L0, top)
                        if hi_ > lo_:
                            tot += np.interp(hi_, edges, cum[Di]) - np.interp(lo_, edges, cum[Di])
                p[k] = PER * tot / (L1 - L0)
            ps.append(p)
        return ps
    binned = {}
    for name, La, Lb, note in (("same octave [27, 27+2P)", 27.0, 27 + 2 * PER, "0.6% (worst 1.5%)"), ("lower [27-8P, 27-4P)", 27 - 8 * PER, 27 - 4 * PER, "5%")):
        Pp = pair_stat(model(hist(La, Lb)))
        r = np.array([abs(Pp[k] - Pm[k]) / Pm[k] for k in core])
        binned[name] = {"binned_core_mean_err": round(float(r.mean()), 4), "binned_core_max_err": round(float(r.max()), 4), "P0": round(float(Pp[0]), 4), "note": note}
    out["binned_other_references"] = binned
    print("binned route, other references:", binned, f"[{time.time()-t0:.0f}s]", flush=True)
    del sig, odd
    # 5. more integers at 128 and 256 bits; more coupled-model walks at 128 bits
    tasks = [("int", (128, 3, 5000, 880000 + k, 0, False)) for k in range(80)] + [("int", (256, 3, 2500, 890000 + k, 0, False)) for k in range(80)] \
        + [("cpl", (1, 128, 5000, 870000 + k, KAP)) for k in range(40)]
    agg = {}
    with Pool(4) as pool:
        for key, st in pool.imap_unordered(run, tasks, chunksize=1):
            a = agg.setdefault(key, [0] * len(st))
            for i in range(len(st)):
                a[i] += st[i]
    lj = None
    more = {}
    ET = json.load(open("e_tail_bias.json"))
    for B, j in ((128, 617), (256, 1234)):
        st = agg[("int", B, 3)]
        n_new, d_new, e_new = st[0], st[1], st[2]
        old = BI["%d_3" % B]
        n = n_new + old["samples"]; nd = d_new + round(old["share_different"] * old["samples"])
        p = nd / n; se = math.sqrt(p * (1 - p) / n)
        chain = Sat(MU * B); cse = math.sqrt(chain * (1 - chain) / (tt.size + (ts.size if j <= 620 else 0)))
        slope = (Sat(MU * B + 20) - Sat(MU * B - 20)) / 40
        more[B] = {"samples_total": n, "new_batch_share": round(d_new / n_new, 4), "share_different": round(p, 5), "se": round(se, 5), "chain_at_4.82B": round(chain, 5),
                   "chain_se": round(cse, 5), "gap": round(p - chain, 5), "gap_se": round(math.sqrt(se ** 2 + cse ** 2), 5),
                   "gap_in_steps_early": round((p - chain) / (-slope), 1), "steps_se": round(math.sqrt(se ** 2 + cse ** 2) / (-slope), 1),
                   "merged_within_60_new_batch": round(e_new / n_new, 4)}
    st = agg[("cpl", 1, 128)]
    oldc = ET["coupled_model_lower_orbit"]["start(1,0)_128bit"]
    nn = st[0] + oldc["walks"]
    un = st[1 + KAP.index(0.72)] + round(oldc["kappa=0.72"]["unmerged_when_lower_orbit_ends"] * oldc["walks"])
    pc = un / nn
    more["coupled_model_128bit_kappa0.72"] = {"walks": nn, "unmerged": round(pc, 5), "se": round(math.sqrt(pc * (1 - pc) / nn), 5)}
    out["more_integers"] = more
    for k, v in more.items():
        print("  ", k, v)
    json.dump(out, open("f_extra.json", "w"), indent=1, default=str)
    print(f"total {time.time()-t0:.0f}s")
