"""Review check C (the tail) and the decomposition of the 64-bit bias (check B)."""
import random, math, sys, time, json
import numpy as np
from multiprocessing import Pool
import c_chain as cc           # my own module (review code), not the authors'
from c_chain import P3, ext, TH, MU

GRID = [116, 154, 231, 308, 463, 617, 925, 1234, 1850, 2467, 3700, 4934, 7400, 9869, 14800, 19737, 29600, 39475, 59200, 78950,
        118425, 157900, 236850, 315800]

def coupled2(args):
    """Chain and sizes driven by the same coins.  sx = log2 of the current lower orbit ("x" of the chain; y = 3^d x + c is never
    smaller).  At a role swap (d = 0, c odd, x odd) the new x is old y / 2, so sx goes down by 1.  The pair ends when sx <= kappa."""
    a, B, n, seed, kappas = args
    rnd = random.Random(seed); grb = rnd.getrandbits
    nk = len(kappas)
    res = np.zeros((n, nk + 2), np.int32)
    up = TH - 1.0
    for w in range(n):
        sx = B - 1 + math.log2(1.0 + rnd.random())
        d = a; c = 0; tau = 0; j = 0; nxt = 0; nsw = 0
        buf = 0; nb = 0
        while nxt < nk:
            if nb == 0:
                buf = grb(60); nb = 60
            p = buf & 1; buf >>= 1; nb -= 1
            j += 1
            if tau == 0:
                if c & 1 == 0:
                    if p:
                        c = (3 * c + 1 - P3[d]) >> 1; sx += up
                    else:
                        c >>= 1; sx -= 1.0
                else:
                    if p == 0:
                        d += 1
                        if d >= len(P3):
                            ext(d + 8)
                        c = (3 * c + 1) >> 1; sx -= 1.0
                    elif d >= 1:
                        d -= 1
                        c = (c - P3[d]) >> 1; sx += up
                    else:
                        d = 1
                        c = (1 - 3 * c) >> 1; sx -= 1.0; nsw += 1
                if d == 0 and c == 0:
                    tau = j
            else:
                if p:
                    sx += up
                else:
                    sx -= 1.0
            while nxt < nk and sx <= kappas[nxt]:
                res[w, 2 + nxt] = j
                nxt += 1
        res[w, 0] = tau; res[w, 1] = nsw
    return (a, B), res

def nb_long(args):
    seed, J, tb = args
    rnd = random.Random(seed); t0 = time.time(); out = []
    while time.time() - t0 < tb:
        out.append(cc.block_walk(0, 1, J, rnd)[0])
    return np.array(out, np.int32)

if __name__ == "__main__":
    t0 = time.time()
    out = {}
    tl = np.load("c_long_315800.npy")
    sh = np.load("c_short.npz")["plain_1_620"]
    N = tl.size
    # ---------------- tail
    edges = np.array(GRID)
    def surv_counts(t):
        tt = np.where(t == 0, 10 ** 9, t)
        return np.array([(tt > j).sum() for j in GRID])
    alive = surv_counts(tl)
    S = alive / N
    se = np.sqrt(S * (1 - S) / N)
    # bootstrap through the multinomial of "died in grid interval"
    died = np.concatenate([[N - alive[0]], alive[:-1] - alive[1:], [alive[-1]]])
    rng = np.random.default_rng(5)
    boot = rng.multinomial(N, died / N, size=4000)
    Sb = (N - np.cumsum(boot, axis=1)[:, :-1]) / N
    lj = np.log(edges)
    def slope(Svals, lo, hi):
        sel = (edges >= lo) & (edges <= hi)
        return np.polyfit(lj[sel], np.log(Svals[sel]), 1)[0]
    NOTE_T = {116: 6.3, 308: 8.4, 617: 9.9, 1234: 11.3, 2467: 12.4, 4934: 13.1, 9869: 13.5, 19737: 13.9, 39475: 13.7, 78950: 14.1}
    NOTE_S = {308: 0.479, 617: 0.399, 1234: 0.322, 2467: 0.250, 4934: 0.186, 9869: 0.136, 19737: 0.099, 39475: 0.069, 78950: 0.050}
    print(f"long run: {N} walks from (1,0) to 315800 steps; survivors at the end: {alive[-1]}")
    print(" steps   bits    S(j)     se       S*sqrt(j)  se    | note S, note S*sqrt(j)")
    rows = {}
    for i, j in enumerate(GRID):
        v = S[i] * math.sqrt(j); vs = se[i] * math.sqrt(j)
        rows[j] = {"bits": round(j / MU, 1), "S": float(S[i]), "se": float(se[i]), "S_sqrt_j": v, "se_S_sqrt_j": vs, "survivors": int(alive[i])}
        print(f"{j:7d} {j/MU:7.0f}  {S[i]:.5f} {se[i]:.5f}   {v:6.3f}  {vs:.3f}   | {NOTE_S.get(j, '')}  {NOTE_T.get(j, '')}")
    out["tail_rows"] = rows
    ex = {}
    for lo, hi in ((116, 2467), (2467, 19737), (9869, 78950), (19737, 78950), (19737, 315800), (78950, 315800), (39475, 315800), (157900, 315800)):
        s0 = slope(S, lo, hi)
        sb = np.array([slope(Sb[k], lo, hi) for k in range(0, 4000, 4)])
        i1 = GRID.index(lo); i2 = GRID.index(hi)
        two = math.log(S[i2] / S[i1]) / math.log(hi / lo)
        q = S[i2] / S[i1]
        two_se = math.sqrt((1 - q) / (q * alive[i1])) / math.log(hi / lo)
        ex["%d-%d" % (lo, hi)] = {"bits": [round(lo / MU), round(hi / MU)], "regression_exponent": round(float(s0), 4), "bootstrap_se": round(float(sb.std()), 4),
                                  "two_point_exponent": round(two, 4), "two_point_se": round(two_se, 4)}
        print("local exponent", "%d-%d" % (lo, hi), ex["%d-%d" % (lo, hi)])
    out["local_exponents"] = ex
    Tb = Sb * np.sqrt(edges)[None, :]
    def idx(j):
        return GRID.index(j)
    for a_, b_ in ((19737, 78950), (19737, 315800), (78950, 315800), (39475, 315800), (4934, 19737)):
        dv = S[idx(b_)] * math.sqrt(b_) - S[idx(a_)] * math.sqrt(a_)
        ds = float((Tb[:, idx(b_)] - Tb[:, idx(a_)]).std())
        out["rise_%d_to_%d" % (a_, b_)] = (dv, ds)
        print(f"S*sqrt(j) at {b_} minus at {a_}: {dv:+.3f} +- {ds:.3f}")
    sel = [idx(j) for j in (29600, 39475, 59200, 78950)]
    c_auth = float(np.mean(S[sel] * np.sqrt(edges[sel]))); c_auth_se = float(np.mean(Tb[:, sel], axis=1).std())
    sel2 = [idx(j) for j in (118425, 157900, 236850, 315800)]
    c_far = float(np.mean(S[sel2] * np.sqrt(edges[sel2]))); c_far_se = float(np.mean(Tb[:, sel2], axis=1).std())
    out["constant_mean_over_29600..78950 (the authors' definition, their value 13.88)"] = (c_auth, c_auth_se)
    out["constant_mean_over_118425..315800"] = (c_far, c_far_se)
    print(f"mean of S*sqrt(j) over 29600..78950 (authors' 'constant', theirs 13.88): {c_auth:.3f} +- {c_auth_se:.3f};  over 118425..315800: {c_far:.3f} +- {c_far_se:.3f}")
    # authors' own numbers: how well do they pin a plateau?  (from their JSON: S and se at the five largest sizes)
    # ---------------- chain curve for small j (pooled) and comparison with the integers
    tt_l = np.where(tl == 0, 10 ** 9, tl); tt_s = np.where(sh == 0, 10 ** 9, sh)
    JF = 1200
    cnt_l = np.bincount(np.minimum(tt_l, JF + 1), minlength=JF + 2); cnt_s = np.bincount(np.minimum(tt_s, 621), minlength=JF + 2)
    Sl = 1 - np.cumsum(cnt_l)[:JF + 1] / N          # S(j), j = 0..JF, long run only
    Sp = Sl.copy()
    pooled = (np.cumsum(cnt_l)[:621] + np.cumsum(cnt_s)[:621]) / (N + sh.size)
    Sp[:621] = 1 - pooled                           # pooled for j <= 620
    def Sat(x):
        return float(np.interp(x, np.arange(JF + 1), Sp))
    out["chain_pooled"] = {"walks_j<=620": int(N + sh.size), "S(60)": Sat(60), "S(298)": Sat(298), "S(304.89)": Sat(304.89), "S(308)": Sat(308), "S(308.4)": Sat(308.4),
                           "S(617)": Sat(617), "se_at_308": math.sqrt(Sat(308) * (1 - Sat(308)) / (N + sh.size))}
    print("pooled chain (1,0):", out["chain_pooled"])
    BI = json.load(open("b_integers.json"))
    cmp_ = {}
    for B, j in ((64, 308), (128, 617), (256, 1234), (512, 2467), (1024, 4934), (2048, 9869), (4096, 19737), (8192, 39475), (16384, 78950)):
        r = BI["%d_3" % B]
        if j <= 620:
            s = Sat(MU * B); s_se = math.sqrt(s * (1 - s) / (N + sh.size))
        else:
            s = float(np.exp(np.interp(math.log(MU * B), lj, np.log(S)))); s_se = float(se[idx(j)])
        gap = r["share_different"] - s; gse = math.sqrt(r["se"] ** 2 + s_se ** 2)
        cmp_[B] = {"integers": round(r["share_different"], 4), "int_se": round(r["se"], 4), "chain_at_4.82B": round(s, 4), "chain_se": round(s_se, 4),
                   "note_chain": NOTE_S[j], "gap": round(gap, 4), "gap_se": round(gse, 4), "z": round(gap / gse, 1)}
        print("size", B, cmp_[B])
    out["integers_vs_chain"] = cmp_
    # ---------------- 64-bit decomposition
    arr = np.load("b_int64_ratio3.npy")
    tau, sx, sy = arr[:, 0], arr[:, 1], arr[:, 2]
    un = tau == 0
    n64 = tau.size
    ES = float(np.mean(np.interp(sx, np.arange(JF + 1), Sp)))
    ESmin = float(np.mean(np.interp(np.minimum(sx, sy), np.arange(JF + 1), Sp)))
    dec = {"samples": int(n64), "share_different": float(un.mean()), "mean_sigma_m": float(sx.mean()), "sd_sigma_m": float(sx.std()),
           "mean_sigma_3m": float(sy.mean()), "chain_S(4.82*64=308.4)": Sat(308.4), "chain_S(mean sigma)": Sat(float(sx.mean())),
           "E[S(sigma(m))] (chain read at each sample's own sigma, independent)": ES,
           "unmerged: share with sigma(3m) < sigma(m)": float((sy[un] < sx[un]).mean()),
           "unmerged: mean sigma(3m) - sigma(m)": float((sy[un] - sx[un]).mean()), "unmerged: sd": float((sy[un] - sx[un]).std()),
           "mean min(sigma(m), sigma(3m))": float(np.minimum(sx, sy).mean()), "E[S(min(sigma(m), sigma(3m)))]": ESmin,
           "S(298)-S(308)": Sat(298) - Sat(308)}
    for j in (40, 63, 80, 100, 120):
        pint = float(((tau == 0) | (tau > j)).mean())
        dec["P_int(not merged by %d) vs chain" % j] = (round(pint, 5), round(Sat(j), 5), round(math.sqrt(pint * (1 - pint) / n64), 5))
    r_int = (sx - tau)[~un]
    dec["integers: merges per 1000 samples by steps left after the merge [0-3, 4-9, 10-19, 20-39, 40-79, 80+]"] = \
        [round(1000 * float(((r_int >= lo) & (r_int <= hi)).sum()) / n64, 2) for lo, hi in ((0, 3), (4, 9), (10, 19), (20, 39), (40, 79), (80, 10 ** 6))]
    out["decomposition_64"] = dec
    for k, v in dec.items():
        print("   ", k, ":", v)
    sys.stdout.flush()
    # ---------------- coupled model with the lower orbit tracked through role swaps; neighbour chain tail
    KAP = (4.0, 3.0, 2.0, 1.0, 0.72, 0.0)
    jobs = []
    for a, B, n, m in ((1, 64, 10000, 30), (1, 128, 5000, 20), (1, 256, 3000, 20), (2, 64, 10000, 10), (3, 64, 10000, 10)):
        jobs += [(a, B, n, 9000 + 1000 * a + B + k, KAP) for k in range(m)]
    res = {}
    with Pool(4) as pool:
        for key, r in pool.imap_unordered(coupled2, jobs, chunksize=1):
            res.setdefault(key, []).append(r)
        nbt = np.concatenate(pool.map(nb_long, [(4242 + k, 78950, 20.0) for k in range(4)], chunksize=1))
    INT = {(1, 64): BI["64_3"], (1, 128): BI["128_3"], (1, 256): BI["256_3"], (2, 64): BI["64_9"], (3, 64): BI["64_27"]}
    cp = {}
    for key in sorted(res):
        r = np.concatenate(res[key])
        tau_m = r[:, 0]
        rec = {"walks": int(r.shape[0]), "mean_role_swaps": round(float(r[:, 1].mean()), 3),
               "integers": (round(INT[key]["share_different"], 4), round(INT[key]["se"], 4))}
        for i, kap in enumerate(KAP):
            te = r[:, 2 + i]
            u = (tau_m == 0) | (tau_m > te)
            p = float(u.mean())
            rec["kappa=%g" % kap] = {"unmerged_when_lower_orbit_ends": round(p, 4), "se": round(math.sqrt(p * (1 - p) / u.size), 4), "mean_end_step": round(float(te.mean()), 2)}
        if key == (1, 64):
            te = r[:, 2 + KAP.index(0.72)]
            mg = (tau_m > 0) & (tau_m <= te)
            rm = (te - tau_m)[mg]
            rec["model: merges per 1000 walks by steps left after the merge [0-3, 4-9, 10-19, 20-39, 40-79, 80+]"] = \
                [round(1000 * float(((rm >= lo) & (rm <= hi)).sum()) / r.shape[0], 2) for lo, hi in ((0, 3), (4, 9), (10, 19), (20, 39), (40, 79), (80, 10 ** 6))]
        cp["start(%d,0)_%dbit" % key] = rec
        print("coupled model", key, rec, flush=True)
    out["coupled_model_lower_orbit"] = cp
    tn = np.where(nbt == 0, 10 ** 9, nbt)
    nbr = {}
    for j in (30, 1000, 4934, 19737, 39475, 78950):
        s = float((tn > j).mean()); nbr[j] = (round(s, 5), round(s * math.sqrt(j), 3), round(math.sqrt(s * (1 - s) / tn.size) * math.sqrt(j), 3))
    out["neighbour_chain_(0,1)"] = {"walks": int(tn.size), "j: (S, S*sqrt(j), se)": nbr, "exact_S(30)": 1 - 0.43107}
    print("neighbour chain (0,1):", out["neighbour_chain_(0,1)"])
    json.dump(out, open("e_tail_bias.json", "w"), indent=1, default=str)
    print(f"total {time.time()-t0:.0f}s")
