"""Review: last checks. 1 detuning gap (exhaustive); 2 joint law with references that are not a whole number of periods
(the 'about 4% too high' sentence), second independent implementation, top-24 cross-check; 3 more integers at 512/1024 bits."""
import math, json, time
import numpy as np
from multiprocessing import Pool
import b_integers as bi

TH = math.log2(3.0); PER = 2 - TH; MU = 2 / PER
KMAX = 700
CORE = [0, 3, 8, 11, 16, 19, 24, 27, 30, 32, 35, 38, 46, 49, 54, 57, 62, 65, 73, 76, 84, 89, 92, 95]

def run(task):
    key, st, _ = bi.job(task)
    return key, st

def cdiv(p, q):
    return -((-p) // q)

if __name__ == "__main__":
    t0 = time.time(); out = {}
    sig = np.load("my_sig.npy"); odd = np.load("my_odd.npy")
    N = sig.size
    # ---- 1. the gap in the detuning, every n < 2^28
    parts = {}; top_low = 0; top_n = 0; lo_above = 9.0; hi_below = 0.0; dmax = (0.0, 0)
    for s in range(0, N, 1 << 24):
        a = max(s, 1); e = s + (1 << 24)
        n = np.arange(a, e, dtype=np.int64)
        d = sig[a:e].astype(np.float64) - odd[a:e].astype(np.float64) * TH - np.log2(n.astype(np.float64))
        i = int(np.argmax(d))
        if d[i] > dmax[0]:
            dmax = (float(d[i]), int(n[i]))
        for v in n[(d > 0.0146) & (d < 0.0931)]:
            v = int(v); j = 0
            while v % 2 == 0:
                v //= 2; j += 1
            parts.setdefault(v, []).append(j)
        if s >= N // 2:
            top_n += d.size; top_low += int((d < 0.0146).sum())
            lo_above = min(lo_above, float(d[d > 0.05].min())); hi_below = max(hi_below, float(d[d < 0.05].max()))
    out["gap"] = {"integers_with_0.0146<delta<0.0931": {str(v): {"count": len(js), "delta": round(float(sig[v] - odd[v] * TH - math.log2(v)), 5)} for v, js in sorted(parts.items())},
                  "top_octave_share_below_0.0146": top_low / top_n, "top_octave_smallest_above_0.05": lo_above, "top_octave_largest_below_0.05": hi_below, "max_delta": dmax}
    print("gap:", out["gap"], f"[{time.time()-t0:.0f}s]", flush=True)
    # ---- 2. joint law, written afresh (unbinned, 1/n weights), references with and without whole periods
    wins = []
    for w in range(64):
        a = int(round((1 << 27) * 2.0 ** (w / 64))); b = int(a * (1 + 2.0 ** -10))
        wins.append((a, b, np.bincount(sig[a:b].astype(np.int64), minlength=KMAX)[:KMAX] / (b - a)))
    def pair_stat(pl):
        acc = np.zeros(KMAX)
        for p in pl:
            acc += np.correlate(p, p, mode="full")[KMAX - 1:]
        return acc / len(pl)
    def predict(La, Lb):
        lo_r = int(math.ceil(2.0 ** La)); hi_r = int(math.ceil(2.0 ** Lb))
        W = math.log(hi_r / lo_r) + 0.5 / lo_r - 0.5 / hi_r
        ps = []
        for (a, b, _) in wins:
            acc = np.zeros(KMAX + 64)
            for t in range(1, 14):
                lo = max(cdiv(a * 3 ** t, 4 ** t), lo_r); hi = min(cdiv(b * 3 ** t, 4 ** t), hi_r)
                if hi <= lo:
                    continue
                k = sig[lo:hi].astype(np.int64) + 2 * t
                acc += np.bincount(k, weights=1.0 / np.arange(lo, hi, dtype=np.float64), minlength=KMAX + 64)[:KMAX + 64]
            ps.append(PER * acc[:KMAX] / (W * math.log2(b / a)))
        return ps
    Pm_all = pair_stat([w[2] for w in wins])
    def evaluate(ps, sel):
        Pm_ = pair_stat([wins[i][2] for i in sel])
        Pp = pair_stat([ps[i] for i in sel]); Pn = pair_stat([ps[i] / ps[i].sum() for i in sel])
        m = np.array([ps[i].sum() for i in sel])
        r = np.array([(Pp[k] - Pm_[k]) / Pm_[k] for k in CORE]); rn = np.array([(Pn[k] - Pm_[k]) / Pm_[k] for k in CORE])
        q = np.array([Pp[k] / Pn[k] - 1 for k in CORE])
        f = lambda x: round(float(x), 4)
        return {"windows": len(sel), "mass_mean": f(m.mean()), "mass_min_max": [f(m.min()), f(m.max())], "mean_of_mass_squared": f((m * m).mean()),
                "as_computed: signed_mean, abs_mean, min, max": [f(r.mean()), f(np.abs(r).mean()), f(r.min()), f(r.max())],
                "each window rescaled to mass 1: signed_mean, abs_mean, min, max": [f(rn.mean()), f(np.abs(rn).mean()), f(rn.min()), f(rn.max())],
                "effect of uneven lattice counting (as computed / rescaled - 1): mean, min, max": [f(q.mean()), f(q.min()), f(q.max())],
                "P0_as_computed": f(Pp[0])}
    refs = [("main, 4 periods [27-4P, 27)", 27 - 4 * PER, 27.0), ("2 periods [27-2P, 27)", 27 - 2 * PER, 27.0), ("octave [26, 27)", 26.0, 27.0),
            ("2 periods [26-2P, 26)", 26 - 2 * PER, 26.0), ("octave [25, 26)", 25.0, 26.0), ("octave [25.5, 26.5)", 25.5, 26.5), ("two octaves [25, 27)", 25.0, 27.0),
            ("1.5 octaves [25.5, 27)", 25.5, 27.0)]
    J2 = {}
    for name, La, Lb in refs:
        ps = predict(La, Lb)
        J2[name] = {"periods": round((Lb - La) / PER, 3), "all 64 windows": evaluate(ps, list(range(64))), "first 53 windows (two whole periods of phase)": evaluate(ps, list(range(53)))}
        print(name, json.dumps(J2[name]), flush=True)
        if name.startswith("main"):
            Pp = pair_stat(ps)
            order = [int(k) for k in np.argsort(-Pm_all)[:40]]
            top24 = order[:24]
            err = {k: float((Pp[k] - Pm_all[k]) / Pm_all[k]) for k in order}
            e24 = np.array([abs(err[k]) for k in top24]); ec = np.array([abs((Pp[k] - Pm_all[k]) / Pm_all[k]) for k in CORE])
            J2["top24_check"] = {"P_measured": {k: round(float(Pm_all[k]), 5) for k in (0, 19, 8, 84)}, "P_joint": {k: round(float(Pp[k]), 5) for k in (0, 19, 8, 84)},
                                 "top24_by_measured_height": top24, "in_top24_but_not_scored": [k for k in top24 if k not in CORE],
                                 "scored_but_not_in_top24": [k for k in CORE if k not in top24],
                                 "rank_and_height_and_error": {k: [order.index(k) + 1, round(float(Pm_all[k]), 5), round(err[k], 4)] for k in order[:30]},
                                 "scored_set_mean_max": [round(float(ec.mean()), 4), round(float(ec.max()), 4)], "true_top24_mean_max": [round(float(e24.mean()), 4), round(float(e24.max()), 4)]}
            print("top24:", json.dumps(J2["top24_check"]), flush=True)
    out["joint_law_partial_periods"] = J2
    print(f"[{time.time()-t0:.0f}s]", flush=True)
    del sig, odd
    # ---- 3. more integers at 512 and 1024 bits
    tasks = [(512, 3, 2500, 910000 + k, 0, False) for k in range(60)] + [(1024, 3, 1250, 920000 + k, 0, False) for k in range(60)]
    agg = {}
    with Pool(4) as pool:
        for key, st in pool.imap_unordered(run, tasks, chunksize=1):
            a = agg.setdefault(key, [0] * len(st))
            for i in range(len(st)):
                a[i] += st[i]
    tl = np.load("c_long_315800.npy"); tt = np.where(tl == 0, 10 ** 9, tl)
    def S(x):
        j0 = int(math.floor(x)); fr = x - j0
        s0 = float((tt > j0).mean()); s1 = float((tt > j0 + 1).mean())
        return s0 + fr * (s1 - s0)
    BI = json.load(open("b_integers.json"))
    more = {}
    for B in (512, 1024):
        st = agg[(B, 3)]; old = BI["%d_3" % B]
        n = st[0] + old["samples"]; nd = st[1] + round(old["share_different"] * old["samples"])
        p = nd / n; se = math.sqrt(p * (1 - p) / n)
        c = S(MU * B); cse = math.sqrt(c * (1 - c) / tt.size); slope = (S(MU * B + 50) - S(MU * B - 50)) / 100
        more[B] = {"samples_total": n, "new_batch": [st[0], round(st[1] / st[0], 5)], "old_batch": [old["samples"], old["share_different"]], "share_different": round(p, 5), "se": round(se, 5),
                   "equal_share_percent": round(100 * (1 - p), 2), "chain_at_4.82B": round(c, 5), "chain_se": round(cse, 5), "gap": round(p - c, 5), "gap_se": round(math.sqrt(se ** 2 + cse ** 2), 5),
                   "gap_in_steps_early": round((p - c) / (-slope), 1), "steps_se": round(math.sqrt(se ** 2 + cse ** 2) / (-slope), 1), "merged_within_60_new_batch": round(st[2] / st[0], 4)}
        print("  ", B, more[B], flush=True)
    out["more_integers"] = more
    json.dump(out, open("g_final.json", "w"), indent=1, default=str)
    print(f"total {time.time()-t0:.0f}s")
