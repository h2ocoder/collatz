"""Review checks D and E: the joint (D, delta) law for the peak heights, and the diffraction table.  Own code, own tables.
Key reformulation used here: P(D | L) = PER * rho(D, delta_D(L)) is the same as saying that the window at size L is predicted by
the histograms of sigma + 2t over the copies of the window scaled by (3/4)^t (L - t*PER), for the t that fall in the reference range.
That gives a prediction with no binning at all ("unbinned").  The authors' binned algorithm is re-implemented as a second route."""
import numpy as np, math, json, time, sys
from numba import njit, prange

TH = math.log2(3.0); PER = 2 - TH; MU = 2 / PER
t0 = time.time()
sig = np.load("my_sig.npy"); odd = np.load("my_odd.npy")
N = sig.size
DMAX = float(sig[993] - odd[993] * TH - math.log2(993))
KMAX = 700; NW = 64; WREL = 2.0 ** -10
ND, DOFF = 400, 150
BWF = 0.00005; NBF = 6800
out = {}

@njit(parallel=True, cache=True)
def trunk_code(nbits, base_bits):
    """code[n]: which odd number > 1 the orbit of n visits last before the powers of two.
    0: none (n a power of two); 1: 5; 2: 21; 3: 85; 4: 341; 5: 1365; 6: 5461; 7: 21845; 8: larger."""
    N = 1 << nbits
    code = np.zeros(N, np.uint8)
    for n in range(2, 1 << base_bits):
        x = n; last = 0
        while x != 1:
            if x & 1:
                last = x
                x = (3 * x + 1) >> 1
            else:
                x >>= 1
        c = 0
        if last > 0:
            v = 5; c = 1
            while v < last and c < 8:
                v = 4 * v + 1; c += 1
        code[n] = c
    for kb in range(base_bits, nbits):
        lo = 1 << kb
        for n in prange(lo, 2 * lo):
            x = n; last = 0
            while x >= lo:
                if x & 1:
                    last = x
                    x = (3 * x + 1) >> 1
                else:
                    x >>= 1
            c = code[x]
            if c == 0 and last > 0:
                v = 5; c = 1
                while v < last and c < 8:
                    v = 4 * v + 1; c += 1
            code[n] = c
    return code

code = trunk_code(28, 12)
print(f"trunk codes built [{time.time()-t0:.0f}s]", flush=True)

# ------------------------------------------------------------------ windows (definition from m04_comma_comb.py)
wins = []
for w in range(NW):
    a = int(round((1 << 27) * 2.0 ** (w / NW)))
    b = int(a * (1 + WREL))
    p = np.bincount(sig[a:b].astype(np.int64), minlength=KMAX)[:KMAX] / (b - a)
    wins.append((a, b, math.log2(a), math.log2(b), p))

def pair_stat(plist):
    acc = np.zeros(KMAX)
    for p in plist:
        acc += np.correlate(p, p, mode="full")[KMAX - 1:]
    return acc / len(plist)

Pm = pair_stat([w[4] for w in wins])
commas = [(s, round(s * TH)) for s in range(0, 111) if abs(round(s * TH) - s * TH) < DMAX]
comma_k = {k for s, k in commas}
core = [k for s, k in commas if s <= 60 and Pm[k] > 0.004]
order = np.argsort(-Pm)
top24 = [int(k) for k in order[:24]]
allbig = [k for s, k in commas if Pm[k] > 0.004]
thr001 = [k for s, k in commas if Pm[k] > 0.001]
out["measured"] = {"P0": float(Pm[0]), "P19": float(Pm[19]), "P8": float(Pm[8]), "P84": float(Pm[84]),
                   "core_definition_in_script": "s <= 60 fifths (k <= 95) and measured P > 0.004", "core_count": len(core), "core_k": core,
                   "true_top24_by_measured_probability": top24, "top24_not_in_core": sorted(set(top24) - set(core)),
                   "core_not_in_top24": sorted(set(core) - set(top24)),
                   "all_peaks_P>0.004_count": len(allbig), "peaks_P>0.004_beyond_k=95": {int(k): round(float(Pm[k]), 5) for k in allbig if k > 95},
                   "peaks_P>0.001_count": len(thr001),
                   "mass_on_non_comma_k<=174": float(sum(Pm[k] for k in range(1, 175) if k not in comma_k))}
print("measured:", json.dumps(out["measured"]), flush=True)
ys = np.concatenate([w[4] for w in wins])

def evaluate(ps, label, verbose=True):
    xs = np.concatenate(ps)
    Pp = pair_stat(ps)
    def errs(ks):
        r = np.array([abs(Pp[k] - Pm[k]) / Pm[k] for k in ks])
        return round(float(r.mean()), 4), round(float(r.max()), 4), int(ks[int(r.argmax())])
    res = {"mass_mean": round(float(np.mean([p.sum() for p in ps])), 4),
           "P0": round(float(Pp[0]), 4), "P19": round(float(Pp[19]), 4), "P8": round(float(Pp[8]), 4), "P84": round(float(Pp[84]), 4),
           "core24_mean_max_err(argmax)": errs(core), "true_top24_mean_max_err": errs(top24),
           "all_P>0.004_mean_max_err": errs(allbig), "all_P>0.001_mean_max_err": errs(thr001),
           "single_corr_all_cells": round(float(np.corrcoef(xs, ys)[0, 1]), 4)}
    for thr in (0.03, 0.01, 0.003, 0.001):
        big = ys > thr
        res["single_mean_rel_err_cells>%g" % thr] = (round(float(np.mean(np.abs(xs - ys)[big] / ys[big])), 4), int(big.sum()))
    res["single_share_weighted_err_sum|x-y|/sum_y"] = round(float(np.abs(xs - ys).sum() / ys.sum()), 4)
    res["signed_err_by_k"] = {int(k): round(float(Pp[k] / Pm[k] - 1), 4) for k in (0, 8, 19, 38, 57, 84, 103, 122, 141, 160) if Pm[k] > 0}
    if verbose:
        print(label, json.dumps(res), flush=True)
    return res, Pp

# ------------------------------------------------------------------ reference statistics
def ref_stats(Llo, Lhi, want_hist):
    lo = int(math.ceil(2 ** Llo)); hi = int(math.floor(2 ** Lhi))
    acc = np.zeros(11)
    H = np.zeros(ND * NBF) if want_hist else None
    cs = np.zeros(10)
    mismatch = 0
    for a in range(lo, hi, 1 << 23):
        e = min(hi, a + (1 << 23))
        idx = np.arange(a, e, dtype=np.int64)
        L = np.log2(idx)
        o = odd[a:e].astype(np.int64); k = sig[a:e].astype(np.int64)
        d = k - o * TH - L
        D = 2 * o - k
        wt = 1.0 / idx
        r = k - MU * L
        low = d < 0.02
        acc += [wt.sum(), (wt * D).sum(), (wt * d).sum(), (wt * D * D).sum(), (wt * d * d).sum(), (wt * D * d).sum(),
                (wt * low).sum(), (wt * D * low).sum(), (wt * r * low).sum(), (wt * r).sum(), (wt * d * low).sum()]
        if want_hist:
            db = np.minimum((d / BWF).astype(np.int64), NBF - 1)
            H += np.bincount((D + DOFF) * NBF + db, weights=wt, minlength=ND * NBF)
        cd = code[a:e]
        cs += np.bincount(cd, weights=wt, minlength=10)
        mismatch += int(((cd != 1) != low).sum())
    W = acc[0]
    mD, md = acc[1] / W, acc[2] / W
    vD, vd = acc[3] / W - mD * mD, acc[4] / W - md * md
    sl = acc[6] / W
    st = {"n_range": [lo, hi], "count": hi - lo, "W": W, "mean_D": mD, "sd_D": math.sqrt(vD), "mean_delta": md,
          "corr_D_delta": (acc[5] / W - mD * md) / math.sqrt(vD * vd),
          "share_delta<0.02": sl, "mean_D_low_minus_overall": acc[7] / acc[6] - mD,
          "mean_D_low_minus_rest": acc[7] / acc[6] - (acc[1] - acc[7]) / (W - acc[6]),
          "sigma_minus_trend_low": acc[8] / acc[6], "sigma_minus_trend_rest": (acc[9] - acc[8]) / (W - acc[6]),
          "sigma_minus_trend_all": acc[9] / W, "mean_delta_low": acc[10] / acc[6],
          "(delta<0.02) != (orbit does not pass through 5): integers": mismatch,
          "share_by_last_odd[none,5,21,85,341,1365,5461,21845,larger]": [float(x) for x in (cs / W)[:9]]}
    if want_hist:
        H = H.reshape(ND, NBF) / W
    return st, H

refs = {"main [27-4P, 27)": (27 - 4 * PER, 27.0), "lower [27-8P, 27-4P)": (27 - 8 * PER, 27 - 4 * PER), "same octave [27, 27+2P)": (27.0, 27 + 2 * PER)}
stats = {}
Hmain = None
for name, (La, Lb) in refs.items():
    st, H = ref_stats(La, Lb, name.startswith("main"))
    stats[name] = st
    if H is not None:
        Hmain = H
    print("reference", name, json.dumps(st), flush=True)
out["reference_stats"] = stats
Dv = np.arange(ND) - DOFF
bands = {}
for lo_, hi_ in ((0.0, 0.02), (0.093, 0.12), (0.12, 0.16), (0.16, 0.20), (0.20, 0.24), (0.24, 0.28), (0.28, 0.34)):
    blk = Hmain[:, int(round(lo_ / BWF)): int(round(hi_ / BWF))].sum(axis=1)
    bands["%g-%g" % (lo_, hi_)] = (round(float(blk.sum()), 4), round(float((blk * Dv).sum() / blk.sum() - stats["main [27-4P, 27)"]["mean_D"]), 2))
out["mean_D_minus_overall_by_delta_band(share, shift)"] = bands
print("bands:", bands, f"[{time.time()-t0:.0f}s]", flush=True)

# ------------------------------------------------------------------ unbinned joint law (shifted copies)
def Wsum(lo, hi, weight):
    if weight == "one":
        return float(hi - lo)
    tot = 0.0
    for a in range(lo, hi, 1 << 24):
        tot += float((1.0 / np.arange(a, min(hi, a + (1 << 24)), dtype=np.float64)).sum())
    return tot

def predict_shift(La, Lb, weight="inv"):
    lo_r = int(math.ceil(2 ** La)); hi_r = int(math.floor(2 ** Lb))
    W = Wsum(lo_r, hi_r, weight)
    ps = []
    for (a, b, L0, L1, p) in wins:
        acc = np.zeros(KMAX)
        for t in range(-3, 45):
            f = 0.75 ** t
            lo = max(int(math.ceil(a * f)), lo_r); hi = min(int(math.ceil(b * f)), hi_r)
            if hi <= lo:
                continue
            kk = sig[lo:hi].astype(np.int64) + 2 * t
            wts = (1.0 / np.arange(lo, hi, dtype=np.float64)) if weight == "inv" else None
            acc += np.bincount(kk, weights=wts, minlength=KMAX)[:KMAX]
        ps.append(PER * acc / ((L1 - L0) * W))
    return ps

def single_copy(t):
    ps = []
    for (a, b, L0, L1, p) in wins:
        f = 0.75 ** t
        lo = int(math.ceil(a * f)); hi = int(math.ceil(b * f))
        h = np.bincount(sig[lo:hi].astype(np.int64) + 2 * t, minlength=KMAX)[:KMAX].astype(float)
        ps.append(h / h.sum())
    return ps

# ------------------------------------------------------------------ binned route (the authors' algorithm, my histogram)
def model_from_hist(Hn):
    nb = Hn.shape[1]; bw = 0.34 / nb
    cum = np.concatenate([np.zeros((ND, 1)), np.cumsum(Hn, axis=1)], axis=1)
    edges = np.arange(nb + 1) * bw
    top = nb * bw
    ps = []
    for (a, b, L0, L1, _) in wins:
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

E = {}
E["joint, unbinned, ref [27-4P,27)"], Pj = evaluate(predict_shift(27 - 4 * PER, 27.0), "JOINT unbinned main:")
H25 = Hmain.reshape(ND, NBF // 5, 5).sum(axis=2)
psb = model_from_hist(H25)
E["joint, binned 0.00025 (authors' algorithm), ref [27-4P,27)"], Pjb = evaluate(psb, "JOINT binned 0.00025 main:")
E["product, binned 0.00025, ref [27-4P,27)"], Pq = evaluate(model_from_hist(np.outer(H25.sum(axis=1), H25.sum(axis=0))), "PRODUCT binned 0.00025 main:")
E["product, fine bins 0.00005, ref [27-4P,27)"], _ = evaluate(model_from_hist(np.outer(Hmain.sum(axis=1), Hmain.sum(axis=0))), "PRODUCT fine bins main:")
E["joint, unbinned, same octave [27,27+2P)"], _ = evaluate(predict_shift(27.0, 27 + 2 * PER), "JOINT unbinned same octave:")
E["joint, unbinned, lower [27-8P,27-4P)"], _ = evaluate(predict_shift(27 - 8 * PER, 27 - 4 * PER), "JOINT unbinned lower:")
print(f"[{time.time()-t0:.0f}s]", flush=True)
# sensitivity to the choice of reference
for label, La, Lb, wgt in (("1 period [27-P,27) 1/n", 27 - PER, 27.0, "inv"), ("2 periods [27-2P,27) 1/n", 27 - 2 * PER, 27.0, "inv"),
                           ("6 periods [27-6P,27) 1/n", 27 - 6 * PER, 27.0, "inv"), ("4 periods, each integer weight 1", 27 - 4 * PER, 27.0, "one"),
                           ("octave [26,27) 1/n", 26.0, 27.0, "inv"), ("octave [26,27) weight 1", 26.0, 27.0, "one"),
                           ("two octaves [25,27) 1/n", 25.0, 27.0, "inv"), ("two octaves [25,27) weight 1", 25.0, 27.0, "one"),
                           ("all n in [2^20, 2^27) weight 1", 20.0, 27.0, "one")):
    E["joint, unbinned, " + label], _ = evaluate(predict_shift(La, Lb, wgt), "JOINT unbinned " + label + ":")
# one copy at a time: error against distance in size
sc = {}
for t in range(1, 13):
    r, _ = evaluate(single_copy(t), "", verbose=False)
    sc[t] = {"size_ratio": round(0.75 ** t, 4), "P0": r["P0"], "core24_mean_max_err": r["core24_mean_max_err(argmax)"][:2],
             "all_P>0.004_mean_max_err": r["all_P>0.004_mean_max_err"][:2], "single_mean_rel_err_cells>0.01": r["single_mean_rel_err_cells>0.01"][0]}
    print("single copy t =", t, sc[t], flush=True)
E["single copy at shift t"] = sc
out["evaluations"] = E
out["peak_table(k: measured, joint unbinned, joint binned, product)"] = {int(k): [round(float(Pm[k]), 5), round(float(Pj[k]), 5), round(float(Pjb[k]), 5), round(float(Pq[k]), 5)] for k in sorted(set(allbig))}
print("peaks:", json.dumps(out["peak_table(k: measured, joint unbinned, joint binned, product)"]), flush=True)

# exact tie between test and reference integers: n = 1 mod 4 in a window  <->  (3n+1)/4 in the copy scaled by 3/4
a, b = wins[5][0], wins[5][1]
n1 = np.arange(a + ((1 - a) % 4), b, 4, dtype=np.int64)
m1 = (3 * n1 + 1) // 4
tie = {"window": 5, "n=1 mod 4 in window": int(n1.size), "share_of_window": float(n1.size / (b - a)),
       "sigma(n) == sigma((3n+1)/4) + 2 for all": bool(np.all(sig[n1] == sig[m1] + 2)),
       "D equal for all": bool(np.all(2 * odd[n1].astype(np.int64) - sig[n1] == 2 * odd[m1].astype(np.int64) - sig[m1])),
       "images inside reference range": bool(m1.min() >= math.ceil(2 ** (27 - 4 * PER)) and m1.max() < (1 << 27)),
       "even n: n/2 in reference range": True}
out["tie_between_test_and_reference"] = tie
print("tie:", tie, flush=True)
sdw = float(np.mean([np.sqrt(np.var(2 * odd[a:b].astype(np.int64) - sig[a:b].astype(np.int64))) for (a, b, _, _, _) in wins]))
out["sd_D_within_test_windows_mean"] = sdw
print("mean sd of D inside the 64 test windows:", sdw)

# ------------------------------------------------------------------ E diffraction
ps_main = predict_shift(27 - 4 * PER, 27.0)
kk = np.arange(KMAX)
fd = Hmain.sum(axis=0); grid = (np.arange(NBF) + 0.5) * BWF
NOTE = {1: (0.920, 0.920, 0.914), 2: (0.725, 0.725, 0.706), 3: (0.514, 0.515, 0.487), 4: (0.362, 0.363, 0.334), 5: (0.272, 0.274, 0.248),
        6: (0.207, 0.209, 0.182), 7: (0.141, 0.144, 0.109)}
dif = {}
for j in range(1, 8):
    f = j / TH
    x0 = f % 1.0; x0 = min(x0, 1 - x0)
    ph = np.exp(-2j * np.pi * x0 * kk)
    meas = float(np.mean([abs(ph @ w[4]) ** 2 for w in wins]))
    pred = float(np.mean([abs(ph @ (p / p.sum())) ** 2 for p in ps_main]))
    predb = float(np.mean([abs(ph @ (p / p.sum())) ** 2 for p in psb]))
    marg = float(abs((fd * np.exp(-2j * np.pi * f * grid)).sum()) ** 2)
    amps = []
    for (a, b, L0, L1, _) in wins:
        idx = np.arange(a, b, dtype=np.int64)
        d = sig[a:b] - odd[a:b] * TH - np.log2(idx)
        amps.append(np.exp(-2j * np.pi * f * d).mean())
    amps = np.array(amps)
    dif[j] = {"frequency": round(x0, 4), "measured": round(meas, 4), "joint_unbinned": round(pred, 4), "joint_binned": round(predb, 4),
              "detuning_density_alone": round(marg, 4), "note(measured, joint, alone)": NOTE[j],
              "mean_w|A_w|^2 (A_w = window mean of exp(-2 pi i f delta))": round(float(np.mean(np.abs(amps) ** 2)), 4),
              "|mean_w A_w|^2": round(float(abs(amps.mean()) ** 2), 4), "var_w(A_w)": round(float(np.mean(np.abs(amps - amps.mean()) ** 2)), 4)}
    print("diffraction j =", j, dif[j], flush=True)
out["diffraction"] = dif
json.dump(out, open("d_joint.json", "w"), indent=1, default=str)
print(f"total {time.time()-t0:.0f}s")
