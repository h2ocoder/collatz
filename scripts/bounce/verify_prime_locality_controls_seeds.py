"""
verify_prime_locality_controls_seeds.py — two follow-ups to verify_prime_locality_controls.py.

(1) Sampling variability of the random-subset positive control.  For iid samples of size W the
    population correlation of sample means equals the individual-level correlation, so
    r(mean_st, frac 3 mod 4) over many samples should scatter around r_ind = 0.470 with
    sd ~ (1 - r^2)/sqrt(999) ~ 0.025.  The probe (seed 20261003) got 0.450; my seed-777 run got
    0.402 (2.6 sd low).  Here: 30 seeds x 999 samples of 1e4 odd n in [1e6,1e7) (with replacement,
    as the probe did — duplicates ~11 per sample are negligible) -> mean and sd of r across seeds,
    for the three 2-adic predictors and the two null predictors.
(2) Small-sample bias of eta^2 at large k.  eta^2 for G groups on L points has expectation
    ~ (G-1)/(L-1) under the null, i.e. the between-class variance picks up ~ (G-1)/L * var(y).
    The per-bit increment of that bias is 2^(k-1)/L * var(y).  Compare with the observed excess
    over the flat ~38 steps^2 per bit at k = 13..16 on [1e5,1e6) and [1e6,1e7).

Outputs: verify_prime_locality_controls_seeds.json (same dir); log via tee.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_controls_seeds.py
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N = 10_000_000
T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


def collatz_st_tot(N):
    n = np.arange(N + 1, dtype=np.int64)
    val = n.copy()
    st = np.zeros(N + 1, dtype=np.int32)
    first_below = n.copy()
    alive = np.arange(2, N + 1, dtype=np.int64)
    while alive.size:
        v = val[alive]
        odd = (v & 1) == 1
        v = np.where(odd, 3 * v + 1, v // 2)
        val[alive] = v
        st[alive] += 1
        dropped = v < alive
        first_below[alive[dropped]] = v[dropped]
        alive = alive[~dropped]
    tot = st.astype(np.int64)
    tot[:2] = 0
    link = first_below.copy()
    link[:2] = 1
    while not np.all(link[2:] == 1):
        tot += tot[link]
        link = link[link]
    return st, tot


def sieve(N):
    s = np.ones(N + 1, dtype=bool)
    s[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if s[p]:
            s[p * p::p] = False
    return s


log("arrays")
st, tot = collatz_st_tot(N)
assert tot[27] == 111 and st[27] == 96
isp = sieve(N)
assert isp.sum() == 664579
OUT = {}

# ---- (1) multi-seed random-subset control ----
lo, hi = 10 ** 6, 10 ** 7
odd = np.arange(lo + 1, hi, 2, dtype=np.int64)
v2 = np.zeros(N + 1, dtype=np.int8)
m3 = 3 * np.arange(N + 1, dtype=np.int64) + 1
for _ in range(40):
    e = (m3 & 1) == 0
    if not e.any():
        break
    v2[e] += 1
    m3 = np.where(e, m3 >> 1, m3)
stf = st.astype(float)
ind = {
    "frac 3 mod 4": float(np.corrcoef(((odd & 3) == 3).astype(float), stf[odd])[0, 1]),
    "frac 7 mod 8": float(np.corrcoef(((odd & 7) == 7).astype(float), stf[odd])[0, 1]),
    "mean v2(3n+1)": float(np.corrcoef(v2[odd].astype(float), stf[odd])[0, 1]),
    "frac 2 mod 3": float(np.corrcoef((odd % 3 == 2).astype(float), stf[odd])[0, 1]),
    "n_primes": float(np.corrcoef(isp[odd].astype(float), stf[odd])[0, 1]),
}
M, W = 999, 10 ** 4
seeds = list(range(30))
rs = {k: [] for k in ind}
log("multi-seed random-subset control")
for sd in seeds:
    rng = np.random.default_rng(1000 + sd)
    samp = odd[rng.integers(0, len(odd), size=(M, W))]
    mean_st = stf[samp].mean(1)
    preds = {
        "frac 3 mod 4": ((samp & 3) == 3).mean(1),
        "frac 7 mod 8": ((samp & 7) == 7).mean(1),
        "mean v2(3n+1)": v2[samp].mean(1),
        "frac 2 mod 3": (samp % 3 == 2).mean(1),
        "n_primes": isp[samp].sum(1).astype(float),
    }
    for k, pv in preds.items():
        rs[k].append(float(np.corrcoef(pv, mean_st)[0, 1]))
OUT["multi_seed"] = {}
print(f"  {len(seeds)} seeds x {M} samples of {W} odd n:  r(mean_st, predictor)")
print(f"  {'predictor':14s} {'individual r':>13s} {'mean r':>9s} {'sd r':>7s} {'min':>8s} {'max':>8s}  {'(1-r^2)/sqrt(M)':>16s}  z(probe)  z(seed777)")
probe = {"frac 3 mod 4": 0.4503, "frac 7 mod 8": 0.5284, "mean v2(3n+1)": -0.2933, "frac 2 mod 3": 0.0121, "n_primes": -0.0424}
mine = {"frac 3 mod 4": 0.402, "frac 7 mod 8": 0.441, "mean v2(3n+1)": -0.301, "frac 2 mod 3": 0.025, "n_primes": 0.045}
for k in ind:
    a = np.array(rs[k])
    asym = (1 - ind[k] ** 2) / np.sqrt(M)
    OUT["multi_seed"][k] = dict(individual_r=ind[k], mean_r=float(a.mean()), sd_r=float(a.std(ddof=1)), min_r=float(a.min()),
                                max_r=float(a.max()), asymptotic_sd=float(asym), probe_r=probe[k], seed777_r=mine[k],
                                z_probe=float((probe[k] - a.mean()) / a.std(ddof=1)), z_seed777=float((mine[k] - a.mean()) / a.std(ddof=1)))
    print(f"  {k:14s} {ind[k]:+13.4f} {a.mean():+9.4f} {a.std(ddof=1):7.4f} {a.min():+8.3f} {a.max():+8.3f}  {asym:16.4f}  "
          f"{(probe[k]-a.mean())/a.std(ddof=1):+7.2f}  {(mine[k]-a.mean())/a.std(ddof=1):+7.2f}")

# ---- (2) eta^2 small-sample bias at large k ----
log("eta^2 bias at large k")
lnn = np.zeros(N + 1)
lnn[1:] = np.log(np.arange(1, N + 1, dtype=np.float64))
OUT["eta2_bias"] = {}
for label, (lo_, hi_) in {"[1e5,1e6)": (10 ** 5, 10 ** 6), "[1e6,1e7)": (10 ** 6, 10 ** 7)}.items():
    idx = np.arange(lo_, hi_, dtype=np.int64)
    b, a = np.polyfit(lnn[idx], tot[idx].astype(float), 1)
    y = tot[idx] - (a + b * lnn[idx])
    L = len(y)
    var_y = float(y.var())
    bvs = []
    for k in range(1, 17):
        g = (idx & ((1 << k) - 1)).astype(np.int64)
        cnt = np.bincount(g)
        gm = np.bincount(g, weights=y) / cnt
        bvs.append(float((cnt * (gm - y.mean()) ** 2).sum() / L))
    bvs = np.array(bvs)
    incr = np.diff(np.concatenate([[0], bvs]))
    base = float(np.median(incr[:10]))
    rows = []
    print(f"  {label}: L = {L}, var = {var_y:.0f}, flat per-bit increment (median k<=10) = {base:.2f} steps^2")
    print(f"    k   observed incr   excess over flat   bias increment 2^(k-1)/L*var   excess - bias")
    for k in range(11, 17):
        bias = (1 << (k - 1)) / L * var_y
        rows.append(dict(k=k, incr=float(incr[k - 1]), excess=float(incr[k - 1] - base), bias_incr=float(bias),
                         residual=float(incr[k - 1] - base - bias)))
        print(f"    {k:2d}   {incr[k-1]:13.2f}   {incr[k-1]-base:16.2f}   {bias:28.2f}   {incr[k-1]-base-bias:13.2f}")
    # bias-corrected eta^2 at k = 16: (between - (G-1)/L var) / var
    G = 1 << 16
    e16 = bvs[15] / var_y
    e16c = (bvs[15] - (G - 1) / L * var_y) / var_y
    OUT["eta2_bias"][label] = dict(L=L, var=var_y, flat_increment=base, rows=rows, eta2_k16_raw=float(e16),
                                   eta2_k16_bias_corrected=float(e16c), linear_extrapolation_k16=float(16 * base / var_y))
    print(f"    eta^2 at k=16: raw {e16:.5f}; bias-corrected {e16c:.5f}; linear extrapolation 16*flat/var = {16*base/var_y:.5f}")

with open(os.path.join(HERE, "verify_prime_locality_controls_seeds.json"), "w") as f:
    json.dump(OUT, f, indent=1)
log("saved verify_prime_locality_controls_seeds.json")
