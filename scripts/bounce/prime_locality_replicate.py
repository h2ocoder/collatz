"""
prime_locality_replicate.py — pre-registered out-of-sample replication of the one marginal non-null
in prime_locality_gaps.py.

Finding to replicate (range [1e6,1e7], odd 3-coprime n): the 5% most prime-poor +-500 neighbourhoods
(Z_500 bottom 5%) had mean size-detrended total stopping time +1.04 steps above the overall mean
(shift-null z = +2.16, p = 0.037); both tails pooled (|Z_500| top 10%): +0.77, p = 0.020.  That test
was chosen after looking at a bin plot (post hoc), so it needs a fresh range.

Pre-registered before running (fixed in this docstring):
  range R2 = [1e7, 1e8 - 5001], odd 3-coprime n (~3e7 points); tot_res = tot minus a cubic in ln n fitted
  on the range itself; Z_500(n) = (#primes in (n-500, n+500] excluding n - 1000/ln n) / sqrt(1000/ln n);
  masks: bottom 5% of Z (poor), top 5% (rich), top 10% of |Z| (anom); statistic: mean tot_res over mask
  minus overall mean; null: 300 circular shifts of the mask by >= 1e6 positions (preserves clustering and
  autocorrelation).  Prediction if the effect is real: poor5pct and anom10pct positive with z >~ 2
  (about +1.0 and +0.8 steps).  st versions are expected null either way.
  Also reported: Pearson r(D_500, tot_res) with a 100-shift null; gap correlation r(u, tot_res(p)) for
  primes in R2; the same pipeline on R1 = [1e6, 1e7 - 5001] as a same-processing baseline.

Outputs: prime_locality_replicate_results.json, prime_locality_replicate.log (via tee).
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/prime_locality_replicate.py
Memory ~8 GB peak, runtime a few minutes.
"""
import json
import os
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N = 100_000_000
RNG = np.random.default_rng(20261003)
T0 = time.time()
R = {"N": N}


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


def collatz_tot(N):
    cur = np.arange(N + 1, dtype=np.int64)
    st = np.zeros(N + 1, np.int16)
    dest = np.arange(N + 1, dtype=np.int64)
    active = np.arange(2, N + 1, dtype=np.int64)
    it = 0
    while active.size:
        c = cur[active]
        c = np.where((c & 1).astype(bool), 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        done = c < active
        dest[active[done]] = c[done]
        active = active[~done]
        it += 1
        if it % 50 == 0:
            log(f"  st iteration {it}, active {active.size}")
    del cur, active, c, done
    tot = st.astype(np.int32)
    tot[:2] = 0
    ptr = dest
    ptr[:2] = 1
    while True:
        tot = tot + tot[ptr]
        ptr = ptr[ptr]
        if np.all(ptr[2:] == 1):
            break
    del ptr
    return st, tot


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    return isp


log("Collatz arrays to 1e8")
st, tot = collatz_tot(N)
assert tot[27] == 111 and st[27] == 96 and tot[97] == 118 and tot[6171] == 261
# known: max total stopping time below 1e8 is 949 at n = 63728127 (OEIS A006877 / Roosendaal)
log(f"done: max tot {tot.max()} at n = {tot.argmax()} (expect 949 at 63728127)")
R["max_tot"] = dict(value=int(tot.max()), n=int(tot.argmax()))
log("sieve")
isp = sieve(N)
log(f"pi(1e8) = {isp.sum()} (expect 5761455)")
assert isp.sum() == 5761455
primes = np.flatnonzero(isp)
cs = np.concatenate([[0], np.cumsum(isp.astype(np.int64))])


def analyse(lo, hi, label):
    log(f"=== {label}: [{lo:.0e}, {hi}) ===")
    nb = np.arange(lo + 1, hi, 2, dtype=np.int64)
    nb = nb[nb % 3 != 0]
    L = len(nb)
    ln = np.log(nb.astype(np.float64))
    y = tot[nb].astype(np.float64)
    coef = np.polyfit(ln, y, 3)
    y_tr = y - np.polyval(coef, ln)
    y_st = st[nb].astype(np.float64)
    h = 500
    cnt = cs[nb + h + 1] - cs[nb - h + 1] - isp[nb]
    expc = 2 * h / ln
    D = cnt - expc
    Z = D / np.sqrt(expc)
    out = {"n": int(L), "cubic_coef": [float(c) for c in coef], "sd_tot_res": float(y_tr.std()), "sd_D": float(D.std()),
           "tails": {}, "gaps": {}}
    print(f"  n = {L}; sd tot_res {y_tr.std():.2f}; sd D_500 {D.std():.3f} (Poisson {np.sqrt(expc.mean()):.3f})")
    qlo, qhi = np.quantile(Z, [0.05, 0.95])
    qabs = np.quantile(np.abs(Z), 0.90)
    for tname, mask in (("poor5pct", Z <= qlo), ("rich5pct", Z >= qhi), ("anom10pct", np.abs(Z) >= qabs)):
        idx = np.flatnonzero(mask)
        shifts = RNG.integers(10 ** 6, L - 10 ** 6, size=300)
        for yname, yv in (("tot_res", y_tr), ("st", y_st)):
            obs = float(yv[idx].mean() - yv.mean())
            nulls = np.array([yv[(idx + int(s)) % L].mean() for s in shifts]) - yv.mean()
            p = float((np.abs(nulls) >= abs(obs)).mean())
            z = obs / nulls.std()
            out["tails"][f"{tname}_{yname}"] = dict(diff_vs_all=obs, null_sd=float(nulls.std()), z=float(z), p_shift=p,
                                                    n=int(len(idx)), mean_lnn_mask=float(ln[idx].mean()), mean_lnn_all=float(ln.mean()))
            print(f"  tail {tname:9s} {yname:7s}: mean minus overall = {obs:+.4f} (null sd {nulls.std():.4f}, z = {z:+.2f}, "
                  f"p_shift = {p:.3f}, n = {len(idx)}; mean ln n mask {ln[idx].mean():.4f} vs all {ln.mean():.4f})")
    # correlation with 100-shift null
    r_obs = float(np.corrcoef(D, y_tr)[0, 1])
    shifts = RNG.integers(10 ** 6, L - 10 ** 6, size=100)
    rs = np.array([np.corrcoef(D, np.roll(y_tr, int(s)))[0, 1] for s in shifts])
    out["corr_D500_tot_res"] = dict(r=r_obs, null_sd=float(rs.std()), p_shift=float((np.abs(rs) >= abs(r_obs)).mean()),
                                    iid_sd=float(1 / np.sqrt(L)))
    print(f"  r(D_500, tot_res) = {r_obs:+.5f}; shift-null sd {rs.std():.5f} ({rs.std()*np.sqrt(L):.1f}x iid); "
          f"p_shift = {out['corr_D500_tot_res']['p_shift']:.3f}")
    r_st = float(np.corrcoef(D, y_st)[0, 1])
    out["corr_D500_st"] = dict(r=r_st)
    print(f"  r(D_500, st) = {r_st:+.5f}")
    # gaps for primes in range
    i0 = np.searchsorted(primes, lo)
    i1 = np.searchsorted(primes, hi)
    pr = primes[i0:i1]
    gap = pr - primes[i0 - 1:i1 - 1]
    lnp = np.log(pr.astype(np.float64))
    u = gap / lnp
    ytr_p = tot[pr].astype(np.float64) - np.polyval(coef, lnp)
    r_gap = float(np.corrcoef(u, ytr_p)[0, 1])
    r_gap_st = float(np.corrcoef(u, st[pr].astype(np.float64))[0, 1])
    iso = u > 3
    typ = (u >= 0.5) & (u <= 1.5)
    d_iso = float(ytr_p[iso].mean() - ytr_p[typ].mean())
    se_iso = float(np.sqrt(ytr_p[iso].var(ddof=1) / iso.sum() + ytr_p[typ].var(ddof=1) / typ.sum()))
    out["gaps"] = dict(n_primes=int(len(pr)), r_u_tot_res=r_gap, iid_ci_halfwidth=float(1.96 / np.sqrt(len(pr))), r_u_st=r_gap_st,
                       isolated_minus_typical_tot_res=d_iso, ci=[d_iso - 1.96 * se_iso, d_iso + 1.96 * se_iso],
                       n_isolated=int(iso.sum()))
    print(f"  gaps: {len(pr)} primes; r(u, tot_res(p)) = {r_gap:+.5f} (iid 95% half-width {1.96/np.sqrt(len(pr)):.5f}); "
          f"r(u, st) = {r_gap_st:+.5f}; isolated(u>3, n={iso.sum()}) minus typical tot_res = {d_iso:+.3f} "
          f"[{d_iso-1.96*se_iso:+.3f},{d_iso+1.96*se_iso:+.3f}]")
    return out


R["R1_baseline"] = analyse(10 ** 6, 10 ** 7 - 5001, "R1 baseline (same processing)")
R["R2_replication"] = analyse(10 ** 7, 10 ** 8 - 5001, "R2 pre-registered replication")

with open(os.path.join(HERE, "prime_locality_replicate_results.json"), "w") as f:
    json.dump(R, f, indent=1)
log("saved prime_locality_replicate_results.json")
