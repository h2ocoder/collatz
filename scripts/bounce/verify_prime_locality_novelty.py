"""
verify_prime_locality_novelty.py — novelty/framing check of the prime_locality.py control claims.

(Collision-proof rename of verify_prime_locality_framing.py, which a parallel worker overwrote.)

Question 1 (framing): is eta^2(st | n mod 2^k) a 'prediction' or a restatement of
Terras 1976 / Everett 1977?  Terras: the T-parity vector of length k is a bijection
with n mod 2^k, so st(n) is an exact function of n mod 2^k whenever the stopping
segment uses <= k halvings.  We measure the fraction of n in each range whose
stopping time is exactly constant on its class mod 2^k (within-class variance 0);
this should equal Terras' density F(k) of stopping time <= k.

Question 2 (novelty / mechanism): the probe reported eta^2(tot_res | n mod 2^k)
= 0.0101 k, 'almost exactly linear in k', as a tidy numerical fact.  Derivation:
    tot(n) = k + o_k(n) + tot(T^k n),  o_k = # odd T-steps among the first k,
    o_k ~ Binomial(k, 1/2) over classes mod 2^k (Terras bijection), Var = k/4,
    E[tot(T^k n) | class] ~ a + b ln n + b (o_k ln 3 - k ln 2)   (linear fit),
so the between-class variance of tot grows by (1 + b ln 3)^2 / 4 per bit, and
    eta^2 per bit  =  (1 + b ln 3)^2 / (4 Var(tot_res))        [prediction P]
with b the fitted slope of tot vs ln n.  Var(tot_res) grows ~ ln n, so the
constant 0.0101 is range-dependent.  We (i) recompute the probe's numbers on
[1e6,1e7], (ii) compare the slope with P, (iii) repeat on [1e5,1e6] and
[1e7,1e8] to show the constant moves while the between-class variance per bit
does not, and (iv) check the k/4 binomial variance of o_k directly (odd stride
so no parity bits are frozen).

Question 3 (loose end): the probe's log shows KS p ~ 1e-15 for log10(gmax/n),
primes vs odd composites coprime to 3, with zero mean difference.  Check whether
the KS difference survives size-matching (resample composites to the primes'
1e5-window histogram).

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_novelty.py
"""
import json
import os
import time

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
T0 = time.time()
LN3 = np.log(3.0)


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


def collatz_arrays(N):
    n = np.arange(N + 1, dtype=np.int64)
    cur = n.copy()
    st = np.zeros(N + 1, np.int64)
    peak = n.copy()
    dest = n.copy()
    active = np.arange(2, N + 1)
    while active.size:
        c = cur[active]
        c = np.where(c & 1, 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        peak[active] = np.maximum(peak[active], c)
        done = c < n[active]
        dest[active[done]] = c[done]
        active = active[~done]
    assert peak.max() < 2 ** 62
    tot = st.copy()
    tot[:2] = 0
    gmax = peak.copy()
    ptr = dest.copy()
    ptr[:2] = 1
    while True:
        tot = tot + tot[ptr]
        gmax = np.maximum(gmax, gmax[ptr])
        ptr = ptr[ptr]
        if np.all(ptr[2:] == 1):
            break
    return st, dest, tot, gmax


def sieve(N):
    isp = np.ones(N + 1, dtype=bool)
    isp[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if isp[p]:
            isp[p * p::p] = False
    return isp


def eta2_parts(y, g):
    """eta^2, between-class variance, class counts, within-class variances."""
    cnt = np.bincount(g)
    s = np.bincount(g, weights=y)
    s2 = np.bincount(g, weights=y * y)
    mask = cnt > 0
    gm = s[mask] / cnt[mask]
    within_var = s2[mask] / cnt[mask] - gm ** 2
    between = (cnt[mask] * (gm - y.mean()) ** 2).sum()
    total = ((y - y.mean()) ** 2).sum()
    return between / total, between / len(y), cnt[mask], within_var


def odd_T_steps_first_k(nvals, k):
    """o_k(n): number of odd T-steps among the first k T-steps, T(n) = (3n+1)/2 or n/2."""
    x = nvals.copy()
    o = np.zeros_like(x)
    for _ in range(k):
        odd = (x & 1) == 1
        o += odd
        x = np.where(odd, (3 * x + 1) >> 1, x >> 1)
    return o


N = 10 ** 8
log(f"Collatz arrays to {N:.0e}")
st, dest, tot, gmax = collatz_arrays(N)
log(f"done; max tot {tot.max()} at {tot.argmax()} (expect 949 at 63728127)")
isp = sieve(N)
log(f"pi(1e8) = {isp.sum()} (expect 5761455)")

nn = np.arange(N + 1, dtype=np.float64)
lnn = np.zeros(N + 1)
lnn[2:] = np.log(nn[2:])
OUT = {}

# ----------------------------------------------------------------------------
# Q1 + Q2 on three ranges
# ----------------------------------------------------------------------------
for lo, hi in [(10 ** 5, 10 ** 6), (10 ** 6, 10 ** 7), (10 ** 7, 10 ** 8)]:
    tag = f"[{lo:.0e},{hi:.0e})"
    rng = np.arange(lo, hi, dtype=np.int64)
    b, a = np.polyfit(lnn[rng], tot[rng].astype(float), 1)
    tres = tot[rng] - (a + b * lnn[rng])
    var_tres = tres.var()
    y_st = st[rng].astype(float)
    var_st = y_st.var()
    pred_per_bit = (1 + b * LN3) ** 2 / 4.0
    log(f"=== {tag}: tot ~ {a:.2f} + {b:.3f} ln n; Var(tot_res) = {var_tres:.1f}; Var(st) = {var_st:.2f}")
    print(f"    prediction P: between-class Var(tot) per bit = (1+b ln3)^2/4 = {pred_per_bit:.2f}"
          f"  -> eta^2 per bit = {pred_per_bit / var_tres:.5f}")
    rows = []
    for k in (1, 2, 3, 4, 6, 8, 10, 12):
        g = (rng & ((1 << k) - 1)).astype(np.int64)
        e_st, bt_st, cnt, wv_st = eta2_parts(y_st, g)
        e_tr, bt_tr, _, wv_tr = eta2_parts(tres, g)
        const = wv_st < 1e-9
        frac_const = cnt[const].sum() / len(rng)
        rows.append(dict(k=k, eta2_st=e_st, eta2_tot_res=e_tr, between_var_tot_res=bt_tr,
                         frac_n_with_st_constant_on_class=frac_const, pred_between_var=pred_per_bit * k))
        print(f"    k={k:2d}  eta2(st)={e_st:.5f} [frac n with st fixed by class = Terras F({k}): {frac_const:.4f}]"
              f"   eta2(tot_res)={e_tr:.5f}  between-Var(tot_res)={bt_tr:7.2f}  (P: {pred_per_bit * k:7.2f})")
    ks = np.array([r["k"] for r in rows])
    e = np.array([r["eta2_tot_res"] for r in rows])
    bv = np.array([r["between_var_tot_res"] for r in rows])
    slope, icpt = np.polyfit(ks, e, 1)
    resid = e - (slope * ks + icpt)
    bslope = np.polyfit(ks, bv, 1)[0]
    print(f"    linear fit eta2(tot_res) = {slope:.5f} k + {icpt:+.5f}; max |resid| = {np.abs(resid).max():.5f}")
    print(f"    between-class Var(tot_res) per bit = {bslope:.2f}  (P = {pred_per_bit:.2f}; ratio {bslope / pred_per_bit:.3f})")
    # (iv) direct check of binomial variance of o_k; ODD stride so no low bits are frozen
    stride = max(1, len(rng) // 2_000_000)
    if stride % 2 == 0:
        stride += 1
    sub = rng[::stride]
    ok_rows = {}
    for k in (4, 8, 12):
        o = odd_T_steps_first_k(sub, k)
        ok_rows[k] = dict(mean=float(o.mean()), var=float(o.var()), binom_var=k / 4)
        print(f"    o_{k}: mean {o.mean():.4f} (k/2 = {k / 2}), var {o.var():.4f} (k/4 = {k / 4})   [stride {stride}]")
    o12 = odd_T_steps_first_k(sub, 12)
    sl, ic = np.polyfit(o12.astype(float), tot[sub].astype(float), 1)
    print(f"    tot ~ {ic:.2f} + {sl:.3f} o_12   (P: slope 1 + b ln3 = {1 + b * LN3:.3f})")
    OUT[tag] = dict(a=a, b=b, var_tot_res=var_tres, var_st=var_st, pred_between_var_per_bit=pred_per_bit,
                    pred_eta2_per_bit=pred_per_bit / var_tres, fit_slope=slope, fit_intercept=icpt,
                    between_var_per_bit=bslope, max_abs_resid=float(np.abs(resid).max()), rows=rows,
                    o_k=ok_rows, tot_vs_o12_slope=sl, stride=stride)

# ----------------------------------------------------------------------------
# Q3: KS for log10(gmax/n), primes vs odd composites coprime to 3, size-matched
# ----------------------------------------------------------------------------
lo, hi = 10 ** 6, 10 ** 7
rng = np.arange(lo, hi, dtype=np.int64)
odd3 = rng[(rng & 1 == 1) & (rng % 3 != 0)]
isp_o = isp[odd3]
P = odd3[isp_o]
C = odd3[~isp_o]
lex = np.log10(gmax[1:] / nn[1:])
lexP, lexC = lex[P - 1], lex[C - 1]
D_raw, p_raw = stats.ks_2samp(lexP, lexC)
print(f"Q3: log10(gmax/n) primes (n={len(P)}) vs odd composites coprime 3 (n={len(C)}): KS D={D_raw:.5f} p={p_raw:.2e}")
W = 10 ** 5
wP = (P - lo) // W
wC = (C - lo) // W
hP = np.bincount(wP, minlength=(hi - lo) // W)
rng_ = np.random.default_rng(1)
Ds = []
for rep in range(5):
    pick = []
    for w in range(len(hP)):
        idx = np.flatnonzero(wC == w)
        pick.append(rng_.choice(idx, size=hP[w], replace=False))
    pick = np.concatenate(pick)
    D_m, p_m = stats.ks_2samp(lexP, lexC[pick])
    Ds.append((D_m, p_m))
    print(f"    size-matched composites (rep {rep}): KS D={D_m:.5f} p={p_m:.2e}")
idxA = rng_.choice(len(C), size=len(P), replace=False)
D_cc, p_cc = stats.ks_2samp(lexC[idxA], np.delete(lexC, idxA)[: 5 * len(P)])
print(f"    control composites-vs-composites: KS D={D_cc:.5f} p={p_cc:.2e}")
fP = np.mean(gmax[P] == 3 * P + 1)
fC = np.mean(gmax[C] == 3 * C + 1)
print(f"    frac gmax == 3n+1: primes {fP:.5f}, composites {fC:.5f}")
for mod in (16, 64):
    tv = 0.5 * np.abs(np.bincount(P % mod, minlength=mod) / len(P) - np.bincount(C % mod, minlength=mod) / len(C)).sum()
    print(f"    TV distance residues mod {mod}: {tv:.5f}")
OUT["Q3"] = dict(D_raw=D_raw, p_raw=p_raw, size_matched=Ds, control=(D_cc, p_cc), frac_gmax_eq_3n1=(fP, fC))

with open(os.path.join(HERE, "verify_prime_locality_novelty.json"), "w") as f:
    json.dump(OUT, f, indent=1, default=float)
log("saved verify_prime_locality_novelty.json")
