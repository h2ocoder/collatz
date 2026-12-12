"""
verify_prime_locality_framing.py — independent re-derivation of the prime_locality headline
and a measurement of how many of its 7 x 3 window-level tests are actually independent.

Skeptical-verifier companion to prime_locality.py (lens: novelty and framing).  It does NOT
reuse that script's code; the Collatz arrays, sieve, window statistics, detrending and
bootstrap are re-implemented from scratch so that agreement is a genuine reproduction.

What it computes (n <= 10^7, W = 10^4, 999 windows [x, x+W) with x = W, 2W, ..., 999W):
  1. st(n) (steps to first value < n), tot(n) (steps to 1, by doubling over destinations),
     tot residual after the a + b ln n fit on [1e4, 1e7).  Sanity: tot(27)=111, tot(97)=118,
     tot(871)=178, tot(6171)=261, max tot below 1e7 = 685 at 8400511 (OEIS A006877).
  2. Window Collatz stats: mean_st, mean_tot, mean_tot_res, frac(tot_res > p95), frac(tot > p95).
     Window prime stats: dpi_li = pi-count - sum 1/ln n, dpi_ln = count - W/ln x,
     dpsi = sum Lambda(n) - W.
  3. Cubic-in-ln x detrending of every series; headline Pearson r(mean_tot_res, dpi_li) with a
     1000-sample bootstrap CI; a 2000-shuffle null band.
  4. Correlation matrices among the detrended Collatz stats and among the prime stats, and
     Nyholt's effective number of independent tests M_eff = 1 + (M-1)(1 - var(eigs)/M).
  5. Power: the |r| detectable with 80% power at alpha = 0.05 for 999 and 99 windows.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_prime_locality_framing.py
"""
import time

import numpy as np

T0 = time.time()
N = 10_000_000
W = 10_000
RNG = np.random.default_rng(7)


def log(msg):
    print(f"[{time.time() - T0:6.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------- Collatz arrays
def collatz_st_dest(N):
    n = np.arange(N + 1, dtype=np.int64)
    cur = n.copy()
    st = np.zeros(N + 1, np.int64)
    dest = n.copy()
    active = np.arange(2, N + 1)
    while active.size:
        c = cur[active]
        c = np.where(c & 1, 3 * c + 1, c >> 1)
        st[active] += 1
        cur[active] = c
        done = c < n[active]
        dest[active[done]] = c[done]
        active = active[~done]
    dest[0] = 1  # 0 is outside the test set; route it to the fixed point so chains terminate
    dest[1] = 1
    st[1] = 0
    return st, dest


def total_stopping(st, dest):
    S = st.copy()
    D = dest.copy()
    for _ in range(8):  # 2^8 = 256 chain steps >= longest drop chain below 1e7
        S = S + S[D]
        D = D[D]
    assert np.all(D == 1), "chain not exhausted"
    return S


log("Collatz arrays")
st, dest = collatz_st_dest(N)
tot = total_stopping(st, dest)
for k, v in [(27, 111), (97, 118), (871, 178), (6171, 261)]:
    assert tot[k] == v, (k, tot[k], v)
amax = int(np.argmax(tot))
log(f"sanity ok; max tot below 1e7 = {tot[amax]} at n = {amax} (expect 685 at 8400511)")
assert tot[amax] == 685 and amax == 8400511

# ---------------------------------------------------------------- sieve
log("sieve")
spf = np.zeros(N + 1, np.int64)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0:
        s = np.arange(p * p, N + 1, p)
        m = spf[s] == 0
        spf[s[m]] = p
idx = np.arange(N + 1)
spf[(spf == 0) & (idx >= 2)] = idx[(spf == 0) & (idx >= 2)]
is_prime = (spf == idx) & (idx >= 2)
print(f"  pi(1e7) = {is_prime.sum()} (expect 664579)")
assert is_prime.sum() == 664579
# von Mangoldt: Lambda(n) = ln p if n = p^k
Lam = np.zeros(N + 1)
q = idx.copy()
pp = spf.copy()
ok = idx >= 2
# divide out spf repeatedly; n is a prime power iff the result is 1
r = idx.copy()
for _ in range(24):
    m = ok & (r > 1) & (r % pp == 0)
    r[m] //= pp[m]
ispp = ok & (r == 1)
Lam[ispp] = np.log(pp[ispp])
# check psi(1e6) ~ 1e6
print(f"  psi(1e6) = {Lam[: 10 ** 6 + 1].sum():.1f}, psi(1e7) = {Lam.sum():.1f}")

# ---------------------------------------------------------------- tot size trend
nn = np.arange(10_000, N, dtype=np.float64)
b, a = np.polyfit(np.log(nn), tot[10_000:N].astype(float), 1)
log(f"tot ~ {a:.2f} + {b:.3f} ln n  (probe reported -2.05 + 10.406 ln n)")
tot_res = tot.astype(float) - (a + b * np.log(np.maximum(idx, 1)))
p95_tot = np.percentile(tot[10_000:N], 95)
p95_res = np.percentile(tot_res[10_000:N], 95)

# ---------------------------------------------------------------- windows
starts = np.arange(W, N, W)  # 999 windows
assert starts.size == 999
inv_ln = np.zeros(N + 1)
inv_ln[2:] = 1.0 / np.log(idx[2:])
C = {}
P = {}
rows_c, rows_p = [], []
for x in starts:
    sl = slice(x, x + W)
    rows_c.append([st[sl].mean(), tot[sl].mean(), tot_res[sl].mean(),
                   (tot_res[sl] > p95_res).mean(), (tot[sl] > p95_tot).mean()])
    cnt = is_prime[sl].sum()
    rows_p.append([cnt - inv_ln[sl].sum(), cnt - W / np.log(x), Lam[sl].sum() - W])
Cnames = ["mean_st", "mean_tot", "mean_tot_res", "frac_totres>p95", "frac_tot>p95"]
Pnames = ["dpi_li", "dpi_ln", "dpsi"]
Cm = np.array(rows_c)
Pm = np.array(rows_p)
log(f"windows built: primes/window {Pm[:, 0].mean() + 0:.1f} dev mean, sd {Pm[:, 0].std():.1f}")


def detrend(y, x):
    lx = np.log(x)
    X = np.vstack([np.ones_like(lx), lx, lx ** 2, lx ** 3]).T
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return y - X @ beta


Cd = np.column_stack([detrend(Cm[:, j], starts) for j in range(Cm.shape[1])])
Pd = np.column_stack([detrend(Pm[:, j], starts) for j in range(Pm.shape[1])])

# ---------------------------------------------------------------- headline
def pear(u, v):
    return np.corrcoef(u, v)[0, 1]


h = pear(Cd[:, 2], Pd[:, 0])
B = 1000
n = starts.size
boots = np.empty(B)
for i in range(B):
    s = RNG.integers(0, n, n)
    boots[i] = pear(Cd[s, 2], Pd[s, 0])
lo, hi = np.percentile(boots, [2.5, 97.5])
shuf = np.empty(2000)
for i in range(2000):
    shuf[i] = pear(Cd[:, 2], Pd[RNG.permutation(n), 0])
slo, shi = np.percentile(shuf, [2.5, 97.5])
pperm = (np.abs(shuf) >= abs(h)).mean()
log(f"HEADLINE detrended r(mean_tot_res, dpi_li) = {h:+.4f}  boot95 [{lo:+.3f}, {hi:+.3f}]  "
    f"shuffle band [{slo:+.3f}, {shi:+.3f}]  perm p = {pperm:.3f}   (probe: -0.016 [-0.076,+0.043], p=0.613)")
print("  all detrended Pearson r (rows Collatz, cols prime):")
print("  " + " " * 18 + "".join(f"{p:>10s}" for p in Pnames))
for j, cn in enumerate(Cnames):
    print(f"  {cn:>18s}" + "".join(f"{pear(Cd[:, j], Pd[:, k]):+10.3f}" for k in range(3)))

# ---------------------------------------------------------------- redundancy / M_eff
def meff(M):
    R = np.corrcoef(M.T)
    eig = np.linalg.eigvalsh(R)
    m = R.shape[0]
    return 1 + (m - 1) * (1 - eig.var(ddof=0) / m), R


mc, Rc = meff(Cd)
mp, Rp = meff(Pd)
log("correlation matrix among detrended Collatz window stats:")
for j, cn in enumerate(Cnames):
    print(f"  {cn:>18s}" + "".join(f"{Rc[j, k]:+8.3f}" for k in range(len(Cnames))))
log("correlation matrix among detrended prime window stats:")
for j, pn in enumerate(Pnames):
    print(f"  {pn:>18s}" + "".join(f"{Rp[j, k]:+8.3f}" for k in range(len(Pnames))))
print(f"  Nyholt M_eff: Collatz side {mc:.2f} of {len(Cnames)}; prime side {mp:.2f} of 3; "
      f"product {mc * mp:.1f} effective tests per W (probe assumed ~7 per W, 14 total)")

# ---------------------------------------------------------------- power
from scipy import stats

for nw in (999, 99):
    z = (stats.norm.ppf(0.975) + stats.norm.ppf(0.8)) / np.sqrt(nw - 3)
    r80 = np.tanh(z)
    print(f"  n_windows={nw}: 95% null half-width {1.96 / np.sqrt(nw):.3f}; |r| detectable at 80% power = {r80:.3f}")

# ---------------------------------------------------------------- variance budget of window means
iid_st = st[W:N].std() / np.sqrt(W)
iid_res = tot_res[W:N].std() / np.sqrt(W)
print(f"  sd of window mean_st {Cm[:, 0].std():.4f} vs iid-sampling sd {iid_st:.4f} (ratio {Cm[:, 0].std() / iid_st:.2f}); "
      f"mean_tot_res {Cm[:, 2].std():.3f} vs iid {iid_res:.3f} (ratio {Cm[:, 2].std() / iid_res:.2f})")
# ---------------------------------------------------------------- 6. autocorrelation and shift null
# The shuffle / bootstrap nulls above treat windows as exchangeable.  If both window series are
# autocorrelated, var(r) under independence is inflated by ~ 1 + 2 sum_k rho_C(k) rho_P(k).
# A circular shift of one series by >= 20 windows preserves both autocorrelation structures.
def acf(y, kmax):
    y = y - y.mean()
    v = (y * y).sum()
    return np.array([(y[: n - k] * y[k:]).sum() / v for k in range(1, kmax + 1)])


kmax = 30
print("  lag-1 autocorrelation of tot_res at the INTEGER level:",
      f"{np.corrcoef(tot_res[W:N - 1], tot_res[W + 1:N])[0, 1]:+.3f}",
      "; st:", f"{np.corrcoef(st[W:N - 1], st[W + 1:N])[0, 1]:+.3f}")
for j, cn in enumerate(Cnames):
    a = acf(Cd[:, j], kmax)
    print(f"  window ACF {cn:>16s}: lags1-5 " + " ".join(f"{v:+.2f}" for v in a[:5]) + f"   sum|rho| lags1-30 = {np.abs(a).sum():.2f}")
ap = acf(Pd[:, 0], kmax)
print(f"  window ACF {'dpi_li':>16s}: lags1-5 " + " ".join(f"{v:+.2f}" for v in ap[:5]) + f"   sum|rho| lags1-30 = {np.abs(ap).sum():.2f}")
for j in (2, 3):
    ac = acf(Cd[:, j], kmax)
    vif = 1 + 2 * (ac * ap).sum()
    shifts = np.arange(20, n - 20)
    rs = np.array([pear(np.roll(Cd[:, j], s), Pd[:, 0]) for s in shifts])
    r0 = pear(Cd[:, j], Pd[:, 0])
    lo_s, hi_s = np.percentile(rs, [2.5, 97.5])
    p_s = (np.abs(rs) >= abs(r0)).mean()
    print(f"  {Cnames[j]:>16s} ~ dpi_li: r0 = {r0:+.3f}; Bartlett VIF = {vif:.2f} -> null sd {np.sqrt(vif / n):.3f} "
          f"(iid {np.sqrt(1 / n):.3f}); circular-shift null band [{lo_s:+.3f}, {hi_s:+.3f}] over {shifts.size} shifts, p_shift = {p_s:.3f}")
log("done")
