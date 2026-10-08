"""prime_angles_null.py -- Gaussian prime angles versus the lattice null: the Z[i] twin of
scripts/bounce/hex_prime_regularity.py and hex_prime_regularity2.py (item 4 of the Z[i] workflow, 2026-10-03).

Data: gauss_prime_angles_4000000.npz (this directory) -- the 141,502 rational primes q = 1 mod 4, q <= 4e6, with ONE
Gaussian representative p = A + Bi, A > B > 0 (arg p in (0, 45 deg)) per prime, and
    theta4(p) = {4 arg(pbar/p)/2pi} = (-4 arg p / pi) mod 1 = 1 - 4 arg(p)/pi,        theta4(pbar) = 1 - theta4(p),
the intrinsic rotation number (mod the four units) of the resonance rule z -> round((pbar/p) z).  Angle statistics use
the folded phi4 = min(theta4, 1 - theta4) in [0, 1/2] (convention-free); the tongue-model count c(theta4) is symmetric.

Sections (all numbers printed; results in prime_angles_null.json; figures prime_angles_null.png, _ladder.png)
  (a) Equidistribution.  KS sqrt(N) D_N and Weyl sums sqrt(N)|S_m| of theta4, m = 1..12, against iid uniform (Kolmogorov /
      Rayleigh) and against the lattice null.  Hecke identification: e^{2 pi i m theta4} = e^{-8 i m arg p} =
      conj chi_{2m}(p) for chi_m((alpha)) = (alpha/|alpha|)^{4m}: theta4 sees only the EVEN characters.  The full
      prime-ideal set (both conjugates, u = 2 theta_p/pi in [0,1)) gives all chi_m; those sums are real by conjugation.
  (b) Exclusion ladder.  EXACT identities (checked to 1e-12 on all primes):
          theta4     = (4/pi) asin(|A - B| / sqrt(2q))        (distance |A-B|/sqrt2 of p to the 45-degree ray),
          1 - theta4 = (4/pi) asin(B / sqrt q)                (distance B of p to the unit ray).
      Since q is odd, A + B is odd, hence A - B is odd and >= 1, so
          theta4 >= (4/pi) asin(1/sqrt(2q)) > 2 sqrt2 / (pi sqrt q),   equality iff A = B + 1  (q = 2k^2+2k+1, A001844),
          1 - theta4 >= (4/pi) asin(1/sqrt q) > 4 / (pi sqrt q),       equality iff B = 1      (q = k^2 + 1,   A002496).
      This is Rudnick-Waxman 2019 Lemma 2.1(i) with the sharp constant and the equality cases; the angle set near the two
      rays is a discrete ladder of rungs k = |A - B| (odd) and j = B.  Prime counts per rung <= 4e6 vs Bateman-Horn
      (C_f = 2 (4/pi) R prod_{odd l | k} 1/(1 - chi_-4(l)/(l-1)), R = prod_{l odd} (1 - chi/(l-1))/(1 - chi/l) absolutely
      convergent; (4/pi) R prod ... for the j-rungs t^2 + j^2) vs the Cramer null (sum of q(n) over the rung's pool points
      and the exact rung membership of the simulated replicas).  Derived: CR/BH = 1.01/R on rungs coprime to all odd
      primes, times (1 - chi(l)/(l-1)) for each odd l | rung index (the lam-sieve matches BH at l = 2 only).
  (c) Cramer null on the lam-sieved square lattice (as hex_prime_regularity2.py CR): pool = {(a, b): a > b > 0, a + b odd,
      a^2 + b^2 <= 4.1e6}; the ray points (b = 0: norm a^2, never prime; a = b: even norm) are not in it; each pool point
      of norm n is included independently with probability q(n) = min(1, 1.01 #primes[n-h, n+h] / #pool[n-h, n+h]),
      h = max(200, 0.05 n); 60 replicas, each truncated to N4 points in norm order.  Variants: CR3 (also sieved by 3, i.e.
      3 | a and 3 | b removed, q recomputed) and CRp (primitive points).  Statistic: running mean of c(theta4) - c_0 over
      primes in norm order at N = 60 .. 141502, vs iid and the nulls.  c = tongue model of hecke_bias.model_count with
      the square-lattice constants (4 in place of 6), kappa = 0.405, R = 60, e <= 3000, on a 16384-point grid (loaded
      from gauss_model_grid.npz if that exists, else computed here and saved as prime_angles_null_model_grid.npz).
  (d) Primality-specific statistics vs the lattice null: number variance of the folded angles in windows of L = 100, 1000,
      10^4 points (hex 0.85x / 0.62x / 0.29x of its null), block-mean variance of c at B = 25 .. 5000 (hex 0.68-0.84x at
      B = 100-1000), nearest-neighbour spacings (floor |Delta theta| >= 1/x for two lattice points of norm <= x, RW
      Lemma 2.1(ii)), sqrt(N)|S_1|, |S_2| vs null quantiles.
  (e) Rudnick-Waxman done properly, THEIR normalisation (arXiv 1705.07498 sec. 1.1-1.2): theta_p in [0, pi/2) for every
      split prime ideal (both conjugates, u = 2 theta_p/pi and 1 - u; inert primes at angle 0 and the ramified prime are
      left out: ~150 ideals at one angle), N = #ideals ~ x/log x, I_K(theta) = [theta - pi/(4K), theta + pi/(4K)],
      N_{K,x}(theta) = #{p: theta_p in I_K(theta)}, <N> = N/K, Var = int_0^{pi/2} |N_{K,x} - N/K|^2 dtheta/(pi/2), computed
      EXACTLY (the count is piecewise constant in theta).  Conjecture 1.2: Var/(N/K) ~ min(1, 2 log K / log N) for
      1 << K << N^{1-o(1)}; iid angles give 1.  Ratio vs beta = log K/log N for the primes at x = 1e5, 4e5, 4e6, the CR
      null and iid, and for the Eisenstein primes (theta_p in [0, pi/3), u = 3 theta_p/pi, scripts/bounce cache) with
      their own {2,3}-sieved Cramer null (half-sector pool 0 < arg < 30 deg, as hex_prime_regularity2.py).
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/prime_angles_null.py
"""
import os, sys, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from gauss_prime_angles import load_angles  # noqa: E402
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt  # noqa: E402

X4 = 4000000; XL = int(X4 * 1.02) + 100
R_NULL, R_IID, R_RW = 60, 100, 30
KAPPA, RWIN, EMAX, GRID = 0.405, 60, 3000, 16384
rng = np.random.default_rng(20261003 + 4)
OUT = {}; LOG = []; t0 = time.time()
PAL = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#4a3aa7", "#008300", "#e34948"]
LOGF = os.path.join(HERE, "prime_angles_null.log")


def say(s=""):
    print(s, flush=True); LOG.append(s)
    with open(LOGF, "w", encoding="utf-8") as f: f.write("\n".join(LOG) + "\n")


def band(x, q=(5, 95)): return [float(v) for v in np.percentile(x, q)]
def pct(x, v): x = np.asarray(x); return float(min(1.0, 2 * min(np.mean(x <= v), np.mean(x >= v))))
def fold(t): return np.minimum(t, 1 - t)


def ks_stat(x):
    xs = np.sort(x); n = len(xs); return float(math.sqrt(n) * max(np.max(np.arange(1, n + 1) / n - xs), np.max(xs - np.arange(n) / n)))


def weyl(t, m): return float(abs(np.exp(2j * np.pi * m * t).sum()) / math.sqrt(len(t)))
def weyl_rows(T, m): return np.abs(np.exp(2j * np.pi * m * T).sum(axis=1)) / math.sqrt(T.shape[1])
def block_var(x, B): n = len(x) // B; return float(x[:n * B].reshape(n, B).mean(axis=1).var(ddof=1))
def block_var_rows(X, B): n = X.shape[1] // B; return X[:, :n * B].reshape(X.shape[0], n, B).mean(axis=2).var(axis=1, ddof=1)


def number_variance(phi, L, nwin=4000):
    s = np.sort(phi); w = L / (2 * len(phi)); starts = np.linspace(0, 0.5 - w, nwin)
    return float((np.searchsorted(s, starts + w) - np.searchsorted(s, starts)).var())


def dedup(phi, tol=1e-8):
    s = np.sort(phi); keep = np.concatenate([[True], np.diff(s) > tol]); return s[keep]


def spacings(phi): s = np.sort(phi); return np.diff(s) * len(phi) / 0.5


def ks_exp(s):
    s = np.sort(s); n = len(s); F = 1 - np.exp(-s); return float(max(np.max(np.arange(1, n + 1) / n - F), np.max(F - np.arange(n) / n)))


def to_py(o):
    if isinstance(o, dict): return {str(k): to_py(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [to_py(v) for v in o]
    if isinstance(o, np.ndarray): return o.tolist()
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, (np.floating,)): return float(o)
    if isinstance(o, (np.bool_,)): return bool(o)
    return o


def primes_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, math.isqrt(X) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]


# ------------------------------------------------------------------ tongue model on the square lattice
def model_count_grid(th, kappa=KAPPA, R=RWIN, E=EMAX):
    """hecke_bias.model_count with 6 -> 4 (four units), vectorised over th; saturation recurrence kept sequential in e."""
    th = np.asarray(th, float); tot = np.zeros_like(th); used = np.zeros_like(th); NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        x = e * th; d = 2 * np.sin(np.pi * np.abs(x - np.round(x)) / 4); small = d < 1e-12; dd = np.where(small, 1.0, d * d)
        raw = np.where(small, R * R / (4 * e * e * kappa * kappa), (1 - np.exp(-R * R * dd / (e * kappa * kappa))) / (4 * e * dd))
        raw = raw * np.maximum(0.0, 1 - used); used = np.minimum(1.0, used + 4 * e * raw / NWIN); tot += raw
    return tot


def load_model_grid():
    f_item2 = os.path.join(HERE, "gauss_model_grid.npz"); f_own = os.path.join(HERE, "prime_angles_null_model_grid.npz")
    for f, src in ((f_item2, "gauss_model_grid.npz (item 2)"), (f_own, "prime_angles_null_model_grid.npz (own)")):
        if os.path.exists(f):
            d = np.load(f)
            if "grid" in d.files and "cg" in d.files:
                meta = {k: float(d[k]) for k in ("kappa", "R") if k in d.files}
                return d["grid"], d["cg"], src, meta
    grid = (np.arange(GRID) + 0.5) / GRID; cg = model_count_grid(grid)
    np.savez(f_own, grid=grid, cg=cg, chat=np.fft.fft(cg) / GRID, kappa=KAPPA, R=RWIN, E=EMAX)
    return grid, cg, "computed here (kappa %.3f, R %d, E %d, G %d)" % (KAPPA, RWIN, EMAX, GRID), dict(kappa=KAPPA, R=RWIN)


def c_of(T, grid, cg): return np.interp(T, grid, cg, period=1.0)


# ------------------------------------------------------------------ data
P4, T4, A4, B4 = load_angles(X4); N4 = len(P4)
assert np.all(A4 * A4 + B4 * B4 == P4) and np.all(A4 > B4) and np.all(B4 > 0)
assert np.allclose(T4, (-4.0 * np.arctan2(B4.astype(float), A4.astype(float)) / math.pi) % 1.0, atol=1e-12)
N5 = int(np.searchsorted(P4, 400000, "right")); N6 = int(np.searchsorted(P4, 100000, "right"))
grid, cg, MODEL_SRC, MODEL_META = load_model_grid(); chat = np.fft.fft(cg) / len(cg); c0 = float(chat[0].real)
C4 = c_of(T4, grid, cg); PHI4 = fold(T4); C5 = C4[:N5]; PHI5 = PHI4[:N5]; T5 = T4[:N5]
say("prime_angles_null.py  (Z[i], 2026-10-03)")
say("split primes q = 1 mod 4: N(<=1e5) = %d, N(<=4e5) = %d, N(<=4e6) = %d ; model grid: %s ; c_0 = %.2f ; c(theta4 -> 0) = %.1f ; sd c (primes) = %.1f ; mean c (primes) = %.2f" % (
    N6, N5, N4, MODEL_SRC, c0, float(model_count_grid(np.array([1e-9]))[0]), C4.std(), C4.mean()))
say("|c_m| for m = 1..8: %s ; sum_{m>=1} |c_m| (m < G/2) = %.0f ; |c_m| m^2 at m = 50, 200, 1000: %s" % (
    " ".join("%.1f" % abs(chat[m]) for m in range(1, 9)), 2 * np.sum(np.abs(chat[1:len(cg) // 2])), " ".join("%.1f" % (abs(chat[m]) * m * m) for m in (50, 200, 1000))))
OUT["setup"] = dict(N6=N6, N5=N5, N4=N4, c0=c0, model=MODEL_SRC, model_meta=MODEL_META, mean_c=float(C4.mean()), sd_c=float(C4.std()),
                    c_abs=[float(abs(chat[m])) for m in range(0, 13)], c_at_0=float(model_count_grid(np.array([1e-9]))[0]))

# ------------------------------------------------------------------ lattice pool and Cramer nulls
say("\n=== (c) lattice pool: (a, b) with a > b > 0, a + b odd, a^2 + b^2 <= %d ===" % XL)


def lattice_sector(X):
    As, Bs = [], []
    for a in range(2, math.isqrt(X) + 1):
        b = np.arange(1, a, dtype=np.int64); n = a * a + b * b; ok = (n <= X) & ((a + b) % 2 == 1)
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    A = np.concatenate(As); B = np.concatenate(Bs); Nn = A * A + B * B; o = np.argsort(Nn, kind="stable"); return A[o], B[o], Nn[o]


LA, LB, LN = lattice_sector(XL); LT = (-4.0 * np.arctan2(LB.astype(float), LA.astype(float)) / math.pi) % 1.0
prim = np.gcd(LA, LB) == 1; not3 = ~((LA % 3 == 0) & (LB % 3 == 0))
pools = {"CR": np.ones(len(LN), bool), "CR3": not3, "CRp": prim}
say("  %d pool points (expected (pi/16) X = %.0f) ; fractions: CR3 (3 does not divide the norm) %.4f, CRp (primitive) %.4f" % (len(LN), math.pi / 16 * XL, not3.mean(), prim.mean()))
cnt = np.searchsorted(LN, P4, "right") - np.searchsorted(LN, P4, "left"); assert np.all(cnt == 1)
i0 = np.searchsorted(LN, P4, "left"); assert np.all(LA[i0] == A4) and np.all(LB[i0] == B4) and np.allclose(LT[i0], T4, atol=1e-12)
say("  sanity: every split prime <= 4e6 is exactly one pool point, with the cached representative and theta4")


def cramer_build(mask, R, label):
    idx0 = np.nonzero(mask & (LN <= X4))[0]; SN_, ST_, SA_, SB_ = LN[idx0], LT[idx0], LA[idx0], LB[idx0]
    hq = np.maximum(200.0, 0.05 * SN_); lo_n = np.maximum(SN_ - hq, 5.0); hi_n = np.minimum(SN_ + hq, float(X4))
    npr = np.searchsorted(P4, hi_n, "right") - np.searchsorted(P4, lo_n, "left"); nS = np.searchsorted(SN_, hi_n, "right") - np.searchsorted(SN_, lo_n, "left")
    Q_ = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
    say("  Cramer null %s: pool %d points <= 4e6 ; q(n) median at n ~ 1e3 / 1e4 / 1e5 / 1e6 / 4e6: %s ; q(n) log(n)/(8/pi): %s ; sum q = %.0f (N4 = %d)" % (
        label, len(SN_), " / ".join("%.3f" % float(np.median(Q_[(SN_ > 0.9 * x) & (SN_ < 1.1 * x)])) for x in (1e3, 1e4, 1e5, 1e6, 3.9e6)),
        " / ".join("%.3f" % float(np.median((Q_ * np.log(SN_))[(SN_ > 0.9 * x) & (SN_ < 1.1 * x)]) / (8 / math.pi)) for x in (1e3, 1e4, 1e5, 1e6, 3.9e6)), Q_.sum(), N4))
    T_ = np.empty((R, N4)); A_ = np.empty((R, N4), dtype=np.int32); B_ = np.empty((R, N4), dtype=np.int32); Nn_ = np.empty((R, N4), dtype=np.int64); lens = []
    for r in range(R):
        idx = np.nonzero(rng.random(len(SN_)) < Q_)[0]; lens.append(len(idx)); assert len(idx) >= N4, len(idx)
        idx = idx[:N4]; T_[r] = ST_[idx]; A_[r] = SA_[idx]; B_[r] = SB_[idx]; Nn_[r] = SN_[idx]
    say("    %d replicates, raw lengths %d .. %d, truncated to N4 (norm of the N4-th point %d .. %d vs prime %d)" % (R, min(lens), max(lens), int(Nn_[:, -1].min()), int(Nn_[:, -1].max()), P4[-1]))
    return dict(T=T_, A=A_, B=B_, N=Nn_, SN=SN_, SA=SA_, SB=SB_, Q=Q_)


NULL = {k: cramer_build(pools[k], R_NULL, k) for k in ("CR", "CR3", "CRp")}
CN = {k: c_of(v["T"].ravel(), grid, cg).reshape(R_NULL, N4) for k, v in NULL.items()}
U_iid = rng.random((R_IID, N4)); C_iid = c_of(U_iid.ravel(), grid, cg).reshape(R_IID, N4)
C_perm = np.array([C4[rng.permutation(N4)] for _ in range(R_NULL)])
TS, CS = NULL["CR"]["T"], CN["CR"]; T3, C3 = NULL["CR3"]["T"], CN["CR3"]
say("  nulls built: iid (R = %d), permuted (R = %d), CR / CR3 / CRp (R = %d)   [%.0f s]" % (R_IID, R_NULL, R_NULL, time.time() - t0))

# ------------------------------------------------------------------ (a) equidistribution
say("\n=== (a) equidistribution of theta4: KS and Weyl sums vs iid and vs the lattice null ===")
ks_p4, ks_p5 = ks_stat(T4), ks_stat(T5)
ks_cr = [ks_stat(TS[r]) for r in range(R_NULL)]; ks_cr3 = [ks_stat(T3[r]) for r in range(R_NULL)]; ks_iid = [ks_stat(U_iid[r]) for r in range(R_IID)]
say("  sqrt(N) D_N: primes %.3f (N = %d), %.3f (N = %d) ; CR %.3f [%.3f, %.3f] p = %.2f ; CR3 %.3f [%.3f, %.3f] ; iid %.3f [%.3f, %.3f] (Kolmogorov: mean 0.869, 5%% 0.52, 95%% 1.36)" % (
    ks_p4, N4, ks_p5, N5, np.mean(ks_cr), *band(ks_cr), pct(ks_cr, ks_p4), np.mean(ks_cr3), *band(ks_cr3), np.mean(ks_iid), *band(ks_iid)))
A_ = {"KS": dict(primes_4e6=ks_p4, primes_4e5=ks_p5, CR_mean=float(np.mean(ks_cr)), CR_band=band(ks_cr), p_CR=pct(ks_cr, ks_p4), CR3_mean=float(np.mean(ks_cr3)), iid_band=band(ks_iid))}
say("  sqrt(N)|S_m| of theta4 (= |sum_p conj chi_{2m}(p)|/sqrt N over the representatives; Rayleigh iid: mean 0.886, 5%% 0.226, 95%% 1.731)")
say("  %3s | %-26s | %-26s" % ("m", "N = %d: primes  CR mean [5,95]  p" % N5, "N = %d: primes  CR mean [5,95]  p" % N4))
A_["weyl_theta4"] = {}
for m in range(1, 13):
    row = {}
    for lab, n in (("4e5", N5), ("4e6", N4)):
        wp = weyl(T4[:n], m); wl = weyl_rows(TS[:, :n], m); w3 = weyl_rows(T3[:, :n], m)
        row[lab] = dict(primes=wp, CR_mean=float(wl.mean()), CR_band=band(wl), p_CR=pct(wl, wp), CR3_mean=float(w3.mean()), CR3_band=band(w3), p_CR3=pct(w3, wp))
    A_["weyl_theta4"][m] = row
    say("  %3d | %5.2f   %5.2f [%4.2f, %4.2f] %.2f  | %5.2f   %5.2f [%4.2f, %4.2f] %.2f   (CR3 %.2f / %.2f)" % (
        m, row["4e5"]["primes"], row["4e5"]["CR_mean"], *row["4e5"]["CR_band"], row["4e5"]["p_CR"], row["4e6"]["primes"], row["4e6"]["CR_mean"], *row["4e6"]["CR_band"], row["4e6"]["p_CR"], row["4e5"]["CR3_mean"], row["4e6"]["CR3_mean"]))
# full prime-ideal set: u = 2 theta_p / pi, both conjugates; chi_m sums are 2 sum cos(2 pi m u), real
U4 = 2.0 * np.arctan2(B4.astype(float), A4.astype(float)) / math.pi
say("  full prime-ideal character sums |sum_{p, pbar} chi_m| / sqrt(2N) = |2 sum cos(2 pi m u)| / sqrt(2N) (odd m invisible to theta4; iid half-normal: mean 0.80, 95%% 1.96), N = %d ideals:" % (2 * N4))
A_["chi_ideal"] = {}
for m in range(1, 13):
    sp = abs(2 * np.cos(2 * np.pi * m * U4).sum()) / math.sqrt(2 * N4)
    UL = 2.0 * np.arctan2(NULL["CR"]["B"].astype(float), NULL["CR"]["A"].astype(float)) / math.pi
    sl = np.abs(2 * np.cos(2 * np.pi * m * UL).sum(axis=1)) / math.sqrt(2 * N4)
    A_["chi_ideal"][m] = dict(primes=float(sp), CR_mean=float(sl.mean()), CR_band=band(sl), p_CR=pct(sl, sp), parity="even: = 2 Re S_%d(theta4)" % (m // 2) if m % 2 == 0 else "odd: not in theta4")
    say("    m = %2d (chi_%d = (alpha/|alpha|)^%d, %s): primes %.2f ; CR %.2f [%.2f, %.2f] p = %.2f" % (m, m, 4 * m, A_["chi_ideal"][m]["parity"], sp, sl.mean(), *band(sl), pct(sl, sp)))
OUT["a"] = A_

# ------------------------------------------------------------------ (b) exclusion ladder
say("\n=== (b) exclusion ladder: exact identities, bounds, rung counts vs Bateman-Horn and vs the Cramer null ===")
sq = np.sqrt(P4.astype(float)); K4 = A4 - B4
id1 = np.max(np.abs(T4 - (4 / math.pi) * np.arcsin(K4 / (math.sqrt(2) * sq)))); id2 = np.max(np.abs((1 - T4) - (4 / math.pi) * np.arcsin(B4 / sq)))
say("  max |theta4 - (4/pi) asin(|A-B|/sqrt(2q))| = %.1e ; max |1 - theta4 - (4/pi) asin(B/sqrt q)| = %.1e ; |A-B| odd for all: %s ; min |A-B| = %d ; min B = %d" % (id1, id2, bool(np.all(K4 % 2 == 1)), K4.min(), B4.min()))
say("  min theta4 sqrt q = %.6f (2 sqrt2/pi = %.6f, attained at q = %d = (%d,%d)) ; min (1-theta4) sqrt q = %.6f (4/pi = %.6f, at q = %d = (%d,%d))" % (
    (T4 * sq).min(), 2 * math.sqrt(2) / math.pi, P4[np.argmin(T4 * sq)], A4[np.argmin(T4 * sq)], B4[np.argmin(T4 * sq)], ((1 - T4) * sq).min(), 4 / math.pi, P4[np.argmin((1 - T4) * sq)], A4[np.argmin((1 - T4) * sq)], B4[np.argmin((1 - T4) * sq)]))
say("  bound check: theta4 >= (4/pi) asin(1/sqrt(2q)) for all primes: %s ; 1 - theta4 >= (4/pi) asin(1/sqrt q): %s ; hex constants for comparison: pi-ray 3/pi = 0.955, unit ray 3 sqrt3/pi = 1.654" % (
    bool(np.all(T4 >= (4 / math.pi) * np.arcsin(1 / (math.sqrt(2) * sq)) - 1e-12)), bool(np.all(1 - T4 >= (4 / math.pi) * np.arcsin(1 / sq) - 1e-12))))
Bd = {"identity_err": [float(id1), float(id2)], "min_theta4_sqrtq": float((T4 * sq).min()), "min_1mtheta4_sqrtq": float(((1 - T4) * sq).min())}
say("  per norm decade: n, min theta4 sqrt q, min (1-theta4) sqrt q, # primes on rung k=1 (A=B+1), on j=1 (B=1), j=2 (B=2)")
Bd["decades"] = []
for a, b in zip([5, 100, 1000, 10000, 100000, 1000000], [100, 1000, 10000, 100000, 1000000, 4000001]):
    s = (P4 >= a) & (P4 < b); row = dict(lo=a, hi=b, n=int(s.sum()), min_t=float((T4[s] * sq[s]).min()), min_1mt=float(((1 - T4[s]) * sq[s]).min()), k1=int(np.sum(K4[s] == 1)), j1=int(np.sum(B4[s] == 1)), j2=int(np.sum(B4[s] == 2)))
    Bd["decades"].append(row); say("    [%7d, %7d) %6d  %.4f  %.4f   %4d %4d %4d" % (a, b, row["n"], row["min_t"], row["min_1mt"], row["k1"], row["j1"], row["j2"]))
# Bateman-Horn constants
pr = primes_upto(2000000); odd = pr[pr > 2]; chi = np.where(odd % 4 == 1, 1.0, -1.0)
Rcorr = float(np.prod((1 - chi / (odd - 1)) / (1 - chi / odd))); Lrec = float(np.prod(1 - chi / odd))
say("  Bateman-Horn: prod_{l odd}(1 - chi_-4(l)/l) = %.6f (4/pi = %.6f, l <= 2e6) ; R = prod (1 - chi/(l-1))/(1 - chi/l) = %.6f (hex R = 1.0164) ; generic sieved-point constant 2 (4/pi) R = %.4f vs the Cramer weight 1.01 * 8/pi = %.4f -> derived CR/BH on generic rungs = %.4f" % (
    Lrec, 4 / math.pi, Rcorr, 2 * (4 / math.pi) * Rcorr, 1.01 * 8 / math.pi, 1.01 / Rcorr))
Bd["R"] = Rcorr; Bd["CR_over_BH_generic"] = 1.01 / Rcorr


def local_factor(idx):
    """prod over odd primes l | idx of 1/(1 - chi(l)/(l-1)) (BH) and of (1 - chi(l)/(l-1)) (CR/BH); and the l=3 part"""
    f = 1.0; f3 = 1.0; m = idx
    for l in range(3, idx + 1, 2):
        if m % l == 0 and all(l % d for d in range(3, int(l ** 0.5) + 1, 2)):
            ch = 1.0 if l % 4 == 1 else -1.0; f *= 1 / (1 - ch / (l - 1))
            if l == 3: f3 = 1 / (1 - ch / 2)
            while m % l == 0: m //= l
    return f, f3


def rung_table(kind, idxs):
    rows = []
    for idx in idxs:
        if kind == "k":
            t = np.arange(1, math.isqrt(X4) + 1); n = 2 * t * t + 2 * idx * t + idx * idx; n = n[n <= X4]
            Cf = 2 * (4 / math.pi) * Rcorr * local_factor(idx)[0]; mem = K4 == idx; mem_pool = lambda d: d["A"] - d["B"] == idx; pool_mask = (LA - LB == idx) & (LN <= X4)
        else:
            t = np.arange(idx + 1, math.isqrt(X4) + 1); t = t[(t + idx) % 2 == 1]; n = t * t + idx * idx; n = n[n <= X4]
            Cf = 2 * (4 / math.pi) * Rcorr * local_factor(idx)[0]; mem = B4 == idx; mem_pool = lambda d: d["B"] == idx; pool_mask = (LB == idx) & (LN <= X4)
        bh = float(np.sum(Cf / np.log(n.astype(float)))); npool = int(pool_mask.sum())
        row = dict(kind=kind, idx=idx, pool_pts=npool, primes=int(mem.sum()), BH=bh, z=(int(mem.sum()) - bh) / math.sqrt(bh), Cf=Cf, derived_CR_over_BH=1.01 / Rcorr / local_factor(idx)[0],
                   derived_CR3_over_BH=1.01 / Rcorr / local_factor(idx)[0] * local_factor(idx)[1])
        for nm in ("CR", "CR3"):
            d = NULL[nm]; sel = (d["SA"] - d["SB"] == idx) if kind == "k" else (d["SB"] == idx)
            row[nm + "_expected"] = float(d["Q"][sel].sum()); sim = mem_pool(d).sum(axis=1); row[nm + "_sim_mean"] = float(sim.mean()); row[nm + "_sim_band"] = band(sim); row["p_" + nm] = pct(sim, int(mem.sum()))
        rows.append(row)
    return rows


say("  rungs: kind idx | pool pts  primes      BH   z(BH) | CR sum q   CR sim [5,95]  p | CR3 sum q  CR3 sim  | CR/BH derived (CR3)")
Bd["rungs"] = rung_table("k", list(range(1, 40, 2))) + rung_table("j", list(range(1, 21)))
for r in Bd["rungs"]:
    say("    %s %2d | %6d  %6d  %7.1f  %+5.2f | %7.1f  %7.1f [%5.0f,%5.0f] %.2f | %7.1f  %7.1f  | %.3f (%.3f)" % (
        r["kind"], r["idx"], r["pool_pts"], r["primes"], r["BH"], r["z"], r["CR_expected"], r["CR_sim_mean"], *r["CR_sim_band"], r["p_CR"], r["CR3_expected"], r["CR3_sim_mean"], r["derived_CR_over_BH"], r["derived_CR3_over_BH"]))
for kind in ("k", "j"):
    rr = [r for r in Bd["rungs"] if r["kind"] == kind]; chi2 = sum(r["z"] ** 2 for r in rr); tp = sum(r["primes"] for r in rr); tb = sum(r["BH"] for r in rr); tc = sum(r["CR_expected"] for r in rr); t3 = sum(r["CR3_expected"] for r in rr)
    gen = [r for r in rr if abs(r["derived_CR_over_BH"] - 1.01 / Rcorr) < 1e-9]; gp = sum(r["primes"] for r in gen); gb = sum(r["BH"] for r in gen); gc = sum(r["CR_expected"] for r in gen)
    say("  %s-rungs total: primes %d, BH %.0f (ratio %.4f), CR sum q %.0f (CR/BH %.4f, CR/primes %.4f), CR3 %.0f ; chi^2 over %d rungs vs BH = %.1f (Poisson expectation %d) ; rungs coprime to odd primes: primes %d, BH %.0f, CR %.0f" % (
        kind, tp, tb, tp / tb, tc, tc / tb, tc / tp, t3, len(rr), chi2, len(rr), gp, gb, gc))
    Bd["totals_" + kind] = dict(primes=tp, BH=tb, CR=tc, CR3=t3, chi2=chi2, n=len(rr), generic_primes=gp, generic_BH=gb, generic_CR=gc)
# density of theta4 near 0 (45-degree side) and near 1 (unit-ray side), N4, primes vs CR vs uniform
fb = np.arange(0, 0.0301, 0.002); hu = N4 * 0.002
h0 = np.histogram(T4, fb)[0]; h1 = np.histogram(1 - T4, fb)[0]
l0 = np.array([np.histogram(TS[k], fb)[0] for k in range(R_NULL)]); l1 = np.array([np.histogram(1 - TS[k], fb)[0] for k in range(R_NULL)])
say("  density of theta4 at the two ends, N = %d (uniform %.0f per bin of 0.002): bin | near 0 (45-deg ray): primes CR [5,95] z | near 1 (unit ray): primes CR [5,95] z" % (N4, hu))
Bd["density_ends"] = []
for k in range(len(fb) - 1):
    z0 = (h0[k] - l0[:, k].mean()) / max(l0[:, k].std(), 1.0); z1 = (h1[k] - l1[:, k].mean()) / max(l1[:, k].std(), 1.0)
    Bd["density_ends"].append(dict(lo=float(fb[k]), hi=float(fb[k + 1]), near0_primes=int(h0[k]), near0_CR=float(l0[:, k].mean()), near0_band=band(l0[:, k]), z0=float(z0), near1_primes=int(h1[k]), near1_CR=float(l1[:, k].mean()), near1_band=band(l1[:, k]), z1=float(z1)))
    say("    [%.3f, %.3f) | %5d %6.0f [%4.0f, %4.0f] %+5.1f | %5d %6.0f [%4.0f, %4.0f] %+5.1f" % (fb[k], fb[k + 1], h0[k], l0[:, k].mean(), *band(l0[:, k]), z0, h1[k], l1[:, k].mean(), *band(l1[:, k]), z1))
# maximum attainable model count at the exclusion boundary vs norm
Bd["c_at_boundary"] = {int(x): [float(model_count_grid(np.array([2 * math.sqrt(2) / (math.pi * math.sqrt(x))]))[0]), float(model_count_grid(np.array([1 - 4 / (math.pi * math.sqrt(x))]))[0])] for x in (1e3, 1e4, 1e5, 1e6, 4e6)}
say("  model count at the exclusion boundary [45-deg side, unit-ray side]: " + " ; ".join("q = %g: %.0f, %.0f" % (k, *v) for k, v in Bd["c_at_boundary"].items()))
OUT["b"] = Bd

# ------------------------------------------------------------------ (c) running mean of c vs N
say("\n=== (c) running mean of c(theta4) - c_0 over primes in norm order: primes vs iid and the lattice nulls ===")
Ns4 = np.arange(1, N4 + 1); run_p = np.cumsum(C4) / Ns4; run_iid = np.cumsum(C_iid, axis=1) / Ns4
run_null = {k: np.cumsum(v, axis=1) / Ns4 for k, v in CN.items()}
checkpoints = [60, 200, 500, 1000, 2000, 4000, 8000, 16000, 32000, 64000, N4]
say("  %7s %9s | %7s | %-24s | %-29s | %-29s | %-24s" % ("N", "x", "primes", "iid mean [5,95]  p", "CR mean [5,95]  p", "CR3 mean [5,95]  p", "CRp mean [5,95]"))
Cc = []
for n in checkpoints:
    i = n - 1; row = dict(N=n, x=int(P4[i]), primes=float(run_p[i] - c0), iid=float(run_iid[:, i].mean() - c0), iid_band=[v - c0 for v in band(run_iid[:, i])], p_iid=pct(run_iid[:, i], run_p[i]))
    for k in CN: row[k] = float(run_null[k][:, i].mean() - c0); row[k + "_band"] = [v - c0 for v in band(run_null[k][:, i])]; row["p_" + k] = pct(run_null[k][:, i], run_p[i])
    Cc.append(row)
    say("  %7d %9d | %+7.1f | %+6.1f [%+6.1f,%+6.1f] %.2f | %+6.1f [%+6.1f,%+6.1f] %.2f | %+6.1f [%+6.1f,%+6.1f] %.2f | %+6.1f [%+6.1f,%+6.1f]" % (
        n, row["x"], row["primes"], row["iid"], *row["iid_band"], row["p_iid"], row["CR"], *row["CR_band"], row["p_CR"], row["CR3"], *row["CR3_band"], row["p_CR3"], row["CRp"], *row["CRp_band"]))
lo_i, hi_i = np.percentile(run_iid, [5, 95], axis=0); lo_l, hi_l = np.percentile(run_null["CR"], [5, 95], axis=0); lo_3, hi_3 = np.percentile(run_null["CR3"], [5, 95], axis=0)
out_iid = float(np.mean(((run_p < lo_i) | (run_p > hi_i))[29:])); out_l = float(np.mean(((run_p < lo_l) | (run_p > hi_l))[29:])); out_3 = float(np.mean(((run_p < lo_3) | (run_p > hi_3))[29:]))
res = run_p - run_null["CR"].mean(axis=0); sdn = run_null["CR"].std(axis=0); res3 = run_p - run_null["CR3"].mean(axis=0); sd3 = run_null["CR3"].std(axis=0)
say("  fraction of N >= 30 with the prime running mean outside the 90%% band: iid %.3f ; CR %.3f ; CR3 %.3f (expected 0.10)" % (out_iid, out_l, out_3))
say("  (primes - null mean)/sd(null) averaged over N in [1e3,1e4] / [1e4,1e5] / [1e5,N4]: CR %+.2f / %+.2f / %+.2f ; CR3 %+.2f / %+.2f / %+.2f" % (
    np.mean((res / sdn)[999:10000]), np.mean((res / sdn)[9999:100000]), np.mean((res / sdn)[99999:]), np.mean((res3 / sd3)[999:10000]), np.mean((res3 / sd3)[9999:100000]), np.mean((res3 / sd3)[99999:])))
inner = (K4 == 1) | (B4 == 1) | (B4 == 2)
wts = {n: float(np.sum((C4[:n] - c0)[inner[:n]]) / n) for n in (16000, N4)}
say("  the three innermost rungs (k = 1, j = 1, j = 2) alone contribute to (mean c - c_0): %+.2f at N = 16000 (%d primes), %+.2f at N = %d (%d primes)" % (wts[16000], inner[:16000].sum(), wts[N4], N4, inner.sum()))
OUT["c"] = dict(running_mean=Cc, outside_band=dict(iid=out_iid, CR=out_l, CR3=out_3), resid_z_CR=[float(np.mean((res / sdn)[999:10000])), float(np.mean((res / sdn)[9999:100000])), float(np.mean((res / sdn)[99999:]))],
                resid_z_CR3=[float(np.mean((res3 / sd3)[999:10000])), float(np.mean((res3 / sd3)[9999:100000])), float(np.mean((res3 / sd3)[99999:]))], inner_rung_weight=wts)

# ------------------------------------------------------------------ (d) primality-specific statistics
say("\n=== (d) primality-specific statistics vs the lattice null ===")
D = {}
say("  --- block-mean variance of c: ratio primes / null mean, [null 5,95 as ratios], p ---")
for label, Cx, Ci, Cp, Cl, Cl3 in (("4e5", C5, C_iid[:, :N5], C_perm[:, :N5], CS[:, :N5], C3[:, :N5]), ("4e6", C4, C_iid, C_perm, CS, C3)):
    say("  norm <= %s (N = %d): marginal var(c) primes / CR = %.3f [%.3f, %.3f] ; / CR3 = %.3f ; / iid = %.3f" % (label, len(Cx), Cx.var() / Cl.var(axis=1).mean(), *[Cx.var() / v for v in band(Cl.var(axis=1))[::-1]], Cx.var() / Cl3.var(axis=1).mean(), Cx.var() / Ci.var(axis=1).mean()))
    say("  %5s %6s | %-25s | %-25s | %-25s | %-25s" % ("B", "blocks", "iid", "perm", "CR", "CR3"))
    D["block_" + label] = {"marginal_CR": float(Cx.var() / Cl.var(axis=1).mean()), "marginal_CR3": float(Cx.var() / Cl3.var(axis=1).mean()), "marginal_iid": float(Cx.var() / Ci.var(axis=1).mean())}
    for B in (25, 50, 100, 200, 300, 500, 1000, 2000, 5000):
        if len(Cx) // B < 6: continue
        v = block_var(Cx, B); e = dict(blocks=len(Cx) // B, V=v)
        for nm, vn in (("iid", block_var_rows(Ci, B)), ("perm", block_var_rows(Cp, B)), ("CR", block_var_rows(Cl, B)), ("CR3", block_var_rows(Cl3, B))):
            e["ratio_" + nm] = float(v / vn.mean()); e["band_" + nm] = [float(b / vn.mean()) for b in band(vn)]; e["p_" + nm] = pct(vn, v)
        D["block_" + label][B] = e
        say("  %5d %6d | %6.3f [%5.3f,%5.3f] %.2f | %6.3f [%5.3f,%5.3f] %.2f | %6.3f [%5.3f,%5.3f] %.2f | %6.3f [%5.3f,%5.3f] %.2f" % (
            B, e["blocks"], e["ratio_iid"], *e["band_iid"], e["p_iid"], e["ratio_perm"], *e["band_perm"], e["p_perm"], e["ratio_CR"], *e["band_CR"], e["p_CR"], e["ratio_CR3"], *e["band_CR3"], e["p_CR3"]))
say("  --- nearest-neighbour spacings of the folded angles phi4 (units of the mean spacing 1/(2N)) ---")
dup = float(np.mean([1 - len(dedup(fold(TS[k]))) / N4 for k in range(R_NULL)]))
say("  CR duplicates (non-primitive multiples at the same angle) removed for spacing / number-variance statistics: %.4f of the points" % dup)
for label, phi, n, x in (("4e5", PHI5, N5, 400000), ("4e6", PHI4, N4, X4)):
    sp = spacings(phi); floor = 4 / (math.pi * x) * 2 * n; ts = np.sort(T4[:n]); dmin = float(min(np.diff(ts).min(), 1 - ts[-1] + ts[0]) * 2 * n)
    spl = [spacings(dedup(fold(TS[k, :n]))) for k in range(R_NULL)]; sp3 = [spacings(dedup(fold(T3[k, :n]))) for k in range(R_NULL)]; spi = [spacings(fold(U_iid[k, :n])) for k in range(100)]
    e = dict(floor=floor, min_unfolded=dmin, min_folded=float(sp.min()), frac_lt_0_1=float(np.mean(sp < 0.1)), frac_CR=band([np.mean(s < 0.1) for s in spl]), frac_CR3=band([np.mean(s < 0.1) for s in sp3]), frac_iid=band([np.mean(s < 0.1) for s in spi]),
             ks=ks_exp(sp), ks_CR=band([ks_exp(s) for s in spl]), ks_CR3=band([ks_exp(s) for s in sp3]), ks_iid=band([ks_exp(s) for s in spi]), p_frac_CR=pct([np.mean(s < 0.1) for s in spl], float(np.mean(sp < 0.1))), p_ks_CR=pct([ks_exp(s) for s in spl], ks_exp(sp)))
    D["spacing_" + label] = e
    say("  norm <= %s: lattice floor 4/(pi x) * 2N = %.3f ; observed min: unfolded %.3f, folded %.3f ; frac(s < 0.1): primes %.4f, CR [%.4f, %.4f] p=%.2f, CR3 [%.4f, %.4f], iid [%.4f, %.4f] ; KS vs exp(-s): primes %.4f, CR [%.4f, %.4f] p=%.2f, iid [%.4f, %.4f]" % (
        label, floor, dmin, sp.min(), e["frac_lt_0_1"], *e["frac_CR"], e["p_frac_CR"], *e["frac_CR3"], *e["frac_iid"], e["ks"], *e["ks_CR"], e["p_ks_CR"], *e["ks_iid"]))
say("  --- number variance of the folded angles, windows holding L points on average (hex 4e6: 0.851 / 0.617 / 0.287 of its null at L = 100 / 1000 / 10000) ---")
D["number_variance"] = {}
for label, phi, n, Ls in (("4e5", PHI5, N5, (5, 20, 100, 500, 2000)), ("4e6", PHI4, N4, (100, 1000, 10000))):
    for L in Ls:
        v = number_variance(phi, L); vl = np.array([number_variance(dedup(fold(TS[k, :n])), L) for k in range(R_NULL)]); v3 = np.array([number_variance(dedup(fold(T3[k, :n])), L) for k in range(R_NULL)]); vi = np.array([number_variance(fold(U_iid[k, :n]), L) for k in range(100)])
        D["number_variance"]["%s_L%d" % (label, L)] = dict(primes=v, CR_mean=float(vl.mean()), CR_band=band(vl), p_CR=pct(vl, v), ratio_CR=float(v / vl.mean()), CR3_mean=float(v3.mean()), ratio_CR3=float(v / v3.mean()), iid_mean=float(vi.mean()), iid_band=band(vi), ratio_iid=float(v / vi.mean()))
        say("  %s L = %5d: primes %8.1f ; CR %8.1f [%8.1f, %8.1f] p = %.2f ratio %.3f ; CR3 %8.1f ratio %.3f ; iid %8.1f [%8.1f, %8.1f] ratio %.3f" % (
            label, L, v, vl.mean(), *band(vl), pct(vl, v), v / vl.mean(), v3.mean(), v / v3.mean(), vi.mean(), *band(vi), v / vi.mean()))
OUT["d"] = D
say("  [%.0f s]" % (time.time() - t0))

# ------------------------------------------------------------------ (e) Rudnick-Waxman statistic, their normalisation
say("\n=== (e) Rudnick-Waxman: Var(N_{K,x}) / (N/K) vs beta = log K / log N, exact sliding-sector variance; conjecture min(1, 2 beta) ===")


def rw_var(u, K):
    """exact Var over a uniformly random centre of the count of points of u (mod 1) in a window of length 1/K"""
    n = len(u); w = 1.0 / K; lo = (u - w / 2) % 1.0; hi = (u + w / 2) % 1.0
    pts = np.concatenate([lo, hi]); vals = np.concatenate([np.ones(n), -np.ones(n)]); o = np.argsort(pts, kind="stable"); pts = pts[o]; vals = vals[o]
    counts = int(np.sum(lo > hi)) + np.cumsum(vals); lengths = np.diff(np.append(pts, pts[0] + 1.0)); mean = n * w
    assert abs(np.sum(counts * lengths) - mean) < 1e-6 * max(1.0, mean), (np.sum(counts * lengths), mean)
    return float(np.sum((counts - mean) ** 2 * lengths))


def rw_curve(u, betas):
    n = len(u); out = []
    for b in betas:
        K = max(2, int(round(n ** b))); out.append(rw_var(u, K) / (n / K))
    return np.array(out)


BETAS = np.round(np.arange(0.10, 1.051, 0.05), 2)
E = {"betas": BETAS.tolist(), "conjecture": np.minimum(1, 2 * BETAS).tolist()}
# Gaussian primes: all split prime ideals, u = 2 theta_p/pi and 1 - u
for label, n in (("1e5", N6), ("4e5", N5), ("4e6", N4)):
    u = np.concatenate([U4[:n], 1 - U4[:n]]); E["primes_" + label] = dict(N=2 * n, ratio=rw_curve(u, BETAS).tolist())
# CR null (own points, both conjugates) and iid
UL = 2.0 * np.arctan2(NULL["CR"]["B"].astype(float), NULL["CR"]["A"].astype(float)) / math.pi
cr_curves = np.array([rw_curve(np.concatenate([UL[r], 1 - UL[r]]), BETAS) for r in range(R_RW)])
iid_curves = np.array([rw_curve(rng.random(2 * N4), BETAS) for r in range(R_RW)])
E["CR_4e6"] = dict(mean=cr_curves.mean(axis=0).tolist(), band_lo=np.percentile(cr_curves, 5, axis=0).tolist(), band_hi=np.percentile(cr_curves, 95, axis=0).tolist())
E["iid_4e6"] = dict(mean=iid_curves.mean(axis=0).tolist(), band_lo=np.percentile(iid_curves, 5, axis=0).tolist(), band_hi=np.percentile(iid_curves, 95, axis=0).tolist())
UL5 = UL[:, :N5]; cr5 = np.array([rw_curve(np.concatenate([UL5[r], 1 - UL5[r]]), BETAS) for r in range(R_RW)]); E["CR_4e5"] = dict(mean=cr5.mean(axis=0).tolist(), band_lo=np.percentile(cr5, 5, axis=0).tolist(), band_hi=np.percentile(cr5, 95, axis=0).tolist())
say("  Gaussian primes, N = #split prime ideals (both conjugates); K = round(N^beta); window length pi/(2K) in theta_p = 1/K in u")
say("  %5s %7s | %-7s %-7s %-7s | %-22s | %-22s | %-7s | %-22s" % ("beta", "K(4e6)", "p 1e5", "p 4e5", "p 4e6", "CR 4e6 mean [5,95]", "iid 4e6 mean [5,95]", "min(1,2b)", "CR 4e5 mean [5,95]"))
for i, b in enumerate(BETAS):
    K = max(2, int(round((2 * N4) ** b)))
    say("  %5.2f %7d | %7.3f %7.3f %7.3f | %7.3f [%6.3f, %6.3f] | %7.3f [%6.3f, %6.3f] | %7.3f | %7.3f [%6.3f, %6.3f]" % (
        b, K, E["primes_1e5"]["ratio"][i], E["primes_4e5"]["ratio"][i], E["primes_4e6"]["ratio"][i], E["CR_4e6"]["mean"][i], E["CR_4e6"]["band_lo"][i], E["CR_4e6"]["band_hi"][i],
        E["iid_4e6"]["mean"][i], E["iid_4e6"]["band_lo"][i], E["iid_4e6"]["band_hi"][i], min(1, 2 * b), E["CR_4e5"]["mean"][i], E["CR_4e5"]["band_lo"][i], E["CR_4e5"]["band_hi"][i]))
say("  [%.0f s]" % (time.time() - t0))
# Eisenstein primes: theta_p in [0, pi/3), u = 3 theta_p/pi; cache scripts/bounce/hex_prime_angles_4000000.npz (z = A + B w, arg in (-30, 0) deg)
HEXF = os.path.join(HERE, "..", "bounce", "hex_prime_angles_4000000.npz")
if os.path.exists(HEXF):
    dh = np.load(HEXF); PH, AH, BH_ = dh["P"], dh["A"], dh["B"]; NH = len(PH)
    xh = AH - BH_ / 2.0; yh = BH_ * math.sqrt(3) / 2.0; argh = np.arctan2(yh, xh); uh = (3.0 * argh / math.pi) % 1.0   # in (1/2, 1): the conjugate is 1 - uh
    assert np.all(PH == AH * AH - AH * BH_ + BH_ * BH_) and np.all((uh > 0.5) & (uh < 1.0)), (uh.min(), uh.max())
    E["hex_primes_4e6"] = dict(N=2 * NH, ratio=rw_curve(np.concatenate([uh, 1 - uh]), BETAS).tolist())
    NH5 = int(np.searchsorted(PH, 400000, "right")); E["hex_primes_4e5"] = dict(N=2 * NH5, ratio=rw_curve(np.concatenate([uh[:NH5], 1 - uh[:NH5]]), BETAS).tolist())
    # hex {2,3}-sieved Cramer null on the half sector 0 < arg < 30 deg (one point per prime-ideal pair), ray points excluded
    XH = int(X4 * 1.02) + 100; As, Bs = [], []
    for a in range(2, math.isqrt(4 * XH // 3) + 2):
        b = np.arange(1, (a + 1) // 2, dtype=np.int64); b = b[2 * b < a]; n = a * a - a * b + b * b; ok = (n <= XH) & (n % 2 == 1) & (n % 3 != 0)
        if ok.any(): As.append(np.full(int(ok.sum()), a, dtype=np.int64)); Bs.append(b[ok])
    HA = np.concatenate(As); HB = np.concatenate(Bs); HN = HA * HA - HA * HB + HB * HB; o = np.argsort(HN, kind="stable"); HA, HB, HN = HA[o], HB[o], HN[o]
    HU = (3.0 * np.arctan2(HB * math.sqrt(3) / 2.0, HA - HB / 2.0) / math.pi) % 1.0
    cnth = np.searchsorted(HN, PH, "right") - np.searchsorted(HN, PH, "left"); assert np.all(cnth == 1), np.bincount(cnth)
    sel = HN <= X4; SNh, SUh = HN[sel], HU[sel]; hq = np.maximum(200.0, 0.05 * SNh); lo_n = np.maximum(SNh - hq, 5.0); hi_n = np.minimum(SNh + hq, float(X4))
    npr = np.searchsorted(PH, hi_n, "right") - np.searchsorted(PH, lo_n, "left"); nS = np.searchsorted(SNh, hi_n, "right") - np.searchsorted(SNh, lo_n, "left"); Qh = np.minimum(1.0, 1.01 * npr / np.maximum(nS, 1))
    hx = []
    for r in range(20):
        idx = np.nonzero(rng.random(len(SNh)) < Qh)[0]; assert len(idx) >= NH; idx = idx[:NH]; hx.append(rw_curve(np.concatenate([SUh[idx], 1 - SUh[idx]]), BETAS))
    hx = np.array(hx); E["hex_CR_4e6"] = dict(mean=hx.mean(axis=0).tolist(), band_lo=np.percentile(hx, 5, axis=0).tolist(), band_hi=np.percentile(hx, 95, axis=0).tolist(), pool=int(len(SNh)))
    say("  Eisenstein primes (N = %d ideals; half-sector {2,3}-sieved pool %d points, 20 Cramer replicas):" % (2 * NH, len(SNh)))
    say("  %5s | %-7s %-7s | %-22s | %-9s | Z[i]/hex (primes) | Z[i] p/CR | hex p/CR" % ("beta", "hex 4e5", "hex 4e6", "hex CR mean [5,95]", "min(1,2b)"))
    E["ratios"] = []
    for i, b in enumerate(BETAS):
        rz = E["primes_4e6"]["ratio"][i] / E["CR_4e6"]["mean"][i]; rh = E["hex_primes_4e6"]["ratio"][i] / E["hex_CR_4e6"]["mean"][i]
        E["ratios"].append(dict(beta=float(b), Zi_over_hex=E["primes_4e6"]["ratio"][i] / E["hex_primes_4e6"]["ratio"][i], Zi_p_over_CR=rz, hex_p_over_CR=rh, Zi_p_over_conj=E["primes_4e6"]["ratio"][i] / min(1, 2 * b)))
        say("  %5.2f | %7.3f %7.3f | %7.3f [%6.3f, %6.3f] | %7.3f   | %7.3f           | %7.3f   | %7.3f" % (
            b, E["hex_primes_4e5"]["ratio"][i], E["hex_primes_4e6"]["ratio"][i], E["hex_CR_4e6"]["mean"][i], E["hex_CR_4e6"]["band_lo"][i], E["hex_CR_4e6"]["band_hi"][i], min(1, 2 * b), E["primes_4e6"]["ratio"][i] / E["hex_primes_4e6"]["ratio"][i], rz, rh))
else:
    say("  hex cache not found at %s -- Eisenstein comparison skipped" % HEXF)
# summary at the conventional betas
say("  summary, x = 4e6: beta | primes | CR | iid | conj | primes/CR | primes/conj")
E["summary"] = {}
for b in (0.25, 0.5, 0.75, 1.0):
    i = int(np.argmin(np.abs(BETAS - b))); E["summary"][b] = dict(primes=E["primes_4e6"]["ratio"][i], CR=E["CR_4e6"]["mean"][i], iid=E["iid_4e6"]["mean"][i], conj=min(1, 2 * b), p_over_CR=E["primes_4e6"]["ratio"][i] / E["CR_4e6"]["mean"][i], p_over_conj=E["primes_4e6"]["ratio"][i] / min(1, 2 * b),
                                      hex=E.get("hex_primes_4e6", {}).get("ratio", [None] * len(BETAS))[i])
    s = E["summary"][b]; say("    %.2f | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f%s" % (b, s["primes"], s["CR"], s["iid"], s["conj"], s["p_over_CR"], s["p_over_conj"], (" | hex %.3f" % s["hex"]) if s["hex"] is not None else ""))
OUT["e"] = E
say("  [%.0f s]" % (time.time() - t0))

# ------------------------------------------------------------------ JSON
with open(os.path.join(HERE, "prime_angles_null.json"), "w", encoding="utf-8") as f: json.dump(to_py(OUT), f, indent=1)

# ------------------------------------------------------------------ figures
fig, ax = plt.subplots(2, 3, figsize=(19, 10.5)); ax = ax.ravel()
a_ = ax[0]; sel = Ns4 >= 30
a_.fill_between(P4[sel], (lo_i - c0)[sel], (hi_i - c0)[sel], color=PAL[0], alpha=.18, label="iid uniform angles, 90% band")
a_.fill_between(P4[sel], (lo_l - c0)[sel], (hi_l - c0)[sel], color=PAL[1], alpha=.3, label="Cramér null on the λ-sieved lattice (CR), 90% band")
a_.plot(P4[sel], (run_null["CR"].mean(axis=0) - c0)[sel], color=PAL[1], lw=1.2, label="CR mean")
a_.plot(P4[sel], (run_null["CR3"].mean(axis=0) - c0)[sel], color=PAL[3], lw=1.2, ls="--", label="CR3 mean ({2,3}-sieved)")
a_.plot(P4[sel], (run_p - c0)[sel], color="k", lw=1.4, label="primes")
a_.set_xscale("log"); a_.axhline(0, color="gray", lw=.8); a_.set_xlabel("norm x of the N-th prime"); a_.set_ylabel("running mean of c(θ₄) − c₀"); a_.set_title("(c) running mean of the tongue-model count"); a_.legend(fontsize=8, loc="lower right"); a_.set_ylim(-120, 40)
a_ = ax[1]; Bs_ = sorted(k for k in D["block_4e6"] if isinstance(k, int))
for nm, col, lab in (("iid", PAL[0], "primes / iid"), ("perm", PAL[2], "primes / permuted"), ("CR", PAL[1], "primes / CR"), ("CR3", PAL[3], "primes / CR3")):
    a_.plot(Bs_, [D["block_4e6"][B]["ratio_" + nm] for B in Bs_], "o-", color=col, label=lab, ms=4)
a_.fill_between(Bs_, [D["block_4e6"][B]["band_CR"][0] for B in Bs_], [D["block_4e6"][B]["band_CR"][1] for B in Bs_], color=PAL[1], alpha=.2, label="CR 90% band")
a_.axhline(1, color="gray", lw=.8); a_.set_xscale("log"); a_.set_xlabel("block length B (consecutive primes, norm ≤ 4e6)"); a_.set_ylabel("block-mean variance ratio"); a_.set_title("(d) block-mean variance of c vs nulls"); a_.legend(fontsize=8)
a_ = ax[2]; Ls = [100, 1000, 10000]; nv = D["number_variance"]
a_.plot(Ls, [nv["4e6_L%d" % L]["primes"] for L in Ls], "ko-", label="primes")
a_.fill_between(Ls, [nv["4e6_L%d" % L]["CR_band"][0] for L in Ls], [nv["4e6_L%d" % L]["CR_band"][1] for L in Ls], color=PAL[1], alpha=.25, label="CR 90% band")
a_.plot(Ls, [nv["4e6_L%d" % L]["CR_mean"] for L in Ls], "-", color=PAL[1], label="CR mean"); a_.plot(Ls, [nv["4e6_L%d" % L]["iid_mean"] for L in Ls], "--", color=PAL[0], label="iid mean (≈ L)")
a_.set_xscale("log"); a_.set_yscale("log"); a_.set_xlabel("L = mean points per window (folded φ₄, N = %d)" % N4); a_.set_ylabel("number variance"); a_.set_title("(d) number variance: primes %.2f / %.2f / %.2f of CR (hex 0.85 / 0.62 / 0.29)" % tuple(nv["4e6_L%d" % L]["ratio_CR"] for L in Ls)); a_.legend(fontsize=8)
a_ = ax[3]
a_.plot(BETAS, E["conjecture"], color="gray", lw=2, label="Rudnick–Waxman Conj. 1.2: min(1, 2β)")
a_.fill_between(BETAS, E["iid_4e6"]["band_lo"], E["iid_4e6"]["band_hi"], color=PAL[0], alpha=.15, label="iid angles, 90% band")
a_.fill_between(BETAS, E["CR_4e6"]["band_lo"], E["CR_4e6"]["band_hi"], color=PAL[1], alpha=.3, label="Z[i] Cramér lattice null, 90% band"); a_.plot(BETAS, E["CR_4e6"]["mean"], color=PAL[1], lw=1)
a_.plot(BETAS, E["primes_4e6"]["ratio"], "ko-", ms=4, label="Gaussian primes, x = 4e6 (N = %d)" % (2 * N4)); a_.plot(BETAS, E["primes_4e5"]["ratio"], "k^--", ms=4, lw=.8, label="Gaussian primes, x = 4e5"); a_.plot(BETAS, E["primes_1e5"]["ratio"], "ks:", ms=3, lw=.8, label="Gaussian primes, x = 1e5")
if "hex_primes_4e6" in E:
    a_.plot(BETAS, E["hex_primes_4e6"]["ratio"], "o-", color=PAL[2], ms=4, label="Eisenstein primes, x = 4e6"); a_.fill_between(BETAS, E["hex_CR_4e6"]["band_lo"], E["hex_CR_4e6"]["band_hi"], color=PAL[2], alpha=.15, label="hex Cramér null, 90% band")
a_.set_xlabel("β = log K / log N  (K sectors of opening π/(2K))"); a_.set_ylabel("Var(N_K) / (N/K)"); a_.set_title("(e) Rudnick–Waxman sector variance, exact sliding statistic"); a_.set_ylim(0, 1.3); a_.legend(fontsize=7.5, loc="lower right")
a_ = ax[4]; ms_ = list(range(1, 13))
a_.axhspan(0.226, 1.731, color=PAL[0], alpha=.12, label="iid Rayleigh 90% band"); a_.axhline(0.886, color=PAL[0], lw=.8, ls="--")
a_.errorbar(ms_, [A_["weyl_theta4"][m]["4e6"]["CR_mean"] for m in ms_], yerr=[[A_["weyl_theta4"][m]["4e6"]["CR_mean"] - A_["weyl_theta4"][m]["4e6"]["CR_band"][0] for m in ms_], [A_["weyl_theta4"][m]["4e6"]["CR_band"][1] - A_["weyl_theta4"][m]["4e6"]["CR_mean"] for m in ms_]], fmt="s", color=PAL[1], ms=4, capsize=3, label="CR null mean, 90% band")
a_.plot(ms_, [A_["weyl_theta4"][m]["4e6"]["primes"] for m in ms_], "ko", ms=6, label="primes, N = %d" % N4); a_.plot(ms_, [A_["weyl_theta4"][m]["4e5"]["primes"] for m in ms_], "k^", ms=5, mfc="none", label="primes, N = %d" % N5)
a_.set_xlabel("m   (e^{2πimθ₄} = conj χ₂ₘ, χₘ = (α/|α|)^{4m})"); a_.set_ylabel("√N |S_m|"); a_.set_title("(a) Weyl sums of θ₄ vs iid and lattice null"); a_.set_xticks(ms_); a_.legend(fontsize=8)
a_ = ax[5]; xs = np.array([r["idx"] for r in Bd["rungs"] if r["kind"] == "k"]); xj = np.array([r["idx"] for r in Bd["rungs"] if r["kind"] == "j"])
rk = [r for r in Bd["rungs"] if r["kind"] == "k"]; rj = [r for r in Bd["rungs"] if r["kind"] == "j"]
a_.plot(xs, [r["primes"] / r["BH"] for r in rk], "ko", label="primes / Bateman–Horn, rungs k = |A−B| (45° ray)"); a_.plot(xj + 0.3, [r["primes"] / r["BH"] for r in rj], "k^", mfc="none", label="primes / BH, rungs j = B (unit ray)")
a_.plot(xs, [r["CR_sim_mean"] / r["BH"] for r in rk], "s", color=PAL[1], ms=4, label="CR null / BH (k)"); a_.plot(xj + 0.3, [r["CR_sim_mean"] / r["BH"] for r in rj], "v", color=PAL[1], ms=4, mfc="none", label="CR null / BH (j)")
a_.plot(xs, [r["CR3_sim_mean"] / r["BH"] for r in rk], "d", color=PAL[3], ms=4, label="CR3 null / BH (k)"); a_.plot(xj + 0.3, [r["CR3_sim_mean"] / r["BH"] for r in rj], "d", color=PAL[3], ms=4, mfc="none", label="CR3 null / BH (j)")
a_.axhline(1, color="gray", lw=.8); a_.set_xlabel("rung index (k odd: q = 2B² + 2kB + k² ; j: q = A² + j²)"); a_.set_ylabel("count / Bateman–Horn"); a_.set_title("(b) exclusion ladder: primes and nulls on the first rungs"); a_.legend(fontsize=7.5); a_.set_ylim(0.5, 1.6)
fig.suptitle("Gaussian prime angles θ₄ vs the λ-sieved lattice null (Z[i], 141,502 primes ≤ 4e6) — scripts/gaussian_rules/prime_angles_null.py", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.97)); fig.savefig(os.path.join(HERE, "prime_angles_null.png"), dpi=110); plt.close(fig)
# ladder figure
fig, ax = plt.subplots(1, 2, figsize=(15, 5.5))
for a_, side, lab in ((ax[0], T4 * sq, "θ₄·√q (45° ray side): rungs at (4/π)·asin(k/√(2q))·√q ≈ 0.900 k, k odd"), (ax[1], (1 - T4) * sq, "(1−θ₄)·√q (unit-ray side): rungs at (4/π)·asin(j/√q)·√q ≈ 1.273 j")):
    big = P4 > 1e4; a_.hist(side[big], bins=np.arange(0, 12.01, 0.02), color="k", histtype="stepfilled", alpha=.8, label="primes, q > 1e4")
    sl = (TS * np.sqrt(NULL["CR"]["N"].astype(float))) if side is not None and a_ is ax[0] else ((1 - TS) * np.sqrt(NULL["CR"]["N"].astype(float)))
    hcr = np.array([np.histogram(sl[r][NULL["CR"]["N"][r] > 1e4], bins=np.arange(0, 12.01, 0.02))[0] for r in range(R_NULL)]).mean(axis=0)
    a_.step(np.arange(0, 12.0, 0.02), hcr, where="post", color=PAL[1], lw=1, label="CR null mean (own norms)")
    a_.set_xlabel(lab); a_.set_ylabel("primes per bin of 0.02"); a_.legend(fontsize=8); a_.set_xlim(0, 12)
ax[0].set_title("(b) the exclusion ladder near θ₄ = 0: no prime below 2√2/π = 0.900"); ax[1].set_title("near θ₄ = 1: no prime below 4/π = 1.273")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "prime_angles_null_ladder.png"), dpi=110); plt.close(fig)
say("\nwrote prime_angles_null.json / .png / _ladder.png / .log   [%.0f s total]" % (time.time() - t0))
