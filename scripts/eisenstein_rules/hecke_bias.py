"""Finite-N Hecke discrepancy as a fingerprint in the resonance statistics.
theta6(p) for split primes in increasing order; running Weyl sums W_m(N); running KS discrepancy D_N;
running mean of the tongue-model count c(theta6) vs the uniform expectation c_0.
Identity: mean_N c = c_0 + 2 Re sum_m c_m conj(W_m(N)).  Compare against bootstrap uniform samples.
"""
import sys, os, math, cmath
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__)); R = 60; KAPPA = 0.372
def dist(x): return abs(x - round(x))
def model_count(theta6, kappa=KAPPA, E=3000):
    tot = 0.0; used = 0.0; NWIN = (2 * R + 1) ** 2
    for e in range(1, E + 1):
        d = 2 * math.sin(math.pi * dist(e * theta6) / 6)
        raw = R * R / (6 * e * e * kappa * kappa) if d < 1e-12 else (1 - math.exp(-R * R * d * d / (e * kappa * kappa))) / (6 * e * d * d)
        raw *= max(0.0, 1 - used); used = min(1.0, used + 6 * e * raw / NWIN); tot += raw
    return tot

def primes_upto(X):
    s = bytearray([1]) * (X + 1); s[0] = s[1] = 0
    for i in range(2, int(X ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(X + 1) if s[i]]
def rep(p):
    for a in range(int(math.sqrt(p)) + 2):
        for b in range(-a, a + 1):
            if a * a - a * b + b * b == p: return (a, b)
def theta6(r):
    z = complex(r[0] - r[1] / 2, r[1] * math.sqrt(3) / 2); return ((6 * cmath.phase(z.conjugate() / z) / (2 * math.pi)) % 1)

if __name__ == "__main__":
    X = 150000
    P = [p for p in primes_upto(X) if p % 3 == 1]; T = np.array([theta6(rep(p)) for p in P]); N = len(T)
    print("split primes <= %d: %d" % (X, N))

    # model count on a grid -> Fourier coefficients and interpolation
    G = 4096; grid = (np.arange(G) + 0.5) / G; cg = np.array([model_count(t) for t in grid])
    chat = np.fft.fft(cg) / G                        # c_m = (1/G) sum c(grid) e^{-2 pi i m grid}
    c0 = chat[0].real
    def c_of(t): return np.interp(t, grid, cg, period=1.0)
    C = c_of(T)
    print("uniform expectation c_0 = %.1f ; |c_m| for m=1..8: %s" % (c0, " ".join("%.1f" % abs(chat[m]) for m in range(1, 9))))
    print("  fraction of sum_m |c_m|^2 (m>=1) carried by m=2,3,4,6: %.3f" % (sum(abs(chat[m]) ** 2 for m in (2, 3, 4, 6)) / sum(abs(chat[m]) ** 2 for m in range(1, G // 2))))

    # running quantities
    Ns = np.arange(1, N + 1)
    runmean = np.cumsum(C) / Ns
    W = {m: np.cumsum(np.exp(2j * math.pi * m * T)) / Ns for m in range(1, 13)}
    pred_low = c0 + 2 * sum((chat[m] * np.conj(W[m])).real for m in range(1, 13))     # low-character prediction of the running mean
    # full identity check at N: mean = c0 + 2 Re sum_{m>=1} c_m conj(W_m)
    Wfull = np.array([np.exp(2j * math.pi * m * T).mean() for m in range(1, G // 2)])
    full = c0 + 2 * sum((chat[m] * np.conj(Wfull[m - 1])).real for m in range(1, G // 2))
    print("identity check at N=%d: running mean %.3f ; c0 + Fourier sum (m<%d) %.3f ; low-m (m<=12) only %.3f" % (N, runmean[-1], G // 2, full, pred_low[-1]))

    # bootstrap: uniform iid angles
    rng = np.random.default_rng(1); B = 400
    boot_mean = np.empty((B, N)); boot_W2 = np.empty((B, N)); boot_ks = []
    for b in range(B):
        U = rng.random(N); boot_mean[b] = np.cumsum(c_of(U)) / Ns; boot_W2[b] = np.abs(np.cumsum(np.exp(4j * math.pi * U)) / Ns)
    lo, hi = np.percentile(boot_mean, [5, 95], axis=0)

    def ks(x):
        xs = np.sort(x); n = len(xs); return max(np.max(np.arange(1, n + 1) / n - xs), np.max(xs - np.arange(n) / n))
    checkpoints = [59, 100, 300, 1000, 3000, N]
    print("\n%6s %9s %9s %9s %9s %9s %9s" % ("N", "mean c", "unif 5%", "unif 95%", "|W2|", "|W3|", "KS D_N"))
    for n in checkpoints:
        print("%6d %9.1f %9.1f %9.1f %9.4f %9.4f %9.4f" % (n, runmean[n - 1], lo[n - 1], hi[n - 1], abs(W[2][n - 1]), abs(W[3][n - 1]), ks(T[:n])))
    # scale of Weyl sums vs sqrt(N): sqrt(N)|W_m(N)| should be O(1) under GRH / random-like
    print("\nsqrt(N)|W_m(N)| averaged over N in [1000, %d]  (iid uniform gives sqrt(pi)/2 = 0.886):" % N)
    sel = slice(999, N)
    for m in (1, 2, 3, 4, 6, 12):
        print("  m=%2d : primes %.3f   bootstrap %.3f" % (m, np.mean(np.sqrt(Ns[sel]) * np.abs(W[m][sel])), np.mean(np.sqrt(Ns[sel]) * boot_W2[:, sel]) if m == 2 else float("nan")))
    # KS discrepancy of the prime angles vs iid: ratio of sqrt(N) D_N
    print("sqrt(N) KS at N=%d: primes %.3f ; iid uniform expectation ~0.87" % (N, math.sqrt(N) * ks(T)))
    # fraction of running-mean excursions outside the 90%% band
    outside = np.mean((runmean < lo) | (runmean > hi)); print("fraction of N (N>=30) where the prime running mean is outside the iid 90%% band: %.3f (iid: 0.10)" % np.mean(((runmean < lo) | (runmean > hi))[29:]))

    fig, ax = plt.subplots(1, 3, figsize=(19, 5.5))
    ax[0].fill_between(Ns, lo, hi, color="C0", alpha=.15, label="iid uniform angles, 90% band")
    ax[0].plot(Ns, runmean, "k-", lw=1, label="prime angles θ₆")
    ax[0].plot(Ns, pred_low, "C3--", lw=0.8, label="c₀ + low characters m ≤ 12")
    ax[0].axhline(c0, color="gray", ls=":", lw=0.8); ax[0].set_xscale("log"); ax[0].set_xlim(30, N); ax[0].set_ylim(c0 - 80, c0 + 120)
    ax[0].set_xlabel("N (split primes in increasing order)"); ax[0].set_ylabel("running mean of model cycle count"); ax[0].legend(fontsize=8); ax[0].set_title("resonance statistics vs N")
    for m, col in ((2, "C3"), (3, "C2"), (6, "C1")):
        ax[1].plot(Ns, np.sqrt(Ns) * np.abs(W[m]), color=col, lw=0.8, label="m=%d" % m)
    ax[1].axhline(math.sqrt(math.pi) / 2, color="gray", ls=":", label="iid expectation √π/2"); ax[1].set_xscale("log"); ax[1].set_xlim(30, N)
    ax[1].set_xlabel("N"); ax[1].set_ylabel("√N · |W_m(N)|"); ax[1].legend(fontsize=8); ax[1].set_title("Weyl sums at the GRH scale")
    ax[2].plot(Ns, runmean - c0, "k-", lw=0.8, label="bias of running mean")
    ax[2].plot(Ns, 2 * (chat[2] * np.conj(W[2])).real + 2 * (chat[3] * np.conj(W[3])).real, "C3--", lw=0.8, label="2Re(c₂W̄₂ + c₃W̄₃)")
    ax[2].axhline(0, color="gray", lw=0.6); ax[2].set_xscale("log"); ax[2].set_xlim(30, N); ax[2].set_ylim(-80, 120)
    ax[2].set_xlabel("N"); ax[2].set_ylabel("count bias"); ax[2].legend(fontsize=8); ax[2].set_title("bias is carried by the m=2,3 characters")
    plt.tight_layout(); plt.savefig(os.path.join(OUT, "hecke_bias.png"), dpi=130); print("wrote hecke_bias.png")
