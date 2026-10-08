"""GRH-scale test of the Hecke angle sums and decomposition of the resonance-count bias by character."""
import sys, os, math, cmath
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hecke_bias import primes_upto, rep, theta6, model_count   # module-level code in hecke_bias runs on import; acceptable here? no -> guarded below
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.dirname(os.path.abspath(__file__))
X = 400000
P = np.array([p for p in primes_upto(X) if p % 3 == 1]); T = np.array([theta6(rep(int(p))) for p in P]); N = len(T)
print("split primes <= %d: %d" % (X, N))
# (1) GRH scaling: S_m(x) = sum_{p<=x} chi_m(p); GRH => |S_m(x)| <= C sqrt(x) log x ... as a prime sum ~ sqrt(x)/log x * O(log cond).
#     Compare three normalisations of the running sums over N: sqrt(N), sqrt(N log x), sqrt(x) -- which one is flat?
Ns = np.arange(1, N + 1); logx = np.log(P.astype(float))
print("\nflatness test: std(log of normalised |S_m|) over N in [2000, %d] (smaller = flatter):" % N)
print("%4s %12s %16s %12s %22s" % ("m", "/sqrt(N)", "/sqrt(N log x)", "/sqrt(x)", "mean |S_m|/sqrt(x)"))
for m in (1, 2, 3, 4, 6, 12):
    S = np.cumsum(np.exp(2j * math.pi * m * T)); sel = slice(1999, N)
    a = np.abs(S[sel]) / np.sqrt(Ns[sel]); b = np.abs(S[sel]) / np.sqrt(Ns[sel] * logx[sel]); c = np.abs(S[sel]) / np.sqrt(P[sel])
    print("%4d %12.3f %16.3f %12.3f %22.3f" % (m, np.std(np.log(a)), np.std(np.log(b)), np.std(np.log(c)), c.mean()))
print("  iid-uniform reference for |S|/sqrt(N): sqrt(pi)/2 = 0.886 ; observed mean |S_m|/sqrt(N) at N: %s" %
      ", ".join("m=%d %.3f" % (m, abs(np.exp(2j*math.pi*m*T).sum()) / math.sqrt(N)) for m in (1, 2, 3, 6)))

# (2) oscillation of S_m(x)/sqrt(x) in log x: periodogram -> dominant frequency = candidate first zero height gamma_1 of L(s, chi_m)
print("\nperiodogram of S_m(x)/sqrt(x) against log x, x in [2000, %d]: dominant frequency gamma (zero height candidate)" % X)
fig, ax = plt.subplots(1, 3, figsize=(19, 5.2))
for m, col in ((1, "C0"), (2, "C3"), (3, "C2")):
    S = np.cumsum(np.exp(2j * math.pi * m * T)); sel = P >= 2000
    u = np.log(P[sel].astype(float)); y = (S[sel] / np.sqrt(P[sel])); ug = np.linspace(u.min(), u.max(), 4000)
    yr = np.interp(ug, u, y.real); yi = np.interp(ug, u, y.imag)
    gam = np.linspace(0.5, 40, 2000); pw = np.array([abs(np.sum((yr + 1j * yi - (yr + 1j * yi).mean()) * np.exp(-1j * g * ug))) for g in gam])
    top = gam[np.argsort(-pw)[:3]]
    print("  m=%d: top frequencies gamma = %s   (|S|/sqrt(x) range %.2f .. %.2f)" % (m, ", ".join("%.2f" % g for g in sorted(top)), np.abs(y).min(), np.abs(y).max()))
    ax[0].plot(u, y.real, color=col, lw=0.8, label="Re S_%d(x)/√x" % m)
    ax[1].plot(gam, pw / pw.max(), color=col, lw=0.8, label="m=%d" % m)
ax[0].set_xlabel("log x"); ax[0].set_ylabel("S_m(x)/√x"); ax[0].legend(fontsize=8); ax[0].set_title("Hecke prime sums at the √x scale (GRH: bounded oscillation)")
ax[1].set_xlabel("frequency γ in log x"); ax[1].set_ylabel("normalised power"); ax[1].legend(fontsize=8); ax[1].set_title("periodogram: candidate zero heights of L(s, χ_m)")

# (3) decompose the resonance-count bias by character
G = 4096; grid = (np.arange(G) + 0.5) / G; cg = np.array([model_count(t) for t in grid]); chat = np.fft.fft(cg) / G; c0 = chat[0].real
C = np.interp(T, grid, cg, period=1.0); bias = C.mean() - c0
Wm = np.array([np.exp(2j * math.pi * m * T).mean() for m in range(1, G // 2)])
terms = np.array([2 * (chat[m] * np.conj(Wm[m - 1])).real for m in range(1, G // 2)])
print("\nbias of the prime mean vs uniform at N=%d: %.2f  (c0 = %.1f) ; Fourier reconstruction %.2f" % (N, bias, c0, terms.sum()))
order = np.argsort(-np.abs(terms))[:10]
print("  largest character contributions 2Re(c_m W̄_m): " + ", ".join("m=%d: %+.2f" % (m + 1, terms[m]) for m in order))
print("  cumulative share of |bias| from m<=12: %.2f ; m<=100: %.2f ; sign of sum over m<=12: %+.2f" % (terms[:12].sum() / bias, terms[:100].sum() / bias, terms[:12].sum()))
ax[2].bar(np.arange(1, 61), terms[:60], color=["C3" if t < 0 else "C0" for t in terms[:60]]); ax[2].axhline(0, color="k", lw=.6)
ax[2].set_xlabel("character index m"); ax[2].set_ylabel("contribution to count bias"); ax[2].set_title("bias %.1f decomposed by Hecke character (N=%d)" % (bias, N))
plt.tight_layout(); plt.savefig(os.path.join(OUT, "hecke_bias2.png"), dpi=130); print("wrote hecke_bias2.png")
