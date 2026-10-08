"""Quick look: the prime-angle staircase N(phi) rebuilt from Hecke-character waves.
phi(p) = 6*arg(p) mod 2pi (units act trivially); N(phi) - (N/2pi) phi = sum_{m!=0} W_m e^{i m phi}/(2 pi i m) + const,
W_m = sum_p e^{-i m phi(p)}.  Compare |W_m| with the iid Rayleigh scale sqrt(pi N)/2."""
import numpy as np, math
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = np.load("scripts/bounce/hex_prime_angles_4000000.npz"); A, B, P = d["A"], d["B"], d["P"]
z = A - B / 2 + 1j * B * math.sqrt(3) / 2
phi = np.mod(6 * np.concatenate([np.angle(z), -np.angle(z)]), 2 * math.pi); N = len(phi)   # both conjugate primes p, pbar
phi_s = np.sort(phi); grid = np.linspace(0, 2 * math.pi, 4000, endpoint=False)
stair = np.searchsorted(phi_s, grid, side="right") - N * grid / (2 * math.pi)
stair -= stair.mean()
M = 400; m = np.arange(1, M + 1)
W = np.array([np.exp(-1j * k * phi).sum() for k in m])              # Weyl sums
def recon(K):
    s = np.zeros_like(grid)
    for k in range(1, K + 1):
        s += 2 * np.real(W[k - 1] * np.exp(1j * k * grid) / (2j * math.pi * k))
    return s
errs = {K: (np.abs(stair - recon(K)).max(), np.sqrt(np.mean((stair - recon(K)) ** 2))) for K in (5, 20, 100, 400)}
print("N = %d primes; staircase wobble: sup %.1f, rms %.1f  (iid Kolmogorov scale sqrt(N)/2 = %.1f)" % (N, np.abs(stair).max(), np.sqrt(np.mean(stair ** 2)), math.sqrt(N) / 2))
for K, (e1, e2) in errs.items(): print("  reconstruction with %3d waves: max err %.1f, rms err %.2f" % (K, e1, e2))
ray = math.sqrt(math.pi * N) / 2
print("|W_m|/Rayleigh for m=1..12:", " ".join("%.2f" % (abs(W[k - 1]) / ray) for k in range(1, 13)))
print("fraction of m<=400 below the iid 5%% quantile (Rayleigh: 0.226*Rayleigh... using exact 5%% = sqrt(-ln 0.95)*sqrt(N)): %.3f  (iid: 0.05)" % np.mean(np.abs(W) < math.sqrt(-math.log(0.95)) * math.sqrt(N)))
fig, ax = plt.subplots(1, 3, figsize=(19, 5.2))
ax[0].plot(grid, stair, "k-", lw=1, label="staircase minus line (%d primes)" % N)
for K, c in ((5, "C3"), (20, "C1"), (100, "C0")): ax[0].plot(grid, recon(K), color=c, lw=0.8, label="%d waves" % K)
ax[0].set_xlabel("Hecke angle φ = 6·arg p"); ax[0].set_ylabel("N(φ) − Nφ/2π"); ax[0].legend(fontsize=8); ax[0].set_title("the prime-angle staircase rebuilt from character waves")
sub = np.concatenate([phi[:1000], phi[N//2:N//2+1000]]); ss = np.sort(sub); st2 = np.searchsorted(ss, grid, side="right") - 2000 * grid / (2 * math.pi); st2 -= st2.mean()
W2 = np.array([np.exp(-1j * k * sub).sum() for k in m])
def recon2(K): return sum(2 * np.real(W2[k - 1] * np.exp(1j * k * grid) / (2j * math.pi * k)) for k in range(1, K + 1))
ax[1].plot(grid, st2, "k-", lw=1, label="first 2000 primes"); 
for K, c in ((5, "C3"), (20, "C1"), (100, "C0")): ax[1].plot(grid, recon2(K), color=c, lw=0.8, label="%d waves" % K)
ax[1].set_xlabel("φ"); ax[1].legend(fontsize=8); ax[1].set_title("same, first 2000 primes (steps visible, Gibbs ringing at 100 waves)")
ax[2].bar(m[:60], np.abs(W[:60]) / ray, color=["C3" if abs(W[k - 1]) / ray < 0.3 else "C0" for k in m[:60]]); ax[2].axhline(1, color="k", lw=0.7, label="iid Rayleigh mean"); ax[2].axhline(math.sqrt(-math.log(0.95)) * math.sqrt(N) / ray, color="gray", ls=":", label="iid 5% quantile")
ax[2].set_xlabel("wave number m"); ax[2].set_ylabel("|W_m| / Rayleigh scale"); ax[2].legend(fontsize=8); ax[2].set_title("wave amplitudes: the m = 1 wave is anomalously weak")
plt.tight_layout(); plt.savefig("scripts/bounce/angle_staircase_quick.png", dpi=120); print("wrote angle_staircase_quick.png")
