"""The explicit bridge between 3x+1 and the Eisenstein resonance rules: both cycle counts are
(radial-closure penalty) x (angular resonance factor), and the penalties are the same object.

Collatz (Syracuse, odd n):  a cycle with s odd steps needs exactly k = ceil(s log2 3) halvings in s
steps, against the typical 2 per step.  Under the random-parity model the probability of the needed
division pattern is  C(k-1, s-1) / 2^k  ~  2^{-(1 - H(1/log2 3)) k}:  rate 0.0500 bits per T-step,
0.0793 bits per odd step.  Angular factor 1/(s |1 - 3^s/2^k|) (1-D small divisor).

Eisenstein resonance (modulus p split, mu = pbar, N(mu) = N(p)):  every cycle has e = k (README),
i.e. NO extra division in e expansions, against the typical 1/(N(p)-1) extras per expansion.  Under
the random-residue model that has probability  (1 - 1/N(p))^e:  rate log2(N(p)/(N(p)-1)) bits per
expansion -- 0.222 for p7, 0.078 for p19 (= Collatz's rate per odd step), 0.008 for p181.  Angular
factor 1/(6 e delta_e^2) with delta_e = 2 sin(pi ||e theta6|| / 6) (2-D small divisor, squared).

The README tongue model omits the penalty (it is ~1 for large primes).  This script:
  (A) re-evaluates the README model on the 59 primes of resonance3.jsonl (window R = 60);
  (B) multiplies each period term by (1 - 1/N(p))^e and re-fits -- does it repair the small-prime
      misses (p7: model 96 vs observed 30) without hurting the tongue primes?
  (C) window-free sums with and without the penalty (partial sums at E = 30 ... 3000), for the
      primes and for Collatz, to show that the penalty is what makes either count converge;
  (D) tabulates the penalty rates side by side.
Writes bridge_penalty.png.  Numbers for Collatz are recomputed here (same formulas as
diophantine_tongue.py) so the table is self-contained.
"""
import os, sys, json, math
from math import lgamma, log, exp, sin, pi
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
EIS = os.path.normpath(os.path.join(OUT, "..", "eisenstein_rules"))
sys.path.insert(0, EIS)
ALPHA = math.log2(3)
R = 60.0

try:
    from explore import to_complex
    from modulus_scan2 import Prime, small_rep

    def kappa_rms(rep):
        """same as tongue_model.py: rms of |c|/|p| over one representative per residue class mod p."""
        p = Prime("p", rep); Nm = p.N; m = rep
        reps = {small_rep((a, b), m, Nm) for a in range(Nm) for b in range(Nm)}
        vals = [abs(to_complex(c)) / abs(to_complex(m)) for c in reps]
        return (sum(v * v for v in vals) / len(vals)) ** .5
    KAPPA_SOURCE = "measured per prime (tongue_model.py routine)"
except Exception as ex:  # pragma: no cover
    kappa_rms = None
    KAPPA_SOURCE = "fallback constant 0.37 (import failed: %s)" % ex


def dist(x):
    return abs(x - round(x))


def tongue_terms(theta6, kappa, N, E=3000, penalty=False, window=True):
    out = {}
    pen = 1.0
    for e in range(1, E + 1):
        if penalty:
            pen *= (1.0 - 1.0 / N)
        d = 2 * sin(pi * dist(e * theta6) / 6)
        if d < 1e-12:
            base = R * R / (6 * e * e * kappa * kappa) if window else float("inf")
        else:
            base = (1 - exp(-R * R * d * d / (e * kappa * kappa))) / (6 * e * d * d) if window else 1 / (6 * e * d * d)
        out[e] = base * pen
    return out


def stats(model, obs):
    x = np.log(np.asarray(model)); y = np.log(np.asarray(obs))
    corr = np.corrcoef(x, y)[0, 1]
    slope, icpt = np.polyfit(x, y, 1)
    ratio = np.asarray(obs) / np.asarray(model)
    return corr, slope, np.median(ratio), np.percentile(ratio, 25), np.percentile(ratio, 75)


recs = sorted((json.loads(l) for l in open(os.path.join(EIS, "resonance3.jsonl"), encoding="utf-8")), key=lambda r: r["q"])
print("kappa:", KAPPA_SOURCE)
rows = []
for r in recs:
    N = r["q"]; rep = tuple(r["rep"]); th = r["theta6"]
    kappa = kappa_rms(rep) if kappa_rms else 0.37
    A = sum(tongue_terms(th, kappa, N).values())
    B = sum(tongue_terms(th, kappa, N, penalty=True).values())
    C = sum(tongue_terms(th, kappa, N, penalty=True, window=False).values())
    rows.append(dict(q=N, theta6=th, kappa=kappa, obs=r["ncls"], A=A, B=B, C=C, rate=math.log2(N / (N - 1.0))))

obs = [t["obs"] for t in rows]
print("\n=== (A) README tongue model vs (B) with the no-extra-division penalty (1 - 1/N)^e, 59 primes, R = 60 ===")
for lab, key in (("A: README model      ", "A"), ("B: with penalty      ", "B"), ("C: window-free+penalty", "C")):
    corr, slope, med, q1, q3 = stats([t[key] for t in rows], obs)
    print("  %s corr(log,log) = %.3f  slope = %.2f  median obs/model = %.2f  (IQR %.2f-%.2f)" % (lab, corr, slope, med, q1, q3))
small = [t for t in rows if t["q"] <= 43] + [t for t in rows if t["q"] in (181, 409, 619, 457, 691)]
print("\n  %5s %7s %6s %9s %9s %9s %9s %9s" % ("p", "theta6", "kappa", "observed", "A", "B", "C", "rate b/e"))
for t in small:
    print("  %5d %7.4f %6.3f %9d %9.1f %9.1f %9.1f %9.3f" % (t["q"], t["theta6"], t["kappa"], t["obs"], t["A"], t["B"], t["C"], t["rate"]))
# which group improves?
for lab, sel in (("N(p) <= 43", lambda t: t["q"] <= 43), ("N(p) > 43", lambda t: t["q"] > 43)):
    grp = [t for t in rows if sel(t)]
    ra = np.median([t["obs"] / t["A"] for t in grp]); rb = np.median([t["obs"] / t["B"] for t in grp])
    la = np.mean([abs(math.log(t["obs"] / t["A"])) for t in grp]); lb = np.mean([abs(math.log(t["obs"] / t["B"])) for t in grp])
    print("  %-10s (n=%2d): median obs/model  A %.2f -> B %.2f ;  mean |log ratio|  A %.3f -> B %.3f" % (lab, len(grp), ra, rb, la, lb))

print("\n=== (C) window-free partial sums: do the counts converge without the penalty? ===")
Es = (30, 100, 300, 1000, 3000)
print("  %-28s " % "" + " ".join("E<=%-5d" % E for E in Es))
for pq in (7, 19, 181, 691):
    t = next(t for t in rows if t["q"] == pq)
    for pen in (False, True):
        terms = tongue_terms(t["theta6"], t["kappa"], t["q"], penalty=pen, window=False)
        acc = np.cumsum([terms[e] for e in range(1, 3001)])
        print("  p%-4d %-21s " % (pq, "with penalty" if pen else "no penalty (1/(6 e d^2))") + " ".join("%8.1f" % acc[E - 1] for E in Es))


def log_binom(n, r):
    return lgamma(n + 1) - lgamma(r + 1) - lgamma(n - r + 1)


def E_collatz(s, k):
    delta = k - s * ALPHA
    denom = abs(math.expm1(-delta * math.log(2)))          # |1 - 3^s/2^k|
    pen = exp(log_binom(k - 1, s - 1) - k * log(2))
    return pen / (s * denom), pen, 1 / (s * denom)


acc_pen, acc_res = [], []
tp = tr = 0.0
for s in range(1, 3001):
    kc = math.ceil(s * ALPHA)
    tp += sum(E_collatz(s, k)[0] for k in range(kc, kc + 60))
    tr += E_collatz(s, kc)[2]
    acc_pen.append(tp); acc_res.append(tr)
print("  %-28s " % "Collatz, positive cycles:")
print("  %-28s " % "  no penalty 1/(s|1-3^s/2^k|)" + " ".join("%8.1f" % acc_res[E - 1] for E in Es))
print("  %-28s " % "  with penalty C(k-1,s-1)/2^k" + " ".join("%8.2f" % acc_pen[E - 1] for E in Es) + "   (reality: 1)")

print("\n=== (D) penalty rates, bits per expansion step ===")
H = -(1 / ALPHA) * math.log2(1 / ALPHA) - (1 - 1 / ALPHA) * math.log2(1 - 1 / ALPHA)
print("  Collatz: 1 - H(1/log2 3) = %.4f per T-step = %.4f per odd step (expansion)" % (1 - H, (1 - H) * ALPHA))
print("  Eisenstein resonance log2(N/(N-1)): " + ", ".join("p%d %.3f" % (t["q"], t["rate"]) for t in rows if t["q"] in (7, 13, 19, 31, 37, 43, 61, 181, 691)))
Nmatch = 1 / (1 - 2 ** (-(1 - H) * ALPHA))
print("  the prime whose per-expansion penalty rate equals Collatz's per-odd-step rate: N = %.1f (p19: %.3f); p19 has %d classes in the R = 60 window."
      % (Nmatch, math.log2(19 / 18), next(t["obs"] for t in rows if t["q"] == 19)))
print("  -> the penalty rate alone does not separate '1 cycle' from 'dozens'; the angular factor differs in dimension:")
print("     Collatz 1/(s |1 - 2^-(k - s a)|) ~ 1/(s ln2 ||s a||)  (1-D)   vs   1/(6 e delta_e^2) ~ 9/(2 pi^2 e ||e theta6||^2)  (2-D, squared small divisor).")
print("     at ||x|| = 0.01: 1-D factor at s=e=10: %.0f ;  2-D factor: %.0f" % (1 / (10 * math.log(2) * 0.01), 1 / (6 * 10 * (2 * sin(pi * 0.01 / 6)) ** 2)))

# ---------------------------------------------------------------- figure
fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2))
ax = axes[0]
ax.loglog([t["A"] for t in rows], obs, "o", ms=5, alpha=.6, label="A: README tongue model")
ax.loglog([t["B"] for t in rows], obs, "s", ms=5, alpha=.6, label="B: x (1-1/N(p))^e penalty")
lo = min(min(t["A"] for t in rows), min(t["B"] for t in rows), min(obs)) * .7
hi = max(max(t["A"] for t in rows), max(obs)) * 1.3
ax.loglog([lo, hi], [lo, hi], "k--", lw=.7)
for t in rows:
    if t["q"] <= 43:
        ax.annotate("p%d" % t["q"], (t["B"], t["obs"]), fontsize=7, textcoords="offset points", xytext=(4, -2))
ax.set_xlabel("model count"); ax.set_ylabel("observed cycle classes (R = 60)")
ax.set_title("resonance cycle count: with / without the radial-closure penalty", fontsize=9); ax.legend(fontsize=8)
ax = axes[1]
Ns = np.array([t["q"] for t in rows]); rates = np.array([t["rate"] for t in rows])
ax.semilogx(Ns, rates, "o", ms=4, label="Eisenstein resonance: log2(N/(N-1)) bits per expansion")
ax.axhline((1 - H) * ALPHA, color="r", lw=1.2, label="Collatz: (1-H(1/log2 3)) log2 3 = %.4f bits per odd step" % ((1 - H) * ALPHA))
ax.axhline(1 - H, color="r", ls=":", lw=1, label="Collatz: %.4f bits per T-step" % (1 - H))
ax.set_xlabel("N(p)"); ax.set_ylabel("penalty rate (bits per step)"); ax.set_title("radial-closure penalty rates", fontsize=9); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "bridge_penalty.png"), dpi=120)
print("\nwrote", os.path.join(OUT, "bridge_penalty.png"))
