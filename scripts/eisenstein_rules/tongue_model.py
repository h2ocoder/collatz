"""Circle-map / lattice-closure model for the resonance cycle count.
  count(e) = (1 - exp(-R^2 delta_e^2 / (e kappa^2))) / (6 e delta_e^2),   delta_e = 2 sin(pi ||e theta6|| / 6)
  kappa = rms kick |c|/|p| over the residue classes mod p (measured).
Tests: (1) model total vs observed over 59 primes; (2) per-period predicted vs observed for 4 primes;
       (3) saturation prediction pi^2 R^2 / (36 kappa^2 q^2) for the q=2,3 tongues.
"""
import sys, os, math, cmath, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, to_complex, UNITS
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from cycles import sweep_cycles
from resonance import conj, dist
from resonance2 import quotient_data, ORD
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__)); R = 60

def kappa_rms(rep):
    p = Prime("p", rep); Nm = p.N; m = rep
    # one representative per residue class mod p: a + b w, a,b in range(Nm) covers classes with repetition; dedupe by small_rep
    reps = {small_rep((a, b), m, Nm) for a in range(Nm) for b in range(Nm)}
    vals = [abs(to_complex(c)) / abs(to_complex(m)) for c in reps]
    return (sum(v * v for v in vals) / len(vals)) ** .5, len(reps)

def model_terms(theta6, kappa, E=3000):
    out = {}
    for e in range(1, E + 1):
        d = 2 * math.sin(math.pi * dist(e * theta6) / 6)
        if d < 1e-12: out[e] = R * R / (6 * e * e * kappa * kappa); continue
        out[e] = (1 - math.exp(-R * R * d * d / (e * kappa * kappa))) / (6 * e * d * d)
    return out

recs = {}
for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
    r = json.loads(line); recs[r["q"]] = r
recs = [recs[q] for q in sorted(recs)]

print("=== (1) model total vs observed, 59 primes ===")
rows = []
for r in recs:
    k, ncls_mod = kappa_rms(tuple(r["rep"])); terms = model_terms(r["theta6"], k)
    tot = sum(terms.values()); rows.append((r, k, tot, terms))
print("  kappa range: %.3f – %.3f" % (min(k for _, k, _, _ in rows), max(k for _, k, _, _ in rows)))
xs = [math.log(t) for _, _, t, _ in rows]; ys = [math.log(r["ncls"]) for r, _, _, _ in rows]
n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
corr = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
slope = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs); icpt = my - slope * mx
print("  corr(log model, log observed) = %.3f ;  log obs = %.2f + %.2f log model  (ideal: slope 1) ; R^2 = %.3f" % (corr, icpt, slope, corr ** 2))
ratio = [r["ncls"] / t for r, _, t, _ in rows]; ratio.sort()
print("  observed/model ratio: median %.2f, quartiles %.2f – %.2f" % (ratio[n // 2], ratio[n // 4], ratio[3 * n // 4]))
# does the model reproduce the P^0.7 dependence?
def proximity(t, qmax=30): return max(1 / (q * q * max(dist(q * t), 1e-12)) for q in range(1, qmax + 1))
px = [math.log(proximity(r["theta6"])) for r, _, _, _ in rows]
for label, yy in (("observed", ys), ("model", xs)):
    mp = sum(px) / n; myy = sum(yy) / n
    sl = sum((a - mp) * (b - myy) for a, b in zip(px, yy)) / sum((a - mp) ** 2 for a in px)
    print("  slope of log %-8s vs log proximity: %.3f" % (label, sl))
print("\n  worst fits (|log obs/model| largest):")
for r, k, t, _ in sorted(rows, key=lambda t: -abs(math.log(t[0]["ncls"] / t[2])))[:8]:
    print("    p%-4d theta6 %.4f  observed %5d  model %7.1f  ratio %.2f  cf %s" % (r["q"], r["theta6"], r["ncls"], t, r["ncls"] / t, r["cf"][:6]))

print("\n=== (3) saturation: pi^2 R^2 / (36 kappa^2 q^2) vs tongue counts ===")
for q_, prs in ((2, [181, 97]), (3, [619, 409, 523, 103])):
    for pq in prs:
        r, k, t, _ = next(t for t in rows if t[0]["q"] == pq)
        print("  p%-4d q=%d  observed %5d  saturation %7.0f  full model %7.0f  (eps = |q theta6 - h| = %.4f)"
              % (pq, q_, r["ncls"], math.pi ** 2 * R * R / (36 * k * k * q_ * q_), t, dist(q_ * r["theta6"])))

print("\n=== (2) per-period predicted vs observed, four primes ===")
fig, axes = plt.subplots(1, 4, figsize=(20, 4.8))
for ax, pq in zip(axes, (7, 43, 97, 181)):
    r, k, t, terms = next(t for t in rows if t[0]["q"] == pq)
    p = Prime("p%d" % pq, tuple(r["rep"])); M = Modulus(p.name, [p]); mu = conj(tuple(r["rep"])); step = make_rule(M, mu)
    cyc, _ = sweep_cycles(M, mu, R=R, maxlen=60000)
    seen = set(); obs = Counter()
    for c in cyc:
        if c["cls"] in seen: continue
        seen.add(c["cls"]); eq, h = quotient_data(c["cyc"], step, M); obs[eq] += 1
    es = sorted(set(obs) | {e for e, v in terms.items() if v > 0.5})
    print("  p%d (theta6 %.4f, kappa %.3f): total observed %d, model %.0f" % (pq, r["theta6"], k, sum(obs.values()), t))
    print("    %6s %8s %8s" % ("e_q", "observed", "model"))
    for e in es[:18]:
        print("    %6d %8d %8.1f" % (e, obs.get(e, 0), terms.get(e, 0)))
    ax.bar([e for e in es], [obs.get(e, 0) for e in es], width=0.8, alpha=.6, label="observed")
    ax.plot(es, [terms.get(e, 0) for e in es], "r.", ms=5, label="model")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title("p%d: classes per quotient period" % pq); ax.set_xlabel("e_q"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "tongue_model_periods.png"), dpi=120)

fig, ax = plt.subplots(figsize=(6.5, 6))
ax.loglog([t for _, _, t, _ in rows], [r["ncls"] for r, _, _, _ in rows], "o", ms=5)
lo = min(min(t for _, _, t, _ in rows), min(r["ncls"] for r, _, _, _ in rows)) * .8; hi = max(max(t for _, _, t, _ in rows), max(r["ncls"] for r, _, _, _ in rows)) * 1.2
ax.loglog([lo, hi], [lo, hi], "k--", lw=.7)
for r, _, t, _ in rows:
    if abs(math.log(r["ncls"] / t)) > 0.5 or r["ncls"] > 400: ax.annotate("p%d" % r["q"], (t, r["ncls"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax.set_xlabel("model count  sum_e (1-exp(-R^2 d^2/(e k^2)))/(6 e d^2)"); ax.set_ylabel("observed cycle classes"); ax.set_title("59 primes, corr %.2f" % corr)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "tongue_model.png"), dpi=130); print("wrote tongue_model.png, tongue_model_periods.png")
