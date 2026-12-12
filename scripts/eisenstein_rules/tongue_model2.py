"""Tongue model with exclusion (saturation): periods are filled in increasing order and
each period-e point removes 6e lattice points from the pool, so multiples of a saturated
tongue period get nothing.  Self-contained (does not import the resonance modules, whose
top-level code re-runs sweeps)."""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from explore import mul, norm, to_complex, UNITS
from modulus_scan2 import Prime, Modulus, make_rule, small_rep
from cycles import sweep_cycles
from collections import Counter
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__)); R = 60; NWIN = (2 * R + 1) ** 2
def dist(x): return abs(x - round(x))
def conj(z): return (z[0] - z[1], -z[1])
ORD = {(1, 0): 1, (-1, 0): 2, (0, 1): 3, (-1, -1): 3, (0, -1): 6, (1, 1): 6}
def unit_mult(z, w):
    for h in UNITS:
        if mul(h, z) == w: return h
def quotient_period(cyc_pts, step, M):
    z0 = cyc_pts[0]; z = z0; eq = 0
    for _ in range(len(cyc_pts)):
        if M.coprime(z): eq += 1
        z = step(z)
        if unit_mult(z0, z) is not None: return eq
def kappa_rms(rep):
    Nm = norm(rep); reps = {small_rep((a, b), rep, Nm) for a in range(Nm) for b in range(Nm)}
    return (sum((abs(to_complex(c)) / abs(to_complex(rep))) ** 2 for c in reps) / len(reps)) ** .5

def model(theta6, kappa, E=3000, exclusion=True):
    terms = {}; used = 0.0
    for e in range(1, E + 1):
        d = 2 * math.sin(math.pi * dist(e * theta6) / 6)
        raw = R * R / (6 * e * e * kappa * kappa) if d < 1e-12 else (1 - math.exp(-R * R * d * d / (e * kappa * kappa))) / (6 * e * d * d)
        if exclusion:
            raw *= max(0.0, 1 - used); used = min(1.0, used + 6 * e * raw / NWIN)
        terms[e] = raw
    return terms

recs = {}
for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
    r = json.loads(line); recs[r["q"]] = r
recs = [recs[q] for q in sorted(recs)]

def stats(label, totals):
    xs = [math.log(t) for t in totals]; ys = [math.log(r["ncls"]) for r in recs]; n = len(xs)
    mx = sum(xs) / n; my = sum(ys) / n
    c = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / math.sqrt(sum((a - mx) ** 2 for a in xs) * sum((b - my) ** 2 for b in ys))
    sl = sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / sum((a - mx) ** 2 for a in xs)
    ratios = sorted(r["ncls"] / t for r, t in zip(recs, totals))
    px = [math.log(max(1 / (q * q * max(dist(q * r["theta6"]), 1e-12)) for q in range(1, 31))) for r in recs]
    mp = sum(px) / n; pslope = sum((a - mp) * (b - mx) for a, b in zip(px, xs)) / sum((a - mp) ** 2 for a in px)
    print("  %-22s corr %.3f  R^2 %.3f  slope(obs vs model) %.2f  median obs/model %.2f  [%.2f–%.2f]  model slope vs proximity %.2f"
          % (label, c, c * c, sl, ratios[n // 2], ratios[n // 4], ratios[3 * n // 4], pslope))
    return c

print("=== global fit, 59 primes (observed slope vs proximity = 0.74) ===")
K = {r["q"]: kappa_rms(tuple(r["rep"])) for r in recs}
plain = [sum(model(r["theta6"], K[r["q"]], exclusion=False).values()) for r in recs]
excl = [sum(model(r["theta6"], K[r["q"]]).values()) for r in recs]
stats("no exclusion", plain); c2 = stats("with exclusion", excl)

print("\n=== per-period with exclusion: p181, p43, p97, p7 ===")
fig, axes = plt.subplots(1, 4, figsize=(20, 4.8))
for ax, pq in zip(axes, (181, 43, 97, 7)):
    r = next(r for r in recs if r["q"] == pq); rep = tuple(r["rep"])
    p = Prime("p%d" % pq, rep); M = Modulus(p.name, [p]); mu = conj(rep); step = make_rule(M, mu)
    cyc, _ = sweep_cycles(M, mu, R=R, maxlen=60000); seen = set(); obs = Counter()
    for c in cyc:
        if c["cls"] in seen: continue
        seen.add(c["cls"]); obs[quotient_period(c["cyc"], step, M)] += 1
    terms = model(r["theta6"], K[pq]); es = sorted(set(obs) | {e for e, v in terms.items() if v > 0.5})
    print("  p%d: observed %d, model %.0f" % (pq, sum(obs.values()), sum(terms.values())))
    print("    " + "  ".join("e=%d: %d/%.0f" % (e, obs.get(e, 0), terms.get(e, 0)) for e in es[:14]))
    ax.bar(es, [obs.get(e, 0) for e in es], width=0.8, alpha=.6, label="observed"); ax.plot(es, [terms.get(e, 0) for e in es], "r.", ms=6, label="model + exclusion")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title("p%d" % pq); ax.set_xlabel("quotient period"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "tongue_model2_periods.png"), dpi=120)

fig, ax = plt.subplots(figsize=(6.5, 6))
ax.loglog(excl, [r["ncls"] for r in recs], "o", ms=5); lo = min(excl) * .8; hi = max(excl) * 1.3
ax.loglog([lo, hi], [lo, hi], "k--", lw=.7)
for r, t in zip(recs, excl):
    if abs(math.log(r["ncls"] / t)) > 0.5 or r["ncls"] > 400: ax.annotate("p%d" % r["q"], (t, r["ncls"]), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax.set_xlabel("model with exclusion"); ax.set_ylabel("observed cycle classes"); ax.set_title("59 primes, corr %.2f, no fitted parameters" % c2)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "tongue_model2.png"), dpi=130); print("wrote tongue_model2.png, tongue_model2_periods.png")
