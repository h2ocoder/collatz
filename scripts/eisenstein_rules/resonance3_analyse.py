"""Analyse resonance3.jsonl: cycle-class count vs N(p) and vs Diophantine type of theta6."""
import sys, os, math, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from resonance import cf, dist
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

OUT = os.path.dirname(os.path.abspath(__file__))
recs = {}
for line in open(os.path.join(OUT, "resonance3.jsonl"), encoding="utf-8"):
    r = json.loads(line); recs[r["q"]] = r
recs = [recs[q] for q in sorted(recs)]
print("%d primes" % len(recs))

def convergents(a):
    h0, h1, k0, k1 = 0, 1, 1, 0; out = []
    for ai in a: h0, h1 = h1, ai * h1 + h0; k0, k1 = k1, ai * k1 + k0; out.append((h1, k1))
    return out
def proximity(theta6, qmax=30):
    """max over 1 <= q <= qmax of 1 / (q^2 ||q theta6||): how close theta6 is to a small-denominator rational."""
    return max(1 / (q * q * max(dist(q * theta6), 1e-12)) for q in range(1, qmax + 1))
def first_big(a):
    """largest a_{n+1}/q_n over the first few convergents (weighted early big partial quotient)."""
    cv = convergents(a); best = 0
    for n in range(1, min(len(a) - 1, 7)):
        qn = cv[n][1]; best = max(best, a[n + 1] / qn)
    return best

X = [math.log(r["q"]) for r in recs]; Y = [math.log(r["ncls"]) for r in recs]
def fit(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs); return my - b * mx, b
def corr(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sum((x - mx) ** 2 for x in xs) * sum((y - my) ** 2 for y in ys))

a0, b0 = fit(X, Y); res = [y - a0 - b0 * x for x, y in zip(X, Y)]
print("all %d primes: #classes ~ N^%.3f  (corr %.3f)" % (len(recs), b0, corr(X, Y)))
prox = [math.log(proximity(r["theta6"])) for r in recs]; fb = [math.log(first_big(r["cf"])) for r in recs]
mpq = [math.log(r["maxpq"]) for r in recs]; S = [math.log(r["S"]) for r in recs]
print("residual correlations:  log proximity %.3f   log first-big a/q %.3f   log max pq %.3f   log S %.3f"
      % (corr(prox, res), corr(fb, res), corr(mpq, res), corr(S, res)))

# baseline: badly approximable theta6 (proximity small)
thr = sorted(math.exp(p) for p in prox)[len(prox) // 2]
base = [(x, y) for x, y, p in zip(X, Y, prox) if math.exp(p) <= thr]
ab, bb = fit([x for x, y in base], [y for x, y in base])
print("badly-approximable half (proximity <= %.1f): #classes ~ N^%.3f (corr %.3f, n=%d)" % (thr, bb, corr([x for x, y in base], [y for x, y in base]), len(base)))
# two-variable fit: log ncls = a + b log N + c log proximity
import numpy as np
A = np.column_stack([np.ones(len(X)), X, prox]); coef, *_ = np.linalg.lstsq(A, np.array(Y), rcond=None)
pred = A @ coef; r2 = 1 - sum((np.array(Y) - pred) ** 2) / sum((np.array(Y) - np.mean(Y)) ** 2)
print("two-variable fit: log #classes = %.2f + %.3f log N + %.3f log proximity   R^2 = %.3f  (N-only R^2 = %.3f)"
      % (coef[0], coef[1], coef[2], r2, corr(X, Y) ** 2))

print("\ntop residuals (count above the N-law):")
for r, rs, p in sorted(zip(recs, res, prox), key=lambda t: -t[1])[:10]:
    print("  p%-4d classes %5d  residual %+.2f  theta6 %.4f  cf %s  proximity %6.1f  qp %s" % (r["q"], r["ncls"], rs, r["theta6"], r["cf"][:6], math.exp(p), r["qp"][:8]))
print("bottom residuals:")
for r, rs, p in sorted(zip(recs, res, prox), key=lambda t: t[1])[:6]:
    print("  p%-4d classes %5d  residual %+.2f  theta6 %.4f  cf %s  proximity %6.1f" % (r["q"], r["ncls"], rs, r["theta6"], r["cf"][:6], math.exp(p)))

# tongue structure: near-rational theta6 -> quotient periods are the denominator's multiples
print("\nresonance tongues: primes with theta6 within 0.01 of h/q, q <= 3:")
for r in recs:
    for q in (1, 2, 3):
        d = dist(q * r["theta6"])
        if d < 0.01 * q:
            print("  p%-4d theta6 %.4f ~ %d/%d  (|q theta - h| = %.4f)  classes %4d  qp %s" % (r["q"], r["theta6"], round(q * r["theta6"]), q, d, r["ncls"], r["qp"][:10]))

fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
sc = ax[0].scatter([r["q"] for r in recs], [r["ncls"] for r in recs], c=prox, cmap="viridis", s=30)
plt.colorbar(sc, ax=ax[0], label="log proximity of theta6 to a small rational")
xs = sorted(r["q"] for r in recs); ax[0].plot(xs, [math.exp(ab + bb * math.log(x)) for x in xs], "k--", lw=.8, label="badly-approximable fit N^%.2f" % bb)
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel("N(p)"); ax[0].set_ylabel("#cycle classes mod units (R=60)"); ax[0].legend(); ax[0].set_title("%d primes" % len(recs))
ax[1].scatter(prox, res, s=25)
for r, x, y in zip(recs, prox, res):
    if y > 0.6 or x > 4: ax[1].annotate("p%d" % r["q"], (x, y), fontsize=7, textcoords="offset points", xytext=(3, 2))
ax[1].set_xlabel("log proximity  max_q 1/(q^2 ||q theta6||)"); ax[1].set_ylabel("residual of log count after N-law"); ax[1].set_title("residual vs Diophantine proximity, corr %.2f" % corr(prox, res))
plt.tight_layout(); plt.savefig(os.path.join(OUT, "resonance3.png"), dpi=130); print("wrote resonance3.png")
