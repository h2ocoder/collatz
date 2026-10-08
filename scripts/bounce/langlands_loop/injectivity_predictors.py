"""ITEM 5 (part 2) -- which single predictor best separates injective from non-injective split primes?

Reads injectivity_table_<QMAX>.json written by injectivity_criterion.py (one row per split prime
7 <= q <= QMAX with the exact collision count K = #(Z[w] in pH ∩ (pH + pbar)) and candidate features).
Tests
  (i)   congruence rules q mod M, M in {12, 24, 36, 72} (best class->label assignment; the optimistic
        accuracy is compared with a label-permutation null, 2000 shuffles);
  (ii)  parity and mod-3 data of the primary representative (a = 2 mod 3, b = 0 mod 3), and of the
        canonical (a >= b >= 0) representative; sign/size of lambda = tr(pbar^2)/q; folded angle psi;
  (iii) line families (cuban 3t^2+3t+1, a^2-a+1);
  (iv)  cubic residuacity of 2 and of 3 mod q;
  (v)   the geometric expected count E = (2/sqrt3) q Area(D(rho)) and q, psi alone (best threshold).
Writes injectivity_criterion.png.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/langlands_loop/injectivity_predictors.py [QMAX]
"""
import sys, os, json, math
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
rows = json.load(open(os.path.join(HERE, f"injectivity_table_{QMAX}.json")))
n = len(rows)
y = np.array([1 if r['K'] > 0 else 0 for r in rows])
q = np.array([r['q'] for r in rows]); E = np.array([r['E'] for r in rows]); psi = np.array([r['psi'] for r in rows])
lam = np.array([r['lam'] for r in rows]); K = np.array([r['K'] for r in rows])
print(f"{n} split primes <= {QMAX}: {y.sum()} non-injective, {n - y.sum()} injective; majority-class accuracy {max(y.mean(), 1 - y.mean()):.3f}")
rng = np.random.default_rng(1)

def best_class_rule(labels, yy):
    """accuracy of the best rule label-class -> {0,1}; returns acc and the rule."""
    acc = 0; rule = {}
    for c in set(labels):
        m = labels == c
        k1 = yy[m].sum(); k0 = m.sum() - k1
        rule[c] = int(k1 >= k0); acc += max(k0, k1)
    return acc / len(yy), rule

print("\n(i) congruence rules q mod M (optimistic best-assignment accuracy vs permutation null)")
for M in (12, 24, 36, 72):
    lab = q % M
    acc, rule = best_class_rule(lab, y)
    null = np.array([best_class_rule(lab, rng.permutation(y))[0] for _ in range(2000)])
    print(f"  M={M:>2}: classes used {len(set(lab)):>2}, best acc {acc:.3f}; null mean {null.mean():.3f}, 95% {np.quantile(null, .95):.3f}, p = {(null >= acc).mean():.3f}; rule {dict(sorted(rule.items()))}")

print("\n(ii) representative data")
for name, lab in [("primary a mod 2", np.array([r['pa'] % 2 for r in rows])), ("primary b mod 2", np.array([r['pb'] % 2 for r in rows])),
                  ("primary (a mod 2, b mod 2)", np.array([2 * (r['pa'] % 2) + (r['pb'] % 2) for r in rows])),
                  ("primary a mod 9", np.array([r['pa'] % 9 for r in rows])), ("primary b mod 9", np.array([r['pb'] % 9 for r in rows])),
                  ("canonical a mod 2", np.array([r['a'] % 2 for r in rows])), ("canonical b mod 2", np.array([r['b'] % 2 for r in rows])),
                  ("canonical (a,b) mod 3", np.array([3 * (r['a'] % 3) + (r['b'] % 3) for r in rows])),
                  ("q mod 4", q % 4), ("q mod 8", q % 8), ("q mod 9", q % 9), ("q mod 7", q % 7), ("q mod 5", q % 5)]:
    acc, rule = best_class_rule(lab, y)
    null = np.array([best_class_rule(lab, rng.permutation(y))[0] for _ in range(2000)])
    print(f"  {name:<28}: best acc {acc:.3f} (null mean {null.mean():.3f}, p = {(null >= acc).mean():.3f})")

print("\n(iii) line families")
for name, lab in [("cuban 3t^2+3t+1", np.array([int(r['cuban']) for r in rows])), ("a^2-a+1", np.array([int(r['line_a2']) for r in rows])),
                  ("cuban or a^2-a+1", np.array([int(r['cuban'] or r['line_a2']) for r in rows]))]:
    acc, rule = best_class_rule(lab, y)
    inj_in = sum(1 for r in rows if (lab[rows.index(r)] == 1) and r['K'] == 0); tot_in = int(lab.sum())
    print(f"  {name:<28}: best acc {acc:.3f}; members {tot_in}, of which injective {inj_in}; injective primes not in family: {sum(1 for r, l in zip(rows, lab) if l == 0 and r['K'] == 0)}")
print("  injective primes and their family:", [(r['q'], 'cuban' if r['cuban'] else ('a2-a+1' if r['line_a2'] else 'other')) for r in rows if r['K'] == 0])

print("\n(iv) cubic residuacity")
for name, lab in [("2 is a cube mod q", np.array([int(r['cube2']) for r in rows])), ("3 is a cube mod q", np.array([int(r['cube3']) for r in rows])),
                  ("(2 cube, 3 cube)", np.array([2 * int(r['cube2']) + int(r['cube3']) for r in rows]))]:
    acc, rule = best_class_rule(lab, y)
    null = np.array([best_class_rule(lab, rng.permutation(y))[0] for _ in range(2000)])
    print(f"  {name:<28}: best acc {acc:.3f} (null mean {null.mean():.3f}, p = {(null >= acc).mean():.3f}); rule {rule}")

print("\n(v) continuous features: best single threshold (accuracy, threshold, direction)")
def best_threshold(x, yy):
    order = np.argsort(x); xs = x[order]; ys = yy[order]
    best = (0, None, None)
    for i in range(len(xs) + 1):
        thr = (xs[i - 1] + xs[i]) / 2 if 0 < i < len(xs) else (xs[0] - 1 if i == 0 else xs[-1] + 1)
        pred_hi = (x > thr).astype(int)
        for direction, pred in (("x>thr => non-inj", pred_hi), ("x<thr => non-inj", 1 - pred_hi)):
            acc = (pred == yy).mean()
            if acc > best[0]: best = (acc, thr, direction)
    return best
for name, x in [("q", q.astype(float)), ("psi (folded angle, deg)", psi), ("theta6 folded |theta6-1/2|", np.abs(np.array([r['theta6'] for r in rows]) - 0.5)),
                ("lambda = tr(pbar^2)/q", lam), ("2 - lambda", 2 - lam), ("q*psi^2 (rad)", q * np.radians(psi) ** 2), ("areaD", np.array([r['areaD'] for r in rows])),
                ("E = (2/sqrt3) q areaD", E), ("kick max norm / q", np.array([r['kmax2'] / r['q'] for r in rows]))]:
    acc, thr, d = best_threshold(x, y)
    print(f"  {name:<28}: acc {acc:.3f} at thr {thr:.4g} ({d})")
# gap of the E separation
print(f"  E: max over injective = {E[y == 0].max():.4f} (q={q[y == 0][E[y == 0].argmax()]}), min over non-injective = {E[y == 1].min():.4f} (q={q[y == 1][E[y == 1].argmin()]})")
# E vs K relation
print(f"  corr(K, E) = {np.corrcoef(K, E)[0, 1]:.4f}; K/E over non-injective: median {np.median(K[y == 1] / E[y == 1]):.3f}, range {np.min(K[y == 1] / E[y == 1]):.3f}-{np.max(K[y == 1] / E[y == 1]):.3f}")
print(f"  K - E: mean {np.mean(K - E):+.3f}, sd {np.std(K - E):.3f}; max |K - E| = {np.max(np.abs(K - E)):.3f}")

# ---- figure ----
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
inj = y == 0
ax[0].scatter(psi[~inj], q[~inj], c="tab:red", s=22, label=f"non-injective ({(~inj).sum()})")
ax[0].scatter(psi[inj], q[inj], c="tab:blue", s=30, marker="s", label=f"injective ({inj.sum()})")
ps = np.linspace(0.3, 30, 400)
def Efun(qq, psdeg):
    al = math.radians(psdeg); ws = sorted(1 - abs(math.cos(al - math.radians(60 * k))) for k in range(3))
    return (2 / math.sqrt(3)) * qq * ws[0] * ws[1] / math.sin(math.radians(60))
for lev, ls in ((0.9, "-"), (1.0, "--"), (1 / 3, ":")):
    qq = [lev / Efun(1.0, p_) for p_ in ps]
    ax[0].plot(ps, qq, "k" + ls, lw=1, label=f"E = {lev:.3g}")
ax[0].set_ylim(5, QMAX * 1.05); ax[0].set_yscale("log"); ax[0].set_xlabel("folded angle psi = dist(arg rho, 60Z)  [deg]"); ax[0].set_ylabel("q = N(p)")
ax[0].set_title("Collisions iff the parallelogram D_p = pH ∩ (pH + pbar)\ncontains a lattice point; E = Area(D_p)/covolume"); ax[0].legend(fontsize=8, loc="lower right")
ax[1].scatter(E[~inj], K[~inj], c="tab:red", s=22); ax[1].scatter(E[inj], K[inj], c="tab:blue", s=30, marker="s")
ax[1].plot([0, E.max()], [0, E.max()], "k-", lw=1, label="K = E"); ax[1].set_xlabel("E = expected lattice points in D_p"); ax[1].set_ylabel("K = exact lattice points in D_p (= collisions/6)")
ax[1].set_title("Exact count vs area (identity checked for all primes)"); ax[1].legend()
ax[2].scatter(q[~inj], E[~inj], c="tab:red", s=22, label="non-injective"); ax[2].scatter(q[inj], E[inj], c="tab:blue", s=30, marker="s", label="injective")
ax[2].axhline(1 / 3, color="k", ls=":", lw=1); ax[2].axhline(1, color="k", ls="--", lw=1); ax[2].axhline(4 / 3, color="k", ls="-.", lw=1)
ax[2].text(QMAX * 0.7, 1 / 3 + 0.05, "cuban rung (E -> 1/3)", fontsize=8); ax[2].text(QMAX * 0.7, 1.05, "a^2-a+1 rung (E -> 1)", fontsize=8); ax[2].text(QMAX * 0.7, 4 / 3 + 0.05, "k=2 pi-rung (E -> 4/3)", fontsize=8)
ax[2].set_yscale("log"); ax[2].set_xlabel("q"); ax[2].set_ylabel("E"); ax[2].set_title("Near-ray primes sit on discrete rungs E -> 4d^2/3\n(d = distance of the representative to the nearest 30-degree ray)"); ax[2].legend(fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "injectivity_criterion.png"), dpi=130)
print("saved injectivity_criterion.png")
