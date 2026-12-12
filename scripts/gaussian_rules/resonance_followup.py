"""Follow-up diagnostics on resonance.jsonl:
  1. where the ~2x excess of the n = 1 tongue primes (theta4 = 0.03-0.12) sits: full period histograms vs the
     disc+exclusion model, split into the tongue period e = 1, the beat band e ~ 1/theta4 +- 30%, and the rest;
  2. regressions and model statistics restricted to q >= 29 (the hex sample started at 7, whose worst miss was p7);
  3. the mirror pair test: theta4 and 1 - theta4 are conjugate primes, so counts should be symmetric in the model;
     list observed counts of the primes nearest to theta4 = eps and 1 - eps for the same eps;
  4. the same for the per-period 'spurious multiples' (model predicts classes at 2n, 3n in an h/n tongue, observed ~0).
Writes resonance_followup.log / .json.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/resonance_followup.py
"""
import os, sys, json, math
from collections import Counter
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from resonance_analyse import model_terms, model_count, proximity, fit, corr, recs, T4, Q, NC, K, n, lq, ly, lP, MODEL, R  # noqa: E402  (re-runs the analysis quietly? no: it logs; acceptable)

LOG = os.path.join(HERE, "resonance_followup.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()
out = {}

log("== 1. n = 1 tongue primes: where is the excess? (observed / model, disc+exclusion) ==")
rows = []
for i, r in enumerate(recs):
    t = r["theta4"]; eps = min(t, 1 - t)
    if eps > 0.13: continue
    obs = Counter(c["eq"] for c in r["classes"]); _, td = model_terms(t, r["kappa"], window="disc")
    beat = 1 / eps; band = [e for e in range(1, 121) if abs(e - beat) <= 0.3 * beat and e > 1]
    o1, m1 = obs.get(1, 0), td[1][0]; ob = sum(obs.get(e, 0) for e in band); mb = sum(td[e][0] for e in band)
    orest = sum(v for e, v in obs.items() if e != 1 and e not in band); mrest = sum(v[0] for e, v in td.items() if e != 1 and e not in band)
    rows.append(dict(q=r["q"], theta4=t, eps=eps, beat=beat, ncls=r["ncls"], model=float(MODEL[i]), e1=[o1, float(m1)], beat_band=[ob, float(mb)], rest=[orest, float(mrest)],
                     periods=dict(sorted(obs.items()))))
    log("  q=%-4d eps %.4f beat %5.1f  total %4d/%6.1f   e=1 %3d/%5.1f   beat band %s: %3d/%5.1f   rest %3d/%5.1f   periods %s"
        % (r["q"], eps, beat, r["ncls"], MODEL[i], o1, m1, "[%d..%d]" % (band[0], band[-1]) if band else "[]", ob, mb, orest, mrest, dict(list(sorted(obs.items()))[:14])))
out["n1_tongue"] = rows
e1o = sum(r["e1"][0] for r in rows); e1m = sum(r["e1"][1] for r in rows); bo = sum(r["beat_band"][0] for r in rows); bm = sum(r["beat_band"][1] for r in rows)
ro = sum(r["rest"][0] for r in rows); rm = sum(r["rest"][1] for r in rows)
log("  pooled over %d primes: e=1 %d/%.0f (ratio %.2f); beat band %d/%.0f (ratio %.2f); rest %d/%.0f (ratio %.2f)" % (len(rows), e1o, e1m, e1o / e1m, bo, bm, bo / max(bm, 1e-9), ro, rm, ro / max(rm, 1e-9)))
out["n1_pooled"] = dict(e1=[e1o, e1m], beat=[bo, bm], rest=[ro, rm])

log("\n== 2. restricted to q >= 29 ==")
sel = Q >= 29; m = sel.sum()
c1, r2_1 = fit(lq[sel], ly[sel]); c2, r2_2 = fit(lP[sel], ly[sel])
A3 = np.column_stack([np.ones(m), lq[sel], lP[sel]]); c3, *_ = np.linalg.lstsq(A3, ly[sel], rcond=None); p3 = A3 @ c3; r2_3 = 1 - ((ly[sel] - p3) ** 2).sum() / ((ly[sel] - ly[sel].mean()) ** 2).sum()
log("  n = %d: log #classes ~ %.3f log q (corr %.3f); ~ %.3f log P (corr %.3f, R^2 %.3f); two-variable %.2f + %.3f log q + %.3f log P, R^2 %.3f"
    % (m, c1[1], corr(lq[sel], ly[sel]), c2[1], corr(lP[sel], ly[sel]), r2_2, c3[0], c3[1], c3[2], r2_3))
lm = np.log(MODEL[sel]); ratios = np.sort(NC[sel] / MODEL[sel])
log("  tongue model (disc+excl) on q >= 29: corr %.3f  R^2 %.3f  slope %.2f  median obs/model %.2f [%.2f-%.2f]" % (corr(lm, ly[sel]), corr(lm, ly[sel]) ** 2, fit(lm, ly[sel])[0][1], np.median(ratios), ratios[m // 4], ratios[3 * m // 4]))
out["q_ge_29"] = dict(n=int(m), q_exp=float(c1[1]), q_corr=corr(lq[sel], ly[sel]), P_slope=float(c2[1]), P_corr=corr(lP[sel], ly[sel]), two_var=[float(x) for x in c3], two_var_r2=float(r2_3),
                      model_corr=corr(lm, ly[sel]), model_slope=float(fit(lm, ly[sel])[0][1]), model_median=float(np.median(ratios)))
# proximity exponent of the observed counts restricted to the well-fit primes, and the model's
log("  observed slope vs log P: %.3f ; model slope vs log P: %.3f  (hex 0.74 vs 0.52)" % (fit(lP[sel], ly[sel])[0][1], fit(lP[sel], lm)[0][1]))

log("\n== 3. mirror symmetry theta4 <-> 1 - theta4 (conjugate primes): nearest pairs ==")
pairs = []
for i, r in enumerate(recs):
    t = r["theta4"]
    if t > 0.5: continue
    j = int(np.argmin(np.abs(T4 - (1 - t)))); rj = recs[j]
    if abs(T4[j] - (1 - t)) < 0.01:
        pairs.append((r["q"], t, r["ncls"], float(MODEL[i]), rj["q"], T4[j], rj["ncls"], float(MODEL[j])))
        log("  q=%-4d theta4 %.4f obs %4d model %6.1f   <->   q=%-4d theta4 %.4f obs %4d model %6.1f" % pairs[-1])
out["mirror_pairs"] = pairs

log("\n== 4. spurious multiples in the h/n tongues: observed vs model at 2n, 3n ==")
sp = []
for i, r in enumerate(recs):
    t = r["theta4"]
    for nn in (1, 2, 3, 4):
        if abs(nn * t - round(nn * t)) < 0.01 * nn and nn * t > 0.5 or (nn == 1 and min(t, 1 - t) < 0.06):
            obs = Counter(c["eq"] for c in r["classes"]); _, td = model_terms(t, r["kappa"], window="disc")
            sp.append(dict(q=r["q"], n=nn, obs=[obs.get(nn, 0), obs.get(2 * nn, 0), obs.get(3 * nn, 0)], model=[float(td[nn][0]), float(td[2 * nn][0]), float(td[3 * nn][0])]))
            log("  q=%-4d tongue n=%d: e=n %d/%.0f  e=2n %d/%.0f  e=3n %d/%.0f" % (r["q"], nn, obs.get(nn, 0), td[nn][0], obs.get(2 * nn, 0), td[2 * nn][0], obs.get(3 * nn, 0), td[3 * nn][0]))
            break
out["spurious_multiples"] = sp
json.dump(out, open(os.path.join(HERE, "resonance_followup.json"), "w"), indent=1, default=float); log("wrote resonance_followup.json")
