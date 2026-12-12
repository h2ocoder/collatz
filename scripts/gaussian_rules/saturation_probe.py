"""Saturation ceilings of the Z[i] resonance count, probed directly: among split primes 900 < q <= 20000, take
the two closest to theta4 = 1/2, 1/3, 2/3, 1/4 and to 0 / 1 (the n = 1 tongue, which the exclusion ladder keeps
at theta4 >= 0.9003/sqrt q and 1 - theta4 >= 1.2732/sqrt q), sweep R = 60 (maxlen 60000), and compare the
per-period counts with the tongue model (disc / square window + exclusion) and the ceilings
   disc  pi^2 R^2/(24 kappa^2 n^2),  square  pi R^2/(6 kappa^2 n^2),  pool cap (2R+1)^2/(4n).
(hex: p181 at theta6 = 0.4974 gave 1406 vs the formula 1777; p619/p409 at 1/3, 2/3 gave 979/916 vs 790.)
Writes saturation_probe.json / .log.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/gaussian_rules/saturation_probe.py
"""
import os, sys, json, math, time
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gauss
from gauss import conj, Prime, Modulus, make_rule, sweep_cycles, quotient_data, rotation_theta, ORD, UNIT_NAME
from gauss_prime_angles import load_angles
from resonance_analyse import model_terms, model_count, R, NWIN, KAPPA0  # noqa (re-runs the analysis; deterministic)

LOG = os.path.join(HERE, "saturation_probe.log"); _f = open(LOG, "w", encoding="utf-8")
def log(s=""): print(s, flush=True); _f.write(s + "\n"); _f.flush()

P, T, A, B = load_angles(4000000); sel = (P > 900) & (P <= 20000); P, T, A, B = P[sel], T[sel], A[sel], B[sel]
targets = [("1/2", 0.5, 2), ("1/3", 1 / 3, 3), ("2/3", 2 / 3, 3), ("1/4", 0.25, 4), ("0", 0.0, 1), ("1", 1.0, 1)]
out = []
for name, t0, nn in targets:
    idx = sorted(range(len(P)), key=lambda i: abs(T[i] - t0))[:2]
    for i in idx:
        q, rep = int(P[i]), (int(A[i]), int(B[i])); p = Prime("p%d" % q, rep); M = Modulus(p.name, [p]); mu = conj(rep); step = make_rule(M, mu)
        theta, theta4 = rotation_theta(mu, rep); kappa = gauss.kappa_rms(rep) if q < 3000 else KAPPA0
        t1 = time.time(); cyc, dv = sweep_cycles(M, mu, R=R, maxlen=60000); dt = time.time() - t1
        seen = set(); per = Counter(); hol = Counter(); ok = 0
        for c in cyc:
            if c["cls"] in seen: continue
            seen.add(c["cls"]); eq, h = quotient_data(c["cyc"], step, M.coprime); per[eq] += 1; hol[UNIT_NAME[h]] += 1; ok += (c["e"] == eq * ORD[h])
        md = model_count(theta4, kappa, window="disc")[0]; ms = model_count(theta4, kappa, window="square")[0]
        _, td = model_terms(theta4, kappa, window="disc"); _, ts = model_terms(theta4, kappa, window="square")
        ceil = dict(disc=math.pi ** 2 * R * R / (24 * kappa ** 2 * nn * nn), square=math.pi * R * R / (6 * kappa ** 2 * nn * nn), pool=NWIN / (4 * nn))
        used = sum(4 * e * c for e, c in per.items()) / NWIN
        rec = dict(target=name, n=nn, q=q, rep=rep, theta4=theta4, eps=abs(theta4 - t0), ncls=len(seen), div=dv, q1=[ok, len(seen)], periods=dict(sorted(per.items())), hol=dict(hol),
                   model_disc=float(md), model_square=float(ms), term_n=[per.get(nn, 0), float(td[nn][0]), float(ts[nn][0])], ceilings=ceil, window_fraction_used=used, kappa=kappa, t=dt)
        out.append(rec)
        log("%-4s q=%-6d p=%-10s theta4 %.5f (eps %.5f) classes %5d (div %.0e, Q1 %d/%d)  period n=%d: obs %5d / model disc %6.1f square %6.1f ; totals model %6.1f / %6.1f ; ceilings disc %6.0f square %6.0f pool %6.0f ; window used %.0f%% ; periods %s ; hol %s  [%.1fs]"
            % (name, q, gauss.fmt(rep), theta4, rec["eps"], len(seen), dv, ok, len(seen), nn, per.get(nn, 0), td[nn][0], ts[nn][0], md, ms, ceil["disc"], ceil["square"], ceil["pool"], 100 * used,
               dict(list(sorted(per.items()))[:8]), dict(hol), dt))
json.dump(out, open(os.path.join(HERE, "saturation_probe.json"), "w"), indent=1, default=float); log("wrote saturation_probe.json")
