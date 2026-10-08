"""Verifier for the 'baker-hex' probe (steiner_hex.py / steiner_hex_runs.py): recompute the
two-logarithm constants and the per-e Baker ball from scratch, independently of the probe's code.

  1. LMN95 Cor.2 constant regime: 24.34*21^2 = 10733.94; Laurent 2008 Cor.2: 17.9*30^2 = 16110;
     regime boundary b' < e^20.86 = 1.15e9; log10 of exp(10733.94 log N(p) log N(mu)) for the six pairs.
  2. Crossover b' beyond which Laurent 2008 Cor.2 beats LMN95 Cor.2 (D = 1): log b' = 25.59, b' = 1.3e11.
  3. Rigor: the probe's ball uses the first-order kick bound Lambda <= 2 e delta; the rigorous bound is
     Lambda <= -2 e log(1 - delta).  Compare the two balls (mpmath, 50 digits): identical to 50 digits.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/steiner_hex_verify.py
"""
import math
import mpmath as mp
mp.mp.dps = 50
PAIRS = [(7, 9, 117, 132), (7, 13, 9, 12), (13, 16, 248, 268), (19, 25, 225, 246), (31, 37, 114, 120), (31, 49, 45, 51)]
print("1. constants: 24.34*21^2 = %.2f ; 17.9*30^2 = %.0f ; e^20.86 = %.3e" % (24.34 * 21 ** 2, 17.9 * 30 ** 2, math.exp(20.86)))
for Np, Nmu, e, k in PAIRS:
    C = 24.34 * 21 ** 2 * math.log(Np) * math.log(Nmu)
    bp = k / math.log(Nmu) + e / math.log(Np)
    print("   N(p)=%2d N(mu)=%2d e=%3d k=%3d  b'=%.1f (log b'+0.14 = %.2f < 21)  log10 exp(C) = %.0f  Laurent08 const-regime: %.0f"
          % (Np, Nmu, e, k, bp, math.log(bp) + 0.14, C / math.log(10), 17.9 * 900 * math.log(Np) * math.log(Nmu) / math.log(10)))
x = math.sqrt(16110 / 24.34) - 0.14
print("2. Laurent 2008 Cor.2 beats LMN95 Cor.2 once log b' > %.3f, i.e. b' > %.3e (e ~ %.2e for p7)" % (x, math.exp(x), math.exp(x) * math.log(7) / 2))
print("3. first-order vs rigorous kick bound in the Baker ball:")
SQ3 = mp.sqrt(3)
for Np, Nmu, e, k in PAIRS:
    bp = k / mp.log(Nmu) + e / mp.log(Np)
    lb = -mp.mpf("24.34") * max(mp.log(bp) + mp.mpf("0.14"), 21, mp.mpf("0.5")) ** 2 * mp.log(Np) * mp.log(Nmu)
    Lmin = mp.e ** lb
    B1 = 2 * e * mp.sqrt(Np) / (SQ3 * mp.sqrt(Nmu)) / Lmin                 # sqrt(minN) <= B1 from Lambda <= 2 e delta
    d_crit = -mp.expm1(-Lmin / (2 * e))                                    # -2e log(1-delta) < Lmin  <=>  delta < d_crit
    B_rig = mp.sqrt(Np) / (SQ3 * mp.sqrt(Nmu) * d_crit)
    Lam = abs(e * mp.log(Nmu) - k * mp.log(Np))
    print("   N(p)=%2d N(mu)=%2d: log10 B_first = %.3f  log10 B_rig = %.3f  B_rig/B_first - 1 = %s ; actual log10 Lambda = %.2f (slack 10^%.0f)"
          % (Np, Nmu, mp.log10(B1), mp.log10(B_rig), mp.nstr(B_rig / B1 - 1, 3), mp.log10(Lam), (mp.log(Lam) - lb) / mp.log(10)))
