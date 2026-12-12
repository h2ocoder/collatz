"""hex_terras_check.py -- the hexagonal analogue of Terras's theorem, checked exhaustively.

Terras (1976) / Everett (1977): for 3x+1 the parity vector of the first k steps of n is determined by n mod 2^k
(and the map n mod 2^k -> parity vector is a bijection), so the stopping time is a residue-class property and
no other arithmetic of n (primality, factorisation) can enter except through residues.

Here: Family A rule on Z[w]  (pi | z -> z/pi, else z -> 2z + u, z = u mod 3), mu = 2, rho = 1.  The "decision"
at a step is D if pi | z, else the unit u.  For every residue class mod 3^k (k = 1..5; 3^k = pi^{2k} up to a unit)
we record the number of initial decisions on which ALL points of the class in the window agree, and the minimum
and distribution of that number over classes.  Also the converse: how many distinct decision words of length m
occur, against the number of residue classes mod 3^k, to show the words are a residue-class coding.

Window: |a|, |b| <= 300 (361,200 points).  Output: a table on stdout and hex_terras_check.json.
"""
from __future__ import annotations
import sys, os, json
import numpy as np
sys.path.insert(0, "C:/repos/collatz/scripts/eisenstein_rules")
from explore import make_rule, pi_divides, direction, UNIT_NAME

OUT = os.path.dirname(os.path.abspath(__file__))
R = 300; L = 40
step = make_rule((2, 0), (1, 0))

def word(z, L):
    w = []
    for _ in range(L):
        if pi_divides(z): w.append("D")
        else: w.append(UNIT_NAME[direction(z)])
        z = step(z)
    return tuple(w)

words = {}
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        if (a, b) != (0, 0): words[(a, b)] = word((a, b), L)

res = {}
print("Family A, mu=2, rho=1, window |a|,|b| <= %d, decision words of length %d" % (R, L))
print("%6s %8s %22s %10s %10s %10s   %s" % ("mod", "classes", "classes seen", "min agree", "median", "max", "distinct words of length (min agree)"))
for k in range(1, 6):
    m = 3 ** k
    cls = {}
    for z, w in words.items():
        cls.setdefault((z[0] % m, z[1] % m), []).append(w)
    agree = []
    for key, ws in cls.items():
        n = 0
        while n < L and all(w[n] == ws[0][n] for w in ws): n += 1
        agree.append(n)
    agree = np.array(agree); mn = int(agree.min())
    distinct = len({w[:mn] for w in words.values()})
    res["mod_3^%d" % k] = dict(modulus=m, n_classes=m * m, classes_seen=len(cls), min_agree=mn, median_agree=float(np.median(agree)), max_agree=int(agree.max()),
                               distinct_words_len_min_agree=distinct, agree_hist={int(v): int(c) for v, c in zip(*np.unique(agree, return_counts=True))})
    print("%6d %8d %22d %10d %10.1f %10d   %d" % (m, m * m, len(cls), mn, np.median(agree), agree.max(), distinct))
# how far does the residue class determine the orbit?  3^k = pi^{2k}: the worst class is 0 mod pi^{2k-1}, whose 2k-1 forced
# divisions exhaust the known digits, so the sharp statement is  min agree = 2k - 1  (and max = 3k: coprime classes gain the
# forced pi^2 division after each expansion)
print("\nmin agreement == 2k - 1 for every k:", all(res["mod_3^%d" % k]["min_agree"] == 2 * k - 1 for k in range(1, 6)),
      "; max agreement == 3k for every k:", all(res["mod_3^%d" % k]["max_agree"] == 3 * k for k in range(1, 6)))
json.dump(res, open(os.path.join(OUT, "hex_terras_check.json"), "w"), indent=1)
print("wrote", os.path.join(OUT, "hex_terras_check.json"))
