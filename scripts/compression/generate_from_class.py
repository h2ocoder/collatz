"""How hard is it to GENERATE n from (class, position)?

Terras: with T(n) = n/2 (even), (3n+1)/2 (odd), the parity word v of the first k
steps depends only on n mod 2^k, and n mod 2^k -> v is a BIJECTION {0,1}^k -> {0,1}^k.
With s = #ones(v) and r(v) = sum_{i: v_i=1} 2^i 3^{#ones after i},

    T^k(n) = (3^s n + r(v)) / 2^k      =>      n = -r(v) * 3^{-s}  (mod 2^k)

So the inverse is CLOSED FORM. Generating a member of a class is one sum, one modular
inverse, one product -- no search, no iteration.
"""

import random
import sys
import time

K = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
random.seed(7)


def T_word(n, k):
    """forward: k Terras steps, return the parity word."""
    v, x = [], n
    for _ in range(k):
        b = x & 1
        v.append(b)
        x = (3 * x + 1) >> 1 if b else x >> 1
    return v


def r_of(v):
    """r(v) = sum_{i: v_i=1} 2^i 3^{#ones after i}, computed right-to-left in O(k)."""
    r, p3 = 0, 1
    for i in range(len(v) - 1, -1, -1):
        if v[i]:
            r += (1 << i) * p3
            p3 *= 3
    return r


def residue_from_word(v):
    """closed-form inverse: n = -r(v) * 3^{-s} (mod 2^k)."""
    k = len(v)
    s = sum(v)
    M = 1 << k
    return (-r_of(v) * pow(pow(3, s, M), -1, M)) % M


# ---------------------------------------------------------------- 1. bijection
print("1. Terras bijection: is n mod 2^k -> v injective?")
for k in (8, 12, 14):
    words = {tuple(T_word(n, k)) for n in range(1 << k)}
    print(f"   k={k:>3}: {len(words)} distinct words from {1<<k} residues  "
          f"-> bijection: {len(words) == (1 << k)}")
print("   => every k-bit word occurs exactly once. Parity words are UNIFORM,")
print("      hence INCOMPRESSIBLE: k steps genuinely cost k bits, no less.")

# ---------------------------------------------------------------- 2. generate
print(f"\n2. Generate a member of a class from (word, position), k = {K}")
n0 = random.getrandbits(K) | 1
t0 = time.perf_counter()
v = T_word(n0, K)
t_fwd = time.perf_counter() - t0

t0 = time.perf_counter()
rho = residue_from_word(v)
t_inv = time.perf_counter() - t0

s = sum(v)
q = 1 << K
POS = 12345                       # "position in the class"
n_gen = rho + q * POS
ok_res = (rho == n0 % q)
ok_word = T_word(n_gen, K) == v

print(f"   forward  (n -> word)   : {t_fwd*1000:9.1f} ms   [k sequential steps]")
print(f"   backward (word -> n)   : {t_inv*1000:9.1f} ms   [one sum, one inverse, one product]")
print(f"   speed ratio            : {t_fwd/max(t_inv,1e-9):9.1f}x  in favour of GENERATING")
print(f"   recovered residue correct : {ok_res}")
print(f"   generated member has the requested word : {ok_word}")
print(f"   s = {s} odd steps; class modulus 2^{K}; member at position {POS} has {n_gen.bit_length()} bits")

# ---------------------------------------------------------------- 3. compression
print("\n3. Compression of the orbit")
n = random.getrandbits(256) | 1
k = 200
x, vals = n, [n]
for _ in range(k):
    x = (3 * x + 1) >> 1 if x & 1 else x >> 1
    vals.append(x)
naive = sum(v_.bit_length() for v_ in vals)
print(f"   orbit of {k} steps from a 256-bit n:")
print(f"     values written out          : {naive:>8} bits")
print(f"     parity word alone           : {k:>8} bits   (and this is incompressible)")
print(f"     n itself (regenerates all)  : {n.bit_length():>8} bits")
print(f"   compression factor, values -> n : {naive/n.bit_length():.1f}x")
print("   The orbit VALUES are massively redundant (they are a function of n).")
print("   The parity WORD is not redundant at all -- it is uniform by the bijection.")

# ---------------------------------------------------------------- 4. table attack
print("\n4. The time-memory attack that breaks sequentiality")
P = 12
tab = {}
for r in range(1 << P):
    w = T_word(r, P)
    tab[r] = (sum(w), r_of(w))
n = random.getrandbits(300) | 1
x, steps = n, 0
t0 = time.perf_counter()
while steps < 240:
    s_, r_ = tab[x & ((1 << P) - 1)]
    x = (pow(3, s_) * x + r_) >> P
    steps += P
t_tab = time.perf_counter() - t0
y = n
t0 = time.perf_counter()
for _ in range(240):
    y = (3 * y + 1) >> 1 if y & 1 else y >> 1
t_seq = time.perf_counter() - t0
print(f"   240 steps sequentially : {t_seq*1e6:8.1f} us")
print(f"   240 steps via 2^{P} table: {t_tab*1e6:8.1f} us  ({240//P} lookups)")
print(f"   agree: {x == y}   -> sequential depth divided by p for 2^p memory")
