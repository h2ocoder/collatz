"""S17. Primes as closed orbits: Deninger's flow, and where the +1 sits in his ring.

The author sent C. Deninger, "Primes, knots and periodic orbits" (arXiv:2301.11643, 2023).
The paper pictures each prime p as a closed orbit of a flow, of length log p, and builds a
first space on which a whole number becomes a function.  That construction respects
multiplication.  Its author writes that it "does not know enough about the addition".
A Collatz step is two multiplications (by 3 and by 1/2) and one addition (of 1), so this
script works out, exactly, what each looks like in the paper's own ring.  The paper does
not mention Collatz; the comparison is ours.

The ring.  W_rat(Z): rational power series f(t) with f(0) = 1.  The SUM of two elements is
the product of the series.  A number a has two faces in it:
    the atom   [a] = 1 - a t      ([ab] = [a][b], but [a + b] is not [a] + [b]), and
    the count  (1 - t)^a          (a ones added up: the ordinary copy of Z in the ring).
Every element has shadows w_1, w_2, w_3, ... (its "ghost components"), the coefficients of
-t f'(t) / f(t).  Sums of elements add the shadows and products multiply them, term by term
(Known: Witt vectors; Almkvist 1974 for the rational ones).  The product of two elements is
computed here from that rule.

A  The two faces.  [a] has shadows a, a^2, a^3, ...  and the count has shadows a, a, a, ...
   They are the same element only for a = 0 and a = 1; otherwise the second shadows differ.

B  Where the atoms fail to add.  As series, (1 - a t)(1 - b t) = (1 - (a + b) t) + a b t^2.
   For a, b in {0, 1} the leftover a b is the binary carry.  For the pieces 3n and 1 of a
   Collatz step the leftover is 3n t^2, and for 3x - 1 it is -3n t^2, which is the leftover
   of 3x + 1 at -n.  Three cautions, all checked below.  (i) The leftover of a step is not
   the binary carry of 3n + 1.  (ii) Subtracting coefficients is not an operation of the
   ring; inside the ring the gap between [3n] + [1] and [3n + 1] has shadows
   (3n)^k + 1 - (3n + 1)^k, all non-zero from the second on.  (iii) The same leftover is
   there for polynomials over F_2, where addition has no carries and the twin problem is
   easy (S3).  So the leftover does not locate the difficulty.

C  The powers.  Seen through its atom, a number is the list of its powers.  A halving
   multiplies the k-th power by 2^-k: each power keeps to itself.  The odd step makes the
   new k-th power from the old k-th power and all the lower ones, with binomial
   coefficients.  For 3x - 1 the matrix is the same after the change of sign
   n^k -> (-1)^k n^k.  Its first two rows are the 2 x 2 block of the tensor note's chain.

D  The loops of 2 and 3.  In the paper the loop of p has length log p.  For a cycle with e
   halvings and s odd steps, 2^e / 3^s is exactly the product of (1 + b/(3n)) over the odd
   members n of the cycle (b = +1 or -1; the cycle 0 is left out).  So e log 2 and s log 3
   differ by exactly what the +1s add.  (Known: this is the product form of the cycle
   equation; S2 calls its left-hand side the product formula for 3^s / 2^e, "bookkeeping, not
   a constraint".)

E  The relation for a + b = 1.  The paper takes the absence of the Steinberg relations (a pair
   that adds up to 1 counts for nothing) as "an indication" that addition is not encoded enough.
   An odd Collatz step is such a pair, -3n and 3n + 1.  The tame symbol of ANY pair of fractions
   that adds up to 1 is 1 at every odd prime (Known: a textbook lemma), so this part is a check
   of the code and of the reason, which for a step is that each member is 1 modulo every prime
   of the other.  The same for 3x - 1 and 5x + 1.  A control pair that adds up to 2 gives
   symbols that are not 1.  So the relation puts no condition on a step.

F  A flow with a 2-adic direction.  On the 2-adic integers each of the three maps has exactly
   one number that follows each repeating pattern of even and odd steps, 2^e numbers for
   patterns of length e (Known: the maps are conjugate to a shift).  The script builds every
   one for e up to 12 and counts the whole numbers among them.  The count 2^e is the same for
   all three maps.  Which of the numbers are whole is a matter of divisibility (the number is
   c / (2^e - 3^s)), and which of the whole ones are positive is a matter of size; the count
   sees neither.

Every statement here is Known mathematics or one line of algebra; the script checks the
lines.  Nothing in it is a step toward the conjecture.

Run:  python scripts/s17_primes_as_closed_orbits.py      (a few seconds)
"""
from __future__ import annotations

import math
import time
from fractions import Fraction
from math import comb

import slib

DEG = 8                     # shadows w_1 .. w_DEG
RANGE = range(-6, 7)        # the numbers a, b tried in parts A and B
ODD = range(1, 200, 2)      # the odd n tried for a Collatz step
POWERS = 6                  # part C keeps 1, n, n^2, ..., n^POWERS


# --------------------------------------------------------------------------- series
def mul(f, g, deg=DEG):
    """Product of two power series given as coefficient lists, to degree deg."""
    out = [Fraction(0)] * (deg + 1)
    for i, a in enumerate(f[:deg + 1]):
        if a:
            for j, b in enumerate(g[:deg + 1 - i]):
                out[i + j] += a * b
    return out


def atom(a, deg=DEG):
    """[a] = 1 - a t."""
    return [Fraction(1), Fraction(-a)] + [Fraction(0)] * (deg - 1)


def count(a, deg=DEG):
    """(1 - t)^a for a whole number a (a negative a gives the inverse series)."""
    factor = [Fraction(1), Fraction(-1)] + [Fraction(0)] * (deg - 1)
    if a < 0:
        factor = [Fraction(1)] * (deg + 1)         # 1 / (1 - t)
    out = atom(0, deg)
    for _ in range(abs(a)):
        out = mul(out, factor, deg)
    return out


def shadows(f, deg=DEG):
    """w_1 .. w_deg with  -t f'(t) / f(t) = w_1 t + w_2 t^2 + ...   (needs f(0) = 1)."""
    assert f[0] == 1
    w = [Fraction(0)] * (deg + 1)
    for k in range(1, deg + 1):
        # -k f_k = w_k + sum_{j < k} w_j f_{k - j}
        w[k] = -k * f[k] - sum(w[j] * f[k - j] for j in range(1, k))
    return w[1:]


def from_shadows(w, deg=DEG):
    """The series with f(0) = 1 and the given shadows: the inverse of `shadows`."""
    w = [Fraction(0)] + list(w)
    f = [Fraction(1)] + [Fraction(0)] * deg
    for k in range(1, deg + 1):
        f[k] = -(w[k] + sum(w[j] * f[k - j] for j in range(1, k))) / k
    return f


def ring_product(f, g):
    """The product of two elements of the ring: the shadows multiply term by term."""
    return from_shadows([x * y for x, y in zip(shadows(f), shadows(g))])


def ring_difference(f, g, deg=DEG):
    """f - g in the ring: the quotient of the two series."""
    inverse = [Fraction(1)] + [Fraction(0)] * deg
    for k in range(1, deg + 1):
        inverse[k] = -sum(g[j] * inverse[k - j] for j in range(1, k + 1))
    return mul(f, inverse, deg)


# --------------------------------------------------------------------------- A
def part_a():
    same = []
    for a in RANGE:
        assert shadows(atom(a)) == [Fraction(a) ** k for k in range(1, DEG + 1)]
        assert shadows(count(a)) == [Fraction(a)] * DEG
        assert from_shadows(shadows(atom(a))) == atom(a)
        if atom(a) == count(a):
            same.append(a)
        else:
            assert shadows(atom(a))[1] != shadows(count(a))[1]      # a^2 against a
    assert same == [0, 1]
    for a in RANGE:
        for b in RANGE:
            assert ring_product(atom(a), atom(b)) == atom(a * b)     # atoms respect products
            assert ring_product(count(a), count(b)) == count(a * b)  # so do counts
            assert mul(count(a), count(b)) == count(a + b)           # counts respect sums
            if a * b != 0:
                assert mul(atom(a), atom(b)) != atom(a + b)          # atoms do not
    return {
        "numbers_tried": [RANGE.start, RANGE.stop - 1],
        "shadows_kept": DEG,
        "atom_has_shadows_a_to_the_k": True,
        "count_has_shadows_a_a_a": True,
        "atom_of_a_product_is_the_product_of_the_atoms": True,
        "count_of_a_sum_or_product_is_the_sum_or_product_of_the_counts": True,
        "atom_of_a_sum_is_the_sum_of_the_atoms_only_if_a_or_b_is_0": True,
        "the_two_faces_are_the_same_element_only_for": same,
        "example_a_2": {"atom": [int(x) for x in atom(2)[:4]], "count": [int(x) for x in count(2)[:4]],
                        "atom_shadows": [int(x) for x in shadows(atom(2))[:4]],
                        "count_shadows": [int(x) for x in shadows(count(2))[:4]]},
        "example_a_minus_1": {"atom_shadows": [int(x) for x in shadows(atom(-1))[:4]],
                              "count_shadows": [int(x) for x in shadows(count(-1))[:4]]},
    }


# --------------------------------------------------------------------------- B
def carries_in_binary_sum(x, y):
    """How many binary places produce a carry when x and y (both >= 0) are added."""
    carry, total = 0, 0
    while x or y or carry:
        carry = ((x & 1) + (y & 1) + carry) >> 1
        total += carry
        x, y = x >> 1, y >> 1
    return total


def clmul(f, g):
    """Product of two polynomials over F_2, each written as the bits of an integer."""
    out = 0
    while g:
        if g & 1:
            out ^= f
        f, g = f << 1, g >> 1
    return out


def mul_f2_series(f, g):
    """Product of two series in t whose coefficients are polynomials over F_2."""
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] ^= clmul(a, b)
    return out


def part_b():
    for a in RANGE:
        for b in RANGE:
            total = mul(atom(a), atom(b))                      # [a] + [b] in the ring
            leftover = [x - y for x, y in zip(total, atom(a + b))]
            assert leftover == [0, 0, a * b] + [0] * (DEG - 2)
            assert shadows(total) == [Fraction(a) ** k + Fraction(b) ** k for k in range(1, DEG + 1)]
    binary = {f"{a}+{b}": a * b for a in (0, 1) for b in (0, 1)}
    assert all(binary[f"{a}+{b}"] == carries_in_binary_sum(a, b) for a in (0, 1) for b in (0, 1))

    steps = {}
    for mult, shift, name in ((3, 1, "3x+1"), (3, -1, "3x-1"), (5, 1, "5x+1")):
        for n in ODD:
            pieces = mul(atom(mult * n), atom(shift))          # [mult n] + [shift]
            number = atom(mult * n + shift)
            assert [x - y for x, y in zip(pieces, number)] == [0, 0, mult * n * shift] + [0] * (DEG - 2)
            gap = shadows(ring_difference(pieces, number))     # the gap inside the ring
            assert gap == [Fraction(mult * n) ** k + Fraction(shift) ** k
                           - Fraction(mult * n + shift) ** k for k in range(1, DEG + 1)]
            assert gap[0] == 0 and all(g != 0 for g in gap[1:])
        steps[name] = {"leftover_as_series": f"{mult * shift}n t^2",
                       "first_shadow_of_the_gap": 0, "second_shadow_of_the_gap": f"{-2 * mult * shift}n"}
    # the mirror: the leftover of 3x - 1 at n is the leftover of 3x + 1 at -n
    for n in ODD:
        minus_at_n = mul(atom(3 * n), atom(-1))[2] - atom(3 * n - 1)[2]
        plus_at_minus_n = mul(atom(3 * -n), atom(1))[2] - atom(3 * -n + 1)[2]
        assert minus_at_n == plus_at_minus_n == -3 * n
    # caution (i): the leftover 3n is not the number of binary carries of 3n + 1
    carries = {n: carries_in_binary_sum(3 * n, 1) for n in (1, 7)}
    assert carries == {1: 2, 7: 1}
    # caution (iii): the same leftover for polynomials over F_2, where sums have no carries
    x_plus_1 = 0b11
    assert clmul(x_plus_1, x_plus_1) == 0b101                   # (x + 1)^2 = x^2 + 1: no carry
    for f in range(1, 400, 2):                                  # f with constant term 1
        a = clmul(x_plus_1, f)                                  # the twin of 3n
        assert a == f ^ (f << 1) and a.bit_length() == f.bit_length() + 1
        assert (a ^ 1) & 1 == 0                                 # (x + 1) f + 1 is divisible by x
        pieces = mul_f2_series([1, a], [1, 1])                  # [a] + [1]; signs do not matter over F_2
        assert pieces == [1, a ^ 1, a] and a != 0               # the atom of a + 1 is [1, a ^ 1, 0]
    gap_21 = shadows(ring_difference(mul(atom(21), atom(1)), atom(22)))
    return {
        "sum_of_atoms_is_atom_of_sum_plus": "a*b*t^2, as series",
        "binary_carry_table": binary,
        "odd_n_tried_up_to": ODD.stop - 1,
        "steps": steps,
        "leftover_of_3x-1_at_n_equals_leftover_of_3x+1_at_minus_n": True,
        "example_n_7": {"pieces_3n_and_1": [int(x) for x in mul(atom(21), atom(1))[:4]],
                        "the_number_22": [int(x) for x in atom(22)[:4]],
                        "gap_inside_the_ring_as_series": [int(x) for x in ring_difference(
                            mul(atom(21), atom(1)), atom(22))[:5]],
                        "shadows_of_that_gap": [int(x) for x in gap_21[:4]]},
        "binary_carries_of_3n_plus_1": {"n=1": carries[1], "n=7": carries[7],
                                        "leftovers": {"n=1": 3, "n=7": 21}},
        "same_leftover_over_F2[x]": True,
    }


# --------------------------------------------------------------------------- C
def step_matrix(bit, mult, shift, size=POWERS):
    """The matrix M with M (1, n, .., n^size) = (1, m, .., m^size), m = n/2 or (mult n + shift)/2."""
    m = [[Fraction(0)] * (size + 1) for _ in range(size + 1)]
    for k in range(size + 1):
        if bit == 0:
            m[k][k] = Fraction(1, 2 ** k)
        else:
            for j in range(k + 1):
                m[k][j] = Fraction(comb(k, j) * mult ** j * shift ** (k - j), 2 ** k)
    return m


def power_by_multiplying(mult, shift, k, size=POWERS):
    """The coefficients of ((mult n + shift)/2)^k as a polynomial in n, by repeated multiplication."""
    poly = [Fraction(1)] + [Fraction(0)] * size
    base = [Fraction(shift, 2), Fraction(mult, 2)]
    for _ in range(k):
        poly = mul(poly, base, size)
    return poly


def apply(m, v):
    return [sum(a * b for a, b in zip(row, v)) for row in m]


def part_c():
    sign = [(-1) ** k for k in range(POWERS + 1)]
    for mult in (3, 5):
        plus, minus = step_matrix(1, mult, 1), step_matrix(1, mult, -1)
        for k in range(POWERS + 1):
            assert plus[k] == power_by_multiplying(mult, 1, k)      # the binomial rows, a second way
            assert minus[k] == power_by_multiplying(mult, -1, k)
        # the mirror is the change of sign n^k -> (-1)^k n^k on both sides
        assert all(minus[k][j] == sign[k] * plus[k][j] * sign[j]
                   for k in range(POWERS + 1) for j in range(POWERS + 1))
        assert all(abs(minus[k][j]) == abs(plus[k][j])
                   for k in range(POWERS + 1) for j in range(POWERS + 1))
    even = step_matrix(0, 3, 1)
    assert all(even[k][j] == 0 for k in range(POWERS + 1) for j in range(POWERS + 1) if k != j)
    odd = step_matrix(1, 3, 1)
    assert all(odd[k][j] != 0 for k in range(POWERS + 1) for j in range(k + 1))
    assert all(odd[k][j] == 0 for k in range(POWERS + 1) for j in range(k + 1, POWERS + 1))
    # the matrices follow real orbits
    checked = 0
    for shift in (1, -1):
        for start in range(1, 400):
            n = Fraction(start)
            vec = [n ** k for k in range(POWERS + 1)]
            for _ in range(12):
                bit = int(n) % 2
                n = n / 2 if bit == 0 else (3 * n + shift) / 2
                vec = apply(step_matrix(bit, 3, shift), vec)
                assert vec == [n ** k for k in range(POWERS + 1)]
                checked += 1
    top = [[str(odd[k][j]) for j in range(2)] for k in range(2)]
    assert top == [["1", "0"], ["1/2", "3/2"]]                  # the chain block of the tensor note
    return {
        "powers_kept": POWERS,
        "halving_is_diagonal": True,
        "odd_step_makes_each_power_from_itself_and_all_the_lower_ones": True,
        "mirror_is_the_sign_change_minus_one_to_the_k": True,
        "same_for_5x+1_against_5x-1": True,
        "orbit_steps_checked": checked,
        "top_left_2x2_of_the_odd_step": top,
        "third_row_of_the_odd_step": [str(x) for x in odd[2][:3]],
    }


# --------------------------------------------------------------------------- D
def cycle_of(start, shift):
    """The cycle through start under n -> n/2, (3n + shift)/2, as (members, e, s)."""
    members, n = [], start
    while True:
        members.append(n)
        n = n // 2 if n % 2 == 0 else (3 * n + shift) // 2
        if n == start:
            break
        assert len(members) < 100
    return members, len(members), sum(1 for m in members if m % 2)


def part_d():
    rows = []
    for shift, starts in ((1, (1, -1, -5, -17)), (-1, (-1, 1, 5, 17))):
        for start in starts:
            members, e, s = cycle_of(start, shift)
            product = Fraction(1)
            for m in members:
                if m % 2:
                    product *= Fraction(3 * m + shift, 3 * m)
            ratio = Fraction(2 ** e, 3 ** s)
            assert product == ratio                              # exact
            lengths = e * math.log(2) - s * math.log(3)
            assert abs(lengths - math.log(product)) < 1e-12
            rows.append({"map": "3x+1" if shift == 1 else "3x-1", "odd_start": start,
                         "members": len(members), "halvings_e": e, "odd_steps_s": s,
                         "2^e/3^s": f"{ratio.numerator}/{ratio.denominator}",
                         "e_log2_minus_s_log3": lengths,
                         "product_of_1_plus_shift_over_3n": float(product)})
    # the mirror: n -> -n carries each cycle of 3x - 1 to one of 3x + 1 with the same e and s
    by_key = {(r["map"], r["odd_start"]): (r["halvings_e"], r["odd_steps_s"]) for r in rows}
    for start in (1, -1, -5, -17):
        assert by_key[("3x+1", start)] == by_key[("3x-1", -start)]
    return {"map": "short map: n/2 and (3n + shift)/2", "loop_of_2_length": math.log(2),
            "loop_of_3_length": math.log(3), "cycles": rows}


# --------------------------------------------------------------------------- E
STEINBERG_LIMIT = 2000


def odd_primes_of(*numbers):
    found = set()
    for n in numbers:
        n, p = abs(n), 3
        while n % 2 == 0:
            n //= 2
        while p * p <= n:
            if n % p == 0:
                found.add(p)
                while n % p == 0:
                    n //= p
            p += 2
        if n > 1:
            found.add(n)
    return sorted(found)


def split(x, p):
    """x = p^v * unit: returns (v, unit)."""
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v, x


def tame_symbol(a, b, p):
    """The tame symbol of the pair of non-zero whole numbers (a, b) at the odd prime p, mod p."""
    va, ua = split(a, p)
    vb, ub = split(b, p)
    sign = -1 if (va * vb) % 2 else 1
    return (sign * pow(ua, vb, p) * pow(pow(ub, va, p), -1, p)) % p


def part_e():
    pairs = {"3x+1": lambda n: (-3 * n, 3 * n + 1),
             "3x-1": lambda n: (3 * n, 1 - 3 * n),
             "5x+1": lambda n: (-5 * n, 5 * n + 1),
             "control_sum_2": lambda n: (-3 * n, 3 * n + 2)}
    rows = {}
    for name, pair in pairs.items():
        symbols = nontrivial = 0
        for n in range(1, STEINBERG_LIMIT, 2):
            a, b = pair(n)
            assert a + b == (2 if name == "control_sum_2" else 1)
            for p in odd_primes_of(a, b):
                symbols += 1
                value = tame_symbol(a, b, p)
                if a + b == 1:
                    assert value == 1, (name, n, p)
                    # the reason, the fact behind S1's remark: the other member is 1 modulo p
                    assert (b % p == 1) if a % p == 0 else (a % p == 1)
                nontrivial += value != 1
        rows[name] = {"symbols_at_odd_primes": symbols, "not_trivial": nontrivial}
    assert STEINBERG_LIMIT == 2000
    assert [rows[k]["symbols_at_odd_primes"] for k in pairs] == [4023, 4020, 4332, 4188]
    assert [rows[k]["not_trivial"] for k in pairs] == [0, 0, 0, 3930]   # the test fails when the sum is 2
    # the symbol itself, on pairs where a prime divides both members (none of the pairs above has one):
    # 5 against 3 at 5 is 1/3 = 2 and swapping inverts it; (6, 6) at 3 is -1; (5, -5) at 5 is 1;
    # (12, 18) at 3 is 4^2 / 2 = 2
    assert tame_symbol(5, 3, 5) == 2 and tame_symbol(3, 5, 5) == 3
    assert tame_symbol(6, 6, 3) == 2 and tame_symbol(5, -5, 5) == 1 and tame_symbol(12, 18, 3) == 2
    assert odd_primes_of(2 * 3 * 1999, 4) == [3, 1999]           # large primes are not dropped
    return {"odd_n_below": STEINBERG_LIMIT, "pairs": rows}


# --------------------------------------------------------------------------- F
LOOP_LENGTHS = range(1, 13)


def loop_of_word(word, mult, shift):
    """The one 2-adic number that repeats the parity pattern `word` under n/2, (mult n + shift)/2."""
    a, b = Fraction(1), Fraction(0)                          # x -> a x + b along the word
    for bit in word:
        a, b = (a * mult / 2, (b * mult + shift) / 2) if bit else (a / 2, b / 2)
    x = b / (1 - a)
    e, s = len(word), sum(word)
    c = b * 2 ** e                                           # the constant of the word
    assert c.denominator == 1 and x == Fraction(c.numerator, 2 ** e - mult ** s)
    assert x.denominator % 2 == 1                            # a 2-adic whole number
    y = x
    for bit in word:                                         # it really follows the pattern
        assert y.numerator % 2 == bit
        y = (y * mult + shift) / 2 if bit else y / 2
    assert y == x
    return x


def part_f():
    table = {}
    for mult, shift, name in ((3, 1, "3x+1"), (3, -1, "3x-1"), (5, 1, "5x+1")):
        rows = {}
        for e in LOOP_LENGTHS:
            loops = {loop_of_word([(w >> i) & 1 for i in range(e)], mult, shift) for w in range(2 ** e)}
            assert len(loops) == 2 ** e                      # one loop for each pattern, all different
            whole = sorted(int(x) for x in loops if x.denominator == 1)
            rows[e] = {"numbers_that_repeat": len(loops), "whole_numbers_among_them": len(whole),
                       "whole_numbers": whole}
        table[name] = rows
    # the mirror: the loops of 3x - 1 are the negatives of the loops of 3x + 1
    for e in LOOP_LENGTHS:
        assert table["3x-1"][e]["whole_numbers"] == sorted(-x for x in table["3x+1"][e]["whole_numbers"])
    assert list(LOOP_LENGTHS) == list(range(1, 13))
    shown = {e: tuple(table[name][e]["whole_numbers_among_them"] for name in ("3x+1", "3x-1", "5x+1"))
             for e in (1, 2, 3, 5, 7, 11, 12)}
    assert shown == {1: (2, 2, 1), 2: (4, 4, 3), 3: (5, 5, 1), 5: (2, 2, 6), 7: (2, 2, 15),
                     11: (13, 13, 1), 12: (7, 7, 3)}             # the rows printed in the note
    assert [tuple(table[m][e]["whole_numbers_among_them"] for m in ("3x+1", "3x-1", "5x+1"))
            for e in LOOP_LENGTHS] == [(2, 2, 1), (4, 4, 3), (5, 5, 1), (4, 4, 3), (2, 2, 6), (7, 7, 3),
                                       (2, 2, 15), (4, 4, 3), (5, 5, 1), (4, 4, 8), (13, 13, 1), (7, 7, 3)]
    assert -17 in table["3x+1"][11]["whole_numbers"] and table["5x+1"][12]["whole_numbers"] == [-2, -1, 0]
    eight = sorted(loop_of_word([(w >> i) & 1 for i in range(3)], 3, 1) for w in range(8))
    assert eight == sorted([Fraction(0), Fraction(-1), Fraction(1, 5), Fraction(2, 5), Fraction(4, 5),
                            Fraction(-5), Fraction(-7), Fraction(-10)])
    positive = {name: sorted({x for e in LOOP_LENGTHS for x in rows[e]["whole_numbers"] if x > 0})
                for name, rows in table.items()}
    assert positive["3x+1"] == [1, 2]
    assert positive["3x-1"] == [1, 5, 7, 10, 17, 25, 34, 37, 41, 55, 61, 68, 82, 91, 136]
    assert positive["5x+1"] == sorted([1, 3, 8, 4, 2, 13, 33, 83, 208, 104, 52, 26, 17, 43, 108, 54, 27, 68, 34])
    return {"pattern_lengths": [LOOP_LENGTHS.start, LOOP_LENGTHS.stop - 1], "maps": table,
            "the_eight_numbers_at_e_3_for_3x+1": [str(x) for x in eight]}


def main():
    t0 = time.time()
    slib.save_json("s17_primes_as_closed_orbits",
                   {"A": part_a(), "B": part_b(), "C": part_c(), "D": part_d(),
                    "E": part_e(), "F": part_f()})
    print(f"total {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
