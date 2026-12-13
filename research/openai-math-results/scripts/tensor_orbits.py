"""Orbits as tensors, and what OpenAI's family 382 (arithmetic tensor geometry) says about them.

Three maps are compared throughout, each written T_{a,b}(n) = n/2 for even n and (a n + b)/2 for
odd n, on all of Z:

    3x + 1  (a, b) = (3, 1)      the Terras map of this repo
    3x - 1  (a, b) = (3, -1)     the mirror: it is 3x + 1 seen through n -> -n
    5x + 1  (a, b) = (5, 1)      the cousin

Claims under test

  T1  (Known: Terras 1976 for 3x + 1; the same induction for odd a, b.)  The first k parities of
      the orbit of n depend only on n mod 2^k, and n mod 2^k -> parity word is a bijection onto
      {0,1}^k.  So the "itinerary tensor"

          E_k = sum over residues r mod 2^k of  e_r (x) e_{v_1(r)} (x) ... (x) e_{v_k(r)}

      is, after relabelling the residues, the product of k independent one-bit wires, for all
      three maps alike.  Checked: bijection and dependence on the residue alone (negative
      numbers included) for k <= K_BIJ, and the ranks of E_k across every cut of the form
      {r, v_1..v_j} | {v_{j+1}..v_k} for k = K_RANK.

  T2  (Known: the ax + b form.)  One step is a 2x2 matrix acting on the column (n, 1):

          A_0 = [[1/2, 0], [0, 1]]      A_1 = [[a/2, b/2], [0, 1]]

      and k steps along the parity word v are the product M_v = A_{v_k} ... A_{v_1}, with
      M_v = [[a^s / 2^k, c_v / 2^k], [0, 1]] and c_v an integer.  This is a chain of the kind
      called a matrix product in the tensor literature, with entries in 2^{-k} Z.

  T3  (Proved here, two lines; verified.)  With D = diag(-1, 1), the chain of 3x - 1 is the chain
      of 3x + 1 conjugated by D:  A_i(3, -1) = D A_i(3, 1) D, hence M_v(3, -1) = D M_v(3, 1) D
      for every word v.  D is a change of sign of one coordinate, so every quantity that does
      not change under an invertible linear map at a site (ranks, the costs of the OpenAI
      papers), every denominator and every absolute value is the same for the two chains.

  T4  (Verified; the cycles themselves are Known.)  The fixed point of M_v is
      x_v = c_v / (2^k - a^s).  The word closes up into a cycle of integers exactly when x_v is
      an integer whose parity word is v.  For 3x + 1 the words up to length K_CYC give the
      cycles through 0, 1, -1, -5 and -17; for 3x - 1 the same words give 0, -1, 1, 5 and 17.
      The words are the same.  Only the sign of the fixed vector differs.

  T5  (Verified.)  What a sharp exponent for log 2 / log 3 would give.  A positive cycle with k
      steps, s odd steps and all elements >= m has 0 < k log 2 - s log 3 <= s / (3 m)
      (`cycle_log_gap_pos`, `cycle_log_gap_le` in lean/CollatzHopf/Collatz/Rhin.lean), so k/s
      lies in the interval (log2 3, log2 3 + 1 / (3 m ln 2)].  The smallest denominator of a
      fraction in that interval is a lower bound for s (the method of Eliahou 1993, with
      log(1 + x) <= x).  It is computed exactly for m = 2^j, and compared with what a bound
      |log 2 / log 3 - s/k| >= k^(-w) gives in closed form.  Along the convergents the measured
      exponent w = -log|log 2 / log 3 - s/k| / log k is tabulated.

  T6  (Verified; found by the independent reviewer of the first draft.)  Give every binary digit
      of the residue its own slot: B_k has 2k slots of size 2, the digits r_0..r_{k-1} and the
      parities v_1..v_k.  Now n -> -n is not a change at one slot (it flips every digit and adds
      1, and the carry crosses slots), and the ranks of B_k across cuts differ between the three
      maps.  All 2^(2k-1) - 1 cuts are computed for k <= K_BITS.
      (Proved on paper; for b = 1 the argument is the reviewer's.)  The tensor of 3x - 1 is the
      tensor of 3x + 1 with r replaced by -r, and -r is "flip every digit, then add 1".  The
      flip is a change at each slot.  Split the digits into maximal runs lying on one side of
      the cut, and let b be the number of places where two neighbouring digits are on different
      sides.  Adding 1 is the sum of b + 1 terms, one for each run in which the carry stops
      (it passes through the runs below, each of which must be all ones, and leaves the runs
      above alone), and each term is a product of maps acting inside single runs.  So each of
      the two ranks is at most b + 1 times the other, on every cut and for every k: equal when
      all digits are on one side, within a factor 2 when the cut has the digits r_0..r_{i-1}
      on one side and the other digits on the other.

  T7  (Verified, and one bound proved.)  One family of cuts of B_{j+q} at larger sizes: the first
      j digits and first j parities against the next q digits and next q parities.  Since
      T^j(r + 2^j x) = T^j(r) + a^s x, the row of r is the permutation x -> c + m x mod 2^q with
      m = a^s and c = T^j(r), and the rank is the dimension of the span of those permutation
      matrices over the pairs (m, c) that occur.  Checked against the brute-force flattening for
      j + q <= 7 in the tests.
      The mirror pair differs by at most 1 on this family: for r != 0 the pair of 3x - 1 at r is
      (m, m - c) where (m, c) is the pair of 3x + 1 at 2^j - r, and x -> (m - c) + m x is
      x -> c + m x composed with y -> -y on one side and x -> -1 - x on the other, one fixed
      relabelling.  That relabelling carries the identity (the pair (1, 0) of r = 0) to the
      shift x -> x + 1.  So with A the pairs of 3x + 1 over r != 0, the rank of 3x + 1 is
      dim span(A + identity) and the rank of 3x - 1 is dim span(A + shift).  `mirror_identities`
      checks both statements at every size.

  T8  (Known.)  For b > 0 the blocks have no negative entry, so a positive fixed point forces the
      other eigenvalue a^s / 2^k to be at most 1 (Perron-Frobenius theory), which is
      `pos_cycle_sharp` in the Lean library.  From the formula c_v / (2^k - a^s) with c_v > 0, a
      positive fixed point exists exactly when a^s < 2^k (and s > 0).  For 3x - 1, c_v < 0 and
      the positive fixed points are the words with 3^s > 2^k (`neg_cycle_flat` through n -> -n).

The numbers go to results/tensor_orbits.json.  Nothing here reads the OpenAI files.
"""

from __future__ import annotations

import argparse
import functools
import itertools
import json
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE.parent / "results"

MAPS = {"3x+1": (3, 1), "3x-1": (3, -1), "5x+1": (5, 1)}
K_BIJ = 14
K_RANK = 8
K_CYC = 16
K_BITS = 5
CAUSAL_Q = (1, 2, 3, 4, 5, 6)
CAUSAL_J = tuple(range(1, 23))
VERIFIED_EXPONENTS = (16, 20, 40, 60, 68, 71)


# ---------------------------------------------------------------------------------------------
# the maps
# ---------------------------------------------------------------------------------------------

def step(n: int, a: int, b: int) -> int:
    """T_{a,b} on Z."""
    return n // 2 if n % 2 == 0 else (a * n + b) // 2


def parity_word(n: int, k: int, a: int, b: int) -> tuple[int, ...]:
    """The first k parities of the orbit of n."""
    word = []
    for _ in range(k):
        word.append(n % 2)
        n = step(n, a, b)
    return tuple(word)


# ---------------------------------------------------------------------------------------------
# T1: the itinerary tensor
# ---------------------------------------------------------------------------------------------

def itinerary_is_bijection(k: int, a: int, b: int) -> bool:
    """Is r mod 2^k -> parity word a bijection onto {0,1}^k?"""
    words = {parity_word(r, k, a, b) for r in range(2 ** k)}
    return len(words) == 2 ** k


def itinerary_depends_only_on_residue(k: int, a: int, b: int, lifts: int = 3) -> bool:
    """Do r, r + 2^k, r - 2^k, ... all have the same first k parities?"""
    for r in range(2 ** k):
        w = parity_word(r, k, a, b)
        for t in range(1, lifts + 1):
            if parity_word(r + t * 2 ** k, k, a, b) != w:
                return False
            if parity_word(r - t * 2 ** k, k, a, b) != w:
                return False
    return True


def itinerary_cut_ranks(k: int, a: int, b: int) -> list[int]:
    """Ranks of E_k across the cuts {r, v_1..v_j} | {v_{j+1}..v_k}, j = 0..k.

    Row index (r, v_1..v_j), column index (v_{j+1}..v_k); the entry is 1 when the parity word of
    r is v.  Rows whose (v_1..v_j) disagrees with r are zero and are left out.
    """
    words = [parity_word(r, k, a, b) for r in range(2 ** k)]
    ranks = []
    for j in range(k + 1):
        cols = 2 ** (k - j)
        mat = np.zeros((2 ** k, cols), dtype=np.int8)
        for r, w in enumerate(words):
            col = 0
            for bit in w[j:]:
                col = 2 * col + bit
            mat[r, col] = 1
        ranks.append(int(np.linalg.matrix_rank(mat.astype(float))))
    return ranks


# ---------------------------------------------------------------------------------------------
# T2-T4: the chain of 2x2 matrices
# ---------------------------------------------------------------------------------------------

Matrix = tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]


def letter(bit: int, a: int, b: int) -> Matrix:
    """A_0 or A_1 for the map (a, b)."""
    if bit == 0:
        return ((Fraction(1, 2), Fraction(0)), (Fraction(0), Fraction(1)))
    return ((Fraction(a, 2), Fraction(b, 2)), (Fraction(0), Fraction(1)))


def mul(x: Matrix, y: Matrix) -> Matrix:
    return (
        (x[0][0] * y[0][0] + x[0][1] * y[1][0], x[0][0] * y[0][1] + x[0][1] * y[1][1]),
        (x[1][0] * y[0][0] + x[1][1] * y[1][0], x[1][0] * y[0][1] + x[1][1] * y[1][1]),
    )


IDENTITY: Matrix = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))
FLIP: Matrix = ((Fraction(-1), Fraction(0)), (Fraction(0), Fraction(1)))


def chain(word: tuple[int, ...], a: int, b: int) -> Matrix:
    """M_v = A_{v_k} ... A_{v_1}: the first letter acts first."""
    m = IDENTITY
    for bit in word:
        m = mul(letter(bit, a, b), m)
    return m


def chain_reproduces_orbit(k: int, a: int, b: int, span: int) -> bool:
    """M_v (n, 1) = (T^k n, 1) for the parity word v of n, for |n| <= span."""
    for n in range(-span, span + 1):
        word = parity_word(n, k, a, b)
        m = chain(word, a, b)
        x = n
        for _ in range(k):
            x = step(x, a, b)
        if m[0][0] * n + m[0][1] != x or m[1] != (Fraction(0), Fraction(1)):
            return False
    return True


def chain_shape_ok(word: tuple[int, ...], a: int, b: int) -> bool:
    """M_v = [[a^s / 2^k, c / 2^k], [0, 1]] with c an integer."""
    k, s = len(word), sum(word)
    m = chain(word, a, b)
    return (
        m[0][0] == Fraction(a ** s, 2 ** k)
        and (m[0][1] * 2 ** k).denominator == 1
        and m[1] == (Fraction(0), Fraction(1))
    )


def mirror_gauge_holds(max_len: int) -> tuple[bool, int]:
    """M_v(3, -1) = D M_v(3, 1) D for every word of length <= max_len.  Returns (ok, count)."""
    count = 0
    for k in range(1, max_len + 1):
        for word in itertools.product((0, 1), repeat=k):
            plus = chain(word, 3, 1)
            minus = chain(word, 3, -1)
            if minus != mul(FLIP, mul(plus, FLIP)):
                return False, count
            count += 1
    return True, count


def integer_cycles(max_len: int, a: int, b: int) -> dict[int, dict]:
    """Integer cycles found among the fixed points of the chains of words of length <= max_len.

    Depth-first over words, carrying (a^s, c) with M_v = [[a^s/2^k, c/2^k], [0, 1]].  The fixed
    point is x = c / (2^k - a^s).  Keyed by the smallest absolute value on the cycle (with its
    sign), value: the primitive length k, the odd steps s and the cycle.
    """
    found: dict[int, dict] = {}

    def visit(k: int, power: int, c: int) -> None:
        if k > 0:
            denom = 2 ** k - power
            if denom != 0 and c % denom == 0:
                x = c // denom
                orbit = [x]
                for _ in range(k - 1):
                    orbit.append(step(orbit[-1], a, b))
                if step(orbit[-1], a, b) == x:
                    # the word of x is the word we walked exactly when the fixed point is x
                    period = next(j for j in range(1, k + 1)
                                  if orbit[j % k] == x and k % j == 0
                                  and all(orbit[i] == orbit[i % j] for i in range(k)))
                    cyc = orbit[:period]
                    key = min(cyc, key=lambda t: (abs(t), t))
                    if key not in found:
                        start = cyc.index(key)
                        cyc = cyc[start:] + cyc[:start]
                        found[key] = {
                            "steps": period,
                            "odd_steps": sum(t % 2 for t in cyc),
                            "cycle": cyc,
                        }
        if k == max_len:
            return
        # append a 0: M -> A_0 M, so (power, c) -> (power, c) over 2^(k+1)
        visit(k + 1, power, c)
        # append a 1: M -> A_1 M, so a^s -> a^(s+1) and c -> a c + b 2^k
        visit(k + 1, power * a, a * c + b * 2 ** k)

    visit(0, 1, 0)
    return found


# ---------------------------------------------------------------------------------------------
# T6-T7: one slot per binary digit
# ---------------------------------------------------------------------------------------------

def bit_slot_tensor(k: int, a: int, b: int) -> np.ndarray:
    """B_k: axes r_0..r_{k-1} (binary digits of the residue, lowest first), then v_1..v_k."""
    t = np.zeros((2,) * (2 * k), dtype=np.int8)
    for r in range(2 ** k):
        digits = tuple((r >> i) & 1 for i in range(k))
        t[digits + parity_word(r, k, a, b)] = 1
    return t


def flattening_rank(t: np.ndarray, left: tuple[int, ...]) -> int:
    """Rank of t across the cut left | rest."""
    right = tuple(i for i in range(t.ndim) if i not in left)
    mat = np.transpose(t, left + right).reshape(2 ** len(left), 2 ** len(right))
    return int(np.linalg.matrix_rank(mat.astype(float)))


def all_cut_ranks(t: np.ndarray) -> dict[tuple[int, ...], int]:
    """Rank across every cut, each cut listed once by the side that contains axis 0."""
    n = t.ndim
    out = {}
    for size in range(1, n):
        for rest in itertools.combinations(range(1, n), size - 1):
            left = (0,) + rest
            out[left] = flattening_rank(t, left)
    return out


def low_digit_cut(left: tuple[int, ...], k: int) -> bool:
    """Does the side `left` (which contains r_0) hold exactly the digits r_0..r_{i-1}?"""
    digits = [axis for axis in left if axis < k]
    return digits == list(range(len(digits)))


def digit_separations(left: tuple[int, ...], k: int) -> int:
    """The number of places where the cut puts two neighbouring digits on different sides."""
    side = [axis in left for axis in range(k)]
    return sum(side[i] != side[i + 1] for i in range(k - 1))


@functools.lru_cache(maxsize=3)
def causal_states(j: int, a: int, b: int) -> tuple[np.ndarray, np.ndarray]:
    """(odd steps among the first j, T^j(r)) for r = 0 .. 2^j - 1.  Fits in int64 for j <= 22."""
    assert max(a, 3) ** j < 2 ** 60
    x = np.arange(2 ** j, dtype=np.int64)
    s = np.zeros(2 ** j, dtype=np.int64)
    for _ in range(j):
        odd = x & 1
        s += odd
        x = np.where(odd == 1, a * x + b, x) >> 1
    return s, x


def causal_pairs(j: int, q: int, a: int, b: int,
                 skip_zero: bool = False) -> list[tuple[int, int]]:
    """The pairs (a^s mod 2^q, T^j(r) mod 2^q) over the residues r mod 2^j (r != 0 if asked)."""
    s, x = causal_states(j, a, b)
    mod = 2 ** q
    powers = np.array([pow(a, i, mod) for i in range(j + 1)], dtype=np.int64)
    code = powers[s] * mod + x % mod
    if skip_zero:
        code = code[1:]
    return [(int(c) // mod, int(c) % mod) for c in np.unique(code)]


def span_dimension(pairs: list[tuple[int, int]], q: int) -> int:
    """Dimension of the span of the permutation matrices x -> c + m x mod 2^q."""
    if not pairs:
        return 0
    xs = np.arange(2 ** q)
    perms = np.array([(c + m * xs) % 2 ** q for m, c in pairs])
    gram = (perms[:, None, :] == perms[None, :, :]).sum(axis=2)
    # the entries are whole numbers; singular values counted as zero are below 1e-11 and
    # those counted as non-zero are above 1 at every size computed here
    return int(np.linalg.matrix_rank(gram.astype(float), tol=1e-6))


def causal_cut_rank(j: int, q: int, a: int, b: int) -> tuple[int, int]:
    """(number of distinct pairs, rank) across {r_0..r_{j-1}, v_1..v_j} | the other 2q slots."""
    pairs = causal_pairs(j, q, a, b)
    return len(pairs), span_dimension(pairs, q)


def mirror_identities(j: int, q: int) -> dict:
    """The two statements behind "the mirror pair differs by at most 1", at one size."""
    mod = 2 ** q
    core = causal_pairs(j, q, 3, 1, skip_zero=True)
    reflected = sorted({(m, (m - c) % mod) for m, c in core})
    return {
        "pairs_reflect": reflected == causal_pairs(j, q, 3, -1, skip_zero=True),
        "core": span_dimension(core, q),
        "with_identity": span_dimension(sorted(set(core) | {(1, 0)}), q),
        "with_shift": span_dimension(sorted(set(core) | {(1, 1 % mod)}), q),
    }


def multiplicative_order(a: int, q: int) -> int:
    """The first j >= 1 with a^j = 1 mod 2^q."""
    j, x = 1, a % 2 ** q
    while x != 1 % 2 ** q:
        x = x * a % 2 ** q
        j += 1
    return j


# ---------------------------------------------------------------------------------------------
# T8: positivity
# ---------------------------------------------------------------------------------------------

def positive_fixed_point_rule(max_len: int, a: int, b: int) -> dict:
    """Over all words with s > 0 and a^s != 2^k: is the fixed point positive iff a^s < 2^k?"""
    agree_sharp = agree_flat = total = 0
    for k in range(1, max_len + 1):
        for word in itertools.product((0, 1), repeat=k):
            s = sum(word)
            if s == 0 or a ** s == 2 ** k:
                continue
            m = chain(word, a, b)
            x = m[0][1] / (1 - m[0][0])
            total += 1
            agree_sharp += (x > 0) == (a ** s < 2 ** k)
            agree_flat += (x > 0) == (a ** s > 2 ** k)
    return {"words": total, "positive_iff_sharp": agree_sharp == total,
            "positive_iff_flat": agree_flat == total}


# ---------------------------------------------------------------------------------------------
# T5: the exponent of log 2 / log 3
# ---------------------------------------------------------------------------------------------

def continued_fraction(x: mp.mpf, terms: int) -> list[int]:
    out = []
    for _ in range(terms):
        a = int(mp.floor(x))
        out.append(a)
        frac = x - a
        if frac == 0:
            break
        x = 1 / frac
    return out


def convergents(cf: list[int]) -> list[tuple[int, int]]:
    """(numerator, denominator) of each convergent."""
    out = []
    p0, q0, p1, q1 = 1, 0, cf[0], 1
    out.append((p1, q1))
    for a in cf[1:]:
        p0, q0, p1, q1 = p1, q1, a * p1 + p0, a * q1 + q0
        out.append((p1, q1))
    return out


def simplest_between(lo: mp.mpf, hi: mp.mpf) -> tuple[int, int]:
    """The fraction p/q with the smallest q in the open interval (lo, hi), 0 < lo < hi.

    Classical: if an integer lies strictly between, take the smallest one; otherwise strip the
    common integer part and recurse on the reciprocals.  The endpoints used here are irrational,
    so open and closed intervals give the same answer.
    """
    fl = int(mp.floor(lo))
    if fl + 1 < hi:
        return fl + 1, 1
    p, q = simplest_between(1 / (hi - fl), 1 / (lo - fl))
    return fl * p + q, p


def min_odd_steps(m_exponent: int) -> dict:
    """Smallest s with a fraction k/s in (log2 3, log2 3 + 1/(3 * 2^j * ln 2))."""
    theta = mp.log(3) / mp.log(2)
    eta = 1 / (3 * mp.mpf(2) ** m_exponent * mp.log(2))
    k, s = simplest_between(theta, theta + eta)
    gap = k * mp.log(2) - s * mp.log(3)
    return {
        "verified_below_2_pow": m_exponent,
        "min_odd_steps": s,
        "steps_at_min": k,
        "linear_form": float(gap),
        "ceiling_for_min_element": float(s / (3 * gap)),
        "sqrt_3M": float(mp.sqrt(3 * mp.mpf(2) ** m_exponent)),
        "rhin_closed_form_min_steps": int(mp.ceil((3 * mp.mpf(2) ** m_exponent) ** (1 / mp.mpf("14.3")))),
    }


def exponent_table(terms: int) -> list[dict]:
    """Convergents s/k of log 2 / log 3 that lie below it (so k log 2 - s log 3 > 0)."""
    xi = mp.log(2) / mp.log(3)
    rows = []
    for s, k in convergents(continued_fraction(xi, terms)):
        if k < 2:
            continue
        diff = xi - mp.mpf(s) / k
        if diff <= 0:
            continue
        gap = k * mp.log(2) - s * mp.log(3)
        rows.append({
            "steps": k,
            "odd_steps": s,
            "linear_form": float(gap),
            "exponent": float(-mp.log(diff) / mp.log(k)),
            "ceiling_for_min_element": float(s / (3 * gap)),
            "ceiling_as_power_of_steps": float(mp.log(s / (3 * gap)) / mp.log(k)),
        })
    return rows


# ---------------------------------------------------------------------------------------------

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=str, default=str(RESULTS / "tensor_orbits.json"))
    ap.add_argument("--k-bij", type=int, default=K_BIJ)
    ap.add_argument("--k-cyc", type=int, default=K_CYC)
    args = ap.parse_args()
    mp.mp.dps = 120

    result: dict = {"maps": {name: list(ab) for name, ab in MAPS.items()}}

    # T1
    t1 = {}
    for name, (a, b) in MAPS.items():
        t1[name] = {
            "bijection_for_k_up_to": args.k_bij,
            "bijection": all(itinerary_is_bijection(k, a, b) for k in range(1, args.k_bij + 1)),
            "depends_only_on_residue": all(
                itinerary_depends_only_on_residue(k, a, b) for k in range(1, args.k_bij + 1)),
            "cut_ranks_k": K_RANK,
            "cut_ranks": itinerary_cut_ranks(K_RANK, a, b),
        }
    result["T1_itinerary_tensor"] = t1
    result["T1_cut_ranks_expected"] = [2 ** (K_RANK - j) for j in range(K_RANK + 1)]

    # T2
    t2 = {}
    for name, (a, b) in MAPS.items():
        t2[name] = {
            "chain_reproduces_orbit": all(
                chain_reproduces_orbit(k, a, b, 300) for k in range(1, 13)),
            "shape_and_dyadic_entries": all(
                chain_shape_ok(w, a, b)
                for k in range(1, 11) for w in itertools.product((0, 1), repeat=k)),
        }
    result["T2_chain"] = t2

    # T3
    ok, count = mirror_gauge_holds(12)
    result["T3_mirror_gauge"] = {"holds": ok, "words_checked": count, "max_length": 12}

    # T4
    t4 = {}
    for name, (a, b) in MAPS.items():
        cycles = integer_cycles(args.k_cyc, a, b)
        t4[name] = {str(key): cycles[key] for key in sorted(cycles)}
    result["T4_cycles_from_words"] = {"max_length": args.k_cyc, "cycles": t4}

    # T5
    result["T5_min_odd_steps"] = [min_odd_steps(j) for j in VERIFIED_EXPONENTS]
    table = exponent_table(40)
    result["T5_exponent_along_convergents"] = table
    big = [row for row in table if row["steps"] >= 100]
    result["T5_largest_exponent_for_steps_ge_100"] = max(row["exponent"] for row in big)
    result["T5_smallest_exponent_for_steps_ge_100"] = min(row["exponent"] for row in big)

    # T6
    t6 = {}
    names = list(MAPS)
    for k in range(2, K_BITS + 1):
        ranks = {name: all_cut_ranks(bit_slot_tensor(k, *MAPS[name])) for name in names}
        cuts = list(ranks[names[0]])
        entry = {"cuts": len(cuts)}
        for x, y in itertools.combinations(names, 2):
            entry[f"cuts_where_{x}_and_{y}_differ"] = sum(
                ranks[x][c] != ranks[y][c] for c in cuts)
        if k == 2:
            # r0, v1 | r1, v2  (axes 0 and 2)
            entry["rank_across_r0_v1"] = {name: ranks[name][(0, 2)] for name in names}
        if k == 3:
            # r0, r1, v1 | r2, v2, v3  (axes 0, 1, 3)
            entry["rank_across_r0_r1_v1"] = {name: ranks[name][(0, 1, 3)] for name in names}
        plus, minus = ranks["3x+1"], ranks["3x-1"]
        low = [c for c in cuts if low_digit_cut(c, k)]
        ratio = lambda c: max(Fraction(plus[c], minus[c]), Fraction(minus[c], plus[c]))
        entry["mirror_difference_range"] = [min(minus[c] - plus[c] for c in cuts),
                                            max(minus[c] - plus[c] for c in cuts)]
        entry["mirror_max_ratio_all_cuts"] = float(max(ratio(c) for c in cuts))
        entry["low_digit_cuts"] = len(low)
        entry["mirror_max_ratio_low_digit_cuts"] = float(max(ratio(c) for c in low))
        entry["mirror_ratio_at_most_separations_plus_one"] = all(
            ratio(c) <= digit_separations(c, k) + 1 for c in cuts)
        entry["mirror_max_ratio_by_separations"] = {
            str(b): float(max(ratio(c) for c in cuts if digit_separations(c, k) == b))
            for b in range(k)}
        t6[str(k)] = entry
    result["T6_bit_slot_cuts"] = t6

    # T7
    t7 = []
    identities = True
    for j in CAUSAL_J:
        for q in CAUSAL_Q:
            row = {"j": j, "q": q}
            for name, (a, b) in MAPS.items():
                pairs, rank = causal_cut_rank(j, q, a, b)
                row[name] = {"pairs": pairs, "rank": rank}
            row["mirror_difference"] = row["3x-1"]["rank"] - row["3x+1"]["rank"]
            row["mirror_differs"] = row["mirror_difference"] != 0
            check = mirror_identities(j, q)
            identities = (identities and check["pairs_reflect"]
                          and check["with_identity"] == row["3x+1"]["rank"]
                          and check["with_shift"] == row["3x-1"]["rank"]
                          and check["core"] <= check["with_identity"] <= check["core"] + 1
                          and check["core"] <= check["with_shift"] <= check["core"] + 1)
            t7.append(row)
    t7.sort(key=lambda row: (row["q"], row["j"]))
    result["T7_causal_cut"] = t7
    summary = {
        "sizes": len(t7),
        "largest_j": max(CAUSAL_J),
        "mirror_identities_hold_at_every_size": identities,
        "mirror_differs_at": {str(q): [row["j"] for row in t7
                                       if row["q"] == q and row["mirror_differs"]]
                              for q in CAUSAL_Q},
        "mirror_difference_values": sorted({row["mirror_difference"] for row in t7}),
        "order_of_3": {str(q): multiplicative_order(3, q) for q in CAUSAL_Q},
        "cousin_differs_from_3x+1": sum(
            row["3x+1"]["rank"] != row["5x+1"]["rank"] for row in t7),
        "all_pairs_present": {},
    }
    for name, (a, b) in MAPS.items():
        per_q = {}
        for q in CAUSAL_Q:
            full = multiplicative_order(a, q) * 2 ** q
            rows = [row for row in t7 if row["q"] == q and row[name]["pairs"] == full]
            if rows:
                per_q[str(q)] = {"pairs": full, "from_j": rows[0]["j"],
                                 "ranks": sorted({row[name]["rank"] for row in rows})}
        summary["all_pairs_present"][name] = per_q
    result["T7_summary"] = summary

    # T8
    result["T8_positive_fixed_points"] = {
        name: positive_fixed_point_rule(12, a, b) for name, (a, b) in MAPS.items()}

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(result, indent=1), encoding="utf-8")

    for name in MAPS:
        print(name, "bijection", t1[name]["bijection"], "cut ranks", t1[name]["cut_ranks"])
        print(name, "chain ok", t2[name])
        print(name, "cycles", {k: (v["steps"], v["odd_steps"]) for k, v in t4[name].items()})
    print("mirror gauge", result["T3_mirror_gauge"])
    for row in result["T5_min_odd_steps"]:
        print(row)
    for row in table:
        print(row)
    for k, entry in t6.items():
        print("bit slots k", k, entry)
    for key, value in summary.items():
        print("causal cuts:", key, value)
    print("positivity", result["T8_positive_fixed_points"])
    print("wrote", out_path)


if __name__ == "__main__":
    main()
