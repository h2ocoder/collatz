"""S25: where the sign of the +1 shows in the lower-path sieve.

Note: research/orbits-on-spec-z/The Sign in the Sieve.md

S22 (Intersecting Inverse Fibers) sieves residue classes for a least counterexample: a class
is struck out when every large n in it has a smaller positive m whose path meets the path of
n.  At depth 14 S22 found the same number of surviving classes for 3x + 1 and for 3x - 1 and
left open whether that is a theorem.  This script checks the answer the note proves.

Words.  A word is a tuple of 0/1; 1 is an odd step of the Terras map.  A word with odd steps
at positions j_0 < j_1 < ... has the carry c = sum 3^(s-1-i) 2^(j_i), and a start n follows
it exactly when 3^s n + sign*c = 2^k y for a whole number y.  A survivor word is one whose
every non-empty prefix has 3^(odd steps) > 2^(length): at large height its path has not yet
gone below the start.

Certificates.  A certificate for n is (k, l, m): a smaller positive m with T^l(m) = T^k(n).
With a odd steps in the first k steps of n and s in the l steps of m,
    m = (2^l 3^a n + sign*(2^l b - 2^k c)) / (2^k 3^s),      b, c the two carries.
  steep   2^l 3^a < 2^k 3^s : m < n for every large n, whatever the sign;
  tie     2^l 3^a = 2^k 3^s : then l = k, a = s, and m < n exactly when sign*(c - b) > 0.

  A  The sieve of S22 written a second way (direct search of the inverse tree of one large
     representative of each class), both signs, depth 1..KMAX.  Checks: the counts of S22;
     the classes surviving the steep certificates for 3x - 1 are the negatives of those for
     3x + 1; a tie never strikes out a class that the steep certificates leave.
     Also the all-odd word (n = -1 modulo 2^K): at every depth up to ALL_ODD_DEPTH the
     sieve leaves exactly its classes with n modulo 9 in {0, 1, 3, 6, 7}, which the note
     proves for every depth (no depth strikes out everything).
  B  Ties at word level: every word that ties with a survivor word has itself dropped, so the
     tie is repeated by a steep certificate (lemma 2 of the note).  Depth 1..KWORD.
  C  Two survivor words that tie (a collision of S8, before the drop).  Exhaustive search for
     every pair that meets within CAP steps (the method of S8: a threshold on the carry, then
     the lower carry read back as a word).  The first is at depth 34.  A second method that
     shares nothing with it lists every survivor word of each length up to ENUM_DEPTH and
     compares carries modulo 3^s (about 3 GB of memory).
  D  Depths 34, 35, 36: every survivor word that is in a tie, with its 27 residues modulo
     27: which classes the steep certificates leave, and which of those the tie strikes out
     for 3x + 1 only and for 3x - 1 only.  At depth 34 the same count for residues modulo
     3^j, j = 1..DIGITS_MAX.
  E  A test the theorem could fail.  S22's own script (its tables of remainders share no code
     with parts A to D) is run to depth S22_DEPTH, deeper than S22 ran it.  The theorem says
     the two signs must leave equally many classes at every depth below 34.  The share of
     the survivor classes that the sieve leaves is recorded too.

  F  Finite height, 3x + 1 only.  For every n up to F_LIMIT: the stopping time (steps until n
     goes below itself) and the merge depth (the least K such that a smaller positive start
     meets the path of n with at most K steps on each side).  A control computes the merge
     depth from its definition for small n.  Then the record holders of the stopping time up
     to F_RECORDS_LIMIT, each with its merge depth straight from the definition (every
     smaller start is run), so that nothing is read off the place where the range stops.

Run from the repo root:  python research/orbits-on-spec-z/scripts/s25_the_sign_in_the_sieve.py
(about five minutes and 3 GB of memory; it also runs from the vault folder).
"""
from __future__ import annotations

import json
import time
from collections import defaultdict
from itertools import combinations

import numpy as np

import s22_inverse_fibers as s22
import slib

J = 3                 # residues modulo 3^J, as in S22
KMAX = 14             # part A, depth (S22 stopped at 14)
ALL_ODD_DEPTH = 40    # part A, the all-odd word
KWORD = 18            # part B, depth
CAP = 36              # part C, pairs that meet within this many steps
ENUM_DEPTH = 34       # part C, depth of the control by plain enumeration
DIGITS_MAX = 6        # part D, residues modulo 3^j for j up to this, at depth 34
S22_DEPTH = 22        # part E, depth to which S22's own script is run
F_LIMIT = 300_000     # part F, starts 2..F_LIMIT
F_KMAX = 170          # part F, steps kept of each path (the largest stopping time is 164)
F_RECORDS_LIMIT = 1_200_000   # part F, record holders of the stopping time up to here
F_RECORDS_KMAX = 240          # (the largest stopping time up to there is 224)
S22_COUNTS = [15, 15, 30, 45, 60, 105, 165, 240, 405, 690, 1200, 2160, 3630, 6540]
S22_SAME_DEPTH = {1: [15, 15, 30, 45, 60, 105, 165, 240, 465, 780, 1545, 2730, 4455, 8895],
                  -1: [15, 15, 30, 45, 60, 120, 195, 285, 570, 960, 1920, 3390, 5505, 11010]}


# ---------------------------------------------------------------------------------------
# words
# ---------------------------------------------------------------------------------------
def step(x: int, sign: int) -> int:
    return (3 * x + sign) // 2 if x & 1 else x // 2


def carry(word) -> int:
    """c = sum 3^(s-1-i) 2^(j_i): the carry of the word for 3x + 1 (for 3x - 1 it is -c)."""
    c = 0
    for j, bit in enumerate(word):
        if bit:
            c = 3 * c + (1 << j)
    return c


def is_survivor(word) -> bool:
    """Every non-empty prefix has 3^(odd steps so far) > 2^(length so far)."""
    odd = 0
    for length, bit in enumerate(word, 1):
        odd += bit
        if 3 ** odd <= 1 << length:
            return False
    return True


def survivor_words(k: int) -> list[tuple]:
    words = [()]
    for length in range(1, k + 1):
        nxt = []
        for w in words:
            for bit in (0, 1):
                if 3 ** (sum(w) + bit) > 1 << length:
                    nxt.append(w + (bit,))
        words = nxt
    return words


def residue(word, sign: int) -> int:
    """The residue modulo 2^len(word) of the numbers that follow the word."""
    mod = 1 << len(word)
    return (-sign * carry(word) * pow(3 ** sum(word), -1, mod)) % mod if word else 0


def representative(word, a: int, sign: int, digits: int = J) -> int:
    """A number following the word, congruent to a modulo 3^digits, above 2*6^len(word)."""
    k = len(word)
    two, three = 1 << k, 3 ** digits
    r = residue(word, sign)
    n = r + two * ((a - r) * pow(two, -1, three) % three)
    period = two * three
    n += period * (2 * 6 ** k // period + 1)
    x = n
    for bit in word:
        assert x & 1 == bit
        x = step(x, sign)
    assert n % three == a and n > 2 * 6 ** k
    return n


# ---------------------------------------------------------------------------------------
# A, D: certificates of one number, by direct search of the inverse tree
# ---------------------------------------------------------------------------------------
def certificates(n: int, depth: int, sign: int, digits: int = J) -> dict:
    """Does n have a steep certificate, and does it have a tie, within this depth?

    Forward prefix k <= depth, inverse word of length l <= depth whose odd steps number at
    most (odd steps of the prefix) + digits, so that the certificate holds for the whole
    class of n modulo 2^depth 3^digits.  n must be above 2*6^depth.
    """
    ys, odd = [n], [0]
    for _ in range(depth):
        odd.append(odd[-1] + (ys[-1] & 1))
        ys.append(step(ys[-1], sign))
    out = {"steep": None, "tie": None}
    pow3 = [3 ** i for i in range(depth + 1)]
    for k in range(depth + 1):
        a, most = odd[k], odd[k] + digits
        frontier = [(ys[k], 0)]
        for l in range(1, depth + 1):
            left = depth - l
            nxt = []
            for d, s in frontier:
                kids = [(2 * d, s)]
                if s < most and (2 * d - sign) % 3 == 0:
                    kids.append(((2 * d - sign) // 3, s + 1))
                for m, t in kids:
                    if 0 < m < n:
                        lhs, rhs = (1 << l) * pow3[a], (1 << k) * 3 ** t
                        assert lhs <= rhs, "a certificate against the slope at large height"
                        kind = "steep" if lhs < rhs else "tie"
                        if out[kind] is None:
                            out[kind] = {"k": k, "l": l, "odd_steps_of_m": t, "m": m}
                    # the smallest ancestor still reachable is at least m (2/3)^q - 1
                    q = min(left, most - t)
                    if left and m << q < (n + 1) * pow3[q]:
                        nxt.append((m, t))
            frontier = nxt
            if not frontier:
                break
        if out["steep"] and out["tie"]:
            break
    return out


def part_a(kmax: int) -> list[dict]:
    rows = []
    three = 3 ** J
    for depth in range(1, kmax + 1):
        words = survivor_words(depth)
        left = {}
        tie_classes = {}
        tie_only = {}
        for sign in (1, -1):
            steep_survivors, with_tie, struck_by_tie_alone = set(), 0, 0
            for w in words:
                r = residue(w, sign)
                for a in range(three):
                    found = certificates(representative(w, a, sign), depth, sign)
                    with_tie += found["tie"] is not None
                    if found["steep"] is None:
                        steep_survivors.add((r, a))
                        struck_by_tie_alone += found["tie"] is not None
            left[sign], tie_classes[sign], tie_only[sign] = steep_survivors, with_tie, struck_by_tie_alone
        mirrored = {((-r) % (1 << depth), (-a) % three) for r, a in left[1]}
        rows.append({
            "depth": depth,
            "survivor_words": len(words),
            "classes": len(words) * three,
            "left_by_steep_certificates": {"3x+1": len(left[1]), "3x-1": len(left[-1])},
            "the_two_sets_are_mirror_images": mirrored == left[-1],
            "classes_with_a_tie_certificate": {"3x+1": tie_classes[1], "3x-1": tie_classes[-1]},
            "struck_out_by_a_tie_alone": {"3x+1": tie_only[1], "3x-1": tie_only[-1]},
        })
        print("A", rows[-1], flush=True)
    return rows


def all_odd_class(kmax: int) -> dict:
    """The word of K odd steps: which residues modulo 27 the sieve leaves, depth 1..kmax."""
    passes_mod_9 = [a for a in range(3 ** J) if a % 9 in (0, 1, 3, 6, 7)]
    # the proof's last step: the patterns with one to three odd steps and climb above 1, and
    # the remainders of n that each one fixes
    patterns = {}
    for length in range(1, 6):
        for code in range(1 << length):
            u = tuple((code >> i) & 1 for i in range(length))
            s = sum(u)
            if 1 <= s <= 3 and 3 ** s > 2 ** length:
                fixed = carry(u) * pow(2 ** length, -1, 3 ** s) % 3 ** s
                assert all(x % 9 in (2, 4, 5, 8) for x in range(fixed, 81, 3 ** s))
                patterns["".join(map(str, u))] = [fixed, 3 ** s]
    assert sorted(patterns) == sorted(
        ["1", "11", "011", "101", "110", "111", "0111", "1011", "1101", "1110"])
    for depth in range(1, kmax + 1):
        word = (1,) * depth
        for sign in (1, -1):
            left = []
            for a in range(3 ** J):
                b = a if sign == 1 else (-a) % 3 ** J
                found = certificates(representative(word, b, sign), depth, sign)
                assert found["tie"] is None
                if found["steep"] is None:
                    left.append(a)
            # the modulo-9 test needs three steps; from depth 3 nothing else is struck
            assert set(passes_mod_9) <= set(left), (depth, sign)
            assert depth < 3 or left == passes_mod_9, (depth, sign, left)
    # More digits: the statement about n modulo 9 fails (a pattern with four odd steps
    # strikes n = 10 modulo 81), but classes of the all-odd word are still left.
    more_digits = []
    for digits in (4, 5, 6):
        for depth in (6, 10, 20):
            word = (1,) * depth
            left = [a for a in range(3 ** digits)
                    if certificates(representative(word, a, 1, digits), depth, 1, digits)["steep"]
                    is None]
            more_digits.append({"digits": digits, "depth": depth, "classes_left": len(left),
                                "of": 3 ** digits})
    struck_81 = certificates(representative((1,) * 6, 10, 1, 4), 6, 1, 4)["steep"]
    assert (struck_81["k"], struck_81["l"], struck_81["odd_steps_of_m"]) == (0, 6, 4)
    struck_729 = certificates(representative((1,) * 10, 273, 1, 6), 10, 1, 6)["steep"]
    assert (struck_729["k"], struck_729["l"], struck_729["odd_steps_of_m"]) == (1, 10, 7)
    assert [a for a in range(729) if a % 3 == 0 and certificates(
        representative((1,) * 10, a, 1, 6), 10, 1, 6)["steep"] is not None] == [273]
    # Any number of odd steps: for each depth one integer n = -1 modulo 2^K above the height
    # bound with no smaller partner within K steps on each side.
    witnesses = {}
    for depth in range(1, kmax + 1):
        two = 1 << depth
        n = two - 1 + two * (2 * 6 ** depth // two + 1)
        while True:
            found = certificates(n, depth, 1, depth)
            if found["steep"] is None and found["tie"] is None:
                break
            n += two
        witnesses[depth] = n
    return {"depths": [1, kmax], "residues_modulo_27_left_from_depth_3": passes_mod_9,
            "ancestor_patterns_and_the_remainder_of_n_they_fix": patterns,
            "more_digits": more_digits,
            "a_start_with_no_partner_at_all_within_the_depth": witnesses}


# ---------------------------------------------------------------------------------------
# B: ties at word level
# ---------------------------------------------------------------------------------------
def part_b(kword: int) -> list[dict]:
    """Group all 2^k words of length k by (odd steps, carry mod 3^s); look at survivor words."""
    rows = []
    layer = [((), 0, 0)]                                    # (word, carry, odd steps)
    for k in range(1, kword + 1):
        nxt = []
        for w, c, s in layer:
            nxt.append((w + (0,), c, s))
            nxt.append((w + (1,), 3 * c + (1 << (k - 1)), s + 1))
        layer = nxt
        groups = defaultdict(list)
        for w, c, s in layer:
            groups[s, c % 3 ** s].append((c, w))
        survivors = ties_up = ties_down = survivor_partners = 0
        for (s, _), members in groups.items():
            if len(members) < 2:
                continue
            flags = [is_survivor(w) for _, w in members]
            for (c, w), flag in zip(members, flags):
                if not flag:
                    continue
                others = [(c2, f2) for (c2, w2), f2 in zip(members, flags) if w2 != w]
                survivor_partners += sum(f2 for _, f2 in others)
                ties_up += any(c2 > c for c2, _ in others)      # strikes w out for 3x + 1
                ties_down += any(c2 < c for c2, _ in others)    # strikes w out for 3x - 1
        survivors = sum(is_survivor(w) for w, _, _ in layer) if k <= 14 else None
        rows.append({"depth": k,
                     "survivor_words_with_a_partner_of_larger_carry": ties_up,
                     "survivor_words_with_a_partner_of_smaller_carry": ties_down,
                     "partners_that_are_survivor_words": survivor_partners})
        if survivors is not None:
            rows[-1]["survivor_words"] = survivors
        print("B", rows[-1], flush=True)
    return rows


# ---------------------------------------------------------------------------------------
# C: two survivor words that tie
# ---------------------------------------------------------------------------------------
def latest(i: int) -> int:
    """The latest position of the i-th odd step (from 0) of a survivor word: 2^j < 3^i."""
    return (3 ** i).bit_length() - 1


def decode(c: int, s: int, limits: list[int]):
    """The positions of the word with carry c and s odd steps, or None if there is none."""
    positions, prev, rem = [], -1, c
    for i in range(s):
        if rem <= 0:
            return None
        j = (rem & -rem).bit_length() - 1
        if not prev < j <= limits[i]:
            return None
        rem -= 3 ** (s - 1 - i) << j
        positions.append(j)
        prev = j
    return positions if rem == 0 else None


def tying_pairs(s: int, limits: list[int]) -> list[tuple]:
    """Every pair of words with s odd steps, the i-th at a position <= limits[i], whose
    carries differ by a positive multiple of 3^s.  Returns (positions high, positions low,
    difference / 3^s).  Carries of two such words that both start 1, 1 differ by a multiple
    of 4, so the difference is 4*3^s or more; the search lists every word whose carry is at
    least that far above the smallest and reads the lower carry back as a word."""
    power = 3 ** s
    coef = [3 ** (s - 1 - i) for i in range(s)]
    tail = [0] * (s + 1)
    for i in range(s - 1, -1, -1):
        tail[i] = tail[i + 1] + (coef[i] << limits[i])
    smallest = power - (1 << s)
    threshold = smallest + 4 * power
    pairs, stack = [], [(0, -1, 0, ())]
    while stack:
        i, prev, c, pos = stack.pop()
        if c + tail[i] < threshold:
            continue
        if i == s:
            delta = 4
            while c - delta * power >= smallest:
                low = decode(c - delta * power, s, limits)
                if low is not None:
                    pairs.append((pos, tuple(low), delta))
                delta += 4
            continue
        for j in range(prev + 1, limits[i] + 1):
            stack.append((i + 1, j, c + (coef[i] << j), pos + (j,)))
    return pairs


def tying_pairs_by_brute_force(s: int, limits: list[int]) -> set:
    """The same list by hashing every word: a control for tying_pairs on small cases."""
    power, table = 3 ** s, defaultdict(list)

    def walk(i, prev, c, pos):
        if i == s:
            table[c % power].append((c, pos))
            return
        for j in range(prev + 1, limits[i] + 1):
            walk(i + 1, j, c + (3 ** (s - 1 - i) << j), pos + (j,))

    walk(0, -1, 0, ())
    found = set()
    for members in table.values():
        for (c1, p1), (c2, p2) in combinations(members, 2):
            hi, lo = ((c1, p1), (c2, p2)) if c1 > c2 else ((c2, p2), (c1, p1))
            found.add((hi[1], lo[1], (hi[0] - lo[0]) // power))
    return found


def word_from_positions(positions, length: int) -> tuple:
    w = [0] * length
    for j in positions:
        w[j] = 1
    return tuple(w)


def meeting_depth(high, low) -> int:
    """The first depth at which the two paths coincide: one past the last differing letter."""
    return max(set(high) ^ set(low)) + 1


def part_c(cap: int) -> dict:
    # control 1: the fast search against hashing, on survivor limits loosened by 3 positions
    control = []
    for s in range(3, 11):
        loose = [0, 1] + [latest(i) + 3 for i in range(2, s)]
        fast = set(tying_pairs(s, loose))
        slow = tying_pairs_by_brute_force(s, loose)
        assert fast == slow, (s, len(fast), len(slow))
        control.append({"s": s, "pairs": len(fast)})
    assert sum(row["pairs"] for row in control) > 0, "the control found nothing to compare"
    # control 2: survivor words proper, by hashing, up to 16 odd steps: no pair at all
    for s in range(2, 17):
        assert not tying_pairs_by_brute_force(s, [latest(i) for i in range(s)]), s
    # the search: pairs of survivor words whose paths meet within cap steps.  A pair that has
    # met stays a pair when the same letters are appended, so each is kept once, cut at the
    # depth where the two paths first coincide.
    rows, primitive = [], {}
    for s in range(2, cap + 1):
        limits = [min(latest(i), cap - s + i) for i in range(s)]
        if any(limits[i] < i for i in range(s)):
            continue
        pairs = tying_pairs(s, limits)
        for high, low, delta in pairs:
            d = meeting_depth(high, low)
            hp = tuple(j for j in high if j < d)
            lp = tuple(j for j in low if j < d)
            assert len(hp) == len(lp) and d <= latest(len(hp)), "survivors when they meet"
            primitive[hp, lp] = {"depth": d, "s": len(hp), "high": hp, "low": lp,
                                 "difference": delta}
        rows.append({"odd_steps": s, "pairs_within_cap": len(pairs)})
    by_depth = defaultdict(list)
    for pair in primitive.values():
        by_depth[pair["depth"]].append(pair)
    first = min(by_depth)
    counts = {d: len(v) for d, v in sorted(by_depth.items())}
    print("C first depth", first, counts, flush=True)
    return {"cap": cap, "control_loosened_limits": control, "per_odd_steps": rows,
            "new_pairs_by_meeting_depth": counts, "first_depth": first,
            "pairs": sorted(primitive.values(), key=lambda q: (q["depth"], q["high"]))}


def ties_by_enumeration(kmax: int) -> list[dict]:
    """Every survivor word of each length up to kmax, kept as its carry, by odd steps.

    Two survivor words of the same length and the same number s of odd steps tie exactly when
    their carries agree modulo 3^s.  Nothing here is shared with tying_pairs.
    """
    assert 3 ** kmax < 2 ** 62, "a carry is below 3^k; int64 would overflow"
    layer = {0: np.zeros(1, dtype=np.int64)}
    rows = []
    for k in range(1, kmax + 1):
        nxt = defaultdict(list)
        for s, carries in layer.items():
            if 3 ** s > 2 ** k:                     # an even step: still above the start
                nxt[s].append(carries)
            if 3 ** (s + 1) > 2 ** k:               # an odd step
                nxt[s + 1].append(3 * carries + (1 << (k - 1)))
        layer = {s: np.concatenate(parts) for s, parts in nxt.items()}
        del nxt
        groups = []
        for s, carries in layer.items():
            assert int(carries.max()) < 2 ** 62
            rem = carries % 3 ** s
            ordered = np.sort(rem)
            twice = np.unique(ordered[1:][ordered[1:] == ordered[:-1]])
            for r in twice.tolist():
                groups.append({"odd_steps": s, "carries": sorted(carries[rem == r].tolist())})
            del rem, ordered
        rows.append({"depth": k, "survivor_words": int(sum(len(c) for c in layer.values())),
                     "groups_of_tying_words": groups})
    return rows


# ---------------------------------------------------------------------------------------
# D: the classes the two signs treat differently, depth by depth
# ---------------------------------------------------------------------------------------
def survivor_extensions(length: int, odd: int, more: int) -> list[tuple]:
    """The ways to append `more` letters to a survivor word and stay a survivor word."""
    out = [()]
    for step_no in range(1, more + 1):
        nxt = []
        for u in out:
            for bit in (0, 1):
                if 3 ** (odd + sum(u) + bit) > 1 << (length + step_no):
                    nxt.append(u + (bit,))
        out = nxt
    return out


def left_by_steep(word, sign: int, digits: int = J) -> tuple[list[int], list[int]]:
    """Residues a modulo 3^digits (of the 3x + 1 class; the mirror class is taken for 3x - 1)
    that the steep certificates leave, and those among them that a tie strikes out."""
    three = 3 ** digits
    left, struck = [], []
    for a in range(three):
        b = a if sign == 1 else (-a) % three
        found = certificates(representative(word, b, sign, digits), len(word), sign, digits)
        if found["steep"] is None:
            left.append(a)
            if found["tie"] is not None:
                struck.append(a)
    return left, struck


def part_d(pairs: list[dict], depths: list[int]) -> dict:
    rows = []
    example = None
    for depth in depths:
        tied_words = only_plus = only_minus = 0
        detail = []
        seen = set()
        for pair in pairs:
            d, s = pair["depth"], pair["s"]
            if d > depth:
                continue
            for u in survivor_extensions(d, s, depth - d):
                high = word_from_positions(pair["high"], d) + u
                low = word_from_positions(pair["low"], d) + u
                assert is_survivor(high) and is_survivor(low) and sum(high) == sum(low)
                assert carry(high) - carry(low) == pair["difference"] * 3 ** sum(high)
                # every tying group has two words (three would need other bookkeeping)
                assert high not in seen and low not in seen
                seen.update((high, low))
                tied_words += 2
                lo_left, lo_struck = left_by_steep(low, 1)
                hi_left, hi_struck = left_by_steep(high, 1)
                # for 3x + 1 the tie strikes the low word wherever it is left, never the high
                assert lo_struck == lo_left and not hi_struck
                # the mirror, by its own search: the steep certificates leave the same
                # residues, and the tie strikes the other word
                lo_left_m, lo_struck_m = left_by_steep(low, -1)
                hi_left_m, hi_struck_m = left_by_steep(high, -1)
                assert lo_left_m == lo_left and hi_left_m == hi_left
                assert hi_struck_m == hi_left and not lo_struck_m
                if example is None and lo_left and hi_left:
                    n = representative(low, lo_left[0], 1)
                    tie = certificates(n, depth, 1)["tie"]
                    assert tie["m"] == n - 4 and tie["k"] == tie["l"] == depth
                    x, y = n, n - 4
                    for _ in range(depth):
                        x, y = step(x, 1), step(y, 1)
                    assert x == y
                    # the mirror class of the high word, for 3x - 1
                    p = representative(high, (-hi_left[0]) % 27, -1)
                    tie_m = certificates(p, depth, -1)["tie"]
                    assert tie_m["m"] == p - 4
                    example = {"3x+1": {"n": n, "smaller_partner": n - 4,
                                        "n_modulo_2^34": n % 2 ** 34, "n_modulo_27": n % 27,
                                        "common_value_after_34_steps": x},
                               "3x-1": {"n": p, "smaller_partner": p - 4,
                                        "n_modulo_2^34": p % 2 ** 34, "n_modulo_27": p % 27}}
                only_plus += len(lo_left)
                only_minus += len(hi_left)
                detail.append({"high_residue": residue(high, 1), "low_residue": residue(low, 1),
                               "odd_steps": sum(high), "low_left_by_steep": lo_left,
                               "high_left_by_steep": hi_left})
        rows.append({"depth": depth, "survivor_words_in_a_tie": tied_words,
                     "classes_struck_for_3x+1_only": only_plus,
                     "classes_struck_for_3x-1_only": only_minus,
                     "detail": detail if depth == depths[0] else None})
        print("D", {k: v for k, v in rows[-1].items() if k != "detail"}, flush=True)
    # Residues modulo 3^j for other j, at the first depth.  Searched for 3x + 1: the classes
    # of the low word that the steep certificates leave are struck for 3x + 1 only, and those
    # of the high word are, by the mirror (lemmas 1 and 3; checked directly above for j = J),
    # the classes struck for 3x - 1 only.
    first = depths[0]
    by_digits = []
    for j in range(1, DIGITS_MAX + 1):
        plus = minus = 0
        differ = []
        for pair in pairs:
            if pair["depth"] != first:
                continue
            high = word_from_positions(pair["high"], first)
            low = word_from_positions(pair["low"], first)
            lo_left, lo_struck = left_by_steep(low, 1, j)
            hi_left, hi_struck = left_by_steep(high, 1, j)
            assert lo_struck == lo_left and not hi_struck
            plus += len(lo_left)
            minus += len(hi_left)
            differ += [{"high_residue": residue(high, 1), "residue_modulo_3^j": a,
                        "no_steep_certificate_on_the_word_with_the": (
                            "smaller carry" if a in lo_left else "larger carry")}
                       for a in sorted(set(lo_left) ^ set(hi_left))]
        by_digits.append({"digits": j, "classes_struck_for_3x+1_only": plus,
                          "classes_struck_for_3x-1_only": minus,
                          "residues_left_on_one_word_only": differ})
        print("D digits", by_digits[-1], flush=True)
    return {"residues_modulo": 3 ** J, "by_depth": rows, "by_digits_at_first_depth": by_digits,
            "example_tie_3x+1": example}


def part_e(depth: int) -> dict:
    """S22's own sieve, both signs, to a depth its author did not run."""
    plus = {r["k"]: r for r in s22.combined(depth, J, 1)["rows"]}
    minus = {r["k"]: r for r in s22.combined(depth, J, -1)["rows"]}
    rows = []
    for k in range(1, depth + 1):
        a, b = plus[k], minus[k]
        assert a["coef_words"] == b["coef_words"] and a["coef_x_mod3"] == 27 * a["coef_words"]
        rows.append({"depth": k, "survivor_words": a["coef_words"],
                     "left_3x+1": a["mixed_depth_after_mod9"],
                     "left_3x-1": b["mixed_depth_after_mod9"],
                     "share_of_survivor_classes_left":
                         round(a["mixed_depth_after_mod9"] / a["coef_x_mod3"], 4),
                     # the modulo-9 test alone leaves 15 of the 27 classes of each word
                     "share_removed_beyond_the_modulo_9_test":
                         round(1 - a["mixed_depth_after_mod9"] / (15 * a["coef_words"]), 4),
                     "equal_depth_only_3x+1": a["same_depth_after_mod9"],
                     "equal_depth_only_3x-1": b["same_depth_after_mod9"]})
    # S22's row k lets the inverse path be as long as the run's depth.  For J = 3 the rows of
    # a shorter run are the same numbers.
    for shorter in (6, 10, 14):
        for sign, table in ((1, plus), (-1, minus)):
            for r in s22.combined(shorter, J, sign)["rows"]:
                assert r["mixed_depth_after_mod9"] == table[r["k"]]["mixed_depth_after_mod9"]
    # With four digits S22's code is not the sieve as the note defines it: it has no
    # certificate that starts at n itself (k = 0) beyond its modulo-9 test, and its rows
    # change with the run's depth.  It stays the same count for the two signs.
    four = {"run_depth_6_row_6": {str(sign): s22.combined(6, 4, sign)["rows"][5]
                                  ["mixed_depth_after_mod9"] for sign in (1, -1)},
            "run_depth_7_row_6": s22.combined(7, 4, 1)["rows"][5]["mixed_depth_after_mod9"],
            "definition_depth_6": sum(
                certificates(representative(w, a, 1, 4), 6, 1, 4)["steep"] is None
                for w in survivor_words(6) for a in range(81))}
    return {"depth": depth, "rows": rows, "S22_code_with_four_digits": four}


def merge_depth_by_definition(n: int, kmax: int) -> int:
    """Least K such that some positive m < n has T^l(m) = T^k(n) with k, l <= K."""
    mine, x = [n], n
    others = {m: [m] for m in range(1, n)}
    for depth in range(kmax + 1):
        seen = set(mine)
        if any(seen.intersection(path) for path in others.values()):
            return depth
        x = step(x, 1)
        mine.append(x)
        for path in others.values():
            path.append(step(path[-1], 1))
    raise AssertionError(n)


def part_f(limit: int, kmax: int) -> dict:
    """Stopping time and merge depth of every n from 2 to limit, for 3x + 1."""
    # least number of steps in which a start already seen (all are smaller) reaches a value
    reach = {}
    x = 1
    for steps in range(kmax + 1):
        reach.setdefault(x, steps)
        x = step(x, 1)
    records_stop, records_merge = [], []
    slow = slow_no_saving = 0
    ratio_sum = 0.0
    control = {}
    slow_rows = []          # (stopping time, merge depth, n, n lies on a smaller start's path)
    for n in range(2, limit + 1):
        path, x = [n], n
        for _ in range(kmax):
            x = step(x, 1)
            path.append(x)
        stop = next(k for k, y in enumerate(path) if y < n)
        merge = stop
        for k in range(stop + 1):
            steps = reach.get(path[k])
            if steps is not None and max(k, steps) < merge:
                merge = max(k, steps)
        # n itself is reached by a smaller start within the merge depth
        on_a_smaller_path = reach.get(n, kmax + 1) <= merge
        for k, y in enumerate(path):
            if reach.get(y, kmax + 1) > k:
                reach[y] = k
        if n <= 400:
            control[n] = merge
        if not records_stop or stop > records_stop[-1]["stopping_time"]:
            records_stop.append({"n": n, "stopping_time": stop, "merge_depth": merge})
        if not records_merge or merge > records_merge[-1]["merge_depth"]:
            records_merge.append({"n": n, "stopping_time": stop, "merge_depth": merge})
        if stop >= 20:
            slow += 1
            slow_no_saving += merge == stop
            ratio_sum += merge / stop
            slow_rows.append((stop, merge, n, on_a_smaller_path))
    for n, merge in control.items():
        assert merge == merge_depth_by_definition(n, kmax), n
    # the slow starts, read three ways
    on_path = [r for r in slow_rows if r[3]]
    off_path = [r for r in slow_rows if not r[3]]
    bins = []
    for low, high in ((20, 29), (30, 39), (40, 59), (60, 79), (80, 99), (100, 129), (130, kmax)):
        rows = sorted(m / s for s, m, _, _ in slow_rows if low <= s <= high)
        if rows:
            bins.append({"stopping_time": [low, high], "starts": len(rows),
                         "mean_of_merge_over_stop": round(sum(rows) / len(rows), 3),
                         "median_of_merge_over_stop": round(rows[len(rows) // 2], 3),
                         "no_saving": sum(r == 1 for r in rows)})
    slowest = sorted((r for r in slow_rows if r[0] >= 110), reverse=True)
    ratios = sorted(m / s for s, m, _, _ in slow_rows)
    return {"limit": limit, "records_of_stopping_time": records_stop,
            "records_of_merge_depth": records_merge,
            "starts_with_stopping_time_at_least_20": slow,
            "of_those_with_no_saving": slow_no_saving,
            "mean_of_merge_depth_over_stopping_time_for_those": round(ratio_sum / slow, 4),
            "of_those_on_the_path_of_a_smaller_start": {
                "starts": len(on_path),
                "mean_of_merge_over_stop": round(sum(m / s for s, m, _, _ in on_path)
                                                 / len(on_path), 3)},
            "of_those_not_on_such_a_path": {
                "starts": len(off_path),
                "mean_of_merge_over_stop": round(sum(m / s for s, m, _, _ in off_path)
                                                 / len(off_path), 3),
                "no_saving": sum(m == s for s, m, _, _ in off_path)},
            "median_of_merge_depth_over_stopping_time_for_those":
                round(ratios[len(ratios) // 2], 3),
            "of_those_merging_within_a_quarter_of_the_stopping_time":
                sum(r <= 0.25 for r in ratios),
            "of_those_merging_within_half_of_the_stopping_time": sum(r <= 0.5 for r in ratios),
            "of_those_within_a_quarter_the_ones_on_the_path_of_a_smaller_start":
                sum(m / s <= 0.25 for s, m, _, on in slow_rows if on),
            "by_stopping_time": bins,
            "starts_with_stopping_time_at_least_110": [
                {"n": n, "stopping_time": s, "merge_depth": m} for s, m, n, _ in slowest],
            "of_those_merging_within_16_steps": sum(m <= 16 for _, m, _, _ in slowest),
            "of_those_with_no_saving_at_all": sum(m == s for s, m, _, _ in slowest),
            "control_by_definition_up_to": 400}


def count_survivor_words(k: int) -> int:
    """How many survivor words of length k there are (no listing)."""
    layer = {0: 1}
    for length in range(1, k + 1):
        nxt = defaultdict(int)
        for s, ways in layer.items():
            for bit in (0, 1):
                if 3 ** (s + bit) > 1 << length:
                    nxt[s + bit] += ways
        layer = nxt
    return sum(layer.values())


def stopping_time_records(limit: int, kmax: int) -> list:
    """(n, stopping time) for each n from 27 to limit whose stopping time beats every smaller n."""
    start = np.arange(0, limit + 1, dtype=np.int64)
    cur = start.copy()
    stop = np.zeros(limit + 1, dtype=np.int64)
    for k in range(1, kmax + 1):
        assert cur.max() < 2 ** 61
        cur = np.where(cur % 2 == 0, cur // 2, (3 * cur + 1) // 2)
        newly = (stop == 0) & (cur < start)
        stop[newly] = k
    assert (stop[2:] > 0).all(), "kmax too small"
    best = np.maximum.accumulate(stop)
    is_record = np.zeros(limit + 1, dtype=bool)
    is_record[2:] = stop[2:] > best[1:-1]
    return [(int(n), int(stop[n])) for n in np.flatnonzero(is_record) if n >= 27]


def merge_depth_over_all_smaller_starts(n: int, stop: int) -> int:
    """The merge depth of n from its definition: every positive m < n is run, step by step."""
    first_index, x = {n: 0}, n
    for k in range(1, stop + 1):
        x = step(x, 1)
        first_index.setdefault(x, k)
    values = np.array(sorted(first_index), dtype=np.int64)
    cur = np.arange(1, n, dtype=np.int64)
    best = stop                      # m = T^stop(n) with no step of its own always serves
    for steps in range(stop):
        if steps >= best:
            break
        for y in np.unique(cur[np.isin(cur, values)]).tolist():
            best = min(best, max(first_index[y], steps))
        assert cur.max() < 2 ** 61
        cur = np.where(cur % 2 == 0, cur // 2, (3 * cur + 1) // 2)
    return best


def part_f_records(limit: int, kmax: int) -> list:
    return [{"n": n, "stopping_time": stop,
             "merge_depth": merge_depth_over_all_smaller_starts(n, stop)}
            for n, stop in stopping_time_records(limit, kmax)]


# ---------------------------------------------------------------------------------------
def checks_that_can_fail() -> dict:
    """Each checker is shown to say no on a case where no is the right answer."""
    # a number that has dropped is not a survivor; the all-ones word is
    assert is_survivor((1, 1, 1, 1)) and not is_survivor((1, 1, 0, 0))
    # 64t + 15 has the tie of S22 (with 64t + 14) and a steep certificate (32t + 7)
    n = 64 * 10 ** 6 + 15
    found = certificates(n, 6, 1)
    assert found["tie"] and found["tie"]["m"] == n - 1 and found["steep"]
    # the class of -1 has no certificate at all at this depth
    assert certificates(representative((1,) * 6, 0, 1), 6, 1) == {"steep": None, "tie": None}
    # decode refuses a carry that is not the carry of a word within the limits
    limits = [latest(i) for i in range(4)]
    good = carry((1, 1, 0, 1, 1))
    assert decode(good, 4, limits) == [0, 1, 3, 4] and decode(good + 2, 4, limits) is None
    # the brute-force list is not empty where pairs exist, so the comparison has content
    assert tying_pairs_by_brute_force(6, [0, 1] + [latest(i) + 3 for i in range(2, 6)])
    return {"all_said_no_where_they_should": True}


def main() -> None:
    kmax = KMAX
    t0 = time.time()

    controls = checks_that_can_fail()

    a_rows = part_a(kmax)
    for row in a_rows:
        d = row["depth"]
        # S22 applies its modulo-9 test at every depth; here it is a certificate of length 3,
        # so the two counts agree from depth 3 on (at depths 1 and 2 this sieve leaves 18).
        expected = S22_COUNTS[d - 1] if d >= 3 else 18
        assert row["left_by_steep_certificates"]["3x+1"] == expected
        assert row["left_by_steep_certificates"]["3x-1"] == expected
        assert row["the_two_sets_are_mirror_images"]
        assert row["struck_out_by_a_tie_alone"] == {"3x+1": 0, "3x-1": 0}
        assert row["classes_with_a_tie_certificate"]["3x-1"] == 0
    assert ([row["classes_with_a_tie_certificate"]["3x+1"] for row in a_rows]
            == [0, 0, 0, 0, 0, 27, 54, 81, 189, 324, 675, 1188, 1890, 3807])
    assert [row["survivor_words"] for row in a_rows][5::2] == [8, 19, 64, 226, 734]
    assert [row["classes"] for row in a_rows][5::2] == [216, 513, 1728, 6102, 19818]

    all_odd = all_odd_class(ALL_ODD_DEPTH)
    assert len(all_odd["residues_modulo_27_left_from_depth_3"]) == 15
    assert ([(r["digits"], r["depth"], r["classes_left"]) for r in all_odd["more_digits"]]
            == [(4, 6, 44), (4, 10, 44), (4, 20, 44), (5, 6, 132), (5, 10, 132), (5, 20, 132),
                (6, 6, 396), (6, 10, 392), (6, 20, 392)])
    assert len(all_odd["a_start_with_no_partner_at_all_within_the_depth"]) == ALL_ODD_DEPTH
    print("A all-odd word: 15 residues left at every depth to", ALL_ODD_DEPTH, flush=True)

    b_rows = part_b(KWORD)
    for row in b_rows:
        assert row["partners_that_are_survivor_words"] == 0
        d = row["depth"]
        if d <= 14:
            # S22's same-depth column: 15 residues modulo 27 pass the modulo-9 test
            up = row["survivor_words_with_a_partner_of_larger_carry"]
            down = row["survivor_words_with_a_partner_of_smaller_carry"]
            assert (row["survivor_words"] - up) * 15 == S22_SAME_DEPTH[1][d - 1]
            assert (row["survivor_words"] - down) * 15 == S22_SAME_DEPTH[-1][d - 1]
    assert ([row["survivor_words_with_a_partner_of_larger_carry"] for row in b_rows]
            == [0, 0, 0, 0, 0, 1, 2, 3, 7, 12, 25, 44, 70, 141, 246, 394, 789, 1391])
    assert all(row["survivor_words_with_a_partner_of_smaller_carry"] == 0 for row in b_rows)

    c = part_c(CAP)
    assert c["first_depth"] == 34 and c["new_pairs_by_meeting_depth"] == {34: 5, 35: 15, 36: 10}
    assert sum(row["pairs"] for row in c["control_loosened_limits"]) == 693
    first = [q for q in c["pairs"] if q["depth"] == 34]
    assert all(q["s"] == 22 and q["difference"] == 4 for q in first)
    # the five smaller starts of S8, modulo 2^34 (they follow the high words)
    s8 = [5348744187, 7435082747, 11843133435, 15231450875, 32437795835]
    assert (sorted(residue(word_from_positions(q["high"], 34), 1) for q in first)
            == sorted(n % 2 ** 34 for n in s8))
    # the high word shadows the loop of -5, the low word starts with a run of odd steps
    for q in first:
        assert word_from_positions(q["high"], 34)[:6] == (1, 1, 0, 1, 1, 0)
    runs = []
    for q in first:
        low = word_from_positions(q["low"], 34)
        runs.append(next(i for i, letter in enumerate(low) if not letter))
    assert sorted(runs) == [8, 10, 10, 10, 13]

    # the same question by plain enumeration: no tie below 34, the same five pairs at 34
    enum = ties_by_enumeration(ENUM_DEPTH)
    assert all(not row["groups_of_tying_words"] for row in enum[:33])
    groups = enum[33]["groups_of_tying_words"]
    assert all(g["odd_steps"] == 22 and len(g["carries"]) == 2 for g in groups)
    assert all(g["carries"][1] - g["carries"][0] == 4 * 3 ** 22 for g in groups)
    from_enumeration = sorted(
        tuple(sorted((-x * pow(3 ** 22, -1, 2 ** 34)) % 2 ** 34 for x in g["carries"]))
        for g in groups)
    from_search = sorted(
        tuple(sorted(residue(word_from_positions(q[side], 34), 1) for side in ("high", "low")))
        for q in first)
    assert from_enumeration == from_search and len(from_search) == 5
    print("C enumeration to depth", ENUM_DEPTH, "agrees:", from_enumeration, flush=True)

    d = part_d(c["pairs"], [34, 35, 36])
    assert ([(r["survivor_words_in_a_tie"], r["classes_struck_for_3x+1_only"],
              r["classes_struck_for_3x-1_only"]) for r in d["by_depth"]]
            == [(10, 30, 30), (40, 87, 93), (100, 129, 171)])
    assert ([(r["classes_struck_for_3x+1_only"], r["classes_struck_for_3x-1_only"])
             for r in d["by_digits_at_first_depth"]]
            == [(4, 4), (10, 10), (30, 30), (86, 86), (258, 258), (760, 758)])
    detail = d["by_depth"][0]["detail"]
    passes_mod_9 = [a for a in range(27) if a % 9 in (0, 1, 3, 6, 7)]
    assert sorted(len(row["low_left_by_steep"]) for row in detail) == [0, 0, 0, 15, 15]
    for row in detail:
        assert row["low_left_by_steep"] == row["high_left_by_steep"]
        assert row["low_left_by_steep"] in ([], passes_mod_9)
    assert sorted(row["high_residue"] for row in detail if row["low_left_by_steep"]) == [
        7435082747, 15257926651]
    six = d["by_digits_at_first_depth"][5]["residues_left_on_one_word_only"]
    assert sorted((x["high_residue"], x["residue_modulo_3^j"],
                   x["no_steep_certificate_on_the_word_with_the"]) for x in six) == [
        (7435082747, 180, "smaller carry"), (15257926651, 180, "smaller carry")]
    assert d["example_tie_3x+1"]["3x+1"]["n"] == 573023599916141566128913407
    assert (d["example_tie_3x+1"]["3x+1"]["n_modulo_2^34"],
            d["example_tie_3x+1"]["3x+1"]["n_modulo_27"]) == (15257926655, 0)
    assert d["example_tie_3x+1"]["3x-1"]["n"] == 573023599916141741771490309
    words_34 = count_survivor_words(34)
    assert words_34 == 151_917_636 == enum[33]["survivor_words"]
    assert count_survivor_words(14) == 734 and count_survivor_words(16) == 2114
    assert [row["survivor_words"] for row in enum[:14]] == [row["survivor_words"] for row in a_rows]

    e = part_e(S22_DEPTH)
    for row in e["rows"]:
        k = row["depth"]
        # the prediction: equal counts for the two signs at every depth below 34
        assert row["left_3x+1"] == row["left_3x-1"], row
        if k <= 14:
            assert row["left_3x+1"] == S22_COUNTS[k - 1]
            assert row["equal_depth_only_3x+1"] == S22_SAME_DEPTH[1][k - 1]
            assert row["equal_depth_only_3x-1"] == S22_SAME_DEPTH[-1][k - 1]
        if 3 <= k <= kmax:
            assert row["left_3x+1"] == a_rows[k - 1]["left_by_steep_certificates"]["3x+1"]
    assert ([e["rows"][k - 1]["left_3x+1"] for k in (16, 18, 20, 22)]
            == [20445, 69000, 238050, 782640])
    assert ([(r["depth"], r["survivor_words"], r["left_3x+1"], r["share_of_survivor_classes_left"],
              r["share_removed_beyond_the_modulo_9_test"]) for r in e["rows"][11:]]
            == [(12, 226, 2160, 0.354, 0.3628), (13, 367, 3630, 0.3663, 0.3406),
                (14, 734, 6540, 0.33, 0.406), (15, 1295, 12030, 0.3441, 0.3807),
                (16, 2114, 20445, 0.3582, 0.3553), (17, 4228, 37485, 0.3284, 0.4089),
                (18, 7495, 69000, 0.341, 0.3863), (19, 14990, 126945, 0.3137, 0.4354),
                (20, 27328, 238050, 0.3226, 0.4193), (21, 46611, 422205, 0.3355, 0.3961),
                (22, 93222, 782640, 0.3109, 0.4403)])
    # S22's equal-depth rows against the ties of part B: exact for both maps to depth 17, and
    # at depth 18 its second equal-depth rule (same length, more odd steps) strikes 36 more
    # classes for 3x - 1
    for row in b_rows[5:]:
        k = row["depth"]
        words = e["rows"][k - 1]["survivor_words"]
        up = row["survivor_words_with_a_partner_of_larger_carry"]
        assert (words - up) * 15 == e["rows"][k - 1]["equal_depth_only_3x+1"], k
        assert words * 15 - e["rows"][k - 1]["equal_depth_only_3x-1"] == (36 if k == 18 else 0), k
    assert e["S22_code_with_four_digits"] == {
        "run_depth_6_row_6": {"1": 315, "-1": 315}, "run_depth_7_row_6": 308,
        "definition_depth_6": 308}
    print("E", [(r["depth"], r["left_3x+1"], r["share_of_survivor_classes_left"])
               for r in e["rows"] if r["depth"] % 2 == 0], flush=True)

    f = part_f(F_LIMIT, F_KMAX)
    assert ([(r["n"], r["stopping_time"], r["merge_depth"]) for r in f["records_of_stopping_time"]]
            == [(2, 1, 1), (3, 4, 4), (7, 7, 7), (27, 59, 59), (703, 81, 81), (10087, 105, 72),
                (35655, 135, 135), (270271, 164, 161)])
    assert f["records_of_merge_depth"][-1] == {"n": 270271, "stopping_time": 164,
                                               "merge_depth": 161}
    # Beyond the range: the record holders to 1,200,000 by a second method (every smaller
    # start run).  It must agree with the table above where the two overlap.
    f["record_holders_of_the_stopping_time_to"] = F_RECORDS_LIMIT
    f["record_holders_from_27"] = part_f_records(F_RECORDS_LIMIT, F_RECORDS_KMAX)
    assert ([(r["n"], r["stopping_time"], r["merge_depth"]) for r in f["record_holders_from_27"]]
            == [(27, 59, 59), (703, 81, 81), (10087, 105, 72), (35655, 135, 135),
                (270271, 164, 161), (362343, 165, 165), (381727, 173, 9), (626331, 176, 166),
                (1027431, 183, 183), (1126015, 224, 67)])
    assert ([r for r in f["record_holders_from_27"] if r["n"] <= F_LIMIT]
            == [r for r in f["records_of_stopping_time"] if r["n"] >= 27])
    assert (f["starts_with_stopping_time_at_least_20"], f["of_those_with_no_saving"],
            f["mean_of_merge_depth_over_stopping_time_for_those"]) == (8576, 1428, 0.411)
    assert (f["median_of_merge_depth_over_stopping_time_for_those"],
            f["of_those_merging_within_a_quarter_of_the_stopping_time"],
            f["of_those_merging_within_half_of_the_stopping_time"]) == (0.25, 4312, 5448)
    assert f["of_those_within_a_quarter_the_ones_on_the_path_of_a_smaller_start"] == 3894
    assert f["of_those_on_the_path_of_a_smaller_start"] == {
        "starts": 3975, "mean_of_merge_over_stop": 0.064}
    assert f["of_those_not_on_such_a_path"] == {
        "starts": 4601, "mean_of_merge_over_stop": 0.711, "no_saving": 1428}
    assert ([(b["stopping_time"][0], b["starts"], b["mean_of_merge_over_stop"],
              b["median_of_merge_over_stop"], b["no_saving"]) for b in f["by_stopping_time"]]
            == [(20, 5004, 0.433, 0.333, 877), (30, 1669, 0.387, 0.219, 243),
                (40, 1353, 0.38, 0.175, 220), (60, 369, 0.354, 0.115, 58),
                (80, 125, 0.362, 0.111, 19), (100, 53, 0.354, 0.081, 10),
                (130, 3, 0.695, 0.982, 1)])
    assert (len(f["starts_with_stopping_time_at_least_110"]),
            f["of_those_merging_within_16_steps"], f["of_those_with_no_saving_at_all"]) == (24, 13, 5)
    slowest = {r["n"]: (r["stopping_time"], r["merge_depth"])
               for r in f["starts_with_stopping_time_at_least_110"]}
    assert slowest[288615] == (153, 16) and slowest[56255] == (124, 1)
    print("F", {k: v for k, v in f.items() if not k.startswith("records")}, flush=True)

    out = {"controls": controls, "A_direct_sieve": a_rows, "A_all_odd_word": all_odd,
           "B_ties_between_words": b_rows,
           "C_survivor_words_that_tie": c,
           "C_control_by_enumeration": [{"depth": row["depth"],
                                         "survivor_words": row["survivor_words"],
                                         "groups_of_tying_words": row["groups_of_tying_words"]}
                                        for row in enum],
           "D_classes_the_signs_treat_differently": d,
           "E_S22_tables_run_deeper": e, "F_merge_depth_at_finite_height": f,
           "survivor_words_of_length_34": words_34,
           "seconds": round(time.time() - t0, 1)}
    path = slib.save_json("s25_the_sign_in_the_sieve", out)
    print(json.dumps({"first_depth": c["first_depth"],
                      "new_pairs_by_meeting_depth": c["new_pairs_by_meeting_depth"],
                      "by_depth": [{k: v for k, v in row.items() if k != "detail"}
                                   for row in d["by_depth"]],
                      "example": d["example_tie_3x+1"],
                      "survivor_words_of_length_34": words_34,
                      "seconds": out["seconds"]}, indent=1))
    print("all checks passed;", path)


if __name__ == "__main__":
    main()
