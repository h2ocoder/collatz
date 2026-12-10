"""The Collatz tree: every orbit at once, with 1 at the root.

Reverse every arrow of the Collatz map and the orbits fit together into one
graph. Node n has

- the child 2n, always (undo a halving), and
- the child (n - 1)/3 when n = 4 (mod 6) (undo a 3x+1 step; the child is odd).

The one exception is n = 4, whose second child would be 1 itself. That is the
cycle 1 -> 4 -> 2 -> 1, cut here so the graph is a tree. The depth of n in the
tree is its total stopping time, and the path from n to the root is its orbit.

Nothing in this module assumes the conjecture. It builds what can be reached
from 1 (by depth) or walks orbits that are known to end (by value).

Three views are provided:

- the full tree (`children`, `parent`, `level`, `tree_by_depth`, `tree_by_value`);
- the odd tree, which keeps only odd numbers and joins each to the next odd
  number on its orbit (`odd_children`, `odd_parent`, `siblings`);
- the tree as an address book (`tree_address`, `tree_signature`).

On top of those: where two orbits join (`merge_point`, `kinship`,
`tree_distance`), how many orbits pass through a node (`traffic`), the pattern
of branches above a node (`shape_above`), and the numbers that lie on no other
orbit from below a bound (`seeds`).

Prior art: the tree and its level counts are classical (OEIS A005186; Lagarias
and Weiss 1992; Applegate and Lagarias 1995; Wirsching, LNM 1681). The address
is the orbit formula of Boehm and Sontacchi 1978 read backwards.

Notes: research/collatz-tree-and-orbit-properties/
"""

from __future__ import annotations

from typing import Iterable

import numpy as np
import pandas as pd

from .core import collatz_step, orbit, syracuse_step, total_stopping_time, v2

__all__ = [
    "parent",
    "children",
    "depth",
    "path_to_root",
    "levels",
    "level",
    "level_sizes",
    "tree_by_depth",
    "tree_by_value",
    "depth_table",
    "odd_parent",
    "odd_children",
    "siblings",
    "is_odd_leaf",
    "tree_address",
    "from_address",
    "tree_signature",
    "from_signature",
    "signature_table",
    "merge_point",
    "coalescence",
    "kinship",
    "tree_distance",
    "kinship_table",
    "traffic",
    "entry_odd",
    "shape_above",
    "shape_leaves",
    "seeds",
    "lowest_ancestor",
]


def _check_positive(n):
    if n <= 0:
        raise ValueError("n must be a positive integer")


# ---------------------------------------------------------------------------
# One step backwards and forwards
# ---------------------------------------------------------------------------

def parent(n):
    """The next value on the orbit of n, or None for the root.

    Example: parent(5) = 16, parent(16) = 8, parent(1) = None.
    """
    _check_positive(n)
    return None if n == 1 else collatz_step(n)


def children(n):
    """The numbers one step above n in the tree: its Collatz preimages.

    Always 2n. Also (n - 1)/3 when n = 4 (mod 6), except at n = 4, where that
    value is the root.

    Example: children(16) = [32, 5], children(5) = [10], children(4) = [8].
    """
    _check_positive(n)
    out = [2 * n]
    if n % 6 == 4 and n != 4:
        out.append((n - 1) // 3)
    return out


def depth(n):
    """Level of n in the tree = steps from n to 1 (total stopping time).

    Example: depth(1) = 0, depth(27) = 111.
    """
    return total_stopping_time(n)


def path_to_root(n):
    """The path from n down to the root. This is the orbit of n."""
    return orbit(n)


# ---------------------------------------------------------------------------
# Levels
# ---------------------------------------------------------------------------

def levels(max_depth):
    """Yield (d, sorted members of level d) for d = 0 .. max_depth.

    Level d is every integer whose orbit takes exactly d steps to reach 1.
    Built from the root, so it is exact with no bound on the size of n.
    """
    current = [1]
    yield 0, current
    for d in range(1, max_depth + 1):
        nxt = []
        for a in current:
            nxt.extend(children(a))
        current = sorted(nxt)
        yield d, current


def level(d):
    """Sorted list of every integer at depth d.

    Example: level(5) = [5, 32], level(7) = [3, 20, 21, 128].
    """
    if d < 0:
        raise ValueError("depth must be >= 0")
    members = [1]
    for _, members in levels(d):
        pass
    return members


def level_sizes(max_depth):
    """Number of integers at each depth 0 .. max_depth (OEIS A005186).

    Example: level_sizes(9) = [1, 1, 1, 1, 1, 2, 2, 4, 4, 6].
    """
    return [len(members) for _, members in levels(max_depth)]


def tree_by_depth(max_depth):
    """The whole tree down to a depth, as a table.

    Columns: n, parent, depth, branch. `branch` says how n hangs off its
    parent: "double" (n = 2 * parent), "odd" (n = (parent - 1)/3) or "root".
    The root's parent is 0.
    """
    rows = []
    for d, members in levels(max_depth):
        for n in members:
            if n == 1:
                rows.append((1, 0, 0, "root"))
            else:
                rows.append((n, collatz_step(n), d, "odd" if n % 2 else "double"))
    return pd.DataFrame(rows, columns=["n", "parent", "depth", "branch"])


_DEPTHS = np.zeros(2, dtype=np.int32)  # _DEPTHS[n] = depth of n, grown on demand


def depth_table(limit):
    """Depths of 0 .. limit as a numpy array (index 0 is unused and holds 0).

    Cached and grown on demand, so repeated calls are cheap.
    """
    global _DEPTHS
    if limit < len(_DEPTHS):
        return _DEPTHS[: limit + 1]
    old = len(_DEPTHS)
    table = _DEPTHS.tolist() + [0] * (limit + 1 - old)
    for n in range(max(old, 2), limit + 1):
        m, steps = n, 0
        while m >= n:
            m = m >> 1 if m % 2 == 0 else 3 * m + 1
            steps += 1
        table[n] = steps + table[m]
    _DEPTHS = np.array(table, dtype=np.int32)
    return _DEPTHS


def tree_by_value(limit):
    """Every integer 1 .. limit with its place in the tree, as a table.

    Columns: n, parent, depth, branch. The parent of a node may exceed
    `limit`: the tree on 1 .. limit alone is not connected.
    """
    _check_positive(limit)
    depths = depth_table(limit)
    n = np.arange(1, limit + 1, dtype=np.int64)
    par = np.where(n % 2 == 0, n // 2, 3 * n + 1)
    par[0] = 0
    branch = np.where(n % 2 == 0, "double", "odd").astype(object)
    branch[0] = "root"
    return pd.DataFrame({"n": n, "parent": par, "depth": depths[1:].astype(np.int64), "branch": branch})


# ---------------------------------------------------------------------------
# The odd tree
# ---------------------------------------------------------------------------

def odd_parent(m):
    """The next odd number on the orbit of odd m (the Syracuse step).

    Example: odd_parent(7) = 11, odd_parent(5) = 1.
    """
    return syracuse_step(m)


def is_odd_leaf(m):
    """True when no odd number leads to m in one odd step: m is a multiple of 3.

    3x + 1 is never a multiple of 3, and halving cannot make it one.
    """
    if m <= 0 or m % 2 == 0:
        raise ValueError("m must be a positive odd integer")
    return m % 3 == 0


def odd_children(m, count=None, below=None):
    """Odd numbers whose next odd value is m, in increasing order.

    They are (m * 2^k - 1)/3 for k = 1, 3, 5, ... when m = 2 (mod 3), for
    k = 2, 4, 6, ... when m = 1 (mod 3), and there are none when 3 divides m.
    The list is infinite, so give `count` (how many) or `below` (a strict
    upper bound), or both. The root's own k = 2 solution, 1 itself, is left out.

    Example: odd_children(1, count=3) = [5, 21, 85]
    Example: odd_children(5, count=3) = [3, 13, 53]
    Example: odd_children(3, count=3) = []
    """
    if m <= 0 or m % 2 == 0:
        raise ValueError("m must be a positive odd integer")
    if count is None and below is None:
        raise ValueError("give count or below: the list of odd children is infinite")
    out = []
    if m % 3 == 0:
        return out
    k = 1 if m % 3 == 2 else 2
    while count is None or len(out) < count:
        c = (m * (1 << k) - 1) // 3
        k += 2
        if c == m == 1:
            continue
        if below is not None and c >= below:
            break
        out.append(c)
    return out


def siblings(n, count):
    """The first `count` odd numbers sharing n's odd parent, smallest first.

    Each is 4 times the one before, plus 1.

    The root is the one exception. The odd step sends 1 to itself, and the
    tree cuts that loop, so `siblings(1, count)` lists the other numbers that
    step to 1 (5, 21, 85, ...) without 1.

    Example: siblings(13, count=4) = [3, 13, 53, 213]
    """
    return odd_children(odd_parent(n), count=count)


# ---------------------------------------------------------------------------
# Addresses
# ---------------------------------------------------------------------------

def tree_address(n):
    """Where n sits in the tree: (exponents, tail).

    `exponents` is the route from 1 up to the odd part of n in the odd tree:
    start at 1 and, for each exponent k in turn, move to (m * 2^k - 1)/3.
    `tail` is the number of doublings from that odd part up to n. For odd n
    the exponents are `alpha_sequence(n)` reversed.

    Example: tree_address(7) = ((4, 3, 2, 1, 1), 0)   # 1 -> 5 -> 13 -> 17 -> 11 -> 7
    Example: tree_address(12) = ((4, 1), 2)           # 1 -> 5 -> 3, then 3 -> 6 -> 12
    """
    _check_positive(n)
    tail = v2(n)
    m = n >> tail
    exponents = []
    while m != 1:
        k = v2(3 * m + 1)
        exponents.append(k)
        m = (3 * m + 1) >> k
    return tuple(reversed(exponents)), tail


def from_address(exponents, tail=0):
    """The number at a tree address. Inverse of `tree_address`.

    Raises ValueError when the route does not exist: a step whose result is
    not a whole number, or one that lands back on the root.

    Example: from_address((4, 3, 2, 1, 1)) = 7
    """
    m = 1
    for k in exponents:
        top = m * (1 << k) - 1
        if k < 1 or top % 3 != 0 or top // 3 == m == 1:
            raise ValueError(f"no odd child of {m} with exponent {k}")
        m = top // 3
    return m << tail


def tree_signature(n):
    """(depth, rank): the level of n, and how many smaller numbers share it.

    A second address for every integer, beside Dropping Genus and Stopping
    Signature. Rank counts from 0 at the smallest member of the level.

    Example: tree_signature(5) = (5, 0), tree_signature(32) = (5, 1)
    """
    _check_positive(n)
    depths = depth_table(n)
    d = int(depths[n])
    return d, int(np.count_nonzero(depths[1:n] == d))


def from_signature(d, rank, search_limit=1 << 24):
    """The integer with tree signature (d, rank). Inverse of `tree_signature`.

    Searches 1 .. 2^j for growing j. Level d has only finitely many members
    (its size is `level_sizes`), so a rank past the end raises ValueError, as
    does one whose answer lies above `search_limit`.

    Example: from_signature(5, 1) = 32
    """
    if d < 0 or rank < 0:
        raise ValueError("depth and rank must be >= 0")
    bound = 1024
    while True:
        bound = min(bound, search_limit)
        members = np.flatnonzero(depth_table(bound)[1:] == d) + 1
        if rank < len(members):
            return int(members[rank])
        if bound >= search_limit or bound >= (1 << d):  # 2^d is the largest member of level d
            raise ValueError(f"no integer with signature ({d}, {rank}) up to {bound}")
        bound *= 4


def signature_table(limit):
    """Tree signature of every integer 1 .. limit. Columns: n, depth, rank."""
    _check_positive(limit)
    df = pd.DataFrame({"n": np.arange(1, limit + 1), "depth": depth_table(limit)[1:].astype(np.int64)})
    df["rank"] = df.groupby("depth").cumcount()
    return df


# ---------------------------------------------------------------------------
# Where two orbits join
# ---------------------------------------------------------------------------

def coalescence(a, b):
    """(merge point, steps from a, steps from b).

    The merge point is the first value the two orbits share. From there on
    they are the same orbit.

    Example: coalescence(12, 13) = (10, 3, 3)   # 12 -> 6 -> 3 -> 10 and 13 -> 40 -> 20 -> 10
    """
    pa, pb = orbit(a), orbit(b)
    i, j = len(pa) - 1, len(pb) - 1
    while i > 0 and j > 0 and pa[i - 1] == pb[j - 1]:
        i -= 1
        j -= 1
    return pa[i], i, j


def merge_point(a, b):
    """The first value on both orbits: the nearest common descendant in the tree.

    Example: merge_point(12, 13) = 10, merge_point(4, 5) = 4.
    """
    return coalescence(a, b)[0]


def kinship(a, b):
    """Depth of the merge point: how much of the road to 1 the two share.

    Example: kinship(12, 13) = 6, kinship(n, 2n) = depth(n).
    """
    pa, pb = orbit(a), orbit(b)
    shared = 0
    for x, y in zip(reversed(pa), reversed(pb)):
        if x != y:
            break
        shared += 1
    return shared - 1


def tree_distance(a, b):
    """Steps from a to the merge point plus steps from b: distance in the tree.

    Example: tree_distance(12, 13) = 6, tree_distance(n, 2n) = 1.
    """
    _, i, j = coalescence(a, b)
    return i + j


def kinship_table(numbers: Iterable[int]):
    """Square table of kinship for a list of numbers (rows and columns = numbers)."""
    numbers = list(numbers)
    paths = {n: orbit(n)[::-1] for n in numbers}
    data = np.zeros((len(numbers), len(numbers)), dtype=np.int64)
    for i, a in enumerate(numbers):
        pa = paths[a]
        for j in range(i, len(numbers)):
            pb = paths[numbers[j]]
            shared = 0
            for x, y in zip(pa, pb):
                if x != y:
                    break
                shared += 1
            data[i, j] = data[j, i] = shared - 1
    return pd.DataFrame(data, index=numbers, columns=numbers)


# ---------------------------------------------------------------------------
# Traffic
# ---------------------------------------------------------------------------

def traffic(limit, return_big=False):
    """How many starting numbers 1 .. limit have each node on their orbit.

    Returns an array t with t[n] = number of starts s <= limit whose orbit
    passes through n (a start passes through itself), for n = 1 .. limit.
    With return_big=True, also a dict for the nodes above `limit` that some
    orbit visits.

    Method: handle nodes from the deepest up, so a node's count is complete
    before it is handed to the next node down. Counts are carried through
    values above `limit` straight away.

    Example: traffic(100)[1] = 100, traffic(100)[2] = 99, traffic(100)[16] = 96.
    """
    _check_positive(limit)
    depths = depth_table(limit)
    order = np.argsort(-depths[1:], kind="stable") + 1
    small = [0] * (limit + 1)
    for n in range(1, limit + 1):
        small[n] = 1
    big = {}
    for n in order.tolist():
        if n == 1:
            continue
        w = small[n]
        x = n >> 1 if n % 2 == 0 else 3 * n + 1
        while x > limit:
            big[x] = big.get(x, 0) + w
            x = x >> 1 if x % 2 == 0 else 3 * x + 1
        small[x] += w
    result = np.array(small, dtype=np.int64)
    return (result, big) if return_big else result


def entry_odd(n):
    """The last odd number above 1 on the orbit of n, or None if there is none.

    It is where the orbit enters its final run of halvings, and it is always
    of the form (4^j - 1)/3: 5, 21, 85, 341, ...

    Example: entry_odd(27) = 5, entry_odd(170) = 85, entry_odd(8) = None.
    """
    _check_positive(n)
    last = None
    while n != 1:
        if n % 2:
            last = n
            n = 3 * n + 1
        else:
            n >>= 1
    return last


# ---------------------------------------------------------------------------
# The pattern of branches above a node
# ---------------------------------------------------------------------------

_LEAF = ("leaf",)


def shape_above(a, k, halved=False):
    """The pattern of branches in the k levels above a, as nested tuples.

    A node is the tuple of its children's shapes, doubling child first; the
    top level is ("leaf",). The pure local rule is used with no exception at
    4, so the result depends on a only through a residue.

    halved=False: the plain map. Children 2a, and (a - 1)/3 if a = 4 (mod 6).
    halved=True: the halved map T (odd n goes to (3n+1)/2). Children 2a, and
    (2a - 1)/3 if a = 2 (mod 3). Then the shape depends only on a mod 3^k
    (Applegate and Lagarias 1995).

    Example: shape_above(16, 1) = (("leaf",), ("leaf",))
    """
    _check_positive(a)
    if k == 0:
        return _LEAF
    kids = [shape_above(2 * a, k - 1, halved)]
    if halved:
        if a % 3 == 2:
            kids.append(shape_above((2 * a - 1) // 3, k - 1, halved))
    elif a % 6 == 4:
        kids.append(shape_above((a - 1) // 3, k - 1, halved))
    return tuple(kids)


def shape_leaves(shape):
    """Number of nodes on the top level of a shape."""
    if shape == _LEAF:
        return 1
    return sum(shape_leaves(s) for s in shape)


# ---------------------------------------------------------------------------
# Seeds
# ---------------------------------------------------------------------------

def seeds(limit):
    """The numbers 1 .. limit that lie on the orbit of no other number 1 .. limit.

    They are the smallest set of starting points whose orbits cover 1 .. limit.
    Related to the pure numbers of OEIS A061641 (on no orbit of a *smaller*
    number); a seed must also be missed by every larger number up to the limit.

    Example: seeds(12) = [9, 12]   # 7 lies on the orbit of 9
    """
    _check_positive(limit)
    covered = bytearray(limit + 1)
    for s in range(2, limit + 1):
        m = s
        while m != 1:
            m = m >> 1 if m % 2 == 0 else 3 * m + 1
            if m <= limit:
                if covered[m]:
                    break
                covered[m] = 1
    return [n for n in range(1, limit + 1) if not covered[n]]


def lowest_ancestor(limit):
    """L(n) for n = 0 .. limit, as an array: the smallest number other than n whose orbit passes through n.

    It is the lowest point of the tree above n. L(n) <= 2n, because 2n steps
    to n. Two notions fall out of it:

      n is pure (on the orbit of no smaller number, OEIS A061641)  <=>  L(n) > n
      n is a seed for N                                            <=>  L(n) > N

    so `seeds(N)` is the set of n <= N with L(n) > N. (At n = 2 this differs
    from OEIS, which lets the orbit of 1 run round the loop 1, 4, 2.)
    Index 0 is unused and holds 0.

    Example: lowest_ancestor(7)[1:] = [2, 3, 6, 3, 3, 12, 9]
    """
    _check_positive(limit)
    low = np.zeros(limit + 1, dtype=np.int64)
    for s in range(2, 2 * limit + 1):          # L(n) <= 2n, so starts up to 2 * limit are enough
        m = s
        while m != 1:
            m = m >> 1 if m % 2 == 0 else 3 * m + 1
            if m <= limit:
                if low[m]:
                    break                      # the rest of this orbit was claimed by a smaller start
                low[m] = s
    return low
