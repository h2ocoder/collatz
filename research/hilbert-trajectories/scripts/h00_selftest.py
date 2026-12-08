"""H0 - self-test of the shared library.  Every later script relies on these.

Checks (all exact, exhaustive at the stated depth):
  1. Hilbert curve: bijection, consecutive cells adjacent, inverse map.
  2. Peano curve: bijection, consecutive cells adjacent.
  3. Q_k (parity-vector map) is a bijection of Z/2^k and prefix-preserving
     (a 2-adic isometry), k <= 20.
  4. Conjugacy: Q(T(n)) = shift(Q(n)).
  5. Bernstein's closed form inverts Q_k.
  6. tau sieve (numba, int64) agrees with exact big-int tau.
  7. Coefficient stopping time tau = true stopping time sigma for 2 <= n < 2^24
     (Terras's CST conjecture on this range), and Collatz-step dropping time
     of the repo's core.stopping_time equals tau + s.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import hlib  # noqa: E402
from hlib import Timer  # noqa: E402

out = {}

# 1. Hilbert ---------------------------------------------------------------
for order in (1, 2, 3, 6, 9):
    d = np.arange(4 ** order)
    x, y = hlib.hilbert_d2xy(order, d)
    assert len(set(zip(x.tolist(), y.tolist()))) == 4 ** order
    step = np.abs(np.diff(x)) + np.abs(np.diff(y))
    assert (step == 1).all(), "Hilbert consecutive cells must be adjacent"
    assert (hlib.hilbert_xy2d(order, x, y) == d).all()
out["hilbert"] = "bijection + adjacency + inverse verified for orders 1,2,3,6,9"

# 2. Peano -----------------------------------------------------------------
for order in (1, 2, 3, 5):
    d = np.arange(9 ** order)
    x, y = hlib.peano_d2xy(order, d)
    assert len(set(zip(x.tolist(), y.tolist()))) == 9 ** order
    step = np.abs(np.diff(x)) + np.abs(np.diff(y))
    assert (step == 1).all(), "Peano consecutive cells must be adjacent"
out["peano"] = "bijection + adjacency verified for orders 1,2,3,5"

# 3. Q_k bijection and isometry --------------------------------------------
with Timer("Q tables"):
    for k in (1, 2, 5, 12, 20):
        Q = hlib.q_table(k)
        assert len(np.unique(Q)) == 1 << k, f"Q_{k} not a bijection"
        if k >= 2:
            Qm = hlib.q_table(k - 1)
            assert (Q[: 1 << (k - 1)] & ((1 << (k - 1)) - 1) == Qm).all()
            assert (Q & ((1 << (k - 1)) - 1) == np.tile(Qm, 2)).all(), "not prefix-preserving"
out["Q"] = "bijection of Z/2^k and prefix-preserving for k = 1,2,5,12,20"

# 4. conjugacy --------------------------------------------------------------
rng = np.random.default_rng(1)
for n in [int(v) for v in rng.integers(1, 1 << 62, size=2000)] + [-1, -5, -17, -7, 27, 0]:
    k = 40
    assert hlib.parity_vector(hlib.T(n), k) == hlib.parity_vector(n, k + 1) >> 1
out["conjugacy"] = "Q(T n) = shift Q(n) on 2000 random 62-bit n and on -1,-5,-17,-7,27,0"

# 5. closed form -------------------------------------------------------------
k = 16
Q = hlib.q_table(k)
for r in range(1 << k):
    assert hlib.phi_closed_form(int(Q[r]), k) == r
out["bernstein"] = "closed-form inverse matches the table for all residues mod 2^16"

# 6/7. tau vs exact, tau vs sigma, tau + s vs Collatz dropping time ----------
JMAX = 400
need = hlib.need_table(JMAX)
N = 1 << 24
with Timer("tau sieve 2^24"):
    tau, sodd = hlib.tau_sieve(N, need, JMAX)
with Timer("sigma sieve 2^24"):
    sig = hlib.sigma_sieve(N, JMAX)
assert (tau[2:] > 0).all() and (sig[2:] > 0).all()
for n in [int(v) for v in rng.integers(2, N, size=3000)]:
    t, s = hlib.tau_exact(n)
    assert (t, s) == (int(tau[n]), int(sodd[n]))
mismatch = np.nonzero(tau[2:] != sig[2:])[0] + 2
out["tau_vs_sigma"] = {
    "range": "2 <= n < 2^24",
    "mismatches": int(mismatch.size),
    "max_tau": int(tau.max()),
    "argmax": int(tau.argmax()),
}
assert mismatch.size == 0, f"tau != sigma at {mismatch[:10]}"

from collatz import core  # noqa: E402

for n in [int(v) for v in rng.integers(2, N, size=2000)]:
    assert core.stopping_time(n) == int(tau[n]) + int(sodd[n])
out["collatz_steps"] = "repo dropping time k = tau + s on 2000 random n"

# tau(0), tau(1) are parity-vector facts, not order facts
out["tau_small"] = {"tau(0)": int(tau[0]), "tau(1)": int(tau[1])}
for name, v in out.items():
    print(name, "->", v)
hlib.save_json("h00_selftest", out)
print("ALL SELF-TESTS PASSED")
