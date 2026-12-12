"""Planar polygon geometry for the 'lattice cycle polygons as noble faces' study (scripts/noble).

A cycle of a lattice map is read as a closed polygon: vertices = the expansion inputs in orbit order.
This module measures such a polygon.  Nothing here is Collatz-specific.

  fourier_fit(zs)      least-squares best regular star polygon {e/k}: with omega = exp(2 pi i / e) the model
                       z_j = c + A omega^{k j} is linear in (c, A) and, because the columns omega^{k j} are
                       orthogonal, the solution is the DFT: c = Z_0, A = Z_k, Z_k = (1/e) sum_j z_j omega^{-k j};
                       the residual is sqrt(sum_{m not in {0,k}} |Z_m|^2) (Parseval).  k* = argmax_{k != 0} |Z_k|.
  winding(zs, c)       sum of signed angle increments about c, / 2 pi  (integer for a closed polygon avoiding c)
  crossings(pts)       number of properly crossing pairs of non-adjacent edges (exact integer arithmetic),
                       and the number of improper contacts (touching / collinear overlap)
  shape(pts)           'point' | 'digon' | 'convex' | 'simple-nonconvex' | 'crossed' | 'degenerate'
  stabiliser(...)      elements of a finite point group fixing the vertex SET, and those fixing the POLYGON
                       (cyclic vertex sequence up to rotation and reversal); orbit counts for transitivity.
"""
from __future__ import annotations
import math
import numpy as np


def fourier_fit(zs):
    """zs: 1-d complex array (e vertices in orbit order).  Returns a dict:
    e, center, k (0 < k < e, mode of largest amplitude), w (k folded to (-e/2, e/2]), radius |Z_k|, phase,
    rms (residual rms per vertex), rms_over_r, fit (fitted vertices), amps (|Z_m| for all m)."""
    zs = np.asarray(zs, dtype=complex); e = len(zs)
    Z = np.fft.fft(zs) / e                      # Z[m] = (1/e) sum_j z_j exp(-2 pi i m j / e)
    amps = np.abs(Z)
    if e == 1:
        return dict(e=1, center=complex(zs[0]), k=0, w=0, radius=0.0, phase=0.0, rms=0.0, rms_over_r=float("nan"),
                    fit=zs.copy(), amps=amps)
    a = amps.copy(); a[0] = -1.0
    k = int(np.argmax(a)); r = float(amps[k])
    resid2 = float(np.sum(amps ** 2) - amps[0] ** 2 - amps[k] ** 2)
    rms = math.sqrt(max(resid2, 0.0))
    w = k if 2 * k <= e else k - e
    j = np.arange(e)
    fit = Z[0] + Z[k] * np.exp(2j * math.pi * k * j / e)
    return dict(e=e, center=complex(Z[0]), k=k, w=int(w), radius=r, phase=float(np.angle(Z[k])), rms=rms,
                rms_over_r=(rms / r if r > 0 else float("nan")), fit=fit, amps=amps)


def winding(zs, center):
    """(winding number as float, max |deviation from integer|) of the closed polygon zs about center;
    None if a vertex coincides with the center."""
    zs = np.asarray(zs, dtype=complex); v = zs - center
    if np.any(np.abs(v) == 0): return None
    ang = np.angle(np.roll(v, -1) / v)         # signed increments in (-pi, pi]
    tot = float(np.sum(ang)) / (2 * math.pi)
    return tot


def _orient(ax, ay, bx, by, cx, cy):
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)


def crossings(pts, max_e=6000):
    """pts: list of integer (x, y).  Returns (proper, improper) counts over pairs of NON-adjacent edges,
    or (None, None) if e > max_e.  Exact int64 arithmetic."""
    e = len(pts)
    if e < 4: return 0, 0
    if e > max_e: return None, None
    P = np.asarray(pts, dtype=np.int64); Q = np.roll(P, -1, axis=0)
    ax, ay, bx, by = P[:, 0], P[:, 1], Q[:, 0], Q[:, 1]
    proper = 0; improper = 0
    for i in range(e):
        # edges j with j >= i + 2, excluding the pair (0, e-1)
        j0 = i + 2; j1 = e if i > 0 else e - 1
        if j0 >= j1: continue
        cx, cy, dx, dy = ax[j0:j1], ay[j0:j1], bx[j0:j1], by[j0:j1]
        d1 = _orient(cx, cy, dx, dy, ax[i], ay[i]); d2 = _orient(cx, cy, dx, dy, bx[i], by[i])
        d3 = _orient(ax[i], ay[i], bx[i], by[i], cx, cy); d4 = _orient(ax[i], ay[i], bx[i], by[i], dx, dy)
        s1 = np.sign(d1) * np.sign(d2); s2 = np.sign(d3) * np.sign(d4)
        prop = (s1 < 0) & (s2 < 0)
        proper += int(np.count_nonzero(prop))
        # improper: some orientation zero and the corresponding point lies within the other segment's bbox
        def on_seg(px, py, qx, qy, rx, ry):
            return (np.minimum(px, qx) <= rx) & (rx <= np.maximum(px, qx)) & (np.minimum(py, qy) <= ry) & (ry <= np.maximum(py, qy))
        imp = (~prop) & (((d1 == 0) & on_seg(cx, cy, dx, dy, ax[i], ay[i])) | ((d2 == 0) & on_seg(cx, cy, dx, dy, bx[i], by[i]))
                         | ((d3 == 0) & on_seg(ax[i], ay[i], bx[i], by[i], cx, cy)) | ((d4 == 0) & on_seg(ax[i], ay[i], bx[i], by[i], dx, dy)))
        improper += int(np.count_nonzero(imp))
    return proper, improper


def shape(pts):
    """Classify the closed polygon through the integer points pts (orbit order)."""
    e = len(pts)
    if e == 1: return "point"
    if e == 2: return "digon"
    if len(set(map(tuple, pts))) < e: return "degenerate"
    P = np.asarray(pts, dtype=np.int64); A = np.roll(P, -1, axis=0); B = np.roll(P, -2, axis=0)
    turn = (A[:, 0] - P[:, 0]) * (B[:, 1] - A[:, 1]) - (A[:, 1] - P[:, 1]) * (B[:, 0] - A[:, 0])
    pr, im = crossings(pts)
    if pr is None: return "unclassified(e>6000)"
    if pr > 0: return "crossed"
    if im > 0: return "degenerate"
    # collinear consecutive edges (turn == 0) that go backwards are already caught as improper contacts
    if np.all(turn >= 0) or np.all(turn <= 0): return "convex"
    return "simple-nonconvex"


def polygon_equal_up_to_rotation_reversal(V, W):
    """V, W: lists of hashable vertices (distinct).  True iff W is a cyclic rotation of V or of reversed V."""
    e = len(V)
    if len(W) != e: return False
    if e <= 2: return set(V) == set(W)
    idx = {v: i for i, v in enumerate(V)}
    if W[0] not in idx: return False
    s = idx[W[0]]
    if all(W[j] == V[(s + j) % e] for j in range(e)): return True
    return all(W[j] == V[(s - j) % e] for j in range(e))


def stabiliser(V, group):
    """V: list of vertices (tuples) in orbit order.  group: list of (name, func) acting on a vertex tuple.
    Returns dict(vset=[names fixing the vertex set], poly=[names fixing the polygon],
                 vset_orbits=#orbits of the vset-stabiliser on V, poly_orbits=#orbits of the poly-stabiliser on V,
                 edge_orbits=#orbits of the poly-stabiliser on the edges)."""
    S = set(V); e = len(V)
    vset = []; poly = []
    for name, f in group:
        W = [f(v) for v in V]
        if set(W) == S:
            vset.append((name, f))
            if polygon_equal_up_to_rotation_reversal(V, W): poly.append((name, f))

    def orbits(points, elems, key=lambda x: x):
        seen = set(); n = 0
        for p in points:
            kp = key(p)
            if kp in seen: continue
            n += 1
            for _, f in elems:
                q = f(p) if not isinstance(p, frozenset) else frozenset(f(x) for x in p)
                seen.add(key(q))
        return n
    vorb = orbits(V, vset); porb = orbits(V, poly)
    edges = [frozenset((V[j], V[(j + 1) % e])) for j in range(e)]
    eorb = orbits(edges, poly) if e >= 2 else 1
    return dict(vset=[n for n, _ in vset], poly=[n for n, _ in poly], vset_orbits=vorb, poly_orbits=porb, edge_orbits=eorb)


if __name__ == "__main__":
    # self-tests
    sq = [(1, 0), (0, 1), (-1, 0), (0, -1)]
    f = fourier_fit([complex(*p) for p in sq]); assert f["k"] == 1 and f["w"] == 1 and f["rms"] < 1e-12 and abs(f["radius"] - 1) < 1e-12
    assert shape(sq) == "convex" and crossings(sq) == (0, 0)
    bow = [(0, 0), (2, 2), (2, 0), (0, 2)]
    assert shape(bow) == "crossed" and crossings(bow)[0] == 1
    par = [(2, 1), (1, 2), (-2, -1), (-1, -2)]
    assert shape(par) == "convex"
    col = [(1, 0), (2, 0), (-1, 0), (-2, 0)]
    assert shape(col) == "degenerate", shape(col)
    penta = [complex(math.cos(2 * math.pi * 2 * j / 5), math.sin(2 * math.pi * 2 * j / 5)) for j in range(5)]
    f = fourier_fit(penta); assert f["w"] == 2 and f["rms"] < 1e-12
    assert abs(winding(penta, 0) - 2) < 1e-9
    chev = [(0, 0), (4, 0), (2, 1), (2, 3)]
    assert shape(chev) == "simple-nonconvex", shape(chev)
    print("polygeom self-tests OK")
