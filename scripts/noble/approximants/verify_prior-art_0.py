"""
verify_prior-art_0.py -- skeptical verification of the 'prior-art' build agent's claim (thread 1):

  CLAIM: the Fibonacci ladder of lattice pseudo-icosahedra on Z^3 is published (Koca, Koca, Al-Mukhaini,
  Al-Qanobi, arXiv:1506.04600, Sect. 4.4, eq. (54)): x = F_{n+1}/F_n gives cyclic(+-2,+-1,0),
  cyclic(+-3,+-2,0), cyclic(+-5,+-3,0), cyclic(+-8,+-5,0); dual pyritohedra and a 30-vertex
  pseudo-icosidodecahedron 'treated the same way'; all converge to the regular polyhedra; V_2 is the
  first member.  Also Goucher (cp4space, 22 Sep 2013) and Baez (Week 241; 'Fool's Gold', 2011).

What this script checks with code (the literature itself was re-read in this session with WebFetch/pypdf;
see the verifier's report):
  (1) the digital 5-cycle of f_q(v) = round(R_q v) (half-up; scripts/noble/lattice_3d.make_step) for
      q = (2,4,3,0) and (2,5,4,0) from (-2,1,0): length and vertex set;
  (2) chirality / frame: Koca's x = 1 set K_1 = cyclic(+-2,+-1,0) versus the literal description
      'cyclic permutations of (0,+-1,+-2)' = M_1 used in the project background text; which one contains
      the cycle, the T_h-orbit of the cycle, and the O_h element relating K_1 and M_1;
  (3) Koca eq. (50)/(54): vertex (a1 + a2, a2, 0) with x = a2/a1; x = F_{n+1}/F_n, a1 = F_n gives
      (F_{n+2}, F_{n+1}, 0) -- reproduce the four listed members;
  (4) phi substitution consistency: 2 -> phi in K_1 is the regular icosahedron (30 equal edges), and it
      is the limit of the ladder (ratio F_{n+2}/F_{n+1} -> phi);
  (5) convergence: relative edge-length spread and scale-normalised RMS distance (same frame, no rotation
      needed; also with an orthogonal Procrustes fit allowing reflections as a cross-check) to the regular
      icosahedron; check error * F_{n+1}^2 tends to a constant (elementary consequence of
      |F_{n+2}/F_{n+1} - phi| ~ 1/(sqrt5 F_{n+1}^2));
  (6) polar duals: the polar of the pseudo-icosahedron with vertices cyclic(+-p,+-q,0) is a pyritohedron
      whose 12 pentagon face normals are cyclic(+-p,+-q,0) -- i.e. exactly Baez/Elkies-Dolan's (B,A,0)
      Fibonacci dodecahedra; regularity in the limit;
  (7) pseudo-icosidodecahedron = the 30 edge midpoints (Koca eq. (55) describes it so): integrality
      after doubling and convergence of the 60 edge lengths.
Outputs: verify_prior-art_0.log / .json in this directory.  Nothing here concerns the Collatz conjecture or RH.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))          # scripts/noble
import lattice_3d as L3                              # main() is guarded by __name__ == "__main__"

LOGF = open(os.path.join(HERE, "verify_prior-art_0.log"), "w", encoding="utf-8")
def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOGF.write(s + "\n")

t0 = time.time()
RES = {}
PHI = (1 + 5 ** 0.5) / 2

def cyc_perms(v):
    a, b, c = v
    return [(a, b, c), (c, a, b), (b, c, a)]

def signed_cyclic(v):
    out = set()
    for w in cyc_perms(v):
        for s in itertools.product((1, -1), repeat=3):
            out.add(tuple(si * wi for si, wi in zip(s, w)))
    return out

# ---------------------------------------------------------------- (1) the digital 5-cycle
cycles = {}
for q in [(2, 4, 3, 0), (2, 5, 4, 0)]:
    step = L3.make_step(q)
    v = (-2, 1, 0); orbit = [v]
    for _ in range(50):
        v = step(v)
        if v == orbit[0]: break
        orbit.append(v)
    closed = step(orbit[-1]) == orbit[0]
    cycles[q] = orbit
    log("(1) q=%s N=%d angle=%.3f deg: orbit of (-2,1,0) closes=%s length=%d: %s"
        % (q, L3.qnorm(q), L3.angle_deg(q), closed, len(orbit), orbit))
RES["cycles"] = {str(k): v for k, v in cycles.items()}
C = cycles[(2, 4, 3, 0)]
same = C == cycles[(2, 5, 4, 0)]
log("    same cycle for both q:", same)

# ---------------------------------------------------------------- (2) chirality / frame
K1 = signed_cyclic((2, 1, 0))       # Koca eq. (46)/(54), x = 1
M1 = signed_cyclic((0, 1, 2))       # literal 'cyclic permutations of (0, +-1, +-2)'
log("(2) |K1| = %d, |M1| = %d, K1 == M1: %s, |K1 & M1| = %d" % (len(K1), len(M1), K1 == M1, len(K1 & M1)))
log("    cycle subset of K1 (Koca x=1): %s; cycle meets M1 (literal cyclic(0,+-1,+-2)): %d points"
    % (set(C) <= K1, len(set(C) & M1)))
# T_h = cyclic permutations x all sign changes, as elements of L3.OH: (perm, signs) with out[i] = s[i]*v[p[i]]
TH = [i for i, (p, s) in enumerate(L3.OH) if p in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]]
orbit_Th = {L3.gapply(L3.OH[i], v) for i in TH for v in C}
log("    |T_h| = %d; T_h-orbit of the cycle's vertex set == K1: %s" % (len(TH), orbit_Th == K1))
relating = [i for i in range(48) if {L3.gapply(L3.OH[i], v) for v in M1} == K1]
dets = sorted({L3.DET[i] for i in relating})
log("    O_h elements mapping M1 onto K1: %d (determinants %s); e.g. %s" % (len(relating), dets, L3.OH[relating[0]]))
RES["chirality"] = {"cycle_in_K1": set(C) <= K1, "cycle_meets_M1": len(set(C) & M1),
                    "Th_orbit_is_K1": orbit_Th == K1, "n_Oh_elements_M1_to_K1": len(relating),
                    "dets": dets}
# lattice_3d.phi_substitution's own V_2 test (sorted |coords| == (0,1,2)) does not distinguish K1 from M1
log("    lattice_3d.phi_substitution's vertex test {sorted|v|} == {(0,1,2)} holds for K1: %s, for M1: %s"
    % ({tuple(sorted(abs(t) for t in v)) for v in K1} == {(0, 1, 2)},
       {tuple(sorted(abs(t) for t in v)) for v in M1} == {(0, 1, 2)}))

# ---------------------------------------------------------------- (3) Koca (50)/(54)
F = [0, 1]
while len(F) < 40: F.append(F[-1] + F[-2])
listed = {1: (2, 1, 0), 2: (3, 2, 0), 3: (5, 3, 0), 4: (8, 5, 0)}   # Koca eq. (54), x_1..x_4
ok = True
for n in range(1, 5):
    a1 = F[n]; a2 = F[n + 1]            # x_n = F_{n+1}/F_n, a2 = x a1
    v = (a1 + a2, a2, 0)
    ok &= (v == listed[n])
    log("(3) n=%d x=%d/%d a1=%d -> (a1+a2, a2, 0) = %s  listed %s" % (n, a2, a1, a1, v, listed[n]))
log("    eq. (54) reproduced:", ok)
RES["koca54_reproduced"] = ok

# ---------------------------------------------------------------- helpers: icosahedral edges
def ico(p, q):
    return np.array(sorted(signed_cyclic_float(p, q)))

def signed_cyclic_float(p, q):
    out = set()
    for w in cyc_perms((p, q, 0.0)):
        for s in itertools.product((1, -1), repeat=3):
            out.add(tuple(float(si * wi) for si, wi in zip(s, w)))
    return out

VREG = ico(PHI, 1.0)
D = np.linalg.norm(VREG[:, None] - VREG[None], axis=2)
EDGES = [(i, j) for i in range(12) for j in range(i + 1, 12) if abs(D[i, j] - 2.0) < 1e-9]
FACES = [t for t in itertools.combinations(range(12), 3)
         if all(abs(D[a, b] - 2.0) < 1e-9 for a, b in itertools.combinations(t, 2))]
log("(4) regular icosahedron cyclic(+-phi,+-1,0): %d edges of length 2, %d triangles" % (len(EDGES), len(FACES)))
# phi substitution on K1 (2 -> phi) uses the same index order because ico() sorts by value with 2 > 1 and phi > 1
V1 = ico(2.0, 1.0)
sub = np.where(np.abs(V1) == 2.0, np.sign(V1) * PHI, V1)
Ds = np.linalg.norm(sub[:, None] - sub[None], axis=2)
el = [Ds[i, j] for i, j in EDGES]
log("    2 -> phi on K1: edge lengths min %.12f max %.12f (regular: %s)" % (min(el), max(el), np.ptp(el) < 1e-12))
RES["phi_substitution_regular"] = bool(np.ptp(el) < 1e-12)

def procrustes_rms(X, Y):
    """min over orthogonal R (det +-1) and scale of RMS |X R s - Y|, both centred and unit-RMS-normalised."""
    X = X - X.mean(0); Y = Y - Y.mean(0)
    X = X / np.sqrt((X ** 2).sum(1).mean()); Y = Y / np.sqrt((Y ** 2).sum(1).mean())
    U, S, Vt = np.linalg.svd(X.T @ Y)
    R = U @ Vt
    return float(np.sqrt(((X @ R - Y) ** 2).sum(1).mean()))

# ---------------------------------------------------------------- (5) convergence + (6) duals + (7) icosidodecahedra
rows = []
for n in range(1, 25):
    p, q = F[n + 2], F[n + 1]
    V = ico(float(p), float(q))
    Dn = np.linalg.norm(V[:, None] - V[None], axis=2)
    e = np.array([Dn[i, j] for i, j in EDGES])
    spread = e.max() / e.min() - 1
    Vn = V / np.linalg.norm(V[0]); Rn = VREG / np.linalg.norm(VREG[0])
    rms_same = float(np.sqrt(((Vn - Rn) ** 2).sum(1).mean()))
    rms_proc = procrustes_rms(V, VREG)
    ratio_err = abs(p / q - PHI)
    # (6) polar dual: each triangle face plane n.x = 1 -> dual vertex n; dual faces <-> original vertices
    dual = []
    for t in FACES:
        A = V[list(t)]
        nvec = np.linalg.solve(A, np.ones(3))      # plane n.x = 1 through the three vertices
        dual.append(nvec)
    dual = np.array(dual)
    # dual face for vertex k = dual vertices of the 5 faces around k; normal should be parallel to V[k]
    par = 0.0
    planar = 0.0
    for k in range(12):
        Fk = dual[[i for i, t in enumerate(FACES) if k in t]]
        vals = Fk @ V[k]                          # all equal to 1 by construction of polarity
        planar = max(planar, float(np.ptp(vals)))
        c = Fk.mean(0); u, s_, vt = np.linalg.svd(Fk - c); nrm = vt[-1]
        par = max(par, 1 - abs(nrm @ V[k]) / np.linalg.norm(V[k]))
    Dd = np.linalg.norm(dual[:, None] - dual[None], axis=2)
    dmin = np.sort(Dd[Dd > 1e-12])[:30]
    dual_edges = [(i, j) for i in range(20) for j in range(i + 1, 20) if len(set(FACES[i]) & set(FACES[j])) == 2]
    de = np.array([Dd[i, j] for i, j in dual_edges])
    dual_spread = de.max() / de.min() - 1
    # (7) edge midpoints, doubled
    M2 = np.array([V[i] + V[j] for i, j in EDGES])            # 2 * midpoint: integer vectors
    integral = bool(np.all(np.abs(M2 - np.round(M2)) < 1e-9))
    Dm = np.linalg.norm(M2[:, None] - M2[None], axis=2)
    # icosidodecahedron edges: midpoints of edges sharing a vertex and lying in a common triangle
    id_edges = [(a, b) for a, b in itertools.combinations(range(30), 2)
                if len(set(EDGES[a]) & set(EDGES[b])) == 1
                and any(set(EDGES[a]) | set(EDGES[b]) == set(t) for t in FACES)]
    me = np.array([Dm[a, b] for a, b in id_edges])
    id_spread = me.max() / me.min() - 1
    rows.append(dict(n=n, p=p, q=q, ratio_err=ratio_err, edge_spread=float(spread),
                     rms_same_frame=rms_same, rms_procrustes=rms_proc,
                     spread_x_q2=float(spread * q * q), rms_x_q2=float(rms_same * q * q),
                     dual_n_vertices=len(dual), dual_face_planarity=planar, dual_normal_parallel_defect=float(par),
                     dual_edge_spread=float(dual_spread), n_dual_edges=len(dual_edges),
                     icosidodeca_n=len(M2), icosidodeca_integral_doubled=integral,
                     icosidodeca_n_edges=len(id_edges), icosidodeca_edge_spread=float(id_spread)))
log("(5)-(7) ladder n: (p,q)=(F_{n+2},F_{n+1});  edge spread, RMS(same frame), RMS(Procrustes, reflections allowed), "
    "spread*q^2, RMS*q^2;  dual: #V, normal-parallel defect, edge spread;  icosidodeca: #V, 2*mid integral, #E, edge spread")
for r in rows:
    if r["n"] <= 12 or r["n"] % 4 == 0:
        log("  n=%2d (%7d,%7d) spread %.3e rms %.3e proc %.3e | s*q^2 %.6f r*q^2 %.6f | dual %d %.1e %.3e | id %d %s %d %.3e"
            % (r["n"], r["p"], r["q"], r["edge_spread"], r["rms_same_frame"], r["rms_procrustes"],
               r["spread_x_q2"], r["rms_x_q2"], r["dual_n_vertices"], r["dual_normal_parallel_defect"],
               r["dual_edge_spread"], r["icosidodeca_n"], r["icosidodeca_integral_doubled"],
               r["icosidodeca_n_edges"], r["icosidodeca_edge_spread"]))
RES["ladder"] = rows
# predicted constant for the spread: edges 2q vs sqrt(2p^2 - 2pq + 2q^2); with p/q = phi + d:
# L^2/(4q^2) = (phi^2 - phi + 1)/2 + d(2phi - 1)/2 = 1 + d sqrt5/2, spread ~ |d| sqrt5/4, |d| ~ 1/(sqrt5 q^2) -> 1/4
log("    predicted limit of spread*q^2 = (sqrt5/4) * (1/sqrt5) = 0.25 ; observed n=24: %.6f" % rows[-1]["spread_x_q2"])
RES["seconds"] = time.time() - t0
with open(os.path.join(HERE, "verify_prior-art_0.json"), "w", encoding="utf-8") as f:
    json.dump(RES, f, indent=1, default=lambda o: o if not isinstance(o, (set, frozenset, tuple)) else list(o))
log("done %.2f s" % RES["seconds"])
LOGF.close()
