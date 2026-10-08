"""
item1_catalogue.py -- ITEM 1 of the noble-polyhedra investigation (literature facts as data).

Primary source: Connor Hill, "The complete set of noble polyhedra", arXiv:2607.28711v1
(30 Jul 2026; dated 3 Aug 2026 in the PDF), 34 pp.  Text extracted with pdftotext and pypdf
into sources/hill2026_noble_pypdf.txt (Appendix A = Tables 5-9, Appendix B = Tables 10-13).

What this script does (every number in the orchestrator report comes from here):
  1. Parses the 146 rows of Tables 5-9 (symbol, Schlaefli type {p,q}, V, E, F, orbifold symmetry,
     dual) and tallies them by orbit type, symmetry group, face p-gon, vertex valence q, vertex
     count, self-duality.
  2. Arithmetic consistency check per row (E = qV/2, F = 2E/p) and against the listed dual row
     (dual must have V<->F swapped, same E, {p,q} swapped).  Rows that fail are typos in the
     paper's appendix (the V/E/F columns are checked against each other and against the dual).
  3. Lattice-realisability (all vertices in Z^3 after a similarity) of each of the 146:
       * 532 / *532 symmetry: impossible, because a G-invariant rational point set spanning R^3
         spans a G-invariant lattice, i.e. an integral 3-dim representation; the 3-dim irreducible
         representations of the icosahedral group have character 1 + 2cos(72 deg) = golden ratio
         on a 5-fold rotation, which is not rational.  (Verified symbolically below.)
       * *332 / 432 / *432 symmetry: with Hill's reflections (Def. 3.12) the generating point of
         V_432(a,b,c) is (a, a + b*sqrt2, a + (b+c)*sqrt2).  The orbit is a lattice set iff the
         coordinate ratios are rational.  Tested with sympy against the minimal polynomials of
         Tables 10-11 (transcribed by hand from the pypdf dump; every numeric location is checked
         to be a root of its polynomial, so transcription errors would be caught).
  4. Stephanoids PC(n,p,q), AC(n,p,q) (Hill Defs. 4.1-4.2 = Gruenbaum 1994 Sec. 6) for n <= 12:
     enumerates admissible (n,p,q), builds the faces, verifies the nondegenerate-polyhedron axioms
     numerically (planar faces, every edge in exactly two faces, single-cycle vertex figures,
     no coplanar adjacent faces, connected), and tests which admit a lattice vertex set
     (prism orbit P_n is a lattice set iff n in {3,4,6}; antiprism orbit A_n iff n in {2,3};
     crystallographic restriction).  Exhibits PC(6,3,1) with explicit integer coordinates and
     verifies it with exact integer arithmetic.
  5. 2D analogue: noble polygon = isogonal + isotoxal = regular {n/d} (Gruenbaum 1994, p. 5);
     lattice regular polygons in Z^2 (n = 4) and Z^3 (n = 3, 4, 6); crossed quadrilaterals in Z^2.

Outputs (same directory): item1_results.json, item1_catalogue.log, item1_breakdown.png
Run:   /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/item1_catalogue.py
"""
from __future__ import annotations

import json
import math
import re
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources" / "hill2026_noble_pypdf.txt"
LOG = HERE / "item1_catalogue.log"
OUT = HERE / "item1_results.json"
FIG = HERE / "item1_breakdown.png"

_log_lines: list[str] = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    _log_lines.append(s)


# --------------------------------------------------------------------------------------
# 1. Parse Tables 5-9 (pages 24-27 of the PDF)
# --------------------------------------------------------------------------------------
ROW = re.compile(
    r"^(?P<sym>[A-Za-z]+-\d+(?:\.\d+)?)\s+\{(?P<p>\d+),(?P<q>\d+)\}\s+"
    r"(?P<V>\d+)\s+(?P<E>\d+)\s+(?P<F>\d+)\s+(?P<G>[∗*]?\d[∗*]?\d*)\s+(?P<dual>\S+)\s*$"
)


def parse_tables() -> list[dict]:
    txt = SRC.read_text(encoding="utf-8")
    pages = {}
    for chunk in txt.split("===== PAGE ")[1:]:
        num, _, body = chunk.partition(" =====")
        pages[int(num)] = body
    rows = []
    for pg in (24, 25, 26, 27):
        for line in pages[pg].splitlines():
            m = ROW.match(line.strip())
            if not m:
                continue
            d = m.groupdict()
            d["orbit_type"] = d["sym"].split("-")[0]
            d["symmetry"] = d["G"].replace("∗", "*")
            for k in ("p", "q", "V", "E", "F"):
                d[k] = int(d[k])
            d["page"] = pg
            rows.append(d)
    return rows


ORBIFOLD_TO_SCHOENFLIES = {
    "332": "T", "*332": "Td", "3*2": "Th", "432": "O", "*432": "Oh", "532": "I", "*532": "Ih",
}
ORBIT_TYPE_FAMILY = {  # from Hill Table 1 (pypdf page 8)
    "T": "tetrahedral", "O": "octahedral", "C": "octahedral", "CO": "octahedral",
    "I": "icosahedral", "ID": "icosahedral", "D": "icosahedral",
    "tT": "tetrahedral", "rT": "tetrahedral", "rP": "tetrahedral(3*2)",
    "tO": "octahedral", "tC": "octahedral", "rC": "octahedral",
    "tI": "icosahedral", "tD": "icosahedral", "rD": "icosahedral",
    "sT": "tetrahedral", "gT": "tetrahedral", "gP": "tetrahedral(3*2)",
    "sC": "octahedral", "gC": "octahedral", "sD": "icosahedral", "gD": "icosahedral",
}
ORBIT_TYPE_VERTICES = {  # Hill Table 1
    "T": 4, "O": 6, "CO": 12, "C": 8, "I": 12, "ID": 30, "D": 20, "tT": 12, "rT": 12, "rP": 12,
    "tO": 24, "tC": 24, "rC": 24, "tI": 60, "tD": 60, "rD": 60, "sT": 12, "gT": 24, "gP": 24,
    "sC": 24, "gC": 48, "sD": 60, "gD": 120,
}
ORBIT_TYPE_DOF = {
    "T": 0, "O": 0, "CO": 0, "C": 0, "I": 0, "ID": 0, "D": 0, "tT": 1, "rT": 1, "rP": 1,
    "tO": 1, "tC": 1, "rC": 1, "tI": 1, "tD": 1, "rD": 1, "sT": 2, "gT": 2, "gP": 2,
    "sC": 2, "gC": 2, "sD": 2, "gD": 2,
}
HILL_TEXT_COUNTS = {  # Hill p. 21, Sec. 5.2, quoted sentence
    "T": 1, "O": 1, "C": 1, "tO": 1, "tC": 1, "rC": 1, "I": 4, "ID": 6, "D": 7, "tI": 17,
    "tD": 6, "rD": 19, "sC": 7, "gC": 3, "sD": 33, "gD": 38,
}


def consistency(rows):
    by_sym = {r["sym"]: r for r in rows}
    issues = []
    for r in rows:
        p, q, V, E, F = r["p"], r["q"], r["V"], r["E"], r["F"]
        ok_E = (q * V == 2 * E)
        ok_F = (p * F == 2 * E)
        r["self_consistent"] = ok_E and ok_F
        r["q_from_VE"] = Fraction(2 * E, V)
        r["p_from_EF"] = Fraction(2 * E, F)
        if not (ok_E and ok_F):
            issues.append(
                f"{r['sym']}: printed {{{p},{q}}} V={V} E={E} F={F}; from V,E,F one gets "
                f"p=2E/F={r['p_from_EF']}, q=2E/V={r['q_from_VE']}"
            )
        d = by_sym.get(r["dual"])
        if d is None:
            r["dual_in_146"] = False  # fissary duals (tI-F, rD-F, D-F1, D-F2)
            continue
        r["dual_in_146"] = True
        dual_ok = (d["V"] == F and d["F"] == V and d["E"] == E and d["p"] == q and d["q"] == p)
        r["dual_consistent"] = dual_ok
        if not dual_ok:
            issues.append(
                f"{r['sym']} vs dual {d['sym']}: {{{p},{q}}} V{V} E{E} F{F} vs "
                f"{{{d['p']},{d['q']}}} V{d['V']} E{d['E']} F{d['F']}"
            )
    return sorted(set(issues))


# --------------------------------------------------------------------------------------
# 3. Lattice realisability
# --------------------------------------------------------------------------------------
# Minimal polynomials (Hill Tables 10-11), transcribed from sources/hill2026_noble_pypdf.txt p.27-28.
a, b = sp.symbols("a b")
OCT_ORBITS = {
    # orbit: (dof-pattern, {param: (approx, poly)})
    "tO-1": ("V(0,a,1)", {"a": (2.14789903570479, a**3 - a**2 - 2 * a - 1)}),
    "tC-1": ("V(a,1,0)", {"a": (1.0, a - 1)}),
    "rC-1": ("V(a,0,1)", {"a": (1.0, a - 1)}),
    "sC-1": ("V(a,b,1)", {"a": (0.28863340344794, a**6 + 24 * a**2 - 2),
                          "b": (0.36110308052865, b**3 - b**2 + 3 * b - 1)}),
    "sC-2": ("V(a,b,1)", {"a": (0.34324491690878, a**8 - 10 * a**6 + 14 * a**4 - 10 * a**2 + 1),
                          "b": (1.81735402102397, b**4 - 3 * b**2 - 1)}),
    "sC-3": ("V(a,b,1)", {"a": (0.41421356237310, a**2 + 2 * a - 1),
                          "b": (0.41421356237310, b**2 + 2 * b - 1)}),
    "sC-4": ("V(a,b,1)", {"a": (0.41994644680253, 9 * a**8 - 8 * a**6 + 3 * a**4 - 6 * a**2 + 1),
                          "b": (1.22346006048543, 3 * b**4 + 2 * b**3 - 3 * b**2 - 4 * b - 1)}),
    "sC-5": ("V(a,b,1)", {"a": (0.91612594942735, a**6 + 2 * a**4 - 2),
                          "b": (0.54368901269208, b**3 + b**2 + b - 1)}),
    "sC-6": ("V(a,b,1)", {"a": (2.21352383971935, a**6 - 4 * a**4 - 4 * a**2 - 2),
                          "b": (1.76929235423863, b**3 - 2 * b - 2)}),
    "gC-1": ("V(a,b,1)", {"a": (0.32423426733000, 8 * a**10 + 32 * a**8 + 48 * a**6 + 28 * a**4 + 6 * a**2 - 1),
                          "b": (1.18085147819018, 2 * b**5 + 4 * b**4 + 2 * b**3 - 4 * b**2 - 6 * b - 3)}),
    "gC-2": ("V(a,b,1)", {"a": (0.34645087475949, a**10 - 4 * a**6 + 6 * a**4 + 16 * a**2 - 2),
                          "b": (2.33028392884366, b**5 - 2 * b**4 - 4 * b**2 + 6 * b - 2)}),
    "gC-3": ("V(a,b,1)", {"a": (0.48247861707892, 8 * a**6 + 8 * a**4 + 2 * a**2 - 1),
                          "b": (1.46557123187677, b**3 - b**2 - 1)}),
}
# 0-dof octahedral/tetrahedral orbits with explicit integer coordinates (lattice sets by inspection)
ZERO_DOF_LATTICE = {
    "T": [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
    "O": [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
    "C": [(x, y, z) for x in (1, -1) for y in (1, -1) for z in (1, -1)],
}


def check_432_parametrisation():
    """Hill Def. 3.12 reflections; show generating point at mirror-distances (a,b,c) is
    (a, a+b*sqrt2, a+(b+c)*sqrt2) and recover the three Archimedean orbits."""
    r1 = sp.Matrix([[-1, 0, 0], [0, 1, 0], [0, 0, 1]])      # mirror x = 0
    r2 = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])       # mirror x = y
    r3 = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])       # mirror y = z
    A, B, C = sp.symbols("A B C", positive=True)
    p = sp.Matrix([A, A + B * sp.sqrt(2), A + (B + C) * sp.sqrt(2)])
    # distance from a mirror = |p - r p| / 2
    dists = [sp.simplify((p - r * p).norm() / 2) for r in (r1, r2, r3)]
    assert dists == [A, B, C], dists
    # chamber: 0 <= x <= y <= z holds for A,B,C >= 0
    tc = p.subs({A: 1, B: 1, C: 0}).T.tolist()[0]   # truncated cube  (1, 1+sqrt2, 1+sqrt2)
    rc = p.subs({A: 1, B: 0, C: 1}).T.tolist()[0]   # rhombicuboctahedron (1, 1, 1+sqrt2)
    to = p.subs({A: 0, B: 1, C: 1}).T.tolist()[0]   # truncated octahedron (0, sqrt2, 2 sqrt2) ~ (0,1,2)
    return {"generating_point": [str(x) for x in p], "tC(1)": [str(x) for x in tc],
            "rC(1)": [str(x) for x in rc], "tO(1)": [str(x) for x in to]}


def rational_ratio_test(name, pattern, params):
    """Return dict with exact lattice verdict for an octahedral orbit."""
    res = {"orbit": name, "pattern": pattern}
    # verify numeric locations are roots (guards against transcription errors)
    for k, (approx, poly) in params.items():
        val = float(poly.subs({a: approx, b: approx}))
        res[f"{k}_approx"] = approx
        res[f"{k}_minpoly"] = str(poly)
        res[f"{k}_minpoly_degree"] = sp.degree(poly, a if k == "a" else b)
        res[f"{k}_residual"] = val
        assert abs(val) < 1e-7, (name, k, val)
    # exact criterion (derived in the docstring / report):
    #   V(0,a,1): point (0, a, a+1)*sqrt2  -> lattice iff a in Q
    #   V(a,1,0): point (a, a+sqrt2, a+sqrt2) -> lattice iff sqrt2/a in Q  iff a = r*sqrt2, r in Q
    #   V(a,0,1): point (a, a, a+sqrt2)       -> lattice iff a = r*sqrt2
    #   V(a,b,1): point (a, a+b sqrt2, a+(b+1) sqrt2) -> lattice iff a = r sqrt2 and b in Q
    def is_rational(poly, var):
        return sp.degree(poly, var) == 1

    def is_rational_times_sqrt2(poly, var):
        # minimal polynomial of r*sqrt2 (r rational, nonzero) is var^2 - 2 r^2
        if sp.degree(poly, var) != 2:
            return False
        P = sp.Poly(poly, var)
        c2, c1, c0 = P.all_coeffs()
        if c1 != 0:
            return False
        ratio = sp.Rational(-c0, c2) / 2   # = r^2
        return ratio > 0 and sp.sqrt(ratio).is_rational

    pa = params.get("a", (None, None))[1]
    pb = params.get("b", (None, None))[1]
    if pattern == "V(0,a,1)":
        verdict = is_rational(pa, a)
        reason = "need a in Q (point ~ (0,a,a+1))"
    elif pattern in ("V(a,1,0)", "V(a,0,1)"):
        verdict = is_rational_times_sqrt2(pa, a)
        reason = "need a in sqrt2*Q (point (a,a+sqrt2,a+sqrt2) or (a,a,a+sqrt2))"
    else:
        verdict = is_rational_times_sqrt2(pa, a) and is_rational(pb, b)
        reason = "need a in sqrt2*Q and b in Q (point (a, a+b sqrt2, a+(b+1) sqrt2))"
    res["lattice"] = bool(verdict)
    res["criterion"] = reason
    # numeric coordinate ratios for the record
    av = params.get("a", (0.0, None))[0]
    bv = params.get("b", (None, None))[0]
    s2 = math.sqrt(2)
    if pattern == "V(0,a,1)":
        pt = (0.0, av * s2, (av + 1) * s2)
    elif pattern == "V(a,1,0)":
        pt = (av, av + s2, av + s2)
    elif pattern == "V(a,0,1)":
        pt = (av, av, av + s2)
    else:
        pt = (av, av + bv * s2, av + (bv + 1) * s2)
    res["generating_point_numeric"] = [round(x, 10) for x in pt]
    nz = [x for x in pt if abs(x) > 1e-12]
    res["coordinate_ratios"] = [round(x / nz[0], 10) for x in pt]
    return res


def icosahedral_obstruction():
    """Character of the 3-dim rotation representation on a 5-fold rotation."""
    theta = 2 * sp.pi / 5
    trace = sp.nsimplify(1 + 2 * sp.cos(theta))
    return {"trace_of_5fold_rotation": str(sp.simplify(trace)),
            "is_rational": bool(sp.simplify(trace).is_rational),
            "numeric": float(trace)}


# --------------------------------------------------------------------------------------
# 4. Stephanoids
# --------------------------------------------------------------------------------------
def stephanoid_faces(kind, n, p, q):
    """Return (vertex labels, coordinates(h=height), faces as lists of labels).
    Prism labels: ('a', j) top ring, ('b', j) bottom ring, j = 1..n.  Antiprism: ('a', j), j=1..2n,
    odd j on top, even j on bottom (consecutive around the axis)."""
    faces = []
    if kind == "PC":
        assert 2 * p - n < 2 * q < p < n and p > 0 and q > 0
        for j in range(1, n + 1):
            w = lambda k: (k - 1) % n + 1
            faces.append([("a", j), ("b", w(j + q)), ("a", w(j + p)), ("b", w(j + p - q))])
            faces.append([("b", j), ("a", w(j + q)), ("b", w(j + p)), ("a", w(j + p - q))])
        verts = [("a", j) for j in range(1, n + 1)] + [("b", j) for j in range(1, n + 1)]
    else:
        assert q % 2 == 1 and 2 * p - n < q < p < n and p > 0 and q > 0
        m = 2 * n
        w = lambda k: (k - 1) % m + 1
        for j in range(1, m + 1):
            faces.append([("a", j), ("a", w(j + q)), ("a", w(j + 2 * p)), ("a", w(j + 2 * p - q))])
        verts = [("a", j) for j in range(1, m + 1)]
    return verts, faces


def stephanoid_coords(kind, n, h=0.7, R=1.0):
    co = {}
    if kind == "PC":
        for j in range(1, n + 1):
            t = 2 * math.pi * (j - 1) / n
            co[("a", j)] = np.array([R * math.cos(t), R * math.sin(t), h])
            co[("b", j)] = np.array([R * math.cos(t), R * math.sin(t), -h])
    else:
        for j in range(1, 2 * n + 1):
            t = math.pi * (j - 1) / n
            co[("a", j)] = np.array([R * math.cos(t), R * math.sin(t), h if j % 2 else -h])
    return co


def check_polyhedron(verts, faces, co, tol=1e-9):
    """Nondegenerate polyhedron axioms (Hill Def. 2.1-2.3) checked numerically."""
    report = {}
    # faithful: distinct vertex sets per face, distinct points
    vsets = [frozenset(f) for f in faces]
    report["faces_distinct_vertex_sets"] = len(set(vsets)) == len(vsets)
    pts = np.array([co[v] for v in verts])
    report["vertices_distinct_points"] = all(
        np.linalg.norm(pts[i] - pts[j]) > tol for i, j in combinations(range(len(verts)), 2))
    # planar faces
    planar = True
    normals = []
    for f in faces:
        P = np.array([co[v] for v in f])
        nrm = np.cross(P[1] - P[0], P[2] - P[0])
        nrm = nrm / np.linalg.norm(nrm)
        normals.append((nrm, P[0]))
        for k in range(3, len(f)):
            if abs(np.dot(P[k] - P[0], nrm)) > 1e-7:
                planar = False
    report["faces_planar"] = planar
    # edges: each in exactly two faces
    edge_faces = defaultdict(list)
    for fi, f in enumerate(faces):
        for k in range(len(f)):
            e = frozenset((f[k], f[(k + 1) % len(f)]))
            edge_faces[e].append(fi)
    report["every_edge_in_exactly_two_faces"] = all(len(v) == 2 for v in edge_faces.values())
    report["n_edges"] = len(edge_faces)
    # no coplanar adjacent faces
    cop = False
    for e, fl in edge_faces.items():
        if len(fl) == 2:
            (n1, p1), (n2, p2) = normals[fl[0]], normals[fl[1]]
            if abs(abs(np.dot(n1, n2)) - 1) < 1e-9 and abs(np.dot(p2 - p1, n1)) < 1e-7:
                cop = True
    report["no_coplanar_adjacent_faces"] = not cop
    # vertex figures: single cycle
    single = True
    for v in verts:
        inc = [fi for fi, f in enumerate(faces) if v in f]
        # graph on incident faces, adjacent if they share an edge at v
        adj = defaultdict(set)
        for e, fl in edge_faces.items():
            if v in e and len(fl) == 2:
                adj[fl[0]].add(fl[1]); adj[fl[1]].add(fl[0])
        if not inc or any(len(adj[fi]) != 2 for fi in inc):
            single = False; continue
        seen = {inc[0]}; stack = [inc[0]]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); stack.append(y)
        if len(seen) != len(inc):
            single = False
    report["vertex_figures_single_cycle"] = single
    # connectivity of the face-edge graph (compound test)
    adjf = defaultdict(set)
    for e, fl in edge_faces.items():
        for x in fl:
            for y in fl:
                if x != y:
                    adjf[x].add(y)
    unseen = set(range(len(faces))); comps = 0
    while unseen:
        comps += 1
        start = next(iter(unseen)); seen = {start}; stack = [start]
        while stack:
            x = stack.pop()
            for y in adjf[x]:
                if y not in seen:
                    seen.add(y); stack.append(y)
        unseen -= seen
    report["n_components"] = comps
    report["connected"] = comps == 1
    report["V"], report["F"] = len(verts), len(faces)
    report["euler_characteristic"] = len(verts) - len(edge_faces) + len(faces)
    report["is_nondegenerate_polyhedron"] = all([
        report["faces_distinct_vertex_sets"], report["vertices_distinct_points"], planar,
        report["every_edge_in_exactly_two_faces"], report["no_coplanar_adjacent_faces"], single,
        report["connected"]])
    return report


def enumerate_stephanoids(nmax=12):
    out = []
    for n in range(2, nmax + 1):
        for p in range(1, n):
            for q in range(1, n):
                if 2 * p - n < 2 * q < p < n:
                    verts, faces = stephanoid_faces("PC", n, p, q)
                    rep = check_polyhedron(verts, faces, stephanoid_coords("PC", n))
                    out.append({"kind": "PC", "n": n, "p": p, "q": q, "gcd": math.gcd(math.gcd(n, p), q),
                                "n_even_p_even_q_odd": (n % 2 == 0 and p % 2 == 0 and q % 2 == 1),
                                **{k: rep[k] for k in ("is_nondegenerate_polyhedron", "connected", "n_components",
                                                       "V", "F", "n_edges", "euler_characteristic")}})
                if q % 2 == 1 and 2 * p - n < q < p < n:
                    verts, faces = stephanoid_faces("AC", n, p, q)
                    rep = check_polyhedron(verts, faces, stephanoid_coords("AC", n))
                    out.append({"kind": "AC", "n": n, "p": p, "q": q, "gcd": math.gcd(math.gcd(n, p), q),
                                "n_even_p_even_q_odd": False,
                                **{k: rep[k] for k in ("is_nondegenerate_polyhedron", "connected", "n_components",
                                                       "V", "F", "n_edges", "euler_characteristic")}})
    return out


def pc631_integer():
    """PC(6,3,1) on the lattice hexagonal prism: top hexagon in x+y+z=0, bottom = top + k(1,1,1)."""
    hexagon = [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]  # counterclockwise about (1,1,1)
    k = 1
    co = {}
    for j, v in enumerate(hexagon, start=1):
        co[("a", j)] = np.array(v, dtype=object)
        co[("b", j)] = np.array(v, dtype=object) + k * np.array((1, 1, 1), dtype=object)
    verts, faces = stephanoid_faces("PC", 6, 3, 1)
    # exact integer checks: planarity via 3x3 determinant, coplanar-adjacent via normals
    def det3(u, v, w):
        return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
                + u[2] * (v[0] * w[1] - v[1] * w[0]))
    def normal(f):
        P = [co[v] for v in f]
        u, v = P[1] - P[0], P[2] - P[0]
        return np.array([u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]], dtype=object)
    planar = all(det3(co[f[1]] - co[f[0]], co[f[2]] - co[f[0]], co[f[3]] - co[f[0]]) == 0 for f in faces)
    edge_faces = defaultdict(list)
    for fi, f in enumerate(faces):
        for i in range(4):
            edge_faces[frozenset((f[i], f[(i + 1) % 4]))].append(fi)
    two = all(len(v) == 2 for v in edge_faces.values())
    cop = False
    for e, fl in edge_faces.items():
        n1, n2 = normal(faces[fl[0]]), normal(faces[fl[1]])
        cross = np.array([n1[1] * n2[2] - n1[2] * n2[1], n1[2] * n2[0] - n1[0] * n2[2], n1[0] * n2[1] - n1[1] * n2[0]], dtype=object)
        if all(c == 0 for c in cross):
            cop = True
    rep_num = check_polyhedron(verts, faces, {k2: np.array(v, dtype=float) for k2, v in co.items()})
    face0 = faces[0]
    # the butterfly: which edges cross (segments a1-b2 ... etc.)
    return {
        "top_hexagon": hexagon, "bottom_hexagon": [tuple(int(x) for x in co[("b", j)]) for j in range(1, 7)],
        "faces_exact_planar": planar, "every_edge_in_two_faces": two, "no_coplanar_adjacent_faces": not cop,
        "numeric_axioms": rep_num,
        "example_face_labels": [f"{s}{j}" for s, j in face0],
        "example_face_coords": [tuple(int(x) for x in co[v]) for v in face0],
        "n_faces": len(faces), "n_vertices": len(verts), "n_edges": len(edge_faces),
        "euler_characteristic": len(verts) - len(edge_faces) + len(faces),
    }


def regular_polygon_lattice_check():
    """Crystallographic restriction: a rational 2x2 or 3x3 matrix of finite order n has rational
    trace 2cos(2 pi/n) (2D) or 1+2cos(2 pi/n) (3D) -> n in {1,2,3,4,6}.  Record which n <= 12 pass,
    and explicit lattice examples."""
    passing = [n for n in range(3, 13) if sp.nsimplify(2 * sp.cos(2 * sp.pi / n)).is_rational]
    return {
        "n_with_rational_2cos(2pi/n)": passing,
        "Z2_regular_polygons": {"4": [(0, 0), (1, 0), (1, 1), (0, 1)]},
        "Z3_regular_polygons": {
            "3": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
            "4": [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
            "6": [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)],
        },
        "Z2_crossed_rectangle_bowtie": [(0, 0), (2, 1), (2, 0), (0, 1)],
        "Z2_crossed_isosceles_trapezoid_butterfly": [(0, 0), (3, 1), (4, 0), (1, 1)],
    }


# --------------------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------------------
def main():
    rows = parse_tables()
    log(f"Parsed {len(rows)} rows from Hill Tables 5-9 (pages 24-27).")
    assert len(rows) == 146, len(rows)
    issues = consistency(rows)

    by_orbit = Counter(r["orbit_type"] for r in rows)
    by_sym = Counter(r["symmetry"] for r in rows)
    by_family = Counter(ORBIT_TYPE_FAMILY[r["orbit_type"]] for r in rows)
    by_p = Counter(r["p"] for r in rows)
    by_q = Counter(r["q"] for r in rows)
    by_V = Counter(r["V"] for r in rows)
    by_pq = Counter(f"{{{r['p']},{r['q']}}}" for r in rows)
    by_dof = Counter(ORBIT_TYPE_DOF[r["orbit_type"]] for r in rows)
    self_dual = sorted(r["sym"] for r in rows if r["dual"] == r["sym"])
    fissary_duals = sorted(r["sym"] for r in rows if not r["dual_in_146"])
    chiral = sorted(r["sym"] for r in rows if not r["symmetry"].startswith("*"))
    by_sym_V = Counter((r["symmetry"], r["V"]) for r in rows)
    by_sym_p = Counter((r["symmetry"], r["p"]) for r in rows)

    log("\n== Tally by orbit type (Hill text, Sec. 5.2, says: " + str(HILL_TEXT_COUNTS) + ")")
    for k in sorted(by_orbit, key=lambda t: (ORBIT_TYPE_DOF[t], ORBIT_TYPE_VERTICES[t], t)):
        flag = "" if HILL_TEXT_COUNTS.get(k) == by_orbit[k] else "  <-- MISMATCH with Hill's sentence"
        log(f"  {k:4s} dof={ORBIT_TYPE_DOF[k]} |orbit|={ORBIT_TYPE_VERTICES[k]:4d}  count={by_orbit[k]:3d}{flag}")
    log("  orbit types with no noble polyhedra (Hill): CO, tT, rT, rP, sT, gT, gP")
    log("\n== Tally by symmetry group (orbifold -> Schoenflies)")
    for k, v in sorted(by_sym.items()):
        log(f"  {k:5s} ({ORBIT_TYPE_FAMILY and ORBIFOLD_TO_SCHOENFLIES[k]:2s}): {v}")
    log("\n== Tally by family:", dict(by_family))
    log("== Tally by face p-gon:", dict(sorted(by_p.items())))
    log("== Tally by vertex valence q:", dict(sorted(by_q.items())))
    log("== Tally by Schlaefli type:", dict(sorted(by_pq.items())))
    log("== Tally by vertex count:", dict(sorted(by_V.items())))
    log("== Tally by degrees of freedom of orbit type:", dict(sorted(by_dof.items())))
    log("== Self-dual (dual == self):", len(self_dual), self_dual)
    log("== Rows whose dual is fissary (not among the 146):", fissary_duals)
    log("== Chiral symmetry group (no reflections):", len(chiral))
    log("\n== Appendix A arithmetic inconsistencies (typos in the paper's table, by E=qV/2, F=2E/p and dual check):")
    for s in issues:
        log("   ", s)
    # Corrections forced by arithmetic: D-2 and D-7 have V=20,E=90,F=60 and duals {9,3} with V=60,E=90,F=20,
    # so they are {3,9}.  rD-5.2 (dual of ID-5 {4,8} 30/120/60) must be {8,4} 60/120/30: p=8 kept, E,F are typos.
    # tI-5.6 {5,5} <-> rD-5.7 {6,6} dual mismatch: resolved by item1_facetings.py (re-faceting the tI-5 orbit
    # from Hill's Table 10 location gives a {6,6} 532 polyhedron and only three {5,5} 532 ones) -> tI-5.6 is {6,6}, E=180.
    CORR = {"D-2": (3, 9), "D-7": (3, 9), "tI-5.6": (6, 6)}
    by_p_corr = Counter(CORR.get(r["sym"], (r["p"], r["q"]))[0] for r in rows)
    by_pq_corr = Counter("{%d,%d}" % CORR.get(r["sym"], (r["p"], r["q"])) for r in rows)
    log("== Tally by face p-gon AFTER corrections (D-2, D-7 -> {3,9}; tI-5.6 -> {6,6}, confirmed by item1_facetings.py):",
        dict(sorted(by_p_corr.items())))
    log("== Tally by Schlaefli type after corrections:", dict(sorted(by_pq_corr.items())))

    # lattice tests
    log("\n== Lattice realisability")
    par = check_432_parametrisation()
    log("  432 parametrisation check:", par)
    ico = icosahedral_obstruction()
    log("  icosahedral obstruction: trace(5-fold) =", ico)
    oct_tests = {name: rational_ratio_test(name, pat, prm) for name, (pat, prm) in OCT_ORBITS.items()}
    for name, t in oct_tests.items():
        log(f"  {name:5s} {t['pattern']:9s} lattice={t['lattice']!s:5s} ratios={t['coordinate_ratios']}  "
            f"a-minpoly={t.get('a_minpoly')} (deg {t.get('a_minpoly_degree')})"
            + (f"  b-minpoly={t['b_minpoly']} (deg {t['b_minpoly_degree']})" if 'b_minpoly' in t else ""))
    lattice_verdict = {}
    for r in rows:
        ot = r["orbit_type"]
        if ORBIT_TYPE_FAMILY[ot] == "icosahedral":
            lattice_verdict[r["sym"]] = ("no", "icosahedral symmetry: no invariant lattice (irrational character)")
        elif ot in ZERO_DOF_LATTICE:
            lattice_verdict[r["sym"]] = ("yes", f"explicit integer vertices {ZERO_DOF_LATTICE[ot]}")
        else:
            orbit = r["sym"].rsplit(".", 1)[0]
            t = oct_tests[orbit]
            lattice_verdict[r["sym"]] = ("yes" if t["lattice"] else "no", t["criterion"] + f"; a-minpoly {t.get('a_minpoly')}"
                                         + (f", b-minpoly {t['b_minpoly']}" if 'b_minpoly' in t else ""))
    n_yes = sum(1 for v in lattice_verdict.values() if v[0] == "yes")
    log(f"  => lattice polyhedra among the 146: {n_yes}: {[k for k, v in lattice_verdict.items() if v[0] == 'yes']}")

    # stephanoids
    log("\n== Stephanoids (Hill Defs 4.1/4.2) for n <= 12")
    st = enumerate_stephanoids(12)
    for s in st:
        log(f"  {s['kind']}({s['n']},{s['p']},{s['q']}) gcd={s['gcd']} polyhedron={s['is_nondegenerate_polyhedron']} "
            f"connected={s['connected']} V={s['V']} E={s['n_edges']} F={s['F']} chi={s['euler_characteristic']}")
    disc = [s for s in st if not s["connected"]]
    log("  disconnected (compound) cases:", [(s["kind"], s["n"], s["p"], s["q"], "gcd", s["gcd"], "comps", s["n_components"]) for s in disc])
    rule = all((s["gcd"] > 1 or s["n_even_p_even_q_odd"]) == (not s["connected"]) for s in st)
    log("  rule 'compound iff gcd(n,p,q)>1 or (PC with n,p even and q odd)' holds for all n<=12:", rule)
    lattice_steph = [s for s in st if (s["kind"] == "PC" and s["n"] in (3, 4, 6)) or (s["kind"] == "AC" and s["n"] in (2, 3))]
    log("  stephanoids whose orbit type is a lattice set (P_n: n in {3,4,6}; A_n: n in {2,3}):",
        [(s["kind"], s["n"], s["p"], s["q"], s["is_nondegenerate_polyhedron"]) for s in lattice_steph])
    pc = pc631_integer()
    log("  PC(6,3,1) integer realisation:", json.dumps({k: v for k, v in pc.items() if k != 'numeric_axioms'}, default=str))
    log("  PC(6,3,1) numeric axioms:", pc["numeric_axioms"])
    poly2d = regular_polygon_lattice_check()
    log("\n== 2D:", poly2d["n_with_rational_2cos(2pi/n)"])

    # figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MplPolygon
    palette = {"*332": "#2a78d6", "432": "#eb6834", "*432": "#1baf7a", "532": "#eda100", "*532": "#e87ba4"}
    order = sorted(by_orbit, key=lambda t: (ORBIT_TYPE_DOF[t], ORBIT_TYPE_VERTICES[t], t))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), facecolor="#fcfcfb", gridspec_kw={"width_ratios": [1.6, 1]})
    ax = axes[0]
    ax.set_facecolor("#fcfcfb")
    bottoms = {k: 0 for k in order}
    for sym in ["*332", "*432", "432", "*532", "532"]:
        vals = [sum(1 for r in rows if r["orbit_type"] == k and r["symmetry"] == sym) for k in order]
        ax.bar(order, vals, bottom=[bottoms[k] for k in order], color=palette[sym], width=0.72,
               label=f"{sym} ({ORBIFOLD_TO_SCHOENFLIES[sym]})", edgecolor="#fcfcfb", linewidth=1.5)
        for k, v in zip(order, vals):
            bottoms[k] += v
    for k in order:
        ax.text(k, bottoms[k] + 0.6, str(bottoms[k]), ha="center", va="bottom", fontsize=9, color="#52514e")
    ax.set_title("Hill (2026): the 146 nonprismatic noble polyhedra by orbit type and symmetry", fontsize=10.5, color="#0b0b0b", loc="left")
    ax.set_ylabel("count", color="#52514e")
    ax.tick_params(colors="#52514e", labelsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["left"].set_color("#c3c2b7"); ax.spines["bottom"].set_color("#c3c2b7")
    ax.yaxis.grid(True, color="#e6e5e1", linewidth=0.8); ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", title="symmetry (orbifold / Schoenflies)", title_fontsize=8.5)
    ax.text(0.99, 0.97, "lattice-realisable: 3 (T-1, O-1, C-1)", transform=ax.transAxes, ha="right", va="top", fontsize=9, color="#52514e")

    ax = axes[1]
    ax.set_facecolor("#fcfcfb")
    ax.set_aspect("equal")
    # butterfly faces: PC(5,3,1) and PC(6,3,1), drawn in the face plane
    def face_2d(n, p, q, h=0.7):
        co = stephanoid_coords("PC", n, h=h)
        _, faces = stephanoid_faces("PC", n, p, q)
        f = faces[0]
        P = np.array([co[v] for v in f])
        c = P.mean(axis=0)
        u = P[2] - P[0]; u /= np.linalg.norm(u)
        nrm = np.cross(P[1] - P[0], P[2] - P[0]); nrm /= np.linalg.norm(nrm)
        w = np.cross(nrm, u)
        return np.array([[np.dot(x - c, u), np.dot(x - c, w)] for x in P]), [f"{s}{j}" for s, j in f]
    for i, (n, p, q, col) in enumerate([(5, 3, 1, "#2a78d6"), (6, 3, 1, "#eb6834")]):
        pts, labels = face_2d(n, p, q)
        pts = pts / np.abs(pts).max() * 0.8          # normalise each face to fit a 1.6 x 1.6 box
        pts = pts + np.array([0.15, -2.0 * i])
        ax.plot(np.r_[pts[:, 0], pts[0, 0]], np.r_[pts[:, 1], pts[0, 1]], color=col, linewidth=2)
        ax.scatter(pts[:, 0], pts[:, 1], color=col, s=28, zorder=3, edgecolor="#fcfcfb", linewidth=1)
        for (x, y), lab in zip(pts, labels):
            ax.text(x, y + (0.09 if lab.startswith("a") else -0.09), lab, ha="center",
                    va="bottom" if lab.startswith("a") else "top", fontsize=8.5, color="#52514e")
        ax.text(-1.15, pts[:, 1].mean(), f"PC({n},{p},{q})", ha="right", va="center", fontsize=9, color="#0b0b0b")
    ax.set_title("Stephanoid face = crossed isosceles trapezoid ('butterfly')", fontsize=10.5, color="#0b0b0b", loc="left", pad=14)
    ax.set_xlim(-2.1, 1.3); ax.set_ylim(-3.55, 1.15)
    ax.axis("off")
    ax.text(-0.4, -3.5, "vertex order a1, b1+q, a1+p, b1+p-q alternates the two rings (Hill Def. 4.1);\nPC(6,3,1) is the only stephanoid type whose vertex set can lie in Z^3",
            ha="center", va="bottom", fontsize=8.5, color="#52514e")
    fig.tight_layout()
    fig.savefig(FIG, dpi=150, facecolor=fig.get_facecolor())
    log(f"\nfigure -> {FIG}")

    results = {
        "source": "Hill, arXiv:2607.28711v1, Appendix A Tables 5-9 (pp. 24-27), Appendix B Tables 10-11 (pp. 27-28)",
        "n_rows": len(rows),
        "rows": [{k: (str(v) if isinstance(v, Fraction) else v) for k, v in r.items() if k != "G"} for r in rows],
        "tally_by_orbit_type": dict(by_orbit),
        "hill_text_counts_sec5_2": HILL_TEXT_COUNTS,
        "tally_by_symmetry_orbifold": dict(by_sym),
        "tally_by_family": dict(by_family),
        "tally_by_face_p": {str(k): v for k, v in sorted(by_p.items())},
        "tally_by_valence_q": {str(k): v for k, v in sorted(by_q.items())},
        "tally_by_schlaefli": dict(sorted(by_pq.items())),
        "tally_by_vertex_count": {str(k): v for k, v in sorted(by_V.items())},
        "tally_by_symmetry_and_vertex_count": {f"{s} V={v}": c for (s, v), c in sorted(by_sym_V.items())},
        "tally_by_symmetry_and_face_p": {f"{s} p={p}": c for (s, p), c in sorted(by_sym_p.items())},
        "tally_by_dof": {str(k): v for k, v in sorted(by_dof.items())},
        "self_dual": self_dual,
        "rows_with_fissary_dual": fissary_duals,
        "chiral_count": len(chiral),
        "appendix_A_inconsistencies": issues,
        "forced_corrections": {"D-2": "{3,9}", "D-7": "{3,9}", "rD-5.2": "E=120,F=30 (type {8,4} kept)",
                               "tI-5.6": "{6,6}, E=180 (re-derived in item1_facetings.py; agrees with its dual rD-5.7)"},
        "tally_by_face_p_corrected": {str(k): v for k, v in sorted(by_p_corr.items())},
        "tally_by_schlaefli_corrected": dict(sorted(by_pq_corr.items())),
        "lattice": {
            "parametrisation_432": par,
            "icosahedral_obstruction": ico,
            "octahedral_orbit_tests": oct_tests,
            "verdict_per_polyhedron": {k: {"lattice": v[0], "reason": v[1]} for k, v in lattice_verdict.items()},
            "n_lattice_polyhedra_among_146": n_yes,
        },
        "stephanoids_n_le_12": st,
        "stephanoids_on_lattice_orbit_types": [(s["kind"], s["n"], s["p"], s["q"]) for s in lattice_steph],
        "PC_6_3_1_integer_realisation": pc,
        "two_dimensional": poly2d,
    }
    OUT.write_text(json.dumps(results, indent=1, default=str), encoding="utf-8")
    LOG.write_text("\n".join(_log_lines), encoding="utf-8")
    log(f"results -> {OUT}\nlog -> {LOG}")


if __name__ == "__main__":
    main()
