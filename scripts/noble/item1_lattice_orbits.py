"""
item1_lattice_orbits.py -- ITEM 1 (c): which noble polyhedra are lattice polyhedra?  Direct checks.

Builds on item1_catalogue.py (algebraic argument from Hill's minimal polynomials) and
item1_facetings.py (faceting engine).  Three computations:

 A. Sweep: every integer generating point (x,y,z), 0 <= x <= y <= z <= N, gcd 1, under each of the
    five tetrahedral/octahedral point groups (Oh = *432, O = 432, Td = *332, Th = 3*2, T = 332) in
    the standard frame.  Each orbit is a lattice point set (in Z^3).  Run the full noble-faceting
    search on it (all transitive nonprismatic subgroups of its symmetry group).  Hill's theorem
    predicts only the tetrahedron, octahedron and cube; this checks it directly for N = 7.
 B. High precision: for the 13 octahedral noble orbits with a free parameter (tO-1, tC-1, rC-1,
    sC-1..6, gC-1..3) recompute the generating point at 40 digits and search for an integer
    polynomial of degree <= 6 satisfied by each coordinate ratio (mpmath.findpoly).  Degree 1 would
    mean a rational ratio (lattice); also identifies sC-5 as the snub cube (ratio = tribonacci t).
 C. Exact: PC(6,3,1) on L = {v in Z^3 : x+y+z = 0 mod 3} = A2 (+) Z(1,1,1); its full symmetry group
    D6h (order 24) is generated exactly (sympy Rationals) and checked to preserve L and the vertex
    set, and to be NOT contained in Aut(Z^3) (no 6-fold rotation in the cube group).  The face
    a1 b2 a4 b3 lies in the coordinate plane z = 0 and is an integer antiparallelogram.

Outputs: item1_lattice_orbits.json / .log
Run:     /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/item1_lattice_orbits.py
"""
from __future__ import annotations

import json
import math
import sys
from itertools import permutations, product
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import item1_facetings as FX  # noqa: E402

LOG = HERE / "item1_lattice_orbits.log"
OUT = HERE / "item1_lattice_orbits.json"
_log = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    _log.append(s)


def signed_perms():
    out = []
    for P in permutations(range(3)):
        for S in product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for i, j in enumerate(P):
                M[i, j] = S[i]
            out.append(M)
    return out


SP = signed_perms()
GROUP_TESTS = {
    "*432 (Oh)": lambda m: True,
    "432 (O)": lambda m: np.linalg.det(m) > 0,
    "*332 (Td)": lambda m: FX.n_minus(m) % 2 == 0,
    "3*2 (Th)": lambda m: FX.perm_parity_even(m),
    "332 (T)": lambda m: FX.perm_parity_even(m) and FX.n_minus(m) % 2 == 0,
}
GROUPS = {k: [m for m in SP if t(m)] for k, t in GROUP_TESTS.items()}


def part_A(N=7):
    log(f"== A. noble facetings of integer-point orbits, 0 <= x <= y <= z <= {N}")
    log("   group orders:", {k: len(v) for k, v in GROUPS.items()})
    seen = {}
    hits = []
    n_orbits = 0
    for x in range(0, N + 1):
        for y in range(x, N + 1):
            for z in range(max(y, 1), N + 1):
                if math.gcd(math.gcd(x, y), z) != 1:
                    continue
                p = np.array([x, y, z], dtype=float)
                for gname, G in GROUPS.items():
                    pts = []
                    for g in G:
                        q = g @ p
                        if all(np.abs(q - r).max() > 1e-9 for r in pts):
                            pts.append(q)
                    X = np.array(pts)
                    if len(X) < 4 or np.linalg.matrix_rank(X - X.mean(0)) < 3:
                        continue
                    key = min(tuple(sorted(map(tuple, np.round(X @ m.T).astype(int).tolist()))) for m in SP)
                    if key in seen:
                        continue
                    seen[key] = (x, y, z, gname)
                    n_orbits += 1
                    Xn = X / np.linalg.norm(X[0])
                    old = FX._log[:]
                    polys, _ = FX.facet_orbit(f"({x},{y},{z}){gname.split()[0]}", Xn, "oct")
                    FX._log[:] = old
                    for P in polys:
                        hits.append({"point": (x, y, z), "group": gname, "V": len(X), "p": P["p"], "q": P["q"],
                                     "F": P["F"], "symmetry": P["symmetry"], "face": P["face"]["label"]})
    log(f"   distinct lattice orbits tested: {n_orbits}")
    log(f"   noble polyhedra found on them: {len(hits)}")
    for h in hits:
        log("    ", h)
    return {"N": N, "n_orbits": n_orbits, "hits": hits}


def part_B():
    log("\n== B. coordinate ratios of the octahedral noble orbits (40 digits, findpoly deg <= 6, |coeff| <= 1e6)")
    mp.mp.dps = 40
    B = FX.parse_appendix_b()
    out = {}
    t_trib = mp.findroot(lambda x: x ** 3 - x ** 2 - x - 1, 1.8)
    for r in B:
        ot = r["orbit"].split("-")[0]
        if ot not in ("tO", "tC", "rC", "sC", "gC"):
            continue
        a = mp.findroot(lambda x: FX.peval(r["a_poly"], x), mp.mpf(r["a_approx"]))
        b = mp.findroot(lambda x: FX.peval(r["b_poly"], x), mp.mpf(r["b_approx"])) if "b_poly" in r else None
        s2 = mp.sqrt(2)
        dist = {"tO": (0, a, 1), "tC": (a, 1, 0), "rC": (a, 0, 1), "sC": (a, b, 1), "gC": (a, b, 1)}[ot]
        A_, B_, C_ = [mp.mpf(v) for v in dist]
        pt = [A_, A_ + B_ * s2, A_ + (B_ + C_) * s2]       # Hill Def 3.12 chamber 0 <= x <= y <= z
        nz = [v for v in pt if abs(v) > mp.mpf(10) ** -30]
        ratios = [v / nz[0] for v in nz[1:]]
        polys = []
        for q in ratios:
            fp = None
            for deg in range(1, 7):
                fp = mp.findpoly(q, deg, maxcoeff=10 ** 6)
                if fp:
                    break
            polys.append({"ratio": mp.nstr(q, 20), "min_degree_found": (len(fp) - 1) if fp else ">6",
                          "poly": fp})
        rec = {"generating_point": [mp.nstr(v, 20) for v in pt], "ratios": polys,
               "rational_ratios": all(p["min_degree_found"] == 1 for p in polys)}
        if ot == "sC":
            srt = sorted(abs(v) for v in pt)
            rec["sorted_coords_over_min"] = [mp.nstr(v / srt[0], 15) for v in srt]
            rec["matches_snub_cube_(1,t,t^2)"] = bool(abs(srt[1] / srt[0] - t_trib) < mp.mpf(10) ** -25
                                                     and abs(srt[2] / srt[0] - t_trib ** 2) < mp.mpf(10) ** -25)
        out[r["orbit"]] = rec
        log(f"   {r['orbit']:5s} point ~ {[mp.nstr(v, 10) for v in pt]}  ratio degrees "
            f"{[p['min_degree_found'] for p in polys]}" + (f"  snub cube: {rec['matches_snub_cube_(1,t,t^2)']}"
                                                            if ot == "sC" else ""))
    log("   tribonacci t =", mp.nstr(t_trib, 20))
    return out


def part_C():
    log("\n== C. PC(6,3,1) on the hexagonal lattice L = {v in Z^3 : x+y+z = 0 mod 3}")
    R = sp.Rational
    hexagon = [sp.Matrix(v) for v in [(1, -1, 0), (1, 0, -1), (0, 1, -1), (-1, 1, 0), (-1, 0, 1), (0, -1, 1)]]
    one = sp.Matrix([1, 1, 1])
    top = hexagon
    bot = [v + one for v in hexagon]
    V = [tuple(v) for v in top + bot]
    centre = sum((sp.Matrix(v) for v in V), sp.zeros(3, 1)) / 12
    # rotation by 60 deg about (1,1,1), mirror swapping the layers (through the centre plane), mirror x<->y
    Rot = sp.Matrix([[2, -1, 2], [2, 2, -1], [-1, 2, 2]]) * R(1, 3)
    u = one / sp.sqrt(3)
    Hmir = sp.eye(3) - 2 * u * u.T                     # reflection in the plane x+y+z = const (through centre)
    Swap = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])

    def act(Mx, v):            # isometry fixing the centre
        return tuple(Mx * (sp.Matrix(v) - centre) + centre)

    gens = [Rot, Hmir, Swap]
    group = {tuple(sp.eye(3))}
    frontier = [sp.eye(3)]
    mats = [sp.eye(3)]
    while frontier:
        nxt = []
        for A_ in frontier:
            for g in gens:
                Cm = sp.simplify(g * A_)
                k = tuple(Cm)
                if k not in group:
                    group.add(k)
                    mats.append(Cm)
                    nxt.append(Cm)
        frontier = nxt
    Vset = set(V)
    preserves_V = all(set(act(m, v) for v in V) == Vset for m in mats)
    in_L = all(sum(v) % 3 == 0 for v in V)
    # lattice preservation: an isometry fixing c maps L+? -> check on the affine lattice: translate by a vertex
    # basis of L: (1,-1,0), (0,1,-1), (1,1,1); linear parts must map L to L
    basis = [sp.Matrix([1, -1, 0]), sp.Matrix([0, 1, -1]), sp.Matrix([1, 1, 1])]
    lin_preserves_L = all(all(all(x.is_integer for x in (m * b)) and sum(m * b) % 3 == 0 for b in basis) for m in mats)
    integral_in_Z3 = [all(x.is_integer for x in m) for m in mats]
    # translation part: x -> m(x - c) + c maps L-points to L-points? (c = (1/2,1/2,1/2))
    affine_preserves_L = all(all(all(x.is_integer for x in sp.Matrix(act(m, tuple(b)))) and
                                 sum(act(m, tuple(b))) % 3 == 0 for b in [sp.Matrix([0, 0, 0])] + basis)
                             for m in mats)
    face = [(1, -1, 0), (2, 1, 0), (-1, 1, 0), (1, 2, 0)]
    sides = [sp.sqrt(sum((sp.Matrix(face[(i + 1) % 4]) - sp.Matrix(face[i])).applyfunc(lambda t: t ** 2))) for i in range(4)]
    res = {"vertices": V, "centre": [str(c) for c in centre], "symmetry_group_order": len(mats),
           "group_preserves_vertex_set": preserves_V, "vertices_in_L": in_L,
           "linear_parts_preserve_L": lin_preserves_L, "affine_maps_preserve_L": affine_preserves_L,
           "n_elements_integral_on_Z3": sum(integral_in_Z3),
           "example_face": face, "face_side_lengths": [str(s) for s in sides],
           "face_plane": "z = 0"}
    log("   ", res)
    return res


def main():
    A = part_A(7)
    Bres = part_B()
    C = part_C()
    OUT.write_text(json.dumps({"A_integer_orbit_sweep": A, "B_octahedral_ratio_degrees": Bres,
                               "C_PC631_hex_lattice": C}, indent=1, default=str), encoding="utf-8")
    LOG.write_text("\n".join(_log), encoding="utf-8")
    log(f"\nresults -> {OUT}")


if __name__ == "__main__":
    main()
