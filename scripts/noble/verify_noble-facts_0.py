"""
verify_noble-facts_0.py -- skeptical check of the "noble-facts" claim about Hill's definition of a
noble polyhedron (arXiv:2607.28711v1, Defs. 2.1-2.4) and its comparison with Gruenbaum 1994.

What is checked (all against the local full-text dumps in sources/, no network):
  A. Metadata: arXiv id / date / page count of the Hill text dump.
  B. Each paraphrased element of Defs. 2.1-2.4, the symmetry definition (Sec. 2.2), the V-faced and
     wreath exclusions (p. 3), "up to similarity" (Thm 1.2, Sec. 5.2) and the Sec. 5.3 relaxation
     list is located verbatim (whitespace-insensitive, since pypdf drops spaces) and its PDF page
     is reported.
  C. Reference [10] of Hill is Gruenbaum "Polyhedra with hollow faces" (and its year as cited).
  D. Gruenbaum 1994's own framework: which of Hill's restrictions are already present there
     (epipedal = planar faces by default) and which are genuinely stricter in Hill (no coinciding
     vertices, no vertex revisits, every edge in EXACTLY two faces, no coplanar adjacent faces).
  E. Combinatorial check of the diamond condition of Def. 2.1 in rank 3: a rank-1 section is one of
     [min, edge], [vertex, face], [edge, max].  The claim glosses it as "each edge has 2 vertices and
     lies in exactly 2 faces", which omits [vertex, face].  We check all three on the PC(6,3,1)
     stephanoid of item 1 (integer coordinates from item1_results.json), and exhibit a toy face list
     in which the glossed two conditions hold but the omitted one fails (a face revisiting a
     vertex) -- the very mechanism Hill uses to exclude the V-faced polyhedra.

Outputs: verify_noble-facts_0.log, verify_noble-facts_0.json (same directory).
Run: /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/noble/verify_noble-facts_0.py
"""
from __future__ import annotations

import json
import re
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"
LOG = HERE / "verify_noble-facts_0.log"
OUT = HERE / "verify_noble-facts_0.json"
lines: list[str] = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    lines.append(s)


def squash(s: str) -> str:
    return re.sub(r"[\s¨ ]+", "", s).lower()


hill_py = (SRC / "hill2026_noble_pypdf.txt").read_text(encoding="utf-8")
hill_layout = (SRC / "hill2026_noble.txt").read_text(encoding="utf-8", errors="replace")
grun = (SRC / "grunbaum1994_hollow.txt").read_text(encoding="utf-8", errors="replace")

pages = {}
for chunk in hill_py.split("===== PAGE ")[1:]:
    num, _, body = chunk.partition(" =====")
    pages[int(num)] = body
pages_sq = {k: squash(v) for k, v in pages.items()}
res: dict = {}

# ---------------------------------------------------------------- A. metadata
m = re.search(r"arXiv:(\S+)\s+\[(\S+)\]\s+(\d+ \w+ \d{4})", hill_layout)
res["A_metadata"] = {"arxiv_header": m.group(0) if m else None, "n_pages": max(pages),
                     "pdf_date_line": re.search(r"(January|February|March|April|May|June|July|August|"
                                                r"September|October|November|December) \d+, 2026",
                                                hill_py).group(0)}
log("A. metadata:", res["A_metadata"])

# ---------------------------------------------------------------- B. phrases
PHRASES = {
    "Def2.1_head": "Definition 2.1.An abstract polyhedron is a partially ordered set",
    "Def2.1_bounded_rank3": "P is bounded and has rank 3",
    "Def2.1_diamond": "Every section of P that is of rank 1 contains exactly 4 elements",
    "Def2.1_connected": "All other sections are connected",
    "vertex_figure_is_polygon": "Being a section of rank 2, the vertex-figure will always be an abstract polygon",
    "Def2.2_realization": "is an abstract polyhedron P equipped with a map f from its vertices to Euclidean 3-space",
    "Def2.3_finite": "P is finite",
    "Def2.3_faithful": "the realization is injective and no two edges or faces have the exact same set of vertices",
    "Def2.3_planar": "all vertices within the face are mutually coplanar",
    "Def2.3_no_coplanar_adjacent": "No two faces sharing an edge may be coplanar",
    "nondegenerate_assumed": "Unless otherwise stated, we assume a polyhedron to be nondegenerate",
    "symmetry_def": "of the underlying abstract polytope of P such that the induced permutation on the vertices in the realization can be extended to an isometry",
    "Def2.4_noble": "A polyhedron is noble if it is both vertex-transitive and face-transitive",
    "Vfaced_excluded": "polyhedra such as the V-faced polyhedra mentioned in [10] will not be included; because their faces revisit vertices",
    "wreath_excluded": "The wreath polyhedra described in the same paper will not be counted due to the fourth restriction",
    "wreath_to_stephanoid": "would combine to form the stephanoid polyhedra",
    "compound_def": "A compound is generally any collection of polyhedra",
    "Thm1.2_similarity": "there are exactly 146 noble polyhedra up to similarity",
    "Sec5.2_similarity": "146 nonprismatic noble polyhedra up to similarity which satisfy Definition 2.3",
    "selfintersection_intro": "generalization also allows polyhedra to have self-intersections in addition to being nonconvex",
    "stephanoid_selfintersecting_faces": "consist of self-intersecting quadrilateral faces",
    "Sec5.3_head": "5.3 Generalizations",
    "Sec5.3_infinite": "Allowing infinite polyhedra",
    "Sec5.3_nonfaithful": "Allowing nonfaithful realizations",
    "Sec5.3_skew": "Allowing skew faces",
    "Sec5.3_coplanar": "Allowing coplanar faces sharing an edge",
    "Sec5.3_abstract": "Reducing restrictions on the abstract structure",
    "Sec5.3_compounds": "enumeration of noble compound polyhedra",
    "Sec5.3_other_ranks": "Investigating other ranks of polytopes",
}
found = {}
for key, ph in PHRASES.items():
    q = squash(ph)
    hits = [p for p, body in pages_sq.items() if q in body]
    found[key] = hits
    log(f"B. {key:34s} pages {hits}")
res["B_phrase_pages"] = found
res["B_all_found"] = all(found.values())
log("B. all phrases located:", res["B_all_found"])
res["B_hollow_mentions_in_hill"] = [p for p, b in pages_sq.items() if "hollow" in b]
log("B. pages of Hill containing the word 'hollow':", res["B_hollow_mentions_in_hill"],
    "(only the bibliography -> 'effectively hollow faces' is an interpretation, not Hill's wording)")

# ---------------------------------------------------------------- C. reference [10]
ref10 = re.search(r"\[10\]( Branko.*?)\[11\]", hill_py, re.S).group(1)
ref10 = " ".join(ref10.split())
res["C_ref10"] = ref10
log("C. Hill ref [10]:", ref10)

# ---------------------------------------------------------------- D. Gruenbaum 1994 framework
gq = squash(grun)
G = {
    "epipedal_default": "by\"polyhedron\"weshallmean\"full-dimensionalepipedalpolyhedron\"",
    "hollow_faced_named": "willbecalledhollow-faced",
    "faces_need_not_be_planar_in_general": "thereisnorequirementthatthefacesbeplanar",
    "edge_in_positive_even_number_of_faces": "anedgeofapositiveevennumberofdistinctfaces",
    "vertex_can_be_revisited": "a\"vertex\"canbevisitedmorethanonce",
    "coincidences_allowed": "thepossibilitythatadjacentorotherverticescoincide",
    "edges_length_0_allowed": "possiblyoflength0",
    "noble_defined": "isbothisogonalandisohedra",
    "wreath_from_crown": "eachofthequadranglesthatformacrownpolyhe",
}
res["D_gruenbaum"] = {k: (squash(v) in gq) for k, v in G.items()}
for k, v in res["D_gruenbaum"].items():
    log(f"D. Gruenbaum 1994 {k:40s} {v}")

# ---------------------------------------------------------------- E. diamond condition
def diamond_report(faces):
    """faces: list of cyclic vertex-label lists (abstract polygons as edge circuits).
    Returns the three rank-1-section sizes (as sets of observed values)."""
    edges = defaultdict(list)          # edge -> list of faces (with multiplicity)
    vf = defaultdict(int)              # (vertex, face) -> number of face edges through vertex
    for fi, f in enumerate(faces):
        for k in range(len(f)):
            a, b = f[k], f[(k + 1) % len(f)]
            edges[frozenset((a, b))].append(fi)
            vf[(a, fi)] += 1
            vf[(b, fi)] += 1
    min_edge = {len(e) + 2 for e in edges}                       # [min, e]: min, e, its vertices
    edge_max = {len(set(fl)) + 2 for fl in edges.values()}       # [e, max]
    vert_face = {c + 2 for c in vf.values()}                     # [v, F]
    return {"[min,edge]": sorted(min_edge), "[vertex,face]": sorted(vert_face),
            "[edge,max]": sorted(edge_max)}


pc = json.loads((HERE / "item1_results.json").read_text(encoding="utf-8"))["PC_6_3_1_integer_realisation"]
n, p, q = 6, 3, 1
w = lambda k: (k - 1) % n + 1
faces = []
for j in range(1, n + 1):
    faces.append([("a", j), ("b", w(j + q)), ("a", w(j + p)), ("b", w(j + p - q))])
    faces.append([("b", j), ("a", w(j + q)), ("b", w(j + p)), ("a", w(j + p - q))])
res["E_PC631_diamond"] = diamond_report(faces)
log("E. PC(6,3,1) rank-1 section sizes:", res["E_PC631_diamond"], "(all must be [4])")

# toy: face revisits vertex 0 (figure-eight 6-gon) used twice; glossed conditions hold, omitted fails
toy = [[0, 1, 2, 0, 3, 4], [0, 1, 2, 0, 3, 4]]
res["E_toy_revisit_diamond"] = diamond_report(toy)
log("E. toy face revisiting a vertex:", res["E_toy_revisit_diamond"],
    "-> edge conditions hold (4), [vertex,face] has size 6 at the revisited vertex")

# --------------------------------------------------------------- summary
res["verdict_notes"] = [
    "Defs 2.1-2.4, symmetry def, nondegeneracy assumption, V-faced and wreath exclusions, "
    "'up to similarity', Sec 5.3 list: all located verbatim on the stated pages.",
    "Gloss of the diamond condition omits the [vertex, face] case; that case is what excludes faces "
    "revisiting vertices (V-faced polyhedra).",
    "'No skew faces' is not a difference from Gruenbaum 1994 hollow-faced polyhedra, which are "
    "epipedal (planar faces) by default; genuine extra strictness in Hill: injective realisation, "
    "no vertex revisits, every edge in exactly two faces (Gruenbaum: a positive even number), "
    "no coplanar adjacent faces, no two faces with the same vertex set.",
    "Hill cites [10] as 1993 (Kluwer volume 440); the project cites it as 1994.",
]
OUT.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
LOG.write_text("\n".join(lines) + "\n", encoding="utf-8")
