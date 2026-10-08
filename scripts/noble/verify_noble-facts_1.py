"""verify_noble-facts_1.py -- independent check of the "146 noble polyhedra" count claim.

Skeptical verifier for the claim made by the item-1 build agent ("noble-facts"):
  * Hill 2026 (arXiv 2607.28711) Thm 1.2: excluding stephanoids and disphenoids there are
    exactly 146 noble polyhedra up to similarity; Thm 1.1: prismatic nobles are only
    stephanoids + disphenoids, all others finitely many.
  * Sec 5.2 split by orbit type: T,O,C,tO,tC,rC 1 each; I 4; ID 6; D 7; tI 17; tD 6; rD 19;
    sC 7; gC 3; sD 33; gD 38; none in CO,tT,rT,rP,sT,gT,gP.
  * The 146 rows of Tables 5-9 (pp. 24-27) tally to exactly these numbers.

This script does NOT import item1_catalogue.py.  It re-parses BOTH local text extractions
(sources/hill2026_noble_pypdf.txt and sources/hill2026_noble.txt) with its own regex,
checks for duplicates / gaps in the T-x.y numbering, compares with the Sec 5.2 sentence
(also re-parsed from the text, not hard-coded), checks V/E/F/Schlaefli arithmetic and
the dual pairing, and cross-checks item1_results.json.

Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 verify_noble-facts_1.py
Outputs: verify_noble-facts_1.log, verify_noble-facts_1.json (same directory).
"""
import json, re, os, sys
from collections import Counter, OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "sources")
out = []
def log(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.append(s)

def pages(txt):
    parts = re.split(r"===== PAGE (\d+) =====", txt)
    d = {}
    for i in range(1, len(parts), 2):
        d[int(parts[i])] = parts[i + 1]
    return d

ROW = re.compile(r"^\s*([A-Za-z]{1,2})-(\d+)(?:\.(\d+))?\s+\{(\d+),(\d+)\}\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S*532|\S*432|\S*332|532|432|332)\s+(\S+)\s*$")

def parse_rows(txt, pagerange):
    pg = pages(txt)
    rows = []
    for p in pagerange:
        if p not in pg:
            continue
        for line in pg[p].splitlines():
            m = ROW.match(line)
            if m:
                T, x, y, P, Q, V, E, F, sym, dual = m.groups()
                rows.append(dict(sym=f"{T}-{x}" + (f".{y}" if y else ""), T=T, x=int(x),
                                 y=int(y) if y else None, p=int(P), q=int(Q), V=int(V),
                                 E=int(E), F=int(F), group=sym, dual=dual, page=p))
    return rows

def sec52_counts(txt):
    i = txt.find("In total, there are 146 nonprismatic")
    seg = txt[i:i + 900].replace("\n", " ")
    res = {}
    m = re.search(r"one each in the orbit types (.*?)\, and (\w+)\,", seg)
    for t in re.split(r",\s*", m.group(1)) + [m.group(2)]:
        res[t.strip()] = 1
    for n, t in re.findall(r"(\d+) in the (\w+) orbit type", seg):
        res[t] = int(n)
    m2 = re.search(r"no noble polyhedra in the (.*?) orbit types", seg)
    none = [s.strip().replace("or ", "") for s in re.split(r",", m2.group(1))]
    return seg, res, none

result = OrderedDict()
for fname in ["hill2026_noble_pypdf.txt", "hill2026_noble.txt"]:
    path = os.path.join(SRC, fname)
    txt = open(path, encoding="utf-8", errors="replace").read()
    log(f"\n=== source: {fname}  ({len(txt)} chars)")
    # headline statements
    for key in ["exactly 146 noble polyhedra in addition", "there are exactly 146 noble polyhedra up to similarity",
                "the only noble polyhedra with a prismatic", "arXiv:2607.28711v1", "August 3, 2026"]:
        k = re.sub(r"\s+", " ", txt)
        log(f"  contains {key!r}: {key in k}")
    rows = parse_rows(txt, range(24, 28))
    syms = [r["sym"] for r in rows]
    dup = [s for s, c in Counter(syms).items() if c > 1]
    log(f"  rows parsed on pp.24-27: {len(rows)}; distinct symbols: {len(set(syms))}; duplicates: {dup}")
    # also check nothing on pp.28+ matches the row regex with noble-table form (Tables 10-13 are other data)
    extra = parse_rows(txt, range(28, 40))
    log(f"  rows matching same regex on pp.28-39 (should be fissary/other tables only): {len(extra)} {[r['sym'] for r in extra][:10]}")
    tally = Counter(r["T"] for r in rows)
    seg, claimed, none = sec52_counts(txt)
    log(f"  Sec 5.2 sentence counts (parsed): {claimed}  sum={sum(claimed.values())}")
    log(f"  Sec 5.2 'none in': {none}")
    log(f"  table tally: {dict(tally)} sum={sum(tally.values())}")
    agree = dict(tally) == claimed
    log(f"  table tally == Sec 5.2 sentence: {agree}")
    log(f"  types in 'none' list present in tables: {[t for t in none if tally.get(t)]}")
    # gaps in numbering within each orbit type
    gaps = {}
    by = {}
    for r in rows:
        by.setdefault(r["T"], []).append(r)
    for T, rs in by.items():
        xs = sorted(set(r["x"] for r in rs))
        if xs != list(range(1, max(xs) + 1)):
            gaps[T] = ("x", xs)
        for x in xs:
            ys = sorted(r["y"] for r in rs if r["x"] == x and r["y"] is not None)
            if ys and ys != list(range(1, max(ys) + 1)):
                gaps[f"{T}-{x}"] = ("y", ys)
    log(f"  numbering gaps (x or y not 1..max): {gaps}")
    # arithmetic: E = qV/2 = pF/2
    bad = [(r["sym"], r["p"], r["q"], r["V"], r["E"], r["F"]) for r in rows
           if not (2 * r["E"] == r["q"] * r["V"] and 2 * r["E"] == r["p"] * r["F"])]
    log(f"  rows violating 2E=qV=pF: {bad}")
    # dual pairing symmetric?
    S = {r["sym"]: r for r in rows}
    asym = []
    for r in rows:
        d = r["dual"]
        if d in S:
            if S[d]["dual"] != r["sym"]:
                asym.append((r["sym"], d, S[d]["dual"]))
            # dual swaps V<->F, E equal, p<->q
            o = S[d]
            if not (o["V"] == r["F"] and o["F"] == r["V"] and o["E"] == r["E"] and o["p"] == r["q"] and o["q"] == r["p"]):
                asym.append(("VEF-mismatch", r["sym"], (r["p"], r["q"], r["V"], r["E"], r["F"]), d, (o["p"], o["q"], o["V"], o["E"], o["F"])))
    notin = [(r["sym"], r["dual"]) for r in rows if r["dual"] not in S]
    log(f"  duals not among the rows: {notin}")
    log(f"  dual-pairing problems: {asym}")
    groups = Counter(r["group"].replace("∗", "*") for r in rows)
    log(f"  symmetry groups: {dict(groups)}")
    result[fname] = dict(n_rows=len(rows), n_distinct=len(set(syms)), duplicates=dup,
                         tally=dict(tally), sec52=claimed, sec52_none=none, agree=agree,
                         gaps=gaps, arithmetic_violations=bad, dual_problems=[str(a) for a in asym],
                         duals_not_in_list=notin, groups=dict(groups))

# cross-check builder's json
try:
    j = json.load(open(os.path.join(HERE, "item1_results.json"), encoding="utf-8"))
    keys = list(j.keys())
    log("\n=== item1_results.json top-level keys:", keys[:30])
    for k in keys:
        v = j[k]
        if isinstance(v, list) and v and isinstance(v[0], dict) and ("symbol" in v[0] or "sym" in v[0]):
            ss = [e.get("symbol", e.get("sym")) for e in v]
            mine = set(r["sym"] for r in parse_rows(open(os.path.join(SRC, "hill2026_noble_pypdf.txt"), encoding="utf-8").read(), range(24, 28)))
            log(f"  builder list '{k}': {len(ss)} entries; same symbol set as mine: {set(ss) == mine}; sym-diff: {sorted(set(ss) ^ mine)[:10]}")
except Exception as e:
    log("could not cross-check item1_results.json:", repr(e))

open(os.path.join(HERE, "verify_noble-facts_1.log"), "w", encoding="utf-8").write("\n".join(out) + "\n")
json.dump(result, open(os.path.join(HERE, "verify_noble-facts_1.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)

# ---- second, independent extraction (pdftotext-style layout, no page markers) ----
ROW2 = re.compile(r"^\s*([A-Za-z]{1,2})-(\d+)(?:\.(\d+))?\s+\{\s*(\d+)\s*,\s*(\d+)\s*\}\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S*\d{3})\s+(\S+)\s*$")
txt2 = open(os.path.join(SRC, "hill2026_noble.txt"), encoding="utf-8", errors="replace").read()
rows2 = []
for line in txt2.splitlines():
    m = ROW2.match(line)
    if m:
        T, x, y, P, Q, V, E, F, g, d = m.groups()
        rows2.append((f"{T}-{x}" + (f".{y}" if y else ""), T, int(P), int(Q), int(V), int(E), int(F), d))
s2 = [r[0] for r in rows2]
fiss = [r for r in rows2 if "-F" in r[0]]
main2 = [r for r in rows2 if "-F" not in r[0]]
log("\n=== second extraction hill2026_noble.txt (layout mode)")
log(f"  matching rows: {len(rows2)}; distinct: {len(set(s2))}; fissary-symbol rows: {[r[0] for r in fiss]}")
t2 = Counter(r[1] for r in main2 if "-F" not in r[0])
log(f"  tally (non-fissary rows): {dict(t2)} sum={sum(t2.values())}")
mine = set(r["sym"] for r in parse_rows(open(os.path.join(SRC, "hill2026_noble_pypdf.txt"), encoding="utf-8").read(), range(24, 28)))
log(f"  same symbol set as pypdf extraction: {set(r[0] for r in main2) == mine}; sym-diff: {sorted(set(r[0] for r in main2) ^ mine)}")
# per-row field agreement between the two extractions
P1 = {r["sym"]: (r["p"], r["q"], r["V"], r["E"], r["F"], r["dual"]) for r in parse_rows(open(os.path.join(SRC, "hill2026_noble_pypdf.txt"), encoding="utf-8").read(), range(24, 28))}
dis = [(r[0], P1.get(r[0]), r[2:]) for r in main2 if r[0] in P1 and P1[r[0]] != tuple(r[2:])]
log(f"  rows whose (p,q,V,E,F,dual) differ between extractions: {dis}")
result["second_extraction"] = dict(n_rows=len(main2), tally=dict(t2), same_set=set(r[0] for r in main2) == mine,
                                    field_disagreements=[str(d) for d in dis])
open(os.path.join(HERE, "verify_noble-facts_1.log"), "w", encoding="utf-8").write("\n".join(out) + "\n")
json.dump(result, open(os.path.join(HERE, "verify_noble-facts_1.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False)

# ---- Part 3: the builder's numerical re-derivation (item1_facetings.py) --------------------
# Re-run of item1_facetings.py in a scratch copy (52 s) reproduced item1_facetings.json/.log byte-for-byte
# apart from paths/timings: 105/105 orbits, 146 polyhedra.  Two further checks:
#  (a) Appendix-B rows whose printed approximation is NOT a root of the (pypdf-paired) minimal polynomial:
#      facet at the printed point and at the refined root.
#  (b) are the 146 reproduced polyhedra pairwise non-similar?  (signature at unit circumradius:
#      type, symmetry, inradius, sorted face edge lengths, sorted face chord lengths)
import io, contextlib, itertools
from collections import defaultdict
import numpy as np
sys.path.insert(0, HERE)
import item1_facetings as FF   # import only; its main() is not executed
Bp = {r["orbit"]: r for r in FF.parse_appendix_b()}
def facet(name, a, b):
    ot = name.split("-")[0]
    X, _ = FF.build_orbit(ot, a, b)
    with contextlib.redirect_stdout(io.StringIO()):
        polys, _ = FF.facet_orbit(name, X, "ico" if FF.ORBIT_TYPES[ot][0] == "*532" else "oct")
    return [(p["p"], p["q"], p["V"], p["E"], p["F"], p["symmetry"], round(p["inradius"], 9)) for p in polys]
log("\n=== Part 3a: Appendix-B rows with printed approximation off its printed polynomial")
badB = [o for o, r in Bp.items() if max(r.get("a_relres_at_approx", 0), r.get("b_relres_at_approx", 0)) > 1e-10]
p3a = {}
for o in badB:
    r = Bp[o]
    at_printed = facet(o, r["a_approx"], r.get("b_approx"))
    at_root = facet(o, r["a_refined"], r.get("b_refined"))
    log(f"  {o}: printed (a,b)=({r['a_approx']}, {r.get('b_approx')}) -> {at_printed};  refined root "
        f"({r['a_refined']:.12f}, {r.get('b_refined')}) -> {at_root}")
    p3a[o] = dict(printed=[r["a_approx"], r.get("b_approx")], refined=[r["a_refined"], r.get("b_refined")],
                  facetings_at_printed=at_printed, facetings_at_root=at_root)
log("  note: in the pypdf text gD-15 and gD-16 carry the SAME a-polynomial and the refined 'gD-15' a equals the")
log("  printed gD-16 a (0.55463631656377): the pypdf pairing of approximations with polynomials is scrambled in")
log("  places; the layout extraction (hill2026_noble.txt) is column-misaligned too.  Not resolvable from text.")
J = json.load(open(os.path.join(HERE, "item1_facetings.json"), encoding="utf-8"))
sig = []
for o, ps in J["polyhedra"].items():
    ot = o.split("-")[0]
    a = Bp[o]["a_refined"] if o in Bp else None
    b = Bp[o].get("b_refined") if o in Bp else None
    X, _ = FF.build_orbit(ot, a, b)
    X = np.asarray(X, float); X = X / np.linalg.norm(X, axis=1).max()
    for p in ps:
        Fv = X[p["generating_face_vertices"]]
        e = tuple(sorted(round(float(np.linalg.norm(Fv[i] - Fv[(i + 1) % len(Fv)])), 6) for i in range(len(Fv))))
        d = tuple(sorted(round(float(np.linalg.norm(Fv[i] - Fv[k])), 6) for i, k in itertools.combinations(range(len(Fv)), 2)))
        nrm = np.cross(Fv[1] - Fv[0], Fv[2] - Fv[0]); nrm /= np.linalg.norm(nrm)
        sig.append(((p["p"], p["q"], p["V"], p["E"], p["F"], p["symmetry"], round(abs(float(Fv[0] @ nrm)), 6), e, d), o, p["hill_symbol"]))
grp = defaultdict(list)
for s, o, h in sig:
    grp[s].append(h)
coll = [v for v in grp.values() if len(v) > 1]
unm = [(o, h) for s, o, h in sig if h == "UNMATCHED"]
log("\n=== Part 3b: pairwise non-similarity of the reproduced polyhedra")
log(f"  polyhedra: {len(sig)}; distinct similarity signatures: {len(grp)}; collisions: {coll}")
log(f"  UNMATCHED to a Hill row (after builder's D-2/D-7/rD-5.2 corrections): {unm}")
result["part3"] = dict(bad_appendixB_rows=p3a, n_reproduced=len(sig), n_distinct_signatures=len(grp),
                       collisions=coll, unmatched=unm)
result["arxiv_abs_page_webfetch_2026-10-03"] = dict(versions="v1 only, Thu 30 Jul 2026 17:16:34 UTC, 52 KB",
    categories="math.CO primary, math.MG cross-list", msc="51M20 (primary); 52B15, 52B10 (secondary)",
    comments="34 pages, 6 figures; GitHub Plasmath/noble-tools-revised")
open(os.path.join(HERE, "verify_noble-facts_1.log"), "w", encoding="utf-8").write("\n".join(out) + "\n")
json.dump(result, open(os.path.join(HERE, "verify_noble-facts_1.json"), "w", encoding="utf-8"), indent=1, ensure_ascii=False, default=str)
