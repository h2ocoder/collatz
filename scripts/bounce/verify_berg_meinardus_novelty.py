"""Verifier (2026-10-03, lens: novelty & framing) for the rh-literature probe's claim that the
Berg-Meinardus functional-equation reformulation of Collatz is a rigorous equivalence with
"no zeta content".  Pure text lookup on PDF extracts already saved in the session scratchpad
(opfer.txt = Opfer HBAM 2011-09; meinardus2001.txt = Meinardus, Mannheimer Manuskripte 261
(MADOC 1608); bib1.txt = Lagarias annotated bibliography I, math/0309224) plus a fresh pypdf
extraction of Neklyudov arXiv 2106.11859v9 (WebFetch-saved).  Reports: keyword counts for
zeta/Riemann/Dirichlet in Opfer vs Meinardus 2001; Meinardus 2001 Theorem 2 (Dirichlet-series
form with zeta(s) spanning the conjectured null space); Lagarias Bib I entry 20 (equivalence
statement) and entry 30 (Burckel = undecidability, not a power-series equivalence); Neklyudov's
operator definitions and which operator's fixed points encode cycles.  No research computation.
Run:  /c/repos/collatz/.venv/Scripts/python.exe -X utf8 scripts/bounce/verify_berg_meinardus_novelty.py
"""
import re, pathlib, sys

S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
TR = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
NEK_PDF = TR / "webfetch-1791002533777-oymqyv.pdf"

def load(name):
    return (S / f"{name}.txt").read_bytes().decode("utf-8", errors="replace")

def counts(label, txt):
    flat = re.sub(r"[\s\-\u00ad]+", "", txt).lower()
    print(f"\n== keyword counts: {label} ({len(txt.splitlines())} lines, {len(txt)} chars)")
    for kw in ["zeta", "riemann", "dirichlet", "lfunction", "eulerproduct", "nullspace", "naturalboundary", "hardy", "collatz"]:
        print(f"   {kw:16s} {flat.count(kw)}")

def ctx(label, txt, pat, before=0, after=2, maxhits=6, width=700):
    lines = txt.splitlines(); rx = re.compile(pat, re.I); n = 0
    print(f"\n== {label} :: /{pat}/")
    for i, l in enumerate(lines):
        if rx.search(l):
            n += 1
            if n > maxhits:
                print("   ...more"); break
            print(f" [{i}] " + " ".join(x.strip() for x in lines[max(0, i - before):i + after + 1])[:width])
    print(f"   ({n} hits)")

opfer = load("opfer"); mein = load("meinardus2001"); bib1 = load("bib1")

counts("Opfer 2011 (HBAM 2011-09)", opfer)
counts("Meinardus 2001 (Mannheimer Manuskripte 261)", mein)

print("\n== Opfer title-page withdrawal note")
ctx("opfer", opfer, r"withdraw|turned out to be incomplete", 1, 2, 3, 600)

print("\n== Meinardus 2001: abstract + Theorem 2 (Dirichlet-series equivalence)")
ctx("meinardus2001", mein, r"null space of dimension 1", 1, 2, 1, 900)
ctx("meinardus2001", mein, r"Theorem 2", 0, 8, 1, 1400)
ctx("meinardus2001", mein, r"classical methods due to Riemann", 2, 1, 1, 700)

print("\n== Lagarias Bib I entry 20 (Berg-Meinardus 1994): equivalence sentence")
ctx("bib1", bib1, r"^20\. Lothar Berg", 0, 3, 1, 700)
print("\n== Lagarias Bib I entry 30 (Burckel 1994): what it actually proves")
ctx("bib1", bib1, r"^30\. Serge Burckel", 0, 6, 1, 900)

# --- Neklyudov arXiv 2106.11859v9 ---
if NEK_PDF.exists():
    from pypdf import PdfReader
    r = PdfReader(str(NEK_PDF))
    nek = "\n".join((p.extract_text() or "") for p in r.pages)
    (S / "neklyudov.txt").write_text(nek, encoding="utf-8")
    print(f"\n== Neklyudov extracted: {len(r.pages)} pages, {len(nek)} chars -> scratchpad/neklyudov.txt")
    counts("Neklyudov 2106.11859v9", nek)
    ctx("neklyudov", nek, r"Abstract", 0, 14, 1, 2200)
    ctx("neklyudov", nek, r"Definition 1|Define operator|we define (the )?operator", 0, 6, 4, 900)
    ctx("neklyudov", nek, r"Theorem \d+\..*(cycle|fixed point)|correspond to (the )?fixed points", 0, 5, 6, 900)
    ctx("neklyudov", nek, r"trivial fixed point|non-?trivial fixed", 1, 3, 6, 800)
    ctx("neklyudov", nek, r"H\^?2|Hardy", 0, 3, 8, 600)
    ctx("neklyudov", nek, r"Berg|Meinardus", 0, 2, 8, 500)
else:
    print("\n[Neklyudov PDF not found at", NEK_PDF, "]")
