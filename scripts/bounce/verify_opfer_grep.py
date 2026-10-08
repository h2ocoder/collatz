"""Verifier for the rh-literature probe (2026-10-03). Re-extracts the WebFetch-saved Opfer 2011
PDF (HBAM 2011-09) with pypdf and tests whether the probe's '0 hits for zeta|riemann|dirichlet|
l-function' is a real negative or an extraction artifact: prints PDF metadata, page/char counts,
counts of control words (Collatz, kernel, Berg, Meinardus, theorem), a hyphenation/whitespace-robust
keyword grep (text with all whitespace and hyphens stripped), the unicode zeta glyph check, the
title-page withdrawal note verbatim, and the abstract. Also greps the Lagarias bibliography extracts
for the Berg-Meinardus / Opfer / Wirsching / Bell entries. No research computation lives here."""
import re, sys, pathlib
from pypdf import PdfReader
D = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
f = D/"webfetch-1791000595859-mqu5gl.pdf"
r = PdfReader(str(f))
print("metadata:", dict(r.metadata or {}))
pages = [(p.extract_text() or "") for p in r.pages]
txt = "\n".join(pages)
print(f"pages={len(r.pages)} chars={len(txt)} empty_pages={sum(1 for t in pages if len(t.strip())<20)}")
print("chars/page:", [len(t) for t in pages])
for w in ["Collatz","kernel","Berg","Meinardus","Theorem","holomorphic","functional","the ","Opfer","Hamburg","3n+1","3n + 1"]:
    print(f"  count[{w!r}] = {len(re.findall(re.escape(w), txt))}")
# robust grep: collapse whitespace and hyphens so 'Rie-\nmann' and 'L -function' are caught
flat = re.sub(r"[\s\-\u00ad]+", "", txt).lower()
for kw in ["zeta","riemann","dirichlet","lfunction","hecke","eulerproduct","analyticcontinuation","primenumber","prime","ζ","mellin","naturalboundary","wirsching"]:
    print(f"  flat count[{kw}] = {flat.count(kw.lower())}")
print("unicode zeta glyphs in raw text:", txt.count("\u03b6"), " 'Riemann' case-insens raw:", len(re.findall("riemann", txt, re.I)))
print("\n===== page 1 verbatim =====")
print(pages[0][:3000])
print("\n===== lines mentioning withdraw/incomplete/Note =====")
for i,l in enumerate(txt.splitlines()):
    if re.search(r"withdraw|incomplete|not complete|Note added|has turned out", l, re.I):
        print(i, l.strip()[:300])
print("\n===== Berg/Meinardus/Delta_2/two-dimensional context =====")
lines = txt.splitlines()
n=0
for i,l in enumerate(lines):
    if re.search(r"two-dimensional|two dimensional|dimension two|\u22062|∆2|Δ2|D2|Theorem 3|Berg|Meinardus", l):
        n+=1
        if n>40: break
        print(f"[{i}]", " ".join(x.strip() for x in lines[max(0,i-1):i+2])[:260])
print("\n===== references section (last 2 pages) =====")
print("\n".join(pages[-2:])[:5000])
