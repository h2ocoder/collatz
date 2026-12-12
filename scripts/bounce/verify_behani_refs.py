"""Verifier helper (2026-10-03): extracts the WebFetch-saved Behani arXiv:2303.03203 PDF with pypdf
and greps it for Berg / Meinardus / Opfer / Wirsching / Lagarias / 'functional equation' / zeta /
Riemann, prints the reference-list entries and the operator definition context, to test whether
Behani 2023 is genuinely a follow-up to the Berg-Meinardus functional-equation programme (as the
rh-literature probe asserted) or an independent linear-dynamics paper. No research computation."""
import re, pathlib
from pypdf import PdfReader
D = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
r = PdfReader(str(D/"webfetch-1791001309068-ttg9uy.pdf"))
pages = [(p.extract_text() or "") for p in r.pages]
txt = "\n".join(pages)
print(f"pages={len(pages)} chars={len(txt)} empty={sum(1 for t in pages if len(t.strip())<20)}")
print("--- first 1200 chars"); print(txt[:1200])
lines = txt.splitlines()
pat = re.compile(r"Berg|Meinardus|Opfer|Wirsching|Lagarias|functional equation|zeta|Riemann|Dirichlet|Bell", re.I)
n=0
print("--- keyword contexts")
for i,l in enumerate(lines):
    if pat.search(l):
        n+=1
        if n>60: print("...more"); break
        print(f"[{i}]", " ".join(x.strip() for x in lines[max(0,i-1):i+2])[:300])
print(f"({n} keyword lines)")
print("--- operator definition context")
m=0
for i,l in enumerate(lines):
    if re.search(r"T\s*f|Tf\s*\(|define the operator|defined by|\(Tf\)", l) and m<8:
        m+=1; print(f"[{i}]", " ".join(x.strip() for x in lines[max(0,i-1):i+3])[:400])
print("--- last page (references)")
print("\n".join(pages[-2:])[-4000:])
