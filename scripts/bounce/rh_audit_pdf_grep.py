"""RH/zeta audit helper (2026-10-03): extracts text from WebFetch-saved PDFs
(Opfer 2011, Tao 2019, Lagarias bibliographies I/II and 2010 overview, Rudnick-Waxman 2019,
Huang-Liu-Rudnick 2019, Devin 2021) with pypdf and context-greps them for zeta / Riemann /
Dirichlet series / L-function / Hecke / Baker / undecidability keywords. Also prints the one
arithmetic sanity check used in the audit: 0.886/sqrt(ln x) for x = 6e4, 1.5e5, 1e8 (expected
iid-normalised size of a prime character sum if its true scale is sqrt(x)/log x). Paths point at the
session tool-results folder; re-fetch the PDFs to rerun. No research computation lives here."""

# ---- part 1: extract + first keyword pass
import re, sys, pathlib
from pypdf import PdfReader
D = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
files = {"opfer":"webfetch-1791000595859-mqu5gl.pdf","tao":"webfetch-1791000605720-bpvqmd.pdf",
         "bib1":"webfetch-1791000691315-0jdc2f.pdf","bib2":"webfetch-1791000690359-0flt64.pdf","overview":"webfetch-1791000693586-7j2tqr.pdf"}
pat = re.compile(r"zeta|riemann|dirichlet series|l-function|l -function|hecke|grh|generalized riemann|random matrix|baker|transcenden|undecid|conway", re.I)
for k,f in files.items():
    r = PdfReader(str(D/f)); txt = "\n".join((p.extract_text() or "") for p in r.pages)
    (S/f"{k}.txt").write_text(txt, encoding="utf-8")
    print(f"=== {k}: {len(r.pages)} pages, {len(txt)} chars")
    lines = txt.splitlines()
    hits = [i for i,l in enumerate(lines) if pat.search(l)]
    print(f"  keyword lines: {len(hits)}")
    if k in ("opfer","tao","overview"):
        for i in hits[:60]:
            print("   ", i, lines[i].strip()[:200])

# ---- part 2: context grep (Hecke-angle papers, Opfer, Tao, Lagarias)
import re, pathlib
from pypdf import PdfReader
D = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
new = {"rudnick_waxman":"webfetch-1791000761389-tlcbm8.pdf","huang_liu_rudnick":"webfetch-1791000752567-5smu81.pdf","devin":"webfetch-1791000763751-dsvs1x.pdf"}
for k,f in new.items():
    r = PdfReader(str(D/f)); txt="\n".join((p.extract_text() or "") for p in r.pages); (S/f"{k}.txt").write_text(txt,encoding="utf-8")
    print(f"=== extracted {k}: {len(r.pages)} pages {len(txt)} chars")

def ctx(name, pat, before=1, after=2, maxhits=40, width=230):
    lines=(S/f"{name}.txt").read_text(encoding="utf-8").splitlines()
    rx=re.compile(pat, re.I); n=0
    print(f"\n##### {name} :: /{pat}/")
    for i,l in enumerate(lines):
        if rx.search(l):
            n+=1
            if n>maxhits: print("   ...more"); break
            blk=" ".join(x.strip() for x in lines[max(0,i-before):i+after+1])
            print(f" [{i}] {blk[:width]}")
    print(f"   ({n} hits)")

ctx("bib1", r"zeta|riemann|dirichlet series|l-function|l -function|hecke", 1, 3)
ctx("bib2", r"zeta|riemann|dirichlet series|l-function|l -function|hecke", 1, 3)
ctx("overview", r"zeta|riemann|dirichlet|l-function|hecke|baker|masser", 1, 2)
ctx("tao", r"Baker|Kontorovich", 2, 2)
ctx("opfer", r"withdraw|gap|incomplete|not complete|Berg|Meinardus|functional equation", 0, 1, 30)
ctx("rudnick_waxman", r"Theorem 1|Conjecture 1|GRH|Riemann Hypothesis|variance|Hecke \[|1920|1919", 0, 2, 30)
ctx("huang_liu_rudnick", r"Theorem 1|Theorem 1\.1|GRH|Riemann|exponent|K\^|narrow", 0, 2, 25)
ctx("devin", r"imaginary quadratic|Eisenstein|√ ?−3|sqrt|Q\(|Theorem 1|GRH|LI\b|linear independence", 0, 1, 30)

# ---- part 3: targeted pulls + arithmetic check
import re, pathlib, math
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
def L(name): return (S/f"{name}.txt").read_text(encoding="utf-8").splitlines()
def show(name, lo, hi, width=4000):
    print(f"\n##### {name}[{lo}:{hi}]"); print(" ".join(x.strip() for x in L(name)[lo:hi])[:width])
def ctx(name, pat, before=2, after=4, maxhits=8, width=600):
    lines=L(name); rx=re.compile(pat, re.I); n=0; print(f"\n##### {name} :: /{pat}/")
    for i,l in enumerate(lines):
        if rx.search(l):
            n+=1
            if n>maxhits: break
            print(f" [{i}] "+" ".join(x.strip() for x in lines[max(0,i-before):i+after+1])[:width])
show("bib1",1462,1480); show("bib1",2742,2756); show("bib1",3392,3402)
ctx("bib1", r"^\s*\d+\.\s*Riho Terras \(1976|^\s*\d+\.\s*C\. J\. Everett|^\s*\d+\.\s*Jeffrey C\. Lagarias \(1985\)|^\s*\d+\.\s*Daniel J\. Bernstein|^\s*\d+\.\s*Shalom Eliahou", 0, 6, 8, 900)
ctx("bib2", r"sufficient set|sufficient for the 3x|1 \(mod 16\)|mod 16", 1, 3, 6, 500)
show("rudnick_waxman",128,150)
ctx("huang_liu_rudnick", r"Coleman|Duke|Kubilius \[8\]|Ricci \[10\]", 0, 1, 8, 300)
print("\n##### arithmetic: 0.886/sqrt(ln x)")
for x in (60000,150000,1e8): print(x, round(0.886/math.sqrt(math.log(x)),3))
