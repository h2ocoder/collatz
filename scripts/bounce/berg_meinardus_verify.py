"""Verifier helper (2026-10-03, probe 'rh-literature' / claim: Berg-Meinardus reformulation).
Context-greps the pypdf text extractions already in the session scratchpad (made by
rh_audit_pdf_grep.py from WebFetch-saved PDFs): opfer.txt = Opfer, HBAM 2011-09;
bib1.txt / bib2.txt = Lagarias annotated bibliographies I (math/0309224) and II (math/0608208);
overview.txt = Lagarias 2010 overview. Pulls: Opfer's title-page withdrawal note, abstract,
the Berg-Meinardus theorem as Opfer states it, Opfer's refs [1]-[3]; Lagarias's entries and
annotations for Berg-Meinardus 1994/1995, Meinardus 1987, Meinardus 2001 (Dirichlet-series /
zeta formulation), Wirsching 2000. Pure text lookup; no research computation."""
import re, pathlib, sys
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
def L(n): return (S/f"{n}.txt").read_text(encoding="utf-8").splitlines()
def ctx(name, pat, before=1, after=3, maxhits=12, width=700):
    lines=L(name); rx=re.compile(pat, re.I); n=0; print(f"\n##### {name} :: /{pat}/")
    for i,l in enumerate(lines):
        if rx.search(l):
            n+=1
            if n>maxhits: print("   ...more"); break
            print(f" [{i}] "+" ".join(x.strip() for x in lines[max(0,i-before):i+after+1])[:width])
    print(f"   ({n} hits)")
def show(name, lo, hi, width=3000):
    print(f"\n##### {name}[{lo}:{hi}]"); print(" ".join(x.strip() for x in L(name)[lo:hi])[:width])

which = sys.argv[1] if len(sys.argv)>1 else "all"
if which in ("opfer","all"):
    show("opfer", 0, 60, 3500)
    ctx("opfer", r"withdraw|incomplete|turned out", 2, 3, 6)
    ctx("opfer", r"Abstract", 0, 12, 2, 1500)
    ctx("opfer", r"Theorem.*Berg|Berg.*Meinardus.*(show|prove|theorem)|two.?dimensional|dimension two|\bDelta|Δ", 1, 3, 12)
    ctx("opfer", r"^\s*\[1\]|^\s*\[2\]|^\s*\[3\]|^\s*\[4\]", 0, 2, 8, 400)
    ctx("opfer", r"zeta|riemann|dirichlet|L-function", 0, 1, 10)
if which in ("bib","all"):
    ctx("bib1", r"Berg.*Meinardus|Meinardus.*Berg", 0, 14, 6, 1800)
    ctx("bib1", r"Meinardus \(1987|Meinardus.*Syracuse|Preprint.*67", 0, 12, 4, 1500)
    ctx("bib1", r"Wirsching \(2000|Elemente der Math|Elem\. Math", 0, 10, 6, 1200)
    ctx("bib1", r"Dirichlet series|zeta", 2, 3, 10)
    ctx("bib2", r"Meinardus", 0, 16, 6, 2200)
    ctx("bib2", r"Dirichlet series|zeta function", 2, 4, 10)
    ctx("overview", r"Berg|Meinardus", 1, 4, 8)
if which == "part2":
    show("bib1", 518, 612, 6000)
    ctx("bib1", r"Meinardus", 0, 2, 20, 300)
    ctx("bib2", r"Meinardus|Wirsching \(2000|Elemente|Elem\. Math", 0, 10, 8, 1400)
    ctx("opfer", r"∆2\s*:?=|∆2 is|spanned|basis of|Lemma 2\.2|h\(z\) = c", 1, 3, 10, 700)
    ctx("opfer", r"^\s*\[5\]|^\s*\[6\]|^\s*\[7\]|^\s*\[8\]", 0, 2, 6, 400)
if which == "meinardus2001":
    # Meinardus 2001, Mannheimer Manuskripte 261 (MADOC 1608) -- WebFetch-saved PDF; may be a scan
    from pypdf import PdfReader
    D = pathlib.Path(r"C:\Users\darcy\.claude\projects\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\tool-results")
    r = PdfReader(str(D/"webfetch-1791001450920-el8re0.pdf"))
    txt = "\n".join((p.extract_text() or "") for p in r.pages)
    (S/"meinardus2001.txt").write_text(txt, encoding="utf-8")
    print("pages:", len(r.pages), "chars:", len(txt))
    print(txt[:3000])
    ctx("meinardus2001", r"zeta|Dirichlet|null space|kernel|Riemann|zero", 1, 2, 25, 500)
if which == "meinardus2001b":
    show("meinardus2001", 60, 80, 1500)
    show("meinardus2001", 100, 160, 4000)
    show("meinardus2001", 436, 475, 3000)
