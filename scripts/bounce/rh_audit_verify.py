"""Verifier re-grep (2026-10-03) for the rh-literature probe's claim that no rigorous theorem links
RH/GRH to the integer 3x+1 map. Re-reads the probe's pypdf extractions of Lagarias bibliography I
(math/0309224), bibliography II (math/0608208) and the 2010/2021 overview (2111.02635) from the session
scratchpad and greps them with a WIDER pattern than the probe used (adds GRH / generalized Riemann /
Riemann hypothesis / Hooley / Artin / primitive root / Mellin / Dirichlet (any) / L(s / Benford /
functional equation). It separates true 'Hecke' hits from the 'checked' false positive, prints every
hit with context, and counts bibliography entries so the corpus size is explicit. Pure literature audit:
no research computation lives here. Re-run requires the scratchpad .txt files (re-fetch PDFs if gone)."""
import re, pathlib, sys
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")
docs = {"bib1 (math/0309224, 1963-1999)": "bib1.txt",
        "bib2 (math/0608208, 2000-2009)": "bib2.txt",
        "overview (2111.02635)": "overview.txt"}
groups = {
  "RH/GRH explicit": r"riemann hypothesis|generali[sz]ed riemann|\bGRH\b|\bRH\b(?! \d)",
  "zeta": r"zeta",
  "Riemann (any)": r"riemann",
  "Dirichlet (any)": r"dirichlet",
  "L-function / L(s": r"l-function|l -function|\bL\s?\(\s?s|L\(s,",
  "Hecke (true, not 'checked')": r"(?<![cC])hecke",
  "Hooley/Artin/primitive root": r"hooley|artin|primitive root",  # word-bounded: bare "artin" matched "starting"
  "Mellin": r"mellin",
  "Benford": r"benford",
  "functional equation": r"functional equation",
}
for label, fn in docs.items():
    txt = (S/fn).read_text(encoding="utf-8")
    lines = txt.splitlines()
    # count numbered bibliography entries: lines starting with "<n>." followed by a capital
    entries = len(re.findall(r"^\s*\d{1,3}\.\s+[A-Z]", txt, re.M))
    print(f"\n===== {label}: {len(txt)} chars, {len(lines)} lines, ~{entries} numbered entries")
    for g, pat in groups.items():
        rx = re.compile(pat, re.I if g not in ("RH/GRH explicit","L-function / L(s") else 0)
        if g == "RH/GRH explicit":
            rx = re.compile(r"riemann hypothesis|generali[sz]ed riemann|\bGRH\b", re.I)
        hits = [i for i,l in enumerate(lines) if rx.search(l)]
        print(f"  [{g}] {len(hits)} line hits")
        for i in hits[:12]:
            blk = " ".join(x.strip() for x in lines[max(0,i-1):i+2])
            print(f"     L{i}: {blk[:260]}")
        if len(hits) > 12: print(f"     ... {len(hits)-12} more")

# ---- part 2 (same session): extra corpora fetched by the verifier, text-extracted with pypdf into the scratchpad.
# rozier.txt = Rozier, 'Are the Collatz and abc conjectures related?', arXiv 2306.15284 / Exp. Math. 2025
# lagarias_rh_survey.txt = Lagarias, 'The Riemann Hypothesis: Arithmetic and Geometry' (2007)
# tao.txt = Tao 2019 (probe's extraction); ams_preview.txt = AMS '100th Anniversary Problems' preview (NOT Lagarias 1985)
extra = {
  "rozier.txt":            r"riemann|zeta|\bGRH\b|l-function|dirichlet",
  "lagarias_rh_survey.txt": r"3x\s*\+\s*1|collatz|syracuse|3n\s*\+\s*1",
  "tao.txt":               r"riemann|zeta|\bGRH\b|l-function|dirichlet|(?<![cC])hecke",
}
print("\n===== part 2: extra corpora")
for fn, pat in extra.items():
    f = S/fn
    if not f.exists(): print(f"  {fn}: missing"); continue
    lines = f.read_text(encoding="utf-8").splitlines(); rx = re.compile(pat, re.I)
    hits = [i for i,l in enumerate(lines) if rx.search(l)]
    print(f"  {fn}: {len(lines)} lines, /{pat}/ -> {len(hits)} hits")
    for i in hits[:6]: print("     L%d: %s" % (i, lines[i].strip()[:200]))
# probe-regex decomposition on bib1: real hits vs 'checked' false positives
probe = re.compile(r"zeta|riemann|dirichlet series|l-function|l -function|hecke", re.I)
for fn in ("bib1.txt","bib2.txt"):
    lines=(S/fn).read_text(encoding="utf-8").splitlines()
    hits=[i for i,l in enumerate(lines) if probe.search(l)]
    fp=[i for i in hits if re.search(r"checked",lines[i],re.I) and not re.search(r"(?<![cC])hecke|zeta|riemann|dirichlet series|l-function",lines[i],re.I)]
    print(f"  {fn}: probe-regex hits={len(hits)}, 'checked'-only false positives={len(fp)}, real={len(hits)-len(fp)}")
