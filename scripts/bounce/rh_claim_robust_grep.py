"""Skeptical re-verification (2026-10-03) of the rh-literature probe's claim that no rigorous
RH/GRH result exists about the integer 3x+1 map.  Reads the probe's text extractions from the
session scratchpad (bib1 = Lagarias Bib I math/0309224v13; bib2 = Bib II math/0608208v6;
lagarias_bib1 = second (pypdf) extraction of Bib I; overview = arXiv 2111.02635; tao = 1909.03562;
opfer = Opfer 2011; ams_preview = AMS '100th Anniversary Problems' preview; lag85 = Lagarias 1985
HTML fragment) and performs:
  (1) a hyphenation/soft-hyphen/Unicode-robust keyword count on text with all whitespace and
      hyphens stripped (catches 'Rie-\nmann', 'L -func-\ntion'); files are decoded as UTF-8 with
      Latin-1 fallback because the pdftotext outputs contain raw 0xAD soft hyphens;
  (2) a literal re-run of the probe's reported regex, case-sensitive and -insensitive, to test the
      probe's '0 hits' statement ('hecke' is a substring of 'checked', 'gue' of 'argue');
  (3) the Tao line-3608 check and the year range of catalogued entries per corpus (coverage);
  (4) a check that the AMS preview's many 'Riemann' hits lie outside its 3x+1 section.
Pure literature audit; no research computation lives here.  Re-fetch PDFs if the .txt files are gone."""
import re, pathlib, unicodedata
S = pathlib.Path(r"C:\Users\darcy\AppData\Local\Temp\claude\C--repos-collatz\3d572779-60e0-4567-be31-7600238662c1\scratchpad")

def load(fn):
    b = (S/fn).read_bytes()
    try: return b.decode("utf-8")
    except UnicodeDecodeError: return b.decode("latin-1")

def flat(txt):
    return re.sub(r"[\s\-\u00ad\u2010-\u2014]+", "", unicodedata.normalize("NFKD", txt)).lower()

files = ["bib1.txt","lagarias_bib1.txt","bib2.txt","overview.txt","tao.txt","opfer.txt","ams_preview.txt","lag85/all.txt"]
kws = ["riemann","zeta","grh","randommatrix","hilbertpolya","dirichlet","benford","hooley","artin's","primitiveroot"]
print("=== (1) robust flattened keyword counts  [lfunction counted separately: hyphen+space variants only]")
for fn in files:
    if not (S/fn).exists(): print(fn, "missing"); continue
    txt = load(fn); f = flat(txt)
    lf = len(re.findall(r"l[\s\-\u00ad]*func", txt, re.I))      # real 'L-function' spellings only
    hk = len(re.findall(r"(?<![cC])[Hh]ecke", txt))              # Hecke, excluding 'checked'
    row = {k: f.count(k) for k in kws}
    print(f"  {fn:20s} lines={len(txt.splitlines()):5d} softhyph={txt.count(chr(0xad)):3d} zeta-glyph={txt.count(chr(0x3b6))} "
          f"Lfunction={lf} Hecke={hk} " + " ".join(f"{k}={v}" for k,v in row.items() if v))
    for kw in ["riemann","zeta","grh","randommatrix"]:
        if fn in ("ams_preview.txt",): continue
        for m in re.finditer(kw, f):
            print(f"      ctx[{kw}]: ...{f[max(0,m.start()-100):m.end()+100]}...")

print("\n=== (2) probe's literal regex  zeta|riemann|hecke|random matrix|adel|GUE")
rx_i = re.compile(r"zeta|riemann|hecke|random matrix|adel|GUE", re.I)
rx_s = re.compile(r"zeta|riemann|hecke|random matrix|adel|GUE")
for fn in ["bib1.txt","bib2.txt"]:
    lines = load(fn).splitlines()
    hi = [l for l in lines if rx_i.search(l)]; hs = [l for l in lines if rx_s.search(l)]
    words = {}
    for l in hi:
        for w in re.findall(r"\w*(?:zeta|riemann|hecke|random matrix|adel|gue)\w*", l, re.I):
            words[w.lower()] = words.get(w.lower(),0)+1
    print(f"  {fn}: case-insens line hits={len(hi)}  case-sens={len(hs)}  matched words={words}")

print("\n=== (3) Tao: lines matching zeta|riemann|dirichlet|L-function|GRH (1-indexed); corpus year ranges")
tl = load("tao.txt").splitlines()
for i,l in enumerate(tl,1):
    if re.search(r"zeta|riemann|dirichlet|L-function|GRH", l, re.I): print(f"  tao L{i}: {l.strip()[:150]}")
for fn in ["bib1.txt","bib2.txt","overview.txt","tao.txt"]:
    yrs = sorted(int(y) for y in re.findall(r"\((19[5-9]\d|20[0-2]\d)\)", load(fn)))
    hdr = load(fn)[:400].replace("\n"," ")
    ver = re.search(r"arXiv:\S+\s+\[math\.\w+\]\s+\d+ \w+ \d{4}", hdr)
    print(f"  {fn}: entries-with-year={len(yrs)} min={yrs[0] if yrs else None} max={yrs[-1] if yrs else None} "
          f"n>=2010={sum(y>=2010 for y in yrs)} header={ver.group(0) if ver else hdr[:80]!r}")

print("\n=== (4) AMS preview: Riemann hits vs the 3x+1 section")
al = load("ams_preview.txt").splitlines()
rh = [i for i,l in enumerate(al,1) if re.search("riemann", l, re.I)]
both = [i for i,l in enumerate(al,1) if re.search(r"(3x ?\+ ?1|collatz).*riemann|riemann.*(3x ?\+ ?1|collatz)", l, re.I)]
print(f"  Riemann lines: n={len(rh)} first={rh[0] if rh else None} last={rh[-1] if rh else None}; "
      f"lines with both 3x+1/Collatz and Riemann: {both}; first line of Skewes/1933 context: "
      f"{next((i for i,l in enumerate(al,1) if 'Skewes' in l), None)}")
