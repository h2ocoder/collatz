"""Fail if a Lean source in this package uses `sorry`, declares an axiom, or trusts the compiler.

Comments and docstrings are stripped first (Lean block comments nest), so these words may appear
in prose.  String literals are not stripped: a hit inside one fails the check, which is the safe
direction.

Run from `lean/CollatzHopf`:

    python scripts/check_sources.py            # scan the four libraries
    python scripts/check_sources.py --selftest # check the scanner itself
"""
import pathlib
import re
import sys

ROOTS = ("CollatzHopf", "MirrorMap", "PoSW", "Collatz")

PATTERNS = [
    ("sorry", re.compile(r"\bsorry\b|\bsorryAx\b")),
    ("admit (a synonym for sorry)", re.compile(r"\badmit\b")),
    ("stop (elaborates to sorry)", re.compile(r"^\s*stop\b", re.M)),
    ("axiom declaration", re.compile(
        r"^\s*(?:@\[[^\]]*\]\s*)*(?:(?:private|protected|noncomputable|unsafe)\s+)*axiom\b", re.M)),
    ("native_decide", re.compile(r"\bnative_decide\b|\+native\b")),
    ("bv_decide (uses a compiler-trust axiom)", re.compile(r"\bbv_decide\b")),
]


def strip_comments(src):
    """Blank out `-- …` line comments and nested `/- … -/` block comments, keeping newlines."""
    out, i, depth, n = [], 0, 0, len(src)
    while i < n:
        two = src[i:i + 2]
        if two == "/-":
            depth += 1
            i += 2
        elif depth and two == "-/":
            depth -= 1
            i += 2
        elif depth:
            if src[i] == "\n":
                out.append("\n")
            i += 1
        elif two == "--":
            while i < n and src[i] != "\n":
                i += 1
        else:
            out.append(src[i])
            i += 1
    return "".join(out)


def scan(text):
    """Yield (line number, what) for every forbidden construct in `text`."""
    code = strip_comments(text)
    for what, pattern in PATTERNS:
        for m in pattern.finditer(code):
            yield code.count("\n", 0, m.start()) + 1, what


def selftest():
    must_hit = [
        "theorem a : 1 = 1 := sorry",
        "theorem a : 1 = 1 := by\n  sorry",
        "  · sorry",
        "  | zero => sorry",
        "  case h => sorry",
        "  exact ⟨sorry, sorry⟩",
        "  refine ⟨?_, sorry⟩",
        "  all_goals sorry",
        "  exact foo sorry",
        "  fun _ => sorry",
        "  first | omega | sorry",
        "  admit",
        "  stop",
        "axiom cheat : False",
        "private axiom cheat : False",
        "@[simp] axiom cheat : False",
        "theorem a : 2 + 2 = 4 := by native_decide",
        "theorem a : 2 + 2 = 4 := by decide +native",
        "theorem a (x : BitVec 8) : x = x := by bv_decide",
        "/- a comment -/ theorem a : 1 = 1 := sorry",
    ]
    must_pass = [
        "-- sorry, this is prose",
        "/-- No `sorry`, no axiom, no `native_decide`. -/\ntheorem a : 1 = 1 := rfl",
        "/- outer /- nested sorry -/ still a comment: axiom -/\ntheorem a : 1 = 1 := rfl",
        "/-!\naxiom of choice, in prose at the start of a line\n-/",
        "theorem axiom_free : 1 = 1 := rfl  -- not sorry",
        "theorem sorry_free : 1 = 1 := rfl",
        "#print axioms Nat.add_comm",
    ]
    bad = [s for s in must_hit if not list(scan(s))] + [s for s in must_pass if list(scan(s))]
    for s in bad:
        print("selftest: wrong verdict on %r" % s)
    return not bad


def main():
    if "--selftest" in sys.argv:
        ok = selftest()
        print("selftest: %s" % ("ok" if ok else "FAILED"))
        return 0 if ok else 1
    files = []
    for root in ROOTS:
        files += sorted(pathlib.Path(root).rglob("*.lean"))
        top = pathlib.Path(root + ".lean")
        if top.exists():
            files.append(top)
    if not files:
        print("no Lean sources found: run this from lean/CollatzHopf")
        return 1
    hits = 0
    for path in files:
        for line, what in scan(path.read_text(encoding="utf-8")):
            print("%s:%d: %s" % (path.as_posix(), line, what))
            hits += 1
    print("%d files scanned, %d forbidden constructs" % (len(files), hits))
    return 1 if hits else 0


if __name__ == "__main__":
    sys.exit(main())
