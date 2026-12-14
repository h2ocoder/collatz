"""Build Catalogue.md: every result family of openai/math with a verdict against this repo.

Inputs
  external/openai-math/CONTENTS.md   the release's own table of contents (read as data only)
  scripts/verdicts.json              one verdict per family, written for this repo

Outputs
  Catalogue.md                       the note
  results/catalogue.json             the counts the other notes quote

Run from anywhere, in isolated mode because it reads a downloaded file:

    python -I research/openai-math-results/scripts/build_catalogue.py

The verdicts are judgements, not computations.  This script only joins them to the titles and
checks that the two lists name the same families.
"""
import html
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
VAULT = HERE.parent
ROOT = VAULT.parent.parent
CONTENTS = ROOT / "external" / "openai-math" / "CONTENTS.md"
COMMIT = "0a7d702ba75db81ba09de7600adeefcd637588c1"
URL = f"https://github.com/openai/math/blob/{COMMIT}/CONTENTS.md#family-"

ORDER = {"bears": 0, "adjacent": 1, "none": 2}
WORD = {"bears": "Bears on our work", "adjacent": "Adjacent", "none": "No bearing"}


def clean(s):
    s = re.sub(r"\$`(.*?)`\$", r"\1", s)
    s = re.sub(r"<[^>]+>", "", s)
    s = html.unescape(s).replace("&emsp;", "")
    return re.sub(r"\s+", " ", s).strip()


def read_families(path):
    src = path.read_text(encoding="utf-8")
    families, cur, unparsed = [], None, 0
    for cell in re.findall(r"<td>\s*(.*?)\s*</td>", src, flags=re.S):
        m = re.match(r"(?:<a name=\"family-\d+\"></a>)?\*\*(\d{3})\. (.*?)\*\*\s*(.*)", cell, flags=re.S)
        if m:
            cur = {"id": int(m.group(1)), "title": clean(m.group(2)).rstrip("."),
                   "lean": "lean/docs/" in cell, "papers": 0,
                   "anchor": cell.startswith('<a name="family-')}
            families.append(cur)
        elif re.match(r"&emsp;\[(.*?)\]\((preprints/[^)]+)\)", cell, flags=re.S) and cur is not None:
            cur["papers"] += 1
        else:
            unparsed += 1
    return families, unparsed


def cell(s):
    return s.replace("|", "\\|")


def number(f):
    """The family number, linked only where the pinned CONTENTS.md has an anchor for it."""
    i = f["id"]
    return f"[{i:03d}]({URL}{i:03d})" if f["anchor"] else f"{i:03d}"


def main():
    families, unparsed = read_families(CONTENTS)
    verdicts = json.loads((HERE / "verdicts.json").read_text(encoding="utf-8"))
    by_id = {v["id"]: v for v in verdicts}
    ids = [f["id"] for f in families]
    if unparsed or sorted(by_id) != sorted(ids) or len(by_id) != len(verdicts):
        sys.exit(f"mismatch: {len(ids)} families, {len(verdicts)} verdicts, {unparsed} unparsed cells")

    counts = Counter(v["verdict"] for v in verdicts)
    with_lean = sum(f["lean"] for f in families)
    papers = sum(f["papers"] for f in families)
    summary = {
        "commit": COMMIT,
        "families": len(families),
        "manuscripts": papers,
        "families_with_lean": with_lean,
        "first_id": min(ids),
        "last_id": max(ids),
        "missing_ids": [i for i in range(min(ids), max(ids) + 1) if i not in by_id],
        "verdicts": {k: counts[k] for k in ORDER},
        "bears": [i for i in ids if by_id[i]["verdict"] == "bears"],
        "adjacent": [i for i in ids if by_id[i]["verdict"] == "adjacent"],
    }
    (VAULT / "results").mkdir(exist_ok=True)
    (VAULT / "results" / "catalogue.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")

    title = {f["id"]: f for f in families}
    out = []
    out.append("---\ntags: [research, openai-math, catalogue]\n---\n")
    out.append("# Catalogue: every result family in openai/math, against this repo\n")
    out.append("Part of [[00 Index|OpenAI's maths results against this repo]].\n")
    out.append(
        f"The release (commit `{COMMIT[:7]}`, 12 December 2026) lists **{len(families)} result families** "
        f"holding **{papers} manuscripts**; {with_lean} family entries link a Lean page (the release README puts the formalized share of top-line results at about 42%). "
        f"The family numbers run from {min(ids)} to {max(ids)} with {len(summary['missing_ids'])} gaps.\n")
    out.append(
        "Each family was read (title, description, and for candidates the abstracts) and given one of "
        "three verdicts:\n\n"
        f"- **Bears on our work** ({counts['bears']}): the stated result, if true, can be applied to an "
        "object in this repo.\n"
        f"- **Adjacent** ({counts['adjacent']}): same area or a nearby object, but the statement does "
        "not apply as written. The reason says what is missing.\n"
        f"- **No bearing** ({counts['none']}): a different subject. A shared word or a shared number is "
        "not counted as a link.\n")
    out.append(
        "No manuscript mentions Collatz, 3x+1 or Syracuse. Every statement here is **Claimed (OpenAI)**: "
        "the manuscripts are unrefereed and were written by a model. The verdicts are our reading, not "
        "a computation. This note is generated by `scripts/build_catalogue.py` from `scripts/verdicts.json`. "
        "The numbers are those of the release's `CONTENTS.md`; a number is a link only where that file has an "
        "anchor for it (families 379 to 384 at the pinned commit).\n")

    for key in ("bears", "adjacent"):
        out.append(f"## {WORD[key]}\n")
        out.append("| No. | Family | Area | Lean | Why |")
        out.append("|---|---|---|---|---|")
        for i in ids:
            v = by_id[i]
            if v["verdict"] != key:
                continue
            f = title[i]
            out.append(f"| {number(f)} | {cell(f['title'])} | {cell(v['area'])} | "
                       f"{'yes' if f['lean'] else 'no'} | {cell(v['reason'])} |")
        out.append("")

    out.append("## All families\n")
    out.append("| No. | Family | Area | Lean | Verdict | Why |")
    out.append("|---|---|---|---|---|---|")
    for i in ids:
        v, f = by_id[i], title[i]
        out.append(f"| {number(f)} | {cell(f['title'])} | {cell(v['area'])} | "
                   f"{'yes' if f['lean'] else 'no'} | {WORD[v['verdict']]} | {cell(v['reason'])} |")
    out.append("")
    (VAULT / "Catalogue.md").write_text("\n".join(out), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
