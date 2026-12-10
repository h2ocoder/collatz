"""SCRUM-106 V1: build the interactive Collatz tree explorer.

One self-contained HTML page (no network, no libraries): pan and zoom the
tree, switch between every step and odd numbers only, colour the numbers by
a property, click a number for its orbit and its figures. The page computes
the tree itself; the only data baked in is the traffic count (how many of
1..N pass through each number), which is too slow to compute in a browser.

Run: python -X utf8 scripts/collatz_tree/build_explorer.py
Writes research/collatz-tree-and-orbit-properties/explorer.html
"""

import json
from pathlib import Path

import common

from collatz.tree import levels, traffic

LIMIT = 1_000_000
SMALL = 8192          # traffic for every n up to here (covers the odd tree view)
FULL_LEVELS = 30      # and for every number in the first 30 levels of the full tree

TEMPLATE = Path(__file__).with_name("explorer_template.html")
OUT = common.VAULT / "explorer.html"


def main():
    small, big = traffic(LIMIT, return_big=True)
    get = lambda n: int(small[n]) if n <= LIMIT else int(big.get(n, 0))  # noqa: E731
    data = {
        "limit": LIMIT,
        "small": [0] + [get(n) for n in range(1, SMALL + 1)],
        "big": {str(n): get(n) for _, members in levels(FULL_LEVELS) for n in members if n > SMALL},
    }
    html = TEMPLATE.read_text(encoding="utf-8")
    assert html.count("__TRAFFIC__") == 1 and html.count("__LIMIT__") == 1
    html = html.replace("__TRAFFIC__", json.dumps(data, separators=(",", ":"))).replace("__LIMIT__", f"{LIMIT:,}")
    OUT.write_text(html, encoding="utf-8", newline="\n")
    print(f"wrote {OUT.relative_to(common.ROOT)} ({OUT.stat().st_size / 1024:.0f} KB, "
          f"{len(data['small']) - 1:,} + {len(data['big']):,} traffic counts)")


if __name__ == "__main__":
    main()
