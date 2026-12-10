---
tags: [collatz-tree, tool]
status: done
created: 2026-12-09
jira: SCRUM-106
---

# V1: the tree explorer

**What it is.** One HTML page, `explorer.html` in this folder. Open it in any browser. It needs no network and no install.

**What it does.**

- Draws the tree with 1 at the bottom. Drag to move, scroll or pinch to zoom, **Fit** to reset.
- **Every step / Odd numbers only** switches between the full tree and the odd tree of [[T1 The Tree and the Odd Tree]]. In the odd tree each line is labelled with its number of halvings.
- **Levels** sets how far up to draw (30 levels of the full tree is 3,518 numbers).
- **Colour** paints the numbers by: odd or even; remainder mod 3 (which decides the branches above, [[T3 Two Trees]]); prime or not; share of 1 to 1,000,000 passing through ([[T4 Watersheds]]); odd steps to reach 1; highest point of the orbit.
- **Click a number** for its orbit: level, odd steps and halvings, highest point, sum, last odd number before 1, prime factors, a small chart of the orbit, both ledgers of [[P2 Orbit Ledgers]] with the numbers filled in, and the values themselves.
- **Find** takes any number up to 10^12. If it is above the levels drawn, its whole route is hung on the tree. Try 27, then 703.
- **Table** lists the numbers drawn as text. **Dark** switches the colours. Arrow keys move between numbers once the drawing has focus.

**How it is built.** `scripts/collatz_tree/build_explorer.py` fills `explorer_template.html` with one table of data (the traffic counts, which are too slow to compute in a browser) and writes the page. Everything else is computed in the page, with exact integers for the orbits.

**Checked.** Rendered in headless Chrome in both colour schemes, both trees, with a hung route, with the table open, and at phone width. The figures in the panel for 27 and 703 match `collatz.properties.orbit_properties`.

**Limits.** At most 9,000 numbers are drawn at once. The odd tree is cut off at a bound you choose, because every odd number that is not a multiple of 3 has infinitely many odd numbers above it.
