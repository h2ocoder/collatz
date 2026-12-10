"""Shared paths, chart style and tree layout for the SCRUM-106 experiment scripts.

Every script in this folder writes its numbers to
research/collatz-tree-and-orbit-properties/results/<script>.json and its
figures to .../figures/. Colours are one validated palette (blue, orange,
aqua for identity; one blue ramp for magnitude), checked with the dataviz
palette validator in light mode.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

VAULT = ROOT / "research" / "collatz-tree-and-orbit-properties"
RESULTS = VAULT / "results"
FIGURES = VAULT / "figures"

# identity (categorical), in fixed order
BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
# chrome and ink
INK = "#191919"
INK_2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"
MUTED = "#c2c2c2"
SURFACE = "#ffffff"
# magnitude: one hue, light to dark
BLUE_RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
SEQUENTIAL = LinearSegmentedColormap.from_list("blue_ramp", BLUE_RAMP)


def style():
    """Quiet chart chrome: hairline grid, no box, system sans, text in ink not in data colour."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Segoe UI", "Helvetica Neue", "Arial", "DejaVu Sans"],
            "font.size": 10,
            "text.color": INK,
            "axes.titlesize": 12,
            "axes.titleweight": "semibold",
            "axes.titlelocation": "left",
            "axes.labelcolor": INK_2,
            "axes.edgecolor": AXIS,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "grid.linestyle": "-",
            "xtick.color": INK_2,
            "ytick.color": INK_2,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "lines.linewidth": 1.8,
            "lines.solid_capstyle": "round",
            "legend.frameon": False,
            "legend.fontsize": 9,
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "savefig.dpi": 160,
            "savefig.bbox": "tight",
        }
    )


def save_json(name, data):
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / f"{name}.json"
    path.write_text(json.dumps(data, indent=2, default=str), encoding="utf-8")
    print(f"wrote {path.relative_to(ROOT)}")
    return path


def save_fig(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    path = FIGURES / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    print(f"wrote {path.relative_to(ROOT)}")
    return path


def tidy_layout(kids, root):
    """Positions for a rooted tree: leaves take consecutive x slots, parents sit over their children.

    kids: dict node -> list of child nodes (missing or empty = leaf).
    Returns dict node -> (x, depth).
    """
    pos = {}
    next_x = [0]
    stack = [(root, 0, False)]
    while stack:
        node, d, expanded = stack.pop()
        ch = kids.get(node, [])
        if not ch:
            pos[node] = (float(next_x[0]), d)
            next_x[0] += 1
        elif expanded:
            xs = [pos[c][0] for c in ch]
            pos[node] = ((min(xs) + max(xs)) / 2, d)
        else:
            stack.append((node, d, True))
            for c in reversed(ch):
                stack.append((c, d + 1, False))
    return pos
