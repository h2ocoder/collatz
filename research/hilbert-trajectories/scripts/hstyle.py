"""Matplotlib styling for this thread's static figures.

One system for every figure: white surface, text in ink tokens (never in a
series colour), hairline solid grid, thin marks, sequential = one blue ramp,
categorical = a fixed validated order, diverging = blue <-> red around gray.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap

SURFACE = "#ffffff"
INK = "#191919"
INK2 = "#666666"
GRID = "#e7e7e7"
AXIS = "#c2c2c2"

# categorical slots, fixed order (never cycled past 8)
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = CAT

# sequential blue ramp, steps 100 -> 700
SEQ_STEPS = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
             "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
SEQ = LinearSegmentedColormap.from_list("seq_blue", SEQ_STEPS)
# sequential ramp that starts at the surface (for densities where 0 = nothing)
SEQ0 = LinearSegmentedColormap.from_list("seq_blue0", ["#ffffff"] + SEQ_STEPS)
# second sequential context: orange ramp
SEQ_ORANGE = LinearSegmentedColormap.from_list(
    "seq_orange", ["#ffffff", "#fde3d3", "#f9b48f", "#f47230", "#b8501c", "#7a3310"])
# diverging: blue <-> red with neutral gray midpoint
DIV = LinearSegmentedColormap.from_list(
    "div_br", ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f4a5a5", "#ec4647", "#8f1f20"])


def seq_listed(n: int, lo: float = 0.0, hi: float = 1.0) -> ListedColormap:
    """n discrete steps of the blue ramp (ordinal classes)."""
    return ListedColormap([SEQ(lo + (hi - lo) * i / max(1, n - 1)) for i in range(n)])


def apply():
    plt.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK2,
        "axes.titlecolor": INK,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "axes.axisbelow": True,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "grid.linestyle": "-",
        "xtick.color": INK2,
        "ytick.color": INK2,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "lines.linewidth": 1.6,
        "lines.markersize": 5,
        "legend.frameon": False,
        "legend.fontsize": 9,
        "figure.dpi": 110,
        "savefig.dpi": 160,
        "savefig.bbox": "tight",
        "image.interpolation": "nearest",
    })


def image_axes(ax, title=None):
    """Axes that hold an image: no grid, no ticks, hairline frame."""
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_color(AXIS)
        s.set_linewidth(0.8)
    if title:
        ax.set_title(title)


def note(fig, text, y=-0.01):
    """Small secondary-ink caption under a figure."""
    fig.text(0.01, y, text, color=INK2, fontsize=8.5, ha="left", va="top", wrap=True)


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
    print(f"wrote {path}", flush=True)
