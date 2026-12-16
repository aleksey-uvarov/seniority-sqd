"""
plot_style.py
─────────────
Shared visual style constants and helpers for all notebooks in this project.

Imported by:
  - sqdlab/plots.py    (the report figures)
  - a few scripts under experiments/ (but_why follow-up, cheap pair orders, sampling from FCI)

Sections
--------
1. rcParams application
2. Wong (2011) colorblind-safe palette
3. Semantic style assignments (for N2 / multi-geometry adaptive comparisons)
4. Figure sizing constants
5. Panel label and reference-line helpers
"""

from __future__ import annotations

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import scienceplots  # noqa: F401  (registers "science" style on import)


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  1.  rcPARAMS APPLICATION                                                   ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def apply_style() -> None:
    """Activate SciencePlots base and apply all project rcParams overrides."""
    plt.style.use(["science", "no-latex"])
    plt.rcParams.update({
        # ── Typography ──
        "font.family":          "serif",
        "font.size":            12,
        "axes.titlesize":       13,
        "axes.labelsize":       14,
        "xtick.labelsize":      11,
        "ytick.labelsize":      11,
        "legend.fontsize":      11,
        # ── Lines & markers ──
        "lines.linewidth":      1.2,
        "lines.markersize":     5,
        # ── Axes ──
        "axes.linewidth":       0.6,
        "axes.grid":            False,
        "axes.spines.top":      False,
        "axes.spines.right":    False,
        # ── Ticks ──
        "xtick.direction":      "in",
        "ytick.direction":      "in",
        "xtick.major.width":    0.6,
        "ytick.major.width":    0.6,
        "xtick.minor.visible":  True,
        "ytick.minor.visible":  True,
        "xtick.top":            False,
        "ytick.right":          False,
        "xtick.minor.top":      False,
        "ytick.minor.right":    False,
        # ── Save ──
        "savefig.dpi":          300,
        "savefig.bbox":         "tight",
        "savefig.pad_inches":   0.05,
        "figure.dpi":           150,
    })


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  2.  WONG (2011) COLORBLIND-SAFE PALETTE                                    ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

CB_BLUE   = "#0072B2"
CB_ORANGE = "#E69F00"
CB_GREEN  = "#009E73"
CB_VERMIL = "#D55E00"
CB_PURPLE = "#CC79A7"
CB_SKY    = "#56B4E9"
CB_YELLOW = "#F0E442"

COLORS = {
    "blue":   CB_BLUE,
    "orange": CB_ORANGE,
    "green":  CB_GREEN,
    "vermil": CB_VERMIL,
    "purple": CB_PURPLE,
    "sky":    CB_SKY,
    "yellow": CB_YELLOW,
}


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  3.  SEMANTIC STYLE ASSIGNMENTS (N2 / multi-geometry adaptive comparisons)  ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

BASELINE_STYLES: dict = {
    "Uniform": {
        "color":  "grey",
        "marker": "o",
        "ls":     "--",
        "label":  "Uniform",
    },
    "Clairvoyant": {
        "color":  "k",
        "marker": "D",
        "ls":     "--",
        "label":  "Clairvoyant",
    },
}

ADAPTIVE_FAMILY_STYLES: dict = {
    ("diagonal", "Boltzmann"): {"color": CB_GREEN,  "marker": "o"},
    ("diagonal", "Exp"):       {"color": CB_ORANGE, "marker": "s"},
    ("diagonal", "none"):      {"color": CB_BLUE,   "marker": "^"},
    ("en",       "Boltzmann"): {"color": CB_VERMIL, "marker": "v"},
    ("en",       "Exp"):       {"color": CB_PURPLE, "marker": "P"},
    ("en",       "none"):      {"color": CB_SKY,    "marker": "X"},
}

_ADAPTIVE_LS = "-"


def method_style(scorer: str, approx_type: str) -> dict:
    """Return {color, marker, ls} for a given (scorer, approx_type) combo."""
    family = ADAPTIVE_FAMILY_STYLES.get(
        (scorer, approx_type),
        {"color": CB_BLUE, "marker": "o"},
    )
    return {**family, "ls": _ADAPTIVE_LS}


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  4.  FIGURE SIZING CONSTANTS                                                ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

FIGSIZE_2PANEL = (8.0, 3.7)
FIGSIZE_3PANEL = (8.0, 3.0)
FIGSIZE_1PANEL = (4.0, 3.4)
FIGSIZE_TALL2  = (4.0, 6.3)

COL_WIDTH  = 4.0   # inches per geometry column
ROW_HEIGHT = 3.2   # inches per n_rounds row

# ── Fe2S2-specific panel/figure sizes (set for the deleted plot_fe2s2.py) ────────
PANEL_WIDTH_2X2   = 4.6   # per-column width, plot_main_comparison_2x2
PANEL_HEIGHT_2X2  = 6.8   # total height, plot_main_comparison_2x2
PANEL_WIDTH_PERSEN  = 5.2  # per-seniority-panel width, plot_per_seniority
PANEL_HEIGHT_PERSEN = 4.6  # per-seniority-panel height, plot_per_seniority
FIGSIZE_SINGLE_LARGE = (8.0, 5.6)  # single-axes Fe2S2 figures (rotated-basis plots)


# ╔═══════════════════════════════════════════════════════════════════════════════╗
# ║  5.  PANEL LABELS & REFERENCE LINES                                         ║
# ╚═══════════════════════════════════════════════════════════════════════════════╝

def panel_label(ax, label: str, x: float = -0.12, y: float = 1.06) -> None:
    """Add a bold (a), (b), … label to a subplot axis."""
    ax.text(x, y, f"({label})", transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="top", ha="left")


CHEM_ACCURACY_HA = 0.0016  # 1 kcal/mol in Hartree


def chem_accuracy_handle() -> Line2D:
    """Return a Line2D legend handle for the chemical-accuracy reference."""
    return Line2D(
        [], [],
        color=CB_VERMIL, linestyle=":", linewidth=0.9,
        label=f"Chem. accuracy ({CHEM_ACCURACY_HA} Ha)",
    )
