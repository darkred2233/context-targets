"""Shared Nature-family v5 visual system, semantic palettes, and 1:1 audit/export helpers.

All outputs are isolated inside `D:/context-targets/figures_nature_v5/`.
Existing files in `docs/`, `results/tables/`, and `figures_nature/` are strictly read-only.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

SKILL_ASSETS = Path.home() / ".agents/skills/nature-figure-production/assets"
if str(SKILL_ASSETS) not in sys.path:
    sys.path.insert(0, str(SKILL_ASSETS))

from nature_style import (  # noqa: E402
    DIVERGING,
    GREY,
    MM,
    apply_style,
    audit_figure,
    clean_axes,
    darken,
    diverging_cmap,
    figure_spec,
    label_panels,
    lighten,
    lightness,
    new_figure,
    palette_report,
    panel_letter,
    reference_line,
    save_all,
    set_outdir,
    shared_legend,
)
from nature_quadrant import Partition, quadrants  # noqa: E402

V5_DIR = Path(__file__).resolve().parent
ROOT = V5_DIR.parent
CACHE_DIR = V5_DIR / "cache"
DRAWIO_DIR = V5_DIR / "drawio"

T_CLEAN = ROOT / "results/tables/v3_clean"
T_CHER = ROOT / "results/tables/v3_cheruiyot_sensitivity"
T_HARD = ROOT / "results/tables/v3_statistical_hardening"
T_P0P1 = ROOT / "results/tables/p0_p1"
T_DIAG = ROOT / "results/tables/diagnostics"

# ---------------------------------------------------------------------------
# Paper-wide semantic colour dictionary (CVD-safe, role-locked across Figs 1-7)
# Brick-red (#982B2D) is EXCLUSIVELY reserved for resistance / risk / alarms.
# ---------------------------------------------------------------------------
PAL = {
    "core":     "#0B75B3",  # Track 1 Core / Immune context / IFN-gamma / Sensitization (L* 47.0)
    "global":   "#008B7D",  # Track 1 Global / External validation cohort / Path A (L* 53.2)
    "tail":     "#3A9AB2",  # Tail comparator / T-cell dual benefit (L* 59.8)
    "risk":     "#982B2D",  # Resistance / Neg-Risk / Bidirectional alarm / RRA risk / Path D TSG (L* 35.2)
    "model":    "#D95F02",  # Cell-model variance / TNF-alpha / Path C targeted delivery (L* 54.8)
    "study":    "#3C5488",  # Study batch / Murine baseline / Expr & IUIS Gate (L* 36.6)
    "sd":       "#5B4B7A",  # Direction-agnostic Context SD comparator (L* 35.8)
    "dual":     "#1B7F5C",  # Dual-cytokine co-sensitization (L* 48.5)
    "amber":    "#C88A16",  # Secondary external study / highlight accent (L* 61.2)
    "muted":    "#7F8C9A",  # Pre-gated R4_Core & R4 / Sub-threshold reference (L* 58.4)
}

INK = "#222222"
TEXT_SOFT = "#404040"
LINE_GREY = "#848C94"
FAINT_GREY = "#B8C0C8"
FILL_GREY = "#F2F4F7"
VAL_TINT = "#E6F4F2"        # Quiet validation tint (external P0 / Top-25 enrichment zone)
RISK_TINT = "#FBEAE8"       # Quiet risk/warning tint
MISSING_FILL = "#DCE2E8"

# Fixed method ordering held identical across all benchmark panels
METHOD_ORDER = ["Core", "Global", "Tail", "RRA", "R4_Core", "R4"]
METHOD_LABELS = {
    "Core": "Core",
    "Global": "Global",
    "Tail": "Tail",
    "RRA": "RRA",
    "R4_Core": "R4_Core",
    "R4": "R4",
}
METHOD_COLORS = {
    "Core": PAL["core"],
    "Global": PAL["global"],
    "Tail": PAL["tail"],
    "RRA": PAL["risk"],
    "R4_Core": PAL["muted"],
    "R4": "#9BA5B0",
}

# Fixed external P0 study visual identities (colour + marker + linestyle)
P0_STUDIES = [
    (37732732, "Herzfeldt 2023 (HCT116, CTL)", PAL["core"], "o", "-"),
    (39592459, "Mikolajewicz 2024 (CT2A, in vivo)", PAL["global"], "D", "-"),
    (38091953, "Dufva 2023 (Blood NK, 5 models)", PAL["amber"], "^", "--"),
    (40929270, "Liu 2025 (MB49, CTL)", PAL["model"], "s", "-."),
    (38355622, "Liu 2024 (H929, CAR-T)", PAL["study"], "v", ":"),
]

# Functional assembly classification of Core Top-25 (aligned verbatim with v4 CN/EN text §2.6)
TOP25_MODULES = {
    "TNF / LUBAC / NF-κB": {
        "genes": {"RNF31", "TRAF2", "RBCK1", "RELA", "IKBKG", "TBK1", "BIRC2", "TNFAIP3", "OTULIN"},
        "color": "#D95F02",
        "marker": "s",
    },
    "Macroautophagy": {
        "genes": {"ATG10", "ATG12", "ATG5", "ATG7", "RB1CC1", "ATG101", "ATG3", "EI24", "ATG9A", "ATG14"},
        "color": "#1B7F5C",
        "marker": "o",
    },
    "IFN–JAK–STAT": {
        "genes": {"PTPN2", "SOCS1"},
        "color": "#0B75B3",
        "marker": "D",
    },
    "Other pathways": {
        "genes": {"MAP3K7", "VPS4B", "STUB1", "FITM2"},
        "color": "#6E7785",
        "marker": "^",
    },
}


def gene_module_info(gene: str) -> tuple[str, str, str]:
    """Return (module_name, color, marker) for a Top-25 candidate."""
    for m_name, cfg in TOP25_MODULES.items():
        if gene in cfg["genes"]:
            return m_name, cfg["color"], cfg["marker"]
    return "Other pathways", "#6E7785", "^"


# Shared 4-region cytokine partition classifier (Z <= -2.0 definitional screen threshold)
CYTOKINE_CLASSES = (
    "IFNγ-selective",   # TL: x <= -2, y > -2
    "Sub-threshold",    # TR: x > -2,  y > -2
    "Dual-cytokine",    # BL: x <= -2, y <= -2
    "TNFα-selective",   # BR: x > -2,  y <= -2
)
CYTOKINE_FILLS = ["#D5E8F2", "#EFEFEF", "#C2E5D3", "#F7DFD6"]
CYTOKINE_MARKS = {
    "IFNγ-selective": PAL["core"],
    "Sub-threshold":  "#7C858E",
    "Dual-cytokine":  PAL["dual"],
    "TNFα-selective": PAL["model"],
}


def build_cytokine_partition(z_cut: float = -2.0) -> Partition:
    """Construct the 4-region cytokine sensitizer classifier at `z_cut`."""
    return quadrants(z_cut, z_cut, names=CYTOKINE_CLASSES, colors=CYTOKINE_FILLS)


def balanced_diverging_cmap(name: str = "ct_diverging"):
    """13-step CVD-safe blue-warmwhite-brickred diverging colormap pinned to 0.5."""
    stops = [
        "#012A61", "#015696", "#0B75B3", "#4596CD", "#89CAEA", "#BBE6FA",
        "#E5F3FC", "#F4F2F0", "#FAD0CC", "#EE9D9F", "#DE6A69", "#C84747",
        "#982B2D",
    ]
    cmap = diverging_cmap(stops, neutral=7, name=name, n=256)
    cmap.set_bad(MISSING_FILL)
    return cmap


def export_v5(base: str, fig, spec, dpi: int = 600) -> dict:
    """Export 1:1 PDF, SVG, and high-res PNG with strict automated dimension/font audit."""
    set_outdir(V5_DIR)
    written = save_all(
        base,
        fig,
        spec=spec,
        dpi=dpi,
        formats=("pdf", "svg", "png"),
        tight=False,
        audit=False,
    )
    pdf_path = V5_DIR / "pdf" / f"{base}.pdf"
    report, violations = audit_figure(fig, spec=spec, pdf_path=pdf_path, verbose=True)
    if violations > 0:
        raise RuntimeError(f"{base} failed Nature 1:1 audit with {violations} violation(s): {report['notes']}")
    plt.close(fig)
    return {"written": written, "report": report}


if __name__ == "__main__":
    palette_report(PAL, name="CT_V5_SEMANTIC")
    cm = balanced_diverging_cmap()
    print("Neutral center hex:", mcolors.to_hex(cm(0.5)), "L*:", round(lightness(cm(0.5)), 1))
