"""Shared semantic colour system, quadrant classifier and 1:1 export helpers.

Single source of truth imported by fig1.py .. fig6.py (`workflow.md` §2-3,
`palettes.md` §1-10, `quadrant.md` §12).
"""

from __future__ import annotations
from pathlib import Path
import shutil

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt

from nature_style import (
    DIVERGING,
    GREY,
    diverging_cmap,
    palette_report,
    save_all,
    set_outdir,
)
from nature_quadrant import Partition, quadrants

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
T_CLEAN = ROOT / "results/tables/v3_clean"
T_CHER = ROOT / "results/tables/v3_cheruiyot_sensitivity"
T_HARD = ROOT / "results/tables/v3_statistical_hardening"
SYNC_DIR = ROOT / "results/figures/manuscript_v4"

# ---------------------------------------------------------------------------
# Paper-wide semantic colour dictionary (<= 6 saturated hues, CVD-safe)
# Endpoints align with `DIVERGING` (#0B75B3 navy-blue vs #982B2D brick-red).
# ---------------------------------------------------------------------------
CT = {
    "context": "#0B75B3",    # Primary sensitization / Core / Immune context / IFN-gamma
    "teal":    "#009988",    # Secondary discovery / Global / Path A / Dual-cytokine
    "risk":    "#982B2D",    # Resistance / Risk / Bidirectional alarm / Path D TSG
    "model":   "#D95F02",    # Cell model / TNF-alpha / Path C targeted delivery
    "study":   "#3C5488",    # Study batch / Murine baseline / Gate-IUIS
    "amber":   "#DDAA33",    # Planned quota / Secondary comparator
}

INK = GREY["dark"]           # #333333 baselines, zero lines
TEXT_SOFT = GREY["text"]     # #404040 annotation text (`palettes.md` §10)
LINE_GREY = GREY["line"]     # #888888 neutral connectors
FAINT_GREY = GREY["faint"]   # #AAAAAA secondary reference lines
FILL_GREY = GREY["fill"]     # #F2F2F2 quiet band fills

# Fixed method ordering held constant across all panels in the paper (`panels.md` §1)
METHOD_ORDER = ["Core", "Global", "Tail", "RRA", "R4_Core", "R4"]

# ---------------------------------------------------------------------------
# Shared 4-region cytokine classifier (`quadrant.md` §5, §9, §12)
# Fills sit within ~8 L* of each other; marks share hue at 20-35 L* darker.
# Reading order for `quadrants(x_split, y_split)`: (TL, TR, BL, BR).
# ---------------------------------------------------------------------------
CYTOKINE_CLASSES = (
    "IFNγ-selective",        # TL: x <= -2, y > -2
    "Sub-threshold",         # TR: x > -2,  y > -2
    "Dual-cytokine",         # BL: x <= -2, y <= -2
    "TNFα-selective",        # BR: x > -2,  y <= -2
)
CYTOKINE_FILLS = ["#d5e8f1", "#ebebeb", "#bfe3d0", "#f6dfd6"]
CYTOKINE_MARKS = {
    "IFNγ-selective": "#0B75B3",
    "Sub-threshold":  "#7A7A7A",
    "Dual-cytokine":  "#1B7F5C",
    "TNFα-selective": "#C05640",
}


def build_cytokine_partition(z_cut: float = -2.0) -> Partition:
    """Construct the 4-region cytokine sensitizer classifier at `z_cut`."""
    return quadrants(z_cut, z_cut, names=CYTOKINE_CLASSES, colors=CYTOKINE_FILLS)


def export_1to1(base: str, fig, spec) -> list[str]:
    """Export exact 1:1 PDF/SVG/PNG with `tight=False` + `audit_figure()`,
    and mirror outputs to `results/figures/manuscript_v4/` for manuscript links.
    """
    set_outdir(HERE)
    written = save_all(
        base,
        fig,
        spec=spec,
        dpi=300,
        formats=("pdf", "svg", "png"),
        tight=False,
        audit=True,
    )
    SYNC_DIR.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        dst_sub = SYNC_DIR / ext
        dst_sub.mkdir(parents=True, exist_ok=True)
        src = HERE / ext / f"{base}.{ext}"
        shutil.copy2(src, dst_sub / f"{base}.{ext}")
        if ext in ("pdf", "png"):
            shutil.copy2(src, SYNC_DIR / f"{base}.{ext}")
    plt.close(fig)
    return written


if __name__ == "__main__":
    palette_report(CT, name="CT_SEMANTIC")
    _ = diverging_cmap()
    print("DIVERGING neutral stop verified:", DIVERGING[7])
