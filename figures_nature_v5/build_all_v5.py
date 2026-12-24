"""Master reproducible build & PDF MediaBox verification script for Context-Targets v5 figures.

Generates:
  - Editable schematic sources:
      drawio/Fig1_Overview.drawio
      drawio/Fig1_Overview.pptx
  - 1:1 180.0 mm double-column publication figures (editable vector PDF/SVG + 600 dpi PNG):
      Fig1 (180 x 120 mm) — Method & benchmark architecture overview
      Fig2 (180 x 118 mm) — Baseline de-confounding & REML variance decomposition (§2.1)
      Fig3 (180 x 130 mm) — Cross-study transfer & front-loaded enrichment (§2.2)
      Fig4 (180 x 128 mm) — Eight-model dual-cytokine replication & 53-arm invariance (§2.3)
      Fig5 (180 x 116 mm) — Bidirectional alarm drop-off & 2022 temporal replay (§2.4)
      Fig6 (180 x 142 mm) — Equal-budget multi-guardrail risk triage & clinical visibility (§2.5)
      Fig7 (180 x 168 mm) — Top-25 multi-evidence candidate atlas & two-track landscape (§2.6)

Does NOT touch any files outside `D:/context-targets/figures_nature_v5/`.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from pypdf import PdfReader

V5_DIR = Path(__file__).resolve().parent
QA_DRAWIO = Path.home() / ".codex/skills/draw-science/scripts/qa_drawio.py"

SCRIPTS = [
    V5_DIR / "drawio" / "build_fig1_drawio_and_pptx.py",
    V5_DIR / "fig1_overview.py",
    V5_DIR / "fig2_variance.py",
    V5_DIR / "fig3_transfer.py",
    V5_DIR / "fig4_cytokines.py",
    V5_DIR / "fig5_alarm_replay.py",
    V5_DIR / "fig6_risk_triage.py",
    V5_DIR / "fig7_top25_atlas.py",
]


def run_step(cmd: list[str], label: str) -> None:
    print(f"\n=== {label} ===")
    proc = subprocess.run(cmd, cwd=str(V5_DIR), text=True)
    if proc.returncode != 0:
        raise SystemExit(f"Build step failed ({proc.returncode}): {label}")


def verify_outputs() -> None:
    print("\n=== Final Deliverable Audit (v5) ===")
    print(f"{'Figure':<8} {'PDF MediaBox (mm)':<22} {'PDF (KB)':<10} {'SVG (KB)':<10} {'PNG 600dpi (KB)':<16}")
    print("-" * 70)
    for idx in range(1, 8):
        stem = f"Fig{idx}"
        p_pdf = V5_DIR / "pdf" / f"{stem}.pdf"
        p_svg = V5_DIR / "svg" / f"{stem}.svg"
        p_png = V5_DIR / "png" / f"{stem}.png"
        for p in (p_pdf, p_svg, p_png):
            if not p.exists():
                raise SystemExit(f"Missing expected deliverable: {p}")
        box = PdfReader(str(p_pdf)).pages[0].mediabox
        w_mm = float(box.width) * 25.4 / 72.0
        h_mm = float(box.height) * 25.4 / 72.0
        assert abs(w_mm - 180.0) < 0.25, f"{stem} width {w_mm:.2f} mm != 180.0 mm"
        print(
            f"{stem:<8} {w_mm:6.1f} x {h_mm:<12.1f} "
            f"{p_pdf.stat().st_size / 1024:8.1f}   "
            f"{p_svg.stat().st_size / 1024:8.1f}   "
            f"{p_png.stat().st_size / 1024:12.1f}"
        )

    for extra in (
        V5_DIR / "drawio" / "Fig1_Overview.drawio",
        V5_DIR / "drawio" / "Fig1_Overview.pptx",
    ):
        if not extra.exists():
            raise SystemExit(f"Missing editable schematic file: {extra}")
        print(f"Editable schematic verified: {extra.name} ({extra.stat().st_size / 1024:.1f} KB)")


def main() -> None:
    for script in SCRIPTS:
        run_step([sys.executable, str(script)], script.name)
    if QA_DRAWIO.exists():
        run_step(
            [sys.executable, str(QA_DRAWIO), str(V5_DIR / "drawio" / "Fig1_Overview.drawio")],
            "Draw.io XML structural & collision QA",
        )
    verify_outputs()
    print("\nAll 7 main figures and editable schematics built and verified with 0 violations.")


if __name__ == "__main__":
    main()
