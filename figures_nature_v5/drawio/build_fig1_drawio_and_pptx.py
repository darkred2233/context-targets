"""Build editable `.drawio` (diagrams.net uncompressed XML) and native `.pptx`
sources for Figure 1: Context-Targets Benchmark & Two-Track Architecture Overview.

Follows `draw-science` rules:
  * 10/20 px strict grid alignment (`pageWidth=1440, pageHeight=920`, `math="1"`).
  * Semantic composite glyphs built from editable primitives (matrix tiles,
    shrinkage weight bars, shared-NSG topology nodes, LOSO exclusion tiles,
    temporal split bar) with labels placed cleanly outside primitives.
  * Clean orthogonal routing corridors with zero edge-through-box crossings.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

HERE = Path(__file__).resolve().parent
V5_DIR = HERE.parent


def _hex_rgb(h: str) -> RGBColor:
    h = h.lstrip("#")
    return RGBColor(int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16))


def build_drawio() -> Path:
    HERE.mkdir(parents=True, exist_ok=True)
    out_path = HERE / "Fig1_Overview.drawio"

    mxfile = ET.Element("mxfile", host="app.diagrams.net", type="device")
    diag = ET.SubElement(mxfile, "diagram", id="ct-fig1-overview", name="Fig1_Context_Targets_Overview")
    model = ET.SubElement(
        diag,
        "mxGraphModel",
        dx="1440",
        dy="920",
        grid="1",
        gridSize="10",
        guides="1",
        tooltips="1",
        connect="1",
        arrows="1",
        fold="1",
        page="1",
        pageScale="1",
        pageWidth="1440",
        pageHeight="920",
        math="1",
        shadow="0",
    )
    root = ET.SubElement(model, "root")
    ET.SubElement(root, "mxCell", id="0")
    ET.SubElement(root, "mxCell", id="1", parent="0")

    def add_box(cid: str, x: int, y: int, w: int, h: int, val: str, style: str) -> None:
        cell = ET.SubElement(root, "mxCell", id=cid, value=val, style=style, vertex="1", parent="1")
        ET.SubElement(
            cell,
            "mxGeometry",
            x=str(x),
            y=str(y),
            width=str(w),
            height=str(h),
            attrib={"as": "geometry"},
        )

    def add_edge(eid: str, src: str, dst: str, style: str, points: list[tuple[int, int]] | None = None) -> None:
        cell = ET.SubElement(
            root, "mxCell", id=eid, value="", style=style, edge="1", parent="1", source=src, target=dst
        )
        geo = ET.SubElement(cell, "mxGeometry", relative="1", attrib={"as": "geometry"})
        if points:
            arr = ET.SubElement(geo, "Array", attrib={"as": "points"})
            for px, py in points:
                ET.SubElement(arr, "mxPoint", x=str(px), y=str(py))

    # Styles (`draw-science` style-guide.md)
    ST_CONT_NEUTRAL = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=4;fillColor=#F7F9FC;strokeColor=#CFD8E3;"
        "fontColor=#1F2933;fontFamily=Arial;fontSize=12;fontStyle=1;align=left;verticalAlign=top;spacing=10;"
    )
    ST_CONT_TRACK1 = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=4;fillColor=#EDF5FB;strokeColor=#8AB8D9;"
        "fontColor=#0B4F80;fontFamily=Arial;fontSize=12;fontStyle=1;align=left;verticalAlign=top;spacing=10;"
    )
    ST_CONT_TRACK2 = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=4;fillColor=#FCF3F2;strokeColor=#DDA6A4;"
        "fontColor=#7A2022;fontFamily=Arial;fontSize=12;fontStyle=1;align=left;verticalAlign=top;spacing=10;"
    )
    ST_NODE = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor=#FFFFFF;strokeColor=#4D5E6E;"
        "fontColor=#1F2933;fontFamily=Arial;fontSize=11;spacing=6;"
    )
    ST_HERO_BLUE = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor=#FFFFFF;strokeColor=#0B75B3;strokeWidth=1.5;"
        "fontColor=#1F2933;fontFamily=Arial;fontSize=11;spacing=6;"
    )
    ST_HERO_TEAL = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor=#EBF7F5;strokeColor=#008B7D;strokeWidth=1.5;"
        "fontColor=#084C45;fontFamily=Arial;fontSize=11;spacing=6;"
    )
    ST_EXCL = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor=#FDF2F2;strokeColor=#982B2D;dashed=1;"
        "fontColor=#7A2022;fontFamily=Arial;fontSize=10;spacing=4;"
    )
    ST_GUARD = (
        "rounded=1;whiteSpace=wrap;html=1;arcSize=8;fillColor=#FFFFFF;strokeColor=#982B2D;"
        "fontColor=#1F2933;fontFamily=Arial;fontSize=10;spacing=5;"
    )
    ST_TEXT = (
        "text;html=1;strokeColor=none;fillColor=none;align=center;verticalAlign=middle;"
        "whiteSpace=wrap;rounded=0;fontFamily=Arial;fontSize=11;fontColor=#1F2933;"
    )
    ST_LETTER = (
        "text;html=1;strokeColor=none;fillColor=none;align=left;verticalAlign=top;"
        "whiteSpace=wrap;rounded=0;fontFamily=Arial;fontSize=16;fontStyle=1;fontColor=#111111;"
    )
    ST_EDGE_MAIN = (
        "edgeStyle=orthogonalEdgeStyle;endArrow=block;html=1;rounded=0;orthogonalLoop=1;"
        "jettySize=auto;strokeColor=#4D5E6E;strokeWidth=1.3;"
    )
    ST_EDGE_BLUE = (
        "edgeStyle=orthogonalEdgeStyle;endArrow=block;html=1;rounded=0;orthogonalLoop=1;"
        "jettySize=auto;strokeColor=#0B75B3;strokeWidth=1.5;"
    )
    ST_EDGE_RED = (
        "edgeStyle=orthogonalEdgeStyle;endArrow=block;html=1;rounded=0;orthogonalLoop=1;"
        "jettySize=auto;strokeColor=#982B2D;strokeWidth=1.4;"
    )
    ST_EDGE_DASH = (
        "edgeStyle=orthogonalEdgeStyle;endArrow=block;html=1;rounded=0;dashed=1;dashPattern=4 3;"
        "orthogonalLoop=1;jettySize=auto;strokeColor=#6E7D8C;strokeWidth=1.1;"
    )

    # ------------------------------------------------------------------
    # Background Module Containers (strictly >= 220 x 140, align=left, verticalAlign=top)
    # ------------------------------------------------------------------
    add_box("mod-a", 40, 40, 440, 540, "a   Archive curation &amp; de-confounding", ST_CONT_NEUTRAL)
    add_box("mod-b", 530, 40, 870, 250, "b   Track 1: Coverage-attenuated &amp; study-shrunk discovery ranking", ST_CONT_TRACK1)
    add_box("mod-c", 530, 330, 870, 250, "c   Track 2: Orthogonal guardrails &amp; equal-budget risk triage", ST_CONT_TRACK2)
    add_box("mod-d", 40, 620, 1360, 260, "d   Four orthogonal validation &amp; provenance-audit regimes", ST_CONT_NEUTRAL)

    # ------------------------------------------------------------------
    # Module A: Curation funnel & baseline matrix (x = 60..460)
    # ------------------------------------------------------------------
    add_box(
        "node-archive",
        60,
        90,
        210,
        60,
        "<b>136 QC public CRISPR screens</b><br>63 tumor-intrinsic (18 studies)",
        ST_NODE,
    )
    add_box(
        "node-tcell-screens",
        300,
        90,
        160,
        60,
        "<b>11 primary T-cell screens</b><br>Routed exclusively to Track 2",
        ST_NODE,
    )
    add_box(
        "node-baseline-57",
        60,
        190,
        210,
        60,
        "<b>57 baseline LOF screens</b><br>Merged into 45 (study, model, ctx) arms",
        ST_NODE,
    )
    add_box(
        "node-excl-6",
        300,
        190,
        160,
        60,
        "Excluded 6 screens:<br>-4 secondary KO (Fitm2/Atg12)<br>-1 Ifngr1-KO, -1 CRISPRa",
        ST_EXCL,
    )
    add_box(
        "node-primary-37",
        60,
        290,
        210,
        70,
        "<b>37 baseline arms</b><br>16 studies | 6 contexts<br>(+16a -&gt; 53a expanded)",
        ST_HERO_BLUE,
    )
    add_box(
        "node-excl-nsg",
        300,
        290,
        160,
        70,
        "Excluded 8 ICB arms:<br>Shared NSG control<br>(Dubrot 2022)",
        ST_EXCL,
    )
    add_box(
        "node-harmonize",
        60,
        400,
        260,
        70,
        "<b>MGI-HGNC &amp; alias alignment</b><br>MAD Z + DepMap residual<br>16,432 genes (14,134 in 6 ctx)",
        ST_HERO_TEAL,
    )

    # Composite Glyph 1: 4x4 harmonized gene-by-context matrix tiles (x=350..446, y=400..464)
    tile_fills = [
        ["#0B75B3", "#89CAEA", "#F4F2F0", "#4596CD"],
        ["#015696", "#4596CD", "#0B75B3", "#BBE6FA"],
        ["#89CAEA", "#DE6A69", "#C84747", "#F4F2F0"],
        ["#4596CD", "#F4F2F0", "#89CAEA", "#DCE2E8"],
    ]
    for r_idx in range(4):
        for c_idx in range(4):
            add_box(
                f"glyph-mat-{r_idx}-{c_idx}",
                350 + c_idx * 22,
                402 + r_idx * 16,
                20,
                14,
                "",
                f"rounded=0;whiteSpace=wrap;html=1;fillColor={tile_fills[r_idx][c_idx]};strokeColor=#FFFFFF;",
            )
    add_box("lbl-glyph-mat", 340, 480, 120, 30, "16,432 x 6 Z matrix", ST_TEXT)

    # Composite Glyph 2: tumor + immune cell co-culture glyph (x=80..220, y=500..540)
    add_box("glyph-cell-tumor", 80, 504, 28, 28, "", "ellipse;whiteSpace=wrap;html=1;fillColor=#D5E8F2;strokeColor=#0B75B3;")
    add_box("glyph-cell-nuc", 89, 513, 10, 10, "", "ellipse;whiteSpace=wrap;html=1;fillColor=#0B75B3;strokeColor=none;")
    add_box("glyph-cell-imm", 120, 508, 20, 20, "", "ellipse;whiteSpace=wrap;html=1;fillColor=#C2E5D3;strokeColor=#008B7D;")
    add_box("lbl-glyph-cells", 150, 500, 170, 40, "6 immune contexts:<br>CAR-T, CTL, NK, In vivo, IFNg, TNFa", ST_TEXT)

    # ------------------------------------------------------------------
    # Module B: Track 1 Discovery Ranking (x = 550..1380, y = 90..270)
    # ------------------------------------------------------------------
    add_box(
        "node-t1-cov",
        560,
        100,
        220,
        70,
        "<b>Coverage attenuation</b><br>Scale context mean by coverage<br>before MAD re-scaling",
        ST_NODE,
    )
    add_box(
        "formula-t1-cov",
        560,
        190,
        220,
        40,
        r"\( \tilde{Z}_{g,c} = \mathrm{rZ}\!\left(\bar{Z}_{g,c}\sqrt{n_{\mathrm{obs}}/S_c}\right) \)",
        ST_TEXT,
    )

    add_box(
        "node-t1-shrink",
        830,
        100,
        240,
        70,
        "<b>Shrinkage weight score</b><br>Attenuates 1-study TNFa<br>16.7% -&gt; 9.6% share",
        ST_HERO_BLUE,
    )
    # Composite Glyph 3: 6 proportional shrinkage weight bars (CAR-T 21.7% .. TNFa 9.6%)
    bar_heights = [28, 26, 24, 18, 18, 12]
    for b_idx, bh in enumerate(bar_heights):
        bx = 840 + b_idx * 16
        by = 224 - bh
        bfill = "#0B75B3" if b_idx < 5 else "#89CAEA"
        add_box(
            f"glyph-w-bar-{b_idx}",
            bx,
            by,
            12,
            bh,
            "",
            f"rounded=0;whiteSpace=wrap;html=1;fillColor={bfill};strokeColor=#0B4F80;",
        )
    add_box(
        "formula-t1-core",
        950,
        190,
        210,
        50,
        r"\( w_c = \frac{S_c}{S_c+2},\; \mathrm{Core}_g = -\frac{\sum_{c\in\mathcal{O}(g)} w_c Z_{g,c}}{\sum_{c=1}^6 w_c} \)",
        ST_TEXT,
    )

    add_box(
        "node-t1-out",
        1120,
        100,
        250,
        70,
        "<b>Track 1 discovery ranks</b><br>Core (study) &amp; Global (arm)<br>Front-loaded Top-25 shortlist",
        ST_HERO_TEAL,
    )

    # ------------------------------------------------------------------
    # Module C: Track 2 Orthogonal Risk Triage (x = 550..1380, y = 380..560)
    # ------------------------------------------------------------------
    add_box(
        "node-t2-guards",
        560,
        380,
        260,
        100,
        "<b>5 guardrails (16,432 genes)</b><br>Max-Z &gt;=2.5 | T-cell | TSG<br>Expr &gt;=10% &amp; 3D | IUIS",
        ST_GUARD,
    )
    add_box(
        "formula-t2-maxz",
        560,
        500,
        260,
        40,
        r"\( \mathrm{Max\text{-}Z}_g = \max_{c} Z_{g,c} \ge +2.5 \; (4.14\%) \)",
        ST_TEXT,
    )
    add_box(
        "node-t2-budget",
        870,
        380,
        210,
        100,
        "<b>Equal budget (B=681)</b><br>9/10 tumor risks (5/6)<br>0/17 clinical flagged",
        ST_GUARD,
    )
    add_box(
        "node-t2-paths",
        1120,
        380,
        250,
        100,
        "<b>Top-25 triage routing</b><br>Path A (15) | Path C (5)<br>Path D TSG (4) | Gate (1)",
        ST_HERO_BLUE,
    )

    # ------------------------------------------------------------------
    # Module D: Four Orthogonal Validation Exits (y = 670..860)
    # ------------------------------------------------------------------
    add_box(
        "node-val-loso",
        60,
        670,
        300,
        90,
        "<b>1. Strict LOSO (16 studies)</b><br>Drops study + same model<br>Fold-wise weight refit",
        ST_NODE,
    )
    # Composite Glyph 4: mini 3x4 LOSO split tiles below node-val-loso
    loso_cols = ["#0B75B3", "#982B2D", "#D95F02", "#008B7D"]
    for c_idx, lcol in enumerate(loso_cols):
        add_box(
            f"glyph-loso-{c_idx}",
            70 + c_idx * 24,
            780,
            20,
            16,
            "",
            f"rounded=0;whiteSpace=wrap;html=1;fillColor={lcol};strokeColor=#FFFFFF;",
        )
    add_box("lbl-glyph-loso", 180, 770, 180, 30, "Train / Same-study / Model / Test", ST_TEXT)

    add_box(
        "node-val-p0",
        390,
        670,
        310,
        90,
        "<b>2. External P0 (5 studies)</b><br>Planned &amp; measured rates<br>Blind + unblinded audit",
        ST_NODE,
    )
    add_box(
        "node-val-cher",
        730,
        670,
        310,
        90,
        "<b>3. 8-model cytokines (16a)</b><br>IFNg &amp; TNFa (&gt;13x hits)<br>Ref-free sgRNA Delta",
        ST_NODE,
    )
    add_box(
        "node-val-time",
        1070,
        670,
        310,
        90,
        "<b>4. 2022 replay &amp; risk audit</b><br>15 pre-2023 studies + 22Q4<br>Hypergeom P(0) &amp; |Z|&lt;2.5 audit",
        ST_NODE,
    )

    # ------------------------------------------------------------------
    # Clean Orthogonal Connectors (zero box crossings)
    # ------------------------------------------------------------------
    add_edge("edge-arch-base", "node-archive", "node-baseline-57", ST_EDGE_MAIN)
    add_edge("edge-arch-tcell", "node-archive", "node-tcell-screens", ST_EDGE_DASH)
    add_edge("edge-base-excl6", "node-baseline-57", "node-excl-6", ST_EDGE_RED)
    add_edge("edge-base-prim", "node-baseline-57", "node-primary-37", ST_EDGE_MAIN)
    add_edge("edge-prim-nsg", "node-primary-37", "node-excl-nsg", ST_EDGE_RED)
    add_edge("edge-prim-harm", "node-primary-37", "node-harmonize", ST_EDGE_BLUE)

    # Parallel bifurcation from harmonized 16,432-gene matrix into Track 1 and Track 2 via corridor y=380, x=500
    add_edge("edge-harm-t1", "node-harmonize", "node-t1-cov", ST_EDGE_BLUE, points=[(190, 380), (500, 380), (500, 135)])
    add_edge("edge-harm-t2", "node-harmonize", "node-t2-guards", ST_EDGE_RED, points=[(190, 380), (500, 380), (500, 430)])
    add_edge("edge-tcell-t2", "node-tcell-screens", "node-t2-guards", ST_EDGE_DASH, points=[(510, 120), (510, 410)])

    # Track 1 internal flow
    add_edge("edge-t1-1", "node-t1-cov", "node-t1-shrink", ST_EDGE_BLUE)
    add_edge("edge-t1-2", "node-t1-shrink", "node-t1-out", ST_EDGE_BLUE)

    # Track 2 internal flow & decoupling merge into Top-25 triage paths
    add_edge("edge-t2-1", "node-t2-guards", "node-t2-budget", ST_EDGE_RED)
    add_edge("edge-t2-2", "node-t2-budget", "node-t2-paths", ST_EDGE_RED)
    add_edge("edge-t1-to-paths", "node-t1-out", "node-t2-paths", ST_EDGE_BLUE)

    # Validation corridor y=600 feeding the four orthogonal exits
    add_edge("edge-out-loso", "node-t1-out", "node-val-loso", ST_EDGE_DASH, points=[(1390, 135), (1390, 600), (210, 600)])
    add_edge("edge-out-p0", "node-t1-out", "node-val-p0", ST_EDGE_DASH, points=[(1390, 135), (1390, 600), (545, 600)])
    add_edge("edge-out-cher", "node-t1-out", "node-val-cher", ST_EDGE_DASH, points=[(1390, 135), (1390, 600), (885, 600)])
    add_edge("edge-paths-time", "node-t2-paths", "node-val-time", ST_EDGE_DASH, points=[(1245, 600), (1225, 600)])

    ET.indent(mxfile, space="  ")
    out_path.write_text(ET.tostring(mxfile, encoding="unicode"), encoding="utf-8")
    return out_path


def build_pptx() -> Path:
    """Create a native editable PowerPoint (.pptx) schematic at 1:1 180 x 115 mm."""
    HERE.mkdir(parents=True, exist_ok=True)
    out_path = HERE / "Fig1_Overview.pptx"

    prs = Presentation()
    prs.slide_width = Inches(180.0 / 25.4)
    prs.slide_height = Inches(115.0 / 25.4)
    slide = prs.slides.add_slide(prs.slide_layouts[6])

    def mm(v: float) -> int:
        return Inches(v / 25.4)

    def box(x_mm: float, y_mm: float, w_mm: float, h_mm: float, text: str,
            fill: str = "#FFFFFF", stroke: str = "#4D5E6E", lw_pt: float = 0.75,
            font_pt: float = 6.5, bold_first: bool = True, align=PP_ALIGN.LEFT,
            text_col: str = "#1F2933", rounded: bool = True):
        shp_type = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
        shp = slide.shapes.add_shape(shp_type, mm(x_mm), mm(y_mm), mm(w_mm), mm(h_mm))
        if rounded:
            shp.adjustments[0] = 0.06
        shp.fill.solid()
        shp.fill.fore_color.rgb = _hex_rgb(fill)
        shp.line.color.rgb = _hex_rgb(stroke)
        shp.line.width = Pt(lw_pt)

        tf = shp.text_frame
        tf.word_wrap = True
        tf.margin_left = mm(1.4)
        tf.margin_right = mm(1.2)
        tf.margin_top = mm(1.0)
        tf.margin_bottom = mm(0.8)
        tf.vertical_anchor = MSO_ANCHOR.TOP if "\n" in text and not rounded else MSO_ANCHOR.MIDDLE

        lines = text.split("\n")
        for idx, ln in enumerate(lines):
            p = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
            p.alignment = align
            run = p.add_run()
            run.text = ln
            run.font.name = "Arial"
            run.font.size = Pt(font_pt)
            run.font.bold = bool(bold_first and idx == 0)
            run.font.color.rgb = _hex_rgb(text_col)
        return shp

    def arrow(x0: float, y0: float, x1: float, y1: float, col: str = "#4D5E6E", lw_pt: float = 0.9):
        conn = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, mm(x0), mm(y0), mm(x1), mm(y1))
        conn.line.color.rgb = _hex_rgb(col)
        conn.line.width = Pt(lw_pt)
        return conn

    # Module background containers
    box(3, 3, 56, 72, "a  Archive curation & de-confounding", fill="#F7F9FC", stroke="#CFD8E3", font_pt=7.0, rounded=False)
    box(63, 3, 114, 34, "b  Track 1: Coverage-attenuated & study-shrunk discovery ranking", fill="#EDF5FB", stroke="#8AB8D9", font_pt=7.0, text_col="#0B4F80", rounded=False)
    box(63, 41, 114, 34, "c  Track 2: Orthogonal guardrails & equal-budget risk triage", fill="#FCF3F2", stroke="#DDA6A4", font_pt=7.0, text_col="#7A2022", rounded=False)
    box(3, 79, 174, 33, "d  Four orthogonal validation & provenance-audit regimes", fill="#F7F9FC", stroke="#CFD8E3", font_pt=7.0, rounded=False)

    # Module A nodes
    box(5, 11, 30, 12, "136 QC public screens\n63 tumor core (18 studies)", font_pt=6.0)
    box(37, 11, 20, 12, "11 T-cell screens\nTrack 2 only", fill="#F0FAF8", stroke="#008B7D", font_pt=5.8)
    box(5, 26, 30, 13, "57 baseline LOF screens\nMerged -> 45 arms", font_pt=6.0)
    box(37, 26, 20, 13, "Excluded 6:\n-4 Fitm2/Atg12-KO\n-1 Ifngr1-KO, -1 CRISPRa", fill="#FDF2F2", stroke="#982B2D", font_pt=5.5, text_col="#7A2022")
    box(5, 42, 30, 14, "37 baseline arms\n16 studies | 6 contexts\n(+16a -> 53a expanded)", stroke="#0B75B3", lw_pt=1.2, font_pt=6.0)
    box(37, 42, 20, 14, "Excluded 8 ICB:\nShared NSG control\n(Dubrot 2022)", fill="#FDF2F2", stroke="#982B2D", font_pt=5.5, text_col="#7A2022")
    box(5, 59, 52, 14, "MGI-HGNC 1:1 & alias alignment + DepMap 2D Chronos residualization\n16,432 harmonized genes (14,134 measured across all 6 contexts) | Z clipped [-15, +15]", fill="#EBF7F5", stroke="#008B7D", lw_pt=1.1, font_pt=5.9)

    # Module B nodes
    box(66, 11, 34, 23, "Coverage attenuation\nZ_g,c = rZ(mean * sqrt(n_obs / S_c))\nPenalizes sparse single-study hits", font_pt=6.0)
    box(103, 11, 36, 23, "Study-shrinkage weights\nw_c = S_c / (S_c + 2)\nCAR-T 21.7% | CTL 20.6% | NK 19.2%\nIFNg 14.4% | In vivo 14.4% | TNFa 9.6%", stroke="#0B75B3", lw_pt=1.2, font_pt=5.8)
    box(142, 11, 32, 23, "Track 1 discovery lists\nCore (study) & Global (arm)\nFront-loaded Top-25 pool\n(0–1 tumor risk in Top-100)", fill="#EBF7F5", stroke="#008B7D", lw_pt=1.2, font_pt=5.9)

    # Module C nodes
    box(66, 49, 41, 23, "5 orthogonal guardrails (all 16,432 genes)\n1. Worst-context Max-Z >= +2.5 (B = 681, 4.14%)\n2. Primary T-cell harm / dual-benefit\n3. OncoKB TSG | 4. Expr >=10% & 3D | 5. IUIS IEI", stroke="#982B2D", lw_pt=1.1, font_pt=5.8)
    box(110, 49, 30, 23, "Equal-budget benchmark\nAt B = 681 (4.14%):\n9/10 tumor risks (5/6 clusters)\n0/17 aligned clinical targets", stroke="#982B2D", font_pt=5.8)
    box(143, 49, 31, 23, "Top-25 triage pathways\nPath A: In vivo window (15)\nPath C: Delivery review (5)\nPath D: TSG hold (4) | Gate (1)", stroke="#0B75B3", lw_pt=1.2, font_pt=5.8)

    # Module D nodes
    box(5, 87, 41, 22, "1. Strict internal LOSO (16 studies, 36a)\nDrops test study + same cell model\nFold-internal weight recomputation\nTop 1–25 > 26–100 in 15/16 studies", font_pt=5.8)
    box(48, 87, 41, 22, "2. External P0 cohort (5 studies, 10a)\nPlanned (/K) & measured (/n_obs) rates\n+23.5 pp library-excess net hit rate\nSealed blind vs unblinded alarm audit", font_pt=5.8)
    box(91, 87, 41, 22, "3. 8-model cytokine cohort (16a -> 53a)\n46.5% IFNg (13.2x) & 47.5% TNFa (14.3x)\n39.3% Jaccard; reference-free Delta (0.543)\n53-arm expansion retains 23/25 (rho=0.941)", font_pt=5.8)
    box(134, 87, 41, 22, "4. 2022 temporal replay & risk audit\n15 pre-2023 studies + DepMap 22Q4\n8/34 early positives; hypergeometric P(0)\ncalibration (89.2% / 98.1%) & 12/17 |Z|<2.5", font_pt=5.8)

    # Key arrows
    arrow(20, 23, 20, 26)
    arrow(20, 39, 20, 42)
    arrow(20, 56, 20, 59, "#0B75B3", 1.1)
    arrow(57, 65, 66, 22, "#0B75B3", 1.1)
    arrow(57, 67, 66, 60, "#982B2D", 1.1)
    arrow(100, 22, 103, 22, "#0B75B3", 1.1)
    arrow(139, 22, 142, 22, "#0B75B3", 1.1)
    arrow(107, 60, 110, 60, "#982B2D", 1.1)
    arrow(140, 60, 143, 60, "#982B2D", 1.1)
    arrow(158, 34, 158, 49, "#0B75B3", 1.1)

    prs.save(str(out_path))
    return out_path


if __name__ == "__main__":
    d_path = build_drawio()
    p_path = build_pptx()
    print("Wrote editable sources:", d_path, "and", p_path)
