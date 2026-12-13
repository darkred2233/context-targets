"""One-click CLI & offline HTML query tool for frozen Context-Targets R4 Two-Track outputs.

Examples:
    python scripts/query_target.py --genes PTPN2 ATG9A ADAR RIPK1 TRAF2 IKBKG
    python scripts/query_target.py --top 25
    python scripts/query_target.py --route C_delivery_review --top 15
    python scripts/query_target.py --genes PTPN2 ATG9A ADAR RIPK1 IKBKG --html results/tables/r4/demo_query_report.html
"""

import argparse
import html
from importlib import import_module
from pathlib import Path
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))
R4 = ROOT / "results/tables/r4"
DRUG = ROOT / "data_raw/drug_perturbation"

CONTEXTS = [
    ("CAR-T_Coculture", "CAR-T"),
    ("CTL_Coculture", "CTL"),
    ("Cytokine_IFNg", "IFNγ"),
    ("Cytokine_TNFa", "TNFα"),
    ("NK_Coculture", "NK"),
    ("InVivo_WT_Immune", "InVivo"),
]

ROUTE_META = {
    "A_research": (
        "Path A · 全身研发优先",
        "#00786D",
        "通过3D非必需、恶性表达、T细胞安全、最坏环境耐受与非TSG五重护栏，可优先评估全身抑制或双效新药研发。",
    ),
    "C_delivery_review": (
        "Path C · 肿瘤靶向递送复核",
        "#BE5927",
        "存在原代人T细胞受损信号，全身暴露易引发免疫反噬；不应直接丢弃，建议转向肿瘤选择性递送（ADC/LNP/局部给药）并补测T细胞安全窗口。",
    ),
    "TSG_hold": (
        "Path D · 抑癌基因暂缓/限癌种",
        "#7A3E9D",
        "命中OncoKB抑癌/双角色基因注释；全身泛癌种抑制需极其谨慎，可结合特定癌种或改用体外编辑细胞治疗等非全身路径复核（如PTPN2/SOCS1案例）。",
    ),
    "context_review": (
        "Path D · 环境耐受伴随复核",
        "#B87D14",
        "至少一类免疫压力下出现强反向耐受（Max-Z ≥ +2.5）；需先明确目标微环境或配套生物标志物后再推进。",
    ),
    "insufficient_or_gate": (
        "门槛/证据不足复核",
        "#526980",
        "恶性单细胞检出率<10%、3D类器官依赖未通过或T细胞双读数不全；在补齐区室表达与安全证据前不进入全身优先池。",
    ),
}


def load_tables():
    disc = pd.read_csv(R4 / "discover.csv").set_index("gene")
    flags = pd.read_csv(R4 / "postfreeze_flags.csv").set_index("gene")
    g32 = import_module("32_r4_genetic_safety")
    canonical = g32.mapper()
    iuis_set = set()
    for _no, _disease, defect, _inh in g32.official_tables():
        if defect in {"Unknown", "11q23del", "Del10p13-p14"} or defect.startswith("Large deletion"):
            continue
        gene = canonical(defect.split(" p.")[0])
        if gene:
            iuis_set.add(gene)
    clin = pd.read_csv(R4 / "clinical_evidence_corrected.csv")
    chembl = pd.read_csv(DRUG / "chembl_phase1_4_selective.csv")
    ot = pd.read_parquet(DRUG / "opentargets_tractability.parquet")
    ot_sup = ot[ot.supported].copy()
    ot_sup["code"] = ot_sup.modality + ot_sup.bucket.astype(str)
    ot_map = ot_sup.groupby("gene").code.agg(lambda s: "|".join(sorted(set(s))))
    p0_top = pd.read_csv(R4 / "top25_tail_triage_summary.csv").set_index("gene") if (R4 / "top25_tail_triage_summary.csv").exists() else pd.DataFrame()
    return disc, flags, iuis_set, clin, chembl, ot_map, p0_top


def fmt_val(v, digits=2, sign=False):
    if pd.isna(v):
        return "NA"
    return f"{v:+.{digits}f}" if sign else f"{v:.{digits}f}"


def build_card(gene, disc, flags, iuis_set, clin, chembl, ot_map, p0_top):
    row = disc.loc[gene]
    fl = flags.loc[gene]
    route_cn, color, advice = ROUTE_META.get(row.path, (row.path, "#526980", "需人工复核。"))
    ctx_str = " | ".join(f"{short}:{fmt_val(row[col], 2, True)}" for col, short in CONTEXTS)

    clin_sub = clin[clin.gene.eq(gene)]
    bench_tags = []
    for grp_name, grp in clin_sub.groupby("group"):
        phases = "/".join(sorted(set(grp.phase.dropna().astype(str))))
        bench_tags.append(f"{grp_name}({phases})" if phases else grp_name)

    dr_sub = chembl[chembl.gene.eq(gene)].sort_values(["cotarget_count", "max_phase"], ascending=[True, False])
    drugs = [
        f"{d.drug_name}[Ph{int(d.max_phase)}, targets={int(d.cotarget_count)}]"
        for d in dr_sub.head(3).itertuples()
    ]

    risk_badges = []
    if bool(row.alert):
        risk_badges.append(f"肿瘤环境耐受(MaxZ={row.Worst_Context_Z:+.2f})")
    if bool(row.t_harm):
        risk_badges.append("原代T细胞误伤")
    if gene in iuis_set:
        risk_badges.append("IUIS人类联合免疫缺陷基因")
    if bool(row.TSG):
        risk_badges.append("OncoKB TSG/双角色")
    if not bool(row.expressed):
        risk_badges.append(f"恶性检出<10%({fmt_val(row.malignant_detection*100, 1)}%)")
    if not bool(row.pass_3d):
        risk_badges.append("3D依赖未过/缺测")
    if not bool(row.t_observed):
        risk_badges.append("T细胞读数不全")
    if not risk_badges:
        risk_badges.append("四维安全全绿")

    p0_note = "—"
    if not p0_top.empty and gene in p0_top.index:
        p0_note = f"增敏 {p0_top.loc[gene, 'p0_hit_vs_obs']} 臂 (反向 {int(p0_top.loc[gene, 'p0_reverse_arms'])})"

    return dict(
        gene=gene,
        tail_rank=int(row.Tail),
        r4_rank=int(row.R4),
        global_rank=int(row.Global),
        core=float(row.core),
        bonus=float(row.bonus),
        tail=float(row["tail"]),
        worst_z=float(row.Worst_Context_Z),
        tcell_boost=None if pd.isna(row.Tcell_Boost_Score) else float(row.Tcell_Boost_Score),
        tcell_crispri=None if pd.isna(row.Tcell_CRISPRi_Min) else float(row.Tcell_CRISPRi_Min),
        tcell_sup=None if pd.isna(row.Tcell_SuppressiveTME_Mean) else float(row.Tcell_SuppressiveTME_Mean),
        mal_det=None if pd.isna(row.malignant_detection) else float(row.malignant_detection),
        org3d=None if pd.isna(row.organoid_3d_chronos_mean) else float(row.organoid_3d_chronos_mean),
        path=row.path,
        route_cn=route_cn,
        color=color,
        advice=advice,
        ctx_str=ctx_str,
        risk_badges=risk_badges,
        bench_str="; ".join(bench_tags) if bench_tags else "未入参考集(新候选/背景)",
        drug_str="; ".join(drugs) if drugs else "无ChEMBL I-IV选择性直接抑制剂记录",
        ot_str=ot_map.get(gene, "无记录"),
        risk_ref=bool(fl.risk_reference),
        acquired=bool(fl.acquired_report),
        p0_note=p0_note,
    )


def render_html(cards, out_path):
    items = []
    for c in cards:
        badges = "".join(
            f'<span class="badge" style="background:{c["color"]}18;color:{c["color"]};border:1px solid {c["color"]}55">{html.escape(b)}</span>'
            for b in c["risk_badges"]
        )
        items.append(
            f"""
            <div class="card" data-gene="{html.escape(c['gene'])}" data-route="{html.escape(c['path'])}">
              <div class="card-head">
                <div>
                  <span class="gene">{html.escape(c['gene'])}</span>
                  <span class="rank">Track 1 Tail #{c['tail_rank']} · R4 #{c['r4_rank']} · Global #{c['global_rank']}</span>
                </div>
                <span class="route-pill" style="background:{c['color']}">{html.escape(c['route_cn'])}</span>
              </div>
              <div class="metrics">
                <div><b>主轴 (−Z)</b><span>{c['core']:.2f}</span></div>
                <div><b>协同加分</b><span>+{c['bonus']:.2f}</span></div>
                <div><b>最坏环境 Z</b><span>{c['worst_z']:+.2f}</span></div>
                <div><b>T 增效分</b><span>{fmt_val(c['tcell_boost'], 2)}</span></div>
                <div><b>恶性检出率</b><span>{fmt_val(None if c['mal_det'] is None else c['mal_det']*100, 1)}%</span></div>
                <div><b>3D Chronos</b><span>{fmt_val(c['org3d'], 2)}</span></div>
              </div>
              <div class="badges">{badges}</div>
              <div class="meta"><b>六环境 Z：</b>{html.escape(c['ctx_str'])}</div>
              <div class="meta"><b>基准与外部 P0：</b>{html.escape(c['bench_str'])} | P0: {html.escape(c['p0_note'])}</div>
              <div class="meta"><b>药物与可成药性：</b>{html.escape(c['drug_str'])} | OT: {html.escape(c['ot_str'])}</div>
              <div class="advice"><b>分诊建议：</b>{html.escape(c['advice'])}</div>
            </div>
            """
        )

    doc = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8" />
<title>Context-Targets R4 双轨靶点查询报告</title>
<style>
  body {{ font-family: "Microsoft YaHei", "Segoe UI", sans-serif; background:#F5F8FA; color:#142D47; margin:0; padding:28px; }}
  .wrap {{ max-width:1080px; margin:0 auto; }}
  h1 {{ margin:0 0 6px; font-size:24px; }}
  .sub {{ color:#526980; margin-bottom:18px; font-size:14px; }}
  .toolbar {{ display:flex; gap:10px; margin-bottom:18px; flex-wrap:wrap; }}
  input, select {{ padding:8px 12px; border:1px solid #C8D6E2; border-radius:8px; font-size:14px; background:#fff; }}
  .card {{ background:#fff; border:1px solid #DCE5EC; border-radius:12px; padding:16px 18px; margin-bottom:14px; box-shadow:0 2px 6px rgba(20,45,71,0.04); }}
  .card-head {{ display:flex; justify-content:space-between; align-items:center; gap:10px; flex-wrap:wrap; margin-bottom:10px; }}
  .gene {{ font-size:20px; font-weight:700; margin-right:10px; }}
  .rank {{ font-size:13px; color:#526980; }}
  .route-pill {{ color:#fff; padding:4px 10px; border-radius:999px; font-size:12px; font-weight:600; }}
  .metrics {{ display:grid; grid-template-columns:repeat(auto-fit, minmax(125px, 1fr)); gap:8px; background:#F7FAFC; padding:10px; border-radius:8px; margin-bottom:10px; }}
  .metrics b {{ display:block; font-size:11px; color:#526980; }}
  .metrics span {{ font-size:15px; font-weight:700; }}
  .badges {{ display:flex; gap:6px; flex-wrap:wrap; margin-bottom:10px; }}
  .badge {{ font-size:12px; padding:3px 8px; border-radius:6px; font-weight:600; }}
  .meta {{ font-size:13px; color:#334E68; margin:4px 0; }}
  .advice {{ font-size:13px; color:#142D47; background:#F0F6F8; padding:8px 10px; border-radius:6px; margin-top:8px; }}
</style>
</head>
<body>
<div class="wrap">
  <h1>Context-Targets R4｜双轨靶点发现与安全分诊查询卡</h1>
  <div class="sub">基于已封存的 R4 全量 16,432 基因底表（只读查询，未修改原始排序）。共展示 {len(cards)} 个基因；所有结论仅供研究复核，不直接构成临床用药建议。</div>
  <div class="toolbar">
    <input id="q" placeholder="按基因符号筛选..." oninput="filterCards()" />
    <select id="r" onchange="filterCards()">
      <option value="">全部路径</option>
      <option value="A_research">Path A · 全身研发优先</option>
      <option value="C_delivery_review">Path C · 肿瘤靶向递送复核</option>
      <option value="TSG_hold">Path D · 抑癌基因暂缓</option>
      <option value="context_review">Path D · 环境耐受复核</option>
      <option value="insufficient_or_gate">门槛/证据不足</option>
    </select>
  </div>
  <div id="list">{''.join(items)}</div>
</div>
<script>
function filterCards() {{
  const q = document.getElementById('q').value.trim().toUpperCase();
  const r = document.getElementById('r').value;
  document.querySelectorAll('.card').forEach(el => {{
    const okG = !q || el.dataset.gene.includes(q);
    const okR = !r || el.dataset.route === r;
    el.style.display = (okG && okR) ? '' : 'none';
  }});
}}
</script>
</body>
</html>"""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(doc, encoding="utf-8")
    print(f"\n[HTML] 已生成离线交互查询报告: {out_path}")


def main():
    parser = argparse.ArgumentParser(description="Context-Targets R4 双轨靶点一键查询工具（只读封存底表）")
    parser.add_argument("--genes", nargs="+", help="要查询的基因符号列表，例如 PTPN2 ATG9A ADAR RIPK1")
    parser.add_argument("--top", type=int, default=0, help="展示前 N 个基因（默认按 Tail 排序）")
    parser.add_argument("--by", choices=["Tail", "R4", "Core", "Global"], default="Tail", help="Top-N 排序依据")
    parser.add_argument("--route", choices=list(ROUTE_META.keys()), help="按分诊路径筛选")
    parser.add_argument("--html", type=str, help="可选：导出离线可筛选 HTML 卡片报告路径")
    args = parser.parse_args()

    disc, flags, iuis_set, clin, chembl, ot_map, p0_top = load_tables()

    if args.genes:
        req = [g.strip().upper() for g in args.genes]
        missing = [g for g in req if g not in disc.index]
        if missing:
            print(f"[提示] 以下基因不在 16,432 主候选池中（可能为 2D 泛必需或未覆盖）：{', '.join(missing)}", file=sys.stderr)
        selected = [g for g in req if g in disc.index]
    else:
        sub = disc[disc.path.eq(args.route)] if args.route else disc
        n = args.top if args.top > 0 else 15
        selected = list(sub.nsmallest(n, args.by).index)

    if not selected:
        print("未匹配到可展示基因。", file=sys.stderr)
        sys.exit(1)

    cards = [build_card(g, disc, flags, iuis_set, clin, chembl, ot_map, p0_top) for g in selected]

    summary = pd.DataFrame(
        [
            dict(
                Gene=c["gene"],
                TailRank=c["tail_rank"],
                R4Rank=c["r4_rank"],
                CoreZ=round(c["core"], 2),
                Bonus=round(c["bonus"], 2),
                WorstZ=round(c["worst_z"], 2),
                Route=c["route_cn"],
                Flags="; ".join(c["risk_badges"]),
            )
            for c in cards
        ]
    )
    print("\n=== Context-Targets R4 双轨查询汇总 ===")
    print(summary.to_string(index=False))

    if len(cards) <= 12:
        print("\n=== 逐基因双轨分诊卡片 ===")
        for c in cards:
            print(f"\n[{c['gene']}] Track1: Tail #{c['tail_rank']} / R4 #{c['r4_rank']} (主轴={c['core']:.2f}, 加分=+{c['bonus']:.2f}) | Track2: {c['route_cn']}")
            print(f"  六环境 Z : {c['ctx_str']}")
            print(f"  安全标注 : {'；'.join(c['risk_badges'])}")
            print(f"  基准/P0  : {c['bench_str']} | P0: {c['p0_note']}")
            print(f"  药物/结构: {c['drug_str']} | OT: {c['ot_str']}")
            print(f"  开发建议 : {c['advice']}")

    if args.html:
        render_html(cards, args.html)


if __name__ == "__main__":
    main()
