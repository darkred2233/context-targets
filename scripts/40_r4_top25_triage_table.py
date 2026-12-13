"""Export the frozen Tail Top-25 panoramic triage table without modifying any R4 rankings."""

from importlib import import_module
from pathlib import Path
import pandas as pd

r = import_module("30_r4_discover")
p = import_module("28_p0_external")
g32 = import_module("32_r4_genetic_safety")
audit = p.audit

OUT = r.OUT
DRUG = r.ROOT / "data_raw/drug_perturbation"

ROUTE_CN = {
    "A_research": "Path A · 全身研发优先",
    "C_delivery_review": "Path C · 肿瘤靶向递送复核",
    "TSG_hold": "Path D · 抑癌基因暂缓/限癌种",
    "context_review": "Path D · 环境耐受伴随复核",
    "insufficient_or_gate": "数据/表达门槛未满足",
}


def load_iuis_genes():
    canonical = g32.mapper()
    genes = set()
    for _no, _disease, defect, _inh in g32.official_tables():
        if defect in {"Unknown", "11q23del", "Del10p13-p14"} or defect.startswith("Large deletion"):
            continue
        gene = canonical(defect.split(" p.")[0])
        if gene:
            genes.add(gene)
    return genes


def load_p0_gene_stats(genes):
    qc = pd.read_csv(audit.OUT / "p0_external_qc.csv").set_index("arm")
    orth = audit.orthology()
    books = {}
    records = []
    for rec in audit.table().itertuples():
        if rec.status != "primary":
            continue
        y = p.normalize(p.read_effect(rec, books, orth))
        assert (
            len(y) == qc.loc[rec.arm, "scaled"]
            and y.ge(2).sum() == qc.loc[rec.arm, "bad"]
            and y.le(-2).sum() == qc.loc[rec.arm, "hit"]
        )
        sub = y.reindex(genes).dropna()
        for g, val in sub.items():
            records.append(
                dict(
                    gene=g,
                    pmid=rec.pmid,
                    arm=rec.arm,
                    pressure=rec.context,
                    z=float(val),
                    hit=bool(val <= -2.0),
                    reverse=bool(val >= 2.0),
                )
            )
    for wb in books.values():
        wb.close()
    df = pd.DataFrame(records)
    rows = []
    for g in genes:
        sub = df[df.gene.eq(g)]
        rows.append(
            dict(
                gene=g,
                p0_observed_arms=int(len(sub)),
                p0_hit_arms=int(sub.hit.sum()),
                p0_reverse_arms=int(sub.reverse.sum()),
                p0_hit_studies=int(sub.loc[sub.hit, "pmid"].nunique()),
                p0_reverse_studies=int(sub.loc[sub.reverse, "pmid"].nunique()),
            )
        )
    return pd.DataFrame(rows).set_index("gene")


def main():
    r.verify()
    audit.verify(p.LOCK)
    p.gate()

    disc = pd.read_csv(OUT / "discover.csv").set_index("gene")
    flags = pd.read_csv(OUT / "postfreeze_flags.csv").set_index("gene")
    clin = pd.read_csv(OUT / "clinical_evidence_corrected.csv")
    iuis = load_iuis_genes()

    pub = pd.read_csv(OUT / "pubmed.csv").set_index("gene")
    chembl = pd.read_csv(DRUG / "chembl_phase1_4_selective.csv")
    ot = pd.read_parquet(DRUG / "opentargets_tractability.parquet")
    ot_sup = ot[ot.supported].copy()
    ot_sup["code"] = ot_sup.modality + ot_sup.bucket.astype(str)
    ot_map = ot_sup.groupby("gene").code.agg(lambda s: "|".join(sorted(set(s))))

    clin_phase = (
        clin[clin.group.eq("Pos-Clinical")]
        .groupby("gene")
        .agg(
            clinical_phase=("phase", lambda s: "|".join(sorted(set(s.dropna())))),
            clinical_compartment=("compartment", lambda s: "|".join(sorted(set(s.dropna())))),
        )
    )
    pre_genes = set(clin.loc[clin.group.eq("Pos-Preclinical"), "gene"])

    top25 = disc.nsmallest(25, "Tail").copy()
    # Also note List A (RIPK1) & List B (ATG13) separately in Markdown appendix if outside Tail Top-25
    extra_genes = [g for g in ["RIPK1", "ATG13", "RAB1B"] if g not in top25.index and g in disc.index]
    all_genes = list(top25.index) + extra_genes
    p0_stats = load_p0_gene_stats(all_genes)

    drug_best = (
        chembl.sort_values(["cotarget_count", "max_phase"], ascending=[True, False])
        .drop_duplicates("gene")
        .set_index("gene")
    )

    rows = []
    for g in all_genes:
        row = disc.loc[g]
        fl = flags.loc[g]
        p0 = p0_stats.loc[g]
        reasons = []
        if bool(row.TSG):
            reasons.append("OncoKB TSG/双角色")
        if bool(row.t_harm):
            reasons.append("T细胞误伤" + (" (IUIS IEI)" if g in iuis else ""))
        elif g in iuis:
            reasons.append("IUIS IEI记录")
        if bool(row.alert):
            reasons.append(f"环境耐受(MaxZ={row.Worst_Context_Z:+.2f})")
        if not bool(row.expressed):
            reasons.append(f"恶性检出<{10}%({row.malignant_detection:.1%})")
        if not bool(row.pass_3d):
            reasons.append("3D依赖未过/缺测")
        if not bool(row.t_observed):
            reasons.append("T读数不全")
        if not reasons:
            reasons.append("全绿通过")

        anchor_label = []
        if g in clin_phase.index:
            anchor_label.append(f"临床({clin_phase.loc[g, 'clinical_phase']})")
        if g in pre_genes:
            anchor_label.append("临床前体内")
        if not anchor_label:
            anchor_label.append("新候选/未入参考集")

        drug_str = ""
        if g in drug_best.index:
            dr = drug_best.loc[g]
            drug_str = f"{dr.drug_name} (Ph{int(dr.max_phase)}, 靶点数={int(dr.cotarget_count)})"

        ot_codes = ot_map.get(g, "")
        has_struct = any(c in ot_codes.split("|") for c in ("SM4", "SM5", "SM6", "PR4"))
        pub_n = int(pub.loc[g, "count"]) if (g in pub.index and pd.notna(pub.loc[g, "count"])) else None

        rows.append(
            dict(
                section="Tail_Top25" if g in top25.index else "List_AB_Extension",
                tail_rank=int(row.Tail),
                r4_rank=int(row.R4),
                gene=g,
                core_z=round(float(row.core), 3),
                tcell_bonus=round(float(row.bonus), 3),
                tail_score=round(float(row["tail"]), 3),
                worst_context_z=round(float(row.Worst_Context_Z), 3),
                tcell_boost=None if pd.isna(row.Tcell_Boost_Score) else round(float(row.Tcell_Boost_Score), 2),
                mal_detection_pct=None if pd.isna(row.malignant_detection) else round(float(row.malignant_detection) * 100, 1),
                eligible_systemic=bool(row.eligible),
                t_harm=bool(row.t_harm),
                iuis_iei=bool(g in iuis),
                oncokb_tsg=bool(row.TSG),
                context_alert=bool(row.alert),
                path_code=row.path,
                recommended_modality=ROUTE_CN.get(row.path, row.path),
                triage_reason="；".join(reasons),
                p0_hit_vs_obs=f"{int(p0.p0_hit_arms)}/{int(p0.p0_observed_arms)}",
                p0_reverse_arms=int(p0.p0_reverse_arms),
                p0_hit_studies=int(p0.p0_hit_studies),
                benchmark_status=" + ".join(anchor_label),
                chembl_selective_drug=drug_str,
                ot_tractability=ot_codes,
                has_ligand_or_pocket=bool(has_struct),
                pubmed_io_count=pub_n,
            )
        )

    out_df = pd.DataFrame(rows)
    out_csv = OUT / "top25_tail_triage_summary.csv"
    out_df.to_csv(out_csv, index=False, encoding="utf-8-sig")

    # Render Markdown summary doc
    md_lines = [
        "# R4 全景 Top-25 转化靶点分诊总表",
        "",
        "2026-12-13　｜　严格读取已封存的 [discover.csv](../results/tables/r4/discover.csv)（SHA-256 核验通过），未修改任何分数、排名或门槛。",
        "",
        "本表展示 **Track 1 重尾发现排序（`Tail`）前 25 名**的全部基因及其 **Track 2 四维安全分诊路径**，并附列位于 Top-25 之外的清单 A/B 代表（`RIPK1`、`ATG13`、`RAB1B`）。左侧反映跨环境增敏强度与外部 5 项新研究实测复现，右侧明示开发路径与安全警示来源，直观体现“**不丢顶级信号、不误杀好靶点、按模态分诊**”的双轨价值。",
        "",
        "## 一、Tail Top-25 全景分诊表",
        "",
        "| Tail 排名 | R4 排名 | 基因 | 主轴 (−Z) | 协同分 | 最坏环境 Z | 外部 P0 增敏/可测臂 (反向) | 推荐开发路径 | 触发原因 / 安全标注 | 基准与药物线索 |",
        "|---:|---:|---|---:|---:|---:|---:|---|---|---|",
    ]

    for rec in out_df[out_df.section.eq("Tail_Top25")].itertuples():
        clue = rec.benchmark_status
        if rec.chembl_selective_drug:
            clue += f"；{rec.chembl_selective_drug}"
        elif rec.has_ligand_or_pocket:
            clue += "；有配体/口袋结构"
        md_lines.append(
            f"| {rec.tail_rank} | {rec.r4_rank} | `{rec.gene}` | {rec.core_z:.2f} | +{rec.tcell_bonus:.2f} | "
            f"{rec.worst_context_z:+.2f} | {rec.p0_hit_vs_obs} ({rec.p0_reverse_arms}) | "
            f"{rec.recommended_modality} | {rec.triage_reason} | {clue} |"
        )

    sub25 = out_df[out_df.section.eq("Tail_Top25")]
    n_a = int(sub25.path_code.eq("A_research").sum())
    n_c = int(sub25.path_code.eq("C_delivery_review").sum())
    n_tsg = int(sub25.path_code.eq("TSG_hold").sum())
    n_gate = int(sub25.path_code.eq("insufficient_or_gate").sum())
    n_iuis = int(sub25.iuis_iei.sum())

    c_iuis = list(sub25.loc[sub25.path_code.eq("C_delivery_review") & sub25.iuis_iei, "gene"])
    other_iuis = list(sub25.loc[~sub25.path_code.eq("C_delivery_review") & sub25.iuis_iei, "gene"])

    md_lines.extend(
        [
            "",
            "### Top-25 分诊结构解读",
            f"- **Path A 全身研发优先（{n_a} 个）**：`TRAF2`、`ATG9A`、`ATG10`、`RB1CC1`、`EI24`、`TBK1`、`ATG12`、`ATG14`、`ATG7`、`STUB1`、`EPG5`、`ATG3`、`VPS4B`、`BIRC2`。高度富集于自噬、TNF/死亡信号与泛素化/ESCRT 轴，既包含 `BIRC2`、`TBK1`、`STUB1`、`ATG7`、`VPS4B` 等经典锚点，也包含 `ATG9A`、`ATG14`、`EI24` 等低文献覆盖候选（注：`EPG5` 虽原代 T 细胞未触发误伤，但额外标注有 IUIS 表 2 综合征免疫缺陷记录，临床前评估须重点留意）。",
            f"- **Path C 肿瘤靶向递送复核（{n_c} 个）**：`RELA`、`ATG101`、`IKBKG`、`RBCK1`、`IKBKB`。全部为强肿瘤增敏但触发原代 T 细胞误伤的靶点，其中 `{', '.join(c_iuis)}` 共 **{len(c_iuis)} 个**直接落入 IUIS 2024 人类联合免疫缺陷目录（全 Top-25 共 {n_iuis} 个命中 IUIS，另含 `{', '.join(other_iuis)}`），提示全身抑制免疫崩溃风险极高，应转向肿瘤特异递送而非无脑立项全身小分子。",
            f"- **Path D 抑癌基因暂缓 / 限癌种或改模态（{n_tsg} 个）**：`PTPN2`、`SOCS1`、`TNFAIP3`、`CHUK`。其中 `PTPN2`（临床 I 期 ABBV-CLS-484）与 `SOCS1`（临床 I/II 期编辑 TIL 疗法 KSQ-001EX）恰恰证明安全标签必须以**分诊提示**而非“一刀切删除”交付。",
            f"- **门槛/表达不足复核（{n_gate} 个）**：`RNF31`（单细胞恶性检出 9.5%，紧邻 10% 线）与 `GOLGA6L6`（T 细胞读数缺失且 3D 依赖未通过，起到过滤低置信信号的作用）。",
            "",
            "## 二、延伸附表：位于 Top-25 之外的清单 A / B 代表",
            "",
            "| Tail 排名 | R4 排名 | 基因 | 主轴 (−Z) | 协同分 | 最坏环境 Z | 外部 P0 增敏/可测臂 (反向) | 推荐开发路径 | 触发原因 / 安全标注 | 基准与药物线索 |",
            "|---:|---:|---|---:|---:|---:|---:|---|---|---|",
        ]
    )

    for rec in out_df[out_df.section.eq("List_AB_Extension")].itertuples():
        clue = rec.benchmark_status
        if rec.chembl_selective_drug:
            clue += f"；{rec.chembl_selective_drug}"
        elif rec.has_ligand_or_pocket:
            clue += "；有配体/口袋结构"
        md_lines.append(
            f"| {rec.tail_rank} | {rec.r4_rank} | `{rec.gene}` | {rec.core_z:.2f} | +{rec.tcell_bonus:.2f} | "
            f"{rec.worst_context_z:+.2f} | {rec.p0_hit_vs_obs} ({rec.p0_reverse_arms}) | "
            f"{rec.recommended_modality} | {rec.triage_reason} | {clue} |"
        )

    md_lines.extend(
        [
            "",
            "## 复现",
            "",
            "```powershell",
            "python scripts/40_r4_top25_triage_table.py",
            "```",
        ]
    )

    out_md = r.ROOT / "docs/R4_全景Top25分诊总表.md"
    out_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_csv} ({len(out_df)} rows) and {out_md}")
    print(out_df[["tail_rank", "r4_rank", "gene", "core_z", "path_code", "iuis_iei", "p0_hit_vs_obs", "p0_reverse_arms"]].to_string(index=False))


if __name__ == "__main__":
    main()
