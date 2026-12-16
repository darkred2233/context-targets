"""Export the coverage-adjusted parental Core Top-25 panoramic triage table."""

from pathlib import Path
import pandas as pd
import r4_triage as triage

ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "results/tables/v3_clean"
R4 = ROOT / "results/tables/r4"
EXTRA_CLUSTERS = {
    **triage.COMPLEX_CLUSTER,
    "ATG5": "巨自噬核心机器 (Autophagy)",
}
CORE_AUTO_EXT = triage.CORE_AUTOPHAGY | {"ATG5"}


def main():
    clean = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
    orig = pd.read_csv(R4 / "discover.csv", index_col="gene")
    clin = pd.read_csv(R4 / "clinical_evidence_corrected.csv")
    iuis = triage.load_iuis_genes()
    top25 = clean.nsmallest(25, "Core").copy()
    p0_df = pd.read_csv(V3 / "top25_p0_observed.csv")
    if not set(p0_df.gene).issubset(top25.index):
        raise ValueError("Re-run script 45 on current rankings")
    clin_set = set(clin.loc[clin.group.eq("Pos-Clinical"), "gene"])
    pre_set = set(clin.loc[clin.group.eq("Pos-Preclinical"), "gene"])
    rows = []
    for g, row in top25.iterrows():
        sub_p0 = p0_df[p0_df.gene.eq(g)]
        eff_path = triage.effective_path(g, row.path, iuis)
        route_cn = (
            "Path E · 遗传风险复核"
            if eff_path == "IUIS_hold"
            else triage.ROUTE_META[eff_path][0]
        )
        reasons = []
        if bool(row.TSG):
            reasons.append("OncoKB TSG/双角色")
        if bool(row.t_harm):
            reasons.append("原代 T 细胞误伤预警")
        if g in iuis:
            reasons.append("IUIS 人类免疫缺陷记录")
        if bool(row.alert):
            reasons.append(f"环境耐受(MaxZ={row.Worst_Context_Z:+.2f})")
        if not row.t_observed:
            reasons.append("T 细胞读数不全")
        if not row.pass_3d:
            reasons.append("3D 依赖门槛未通过或缺测")
        if pd.isna(row.malignant_detection):
            reasons.append("恶性细胞表达缺测")
        elif not bool(row.expressed):
            reasons.append(f"恶性检出<10%({row.malignant_detection:.1%})")
        if g in CORE_AUTO_EXT:
            reasons.append(triage.AUTOPHAGY_WARNING)
        if not reasons:
            reasons.append("体外四维初筛无警报")
        status = []
        if g in clin_set:
            status.append("临床开发参考")
        if g in pre_set:
            status.append("临床前体内锚点")
        if not status:
            status.append("未入参考集候选")
        rows.append(
            dict(
                clean_core_rank=int(row.Core),
                clean_global_rank=int(row.Global),
                archived_v2_tail_rank=int(orig.loc[g, "Tail"]),
                gene=g,
                cluster=EXTRA_CLUSTERS.get(g, "未归类"),
                core_z=round(float(row.core), 2),
                worst_z=round(float(row.Worst_Context_Z), 2),
                tcell_dual_benefit=bool(row.is_Tcell_DualBenefit),
                p0_hits_obs=f"{int(sub_p0.hit.sum())}/{len(sub_p0)} ({int(sub_p0.rev.sum())})",
                p0_hits=int(sub_p0.hit.sum()),
                p0_observed=len(sub_p0),
                p0_reverse=int(sub_p0.rev.sum()),
                iuis_iei=g in iuis,
                t_observed=row.t_observed,
                t_harm=row.t_harm,
                TSG=row.TSG,
                path_code=eff_path,
                recommended_modality=route_cn,
                review_notes="；".join(reasons),
                benchmark_status="+".join(status),
            )
        )
    out_df = pd.DataFrame(rows)
    out_df.to_csv(
        V3 / "top25_clean_parental_triage.csv", index=False, encoding="utf-8-sig"
    )
    old = set(orig.nsmallest(25, "Tail").index)
    new = set(top25.index)
    leaving = "、".join(f"{g}（现第 {clean.at[g, 'Core']}）" for g in sorted(old - new))
    entering = "、".join(f"{g}（第 {clean.at[g, 'Core']}）" for g in sorted(new - old))
    md = [
        "# 仅亲本清洁基准（v3 Clean-Parental）纯肿瘤主轴 Core Top-25 分诊总表",
        "",
        "排除 Lawson 的 4 条改造背景、ICRAFT_ICR85（koIFNGR1）和 ICRAFT_ICR512（CRISPRa），在合并实验臂前对齐人鼠同源及 HGNC 历史符号。Core 在环境内按研究汇总，Global 按臂汇总，两者均按实测覆盖率校正并按环境研究数收缩加权。T 细胞标签不参与这两个排名。P0 计数按可测臂汇总，括号中为反向数，同一研究内的臂相关。",
        "",
        f"与 v2 混合版 Tail 前 25 重合 **{len(old & new)}/25**。进入名单的有 {entering}。离开名单的有 {leaving}。排名变化本身不能确定分子机制。",
        "",
        "路径仅用于复核，初筛未触发不能证明安全。缺测和未见警报分开记录。功能模块沿用历史人工分类，未归类者保留空缺。[下载 CSV](../results/tables/v3_clean/top25_clean_parental_triage.csv) · [研究主稿](Context-Targets_研究主稿.md)",
        "",
        "| 亲本 Core 排名 | 亲本 Global 排名 | 旧混合版排名 | 基因 | 功能复合物簇 | 纯肿瘤 −Z | 最坏环境 Z | T细胞双效 | P0 增敏/可测(反向) | 分诊路径 | 复核原因与安全标注 | 参考状态 |",
        "|---:|---:|---:|---|---|---:|---:|:---:|---:|---|---|---|",
    ]
    for r in out_df.itertuples():
        dual = "缺测" if not r.t_observed else ("是" if r.tcell_dual_benefit else "—")
        md.append(
            f"| {r.clean_core_rank} | {r.clean_global_rank} | {r.archived_v2_tail_rank} | `{r.gene}` | {r.cluster} | "
            f"{r.core_z:.2f} | {r.worst_z:+.2f} | {dual} | {r.p0_hits_obs} | {r.recommended_modality} | {r.review_notes} | {r.benchmark_status} |"
        )
    (ROOT / "docs/V3_仅亲本Top25分诊总表.md").write_text(
        "\n".join(md) + "\n", encoding="utf-8"
    )
    print(
        "Wrote docs/V3_仅亲本Top25分诊总表.md and results/tables/v3_clean/top25_clean_parental_triage.csv"
    )


if __name__ == "__main__":
    main()
