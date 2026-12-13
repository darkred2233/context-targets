"""Post-ranking annotations. No patient data or molecular annotations feed back into ranks."""

from importlib import import_module
import pandas as pd
from scipy.stats import spearmanr, false_discovery_control

r = import_module("30_r4_discover")
out = r.OUT
drug = r.ROOT / "data_raw/drug_perturbation"


def tcga(genes):
    rows = []
    h = pd.read_csv(
        r.ROOT / "data_raw/crispr_lockbox_r3/hgnc_complete_set.txt",
        sep="\t",
        usecols=["symbol", "prev_symbol"],
    )
    prev = h.dropna().copy()
    prev["prev_symbol"] = prev.prev_symbol.str.split("|", regex=False)
    prev = prev.explode("prev_symbol")
    prev = prev[~prev.prev_symbol.duplicated(False) & ~prev.prev_symbol.isin(h.symbol)]
    for c in ["SKCM", "COADREAD"]:
        x = pd.read_csv(r.RAW / (c + ".gz"), index_col=0, sep="\t")
        x = x.loc[:, x.columns.str.endswith("-01")]
        x = x.T.groupby(x.columns.str[:12]).mean().T.groupby(level=0).mean()
        for g in genes:
            symbol = g
            if g not in x.index:
                matches = prev.loc[
                    prev.symbol.eq(g) & prev.prev_symbol.isin(x.index), "prev_symbol"
                ]
                if len(matches) != 1:
                    continue
                symbol = matches.item()
            for marker in ["CD8A", "PTPRC"]:
                xy = x.loc[[symbol, marker]].T.dropna()
                if xy.nunique().min() < 2:
                    continue
                rho, p = spearmanr(xy[symbol], xy[marker])
                rows.append(
                    dict(
                        gene=g,
                        source_symbol=symbol,
                        cancer=c,
                        marker=marker,
                        n=len(xy),
                        rho=rho,
                        p=p,
                    )
                )
    y = pd.DataFrame(rows)
    y["q"] = false_discovery_control(y.p)
    y.to_csv(out / "tcga.csv", index=False)
    return y


def fmt(x):
    return "缺测" if pd.isna(x) else f"{x:.2f}"


def main():
    r.verify()
    x = pd.read_csv(out / "discover.csv", index_col="gene")
    old = pd.read_csv(r.ROOT / "data_raw/reference/io_target_benchmark_v1.csv")
    known = pd.read_csv(out / "clinical_evidence_corrected.csv")
    x["anchor"] = x.index.isin(known.gene)
    x["risk_reference"] = x.index.isin(old[old.benchmark_group.eq("Neg-Risk")].gene)
    paired = pd.read_csv(out / "audit/paired_evidence.csv")
    x["acquired_report"] = x.index.isin(
        paired[paired.evidence.eq("paired_clinical")].gene
    )
    x[
        [
            "TSG",
            "alert",
            "t_harm",
            "path",
            "risk_reference",
            "acquired_report",
            "anchor",
            "R4",
        ]
    ].to_csv(out / "postfreeze_flags.csv")
    x = x[
        (x.R4 <= 50) | x.index.isin(r.NAMED[:21]) | (x.eligible & x.core.ge(2))
    ].copy()
    y = tcga(x.index)
    for (c, marker), g in y.groupby(["cancer", "marker"]):
        x = x.join(
            g.set_index("gene")[["rho", "q", "n"]].add_prefix(c + "_" + marker + "_")
        )
    d = pd.read_csv(drug / "chembl_phase1_4_selective.csv")
    single = d[
        d.cotarget_count.eq(1) & d.all_targets.eq(d.gene) & d.max_phase.between(1, 4)
    ]
    x["single_drug"] = x.index.isin(single.gene)
    x["list_A"] = (
        x.single_drug
        & x.eligible
        & x.core.ge(2)
        & ~x.risk_reference
        & ~x.acquired_report
    )
    drugs = d[d.gene.isin(x.index)]
    drugs.to_csv(out / "drug_annotations.csv", index=False)
    x.loc[x.list_A].reset_index().merge(single, on="gene").to_csv(
        out / "A.csv", index=False
    )
    ot = pd.read_parquet(drug / "opentargets_tractability.parquet")
    ot = ot[ot.supported & ot.gene.isin(x.index)].copy()
    ot.to_csv(out / "OT.csv", index=False)
    ot["code"] = ot.modality + ot.bucket.astype(str)
    x = x.join(ot.groupby("gene").code.agg("|".join).rename("tractability"))
    x["structure"] = x.index.isin(ot[ot.code.isin(["SM4", "SM6", "PR4"])].gene)
    x["clinical_prior"] = x.index.isin(ot[ot.bucket.le(3)].gene) | x.index.isin(d.gene)
    x = x.join(pd.read_csv(out / "pubmed.csv", index_col="gene")[["count", "status"]])
    x["low"] = x["count"].le(5) & x.status.eq("ok")
    x["list_B"] = (
        x.R4.le(50)
        & x.structure
        & x.low
        & ~x.clinical_prior
        & ~x.anchor
        & ~x.risk_reference
        & ~x.acquired_report
        & x.is_Tcell_DualBenefit.eq(True)
    )
    x.loc[x.list_B].to_csv(out / "B.csv")
    x.loc[x.R4.le(50) & x.low & x.is_Tcell_DualBenefit.eq(True) & ~x.structure].to_csv(
        out / "watch_structure_unproven.csv"
    )
    ctrp = pd.read_csv(out.parent / "module1/m1_ctrp_crispr_crossval.csv")
    ctrp = ctrp[ctrp.gene.isin(x.index)]
    ctrp.to_csv(out / "ctrp.csv", index=False)
    x.to_csv(out / "candidate_profiles.csv")
    print(
        x.loc[
            x.list_B | x.list_A,
            [
                "R4",
                "list_A",
                "list_B",
                "tractability",
                "count",
                "SKCM_CD8A_rho",
                "COADREAD_CD8A_rho",
            ],
        ].to_string()
    )
    intro = """# R4 候选证据卡

[清单 A](../results/tables/r4/A.csv) · [清单 B](../results/tables/r4/B.csv) · [结构证据不足的观察集](../results/tables/r4/watch_structure_unproven.csv) · [完整档案](../results/tables/r4/candidate_profiles.csv)

本页列明 Top-50、指定复核对象和强增敏备选。排名在注释前固定。候选为计算假设，不能直接用于用药决策。B 只代表文献和结构筛查通过，未核实首创性。排名靠后且显示受限者不能进入全身路径。区室、递送、蛋白功能和药理作用方向均需独立核实。

六个 Z 依次为 CAR-T、CTL、IFNγ、TNFα、NK、未用 ICB 的体内免疫，负值表示增敏。原代 T 读数依次为 CRISPRi 最低值、抑制环境均值和增效分。恶性检出率及恶性相对 T/NK 的 log2(1+CPM) 差取两个队列中位数。单细胞是表达代理。

[Open Targets 证据](../results/tables/r4/OT.csv)中 SM4 表示配体结构、SM5 为高质量配体、SM6 为高质量口袋，PR4 为降解相关文献，PR5–7 只是泛素化或半衰期线索。不能从 SM4 推断存在高选择性可用药，不能从 PR6/7 断言可用 PROTAC。临床阶段是任意适应证的历史最高阶段。未记录药物不等于无药。[药物原表](../results/tables/r4/drug_annotations.csv)

[PubMed 查询](../results/tables/r4/pubmed.csv)含正式符号和历史别名，至 2026-12-12，简称可能误匹配。CTRP 复用模块 05 基因依赖对 AAC 的 Spearman 与原始多重校正，列出 q 最小的一项用于索引，可能为不同分子或多靶药物。[全部 CTRP 配对](../results/tables/r4/ctrp.csv)

[TCGA](../results/tables/r4/tcga.csv)使用 UCSC Xena [SKCM](https://tcga.xenahubs.net/download/TCGA.SKCM.sampleMap/HiSeqV2.gz) 与 [COADREAD](https://tcga.xenahubs.net/download/TCGA.COADREAD.sampleMap/HiSeqV2.gz) 的原发肿瘤样本，患者内取均值。缺少现名时只接受唯一且无现名冲突的 HGNC 旧名，原始名称见 source_symbol。列出与 CD8A 的 Spearman 及跨队列、基因、CD8A/PTPRC 两种指标统一 BH 校正的 q 值。混合细胞组成和肿瘤纯度会影响结果，这些相关不检验治疗获益。
"""
    parts = [intro]
    for g, a in x.iterrows():
        tag = (
            "A"
            if a.list_A
            else "B"
            if a.list_B
            else "受限"
            if not a.eligible
            else "参考"
        )
        zs = " / ".join(fmt(a[c]) for c in r.POOL)
        ts = " / ".join(fmt(a[c]) for c in [*r.C, r.B])
        drugtext = (
            "、".join(
                f"{v.drug_name}（{v.max_phase:g}期，{v.cotarget_count} 靶）"
                for v in drugs[drugs.gene.eq(g)].itertuples()
            )
            or "无合格直接记录"
        )
        link = ctrp[ctrp.gene.eq(g)].sort_values("fdr")
        note = (
            "无可核配对"
            if link.empty
            else f"{link.compound.iloc[0]}，n={int(link.n_cell_lines.iloc[0])}，ρ={link.spearman_rho_crispr_vs_aac.iloc[0]:.3f}，q={link.fdr.iloc[0]:.3g}"
        )
        tc = "，".join(
            f"{c} ρ={fmt(a[c + '_CD8A_rho'])}（q={a[c + '_CD8A_q']:.3g}）"
            if pd.notna(a[c + "_CD8A_rho"])
            else c + " 缺测"
            for c in ["SKCM", "COADREAD"]
        )
        ottext = (
            a.tractability.replace("|", "、") if pd.notna(a.tractability) else "无记录"
        )
        pub = f"{int(a['count'])} 篇" if pd.notna(a["count"]) else "未检索"
        parts.append(f"""## {g}　{tag} · 排名 {a.R4}

- 肿瘤 Z 为 {zs}。主轴 {a.core:.2f}，加分 {a.bonus:.2f}，3D {fmt(a[r.O])}。
- 原代 T 为 {ts}。恶性检出 {a[r.D]:.1%}，恶性与免疫表达对数差 {fmt(a.Malignant_vs_Immune_LogFC)}。分诊 {a.path}，{"已有锚点" if a.anchor else "未列为锚点"}。
- OT 为 {ottext}。免疫肿瘤文献 {pub}。{drugtext}。
- CTRP {note}。TCGA 与 CD8A 相关为 {tc}。
""")
    (r.ROOT / "docs/R4_候选档案.md").write_text("\n".join(parts), encoding="utf8")


if __name__ == "__main__":
    main()
