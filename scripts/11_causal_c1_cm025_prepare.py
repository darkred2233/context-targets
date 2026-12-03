r"""实验 C1 第 1 步：从 Braun 2020 附表中构建 CheckMate 025（nivolumab vs everolimus 随机对照）的分析集。

关键点
1. 只保留 CM-025 的患者。CM-009 / CM-010 等研究只有 nivolumab、没有对照药，混进来会破坏随机化。
2. 生物标志物（CD8、NK、MHC-I 残差等）在“看不到结局、不区分治疗臂”的情况下计算：
   在 CM-025 全体 RNA 样本内做基因标准化，定义与 08b 号脚本完全一致。
3. 先只导出协变量文件给实验 C0 用；结局列写进另一个文件，C0 做完、预注册定稿后再打开。

输入：data_raw/clinical_icb/Braun_2020/Braun_2020_NatMed_TableS1_S4_MOESM2.xlsx
输出：results/tables/causal/c1_cm025_analysis_set.csv      （协变量 + 生物标志物，无结局）
      results/tables/causal/c1_cm025_outcomes_LOCKED.csv   （结局，预注册后再读）
运行：python scripts/11_causal_c1_cm025_prepare.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
XLSX = (
    ROOT / "data_raw/clinical_icb/Braun_2020/Braun_2020_NatMed_TableS1_S4_MOESM2.xlsx"
)
OUT = ROOT / "results/tables/causal"
OUT.mkdir(parents=True, exist_ok=True)

SIG = {  # 与 08b_module4_mhci_nk_interaction.py 保持一致
    "nk": "NCR1 NCR3 KLRF1 KLRC1 KLRC2 XCL1 XCL2 KIR2DL4".split(),
    "cd8": "CD8A CD8B CD3D CD3E CD3G".split(),
    "mhc": ["B2M", "HLA-A", "HLA-B", "HLA-C"],
    "ptprc": ["PTPRC"],
    "ctl_ifn": "CD8A CD8B GZMB PRF1 IFNG CXCL9 CXCL10 STAT1 IRF1 NKG7".split(),
    "emt_pos": "VIM ZEB1 SNAI2 FN1 CDH2 TWIST1".split(),
    "emt_neg": "CDH1 EPCAM KRT8 KRT18".split(),
}
LOF = (
    "Nonsense_Mutation|Frame_Shift|Splice_Site|Nonstop_Mutation|Translation_Start_Site|"
    "stop_gained|frameshift|splice_acceptor|splice_donor|start_lost"
)


def pick(df, *cands, required=False):
    """在不同版本附表里找列名（大小写、下划线差异）。找不到时打印全部列名，便于手动指定。"""
    norm = {str(c).lower().replace(" ", "_"): c for c in df.columns}
    for c in cands:
        k = c.lower().replace(" ", "_")
        if k in norm:
            return norm[k]
    if required:
        raise KeyError(f"找不到列 {cands}；现有列：{list(df.columns)}")
    print(f"  [提示] 未找到可选列 {cands}，该变量将缺失")
    return None


def std(s):
    return (s - s.mean()) / s.std()


def main():
    s1 = pd.read_excel(XLSX, sheet_name="S1_Clinical_and_Immune_Data", skiprows=1)
    cohort_col = pick(s1, "Cohort", "Trial", "Study", required=True)
    print("  S1 中各研究人数：", s1[cohort_col].value_counts(dropna=False).to_dict())
    cm = s1[s1[cohort_col].astype(str).str.strip().eq("CM-025")].copy()
    cm = cm.dropna(subset=["RNA_ID"])
    cm = cm[cm["RNA_ID"].astype(str).str.strip().ne("NA")]
    arm = cm[pick(cm, "Arm", required=True)].astype(str).str.upper().str.strip()
    assert set(arm) <= {"NIVOLUMAB", "EVEROLIMUS"}, set(arm)
    print(
        f"  CM-025 且有 RNA-seq：{len(cm)} 例（nivolumab {int((arm == 'NIVOLUMAB').sum())}，"
        f"everolimus {int((arm == 'EVEROLIMUS').sum())}）"
    )

    # ---- 表达与生物标志物（不看结局、不分臂）----
    ex = pd.read_excel(XLSX, sheet_name="S4A_RNA_Expression", skiprows=1)
    ex = ex.set_index(ex.columns[0])
    ex.index = ex.index.astype(str).str.upper().str.strip()
    ex = ex.apply(pd.to_numeric, errors="coerce").groupby(level=0).mean()
    ids = cm["RNA_ID"].astype(str).str.strip()
    missing = sorted(set(ids) - set(ex.columns.astype(str)))
    if missing:
        print(
            f"  [警告] {len(missing)} 个 RNA_ID 不在表达矩阵中，将被剔除：{missing[:5]} ..."
        )
    cm = cm[ids.isin(ex.columns.astype(str)).to_numpy()].copy()
    ex = ex[cm["RNA_ID"].astype(str).str.strip()]
    if np.nanpercentile(ex.to_numpy(), 95) > 50:  # 线性尺度时转 log2
        ex = np.log2(ex.clip(lower=0) + 1)
    z = ex.sub(ex.mean(axis=1), axis=0).div(ex.std(axis=1).replace(0, np.nan), axis=0)

    def score(genes):
        g = [x for x in genes if x in z.index and z.loc[x].notna().any()]
        print(f"    签名基因可用 {len(g)}/{len(genes)}")
        return std(z.loc[g].mean(axis=0)).to_numpy()

    out = pd.DataFrame(
        {
            "patient_id": cm["SUBJID"].astype(str).to_numpy(),
            "rna_id": cm["RNA_ID"].astype(str).to_numpy(),
        }
    )
    for k in ["nk", "cd8", "mhc", "ptprc", "ctl_ifn"]:
        out[k] = score(SIG[k])
    out["emt"] = std(
        pd.Series(score(SIG["emt_pos"]) - score(SIG["emt_neg"]))
    ).to_numpy()
    Xr = np.column_stack([np.ones(len(out)), out["ptprc"], out["cd8"]])
    beta = np.linalg.lstsq(Xr, out["mhc"], rcond=None)[0]
    out["mhc_resid"] = std(out["mhc"] - Xr @ beta)
    out["ratio"] = out["nk"] - out["cd8"]

    # ---- 基线协变量（随机化前测得）----
    c_age = pick(cm, "Age")
    c_sex = pick(cm, "Sex")
    c_mskcc = pick(cm, "MSKCC")
    c_prior = pick(cm, "Number_of_Prior_Therapies")
    c_site = pick(cm, "Tumor_Sample_Primary_or_Metastasis")
    if c_age:
        out["age_z"] = (
            std(pd.to_numeric(cm[c_age], errors="coerce")).fillna(0).to_numpy()
        )
    if c_sex:
        out["male"] = (
            cm[c_sex].astype(str).str.upper().str.startswith("M").astype(int).to_numpy()
        )
    if c_mskcc:
        mm = cm[c_mskcc].astype(str).str.upper()
        out["mskcc_int"] = np.select(
            [
                mm.str.startswith("FAV"),
                mm.str.startswith("INT"),
                mm.str.startswith("POOR"),
            ],
            [0, 1, 2],
            default=np.nan,
        )
    if c_prior:
        out["prior_tx"] = pd.to_numeric(cm[c_prior], errors="coerce").to_numpy()
    if c_site:
        out["sample_met"] = (
            cm[c_site].map({"PRIMARY": 0.0, "METASTASIS": 1.0}).to_numpy()
        )
        out["sample_site_unknown"] = cm[c_site].isna().astype(int).to_numpy()
    if "Deletion_9p21.3" in cm.columns:
        out["del9p21"] = cm["Deletion_9p21.3"].map({"MUT": 1.0, "WT": 0.0}).to_numpy()

    # PBRM1 功能缺失（来自 S2 WES；未测序者保持缺失）
    try:
        mt_ref = cm[["SUBJID", pick(cm, "MAF_Tumor_ID", required=True)]].dropna()
        s2 = pd.read_excel(
            XLSX,
            sheet_name="S2_WES_Data",
            skiprows=1,
            usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification"],
        )
        seq = set(s2["Tumor_Sample_Barcode"])
        pos = set(
            s2.loc[
                (s2.Hugo_Symbol == "PBRM1")
                & s2.Variant_Classification.str.contains(LOF, case=False, na=False),
                "Tumor_Sample_Barcode",
            ]
        )
        lof = {
            str(sid): (int(bc in pos) if bc in seq else np.nan)
            for sid, bc in mt_ref.itertuples(index=False)
        }
        out["pbrm1_lof"] = out["patient_id"].map(lof)
    except (KeyError, ValueError) as exc:
        print(f"  [提示] 跳过 PBRM1：{exc}")

    out["nivo"] = (arm.loc[cm.index] == "NIVOLUMAB").astype(int).to_numpy()
    assert len(out) == out.patient_id.nunique() == out.rna_id.nunique()
    assert set(cm["Deletion_9p21.3"].dropna()) <= {"MUT", "WT"}
    out.to_csv(OUT / "c1_cm025_analysis_set.csv", index=False, encoding="utf-8-sig")

    # ---- 结局（单独存放）----
    oc = pd.DataFrame(
        {
            "patient_id": out["patient_id"],
            "os_m": pd.to_numeric(cm["OS"], errors="coerce").to_numpy(),
            # Braun 附表 *_CNSR：1=事件、0=删失（与 03 号脚本相同）；第 2 步会用 KM 中位数再核对一次
            "os_event": pd.to_numeric(cm["OS_CNSR"], errors="coerce").to_numpy(),
            "pfs_m": pd.to_numeric(cm["PFS"], errors="coerce").to_numpy(),
            "pfs_event": pd.to_numeric(cm["PFS_CNSR"], errors="coerce").to_numpy(),
            "orr": cm["ORR"]
            .astype(str)
            .str.upper()
            .str.strip()
            .map({"CR": 1, "PR": 1, "SD": 0, "PD": 0, "CRPR": 1})
            .to_numpy(),
        }
    )
    oc.to_csv(OUT / "c1_cm025_outcomes_LOCKED.csv", index=False, encoding="utf-8-sig")
    print(f"  已写出 {len(out)} 例分析集与结局文件（结局文件预注册前不要打开）")


if __name__ == "__main__":
    main()
