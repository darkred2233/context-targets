r"""实验 C3：DepMap 分子开关的因果稳健性 —— DML 去混杂 + 阴性对照校准 +（可选）敏感性分析。

只对“遗传型开关”（驱动突变、局部 CNV、基因组不稳定）做因果解读：它们在细胞系建立前就已存在，
不会被该基因的敲除效应反过来影响。表达型开关（IFN_Response、EMT、TNF_NFkB 等）可能与目标基因
处在同一条通路上、甚至由目标基因自身驱动，这里只做标注，不给因果结论（见指导文档 6.2 节）。

输入：data_raw/crispr_depmap/ 下 06 号脚本已在用的文件 +
      results/tables/module2/m2_validated_activation_switches_fdr05.csv
可选：data_raw/crispr_depmap/OmicsSomaticMutationsMatrixDamaging*.csv（阴性对照暴露需要）
输出：results/tables/causal/c3_dml_switches.csv, c3_negative_controls.csv
运行：python scripts/13_causal_c3_depmap_dml.py --n-rep 3
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from causal_utils import SEED, dml_plr_matrix, empirical_calibration

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data_raw" / "crispr_depmap"
SW = ROOT / "results/tables/module2/m2_validated_activation_switches_fdr05.csv"
OUT = ROOT / "results/tables/causal"
OUT.mkdir(parents=True, exist_ok=True)

GENETIC_FAMILIES = ["Driver_Mutation", "CNV_GenomicInstability"]
DRIVERS = ["TP53", "KRAS", "BRAF", "PIK3CA", "NRAS", "PTEN", "APC", "CTNNB1", "STK11"]
# 长基因、常见“乘客”突变：理论上不应改变免疫相关基因的敲除效应 → 阴性对照暴露
NC_EXPOSURE_GENES = [
    "TTN",
    "MUC16",
    "CSMD3",
    "RYR2",
    "LRP1B",
    "SYNE1",
    "USH2A",
    "OBSCN",
    "FLG",
    "DNAH5",
    "RYR1",
    "PCLO",
]


def clean_cols(df):
    df.columns = [c.split(" (")[0].strip().upper() for c in df.columns]
    return df.T.groupby(level=0).median().T


def load():
    dm = clean_cols(pd.read_csv(RAW / "CRISPRGeneEffect_26Q3.csv", index_col=0))
    mod = pd.read_csv(RAW / "Model_24Q4_full.csv").set_index("ModelID")
    sigs = pd.read_csv(RAW / "OmicsSignatures.csv", index_col=0)
    mut = pd.read_csv(RAW / "OmicsSomaticMutationsMatrixHotspot_24Q4.csv", index_col=0)
    mut.columns = [c.split(" (")[0].strip().upper() for c in mut.columns]
    mut = mut.T.groupby(level=0).max().T
    arm = pd.read_csv(RAW / "arm_level_cn_log2.csv", index_col=0)
    expr_f = RAW / "OmicsExpressionProteinCodingGenesTPMLogp1_24Q4.csv"
    expr = clean_cols(pd.read_csv(expr_f, index_col=0)) if expr_f.exists() else None
    dmg_files = sorted(RAW.glob("OmicsSomaticMutationsMatrixDamaging*.csv"))
    dmg = None
    if dmg_files:
        dmg = pd.read_csv(dmg_files[-1], index_col=0)
        dmg.columns = [c.split(" (")[0].strip().upper() for c in dmg.columns]
        dmg = dmg.T.groupby(level=0).max().T
    return dm, mod, sigs, mut, arm, expr, dmg


def build_features(lines, sigs, mut, arm):
    """与 06 号脚本完全相同的遗传型开关定义（保证结果可直接对照）。"""
    f = pd.DataFrame(index=lines)
    for a, name in [
        ("9p", "Chr9p_Loss"),
        ("18q", "Chr18q_Loss"),
        ("13q", "Chr13q_Loss"),
    ]:
        if a in arm.columns:
            v = -arm[a].reindex(lines)
            f[name] = (v - v.mean()) / v.std()
    for sc, name in [
        ("Aneuploidy", "Aneuploidy"),
        ("CIN", "CIN_Score"),
        ("MSIScore", "MSI_Score"),
    ]:
        if sc in sigs.columns:
            v = pd.to_numeric(sigs[sc].reindex(lines), errors="coerce")
            f[name] = (v - v.mean()) / v.std()
    for d in DRIVERS:
        if d in mut.columns:
            f[f"{d}_Mut"] = (mut[d].reindex(lines) > 0).astype(float)
    return f


def build_covariates(lines, mod, sigs, include_msi=True):
    """调整集：只放“开关之前或与之平行”的变量（谱系、性别、祖源、培养方式、取材部位、倍性）。

    不放表达量主成分 —— 它们可能是开关 → 依赖性之间的中介，调整会吃掉真实效应（过度调整）。
    """
    lin = mod["OncotreeLineage"].reindex(lines).fillna("Other")
    vc = lin.value_counts()
    lin = lin.where(lin.isin(vc[vc >= 15].index), "Other")
    X = pd.get_dummies(lin, prefix="Lin", drop_first=True, dtype=float)
    for col in ["Ploidy", "WGD"]:
        value = pd.to_numeric(sigs[col].reindex(lines), errors="coerce")
        X[col] = value.fillna(value.median())
        X[col + "_missing"] = value.isna().astype(float)
    if include_msi and "MSIScore" in sigs.columns:
        X["MSIScore"] = pd.to_numeric(
            sigs["MSIScore"].reindex(lines), errors="coerce"
        ).fillna(0.0)
    for col in ["Sex", "GrowthPattern", "PrimaryOrMetastasis", "PatientRace"]:
        if col in mod.columns:
            X = X.join(
                pd.get_dummies(
                    mod[col].reindex(lines).fillna("Unknown"),
                    prefix=col,
                    drop_first=True,
                    dtype=float,
                )
            )
    if "Age" in mod.columns:
        age = pd.to_numeric(mod["Age"].reindex(lines), errors="coerce")
        X["Age"] = age.fillna(age.median())
        X["Age_missing"] = age.isna().astype(float)
    return X


def main(n_rep, n_nc_outcomes):
    dm, mod, sigs, mut, arm, expr, dmg = load()
    sw = pd.read_csv(SW)
    sw["is_genetic"] = sw["switch_family"].isin(GENETIC_FAMILIES)
    print(
        f"[C3] FDR<0.05 开关共 {len(sw)} 对，其中遗传型 {sw.is_genetic.sum()} 对，表达型 {(~sw.is_genetic).sum()} 对"
    )

    lines = sorted(
        set(dm.index)
        & set(mod.index)
        & set(sigs.index)
        & set(arm.index)
        & set(mut.index)
        & set(expr.index)
        & set(dmg.index)
    )
    # Keep one model per known donor so a shared donor never crosses training and test folds.
    donors = mod.reindex(lines)["PatientID"]
    lines = [
        i for i in lines if pd.isna(donors.loc[i]) or not donors.duplicated().loc[i]
    ]
    feats = build_features(lines, sigs, mut, arm)
    pd.DataFrame(
        {"model_id": lines, "lineage": mod.loc[lines, "OncotreeLineage"]}
    ).to_csv(OUT / "c3_model_inventory.csv", index=False)
    sw.loc[~sw.is_genetic, ["gene", "switch", "val_replicated"]].to_csv(
        OUT / "c3_expression_associations.csv", index=False
    )

    gen = sw[sw.is_genetic]
    genes = sorted(set(gen["gene"]) & set(dm.columns))

    # 阴性对照结局：几乎所有细胞系都不表达的基因（敲除不应有生物学作用）
    nc_out = []
    if expr is not None:
        lowexpr = (expr.reindex(lines) < 0.5).mean(axis=0)
        observed = dm.loc[lines].notna().all()
        cand = sorted(
            (set(lowexpr.index[lowexpr >= 0.95]) & set(observed.index[observed]))
            - set(genes)
        )
        rng = np.random.default_rng(SEED)
        nc_out = (
            list(rng.choice(cand, size=min(n_nc_outcomes, len(cand)), replace=False))
            if cand
            else []
        )
    print(f"[C3] 目标基因 {len(genes)} 个，阴性对照结局基因 {len(nc_out)} 个")

    rows, nc_rows = [], []
    for include_msi, fset in [
        (True, [c for c in feats.columns if c != "MSI_Score"]),
        (False, ["MSI_Score"]),
    ]:
        fset = [c for c in fset if c in set(gen["switch"]) and c in feats.columns]
        if not fset:
            continue
        # Fit nuisance models on jointly observed exposures; keep measured outcomes.
        complete = feats.loc[:, fset].dropna().index
        X = build_covariates(complete, mod, sigs, include_msi=include_msi)
        Yall = dm.loc[complete, genes + nc_out]
        ok = Yall.notna().all()
        Yall = Yall.loc[:, ok]
        D = feats.loc[complete, fset]
        th, se = dml_plr_matrix(
            Yall.to_numpy(), D.to_numpy(), X.to_numpy(), n_rep=n_rep, seed=SEED
        )
        th = pd.DataFrame(th, index=fset, columns=Yall.columns)
        se = pd.DataFrame(se, index=fset, columns=Yall.columns)
        for f in fset:
            nc_cols = [g for g in nc_out if g in th.columns]
            t_nc = (
                (th.loc[f, nc_cols] / se.loc[f, nc_cols]).to_numpy()
                if nc_cols
                else np.array([])
            )
            for g in nc_cols:
                nc_rows.append(
                    dict(
                        switch=f,
                        nc_type="outcome_nonexpressed_gene",
                        nc_gene=g,
                        theta=th.loc[f, g],
                        t=th.loc[f, g] / se.loc[f, g],
                    )
                )
            for _, r in gen[gen["switch"] == f].iterrows():
                g = r["gene"]
                if g not in th.columns:
                    continue
                t = th.loc[f, g] / se.loc[f, g]
                cal = empirical_calibration(t_nc, [t]) if len(t_nc) >= 30 else None
                rows.append(
                    dict(
                        gene=g,
                        switch=f,
                        switch_family=r["switch_family"],
                        n=len(complete),
                        ols_beta_06=r["disc_beta"],
                        ols_t_06=r["disc_t"],
                        dml_theta=th.loc[f, g],
                        dml_se=se.loc[f, g],
                        dml_t=t,
                        dml_p=2 * stats.norm.sf(abs(t)),
                        nc_null_mu=cal["null_mu"] if cal else np.nan,
                        nc_null_sd=cal["null_sd"] if cal else np.nan,
                        p_calibrated=float(cal["p_cal"][0]) if cal else np.nan,
                    )
                )

    res = pd.DataFrame(rows)
    # 阴性对照暴露：长基因乘客突变（需要 damaging 矩阵）
    if dmg is not None and len(res):
        Xc = build_covariates(lines, mod, sigs, include_msi=True)
        ncx = [
            g
            for g in NC_EXPOSURE_GENES
            if g in dmg.columns and (dmg[g].reindex(lines) > 0).sum() >= 20
        ]
        if ncx:
            Dn = pd.DataFrame(
                {f"NC_{g}_Mut": (dmg[g].reindex(lines) > 0).astype(float) for g in ncx}
            )
            Yt = dm.loc[lines, sorted(set(res["gene"]))]
            Yt = Yt.dropna(axis=1)
            thn, sen = dml_plr_matrix(
                Yt.to_numpy(), Dn.to_numpy(), Xc.to_numpy(), n_rep=n_rep, seed=SEED
            )
            for i, f in enumerate(Dn.columns):
                for j, g in enumerate(Yt.columns):
                    nc_rows.append(
                        dict(
                            switch=f,
                            nc_type="exposure_passenger_mutation",
                            nc_gene=g,
                            theta=thn[i, j],
                            t=thn[i, j] / sen[i, j],
                        )
                    )
    nc = pd.DataFrame(nc_rows)
    if len(res):
        res["fdr_dml"] = stats.false_discovery_control(res["dml_p"].to_numpy())
        res["fdr_calibrated"] = (
            stats.false_discovery_control(res["p_calibrated"].fillna(1).to_numpy())
            if res["p_calibrated"].notna().any()
            else np.nan
        )
        res["sign_agrees_with_06"] = np.sign(res["dml_theta"]) == np.sign(
            res["ols_beta_06"]
        )
    res.to_csv(OUT / "c3_dml_switches.csv", index=False, encoding="utf-8-sig")
    nc.to_csv(OUT / "c3_negative_controls.csv", index=False, encoding="utf-8-sig")
    if len(nc):
        print("[C3] 阴性对照 t 统计量（理想：中位数≈0，MAD 标准差≈1）")
        print(
            nc.groupby("nc_type")["t"].agg(
                ["count", "median", lambda s: 1.4826 * (s - s.median()).abs().median()]
            )
        )
    if len(res):
        print(
            f"[C3] 遗传型开关 {len(res)} 对：DML FDR<0.05 {int((res.fdr_dml < 0.05).sum())} 对，"
            f"阴性对照校准后 FDR<0.05 {int((res.fdr_calibrated < 0.05).sum()) if res.fdr_calibrated.notna().any() else 'NA'} 对，"
            f"方向与 06 号 OLS 一致 {int(res.sign_agrees_with_06.sum())} 对"
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-rep", type=int, default=3)
    ap.add_argument("--n-nc-outcomes", type=int, default=200)
    a = ap.parse_args()
    main(a.n_rep, a.n_nc_outcomes)
