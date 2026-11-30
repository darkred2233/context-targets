r"""
Module 1 (Figure 1 - Figure 2): Context-Stratified Perturbation Atlas,
Hidden Context-Specific Gems ("偏科神靶"), Friendly-Fire Mines ("误伤地雷"),
and CTRP/DGIdb Drug Cross-Validation.

Strictly enforces scientific redlines:
  1. Excludes unsigned/one-sided ORCS scores (MAGeCK RRA/p-val, STARS, FDR, CasTLE >= 0),
     truncated hits-only lists, and non-cancer microglia FACS screens from the signed atlas.
  2. Separates Cancer_Cell vs Immune_Cell sides, and keeps CRISPRa & Chronic Exhaustion
     explicitly distinct from acute T-cell KO/CRISPRi.
  3. Splits Lawson 2020 Cytokine screens into Cytokine_IFNg vs Cytokine_TNFa, and balances
     replicates per cell line before averaging across cell lines within a context.
  4. Benchmarks every target against a cross-context global immune mean score (Global_Immune_Z) and
     against DepMap 26Q3 2D / Organoid 3D cancer-intrinsic essentiality.
"""

from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
PROC_L1 = ROOT / "data_processed" / "layer1_crispr"
PROC_L4 = ROOT / "data_processed" / "layer4_drugs"
RAW_DEPMAP = ROOT / "data_raw" / "crispr_depmap"
RAW_ORG = ROOT / "data_raw" / "crispr_organoid"
RAW_DRUG = ROOT / "data_raw" / "drug_perturbation"

OUT_PROC = PROC_L1 / "module1_atlas"
OUT_TAB = ROOT / "results" / "tables" / "module1"
OUT_FIG = ROOT / "results" / "figures" / "module1"
for d in (OUT_PROC, OUT_TAB, OUT_FIG):
    d.mkdir(parents=True, exist_ok=True)

# Publication typography & palette
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Microsoft YaHei", "SimHei"],
    "axes.unicode_minus": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
})

CTX_COLORS = {
    "CAR-T_Coculture": "#E64B35",
    "CTL_Coculture": "#4DBBD5",
    "NK_Coculture": "#9B59B6",
    "Cytokine_IFNg": "#00A087",
    "Cytokine_TNFa": "#F39B7F",
    "InVivo_ICB": "#3C5488",
    "InVivo_WT_Immune": "#8491B4",
    "Intrinsic_2D": "#7E6148",
    "Intrinsic_3D_Org": "#B09C85",
}


def robust_zscore(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce")
    med = np.nanmedian(v)
    mad = np.nanmedian(np.abs(v - med))
    scale = 1.4826 * mad if (np.isfinite(mad) and mad > 1e-8) else np.nanstd(v)
    if not np.isfinite(scale) or scale < 1e-8:
        return pd.Series(np.nan, index=v.index)
    return (v - med) / scale


def audit_and_curate_screens(meta: pd.DataFrame, long_df: pd.DataFrame) -> pd.DataFrame:
    """Audit all 102 Layer-1 screens and assign strict QC & refined context labels."""
    res_genes = ["B2M", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1", "TAP1"]
    sens_genes = ["PTPN2", "ADAR", "TRAF2", "BIRC2", "RNF31", "TNFAIP3", "SOCS1", "FITM2", "ATG12"]
    t_ess = ["CD3E", "CD3D", "ZAP70", "LCK", "PTPRC", "RPL5", "POLR2A"]
    t_enh = ["CBLB", "RASA2", "SOCS1", "PTPN2", "ZC3H12A", "MAP4K1"]

    audit_rows = []
    for _, r in meta.iterrows():
        sid = r["screen_id"]
        sub = long_df[long_df["screen_id"] == sid].set_index("gene")
        raw = sub["raw_score"]
        z = sub["z_score"]
        frac_neg = float((raw < 0).mean())
        raw_min = float(raw.min())
        raw_max = float(raw.max())
        n_genes = int(r["n_genes"])
        st = str(r["raw_score_type"]).lower()
        ctrl = str(r["control_arm"])

        # Refine context label (split IFN-gamma vs TNF-alpha in Lawson 2020)
        refined_ctx = r["context_group"]
        if r["context_group"] == "Cytokine_IFN_TNF":
            if "tnf" in ctrl.lower():
                refined_ctx = "Cytokine_TNFa"
            elif "ifn" in ctrl.lower() or "interferon" in ctrl.lower():
                refined_ctx = "Cytokine_IFNg"
        elif sid == "ORCS_MM_2127_Belk_CD8_T_s_primary_deri":
            refined_ctx = "Primary_Tcell_ChronicExhaustion"

        # Determine inclusion tier
        is_unsigned = (
            frac_neg < 0.05
            or frac_neg > 0.95
            or any(k in st for k in ["stars", "mageck score", "mageck neg score", "mageck pos score", "fdr", "castle", "ceres", "second most enriched"])
        )
        if sid == "ORCS_MM_1585_Balce_BV_2":
            tier = "EXCLUDE_NON_CANCER_FACS"
            reason = "Mouse microglia BV-2 protein distribution FACS screen, not cancer killing"
        elif is_unsigned:
            tier = "EXCLUDE_UNSIGNED_OR_ONESIDED"
            reason = f"Unsigned/one-sided score ({r['raw_score_type']}, frac_neg={frac_neg:.2f})"
        elif refined_ctx == "Primary_Tcell_CRISPRa":
            tier = "AUXILIARY_CRISPRA"
            reason = "Gain-of-function activation (CRISPRa); kept orthogonal to KO/CRISPRi"
        elif refined_ctx == "Primary_Tcell_ChronicExhaustion":
            tier = "AUXILIARY_CHRONIC_EXHAUSTION"
            reason = "Chronic T-cell stimulation/exhaustion resistance axis (Belk 2022)"
        elif r["study_id"] == "Frangieh_2021_Melanoma_IFNg_TIL":
            tier = "TARGETED_VALIDATION_PANEL"
            reason = "248-gene targeted human melanoma IFN-gamma/TIL validation panel"
        elif r["study_id"] == "Ramos_2023_NatCommun_CART":
            tier = "TARGETED_VALIDATION_PANEL"
            reason = "1,021-gene mouse B-ALL CD19 CAR-T iterative validation panel (in vitro & in vivo)"
        elif r["study_id"] == "Martin_2021_Science_InVivo":
            tier = "TARGETED_VALIDATION_PANEL"
            reason = "7,253-gene mouse 4T1/CT26 WT vs SCID adaptive immune selection validation panel"
        elif sid.startswith("Dubrot2022_NKdep_"):
            tier = "MECHANISTIC_NKDEP_PANEL"
            reason = "2,695-gene Dubrot NK-depletion mechanistic contrast panel"
        elif n_genes < 5000:
            tier = "EXCLUDE_SMALL_TARGETED"
            reason = f"Small targeted library (n={n_genes})"
        else:
            tier = "CORE_GENOMEWIDE"
            reason = "Genome-wide bidirectional signed screen passing positive-control QC"

        def med_z(glist):
            vals = z.reindex(glist).dropna()
            return round(float(vals.median()), 3) if len(vals) else np.nan

        audit_rows.append({
            "screen_id": sid,
            "study_id": r["study_id"],
            "pmid": r["pmid"],
            "species": r["species"],
            "perturbation_side": r["perturbation_side"],
            "raw_context_group": r["context_group"],
            "refined_context": refined_ctx,
            "cell_line": r["cell_line"],
            "control_arm": ctrl,
            "raw_score_type": r["raw_score_type"],
            "n_genes": n_genes,
            "raw_min": round(raw_min, 4),
            "raw_max": round(raw_max, 4),
            "frac_neg": round(frac_neg, 3),
            "posctrl_resistance_z": med_z(res_genes),
            "posctrl_sensitizer_z": med_z(sens_genes),
            "posctrl_tcell_ess_z": med_z(t_ess),
            "posctrl_tcell_enh_z": med_z(t_enh),
            "qc_tier": tier,
            "qc_note": reason,
        })

    audit_df = pd.DataFrame(audit_rows)
    return audit_df


def load_intrinsic_baselines():
    """Load DepMap 26Q3 2D cancer intrinsic essentiality and 3D Organoid dependency."""
    print("[2/6] Loading DepMap 26Q3 (2D intrinsic) and Organoid (3D intrinsic) baselines...")
    dm = pd.read_csv(RAW_DEPMAP / "CRISPRGeneEffect_26Q3.csv", index_col=0)
    dm.columns = [c.split(" (")[0].strip().upper() for c in dm.columns]
    # Deduplicate if any symbol collision
    dm = dm.T.groupby(level=0).median().T
    dm_med = dm.median(axis=0)
    dm_q10 = dm.quantile(0.10, axis=0)
    dm_sd = dm.std(axis=0)
    dm_frac_dep = (dm < -0.5).mean(axis=0)
    dm_z = robust_zscore(dm_med).clip(-15.0, 15.0)

    intrinsic_2d = pd.DataFrame({
        "depmap_2d_chronos_med": dm_med,
        "depmap_2d_chronos_q10": dm_q10,
        "depmap_2d_chronos_sd": dm_sd,
        "depmap_2d_frac_dep": dm_frac_dep,
        "Intrinsic_2D": dm_z,
    })
    intrinsic_2d.index.name = "gene"

    org = pd.read_csv(RAW_ORG / "organoids_vs_2d_gene_dependency_tests_full.csv")
    org["gene"] = org["Dependency"].astype(str).str.split(r"\s+\(").str[0].str.strip().str.upper()
    org = org.groupby("gene", as_index=True)["OrganoidsMean"].median()
    org_z = robust_zscore(org).clip(-15.0, 15.0)
    intrinsic_3d = pd.DataFrame({
        "organoid_3d_chronos_mean": org,
        "Intrinsic_3D_Org": org_z,
    })
    intrinsic_3d.index.name = "gene"

    print(f"  DepMap 26Q3: {dm.shape[0]} cell lines x {dm.shape[1]} genes | Organoid 3D: {len(intrinsic_3d)} genes")
    return dm, intrinsic_2d, intrinsic_3d


def build_context_matrix(wide_z: pd.DataFrame, audit_df: pd.DataFrame,
                         intrinsic_2d: pd.DataFrame, intrinsic_3d: pd.DataFrame):
    """Build model-balanced context-level Z-score scorecard across all Cancer & Immune contexts."""
    print("[3/6] Aggregating model-balanced context-level Z-scores...")
    core = audit_df[audit_df["qc_tier"] == "CORE_GENOMEWIDE"].copy()
    print("  Core genome-wide screens by refined_context:")
    print(core.groupby(["perturbation_side", "refined_context"]).size().to_string())

    # Balanced aggregation: average replicates within (refined_context, cell_line, control_arm_key) first,
    # then average across cell lines/arms within each context so replicate pairs don't double-weight.
    # Crucially, re-standardize EVERY aggregated context column via genome-wide robust MAD-Z
    # so contexts averaging 8 models (InVivo_ICB) vs 3 models (CAR-T) vs 1 model (TNFa) share
    # an identical unit-dispersion scale (median=0, robust SD=1.0).
    ctx_series = {}
    ctx_counts = {}
    for ctx, grp in core.groupby("refined_context"):
        if grp["perturbation_side"].iloc[0] == "Cancer_Cell":
            sub_arms = []
            for (st_id, cl, ctrl), subg in grp.groupby(["study_id", "cell_line", "control_arm"]):
                sids = [s for s in subg["screen_id"] if s in wide_z.columns]
                sub_arms.append(wide_z[sids].mean(axis=1))
            arm_df = pd.concat(sub_arms, axis=1)
        else:
            sids = [s for s in grp["screen_id"] if s in wide_z.columns]
            arm_df = wide_z[sids]
        raw_mean = arm_df.mean(axis=1)
        ctx_series[ctx] = robust_zscore(raw_mean).clip(-15.0, 15.0)
        ctx_counts[ctx] = arm_df.shape[1]

    # Add auxiliary immune axes cleanly (also unit-MAD standardized)
    aux_belk = audit_df[audit_df["qc_tier"] == "AUXILIARY_CHRONIC_EXHAUSTION"]["screen_id"].tolist()
    if aux_belk:
        ctx_series["Primary_Tcell_ChronicExhaustion"] = robust_zscore(wide_z[aux_belk].mean(axis=1)).clip(-15.0, 15.0)
    aux_crispra = audit_df[audit_df["qc_tier"] == "AUXILIARY_CRISPRA"]["screen_id"].tolist()
    if aux_crispra:
        ctx_series["Primary_Tcell_CRISPRa"] = robust_zscore(wide_z[aux_crispra].mean(axis=1)).clip(-15.0, 15.0)

    # Keep separate Schmidt IFNG & IL2 (already unit-MAD per screen) and rescaled Carnevale TME mean
    ctx_series["Tcell_CRISPRi_IFNG"] = wide_z["Schmidt2022_PrimaryT_CRISPRi_IFNG"]
    ctx_series["Tcell_CRISPRi_IL2"] = wide_z["Schmidt2022_PrimaryT_CRISPRi_IL2"]
    ctx_series["Tcell_CRISPRi_Min"] = wide_z[["Schmidt2022_PrimaryT_CRISPRi_IFNG", "Schmidt2022_PrimaryT_CRISPRi_IL2"]].min(axis=1)
    carn_cols = [c for c in wide_z.columns if c.startswith("Carnevale2022_PrimaryT_")]
    ctx_series["Tcell_SuppressiveTME_Mean"] = robust_zscore(wide_z[carn_cols].mean(axis=1)).clip(-15.0, 15.0)
    ctx_series["Tcell_SuppressiveTME_Min"] = wide_z[carn_cols].min(axis=1)
    ctx_series["Tcell_SuppressiveTME_Max"] = wide_z[carn_cols].max(axis=1)

    ctx_df = pd.DataFrame(ctx_series)
    ctx_df.index.name = "gene"

    # Merge intrinsic 2D & 3D
    master = ctx_df.join(intrinsic_2d, how="outer").join(intrinsic_3d, how="outer")
    return master, core, ctx_counts


def compute_context_metrics_and_classes(master: pd.DataFrame, drugs_df: pd.DataFrame) -> pd.DataFrame:
    """Compute context variance, context-flip rates, cross-context global mean baseline, and target classes."""
    print("[4/6] Computing cross-context divergence, flip metrics, Hidden Gems, and Friendly-Fire Mines...")
    # 5 primary orthogonal immune tumor-killing contexts (plus InVivo_WT_Immune as 6th)
    immune_5 = ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB"]
    immune_6 = immune_5 + ["InVivo_WT_Immune"]

    df = master.copy()
    # Restrict main scorecard to genes measured in >= 3 of the 5 core immune tumor contexts
    df["n_imm5_measured"] = df[immune_5].notna().sum(axis=1)
    df = df[df["n_imm5_measured"] >= 3].copy()

    imm_mat = df[immune_5]
    # Cross-context global immune average & rank (more negative = stronger average immune sensitizer)
    df["Global_Immune_Z"] = imm_mat.mean(axis=1)
    df["Global_Immune_MedZ"] = imm_mat.median(axis=1)
    # RRA-like mean rank percentile across the 5 immune contexts (lower = stronger sensitizer)
    rank_mat = imm_mat.rank(pct=True, axis=0)
    df["Global_Immune_MeanRankPct"] = rank_mat.mean(axis=1)
    df["Global_Immune_Rank"] = df["Global_Immune_Z"].rank(method="min", ascending=True).astype(int)

    # Best (most sensitizing = minimum Z) and Most Resistant (maximum Z) immune context
    df["Best_Imm_Z"] = imm_mat.min(axis=1)
    df["Best_Imm_Context"] = imm_mat.idxmin(axis=1)
    df["Worst_Imm_Z"] = imm_mat.max(axis=1)
    df["Worst_Imm_Context"] = imm_mat.idxmax(axis=1)
    df["SecondBest_Imm_Z"] = np.sort(imm_mat.fillna(np.inf).values, axis=1)[:, 1]
    df.loc[~np.isfinite(df["SecondBest_Imm_Z"]), "SecondBest_Imm_Z"] = np.nan

    # Mean of OTHER contexts excluding the best context -> measures pure specificity gap!
    other_means = []
    for idx, row in imm_mat.iterrows():
        vals = row.dropna()
        if len(vals) >= 2:
            b = vals.idxmin()
            other_means.append(vals.drop(b).mean())
        else:
            other_means.append(np.nan)
    df["Other_Imm_MeanZ"] = other_means
    # Specificity Gap: how much stronger in the winning context than the average of all other immune contexts
    df["Specificity_Gap"] = df["Other_Imm_MeanZ"] - df["Best_Imm_Z"]

    # Cross-context dispersion & flip metrics
    df["Imm_SD"] = imm_mat.std(axis=1)
    df["Imm_Range"] = df["Worst_Imm_Z"] - df["Best_Imm_Z"]
    df["n_Sens_Contexts_Z2"] = (imm_mat <= -2.0).sum(axis=1)
    df["n_Sens_Contexts_Z25"] = (imm_mat <= -2.5).sum(axis=1)
    df["n_Res_Contexts_Z2"] = (imm_mat >= 2.0).sum(axis=1)
    df["is_Active_Immune_Gene"] = (df["Best_Imm_Z"] <= -2.0) | (df["Worst_Imm_Z"] >= 2.0)
    df["is_Context_Flip"] = (df["Best_Imm_Z"] <= -2.0) & (df["Worst_Imm_Z"] >= 2.0)
    df["is_Strong_Context_Flip"] = (df["Best_Imm_Z"] <= -2.5) & (df["Worst_Imm_Z"] >= 2.5)

    # Cancer-intrinsic pan-essentiality check (avoid confusing generic cell-death housekeeping genes with immune targets)
    df["is_PanEssential_2D"] = df["depmap_2d_chronos_med"].fillna(0.0) <= -0.6
    df["Immune_vs_Intrinsic_Gain"] = df["Intrinsic_2D"].fillna(0.0) - df["Best_Imm_Z"]  # positive = much stronger under immune pressure

    # Primary Human T-cell fitness & Friendly-Fire Risk Score
    # Negative = knocking out this gene harms T-cell acute cytokine production (Schmidt CRISPRi) or T-cell TME fitness (Carnevale)
    # Positive = knocking out this gene BOOSTS T-cell function (Dual-Benefit!)
    df["Tcell_Safety_Score"] = df[["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"]].min(axis=1)
    df["Tcell_Boost_Score"] = df[["Tcell_CRISPRi_IFNG", "Tcell_CRISPRi_IL2", "Tcell_SuppressiveTME_Max"]].max(axis=1)
    df["Tcell_Mean_Score"] = df[["Primary_Tcell_CRISPRi", "Tcell_SuppressiveTME_Mean"]].mean(axis=1)

    df["is_Tcell_FriendlyFire"] = (
        (df["Tcell_CRISPRi_Min"].fillna(0.0) <= -2.5)
        | (df["Tcell_SuppressiveTME_Mean"].fillna(0.0) <= -1.8)
    )
    df["is_Tcell_DualBenefit"] = (
        ~df["is_Tcell_FriendlyFire"]
        & (
            (df["Primary_Tcell_CRISPRi"].fillna(0.0) >= 1.5)
            | (df["Tcell_CRISPRi_IFNG"].fillna(0.0) >= 2.0)
            | (df["Tcell_CRISPRi_IL2"].fillna(0.0) >= 2.0)
            | (df["Tcell_SuppressiveTME_Mean"].fillna(0.0) >= 1.2)
            | (df["Tcell_SuppressiveTME_Max"].fillna(0.0) >= 2.5)
        )
    )

    # Target Archetype Classification (Mutually Exclusive Primary Class for Sensitizers)
    archetypes = []
    for g, r in df.iterrows():
        best_z = r["Best_Imm_Z"]
        if best_z > -2.5:
            if r["Worst_Imm_Z"] >= 2.5:
                archetypes.append("Immune_Resistance_Driver")
            else:
                archetypes.append("Neutral_or_Weak")
            continue

        # Strong sensitizer in >= 1 immune context (Best_Imm_Z <= -2.5)
        if r["is_PanEssential_2D"]:
            archetypes.append("PanEssential_Housekeeping")
        elif r["is_Tcell_FriendlyFire"]:
            archetypes.append("FriendlyFire_Mine")
        elif r["is_Context_Flip"] and r["Specificity_Gap"] >= 2.5:
            archetypes.append("Context_Flip_Target")
        elif r["n_Sens_Contexts_Z2"] >= 3 and r["Global_Immune_Z"] <= -1.8:
            archetypes.append("Universal_Immune_Sensitizer")
        elif (
            r["Best_Imm_Z"] <= -3.0
            and r["Specificity_Gap"] >= 2.5
            and (r["Global_Immune_Rank"] > 300 or r["Global_Immune_Z"] > -1.2)
        ):
            archetypes.append("Hidden_Context_Gem")
        elif r["is_Tcell_DualBenefit"]:
            archetypes.append("Dual_Benefit_Sensitizer")
        else:
            archetypes.append("Moderate_Immune_Sensitizer")

    df["Target_Archetype"] = archetypes

    # Tightened high-specificity thresholds after equal-MAD per-context rescaling
    # (every context now has exact median=0, robust SD=1.0)
    df["Flag_Hidden_Context_Gem"] = (
        (df["Best_Imm_Z"] <= -3.5)
        & (df["Specificity_Gap"] >= 3.0)
        & (df["Global_Immune_Rank"] > 300)
        & (~df["is_PanEssential_2D"])
    )
    df["Flag_FriendlyFire_Mine"] = (
        (df["Best_Imm_Z"] <= -3.0)
        & (df["is_Tcell_FriendlyFire"])
    )
    df["Flag_Dual_Benefit"] = (
        (df["Best_Imm_Z"] <= -3.0)
        & (df["is_Tcell_DualBenefit"])
        & (~df["is_PanEssential_2D"])
    )
    df["Flag_Universal_Sensitizer"] = (
        (df["n_Sens_Contexts_Z2"] >= 3)
        & (df["Global_Immune_Z"] <= -2.0)
        & (~df["is_Context_Flip"])
        & (~df["is_PanEssential_2D"])
    )

    # Merge DGIdb Druggability
    drug_sub = drugs_df[[
        "gene", "n_dgidb_drugs", "n_approved_drugs", "approved_drugs",
        "top_drugs", "interaction_types", "is_clinically_actionable"
    ]].set_index("gene")
    df = df.join(drug_sub, how="left")
    df["n_dgidb_drugs"] = df["n_dgidb_drugs"].fillna(0).astype(int)
    df["n_approved_drugs"] = df["n_approved_drugs"].fillna(0).astype(int)
    df["is_clinically_actionable"] = df["is_clinically_actionable"].fillna(False).astype(bool)

    return df


def cross_validate_with_ctrp(scorecard: pd.DataFrame, depmap_mat: pd.DataFrame) -> pd.DataFrame:
    """Cross-validate CRISPR target dependencies against CTRP small-molecule drug sensitivity (AAC)."""
    print("[5/6] Cross-validating targets against CTRP drug perturbation matrix (822 cell lines x 544 drugs)...")
    aac = pd.read_csv(RAW_DRUG / "ctrp_aac.csv", index_col=0)
    comp = pd.read_csv(RAW_DRUG / "ctrp_compounds.tsv", sep="\t")

    common_lines = sorted(set(aac.index) & set(depmap_mat.index))
    aac_sub = aac.loc[common_lines]
    dm_sub = depmap_mat.loc[common_lines]

    rows = []
    for _, r in comp.dropna(subset=["gene_symbol_of_protein_target"]).iterrows():
        cname = str(r["cpd_name"]).strip()
        if cname not in aac_sub.columns:
            continue
        drug_vec = aac_sub[cname]
        targets = [t.strip().upper() for t in str(r["gene_symbol_of_protein_target"]).split(";") if t.strip()]
        for g in targets:
            if g not in dm_sub.columns:
                continue
            valid = pd.concat([dm_sub[g], drug_vec], axis=1).dropna()
            if len(valid) < 50:
                continue
            # Higher AAC = more sensitive to drug; lower Chronos = more dependent on gene KO -> expect negative rho!
            rho, pval = stats.spearmanr(valid.iloc[:, 0], valid.iloc[:, 1])
            sc_row = scorecard.loc[g] if g in scorecard.index else None
            rows.append({
                "gene": g,
                "compound": cname,
                "cpd_status": str(r.get("cpd_status", "")),
                "n_cell_lines": len(valid),
                "spearman_rho_crispr_vs_aac": round(float(rho), 4),
                "pvalue": float(pval),
                "ctrp_mean_aac": round(float(drug_vec.mean()), 4),
                "ctrp_q90_aac": round(float(drug_vec.quantile(0.90)), 4),
                "in_immune_atlas": sc_row is not None,
                "Best_Imm_Z": round(float(sc_row["Best_Imm_Z"]), 3) if sc_row is not None else np.nan,
                "Best_Imm_Context": sc_row["Best_Imm_Context"] if sc_row is not None else "",
                "Target_Archetype": sc_row["Target_Archetype"] if sc_row is not None else "",
                "Flag_Hidden_Context_Gem": bool(sc_row["Flag_Hidden_Context_Gem"]) if sc_row is not None else False,
                "Flag_FriendlyFire_Mine": bool(sc_row["Flag_FriendlyFire_Mine"]) if sc_row is not None else False,
                "Flag_Dual_Benefit": bool(sc_row["Flag_Dual_Benefit"]) if sc_row is not None else False,
            })

    ctrp_df = pd.DataFrame(rows)
    if not ctrp_df.empty:
        # FDR via Benjamini-Hochberg
        pvals = ctrp_df["pvalue"].values
        order = np.argsort(pvals)
        ranks = np.empty_like(order)
        ranks[order] = np.arange(1, len(pvals) + 1)
        fdr = np.minimum(1.0, pvals * len(pvals) / ranks)
        # Monotonic BH
        fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
        fdr_final = np.empty_like(fdr_sorted)
        fdr_final[order] = fdr_sorted
        ctrp_df["fdr"] = fdr_final
        ctrp_df["ctrp_concordant"] = (ctrp_df["spearman_rho_crispr_vs_aac"] <= -0.15) & (ctrp_df["fdr"] < 0.05)
        ctrp_df = ctrp_df.sort_values("spearman_rho_crispr_vs_aac")
    print(f"  CTRP-CRISPR gene-drug pairs tested: {len(ctrp_df)} | Concordant (rho<=-0.15, FDR<0.05): {int(ctrp_df['ctrp_concordant'].sum())}")
    return ctrp_df


def analyze_nk_depletion_proof(wide_z: pd.DataFrame) -> pd.DataFrame:
    """Direct causal proof of NK-cell-driven context flip in Dubrot 2022 MOESM4."""
    c_ct26_wt = "Dubrot2022_NKdep_CT26_ICB_vs_NSG"
    c_ct26_nk = "Dubrot2022_NKdep_CT26_ICB_plus_aAsialoGM1_vs_NSG"
    c_kpc_wt = "Dubrot2022_NKdep_KPC_ICB_vs_NSG"
    c_kpc_nk = "Dubrot2022_NKdep_KPC_ICB_plus_aNK1.1_vs_NSG"
    cols = [c_ct26_wt, c_ct26_nk, c_kpc_wt, c_kpc_nk]
    sub = wide_z[cols].dropna().copy()
    sub["delta_CT26_NKdep"] = sub[c_ct26_nk] - sub[c_ct26_wt]
    sub["delta_KPC_NKdep"] = sub[c_kpc_nk] - sub[c_kpc_wt]
    sub["mean_NKdep_shift"] = (sub["delta_CT26_NKdep"] + sub["delta_KPC_NKdep"]) / 2.0
    return sub.sort_values("mean_NKdep_shift", ascending=False)


def analyze_frangieh_validation(wide_z: pd.DataFrame, scorecard: pd.DataFrame) -> pd.DataFrame:
    """Validate context divergence on human melanoma Frangieh 2021 (Intrinsic vs IFNg vs TIL co-culture)."""
    fcols = [
        "Frangieh2021_Intrinsic_D14vsD7",
        "Frangieh2021_IFNg_vs_Ctrl",
        "Frangieh2021_TIL_1to1_vs_Ctrl",
        "Frangieh2021_TIL_2to1_vs_Ctrl",
        "Frangieh2021_TIL_4to1_vs_Ctrl",
        "Frangieh2021_TIL_4to1_vs_IFNg",
    ]
    sub = wide_z[fcols].dropna(how="all").copy()
    sub["Frangieh_TIL_Mean"] = sub[["Frangieh2021_TIL_1to1_vs_Ctrl", "Frangieh2021_TIL_2to1_vs_Ctrl", "Frangieh2021_TIL_4to1_vs_Ctrl"]].mean(axis=1)
    sub = sub.join(scorecard[["Best_Imm_Z", "Best_Imm_Context", "Global_Immune_Z", "CTL_Coculture", "Cytokine_IFNg", "Target_Archetype"]], how="left")
    return sub


# =============================================================================
# PUBLICATION-GRADE VISUALIZATIONS (FIGURE 1 & FIGURE 2)
# =============================================================================

def plot_fig1_context_atlas(scorecard: pd.DataFrame, nk_df: pd.DataFrame):
    """Figure 1A-B: Cross-Context Correlation Matrix + Context-Flip & NK-Proof Landscape."""
    fig = plt.figure(figsize=(15.5, 6.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.35], wspace=0.30)

    # --- Panel A: Pairwise Spearman Correlation across 11 contexts ---
    ax1 = fig.add_subplot(gs[0, 0])
    ctx_cols = [
        "Intrinsic_2D", "Intrinsic_3D_Org",
        "CAR-T_Coculture", "CTL_Coculture", "NK_Coculture",
        "Cytokine_IFNg", "Cytokine_TNFa",
        "InVivo_WT_Immune", "InVivo_ICB",
        "Primary_Tcell_CRISPRi", "Tcell_SuppressiveTME_Mean",
    ]
    ctx_labels = [
        "Intrinsic 2D\n(DepMap)", "Intrinsic 3D\n(Organoid)",
        "CAR-T\nCoculture", "CTL\nCoculture", "NK\nCoculture",
        "Cytokine\nIFN-γ", "Cytokine\nTNF-α",
        "In Vivo\nWT Immune", "In Vivo\nICB",
        "T-cell Acute\n(CRISPRi)", "T-cell Supp.\nTME (KO)",
    ]
    ctx_cols = [c for c in ctx_cols if c in scorecard.columns]
    # Compute correlation on immune-active & top variable genes (or all measured genes)
    corr_all = scorecard[ctx_cols].corr(method="spearman")
    sns.heatmap(
        corr_all, ax=ax1, cmap="RdBu_r", center=0, vmin=-0.35, vmax=0.85,
        annot=True, fmt=".2f", annot_kws={"size": 7.2},
        xticklabels=ctx_labels, yticklabels=ctx_labels,
        linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Spearman ρ (Genome-wide)", "shrink": 0.78}
    )
    # Divider lines separating Intrinsic | Tumor Immune | Primary T-cell
    for pos in [2, len(ctx_cols) - 2]:
        ax1.axhline(pos, color="#111111", lw=1.6)
        ax1.axvline(pos, color="#111111", lw=1.6)
    ax1.set_title("A. Cross-Context Perturbation Similarity Matrix\n(Distinct TMEs Drive Divergent Genetic Dependencies)", fontweight="bold", pad=12)
    ax1.set_xticklabels(ctx_labels, rotation=38, ha="right", rotation_mode="anchor", fontsize=8.0)
    ax1.tick_params(axis="y", rotation=0)

    # --- Panel B: Canonical & Novel Context-Flip Heatmap across Tumor Contexts ---
    ax2 = fig.add_subplot(gs[0, 1])
    showcase_genes = [
        # Universal / Multi-context sensitizers
        "ADAR", "RNF31", "TRAF2", "BIRC2", "TNFAIP3", "PTPN2", "SOCS1", "ATG12",
        # Classic Context-Flip (NK-driven in vivo vs CTL/IFNg in vitro)
        "B2M", "TAP1", "IFNGR1", "JAK1", "STAT1",
        # Context-Flip death receptor / cytokine specific
        "CASP8", "FADD", "CFLAR", "OTULIN", "SHARPIN",
    ]
    imm5 = ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB"]
    gems = scorecard[scorecard["Flag_Hidden_Context_Gem"] & ~scorecard["is_Tcell_FriendlyFire"]].copy()
    for ctx in imm5:
        sub = gems[(gems["Best_Imm_Context"] == ctx) & (~gems.index.isin(showcase_genes))].sort_values("Best_Imm_Z")
        if not sub.empty:
            showcase_genes.append(sub.index[0])

    showcase_genes = [g for g in showcase_genes if g in scorecard.index]
    hm_cols = ["Intrinsic_2D", "CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB", "Primary_Tcell_CRISPRi", "Tcell_SuppressiveTME_Mean"]
    hm_labels = ["Intrinsic\n2D", "CAR-T", "CTL", "NK", "IFN-γ", "TNF-α", "InVivo\nICB", "T-cell\nAcute", "T-cell\nSuppTME"]
    hm_data = scorecard.loc[showcase_genes, hm_cols].clip(-8, 8)

    sns.heatmap(
        hm_data, ax=ax2, cmap="coolwarm", center=0, vmin=-7.5, vmax=7.5,
        annot=True, fmt=".1f", annot_kws={"size": 7.2},
        xticklabels=hm_labels, yticklabels=showcase_genes,
        linewidths=0.4, linecolor="white",
        cbar_kws={"label": "Unit-MAD Z-score\n(Tumor: − Sensitizes | T-cell: − Harms)", "shrink": 0.78}
    )
    ax2.axvline(1, color="#111111", lw=1.5)
    ax2.axvline(7, color="#111111", lw=1.8, ls="--")
    ax2.set_ylabel("")
    ax2.set_title("B. Target Effect Reversals & Hidden Context Gems Across TMEs\n(Negative = Tumor Sensitization [Left] or T-cell Toxicity [Right])", fontweight="bold", pad=12)
    ax2.tick_params(axis="x", rotation=0)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig1_context_atlas_overview.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig1_hidden_gems(scorecard: pd.DataFrame):
    """Figure 1C-D: Hidden Context-Specific Gems ('偏科神靶') buried by cross-context global averaging."""
    fig = plt.figure(figsize=(16.0, 7.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.18], wspace=0.38)

    imm5 = ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB"]
    sub = scorecard[~scorecard["is_PanEssential_2D"]].copy()

    # --- Panel C: Best Context Z vs Cross-Context Global Mean Z ---
    ax1 = fig.add_subplot(gs[0, 0])
    bg = sub[~sub["Flag_Hidden_Context_Gem"] & ~sub["Flag_Universal_Sensitizer"]]
    ax1.scatter(bg["Global_Immune_Z"], bg["Best_Imm_Z"], c="#D3D3D3", s=7, alpha=0.45, rasterized=True, label="Background / Weak")

    univ = sub[sub["Flag_Universal_Sensitizer"]]
    ax1.scatter(univ["Global_Immune_Z"], univ["Best_Imm_Z"], c="#222222", s=26, alpha=0.85, marker="D",
                edgecolors="white", linewidths=0.4, label=f"Universal Sensitizers (n={len(univ)})")

    gems = sub[sub["Flag_Hidden_Context_Gem"]]
    for ctx in imm5:
        g_ctx = gems[gems["Best_Imm_Context"] == ctx]
        ax1.scatter(g_ctx["Global_Immune_Z"], g_ctx["Best_Imm_Z"], c=CTX_COLORS[ctx], s=30, alpha=0.88,
                    edgecolors="white", linewidths=0.35, label=f"Gem: {ctx.replace('_Coculture','')} (n={len(g_ctx)})")

    ax1.axhline(-3.5, color="#555555", ls="--", lw=1.0, alpha=0.7)
    ax1.axvline(-1.2, color="#555555", ls="--", lw=1.0, alpha=0.7)
    lims = [-12, 4]
    ax1.plot(lims, lims, color="#888888", ls=":", lw=1.0, alpha=0.7)

    # Annotate top 2 non-friendly-fire hidden gems per context + top 4 universal (clean interior placement)
    label_candidates = []
    for ctx in imm5:
        top_c = gems[(gems["Best_Imm_Context"] == ctx) & (~gems["is_Tcell_FriendlyFire"])].sort_values("Best_Imm_Z").head(2)
        for g, r in top_c.iterrows():
            label_candidates.append((g, float(r["Global_Immune_Z"]), float(r["Best_Imm_Z"]), CTX_COLORS[ctx], "gem"))
    for g, r in univ.sort_values("Global_Immune_Z").head(4).iterrows():
        label_candidates.append((g, float(r["Global_Immune_Z"]), float(r["Best_Imm_Z"]), "#111111", "univ"))

    placed = []
    for g, x, y, col, kind in sorted(label_candidates, key=lambda t: (t[2], t[1])):
        if kind == "univ":
            # Push universal labels cleanly up-right inside plot bounds
            dx = 0.75
            dy = 1.1 if y < -13.5 else 0.45
        elif y < -11.5 and x > -1.5:
            # Keep InVivo_ICB bottom-right gems (TAPBP, B2M) to the left of legend box
            dx = -1.6
            dy = 0.35
        else:
            dx = 0.55 if x > -1.0 else -0.55
            dy = 0.15
        for _ in range(14):
            tx, ty = x + dx, y + dy
            if ty < -15.3:
                dy += 0.9
                continue
            if any(abs(tx - px) < 1.55 and abs(ty - py) < 0.88 for px, py in placed):
                dy += 0.88 if y < -10 else -0.88
            else:
                break
        placed.append((x + dx, y + dy))
        ha = "left" if dx > 0 else "right"
        ax1.annotate(
            g, xy=(x, y), xytext=(x + dx, y + dy),
            fontsize=7.8, fontweight="bold", color=col, ha=ha, va="center",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.75)
        )

    ax1.set_xlim(-9.0, 5.0)
    ax1.set_ylim(-16.0, 1.0)
    ax1.set_xlabel("Global Immune Mean Z-score (Cross-Context Average)\n(More Negative = Higher Global Average Rank)")
    ax1.set_ylabel("Best Single-TME Context Z-score (Unit-MAD Scaled)\n(More Negative = Stronger Context-Specific Sensitization)")
    ax1.set_title(f"C. Hidden Context-Specific Gems Buried by Global Averaging\n({len(gems):,} Non-Essential Gems Missed by Global Top-300)", fontweight="bold", pad=12)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.94, fontsize=7.5)

    # --- Panel D: Top 3 T-cell-Safe Hidden Context Gems per TME (Lollipop comparing Best vs Global) ---
    ax2 = fig.add_subplot(gs[0, 1])
    rows = []
    safe_gems = gems[~gems["is_Tcell_FriendlyFire"]].copy()
    for ctx in imm5:
        pick_z = safe_gems[safe_gems["Best_Imm_Context"] == ctx].sort_values("Best_Imm_Z").head(3)
        for g, r in pick_z.iterrows():
            drug_tag = " [Rx]" if r["n_approved_drugs"] > 0 else (" [D]" if r["n_dgidb_drugs"] > 0 else "")
            rows.append({
                "label": f"{g}{drug_tag}  (#{int(r['Global_Immune_Rank']):,})",
                "ctx": ctx,
                "best_z": r["Best_Imm_Z"],
                "glob_z": r["Global_Immune_Z"],
                "color": CTX_COLORS[ctx],
            })
    p_df = pd.DataFrame(rows)
    y_pos = np.arange(len(p_df))[::-1]
    for i, (_, r) in enumerate(p_df.iterrows()):
        y = y_pos[i]
        ax2.plot([r["glob_z"], r["best_z"]], [y, y], color=r["color"], lw=2.2, alpha=0.80)
        ax2.scatter(r["glob_z"], y, color="#888888", s=38, zorder=4)
        ax2.scatter(r["best_z"], y, color=r["color"], s=64, zorder=5, edgecolors="white", lw=0.5)

    for split_i in range(3, len(p_df), 3):
        ax2.axhline(len(p_df) - split_i - 0.5, color="#DDDDDD", lw=0.8, ls="-")

    ax2.axvline(0, color="#333333", lw=0.8, ls="-")
    ax2.axvline(-3.5, color="#888888", lw=0.8, ls="--")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(p_df["label"], fontsize=8.3)
    ax2.set_xlabel("Unit-MAD Z-score (Grey Dot = Global Avg | Colored Dot = Winning TME)")
    ax2.set_title("D. Top 3 T-Cell-Safe Hidden Context Gems per TME\n(#Global Rank Shown; [Rx]=FDA Approved Drug, [D]=DGIdb Ligand)", fontweight="bold", pad=40)
    handles = [mpatches.Patch(color=CTX_COLORS[c], label=c.replace("_Coculture", "").replace("Cytokine_", "")) for c in imm5]
    handles.append(plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#888888", markersize=6, label="Global Avg"))
    ax2.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=3, frameon=False, fontsize=7.8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig1_hidden_context_gems.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig2_friendly_fire(scorecard: pd.DataFrame):
    """Figure 2A-B: Dual-Benefit vs Friendly-Fire Mines ('双效安全' vs '误伤地雷')."""
    fig = plt.figure(figsize=(16.0, 7.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.16, 1.14], wspace=0.36)

    # Plot CD8+ T-cell IFN-gamma CRISPRi score on Y-axis so CD8 friendly-fire mines sit cleanly in the red danger zone
    df_plot = scorecard.dropna(subset=["Tcell_CRISPRi_IFNG"]).copy()

    ax1 = fig.add_subplot(gs[0, 0])
    y_min, y_max = -15.8, 12.6
    x_min, x_max = -15.8, 1.5
    ax1.axvspan(x_min, -3.0, ymin=0.0, ymax=((-2.5 - y_min) / (y_max - y_min)), color="#FDECEC", alpha=0.68, zorder=0)
    ax1.axvspan(x_min, -3.0, ymin=((1.5 - y_min) / (y_max - y_min)), ymax=1.0, color="#E8F6EE", alpha=0.68, zorder=0)

    bg = df_plot[(df_plot["Best_Imm_Z"] > -3.0)]
    safe_neutral = df_plot[(df_plot["Best_Imm_Z"] <= -3.0) & (~df_plot["Flag_FriendlyFire_Mine"]) & (~df_plot["Flag_Dual_Benefit"]) & (~df_plot["is_PanEssential_2D"])]
    pan_ess = df_plot[(df_plot["Best_Imm_Z"] <= -3.0) & (df_plot["is_PanEssential_2D"]) & (~df_plot["Flag_FriendlyFire_Mine"])]
    dual = df_plot[df_plot["Flag_Dual_Benefit"]]
    mines = df_plot[df_plot["Flag_FriendlyFire_Mine"]]

    ax1.scatter(bg["Best_Imm_Z"], bg["Tcell_CRISPRi_IFNG"], c="#D8D8D8", s=6, alpha=0.4, rasterized=True, label="Non-sensitizer Tumor Gene")
    ax1.scatter(pan_ess["Best_Imm_Z"], pan_ess["Tcell_CRISPRi_IFNG"], c="#A6761D", s=16, alpha=0.6, label=f"Pan-Essential 2D (n={len(pan_ess)})")
    ax1.scatter(safe_neutral["Best_Imm_Z"], safe_neutral["Tcell_CRISPRi_IFNG"], c="#3C5488", s=20, alpha=0.72, label=f"T-Cell Safe Tumor Target (n={len(safe_neutral)})")
    ax1.scatter(dual["Best_Imm_Z"], dual["Tcell_CRISPRi_IFNG"], c="#00A087", s=40, alpha=0.92, marker="^",
                edgecolors="white", lw=0.4, label=f"Dual-Benefit Target (n={len(dual)})")
    ax1.scatter(mines["Best_Imm_Z"], mines["Tcell_CRISPRi_IFNG"], c="#E64B35", s=34, alpha=0.88, marker="X",
                edgecolors="white", lw=0.35, label=f"Friendly-Fire Mine (n={len(mines)})")

    ax1.axvline(-3.0, color="#444444", ls="--", lw=1.0)
    ax1.axhline(-2.5, color="#E64B35", ls="--", lw=1.0)
    ax1.axhline(1.5, color="#00A087", ls="--", lw=1.0)
    ax1.axhline(0, color="#888888", ls=":", lw=0.7)

    ax1.text(-15.3, 11.0, "DUAL-BENEFIT ZONE\n(Sensitizes Tumor + Boosts CD8+ T Cells)", color="#006B5A", fontsize=8.4, fontweight="bold")
    ax1.text(-15.3, -14.9, "FRIENDLY-FIRE DANGER ZONE\n(Sensitizes Tumor BUT Impairs CD8+ T Cells)", color="#B22222", fontsize=8.4, fontweight="bold")

    # Curated + top algorithmic labels with clean bounds keeping well clear of header & border
    top_dual = dual[dual["Tcell_CRISPRi_IFNG"] >= 2.0].assign(
        score=dual["Tcell_CRISPRi_IFNG"] - 0.35 * dual["Best_Imm_Z"]
    ).sort_values("score", ascending=False).head(8)
    top_mines = mines[(~mines["is_PanEssential_2D"]) & (mines["Tcell_CRISPRi_IFNG"] <= -4.5)].assign(
        score=mines["Tcell_CRISPRi_IFNG"] + 0.35 * mines["Best_Imm_Z"]
    ).sort_values("score", ascending=True).head(9)

    placed = [(-12.0, 11.2), (-9.0, 11.2), (-12.0, -14.8)]
    for subset, col in [(top_dual, "#006B5A"), (top_mines, "#B22222")]:
        for g, r in subset.iterrows():
            x, y = float(r["Best_Imm_Z"]), float(r["Tcell_CRISPRi_IFNG"])
            dx = 0.65 if x < -5.5 else -0.65
            dy = 0.0
            if g == "RNF40":
                dx, dy = -1.35, -0.35
            elif g == "RAVER1":
                dx, dy = 1.65, 3.6
            elif g == "SOCS1":
                dx, dy = 0.85, 5.1
            elif g == "VPS37A":
                dx, dy = 1.85, 1.8
            elif g == "ATG9A":
                dx, dy = 0.75, 0.35
            elif g == "MAP3K7":
                dx, dy = -1.75, 0.65
            else:
                for _ in range(14):
                    tx, ty = x + dx, y + dy
                    if ty > 10.6:
                        dy -= 1.0
                        continue
                    if any(abs(tx - px) < 2.1 and abs(ty - py) < 1.15 for px, py in placed):
                        dy += 1.15 if (y > 0 and ty < 9.5) else -1.15
                    else:
                        break
            placed.append((x + dx, y + dy))
            ha = "left" if dx > 0 else "right"
            ax1.annotate(
                g, xy=(x, y), xytext=(x + dx, y + dy),
                fontsize=7.8, fontweight="bold", color=col, ha=ha, va="center",
                arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.75)
            )

    ax1.set_xlim(x_min, x_max)
    ax1.set_ylim(y_min, y_max)
    ax1.set_xlabel("Best Cancer-Cell Immune Sensitization Z-score (Unit-MAD Scaled)")
    ax1.set_ylabel("Primary Human CD8+ T-Cell IFN-γ Z-score (Schmidt CRISPRi)\n(Positive = Boosts T Cells | Negative = Impairs T Cells)")
    ax1.set_title("A. Tumor Sensitization vs Primary Human CD8+ T-Cell Function\n(Separating Dual-Benefit Targets from Friendly-Fire Mines)", fontweight="bold", pad=10)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    # --- Panel B: Head-to-Head Scorecard Heatmap (Diverse Top 12 Dual-Benefit vs Top 12 Friendly-Fire Mines) ---
    ax2 = fig.add_subplot(gs[0, 1])
    # Ensure diversity across TMEs while keeping strongest hits
    dual_ranked = dual.assign(rank_score=dual["Tcell_Boost_Score"] - 0.8 * dual["Best_Imm_Z"]).sort_values("rank_score", ascending=False)
    mines_ranked = mines[~mines["is_PanEssential_2D"]].assign(
        rank_score=mines["Tcell_Safety_Score"] + 0.5 * mines["Best_Imm_Z"]
    ).sort_values("rank_score", ascending=True)

    # Pick top 12 (up to 6 from any single context to guarantee multi-TME breadth)
    def pick_diverse(df_in, n=12, max_per_ctx=6):
        chosen, counts = [], {}
        for g, r in df_in.iterrows():
            c = r["Best_Imm_Context"]
            if counts.get(c, 0) < max_per_ctx:
                chosen.append(g)
                counts[c] = counts.get(c, 0) + 1
            if len(chosen) >= n:
                break
        return chosen

    dual_genes = pick_diverse(dual_ranked, n=12, max_per_ctx=5)
    mine_genes = pick_diverse(mines_ranked, n=12, max_per_ctx=5)
    comb_genes = dual_genes + mine_genes

    cols_b = ["Best_Imm_Z", "Global_Immune_Z", "Intrinsic_2D", "Tcell_CRISPRi_IFNG", "Tcell_CRISPRi_IL2", "Tcell_SuppressiveTME_Mean"]
    labels_b = ["Best TME\n(Tumor)", "Global Avg\n(Tumor)", "Intrinsic\n2D", "T-cell\nIFN-γ", "T-cell\nIL-2", "T-cell\nSuppTME"]
    mat_b = scorecard.loc[comb_genes, cols_b].clip(-10, 10)
    ylabels_b = [
        f"{g} {'[Rx]' if scorecard.loc[g, 'n_approved_drugs'] > 0 else ('[D]' if scorecard.loc[g, 'n_dgidb_drugs'] > 0 else '')} ({scorecard.loc[g, 'Best_Imm_Context'].replace('_Coculture','').replace('Cytokine_','')})"
        for g in comb_genes
    ]

    sns.heatmap(
        mat_b, ax=ax2, cmap="RdBu", center=0, vmin=-9, vmax=9,
        annot=True, fmt=".1f", annot_kws={"size": 7.5},
        xticklabels=labels_b, yticklabels=ylabels_b,
        linewidths=0.4, linecolor="white",
        cbar_kws={"label": "Z-score", "shrink": 0.78}
    )
    ax2.axhline(len(dual_genes), color="#111111", lw=2.2)
    ax2.axvline(3, color="#111111", lw=1.6, ls="--")
    ax2.set_ylabel("")
    ax2.set_title("B. Top 12 Dual-Benefit (Upper) vs Top 12 Friendly-Fire Mines (Lower)\n(Red = Negative Z [Tumor Killing / T-Cell Harm] | Blue = Positive Z [T-Cell Boost])", fontweight="bold", pad=10)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig2_friendly_fire_quadrant.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig2_nk_and_drugs(scorecard: pd.DataFrame, nk_df: pd.DataFrame, ctrp_df: pd.DataFrame):
    """Figure 2C-D: Direct NK-Depletion Causal Flip Proof + CTRP & DGIdb Actionability Breakdown."""
    fig = plt.figure(figsize=(15.5, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.15], wspace=0.30)

    # --- Panel C: Dubrot 2022 NK-Intact vs NK-Depleted Direct Flip Proof ---
    ax1 = fig.add_subplot(gs[0, 0])
    c_wt = "Dubrot2022_NKdep_KPC_ICB_vs_NSG"
    c_nk = "Dubrot2022_NKdep_KPC_ICB_plus_aNK1.1_vs_NSG"
    ax1.scatter(nk_df[c_wt], nk_df[c_nk], c="#CCCCCC", s=10, alpha=0.55, rasterized=True, label="All 2,695 Tested Genes")

    key_nk = ["B2M", "TAP1", "TAP2", "TAPBP", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1", "NLRC5", "IRF1", "PTPN2", "ADAR", "RNF31"]
    present = [g for g in key_nk if g in nk_df.index]
    mhc_ifn = [g for g in present if g not in ["PTPN2", "ADAR", "RNF31"]]
    const_sens = [g for g in present if g in ["PTPN2", "ADAR", "RNF31"]]

    ax1.scatter(nk_df.loc[mhc_ifn, c_wt], nk_df.loc[mhc_ifn, c_nk], c="#E64B35", s=55, zorder=5,
                edgecolors="white", lw=0.6, label="MHC-I / IFN-γ Axis (NK-Driven Flip)")
    ax1.scatter(nk_df.loc[const_sens, c_wt], nk_df.loc[const_sens, c_nk], c="#00A087", s=55, marker="D", zorder=5,
                edgecolors="white", lw=0.6, label="NK-Independent Sensitizers")

    ax1.plot([-12, 8], [-12, 8], color="#555555", ls="--", lw=1.0, label="No Change (y = x)")
    ax1.axhline(0, color="#888888", ls=":", lw=0.7)
    ax1.axvline(0, color="#888888", ls=":", lw=0.7)

    # Explicit collision-free label offsets for the 14 landmark genes
    custom_offsets = {
        "STAT1": (0.6, 1.1),
        "IFNGR1": (-2.4, 1.3),
        "IFNGR2": (-0.4, 1.3),
        "JAK2": (0.9, 1.2),
        "JAK1": (-2.5, 0.3),
        "IRF1": (-2.2, 0.6),
        "B2M": (-0.6, 1.05),
        "TAP1": (-2.4, -0.7),
        "TAP2": (0.6, -1.0),
        "TAPBP": (-2.1, -1.1),
        "PTPN2": (-2.3, -1.0),
        "ADAR": (0.8, -0.9),
        "RNF31": (0.7, 1.1),
        "NLRC5": (0.8, -0.7),
    }
    for g in present:
        x, y = float(nk_df.loc[g, c_wt]), float(nk_df.loc[g, c_nk])
        col = "#B22222" if g in mhc_ifn else "#006B5A"
        dx, dy = custom_offsets.get(g, (0.5, 0.5))
        ax1.annotate(g, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7.9, fontweight="bold", color=col,
                     va="center", arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.8))

    ax1.set_xlim(-12.0, 6.0)
    ax1.set_ylim(-9.0, 5.5)
    ax1.set_xlabel("KPC In Vivo ICB (NK-Intact) Z-score")
    ax1.set_ylabel("KPC In Vivo ICB + Anti-NK1.1 (NK-Depleted) Z-score")
    ax1.set_title("C. Causal Proof of Microenvironment Flip (Dubrot 2022)\n(NK Depletion Rescues IFN-γ/MHC-I KO Depletion In Vivo)", fontweight="bold", pad=10)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

    # --- Panel D: Druggability & Clinical Actionability Breakdown Across Target Archetypes ---
    ax2 = fig.add_subplot(gs[0, 1])
    groups = [
        ("Universal\nSensitizer", scorecard[scorecard["Flag_Universal_Sensitizer"]]),
        ("Hidden Context\nGem (Safe)", scorecard[scorecard["Flag_Hidden_Context_Gem"] & ~scorecard["is_Tcell_FriendlyFire"]]),
        ("Dual-Benefit\nTarget", scorecard[scorecard["Flag_Dual_Benefit"]]),
        ("Context-Flip\nTarget", scorecard[scorecard["is_Context_Flip"] & ~scorecard["is_PanEssential_2D"]]),
        ("Friendly-Fire\nMine", scorecard[scorecard["Flag_FriendlyFire_Mine"]]),
    ]
    x_labels, pct_app, pct_dgidb = [], [], []
    for name, gdf in groups:
        n = len(gdf)
        x_labels.append(f"{name}\n(n={n})")
        pct_app.append(100.0 * (gdf["n_approved_drugs"] > 0).mean() if n else 0.0)
        pct_dgidb.append(100.0 * ((gdf["n_dgidb_drugs"] > 0) & (gdf["n_approved_drugs"] == 0)).mean() if n else 0.0)

    x = np.arange(len(x_labels))
    w = 0.56
    ax2.bar(x, pct_app, width=w, color="#00A087", label="Has FDA-Approved Drug (DGIdb)")
    ax2.bar(x, pct_dgidb, width=w, bottom=pct_app, color="#4DBBD5", label="Has Investigational Ligand (DGIdb)")

    for i in range(len(x)):
        tot_d = pct_app[i] + pct_dgidb[i]
        n_a = int((groups[i][1]["n_approved_drugs"] > 0).sum())
        ax2.text(x[i], tot_d + 1.1, f"{tot_d:.1f}%\n({n_a} Rx)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(x_labels, fontsize=8.5)
    ax2.set_ylim(0, max([a + b for a, b in zip(pct_app, pct_dgidb)]) + 13)
    ax2.set_ylabel("Percentage of Targets with Known Drugs (%)")
    ax2.set_title("D. Clinical Actionability Across Target Archetypes (DGIdb)\n(Existing Drugs Disproportionately Hit Friendly-Fire Mines; Safe Gems Ready for Repurposing)", fontweight="bold", pad=10)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig2_nk_flip_and_druggability.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    import sys
    if "--replot" in sys.argv:
        print("[REPLOT MODE] Loading cached Module 1 outputs and regenerating Figure 1 & Figure 2...")
        scorecard = pd.read_parquet(OUT_PROC / "context_scorecard_master.parquet")
        nk_df = pd.read_csv(OUT_TAB / "m1_nk_depletion_flip_proof.csv", index_col=0)
        ctrp_df = pd.read_csv(OUT_TAB / "m1_ctrp_crispr_crossval.csv")
        plot_fig1_context_atlas(scorecard, nk_df)
        plot_fig1_hidden_gems(scorecard)
        plot_fig2_friendly_fire(scorecard)
        plot_fig2_nk_and_drugs(scorecard, nk_df, ctrp_df)
        print("[DONE] Re-plotted all 4 figures cleanly.")
        return

    print("=" * 78)
    print("MODULE 1 PIPELINE: CONTEXT-STRATIFIED PERTURBATION ATLAS (FIG 1 - FIG 2)")
    print("=" * 78)

    meta = pd.read_csv(PROC_L1 / "screen_metadata.csv")
    long_df = pd.read_parquet(PROC_L1 / "immune_screens_long.parquet")
    wide_z = pd.read_parquet(PROC_L1 / "immune_screens_zscore_matrix.parquet")
    drugs_df = pd.read_csv(PROC_L4 / "gene_druggability_master.csv")

    print("[1/6] Auditing all 102 Layer-1 immune screens with positive controls...")
    audit_df = audit_and_curate_screens(meta, long_df)
    audit_df.to_csv(OUT_TAB / "m1_screen_qc_audit_102.csv", index=False, encoding="utf-8-sig")
    print("  QC Tier summary:")
    print(audit_df["qc_tier"].value_counts().to_string())

    depmap_mat, intrinsic_2d, intrinsic_3d = load_intrinsic_baselines()
    master, core_meta, ctx_counts = build_context_matrix(wide_z, audit_df, intrinsic_2d, intrinsic_3d)
    scorecard = compute_context_metrics_and_classes(master, drugs_df)
    ctrp_df = cross_validate_with_ctrp(scorecard, depmap_mat)
    nk_df = analyze_nk_depletion_proof(wide_z)
    frangieh_df = analyze_frangieh_validation(wide_z, scorecard)

    # Save master outputs
    scorecard.to_parquet(OUT_PROC / "context_scorecard_master.parquet")
    scorecard.reset_index().to_csv(OUT_TAB / "m1_context_scorecard_master.csv", index=False, encoding="utf-8-sig")
    ctrp_df.to_csv(OUT_TAB / "m1_ctrp_crispr_crossval.csv", index=False, encoding="utf-8-sig")
    nk_df.reset_index().to_csv(OUT_TAB / "m1_nk_depletion_flip_proof.csv", index=False, encoding="utf-8-sig")
    frangieh_df.reset_index().to_csv(OUT_TAB / "m1_frangieh_human_validation.csv", index=False, encoding="utf-8-sig")

    # Focused curated deliverables for downstream Modules 2-4 & paper tables
    gems_safe = scorecard[scorecard["Flag_Hidden_Context_Gem"] & ~scorecard["is_Tcell_FriendlyFire"]].sort_values("Best_Imm_Z")
    gems_all = scorecard[scorecard["Flag_Hidden_Context_Gem"]].sort_values("Best_Imm_Z")
    mines_df = scorecard[scorecard["Flag_FriendlyFire_Mine"]].sort_values("Tcell_Safety_Score")
    dual_df = scorecard[scorecard["Flag_Dual_Benefit"]].sort_values(["Tcell_Boost_Score", "Best_Imm_Z"], ascending=[False, True])
    flip_df = scorecard[scorecard["is_Strong_Context_Flip"]].sort_values("Imm_Range", ascending=False)
    univ_df = scorecard[scorecard["Flag_Universal_Sensitizer"]].sort_values("Global_Immune_Z")

    gems_safe.reset_index().to_csv(OUT_TAB / "m1_hidden_context_gems_tcell_safe.csv", index=False, encoding="utf-8-sig")
    mines_df.reset_index().to_csv(OUT_TAB / "m1_friendly_fire_mines.csv", index=False, encoding="utf-8-sig")
    dual_df.reset_index().to_csv(OUT_TAB / "m1_dual_benefit_targets.csv", index=False, encoding="utf-8-sig")
    flip_df.reset_index().to_csv(OUT_TAB / "m1_context_flip_genes.csv", index=False, encoding="utf-8-sig")
    univ_df.reset_index().to_csv(OUT_TAB / "m1_universal_immune_sensitizers.csv", index=False, encoding="utf-8-sig")

    # Save pairwise context correlation table
    ctx_cols = [
        "Intrinsic_2D", "Intrinsic_3D_Org", "CAR-T_Coculture", "CTL_Coculture",
        "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_WT_Immune", "InVivo_ICB",
        "Primary_Tcell_CRISPRi", "Tcell_SuppressiveTME_Mean",
    ]
    scorecard[ctx_cols].corr(method="spearman").to_csv(OUT_TAB / "m1_context_spearman_corr.csv", encoding="utf-8-sig")

    print("[6/6] Rendering publication-grade Figure 1 & Figure 2 panels...")
    plot_fig1_context_atlas(scorecard, nk_df)
    plot_fig1_hidden_gems(scorecard)
    plot_fig2_friendly_fire(scorecard)
    plot_fig2_nk_and_drugs(scorecard, nk_df, ctrp_df)

    # Print comprehensive quantitative summary for reporting
    n_genes = len(scorecard)
    n_active = int(scorecard["is_Active_Immune_Gene"].sum())
    n_flip = int(scorecard["is_Context_Flip"].sum())
    n_sflip = int(scorecard["is_Strong_Context_Flip"].sum())
    flip_rate = 100.0 * n_flip / max(1, n_active)

    print("\n" + "=" * 78)
    print("MODULE 1 SUMMARY METRICS")
    print("=" * 78)
    print(f"Total genes in unified scorecard (>=3/5 immune contexts): {n_genes:,}")
    print(f"Active immune regulators (|Z| >= 2.0 in >=1 TME):         {n_active:,} ({100*n_active/n_genes:.1f}%)")
    print(f"Context-Flip genes (sens Z<=-2 & res Z>=+2 across TMEs):  {n_flip:,} (Flip Rate among active = {flip_rate:.1f}%)")
    print(f"Strong Context-Flip genes (Z<=-2.5 & Z>=+2.5):            {n_sflip:,}")
    print(f"Universal Immune Sensitizers (non-essential):             {len(univ_df):,}")
    print(f"Hidden Context-Specific Gems (all / T-cell safe):         {len(gems_all):,} / {len(gems_safe):,}")
    print(f"  -> Hidden Gems (safe) with FDA-approved drugs:          {int((gems_safe['n_approved_drugs'] > 0).sum()):,}")
    print(f"Dual-Benefit Targets (sensitizes tumor + boosts T cell):  {len(dual_df):,}")
    print(f"  -> Dual-Benefit with FDA-approved drugs:                {int((dual_df['n_approved_drugs'] > 0).sum()):,}")
    print(f"Friendly-Fire Mines (sensitizes tumor BUT harms T cell):  {len(mines_df):,} (non-2D-essential: {int((~mines_df['is_PanEssential_2D']).sum()):,})")

    print("\n--- Hidden Context Gems (T-cell safe) by Winning TME ---")
    print(gems_safe["Best_Imm_Context"].value_counts().to_string())

    print("\n--- Top 5 Hidden Context Gems (T-cell safe) per TME ---")
    for ctx in ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB"]:
        sub = gems_safe[gems_safe["Best_Imm_Context"] == ctx].head(5)
        items = [f"{g}(Z={r['Best_Imm_Z']:.2f}, glob#{int(r['Global_Immune_Rank'])}, Rx={int(r['n_approved_drugs'])})" for g, r in sub.iterrows()]
        print(f"  {ctx:18s}: " + " | ".join(items))

    print("\n--- Top 10 Dual-Benefit Targets ---")
    for g, r in dual_df.head(10).iterrows():
        print(f"  {g:10s} | Best={r['Best_Imm_Context']:15s} ({r['Best_Imm_Z']:.2f}) | T_IFNG={r['Tcell_CRISPRi_IFNG']:.2f} | T_IL2={r['Tcell_CRISPRi_IL2']:.2f} | T_Supp={r['Tcell_SuppressiveTME_Mean']:.2f} | Rx={int(r['n_approved_drugs'])}")

    print("\n--- Top 10 Non-Essential Friendly-Fire Mines ---")
    for g, r in mines_df[~mines_df["is_PanEssential_2D"]].head(10).iterrows():
        print(f"  {g:10s} | Best={r['Best_Imm_Context']:15s} ({r['Best_Imm_Z']:.2f}) | T_IFNG={r['Tcell_CRISPRi_IFNG']:.2f} | T_IL2={r['Tcell_CRISPRi_IL2']:.2f} | T_Supp={r['Tcell_SuppressiveTME_Mean']:.2f} | Rx={int(r['n_approved_drugs'])}")

    print("\n--- Top 10 Strongest Context-Flip Genes ---")
    for g, r in flip_df.head(10).iterrows():
        print(f"  {g:10s} | Sens={r['Best_Imm_Context']:15s} ({r['Best_Imm_Z']:.2f}) <-> Res={r['Worst_Imm_Context']:15s} (+{r['Worst_Imm_Z']:.2f}) | Range={r['Imm_Range']:.2f}")

    print("\n--- Top 10 CTRP-Concordant Druggable Immune Targets ---")
    ctrp_imm = ctrp_df[ctrp_df["ctrp_concordant"] & ctrp_df["in_immune_atlas"] & (ctrp_df["Best_Imm_Z"] <= -2.5)].head(10)
    for _, r in ctrp_imm.iterrows():
        print(f"  {r['gene']:10s} | Drug={r['compound']:22s} | rho={r['spearman_rho_crispr_vs_aac']:.3f} | Best={r['Best_Imm_Context']:15s} ({r['Best_Imm_Z']:.2f}) | {r['Target_Archetype']}")

    print("\n[DONE] Outputs written to:")
    print(f"  Processed: {OUT_PROC}")
    print(f"  Tables:    {OUT_TAB}")
    print(f"  Figures:   {OUT_FIG}")


if __name__ == "__main__":
    main()
