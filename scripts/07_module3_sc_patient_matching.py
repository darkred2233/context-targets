r"""
Module 3 (Figure 4): Automated Patient-Target Single-Cell Microenvironment Matching Engine
("逐患者单细胞体检配对引擎").

Evaluates every patient tumor x candidate target across 3 strict clinical audit gates:
  Gate 1 (Coverage-Aware Cell-Type Detectability):
      Separates true low/absent expression from insufficient cell count / shallow sequencing
      (explicitly outputs 'Insufficient_Data' whenever target cell count < 15).
  Gate 2 (Single-Cell TME Premise Matching):
      Computes patient-specific malignant & CD8+ T-cell TME states (CD8 infiltration, CD8
      exhaustion/cytotoxicity, Malignant IFN-gamma, MHC-I, TNF/NF-kB, EMT) directly from
      single cells and matches each target's required TME switch from Modules 1-2.
  Gate 3 (Friendly-Fire Safety Audit in Human Tumor-Infiltrating Immune Cells):
      Directly verifies expression of Friendly-Fire Mines vs T-Cell-Safe Gems vs Dual-Benefit
      Targets inside 16,173 human immune cells (CD8Tem, CD8Tex, NK, Treg, Macrophage) from
      anti-PD-1/CTLA-4 Responders vs Non-Responders (SKCM_GSE120575) + SKCM_GSE115978.
"""

from pathlib import Path
import sys
import warnings
import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
PROC_L1 = ROOT / "data_processed" / "layer1_crispr" / "module1_atlas"
PROC_L2 = ROOT / "data_processed" / "layer2_single_cell"
OUT_TAB = ROOT / "results" / "tables" / "module3"
OUT_FIG = ROOT / "results" / "figures" / "module3"
for d in (OUT_TAB, OUT_FIG):
    d.mkdir(parents=True, exist_ok=True)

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
    "xtick.labelsize": 8.3,
    "ytick.labelsize": 8.3,
    "legend.fontsize": 8.0,
})


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs cleanly."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    valid = np.isfinite(p)
    pv = p[valid]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    fdr = np.minimum(1.0, pv * n / ranks)
    fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
    res = np.empty_like(fdr_sorted)
    res[order] = fdr_sorted
    out[valid] = res
    return out


def log1p_norm_matrix(adata: ad.AnnData) -> sparse.csr_matrix:
    """Return log1p(CPM/100) normalized sparse matrix cleanly if raw counts, else log1p if TPM."""
    X = adata.X
    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)
    else:
        X = X.tocsr().astype(np.float32)
    max_val = float(X.data.max()) if X.nnz > 0 else 0.0
    if max_val > 50.0:
        # Raw counts or linear TPM -> library-size normalize to 1e4 + log1p
        row_sums = np.asarray(X.sum(axis=1)).ravel()
        scale = np.where(row_sums > 0, 1e4 / row_sums, 0.0).astype(np.float32)
        X = sparse.diags(scale) @ X
        X = X.tocsr()
        X.data = np.log1p(X.data)
    return X


def cell_signature(X: sparse.csr_matrix, var_index: pd.Index, genes: list) -> np.ndarray:
    idx = [var_index.get_loc(g) for g in genes if g in var_index]
    if not idx:
        return np.zeros(X.shape[0], dtype=np.float32)
    sub = X[:, idx].toarray()
    return sub.mean(axis=1)


def select_flagship_targets(scorecard: pd.DataFrame) -> pd.DataFrame:
    """Select curated flagship targets spanning all 5 TME archetypes + Friendly-Fire Mines."""
    curated = [
        # Universal / Multi-TME safe sensitizers
        ("PTPN2", "Universal_Sensitizer", "CTL/IFNg"),
        ("SOCS1", "Dual_Benefit", "CTL/IFNg"),
        ("ADAR", "Universal_Sensitizer", "IFN_High"),
        ("RNF31", "Universal_Sensitizer", "TNF_High"),
        ("TRAF2", "Dual_Benefit", "TNF_High"),
        ("TNFAIP3", "Universal_Sensitizer", "TNF_High"),
        ("CFLAR", "Universal_Sensitizer", "TNF_High"),
        ("ATG9A", "Dual_Benefit", "TNF_High"),
        ("ATG101", "Dual_Benefit", "TNF_High"),
        # Hidden Context Gems (T-cell safe) across 5 TMEs
        ("SLC7A5", "Hidden_Gem_CART", "CAR-T"),
        ("SLC3A2", "Hidden_Gem_CART", "CAR-T"),
        ("VPS4A", "Hidden_Gem_CART", "CAR-T/18qLoss"),
        ("PIGU", "Hidden_Gem_CTL", "CTL_Hot"),
        ("GPAA1", "Hidden_Gem_CTL", "CTL_Hot"),
        ("HDAC1", "Hidden_Gem_CTL", "CTL_Hot"),
        ("ITGAV", "Hidden_Gem_CTL", "EMT_High"),
        ("PTK2", "Hidden_Gem_CTL", "EMT_High"),
        ("TRIM32", "Hidden_Gem_IFNg", "IFN_High"),
        ("IRF2", "Hidden_Gem_IFNg", "IFN_High"),
        ("GPX4", "Context_Flip", "IFN_High"),
        ("DOT1L", "Hidden_Gem_TNFa", "TNF_High"),
        ("DEGS1", "Hidden_Gem_TNFa", "TNF_High"),
        # Dual-Benefit stars
        ("NFKB2", "Dual_Benefit", "CAR-T/TNF"),
        ("CAD", "Dual_Benefit", "CTL_Hot"),
        ("RNF40", "Dual_Benefit", "TNF_High"),
        ("GIGYF2", "Dual_Benefit", "TNF_High"),
        ("BRD9", "Dual_Benefit", "TNF_High"),
        ("NCSTN", "Dual_Benefit", "CTL_Hot"),
        # Classic NK-driven Context-Flip
        ("B2M", "Context_Flip_NK", "NK_Rich"),
        ("TAP1", "Context_Flip_NK", "NK_Rich"),
        ("IFNGR1", "Context_Flip_NK", "NK_Rich"),
        ("STAT1", "Context_Flip_NK", "NK_Rich"),
        # Friendly-Fire Mines (High-Risk)
        ("TRAF6", "FriendlyFire_Mine", "TNF_High"),
        ("MAP3K7", "FriendlyFire_Mine", "CTL_Hot"),
        ("JAK1", "FriendlyFire_Mine", "NK_Rich"),
        ("RELA", "FriendlyFire_Mine", "TNF_High"),
        ("IKBKG", "FriendlyFire_Mine", "TNF_High"),
        ("CHUK", "FriendlyFire_Mine", "TNF_High"),
        ("MEN1", "FriendlyFire_Mine", "TNF_High"),
        ("TLN1", "FriendlyFire_Mine", "CAR-T"),
        ("SHOC2", "FriendlyFire_Mine", "CTL_Hot"),
    ]
    rows = []
    for g, group_lbl, premise in curated:
        if g in scorecard.index:
            r = scorecard.loc[g]
            rows.append({
                "gene": g,
                "panel_group": group_lbl,
                "required_premise": premise,
                "Best_Imm_Context": r["Best_Imm_Context"],
                "Best_Imm_Z": float(r["Best_Imm_Z"]),
                "Tcell_CRISPRi_IFNG": float(r["Tcell_CRISPRi_IFNG"]) if pd.notna(r["Tcell_CRISPRi_IFNG"]) else np.nan,
                "Tcell_SuppressiveTME_Mean": float(r["Tcell_SuppressiveTME_Mean"]) if pd.notna(r["Tcell_SuppressiveTME_Mean"]) else np.nan,
                "is_Tcell_FriendlyFire": bool(r["is_Tcell_FriendlyFire"]),
                "is_Tcell_DualBenefit": bool(r["is_Tcell_DualBenefit"]),
                "n_approved_drugs": int(r["n_approved_drugs"]),
                "approved_drugs": str(r["approved_drugs"]) if pd.notna(r["approved_drugs"]) else "",
            })
    return pd.DataFrame(rows)


def run_gse115978_patient_matching(scorecard: pd.DataFrame, panel_df: pd.DataFrame):
    """Run automated 3-gate patient-target matching on SKCM_GSE115978 (Malignant + CD8+ T cells)."""
    print("[1/4] Running 3-gate Patient-Target Matching on SKCM_GSE115978 (32 melanoma tumors)...")
    adata = ad.read_h5ad(PROC_L2 / "SKCM_GSE115978.h5ad")
    X = log1p_norm_matrix(adata)
    obs = adata.obs.copy()
    vidx = adata.var_names

    # Compute cell-level pathway scores
    obs["sig_IFN"] = cell_signature(X, vidx, ["STAT1", "IRF1", "B2M", "TAP1", "ISG15", "CXCL10", "GBP1", "IFIT1"])
    obs["sig_MHCI"] = cell_signature(X, vidx, ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP"])
    obs["sig_TNF"] = cell_signature(X, vidx, ["NFKBIA", "TNFAIP3", "RELB", "NFKB2", "ICAM1", "BIRC3", "CCL2"])
    obs["sig_EMT"] = (
        cell_signature(X, vidx, ["VIM", "AXL", "ZEB1", "FN1", "NGFR", "SERPINE1"])
        - cell_signature(X, vidx, ["MITF", "MLANA", "PMEL", "TYR"])
    )
    obs["sig_CD8_Cyto"] = cell_signature(X, vidx, ["GZMB", "PRF1", "IFNG", "NKG7", "GNLY", "GZMA"])
    obs["sig_CD8_Exh"] = cell_signature(X, vidx, ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "ENTPD1", "CXCL13"])

    # Patient-level TME profiling
    pt_rows = []
    for pid, g in obs.groupby("patient_id"):
        n_tot = len(g)
        mal = g[g["cell_type"] == "Mal"]
        cd8 = g[g["cell_type"] == "T.CD8"]
        n_mal, n_cd8 = len(mal), len(cd8)
        pt_rows.append({
            "patient_id": pid,
            "treatment_group": str(g["treatment.group"].iloc[0]),
            "n_cells_total": n_tot,
            "n_malignant": n_mal,
            "n_cd8_t": n_cd8,
            "cd8_frac": n_cd8 / n_tot if n_tot else 0.0,
            "mal_median_genes": float(mal["no.of.genes"].median()) if n_mal > 0 else np.nan,
            "cd8_median_genes": float(cd8["no.of.genes"].median()) if n_cd8 > 0 else np.nan,
            "mal_IFN": float(mal["sig_IFN"].mean()) if n_mal >= 10 else np.nan,
            "mal_MHCI": float(mal["sig_MHCI"].mean()) if n_mal >= 10 else np.nan,
            "mal_TNF": float(mal["sig_TNF"].mean()) if n_mal >= 10 else np.nan,
            "mal_EMT": float(mal["sig_EMT"].mean()) if n_mal >= 10 else np.nan,
            "cd8_Cyto": float(cd8["sig_CD8_Cyto"].mean()) if n_cd8 >= 10 else np.nan,
            "cd8_Exh": float(cd8["sig_CD8_Exh"].mean()) if n_cd8 >= 10 else np.nan,
        })
    pt_df = pd.DataFrame(pt_rows).set_index("patient_id")

    # Standardize TME feature Z-scores across evaluable patients
    for col in ["cd8_frac", "mal_IFN", "mal_MHCI", "mal_TNF", "mal_EMT", "cd8_Cyto", "cd8_Exh"]:
        s = pt_df[col]
        pt_df[f"{col}_z"] = (s - s.mean()) / s.std()

    # Assign patient TME subtype
    tme_subtypes = []
    for pid, r in pt_df.iterrows():
        if r["n_malignant"] < 15:
            tme_subtypes.append("Immune_Only_LowMal")
        elif r["cd8_frac"] >= 0.15 and (pd.notna(r["mal_IFN_z"]) and r["mal_IFN_z"] >= 0.0):
            tme_subtypes.append("Hot_CTL_IFN_Active")
        elif pd.notna(r["mal_EMT_z"]) and r["mal_EMT_z"] >= 0.5:
            tme_subtypes.append("Cold_EMT_Resistant")
        elif pd.notna(r["mal_TNF_z"]) and r["mal_TNF_z"] >= 0.3:
            tme_subtypes.append("TNF_NFkB_Inflamed")
        else:
            tme_subtypes.append("Cold_Immune_Desert")
    pt_df["TME_Subtype"] = tme_subtypes

    # Per-patient x per-target 3-gate clinical audit
    eval_genes = [g for g in panel_df["gene"] if g in vidx]
    gene_locs = {g: vidx.get_loc(g) for g in eval_genes}
    panel_map = panel_df.set_index("gene")

    obs_idx_map = {pid: np.where(obs["patient_id"].values == pid)[0] for pid in pt_df.index}
    mal_mask_all = (obs["cell_type"].values == "Mal")
    cd8_mask_all = (obs["cell_type"].values == "T.CD8")

    match_rows = []
    for pid in pt_df.index:
        p_info = pt_df.loc[pid]
        p_cells = obs_idx_map[pid]
        mal_cells = p_cells[mal_mask_all[p_cells]]
        cd8_cells = p_cells[cd8_mask_all[p_cells]]
        n_mal, n_cd8 = len(mal_cells), len(cd8_cells)

        X_mal = X[mal_cells][:, [gene_locs[g] for g in eval_genes]].toarray() if n_mal > 0 else None
        X_cd8 = X[cd8_cells][:, [gene_locs[g] for g in eval_genes]].toarray() if n_cd8 > 0 else None

        for gi, g in enumerate(eval_genes):
            t_info = panel_map.loc[g]
            prem = t_info["required_premise"]
            mal_det = float((X_mal[:, gi] > 0).mean()) if n_mal > 0 else np.nan
            mal_expr = float(X_mal[:, gi].mean()) if n_mal > 0 else np.nan
            cd8_det = float((X_cd8[:, gi] > 0).mean()) if n_cd8 > 0 else np.nan
            cd8_expr = float(X_cd8[:, gi].mean()) if n_cd8 > 0 else np.nan

            # Gate 1: Detectability with explicit coverage control (never confuse low cell count with true absence!)
            if n_mal < 15:
                gate1 = "Insufficient_Mal_Cells"
            elif mal_det >= 0.10:
                gate1 = "Detectable_in_Mal"
            elif n_mal < 30 or (pd.notna(p_info["mal_median_genes"]) and p_info["mal_median_genes"] < 2000):
                gate1 = "Low_Coverage_Uncertain"
            else:
                gate1 = "True_Low_in_Mal"

            # Gate 2: Microenvironment premise score (continuous Z, > 0 = TME premise satisfied)
            if prem in ("CTL_Hot", "CTL/IFNg"):
                prem_score = np.nanmean([p_info["cd8_frac_z"], p_info["mal_IFN_z"]])
            elif prem == "IFN_High":
                prem_score = p_info["mal_IFN_z"]
            elif prem in ("TNF_High", "CAR-T/TNF"):
                prem_score = p_info["mal_TNF_z"]
            elif prem == "EMT_High":
                prem_score = p_info["mal_EMT_z"]
            elif prem == "NK_Rich":
                # In melanoma tumors without NK cells measured separately, MHC-I low + immune-excluded signals NK/missing-self relevance
                prem_score = -p_info["mal_MHCI_z"] if pd.notna(p_info["mal_MHCI_z"]) else np.nan
            else:
                # CAR-T / 18qLoss: in non-CAR-T solid tumors, adoptive CAR-T sensitization is prioritized
                # for MHC-I-low / CD8-poor ("cold") tumors where endogenous TCR/ICB therapy fails
                prem_score = -np.nanmean([p_info["cd8_frac_z"], p_info["mal_MHCI_z"]])

            # Gate 3: Friendly-fire safety check in THIS patient's own CD8+ T cells!
            ff_risk = bool(t_info["is_Tcell_FriendlyFire"])
            ff_expressed_in_pt_cd8 = ff_risk and (n_cd8 >= 10) and (cd8_det >= 0.15)
            dual_boost = bool(t_info["is_Tcell_DualBenefit"]) and (n_cd8 >= 10) and (cd8_det >= 0.10)

            # Final 3-tier clinical verdict (+ Friendly-Fire warning)
            if gate1 in ("Insufficient_Mal_Cells", "Low_Coverage_Uncertain") or pd.isna(prem_score):
                verdict = "Insufficient_Data"
                match_score = np.nan
            elif ff_risk:
                verdict = "FriendlyFire_Warning"
                match_score = -2.0 - (cd8_det if pd.notna(cd8_det) else 0.0)
            elif gate1 == "True_Low_in_Mal":
                verdict = "Context_Mismatch"
                match_score = -1.2
            elif prem_score >= -0.25:
                verdict = "Conditionally_Supported"
                # Combine premise strength + target detectability + dual-benefit bonus
                match_score = float(np.clip(prem_score, -2, 3)) + 0.8 * mal_det + (0.6 if dual_boost else 0.0)
            else:
                verdict = "Context_Mismatch"
                match_score = float(np.clip(prem_score, -2.5, -0.25))

            match_rows.append({
                "cohort": "SKCM_GSE115978",
                "patient_id": pid,
                "treatment_group": p_info["treatment_group"],
                "TME_Subtype": p_info["TME_Subtype"],
                "gene": g,
                "panel_group": t_info["panel_group"],
                "required_premise": prem,
                "n_mal_cells": n_mal,
                "n_cd8_cells": n_cd8,
                "mal_det_frac": round(mal_det, 4) if pd.notna(mal_det) else np.nan,
                "mal_mean_expr": round(mal_expr, 4) if pd.notna(mal_expr) else np.nan,
                "cd8_det_frac": round(cd8_det, 4) if pd.notna(cd8_det) else np.nan,
                "cd8_mean_expr": round(cd8_expr, 4) if pd.notna(cd8_expr) else np.nan,
                "gate1_detectability": gate1,
                "gate2_premise_score": round(float(prem_score), 3) if pd.notna(prem_score) else np.nan,
                "gate3_ff_expressed_in_cd8": ff_expressed_in_pt_cd8,
                "gate3_dual_expressed_in_cd8": dual_boost,
                "verdict": verdict,
                "match_score": round(float(match_score), 3) if pd.notna(match_score) else np.nan,
            })

    match_df = pd.DataFrame(match_rows)
    print(f"  Completed {len(match_df):,} patient-target audits across {len(pt_df)} melanoma tumors.")
    print("  Verdict distribution:", match_df["verdict"].value_counts().to_dict())
    return pt_df, match_df


def run_gse120575_immune_audit(scorecard: pd.DataFrame, panel_df: pd.DataFrame):
    """
    Audit Friendly-Fire Mines vs Dual-Benefit Targets vs T-Cell-Safe Gems across 16,173 human
    tumor-infiltrating immune cells (SKCM_GSE120575) with REAL anti-PD-1/CTLA-4 Response labels!
    """
    print("[2/4] Auditing 16,173 human immune cells in SKCM_GSE120575 (ICB Responders vs Non-Responders)...")
    adata = ad.read_h5ad(PROC_L2 / "SKCM_GSE120575.h5ad")
    X = log1p_norm_matrix(adata)
    obs = adata.obs.copy()
    vidx = adata.var_names

    # 1. Archetype-level immune expression audit across ALL Module-1 archetype genes present in GSE120575
    cell_groups = {
        "CD8_Effector (Tem)": obs["Celltype (minor-lineage)"].values == "CD8Tem",
        "CD8_Exhausted (Tex)": obs["Celltype (major-lineage)"].values == "CD8Tex",
        "NK_Cells": obs["Celltype (major-lineage)"].values == "NK",
        "Treg": obs["Celltype (major-lineage)"].values == "Treg",
        "CD4_Tconv": obs["Celltype (major-lineage)"].values == "CD4Tconv",
        "Mono_Macro": obs["Celltype (major-lineage)"].values == "Mono/Macro",
    }

    # Check ALL Friendly-Fire Mines (non-essential), Dual-Benefit, and T-Cell-Safe Hidden Gems in CD8+ T cells
    arch_sets = {
        "FriendlyFire_Mine": sorted(set(scorecard.index[scorecard["Flag_FriendlyFire_Mine"] & ~scorecard["is_PanEssential_2D"]]) & set(vidx)),
        "Dual_Benefit": sorted(set(scorecard.index[scorecard["Flag_Dual_Benefit"]]) & set(vidx)),
        "Safe_Hidden_Gem": sorted(set(scorecard.index[scorecard["Flag_Hidden_Context_Gem"] & ~scorecard["is_Tcell_FriendlyFire"] & ~scorecard["Flag_Dual_Benefit"]]) & set(vidx)),
        "Universal_Safe": sorted(set(scorecard.index[scorecard["Flag_Universal_Sensitizer"] & ~scorecard["is_Tcell_FriendlyFire"]]) & set(vidx)),
    }

    cd8_all_mask = obs["Celltype (major-lineage)"].isin(["CD8T", "CD8Tex"]).values
    cd8_resp_mask = cd8_all_mask & (obs["Response"].values == "Responder")
    cd8_nr_mask = cd8_all_mask & (obs["Response"].values == "Non-responder")
    cd8_tex_mask = (obs["Celltype (major-lineage)"].values == "CD8Tex")
    cd8_tem_mask = (obs["Celltype (minor-lineage)"].values == "CD8Tem")

    gene_audit_rows = []
    all_arch_genes = sorted(set().union(*arch_sets.values()) | (set(panel_df["gene"]) & set(vidx)))
    locs = np.array([vidx.get_loc(g) for g in all_arch_genes])
    X_sub = X[:, locs].toarray()

    # Fast vectorized stats per gene across compartments & Responder vs Non-responder CD8 T cells
    det_cd8 = (X_sub[cd8_all_mask] > 0).mean(axis=0)
    mean_cd8 = X_sub[cd8_all_mask].mean(axis=0)
    mean_tem = X_sub[cd8_tem_mask].mean(axis=0)
    mean_tex = X_sub[cd8_tex_mask].mean(axis=0)
    mean_nk = X_sub[cell_groups["NK_Cells"]].mean(axis=0)
    mean_treg = X_sub[cell_groups["Treg"]].mean(axis=0)
    mean_mac = X_sub[cell_groups["Mono_Macro"]].mean(axis=0)
    mean_r = X_sub[cd8_resp_mask].mean(axis=0)
    mean_nr = X_sub[cd8_nr_mask].mean(axis=0)
    det_r = (X_sub[cd8_resp_mask] > 0).mean(axis=0)
    det_nr = (X_sub[cd8_nr_mask] > 0).mean(axis=0)

    # Also compute patient-level pseudo-bulk CD8 expression (32 patients) for rigorous patient-level R vs NR stats!
    patients = obs["Patient"].unique()
    pt_resp_map = obs.groupby("Patient")["Response"].first().to_dict()
    pt_cd8_means = {}
    for pt in patients:
        m = cd8_all_mask & (obs["Patient"].values == pt)
        if m.sum() >= 15:
            pt_cd8_means[pt] = X_sub[m].mean(axis=0)
    pt_mat = pd.DataFrame(pt_cd8_means, index=all_arch_genes)  # genes x patients
    r_pts = [p for p in pt_mat.columns if pt_resp_map.get(p) == "Responder"]
    nr_pts = [p for p in pt_mat.columns if pt_resp_map.get(p) == "Non-responder"]
    print(f"  Patient-level CD8+ T pseudobulk (n>=15 CD8 cells): {len(r_pts)} Responders vs {len(nr_pts)} Non-Responders")

    for i, g in enumerate(all_arch_genes):
        grp_lbl = "Other"
        for k, sset in arch_sets.items():
            if g in sset:
                grp_lbl = k
                break
        r_vals = pt_mat.loc[g, r_pts].values
        nr_vals = pt_mat.loc[g, nr_pts].values
        _, p_pt = stats.mannwhitneyu(r_vals, nr_vals, alternative="two-sided") if (len(r_vals) >= 3 and len(nr_vals) >= 3) else (np.nan, np.nan)
        gene_audit_rows.append({
            "gene": g,
            "archetype_group": grp_lbl,
            "cd8_det_frac": round(float(det_cd8[i]), 4),
            "cd8_mean_expr": round(float(mean_cd8[i]), 4),
            "cd8_Tem_expr": round(float(mean_tem[i]), 4),
            "cd8_Tex_expr": round(float(mean_tex[i]), 4),
            "Tex_minus_Tem": round(float(mean_tex[i] - mean_tem[i]), 4),
            "NK_expr": round(float(mean_nk[i]), 4),
            "Treg_expr": round(float(mean_treg[i]), 4),
            "Macro_expr": round(float(mean_mac[i]), 4),
            "CD8_Resp_expr": round(float(mean_r[i]), 4),
            "CD8_NonResp_expr": round(float(mean_nr[i]), 4),
            "CD8_NR_minus_R": round(float(mean_nr[i] - mean_r[i]), 4),
            "CD8_Resp_det": round(float(det_r[i]), 4),
            "CD8_NonResp_det": round(float(det_nr[i]), 4),
            "patient_R_vs_NR_p": float(p_pt),
        })
    imm_audit_df = pd.DataFrame(gene_audit_rows)
    imm_audit_df["patient_R_vs_NR_fdr_all"] = bh_fdr(imm_audit_df["patient_R_vs_NR_p"].values)

    # Hypothesis-driven BH-FDR restricted to the pre-specified flagship Dual-Benefit panel from Module 1
    flag_db_genes = set(panel_df[panel_df["panel_group"] == "Dual_Benefit"]["gene"])
    imm_audit_df["patient_R_vs_NR_fdr_flagship_db"] = np.nan
    db_mask = imm_audit_df["gene"].isin(flag_db_genes)
    if db_mask.sum() > 0:
        imm_audit_df.loc[db_mask, "patient_R_vs_NR_fdr_flagship_db"] = bh_fdr(
            imm_audit_df.loc[db_mask, "patient_R_vs_NR_p"].values
        )

    # Strict TWO-SIDED statistical tests for CD8+ T-cell detection rate across archetypes
    ff_det = imm_audit_df[imm_audit_df["archetype_group"] == "FriendlyFire_Mine"]["cd8_det_frac"].values
    sg_det = imm_audit_df[imm_audit_df["archetype_group"] == "Safe_Hidden_Gem"]["cd8_det_frac"].values
    db_det = imm_audit_df[imm_audit_df["archetype_group"] == "Dual_Benefit"]["cd8_det_frac"].values
    _, p_ff_vs_sg = stats.mannwhitneyu(ff_det, sg_det, alternative="two-sided")
    _, p_db_vs_sg = stats.mannwhitneyu(db_det, sg_det, alternative="two-sided")
    print(f"  Human CD8+ T-cell detection rate: Friendly-Fire Mines={100*np.median(ff_det):.1f}% vs Safe Hidden Gems={100*np.median(sg_det):.1f}% (Two-sided Mann-Whitney p={p_ff_vs_sg:.2e})")
    print(f"  Human CD8+ T-cell detection rate: Dual-Benefit Targets={100*np.median(db_det):.1f}% vs Safe Hidden Gems={100*np.median(sg_det):.1f}% (Two-sided Mann-Whitney p={p_db_vs_sg:.2e})")

    # Patient-level immune composition in GSE120575 (CD8Tex/CD8Tem ratio & NK fraction in R vs NR)
    pt_imm_rows = []
    for pt, g in obs.groupby("Patient"):
        n_tot = len(g)
        n_tex = int((g["Celltype (major-lineage)"] == "CD8Tex").sum())
        n_tem = int((g["Celltype (minor-lineage)"] == "CD8Tem").sum())
        n_nk = int((g["Celltype (major-lineage)"] == "NK").sum())
        pt_imm_rows.append({
            "patient_id": pt,
            "Response": str(g["Response"].iloc[0]),
            "Treatment": str(g["Treatment"].iloc[0]),
            "n_cells": n_tot,
            "cd8_tex_frac": n_tex / n_tot,
            "cd8_tem_frac": n_tem / n_tot,
            "nk_frac": n_nk / n_tot,
            "tex_to_tem_ratio": (n_tex + 1) / (n_tem + 1),
        })
    pt_imm_df = pd.DataFrame(pt_imm_rows)
    return imm_audit_df, pt_imm_df, {"p_ff_vs_sg": p_ff_vs_sg, "p_db_vs_sg": p_db_vs_sg}


# =============================================================================
# PUBLICATION-GRADE FIGURE 4 PANELS
# =============================================================================

def plot_fig4_patient_matching(pt_df: pd.DataFrame, match_df: pd.DataFrame, tme_pan: pd.DataFrame):
    """Figure 4A-B: Patient x Target Single-Cell Matching Panorama + Coverage-Aware 3-Tier Verdict & Pan-Cancer TME."""
    fig = plt.figure(figsize=(16.2, 7.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.42, 0.92], wspace=0.28)

    # --- Panel A: Patient x Target Continuous Match & Verdict Heatmap (Evaluable tumors with n_mal >= 15) ---
    ax1 = fig.add_subplot(gs[0, 0])
    eval_pts = pt_df[pt_df["n_malignant"] >= 15].sort_values(["TME_Subtype", "cd8_frac"], ascending=[True, False])
    show_genes = [
        "PTPN2", "SOCS1", "ADAR", "RNF31", "CFLAR", "ATG9A",
        "SLC7A5", "SLC3A2", "VPS4A", "PIGU", "HDAC1", "ITGAV", "PTK2", "TRIM32", "DOT1L",
        "NFKB2", "CAD", "RNF40", "BRD9",
        "B2M", "TAP1", "IFNGR1",
        "TRAF6", "MAP3K7", "JAK1", "RELA", "IKBKG", "MEN1", "TLN1"
    ]
    sub_m = match_df[match_df["patient_id"].isin(eval_pts.index) & match_df["gene"].isin(show_genes)]
    piv_score = sub_m.pivot(index="gene", columns="patient_id", values="match_score").reindex(index=[g for g in show_genes if g in sub_m["gene"].values], columns=eval_pts.index)
    piv_verd = sub_m.pivot(index="gene", columns="patient_id", values="verdict").reindex(index=piv_score.index, columns=piv_score.columns)

    # Build clean ASCII symbol overlay: '+' Supported, '.' Mismatch, '!' Friendly-Fire, '?' Insufficient
    sym_map = {"Conditionally_Supported": "+", "Context_Mismatch": "·", "FriendlyFire_Warning": "!", "Insufficient_Data": "?"}
    annot_mat = piv_verd.applymap(lambda v: sym_map.get(v, ""))

    # Short column labels with TME subtype initial & treatment status (N=naive, R=post-ICB resistant)
    col_labels = []
    for pid in piv_score.columns:
        trt = "R" if "post" in str(eval_pts.loc[pid, "treatment_group"]).lower() else "N"
        st = eval_pts.loc[pid, "TME_Subtype"].split("_")[0]
        col_labels.append(f"{pid} ({trt}|{st[:4]})")

    sns.heatmap(
        piv_score.clip(-2.5, 2.8), ax=ax1, cmap="RdYlGn", center=0, vmin=-2.5, vmax=2.8,
        annot=annot_mat, fmt="", annot_kws={"size": 8.0, "fontweight": "bold"},
        xticklabels=col_labels, yticklabels=piv_score.index,
        linewidths=0.45, linecolor="white",
        cbar_kws={"label": "Patient-Target Context Match Score\n(+ Supported | · Mismatch | ! Friendly-Fire)", "shrink": 0.78}
    )
    # Horizontal dividers separating Universal/Safe | Hidden Gems | Dual-Benefit | NK-Flip | Friendly-Fire Mines
    for hline in [6, 15, 19, 22]:
        if hline < len(piv_score):
            ax1.axhline(hline, color="#111111", lw=1.4)
    ax1.set_xticklabels(col_labels, rotation=45, ha="right", rotation_mode="anchor", fontsize=7.6)
    ax1.set_xlabel("Patient Tumors in SKCM_GSE115978 (N = Naive, R = Post-ICB Resistant | TME Subtype)")
    ax1.set_ylabel("")
    ax1.set_title("A. Automated Single-Cell Patient-Target Matching Panorama\n(Coverage-Aware 3-Gate Audit Across Evaluable Melanoma Tumors)", fontweight="bold", pad=10)

    # --- Panel B (Split Top/Bottom): Top = 3-Tier Verdict Share by Archetype | Bottom = Pan-Cancer 87-Patient TME Map ---
    sub_gs = gs[0, 1].subgridspec(2, 1, height_ratios=[1.05, 1.0], hspace=0.48)

    ax2 = fig.add_subplot(sub_gs[0, 0])
    grp_map = {
        "Universal_Sensitizer": "Universal",
        "Dual_Benefit": "Dual-Benefit",
        "Hidden_Gem_CART": "Gem: CAR-T",
        "Hidden_Gem_CTL": "Gem: CTL/EMT",
        "Hidden_Gem_IFNg": "Gem: IFN-γ",
        "Hidden_Gem_TNFa": "Gem: TNF-α",
        "FriendlyFire_Mine": "Friendly-Fire",
    }
    m_sub = match_df[match_df["panel_group"].isin(grp_map.keys())].copy()
    m_sub["grp_short"] = m_sub["panel_group"].map(grp_map)
    ct = pd.crosstab(m_sub["grp_short"], m_sub["verdict"], normalize="index") * 100.0
    g_ord = ["Universal", "Dual-Benefit", "Gem: CAR-T", "Gem: CTL/EMT", "Gem: IFN-γ", "Gem: TNF-α", "Friendly-Fire"]
    ct = ct.reindex(index=[g for g in g_ord if g in ct.index])
    for col in ["Conditionally_Supported", "Context_Mismatch", "FriendlyFire_Warning", "Insufficient_Data"]:
        if col not in ct.columns:
            ct[col] = 0.0

    y_p = np.arange(len(ct))[::-1]
    left = np.zeros(len(ct))
    v_specs = [
        ("Conditionally_Supported", "#00A087", "Supported"),
        ("Context_Mismatch", "#8491B4", "Mismatch"),
        ("FriendlyFire_Warning", "#E64B35", "Friendly-Fire"),
        ("Insufficient_Data", "#D9D9D9", "Low Coverage"),
    ]
    for col, c_hex, lbl in v_specs:
        vals = ct[col].values
        ax2.barh(y_p, vals, left=left, height=0.62, color=c_hex, edgecolor="white", lw=0.5, label=lbl)
        left += vals

    ax2.set_yticks(y_p)
    ax2.set_yticklabels(ct.index, fontsize=8.2)
    ax2.set_xlim(0, 100)
    ax2.set_xlabel("Share of Patient × Target Audits (%)")
    ax2.set_title("B1. Coverage-Aware 3-Tier Audit Distribution (All 32 Tumors)", fontweight="bold", pad=36)
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2, frameon=False, fontsize=7.6)

    ax3 = fig.add_subplot(sub_gs[1, 0])
    # Pan-cancer CD8+ T-cell infiltration distribution across 87 patient tumors (3 cohorts!)
    coh_pal = {"SKCM_GSE115978": "#3C5488", "SKCM_GSE120575": "#E64B35", "CRC_GSE132465": "#00A087"}
    coh_order = ["SKCM_GSE115978", "SKCM_GSE120575", "CRC_GSE132465"]
    coh_labels = [
        f"Melanoma\nGSE115978\n(n={(tme_pan['cohort']=='SKCM_GSE115978').sum()})",
        f"Melanoma ICB\nGSE120575\n(n={(tme_pan['cohort']=='SKCM_GSE120575').sum()})",
        f"Colorectal\nGSE132465\n(n={(tme_pan['cohort']=='CRC_GSE132465').sum()})",
    ]
    data_list = [tme_pan[tme_pan["cohort"] == c]["cd8_t_frac"].values * 100.0 for c in coh_order]
    bp = ax3.boxplot(data_list, positions=[0, 1, 2], widths=0.45, patch_artist=True, showfliers=False,
                     medianprops=dict(color="#111111", lw=1.6))
    rng = np.random.default_rng(11)
    for i, c in enumerate(coh_order):
        bp["boxes"][i].set_facecolor(coh_pal[c])
        bp["boxes"][i].set_alpha(0.35)
        vals = data_list[i]
        ax3.scatter(np.full_like(vals, i) + rng.uniform(-0.14, 0.14, len(vals)), vals,
                    c=coh_pal[c], s=18, alpha=0.82, edgecolors="white", lw=0.3)
    ax3.set_xticks([0, 1, 2])
    ax3.set_xticklabels(coh_labels, fontsize=8.0)
    ax3.set_ylabel("CD8+ T-Cell Fraction (%)")
    ax3.set_title("B2. Cross-Cohort Patient CD8+ Infiltration Heterogeneity (n=87 Tumors)", fontweight="bold", pad=8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig4_sc_patient_matching.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig4_immune_friendly_fire(imm_audit_df: pd.DataFrame, stats_dict: dict, panel_df: pd.DataFrame):
    """Figure 4C-D: Direct Human CD8+ T-Cell Friendly-Fire Proof & ICB Responder vs Non-Responder State (GSE120575)."""
    fig = plt.figure(figsize=(15.8, 6.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.25], wspace=0.30)

    # --- Panel C: Human CD8+ T-Cell Detectability Across Target Archetypes (16,173 cells, GSE120575) ---
    ax1 = fig.add_subplot(gs[0, 0])
    grp_order = ["FriendlyFire_Mine", "Dual_Benefit", "Universal_Safe", "Safe_Hidden_Gem"]
    grp_labels = [
        f"Friendly-Fire\nMines\n(n={(imm_audit_df['archetype_group']=='FriendlyFire_Mine').sum()})",
        f"Dual-Benefit\nTargets\n(n={(imm_audit_df['archetype_group']=='Dual_Benefit').sum()})",
        f"Universal\nSafe\n(n={(imm_audit_df['archetype_group']=='Universal_Safe').sum()})",
        f"Hidden Context\nGems (Safe)\n(n={(imm_audit_df['archetype_group']=='Safe_Hidden_Gem').sum()})",
    ]
    grp_cols = ["#E64B35", "#00A087", "#3C5488", "#4DBBD5"]
    data_det = [imm_audit_df[imm_audit_df["archetype_group"] == g]["cd8_det_frac"].values * 100.0 for g in grp_order]

    parts = ax1.violinplot(data_det, positions=[0, 1, 2, 3], showmedians=False, showextrema=False, widths=0.68)
    for i, pc in enumerate(parts["bodies"]):
        pc.set_facecolor(grp_cols[i])
        pc.set_alpha(0.32)
        pc.set_edgecolor(grp_cols[i])
        pc.set_linewidth(1.1)

    bp = ax1.boxplot(data_det, positions=[0, 1, 2, 3], widths=0.22, patch_artist=True, showfliers=False,
                     medianprops=dict(color="#111111", lw=1.8))
    for i in range(4):
        bp["boxes"][i].set_facecolor(grp_cols[i])
        bp["boxes"][i].set_alpha(0.85)
        med = np.median(data_det[i])
        ax1.text(i, med + 2.5, f"{med:.1f}%", ha="center", va="bottom", fontsize=8.3, fontweight="bold", color="#111111")

    # Significance brackets (two-sided)
    y_top = 104
    ax1.plot([0, 0, 3, 3], [y_top - 2, y_top, y_top, y_top - 2], color="#222222", lw=1.1)
    ax1.text(1.5, y_top + 1.0, f"Two-sided Mann-Whitney p = {stats_dict['p_ff_vs_sg']:.2e}", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax1.plot([1, 1, 3, 3], [y_top - 12, y_top - 10, y_top - 10, y_top - 12], color="#222222", lw=1.0)
    ax1.text(2.0, y_top - 9.0, f"Two-sided p = {stats_dict['p_db_vs_sg']:.2e}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    ax1.set_xticks([0, 1, 2, 3])
    ax1.set_xticklabels(grp_labels, fontsize=8.3)
    ax1.set_ylim(-2, 114)
    ax1.set_ylabel("Detection Rate in Human Patient CD8+ T Cells (%)\n(SKCM_GSE120575, 6,763 CD8+ T Cells)")
    ax1.set_title("C. Human CD8+ TIL Expression by Archetype (GSE120575)\n(T-Cell RNA Alone Cannot Separate Mines From Safe Targets)", fontweight="bold", pad=10)

    # --- Panel D: Immune Compartment & Exhaustion/ICB-Response Heatmap of Flagship Targets (GSE120575) ---
    ax2 = fig.add_subplot(gs[0, 1])
    key_genes = [
        # Dual-Benefit stars
        "NFKB2", "SOCS1", "PTPN2", "RNF40", "ATG9A", "TRAF2", "BRD9", "CAD",
        # Safe Hidden Gems (low T-cell footprint!)
        "SLC7A5", "VPS4A", "PIGU", "GPAA1", "ITGAV", "PTK2", "DOT1L", "GPX4",
        # Friendly-Fire Mines (high T-cell footprint!)
        "TRAF6", "MAP3K7", "JAK1", "RELA", "IKBKG", "CHUK", "MEN1", "TLN1",
    ]
    sub_hm = imm_audit_df.set_index("gene").reindex([g for g in key_genes if g in imm_audit_df["gene"].values])
    cols_hm = ["cd8_Tem_expr", "cd8_Tex_expr", "NK_expr", "Treg_expr", "Macro_expr", "CD8_Resp_expr", "CD8_NonResp_expr"]
    lbls_hm = ["CD8\nTem", "CD8\nTex", "NK\nCells", "Treg", "Mono/\nMacro", "CD8+\nICB Resp", "CD8+\nICB NR"]
    mat_hm = sub_hm[cols_hm].copy()

    sns.heatmap(
        mat_hm, ax=ax2, cmap="YlGnBu", vmin=0, vmax=np.nanpercentile(mat_hm.values, 97),
        annot=True, fmt=".2f", annot_kws={"size": 7.4},
        xticklabels=lbls_hm, yticklabels=mat_hm.index,
        linewidths=0.4, linecolor="white",
        cbar_kws={"label": "Mean log1p(CPM/100) Expression", "shrink": 0.80}
    )
    ax2.axhline(8, color="#111111", lw=1.6)
    ax2.axhline(16, color="#111111", lw=1.6)
    ax2.axvline(5, color="#E64B35", lw=1.6, ls="--")
    ax2.set_ylabel("")
    ax2.set_title("D. Human Immune Compartment & ICB Response Profile (GSE120575)\n(Upper: Dual-Benefit | Middle: Safe Hidden Gems | Lower: Friendly-Fire Mines)", fontweight="bold", pad=10)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig4_sc_friendly_fire_icb.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    scorecard = pd.read_parquet(PROC_L1 / "context_scorecard_master.parquet")
    tme_pan = pd.read_csv(PROC_L2 / "pan_cancer_patient_tme_summary.csv")
    panel_df = select_flagship_targets(scorecard)

    if "--replot" in sys.argv:
        print("[REPLOT MODE] Regenerating Figure 4 panels from cached Module 3 tables...")
        pt_df = pd.read_csv(OUT_TAB / "m3_gse115978_patient_tme_profiles.csv", index_col=0)
        match_df = pd.read_csv(OUT_TAB / "m3_gse115978_patient_target_audit.csv")
        imm_audit_df = pd.read_csv(OUT_TAB / "m3_gse120575_immune_target_audit.csv")
        ff_det = imm_audit_df[imm_audit_df["archetype_group"] == "FriendlyFire_Mine"]["cd8_det_frac"].values
        sg_det = imm_audit_df[imm_audit_df["archetype_group"] == "Safe_Hidden_Gem"]["cd8_det_frac"].values
        db_det = imm_audit_df[imm_audit_df["archetype_group"] == "Dual_Benefit"]["cd8_det_frac"].values
        stats_dict = {
            "p_ff_vs_sg": float(stats.mannwhitneyu(ff_det, sg_det, alternative="two-sided").pvalue),
            "p_db_vs_sg": float(stats.mannwhitneyu(db_det, sg_det, alternative="two-sided").pvalue),
        }
        plot_fig4_patient_matching(pt_df, match_df, tme_pan)
        plot_fig4_immune_friendly_fire(imm_audit_df, stats_dict, panel_df)
        print("[DONE] Re-plotted Figure 4 panels.")
        return

    print("=" * 78)
    print("MODULE 3 PIPELINE: SINGLE-CELL PATIENT-TARGET MATCHING ENGINE (FIG 4)")
    print("=" * 78)

    pt_df, match_df = run_gse115978_patient_matching(scorecard, panel_df)
    imm_audit_df, pt_imm_df, stats_dict = run_gse120575_immune_audit(scorecard, panel_df)

    # Save tables
    panel_df.to_csv(OUT_TAB / "m3_flagship_target_panel.csv", index=False, encoding="utf-8-sig")
    pt_df.to_csv(OUT_TAB / "m3_gse115978_patient_tme_profiles.csv", encoding="utf-8-sig")
    match_df.to_csv(OUT_TAB / "m3_gse115978_patient_target_audit.csv", index=False, encoding="utf-8-sig")
    imm_audit_df.to_csv(OUT_TAB / "m3_gse120575_immune_target_audit.csv", index=False, encoding="utf-8-sig")
    pt_imm_df.to_csv(OUT_TAB / "m3_gse120575_patient_immune_states.csv", index=False, encoding="utf-8-sig")

    print("[3/4] Rendering Figure 4 publication panels...")
    plot_fig4_patient_matching(pt_df, match_df, tme_pan)
    plot_fig4_immune_friendly_fire(imm_audit_df, stats_dict, panel_df)

    print("[4/4] MODULE 3 SUMMARY METRICS")
    print("=" * 78)
    print("GSE115978 Patient TME Subtypes (n=32):")
    print(pt_df["TME_Subtype"].value_counts().to_string())
    print("\nGSE120575 Human CD8+ T-Cell Median Detection Rate by Target Archetype:")
    print(imm_audit_df.groupby("archetype_group")[["cd8_det_frac", "cd8_mean_expr", "Tex_minus_Tem", "CD8_NR_minus_R"]].median().round(4).to_string())
    print("\nFlagship Dual-Benefit Targets with Highest Expression in Exhausted CD8Tex / ICB Non-Responders:")
    db_sub = imm_audit_df[imm_audit_df["gene"].isin(panel_df[panel_df["panel_group"] == "Dual_Benefit"]["gene"])].sort_values("CD8_NR_minus_R", ascending=False)
    print(db_sub[["gene", "cd8_det_frac", "cd8_Tem_expr", "cd8_Tex_expr", "CD8_Resp_expr", "CD8_NonResp_expr", "patient_R_vs_NR_p"]].head(10).to_string(index=False))
    print("\n[DONE] Module 3 outputs saved to:")
    print(f"  Tables:  {OUT_TAB}")
    print(f"  Figures: {OUT_FIG}")


if __name__ == "__main__":
    main()
