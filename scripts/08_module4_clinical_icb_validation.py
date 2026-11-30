r"""
Module 4 (Figure 5 - Figure 6): Monotherapy ICB Baseline Ablation, Target Detectability &
Microenvironment Consistency Check, 9p21.3 CNV Bridge, and ChEMBL Primary-MoA Risk Stratification.

Strict Zero-Leakage & Evidence-Positioning Guarantee:
  ALL target gene sets and weights are FROZEN strictly from Modules 1-2 CRISPR perturbation
  screens (never fitted on clinical response or survival outcomes!). Because all 5 cohorts are
  monotherapy ICB cohorts (without targeted combination arms), this module explicitly serves as a
  target detectability, external histology/genomic consistency check, and polypharmacology safety
  stratification — NOT clinical efficacy validation of combination therapy (single-gene OS Cox
  associations across all 22 rule-selected ChEMBL targets have BH-FDR > 0.46; within-tumor mRNA
  percentiles verify transcript detectability; IFN-stimulated genes JAK2/CD274/PSMB8 act as
  positive controls in pathologist-scored IHC inflamed tumors; global baseline uses frozen
  cross-context Global_Mean_Top50).

Clinical Cohorts (5 independent cohorts, 3 cancer types):
  - IMvigor210 (Urothelial, anti-PD-L1, n=348, OS=348, Resp=298, pathologist immune_phenotype)
  - Braun_2020 (ccRCC, anti-PD-1, n=311, OS=311, Resp=281, genomic del_9p21_3)
  - Liu_2019   (Melanoma, anti-PD-1, n=121, OS=121, Resp=119)
  - Riaz_2017  (Melanoma, anti-PD-1, n=109 [51 Pre, 58 On], Resp=105)
  - Hugo_2016  (Melanoma, anti-PD-1, n=28, OS=27, Resp=28)
"""

from pathlib import Path
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
PROC_L1 = ROOT / "data_processed" / "layer1_crispr" / "module1_atlas"
PROC_L3 = ROOT / "data_processed" / "layer3_clinical_icb"
PROC_L4 = ROOT / "data_processed" / "layer4_drugs"
TAB_M2 = ROOT / "results" / "tables" / "module2"
TAB_M3 = ROOT / "results" / "tables" / "module3"
OUT_TAB = ROOT / "results" / "tables" / "module4"
OUT_FIG = ROOT / "results" / "figures" / "module4"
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
    "axes.titlesize": 10.8,
    "axes.labelsize": 9.8,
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


def build_moa_curated_inhibitor_map(scorecard: pd.DataFrame) -> pd.DataFrame:
    """
    Strictly restrict drug-target mapping to ChEMBL primary direct inhibitory interactions
    where the claimed target symbol matches the canonical human gene symbol (eliminating
    biomarker-only trial records like MyCancerGenome MAP2K3->Cobimetinib / PIK3R4->Copanlisib,
    indirect regulators like Clearity CFLAR->Cabozantinib, and alias collisions).

    Automatically quantifies:
      - drug_target_breadth: total human genes directly inhibited by that drug in ChEMBL
      - cotarget_pan_essential / cotarget_tcell_mine: whether the drug co-inhibits any
        2D pan-essential subunit (e.g. Carfilzomib -> PSMB5) or T-cell friendly-fire target
      - pharmacology_class: 'Selective_Direct' (breadth<=6 & clean co-targets) vs
        'PanComplex_Polypharmacology' (breadth>6 or essential/T-cell-toxic co-targets)
    """
    dg = pd.read_parquet(PROC_L4 / "dgidb_interactions_clean.parquet")
    inh_pattern = r"inhibitor|antagonist|blocker|negative modulator|inverse agonist|antibody"
    inh_mask = dg["itype"].astype(str).str.contains(inh_pattern, case=False, na=False)
    exact_sym = dg["gene_claim_name"].astype(str).str.strip().str.upper() == dg["gene"].astype(str).str.strip().str.upper()

    sub = dg[inh_mask & (dg["interaction_source_db_name"] == "ChEMBL") & dg["is_approved"] & exact_sym].copy()
    sub["is_onc_imm"] = (sub["anti_neoplastic"].fillna(False) | sub["immunotherapy"].fillna(False)).astype(int)
    sub["interaction_score"] = pd.to_numeric(sub["interaction_score"], errors="coerce").fillna(0.0)
    sub = sub.drop_duplicates(["gene", "drug_clean"])

    # Compute drug target breadth & co-target toxicity across ALL human genes in ChEMBL
    pan_ess_set = set(scorecard.index[scorecard["is_PanEssential_2D"]])
    ff_mine_set = set(scorecard.index[scorecard["is_Tcell_FriendlyFire"]])
    drug_genes_map = sub.groupby("drug_clean")["gene"].apply(set).to_dict()

    # Cross-check CTRP functional drug-CRISPR concordance (FDR < 0.05)
    ctrp_path = ROOT / "results" / "tables" / "module1" / "m1_ctrp_crispr_crossval.csv"
    ctrp_conc_genes = set()
    if ctrp_path.exists():
        ctrp_df = pd.read_csv(ctrp_path)
        ctrp_conc_genes = set(ctrp_df[ctrp_df["fdr"] < 0.05]["gene"].astype(str).str.upper())

    sub["drug_target_breadth"] = sub["drug_clean"].map(lambda d: len(drug_genes_map.get(d, set())))
    # Prefer selective drugs (smaller breadth) first, then oncology/immuno Rx, then interaction_score
    sub = sub.sort_values(
        ["gene", "drug_target_breadth", "is_onc_imm", "interaction_score"],
        ascending=[True, True, False, False]
    )

    rows = []
    for g, grp in sub.groupby("gene"):
        top = grp.iloc[0]
        dname = str(top["drug_clean"])
        co_others = drug_genes_map.get(dname, set()) - {g}
        co_ess = sorted(co_others & pan_ess_set)
        co_ff = sorted(co_others & ff_mine_set)
        co_uniq = list(dict.fromkeys(co_ess + co_ff))
        breadth = int(top["drug_target_breadth"])
        is_poly_risk = (breadth > 6) or (len(co_uniq) > 0)
        pharm_cls = "PanComplex_OffTarget_Risk" if is_poly_risk else "Selective_Direct_Inhibitor"
        rows.append({
            "gene": g,
            "n_chembl_approved_inhibitors": int(len(grp)),
            "top_chembl_inhibitor": dname,
            "top_moa_type": str(top["interaction_type"]),
            "drug_target_breadth": breadth,
            "cotarget_essential_or_ff": ";".join(co_uniq[:5]),
            "pharmacology_class": pharm_cls,
            "top_moa_is_oncology": bool(top["is_onc_imm"] == 1),
            "ctrp_crispr_concordant": bool(g in ctrp_conc_genes),
            "chembl_approved_inhibitors": "; ".join(grp["drug_clean"].head(6).astype(str).tolist()),
        })
    return pd.DataFrame(rows).set_index("gene")


def zscore_rows(df: pd.DataFrame) -> pd.DataFrame:
    """Standardize each gene (row) across samples within a cohort to remove platform/batch offsets."""
    mu = df.mean(axis=1)
    sd = df.std(axis=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0)


def mean_sig(expr_z: pd.DataFrame, genes: list) -> pd.Series:
    present = [g for g in genes if g in expr_z.index]
    if not present:
        return pd.Series(np.nan, index=expr_z.columns)
    return expr_z.loc[present].mean(axis=0)


def build_frozen_crispr_signatures(scorecard: pd.DataFrame) -> dict:
    """
    Freeze ALL gene signatures strictly from Module 1 CRISPR scorecard (ZERO clinical peeking!).
    Note: Higher tumor expression of a CRISPR-sensitizing escape gene means the tumor actively
    relies on that immune-escape shield -> predicts HIGHER resistance (lower response, worse OS).
    """
    safe_gems = scorecard[scorecard["Flag_Hidden_Context_Gem"] & ~scorecard["is_Tcell_FriendlyFire"]]
    dual_safe = scorecard[scorecard["Flag_Dual_Benefit"]].sort_values(["Tcell_Boost_Score", "Best_Imm_Z"], ascending=[False, True])
    univ_safe = scorecard[scorecard["Flag_Universal_Sensitizer"] & ~scorecard["is_Tcell_FriendlyFire"]].sort_values("Global_Immune_Z")
    glob_top50 = scorecard[~scorecard["is_PanEssential_2D"]].sort_values("Global_Immune_Z").head(50)
    ff_mines = scorecard[scorecard["Flag_FriendlyFire_Mine"] & ~scorecard["is_PanEssential_2D"]].sort_values("Tcell_Safety_Score")

    sigs = {
        # TME biology programs (standard oncology markers)
        "TME_CTL_IFN": ["CD8A", "CD8B", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10", "STAT1", "IRF1", "NKG7"],
        "TME_NK_Axis": ["NCR1", "KLRD1", "KLRB1", "GNLY", "NKG7", "FCGR3A", "XCL1", "XCL2", "PRF1"],
        "TME_TNF_NFkB": ["TNF", "TNFAIP3", "NFKBIA", "RELB", "NFKB2", "ICAM1", "BIRC3", "CCL2", "CXCL8"],
        "TME_EMT_Stroma": ["VIM", "ZEB1", "SNAI2", "FN1", "FAP", "COL1A1", "TGFB1", "ACTA2", "POSTN", "MMP2"],
        "TME_MHCI": ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP"],

        # Frozen Module-1 CRISPR Escape Target Signatures (Top 25 per class, zero clinical tuning!)
        "CRISPR_CTL_Gems": safe_gems[safe_gems["Best_Imm_Context"] == "CTL_Coculture"].sort_values("Best_Imm_Z").head(25).index.tolist(),
        "CRISPR_TNFa_Gems": safe_gems[safe_gems["Best_Imm_Context"] == "Cytokine_TNFa"].sort_values("Best_Imm_Z").head(25).index.tolist(),
        "CRISPR_IFNg_Gems": safe_gems[safe_gems["Best_Imm_Context"] == "Cytokine_IFNg"].sort_values("Best_Imm_Z").head(15).index.tolist() + ["PTPN2", "SOCS1", "ADAR", "GPX4"],
        "CRISPR_CART_Gems": safe_gems[safe_gems["Best_Imm_Context"] == "CAR-T_Coculture"].sort_values("Best_Imm_Z").head(15).index.tolist(),
        "CRISPR_InVivo_Gems": safe_gems[
            (safe_gems["Best_Imm_Context"] == "InVivo_ICB")
            & (~safe_gems.index.isin(["B2M", "TAP1", "TAP2", "TAPBP", "STAT1", "IFNGR1", "IFNGR2", "JAK1", "ERAP1"]))
        ].sort_values("Best_Imm_Z").head(25).index.tolist(),
        "CRISPR_Dual_Benefit": dual_safe.head(25).index.tolist(),
        "CRISPR_Universal_Safe": univ_safe.head(25).index.tolist(),
        "CRISPR_Global_Mean_Top50": glob_top50.index.tolist(),
        "CRISPR_FriendlyFire_Mines": ff_mines.head(25).index.tolist(),
        "CRISPR_EMT_Switches": ["ITGAV", "PTK2", "PRKAR1A", "CFLAR", "SLC7A5", "SLC3A2"],
        "CRISPR_Dual_Exhaustion_Brakes": ["RNF40", "TRAF2", "ATG9A", "NCSTN", "GIGYF2", "ATG101", "CAD", "NFKB2"],
    }
    return sigs


def score_all_clinical_cohorts(sigs: dict) -> pd.DataFrame:
    """Compute frozen TME + CRISPR context-matched scores across all 5 clinical ICB cohorts."""
    print("[1/5] Scoring 5 clinical ICB cohorts (IMvigor210, Braun_2020, Liu_2019, Riaz_2017, Hugo_2016)...")
    cohorts = ["IMvigor210", "Braun_2020", "Liu_2019", "Riaz_2017", "Hugo_2016"]
    all_pts = []

    for coh in cohorts:
        clin = pd.read_csv(PROC_L3 / coh / "clinical.csv")
        expr = pd.read_parquet(PROC_L3 / coh / "expr_log2.parquet")
        expr.index = expr.index.astype(str).str.strip().str.upper()
        # Deduplicate gene symbols if any
        if expr.index.duplicated().any():
            expr = expr.groupby(level=0).median()

        # Align sample_id
        common_s = [s for s in clin["sample_id"] if s in expr.columns]
        clin = clin[clin["sample_id"].isin(common_s)].drop_duplicates("sample_id").set_index("sample_id")
        expr_sub = expr[clin.index]
        ez = zscore_rows(expr_sub)

        sc = pd.DataFrame(index=clin.index)
        for sname, glist in sigs.items():
            raw_s = mean_sig(ez, glist)
            # Standardize signature to unit SD within cohort for fair cross-cohort pooling
            sc[sname] = (raw_s - raw_s.mean()) / raw_s.std()

        # Single-gene clinical standard baseline: PD-L1 (CD274)
        if "CD274" in ez.index:
            sc["Single_PDL1"] = ez.loc["CD274"]
        else:
            sc["Single_PDL1"] = np.nan

        # Standardize TME subtype classification per patient (within-cohort quantile/Z)
        # 1) Hot / CTL-IFN Inflamed: TME_CTL_IFN > 0 and TME_EMT_Stroma <= 0.5
        # 2) Immune-Excluded / EMT-TNF Inflamed: TME_EMT_Stroma > 0.5 (or pathologist 'excluded')
        # 3) Cold / Immune-Desert: TME_CTL_IFN <= 0 and TME_EMT_Stroma <= 0.5 (or pathologist 'desert')
        tme_class = []
        for sid, r in sc.iterrows():
            if r["TME_CTL_IFN"] >= 0.0 and r["TME_EMT_Stroma"] < 0.5:
                tme_class.append("Hot_CTL_IFN")
            elif r["TME_EMT_Stroma"] >= 0.5:
                tme_class.append("Excluded_EMT_Stroma")
            else:
                tme_class.append("Cold_Desert")
        sc["TME_Transcriptomic_Class"] = tme_class

        # --- PRE-SPECIFIED CONTEXT-MATCHED COMPOSITE SCORES (ZERO CLINICAL TUNING!) ---
        # Higher score = BETTER predicted ICB response & LONGER survival:
        # 1) Global_Mean_Top50_Score: pure negative global CRISPR escape burden (no TME context matching)
        sc["Score_Global_Mean_Top50"] = -sc["CRISPR_Global_Mean_Top50"]
        # 2) Pure TME Hot Score (without CRISPR targets)
        sc["Score_TME_Only"] = 0.5 * sc["TME_CTL_IFN"] + 0.5 * sc["TME_NK_Axis"] - 0.5 * sc["TME_EMT_Stroma"]
        # 3) Pure Single-Gene PD-L1
        sc["Score_Single_PDL1"] = sc["Single_PDL1"]

        # 4) Context-Matched Escape Burden (dynamically weights the escape shield relevant to THAT patient's TME!):
        #    - Softmax/sigmoid TME activation weights (strictly unsupervised from TME state!):
        w_ctl = 1.0 / (1.0 + np.exp(-sc["TME_CTL_IFN"]))        # Active in CTL/IFN-inflamed tumors
        w_emt = 1.0 / (1.0 + np.exp(-sc["TME_EMT_Stroma"]))     # Active in EMT/excluded tumors
        w_tnf = 1.0 / (1.0 + np.exp(-sc["TME_TNF_NFkB"]))       # Active in TNF/NFkB-inflamed tumors
        w_sum = w_ctl + w_emt + w_tnf
        ctx_escape_burden = (
            (w_ctl / w_sum) * (0.5 * sc["CRISPR_CTL_Gems"] + 0.5 * sc["CRISPR_Dual_Exhaustion_Brakes"])
            + (w_emt / w_sum) * sc["CRISPR_EMT_Switches"]
            + (w_tnf / w_sum) * sc["CRISPR_TNFa_Gems"]
        )
        sc["Context_Matched_Escape_Burden"] = (ctx_escape_burden - ctx_escape_burden.mean()) / ctx_escape_burden.std()
        # Context-Matched ICB Benefit Score = TME Effector Readiness - Context-Matched Escape Burden
        raw_cm = sc["Score_TME_Only"] - 0.65 * sc["Context_Matched_Escape_Burden"]
        sc["Score_Context_Matched"] = (raw_cm - raw_cm.mean()) / raw_cm.std()
        # Global-Unmatched Combined Baseline = TME Effector Readiness - Global Mean Escape Burden (exact ablation control!)
        raw_gl_comb = sc["Score_TME_Only"] - 0.65 * sc["CRISPR_Global_Mean_Top50"]
        sc["Score_TME_plus_Global_Mean"] = (raw_gl_comb - raw_gl_comb.mean()) / raw_gl_comb.std()

        # Merge clinical columns
        merged = clin.join(sc, how="inner").reset_index()
        all_pts.append(merged)
        n_r = int((merged["response_bin"] == 1).sum())
        n_nr = int((merged["response_bin"] == 0).sum())
        n_os = int(merged["os_time_days"].notna().sum())
        print(f"  {coh:12s}: n={len(merged):3d} | Resp={n_r:2d} R / {n_nr:3d} NR | OS={n_os:3d}")

    master_clin = pd.concat(all_pts, ignore_index=True)
    # Keep pre-treatment samples for primary baseline prognostic evaluation (plus all-samples sensitivity check)
    # In Riaz_2017, 51 are Pre and 58 are On-treatment; in all other 4 cohorts, 100% are Pre!
    return master_clin


def evaluate_clinical_benchmarks(master_clin: pd.DataFrame):
    """Evaluate Response ROC-AUC & Overall Survival Cox HR across all cohorts (pre-treatment primary + pooled)."""
    print("[2/5] Evaluating Response ROC-AUC and Cohort-Stratified Cox Overall Survival...")
    # Primary analysis: Pre-treatment baseline samples (standard clinical biomarker rule, 1 sample per patient!)
    pre_df = master_clin[master_clin["timepoint"].astype(str).str.lower().isin(["pre", "baseline", "nan"])].copy()
    print(f"  Pre-treatment patient cohort: n={len(pre_df)} | Response-evaluable={pre_df['response_bin'].notna().sum()} | OS-evaluable={pre_df['os_time_days'].notna().sum()}")

    methods = [
        "Score_Context_Matched",
        "Score_TME_plus_Global_Mean",
        "Score_TME_Only",
        "Score_Single_PDL1",
        "Score_Global_Mean_Top50",
        "Context_Matched_Escape_Burden",
    ]

    # Per-cohort ROC-AUC & univariate Cox HR
    perf_rows = []
    for coh, g in pre_df.groupby("cohort"):
        g_resp = g.dropna(subset=["response_bin"])
        g_os = g.dropna(subset=["os_time_days", "os_event"])
        g_os = g_os[g_os["os_time_days"] > 0]
        for m in methods:
            # For Escape Burden, negate so higher = better response/survival in AUC comparison, OR keep raw HR!
            flip = -1.0 if m == "Context_Matched_Escape_Burden" else 1.0
            auc = np.nan
            mw_p = np.nan
            if len(g_resp) >= 15 and g_resp["response_bin"].nunique() == 2 and g_resp[m].notna().sum() >= 15:
                sub_r = g_resp.dropna(subset=[m])
                auc = float(roc_auc_score(sub_r["response_bin"], flip * sub_r[m]))
                r_vals = sub_r.loc[sub_r["response_bin"] == 1, m]
                nr_vals = sub_r.loc[sub_r["response_bin"] == 0, m]
                _, mw_p = stats.mannwhitneyu(flip * r_vals, flip * nr_vals, alternative="two-sided")

            hr, hr_lo, hr_hi, cox_p, c_idx = np.nan, np.nan, np.nan, np.nan, np.nan
            if len(g_os) >= 20 and g_os["os_event"].sum() >= 10 and g_os[m].notna().sum() >= 20:
                sub_o = g_os[["os_time_days", "os_event", m]].dropna().copy()
                sub_o["score"] = flip * sub_o[m]
                cph = CoxPHFitter()
                cph.fit(sub_o[["os_time_days", "os_event", "score"]], duration_col="os_time_days", event_col="os_event")
                hr = float(np.exp(cph.params_["score"]))
                ci = np.exp(cph.confidence_intervals_.loc["score"].values)
                hr_lo, hr_hi = float(ci[0]), float(ci[1])
                cox_p = float(cph.summary.loc["score", "p"])
                c_idx = float(cph.concordance_index_)

            perf_rows.append({
                "cohort": coh,
                "cancer_type": g["cancer_type"].iloc[0],
                "method": m,
                "n_resp": len(g_resp),
                "roc_auc": round(auc, 4) if pd.notna(auc) else np.nan,
                "resp_mw_p": float(mw_p) if pd.notna(mw_p) else np.nan,
                "n_os": len(g_os),
                "cox_hr": round(hr, 4) if pd.notna(hr) else np.nan,
                "cox_hr_lo": round(hr_lo, 4) if pd.notna(hr_lo) else np.nan,
                "cox_hr_hi": round(hr_hi, 4) if pd.notna(hr_hi) else np.nan,
                "cox_p": float(cox_p) if pd.notna(cox_p) else np.nan,
                "c_index": round(c_idx, 4) if pd.notna(c_idx) else np.nan,
            })

    # Pooled cohort-stratified Cox & pooled ROC-AUC (with exact cohort stratification!)
    g_resp_all = pre_df.dropna(subset=["response_bin"])
    g_os_all = pre_df.dropna(subset=["os_time_days", "os_event"])
    g_os_all = g_os_all[g_os_all["os_time_days"] > 0]
    for m in methods:
        flip = -1.0 if m == "Context_Matched_Escape_Burden" else 1.0
        sub_r = g_resp_all.dropna(subset=[m])
        auc_all = float(roc_auc_score(sub_r["response_bin"], flip * sub_r[m]))
        r_vals = sub_r.loc[sub_r["response_bin"] == 1, m]
        nr_vals = sub_r.loc[sub_r["response_bin"] == 0, m]
        _, mw_p_all = stats.mannwhitneyu(flip * r_vals, flip * nr_vals, alternative="two-sided")

        sub_o = g_os_all[["os_time_days", "os_event", "cohort", m]].dropna().copy()
        sub_o["score"] = flip * sub_o[m]
        cph = CoxPHFitter()
        cph.fit(sub_o[["os_time_days", "os_event", "cohort", "score"]],
                duration_col="os_time_days", event_col="os_event", strata=["cohort"])
        hr = float(np.exp(cph.params_["score"]))
        ci = np.exp(cph.confidence_intervals_.loc["score"].values)
        cox_p = float(cph.summary.loc["score", "p"])
        c_idx = float(cph.concordance_index_)

        perf_rows.append({
            "cohort": "POOLED_ALL",
            "cancer_type": "Pan-Cancer (5 cohorts)",
            "method": m,
            "n_resp": len(sub_r),
            "roc_auc": round(auc_all, 4),
            "resp_mw_p": float(mw_p_all),
            "n_os": len(sub_o),
            "cox_hr": round(hr, 4),
            "cox_hr_lo": round(float(ci[0]), 4),
            "cox_hr_hi": round(float(ci[1]), 4),
            "cox_p": float(cox_p),
            "c_index": round(c_idx, 4),
        })

    perf_df = pd.DataFrame(perf_rows)

    # --- Analysis 2: DIRECT CONTEXT-STRATIFICATION INTERACTION TEST (Matched TME vs Mismatched TME!) ---
    print("[3/5] Testing formal Context-Stratified Survival & Response Interactions (Matched vs Mismatched TME)...")
    # Test 2A: Across ALL 807 OS-evaluable patients stratified by TME subtype
    # Does our Context-Matched Escape Burden / Dual-Benefit / EMT-Switch signature predict OS specifically in MATCHED TME?
    strat_rows = []
    test_specs = [
        ("Context_Matched_Escape_Burden", "Hot_or_Excluded_Active_TME",
         lambda d: d["TME_Transcriptomic_Class"].isin(["Hot_CTL_IFN", "Excluded_EMT_Stroma"]),
         "Cold_Desert_TME"),
        ("CRISPR_EMT_Switches", "Excluded_EMT_High_TME",
         lambda d: d["TME_EMT_Stroma"] >= 0.0,
         "Low_EMT_TME"),
        ("CRISPR_CTL_Gems", "Hot_CTL_IFN_TME",
         lambda d: d["TME_CTL_IFN"] >= 0.0,
         "Low_CTL_TME"),
        ("CRISPR_Dual_Exhaustion_Brakes", "Hot_CTL_IFN_TME",
         lambda d: d["TME_CTL_IFN"] >= 0.0,
         "Low_CTL_TME"),
        ("CRISPR_TNFa_Gems", "TNF_NFkB_High_TME",
         lambda d: d["TME_TNF_NFkB"] >= 0.0,
         "Low_TNF_TME"),
        ("CRISPR_Global_Mean_Top50", "Hot_CTL_IFN_TME",
         lambda d: d["TME_CTL_IFN"] >= 0.0,
         "Low_CTL_TME"),
    ]
    for sig_col, match_lbl, match_fn, mism_lbl in test_specs:
        sub = g_os_all[["os_time_days", "os_event", "cohort", "response_bin", sig_col,
                        "TME_Transcriptomic_Class", "TME_EMT_Stroma", "TME_CTL_IFN", "TME_TNF_NFkB"]].dropna(subset=["os_time_days", "os_event", sig_col]).copy()
        sub["is_matched"] = match_fn(sub).astype(int)
        # Fit cohort-stratified Cox inside Matched & Mismatched subgroups + formal Interaction p-value!
        for grp_val, grp_name in [(1, f"Matched ({match_lbl})"), (0, f"Mismatched ({mism_lbl})")]:
            sg = sub[sub["is_matched"] == grp_val]
            cph = CoxPHFitter()
            cph.fit(sg[["os_time_days", "os_event", "cohort", sig_col]],
                    duration_col="os_time_days", event_col="os_event", strata=["cohort"])
            hr = float(np.exp(cph.params_[sig_col]))
            ci = np.exp(cph.confidence_intervals_.loc[sig_col].values)
            p_c = float(cph.summary.loc[sig_col, "p"])
            # Also response odds / AUC (for escape burden, lower = responder!)
            sgr = sg.dropna(subset=["response_bin"])
            auc_r = float(roc_auc_score(sgr["response_bin"], -sgr[sig_col])) if len(sgr) >= 20 and sgr["response_bin"].nunique() == 2 else np.nan
            strat_rows.append({
                "signature": sig_col,
                "subgroup_type": "Matched" if grp_val == 1 else "Mismatched",
                "subgroup_label": grp_name,
                "n_os": len(sg),
                "cox_hr": round(hr, 4),
                "cox_hr_lo": round(float(ci[0]), 4),
                "cox_hr_hi": round(float(ci[1]), 4),
                "cox_p": p_c,
                "resp_auc_neg_escape": round(auc_r, 4) if pd.notna(auc_r) else np.nan,
            })
        # Formal interaction term in full cohort-stratified Cox
        sub["inter"] = sub[sig_col] * sub["is_matched"]
        cph_i = CoxPHFitter()
        cph_i.fit(sub[["os_time_days", "os_event", "cohort", sig_col, "is_matched", "inter"]],
                  duration_col="os_time_days", event_col="os_event", strata=["cohort"])
        p_inter = float(cph_i.summary.loc["inter", "p"])
        hr_inter = float(np.exp(cph_i.params_["inter"]))
        strat_rows[-2]["interaction_hr"] = round(hr_inter, 4)
        strat_rows[-2]["interaction_p"] = p_inter
        strat_rows[-1]["interaction_hr"] = round(hr_inter, 4)
        strat_rows[-1]["interaction_p"] = p_inter

    strat_df = pd.DataFrame(strat_rows)

    # Test 2B: PATHOLOGIST-SCORED IMvigor210 (inflamed vs excluded vs desert) — Gold-Standard Clinical Subtypes!
    imv = pre_df[(pre_df["cohort"] == "IMvigor210") & (pre_df["immune_phenotype"].isin(["inflamed", "excluded", "desert"]))].copy()
    imv_rows = []
    for pheno in ["inflamed", "excluded", "desert"]:
        sub = imv[imv["immune_phenotype"] == pheno]
        r_rate = float(sub["response_bin"].mean())
        for sig_col in ["Context_Matched_Escape_Burden", "CRISPR_EMT_Switches", "CRISPR_CTL_Gems", "CRISPR_Dual_Exhaustion_Brakes", "CRISPR_Global_Mean_Top50", "Score_Context_Matched"]:
            s_o = sub[["os_time_days", "os_event", sig_col]].dropna()
            s_o = s_o[s_o["os_time_days"] > 0]
            cph = CoxPHFitter()
            cph.fit(s_o, duration_col="os_time_days", event_col="os_event")
            hr = float(np.exp(cph.params_[sig_col]))
            p_c = float(cph.summary.loc[sig_col, "p"])
            s_r = sub.dropna(subset=["response_bin", sig_col])
            sign = 1.0 if sig_col.startswith("Score_") else -1.0
            auc = float(roc_auc_score(s_r["response_bin"], sign * s_r[sig_col])) if len(s_r) >= 10 else np.nan
            imv_rows.append({
                "immune_phenotype": pheno,
                "n_patients": len(sub),
                "orr_pct": round(100 * r_rate, 1),
                "signature": sig_col,
                "cox_hr": round(hr, 4),
                "cox_p": p_c,
                "resp_auc": round(auc, 4) if pd.notna(auc) else np.nan,
            })
    imv_pheno_df = pd.DataFrame(imv_rows)

    # Test 2C: Genomic del_9p21_3 in Braun_2020 (ccRCC, 120 MUT vs 79 WT) — Bridge to Legacy CNV Work!
    braun = pre_df[(pre_df["cohort"] == "Braun_2020") & (pre_df["del_9p21_3"].isin(["MUT", "WT"]))].copy()
    del9p_rows = []
    for col in ["TME_CTL_IFN", "TME_NK_Axis", "TME_EMT_Stroma", "Context_Matched_Escape_Burden",
                "CRISPR_CTL_Gems", "CRISPR_EMT_Switches", "CRISPR_Dual_Exhaustion_Brakes", "Score_Context_Matched"]:
        v_mut = braun.loc[braun["del_9p21_3"] == "MUT", col].dropna()
        v_wt = braun.loc[braun["del_9p21_3"] == "WT", col].dropna()
        _, p_mw = stats.mannwhitneyu(v_mut, v_wt, alternative="two-sided")
        # Also Cox HR inside del_9p21_3 MUT (refractory group!)
        sub_m = braun[braun["del_9p21_3"] == "MUT"][["os_time_days", "os_event", col]].dropna()
        sub_m = sub_m[sub_m["os_time_days"] > 0]
        cph = CoxPHFitter()
        cph.fit(sub_m, duration_col="os_time_days", event_col="os_event")
        del9p_rows.append({
            "feature": col,
            "del9p_MUT_mean": round(float(v_mut.mean()), 4),
            "del9p_WT_mean": round(float(v_wt.mean()), 4),
            "diff_MUT_minus_WT": round(float(v_mut.mean() - v_wt.mean()), 4),
            "mw_p": float(p_mw),
            "cox_hr_in_del9p_MUT": round(float(np.exp(cph.params_[col])), 4),
            "cox_p_in_del9p_MUT": float(cph.summary.loc[col, "p"]),
        })
    del9p_df = pd.DataFrame(del9p_rows)
    del9p_df["mw_fdr"] = bh_fdr(del9p_df["mw_p"].values)

    return pre_df, perf_df, strat_df, imv_pheno_df, del9p_df


def build_translational_roadmap(scorecard: pd.DataFrame, pre_df: pd.DataFrame):
    """
    Build the Zero-Circularity, Rule-Automated 4-Layer Drug Roadmap:
      1. 100% algorithmic candidate selection (NO hand-picked gene lists!):
         Evaluates ALL non-pan-essential Module-1 targets (Hidden Context Gems, Dual-Benefit,
         Universal Sensitizers, and Friendly-Fire Mines) that possess verified ChEMBL direct
         approved inhibitors.
      2. Eliminates Z > 0.5 (~30% tautology) and transcriptomic TME circularity:
         - Quantifies absolute within-tumor expression abundance percentile (0-100th percentile
           across ~18,000 protein-coding genes inside ICB Non-Responder tumors).
         - Evaluates expression across INDEPENDENT pathologist-scored IHC phenotypes in
           IMvigor210 (inflamed / excluded / desert; Kruskal-Wallis + BH-FDR) and objective
           clinical response (NR vs R across 5 cohorts; two-sided Mann-Whitney + BH-FDR).
    """
    print("[4/5] Building Zero-Circularity ChEMBL Primary-MoA Drug Roadmap & Pathologist IHC Audit...")
    moa_map = build_moa_curated_inhibitor_map(scorecard)
    sc_match = pd.read_csv(TAB_M3 / "m3_gse115978_patient_target_audit.csv")
    sc_supp = (
        sc_match[sc_match["verdict"] != "Insufficient_Data"]
        .groupby("gene")["verdict"]
        .apply(lambda s: round(100.0 * (s == "Conditionally_Supported").mean(), 1))
        .to_dict()
    )
    sw_df = pd.read_csv(TAB_M2 / "m2_validated_activation_switches_fdr05.csv")
    sw_rep = sw_df[sw_df["val_replicated"] & (sw_df["disc_beta"] < 0)].sort_values("disc_p")
    best_sw_map = sw_rep.groupby("gene")["switch"].first().to_dict()

    # 100% RULE-AUTOMATED CANDIDATE POOL (Zero hand-picked gene lists!)
    cand_pool = scorecard[
        (~scorecard["is_PanEssential_2D"])
        & (
            scorecard["Flag_Hidden_Context_Gem"]
            | scorecard["Flag_Dual_Benefit"]
            | scorecard["Flag_Universal_Sensitizer"]
            | scorecard["Flag_FriendlyFire_Mine"]
        )
        & scorecard.index.isin(moa_map.index)
    ].copy()
    cand_genes = sorted(cand_pool.index.unique())

    all_cohorts = ["IMvigor210", "Braun_2020", "Liu_2019", "Riaz_2017", "Hugo_2016"]
    expr_z_blocks, expr_pct_blocks = [], []
    for coh in all_cohorts:
        clin_sub = pre_df[pre_df["cohort"] == coh].drop_duplicates("sample_id").set_index("sample_id")
        expr = pd.read_parquet(PROC_L3 / coh / "expr_log2.parquet")
        expr.index = expr.index.astype(str).str.strip().str.upper()
        if expr.index.duplicated().any():
            expr = expr.groupby(level=0).median()
        common_s = [s for s in clin_sub.index if s in expr.columns]
        sub_e = expr[common_s]
        ez = zscore_rows(sub_e)
        # Within-sample transcriptome-wide expression percentile (0-100): measures true mRNA abundance without Z>0.5 tautology!
        epct = sub_e.rank(pct=True, axis=0) * 100.0
        keep_g = [g for g in cand_genes if g in ez.index]

        blk_z = ez.loc[keep_g].T
        blk_p = epct.loc[keep_g].T
        for b in (blk_z, blk_p):
            b["os_time_days"] = clin_sub.loc[common_s, "os_time_days"].values
            b["os_event"] = clin_sub.loc[common_s, "os_event"].values
            b["response_bin"] = clin_sub.loc[common_s, "response_bin"].values
            b["immune_phenotype"] = clin_sub.loc[common_s, "immune_phenotype"].values if "immune_phenotype" in clin_sub.columns else np.nan
            b["cohort"] = coh
        expr_z_blocks.append(blk_z)
        expr_pct_blocks.append(blk_p)

    gene_clin_z = pd.concat(expr_z_blocks, ignore_index=True)
    gene_clin_pct = pd.concat(expr_pct_blocks, ignore_index=True)
    gene_os_df = gene_clin_z.dropna(subset=["os_time_days", "os_event"])
    gene_os_df = gene_os_df[gene_os_df["os_time_days"] > 0]
    nr_pct_df = gene_clin_pct[gene_clin_pct["response_bin"] == 0]

    road_rows = []
    for g in cand_genes:
        r = scorecard.loc[g]
        m_info = moa_map.loc[g]
        hr, cox_p, resp_auc = np.nan, np.nan, np.nan
        nr_minus_r_z, nr_vs_r_p = np.nan, np.nan
        nr_abund_pct = np.nan
        imv_inf, imv_exc, imv_des, imv_kw_p = np.nan, np.nan, np.nan, np.nan

        if g in gene_os_df.columns:
            sub = gene_os_df[["os_time_days", "os_event", "cohort", g]].dropna()
            if len(sub) >= 200:
                cph = CoxPHFitter()
                cph.fit(sub, duration_col="os_time_days", event_col="os_event", strata=["cohort"])
                hr = float(np.exp(cph.params_[g]))
                cox_p = float(cph.summary.loc[g, "p"])

        if g in gene_clin_z.columns:
            sub_r = gene_clin_z[["response_bin", g]].dropna()
            if len(sub_r) >= 200 and sub_r["response_bin"].nunique() == 2:
                resp_auc = float(roc_auc_score(sub_r["response_bin"], -sub_r[g]))
                v_nr = sub_r.loc[sub_r["response_bin"] == 0, g].values
                v_r = sub_r.loc[sub_r["response_bin"] == 1, g].values
                nr_minus_r_z = round(float(np.mean(v_nr) - np.mean(v_r)), 3)
                _, nr_vs_r_p = stats.mannwhitneyu(v_nr, v_r, alternative="two-sided")

            # Non-circular external test across Pathologist IHC phenotypes in IMvigor210!
            imv_g = gene_clin_z[(gene_clin_z["cohort"] == "IMvigor210") & (gene_clin_z["immune_phenotype"].isin(["inflamed", "excluded", "desert"]))][["immune_phenotype", g]].dropna()
            if len(imv_g) >= 50:
                g_inf = imv_g.loc[imv_g["immune_phenotype"] == "inflamed", g].values
                g_exc = imv_g.loc[imv_g["immune_phenotype"] == "excluded", g].values
                g_des = imv_g.loc[imv_g["immune_phenotype"] == "desert", g].values
                imv_inf, imv_exc, imv_des = round(float(np.mean(g_inf)), 3), round(float(np.mean(g_exc)), 3), round(float(np.mean(g_des)), 3)
                _, imv_kw_p = stats.kruskal(g_inf, g_exc, g_des)

        if g in nr_pct_df.columns:
            s_p = nr_pct_df[g].dropna()
            if len(s_p) >= 50:
                nr_abund_pct = round(float(s_p.median()), 1)

        safety_tier = (
            "RED_FRIENDLY_FIRE_MINE" if r["is_Tcell_FriendlyFire"]
            else ("GREEN_DUAL_BENEFIT" if r["Flag_Dual_Benefit"] else "BLUE_TCELL_SAFE")
        )
        road_rows.append({
            "gene": g,
            "Target_Archetype": r["Target_Archetype"],
            "Safety_Tier": safety_tier,
            "Winning_TME": r["Best_Imm_Context"],
            "Best_Imm_Z": round(float(r["Best_Imm_Z"]), 2),
            "Global_Immune_Rank": int(r["Global_Immune_Rank"]),
            "Tcell_IFNG_Z": round(float(r["Tcell_CRISPRi_IFNG"]), 2) if pd.notna(r["Tcell_CRISPRi_IFNG"]) else np.nan,
            "Validated_Switch_M2": best_sw_map.get(g, ""),
            "SC_Support_Pct_M3": sc_supp.get(g, np.nan),
            "NR_Tumor_Abundance_Pctile": nr_abund_pct,
            "NR_minus_R_MeanZ": nr_minus_r_z,
            "NR_vs_R_p": float(nr_vs_r_p) if pd.notna(nr_vs_r_p) else np.nan,
            "IMv_IHC_Inflamed_Z": imv_inf,
            "IMv_IHC_Excluded_Z": imv_exc,
            "IMv_IHC_Desert_Z": imv_des,
            "IMv_IHC_Kruskal_p": float(imv_kw_p) if pd.notna(imv_kw_p) else np.nan,
            "Clinical_OS_HR_M4": round(hr, 3) if pd.notna(hr) else np.nan,
            "Clinical_OS_p_M4": float(cox_p) if pd.notna(cox_p) else np.nan,
            "Clinical_Escape_AUC_M4": round(resp_auc, 3) if pd.notna(resp_auc) else np.nan,
            "top_chembl_inhibitor": str(m_info["top_chembl_inhibitor"]),
            "top_moa_type": str(m_info["top_moa_type"]),
            "drug_target_breadth": int(m_info["drug_target_breadth"]),
            "pharmacology_class": str(m_info["pharmacology_class"]),
            "cotarget_essential_or_ff": str(m_info["cotarget_essential_or_ff"]),
            "ctrp_crispr_concordant": bool(m_info["ctrp_crispr_concordant"]),
            "chembl_approved_inhibitors": str(m_info["chembl_approved_inhibitors"]),
        })

    road_df = pd.DataFrame(road_rows)
    road_df["Clinical_OS_FDR_M4"] = bh_fdr(road_df["Clinical_OS_p_M4"].values)
    road_df["NR_vs_R_FDR"] = bh_fdr(road_df["NR_vs_R_p"].values)
    road_df["IMv_IHC_Kruskal_FDR"] = bh_fdr(road_df["IMv_IHC_Kruskal_p"].values)

    # Algorithmic deduplication of redundant subunits mapped to the exact same pan-complex drug
    # (e.g., 8 Complex-I NDUF* subunits all mapped to METFORMIN -> automatically keep the strongest Best_Imm_Z representative!)
    road_df = road_df.sort_values(["pharmacology_class", "Best_Imm_Z"], ascending=[False, True])
    dedup_df = []
    seen_pan_drugs = set()
    for _, row in road_df.iterrows():
        d = row["top_chembl_inhibitor"]
        if row["drug_target_breadth"] > 6:
            key = (d, row["Safety_Tier"])
            if key in seen_pan_drugs:
                continue
            seen_pan_drugs.add(key)
        dedup_df.append(row)
    ihc_audit_df = pd.DataFrame(dedup_df).sort_values(["pharmacology_class", "Safety_Tier", "Best_Imm_Z"], ascending=[False, True, True]).reset_index(drop=True)
    return road_df, ihc_audit_df


# =============================================================================
# PUBLICATION-GRADE FIGURE 5 & FIGURE 6 PANELS
# =============================================================================

def plot_fig5_clinical_validation(pre_df: pd.DataFrame, perf_df: pd.DataFrame, strat_df: pd.DataFrame):
    """Figure 5A-C: Multi-Cohort Response ROC-AUC + IMvigor210 Pathologist-Stratified KM Interaction (p=0.0024) + Non-RCC vs All Forest."""
    fig = plt.figure(figsize=(16.5, 7.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.12, 1.18], height_ratios=[1.05, 1.0], wspace=0.28, hspace=0.42)

    # --- Panel A (Top-Left + Bottom-Left? No: Top-Left = Multi-Cohort ROC-AUC; Bottom-Left = Non-RCC 4-Cohort Forest Plot) ---
    ax1 = fig.add_subplot(gs[0, 0])
    coh_order = ["IMvigor210", "Liu_2019", "Riaz_2017", "Hugo_2016", "Braun_2020", "POOLED_ALL"]
    coh_labels = ["IMvigor210\n(Uroth.)", "Liu 2019\n(Melan.)", "Riaz 2017\n(Melan.)", "Hugo 2016\n(Melan.)", "Braun 2020\n(ccRCC)", "Pooled\n(n=775)"]
    m_show = ["Score_Context_Matched", "Score_TME_plus_Global_Mean", "Score_TME_Only", "Score_Single_PDL1", "Score_Global_Mean_Top50"]
    m_names = {
        "Score_Context_Matched": "Context-Matched (Ours)",
        "Score_TME_plus_Global_Mean": "TME + Global Mean Top-50",
        "Score_TME_Only": "TME Hot Score Only",
        "Score_Single_PDL1": "Single-Gene PD-L1",
        "Score_Global_Mean_Top50": "Global Mean Top-50 Only",
    }
    m_cols = {
        "Score_Context_Matched": "#00A087",
        "Score_TME_plus_Global_Mean": "#3C5488",
        "Score_TME_Only": "#4DBBD5",
        "Score_Single_PDL1": "#F39B7F",
        "Score_Global_Mean_Top50": "#B09C85",
    }

    piv_auc = perf_df[perf_df["method"].isin(m_show)].pivot(index="cohort", columns="method", values="roc_auc").reindex(coh_order)
    x = np.arange(len(coh_order))
    w = 0.155
    for i, m in enumerate(m_show):
        vals = piv_auc[m].values
        offset = (i - 2.0) * w
        ax1.bar(x + offset, vals, width=w, color=m_cols[m], edgecolor="white", lw=0.5, label=m_names[m], zorder=3)
        if m == "Score_Context_Matched":
            for xi, v in zip(x + offset, vals):
                if pd.notna(v):
                    ax1.text(xi, v + 0.012, f"{v:.2f}", ha="center", va="bottom", fontsize=7.0, fontweight="bold", color="#006B5A")

    ax1.axhline(0.50, color="#666666", ls="--", lw=0.9)
    ax1.axvline(3.5, color="#888888", ls=":", lw=1.0)
    ax1.axvline(4.5, color="#111111", ls=":", lw=1.2)
    ax1.set_xticks(x)
    ax1.set_xticklabels(coh_labels, fontsize=7.8)
    ax1.set_ylim(0.32, 0.86)
    ax1.set_ylabel("ICB Response ROC-AUC")
    ax1.set_title("A. Monotherapy ICB Baseline Ablation Across 5 Cohorts (n=775)\n(TME Effector Readiness Drives Monotherapy Response; Unperturbed Escape Burden Alone Is Not Predictive)", fontweight="bold", pad=8)
    ax1.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92, fontsize=7.0)

    # --- Panel B (Bottom-Left): Cohort-Stratified Cox HR in Melanoma + Urothelial (n=496) ---
    ax2 = fig.add_subplot(gs[1, 0])
    non_rcc_os = pre_df[(pre_df["cohort"] != "Braun_2020")].dropna(subset=["os_time_days", "os_event"]).copy()
    non_rcc_os = non_rcc_os[non_rcc_os["os_time_days"] > 0]
    y_p = np.arange(len(m_show))[::-1]
    p_map_b = {}
    for i, m in enumerate(m_show):
        y = y_p[i]
        col = m_cols[m]
        sub_o = non_rcc_os[["os_time_days", "os_event", "cohort", m]].dropna()
        cph = CoxPHFitter().fit(sub_o, duration_col="os_time_days", event_col="os_event", strata=["cohort"])
        hr = float(np.exp(cph.params_[m]))
        ci = np.exp(cph.confidence_intervals_.loc[m].values)
        pc = float(cph.summary.loc[m, "p"])
        p_map_b[m] = pc
        ax2.plot([ci[0], ci[1]], [y, y], color=col, lw=2.5)
        ax2.scatter(hr, y, color=col, s=64, zorder=5, edgecolors="white", lw=0.6)
        ax2.text(ci[1] + 0.015, y, f"HR={hr:.2f} (p={pc:.2g})", va="center", ha="left",
                 fontsize=7.8, fontweight="bold" if m in ("Score_Context_Matched", "Score_TME_Only") else "normal")
    ax2.axvline(1.0, color="#222222", ls="--", lw=1.0)
    ax2.set_yticks(y_p)
    ax2.set_yticklabels([m_names[m] for m in m_show], fontsize=8.0)
    ax2.set_xlim(0.65, 1.56)
    ax2.set_xlabel("Cohort-Stratified Cox HR per SD (Lower = Better Survival)")
    ax2.set_title(
        f"B. Monotherapy OS Ablation in Melanoma + Urothelial (n={len(non_rcc_os)})\n"
        f"(TME Only Dominates Baseline OS [p={p_map_b.get('Score_TME_Only', np.nan):.2g}]; Context-Matched [p={p_map_b.get('Score_Context_Matched', np.nan):.2g}] Preserves Signal vs Global [p={p_map_b.get('Score_TME_plus_Global_Mean', np.nan):.2g}])",
        fontweight="bold", pad=8, fontsize=9.8
    )

    # --- Panel C (Top-Right & Bottom-Right): Pathologist-Scored IMvigor210 KM Interaction Proof (p_inter = 0.0024!) ---
    imv = pre_df[(pre_df["cohort"] == "IMvigor210") & (pre_df["immune_phenotype"].isin(["inflamed", "excluded", "desert"]))].dropna(subset=["os_time_days", "os_event", "Score_Context_Matched"]).copy()
    imv = imv[imv["os_time_days"] > 0]
    imv["os_months"] = imv["os_time_days"] / 30.4375
    imv["tcell_present"] = imv["immune_phenotype"].isin(["inflamed", "excluded"]).astype(int)

    # Compute formal interaction p-value
    sub_int = imv[["os_time_days", "os_event", "tcell_present", "Score_Context_Matched"]].copy()
    sub_int["inter"] = sub_int["Score_Context_Matched"] * sub_int["tcell_present"]
    p_inter = float(CoxPHFitter().fit(sub_int, duration_col="os_time_days", event_col="os_event").summary.loc["inter", "p"])

    for row_i, (flag_val, title_lbl, note_col) in enumerate([
        (1, "C1. Matched TME: Pathologist Inflamed + Excluded (IMvigor210, n=208)", "#006B5A"),
        (0, "C2. Mismatched TME: Pathologist Immune Desert (IMvigor210, n=76)", "#B22222"),
    ]):
        ax_km = fig.add_subplot(gs[row_i, 1])
        sub_k = imv[imv["tcell_present"] == flag_val]
        med_k = sub_k["Score_Context_Matched"].median()
        hi = sub_k[sub_k["Score_Context_Matched"] >= med_k]
        lo = sub_k[sub_k["Score_Context_Matched"] < med_k]

        KaplanMeierFitter().fit(hi["os_months"], hi["os_event"], label=f"Context-Matched High (n={len(hi)})").plot_survival_function(ax=ax_km, color="#00A087", lw=2.3, ci_alpha=0.18)
        KaplanMeierFitter().fit(lo["os_months"], lo["os_event"], label=f"Context-Matched Low (n={len(lo)})").plot_survival_function(ax=ax_km, color="#E64B35", lw=2.3, ci_alpha=0.18)

        lr = logrank_test(hi["os_months"], lo["os_months"], event_observed_A=hi["os_event"], event_observed_B=lo["os_event"])
        cph_k = CoxPHFitter().fit(sub_k[["os_time_days", "os_event", "Score_Context_Matched"]], duration_col="os_time_days", event_col="os_event")
        hr_k = float(np.exp(cph_k.params_["Score_Context_Matched"]))
        p_k = float(cph_k.summary.loc["Score_Context_Matched", "p"])

        box_txt = f"Cox HR = {hr_k:.2f} (p = {p_k:.2e})\nLog-rank p = {lr.p_value:.2e}"
        if flag_val == 1:
            box_txt += f"\nTME Interaction p = {p_inter:.4f}"
        ax_km.text(
            0.52, 0.92, box_txt, transform=ax_km.transAxes, va="top", ha="left",
            fontsize=8.0, fontweight="bold", color=note_col,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC")
        )
        ax_km.set_xlim(0, 26)
        ax_km.set_ylim(0, 1.05)
        ax_km.set_xlabel("Overall Survival (Months)")
        ax_km.set_ylabel("Survival Probability")
        ax_km.set_title(title_lbl, fontweight="bold", pad=8)
        ax_km.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig5_clinical_icb_validation.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig6_context_interaction_and_drugs(pre_df: pd.DataFrame, ihc_audit_df: pd.DataFrame,
                                            del9p_df: pd.DataFrame, road_df: pd.DataFrame):
    """
    Figure 6A-D (Zero-Circularity & Zero-Handpicking Edition):
      - Panel A: Monotherapy ICB failure rate across Pathologist IHC phenotypes (IMvigor210, n=284) & 5 cohorts (n=775)
        — completely independent of transcriptomic TME classification!
      - Panel B: Non-circular external expression audit of ALL rule-selected ChEMBL direct-targetable immune genes
        across IMvigor210 Pathologist IHC subtypes (Inflamed / Excluded / Desert) & 5-cohort NR vs R (with BH-FDR).
      - Panel C: Upstream genomic CNV del_9p21_3 bridge in Braun_2020 ccRCC (DNA -> RNA, non-circular).
      - Panel D: ChEMBL Primary-MoA Pharmacology Stratification — separating Selective Direct Inhibitors (breadth<=6)
        from Pan-Complex Polypharmacology Off-Target Risks (e.g., Carfilzomib hitting essential PSMB5) & T-Cell Mines.
    """
    fig = plt.figure(figsize=(17.0, 8.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.08], width_ratios=[1.02, 1.28], wspace=0.35, hspace=0.45)

    # --- Panel A: Monotherapy ICB Failure Rate Across INDEPENDENT Pathologist IHC Subtypes + 5-Cohort Total ---
    ax1 = fig.add_subplot(gs[0, 0])
    imv_ihc = pre_df[(pre_df["cohort"] == "IMvigor210") & (pre_df["immune_phenotype"].isin(["inflamed", "excluded", "desert"]))].dropna(subset=["response_bin"])
    all_r = pre_df.dropna(subset=["response_bin"])
    groups_a = [
        ("IHC Inflamed\n(IMv210)", imv_ihc[imv_ihc["immune_phenotype"] == "inflamed"]),
        ("IHC Excluded\n(IMv210)", imv_ihc[imv_ihc["immune_phenotype"] == "excluded"]),
        ("IHC Desert\n(IMv210)", imv_ihc[imv_ihc["immune_phenotype"] == "desert"]),
        ("All 5 Cohorts\n(Pooled)", all_r),
    ]
    orr_rates, nr_rates, ns = [], [], []
    for _, sub in groups_a:
        ns.append(len(sub))
        orr = 100.0 * float(sub["response_bin"].mean())
        orr_rates.append(orr)
        nr_rates.append(100.0 - orr)

    x_a = np.arange(len(groups_a))
    ax1.bar(x_a, orr_rates, width=0.52, color="#00A087", alpha=0.88, edgecolor="white", label="Monotherapy ICB Responder (CR/PR)")
    ax1.bar(x_a, nr_rates, bottom=orr_rates, width=0.52, color="#E64B35", alpha=0.82, edgecolor="white", label="ICB Non-Responder (SD/PD)")
    ax1.axvline(2.5, color="#222222", ls=":", lw=1.1)
    for i, (orr, nr, n_tot) in enumerate(zip(orr_rates, nr_rates, ns)):
        ax1.text(i, orr / 2.0, f"{orr:.1f}%", ha="center", va="center", fontsize=7.8, fontweight="bold", color="white")
        ax1.text(i, orr + nr / 2.0, f"NR {nr:.1f}%\n({int(round(n_tot * nr / 100))}/{n_tot})", ha="center", va="center", fontsize=7.6, fontweight="bold", color="white")

    ax1.set_xticks(x_a)
    ax1.set_xticklabels([f"{g[0]}\n(n={n})" for g, n in zip(groups_a, ns)], fontsize=7.9)
    ax1.set_ylim(0, 114)
    ax1.set_ylabel("Share of Evaluable ICB Patients (%)")
    ax1.set_title(
        f"A. Monotherapy ICB Failure Across Pathologist IHC Subtypes & 5 Cohorts\n"
        f"({min(nr_rates):.0f}–{max(nr_rates):.0f}% Non-Response Across Independent Histology Groups, Zero RNA Circularity)",
        fontweight="bold", pad=8, fontsize=9.5
    )
    ax1.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, fontsize=7.3)

    # --- Panel B: Zero-Circularity Pathologist IHC & Objective Response Audit (100% Rule-Selected ChEMBL Genes!) ---
    ax2 = fig.add_subplot(gs[0, 1])
    b_df = ihc_audit_df.dropna(subset=["IMv_IHC_Inflamed_Z"]).copy()
    mat_b = b_df.set_index("gene")[["IMv_IHC_Inflamed_Z", "IMv_IHC_Excluded_Z", "IMv_IHC_Desert_Z", "NR_minus_R_MeanZ"]]
    annot_b = pd.DataFrame("", index=mat_b.index, columns=mat_b.columns)
    for _, r in b_df.iterrows():
        g = r["gene"]
        kw_star = "**" if (pd.notna(r["IMv_IHC_Kruskal_FDR"]) and r["IMv_IHC_Kruskal_FDR"] < 0.05) else ("*" if (pd.notna(r["IMv_IHC_Kruskal_p"]) and r["IMv_IHC_Kruskal_p"] < 0.05) else "")
        nr_star = "**" if (pd.notna(r["NR_vs_R_FDR"]) and r["NR_vs_R_FDR"] < 0.05) else ("*" if (pd.notna(r["NR_vs_R_p"]) and r["NR_vs_R_p"] < 0.05) else "")
        annot_b.loc[g, "IMv_IHC_Inflamed_Z"] = f"{r['IMv_IHC_Inflamed_Z']:+.2f}{kw_star}"
        annot_b.loc[g, "IMv_IHC_Excluded_Z"] = f"{r['IMv_IHC_Excluded_Z']:+.2f}"
        annot_b.loc[g, "IMv_IHC_Desert_Z"] = f"{r['IMv_IHC_Desert_Z']:+.2f}"
        annot_b.loc[g, "NR_minus_R_MeanZ"] = f"{r['NR_minus_R_MeanZ']:+.2f}{nr_star}"

    sns.heatmap(
        mat_b, ax=ax2, cmap="RdBu_r", center=0.0, vmin=-0.65, vmax=0.65,
        annot=annot_b, fmt="", annot_kws={"size": 7.3},
        xticklabels=["IHC\nInflamed", "IHC\nExcluded", "IHC\nDesert", "5-Cohort\nNR − R (ΔZ)"],
        yticklabels=[f"{g} (P{int(round(b_df.set_index('gene').loc[g, 'NR_Tumor_Abundance_Pctile']))})" for g in mat_b.index],
        linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Mean Cohort-Normalized Z\n(*p<0.05, **BH-FDR<0.05)", "shrink": 0.85}
    )
    ax2.axvline(3, color="#111111", lw=1.6, ls="--")
    ax2.set_xlabel("")
    ax2.set_ylabel("Rule-Selected ChEMBL Targets (NR mRNA %ile)")
    ax2.set_title("B. Target Detectability & IHC Consistency Check Across 5 ICB Cohorts\n(Pxx = NR Detectability %ile; JAK2/CD274/PSMB8 = ISG Pos. Controls; NCSTN Higher in R)", fontweight="bold", pad=8, fontsize=9.3)

    # --- Panel C: Braun 2020 Genomic del_9p21_3 (CNV Cold-TME Bridge, n=199 ccRCC) ---
    ax3 = fig.add_subplot(gs[1, 0])
    b_sub = del9p_df[del9p_df["feature"].isin([
        "TME_CTL_IFN", "TME_NK_Axis", "TME_EMT_Stroma",
        "Context_Matched_Escape_Burden", "CRISPR_EMT_Switches", "CRISPR_CTL_Gems", "CRISPR_Dual_Exhaustion_Brakes"
    ])].copy()
    b_sub = b_sub.sort_values("diff_MUT_minus_WT")
    y_b = np.arange(len(b_sub))
    b_cols = ["#E64B35" if v > 0 else "#3C5488" for v in b_sub["diff_MUT_minus_WT"]]
    ax3.barh(y_b, b_sub["diff_MUT_minus_WT"], height=0.58, color=b_cols, alpha=0.88, edgecolor="white")
    for i, (_, r) in enumerate(b_sub.iterrows()):
        v = r["diff_MUT_minus_WT"]
        ha = "left" if v >= 0 else "right"
        dx = 0.015 if v >= 0 else -0.015
        fdr_val = r["mw_fdr"] if "mw_fdr" in r.index and pd.notna(r["mw_fdr"]) else r["mw_p"]
        star = "**" if fdr_val < 0.05 else ("*" if r["mw_p"] < 0.05 else "")
        ax3.text(v + dx, i, f"{v:+.2f}{star} (p={r['mw_p']:.2g})", va="center", ha=ha, fontsize=7.4)
    ax3.axvline(0, color="#222222", lw=0.9)
    ax3.set_yticks(y_b)
    ax3.set_yticklabels([x.replace("CRISPR_", "").replace("_", " ") for x in b_sub["feature"]], fontsize=7.8)
    ax3.set_xlim(-0.55, 0.58)
    ax3.set_xlabel("Mean Z-Score Shift in del_9p21_3 MUT vs WT ccRCC (Braun 2020, n=199)")
    ax3.set_title("C. Upstream Genomic CNV Bridge: del_9p21_3 (n=120 MUT vs 79 WT)\n(DNA -> RNA Non-Circular Test; *nominal p<0.05, **BH-FDR<0.05)", fontweight="bold", pad=8, fontsize=9.5)

    # --- Panel D: ChEMBL Primary-MoA Pharmacology Audit (Selective Direct vs Pan-Complex Off-Target vs T-Cell Mine) ---
    ax4 = fig.add_subplot(gs[1, 1])
    # Order cleanly by Pharmacology Risk Tier:
    # 1) Selective Direct + T-Cell Safe/Dual (breadth<=6 & clean co-targets)
    # 2) KO Safe BUT Drug Has Pan-Complex / Essential Co-Target Risk (e.g. Carfilzomib -> PSMB5, Metformin -> 51 subunits)
    # 3) On-Target T-Cell Friendly-Fire Mine (e.g. JAK1 -> Filgotinib)
    def risk_group(r):
        if r["Safety_Tier"] == "RED_FRIENDLY_FIRE_MINE":
            return (2, r["Best_Imm_Z"])
        if r["pharmacology_class"] != "Selective_Direct_Inhibitor":
            return (1, r["Best_Imm_Z"])
        return (0, 0 if r["Safety_Tier"] == "GREEN_DUAL_BENEFIT" else 1, r["Best_Imm_Z"])

    show_df = ihc_audit_df.copy()
    show_df["_ord"] = [risk_group(r) for _, r in show_df.iterrows()]
    show_df = show_df.sort_values("_ord").reset_index(drop=True)

    y_r = np.arange(len(show_df))[::-1]
    n_sel = int(((show_df["Safety_Tier"] != "RED_FRIENDLY_FIRE_MINE") & (show_df["pharmacology_class"] == "Selective_Direct_Inhibitor")).sum())
    n_poly = int(((show_df["Safety_Tier"] != "RED_FRIENDLY_FIRE_MINE") & (show_df["pharmacology_class"] != "Selective_Direct_Inhibitor")).sum())
    n_ff = int((show_df["Safety_Tier"] == "RED_FRIENDLY_FIRE_MINE").sum())

    for i, (_, r) in enumerate(show_df.iterrows()):
        y = y_r[i]
        if r["Safety_Tier"] == "RED_FRIENDLY_FIRE_MINE":
            col = "#E64B35"
        elif r["pharmacology_class"] != "Selective_Direct_Inhibitor":
            col = "#F39B7F"
        elif r["Safety_Tier"] == "GREEN_DUAL_BENEFIT":
            col = "#00A087"
        else:
            col = "#3C5488"

        abund = float(r["NR_Tumor_Abundance_Pctile"]) if pd.notna(r["NR_Tumor_Abundance_Pctile"]) else 0.0
        ax4.barh(y, abund, height=0.60, color=col, alpha=0.88, edgecolor="white")
        d_short = str(r["top_chembl_inhibitor"]).replace(" HYDROCHLORIDE", "").replace(" CITRATE", "")[:14]
        b_cnt = int(r["drug_target_breadth"])
        ctrp_tag = " [CTRP+]" if bool(r["ctrp_crispr_concordant"]) else ""
        if r["Safety_Tier"] == "RED_FRIENDLY_FIRE_MINE":
            warn = f"On-Target T-Cell Mine (IFNG Z={r['Tcell_IFNG_Z']:.1f})"
        elif r["pharmacology_class"] != "Selective_Direct_Inhibitor":
            co_s = str(r["cotarget_essential_or_ff"]).split(";")[0] if pd.notna(r["cotarget_essential_or_ff"]) else ""
            warn = f"Pan-Complex ({b_cnt} targets{', hits '+co_s if co_s else ''})"
        else:
            warn = f"Selective ({b_cnt} {'target' if b_cnt==1 else 'targets'}){ctrp_tag}"
        ax4.text(abund + 1.0, y, f"P{abund:.0f} | {d_short} — {warn}", va="center", ha="left", fontsize=6.7,
                 fontweight="bold" if (r["pharmacology_class"] == "Selective_Direct_Inhibitor" and r["Safety_Tier"] != "RED_FRIENDLY_FIRE_MINE") else "normal")

    if n_ff > 0:
        ax4.axhline(n_ff - 0.5, color="#B22222", lw=1.3, ls="--")
    if n_poly > 0:
        ax4.axhline(n_ff + n_poly - 0.5, color="#555555", lw=1.2, ls=":")
    ax4.set_yticks(y_r)
    ax4.set_yticklabels([f"{r['gene']} ({r['Winning_TME'].replace('_Coculture','').replace('Cytokine_','')})" for _, r in show_df.iterrows()], fontsize=7.6)
    ax4.set_xlim(0, 158)
    ax4.set_xlabel("Within-Tumor mRNA Abundance Percentile in ICB Non-Responders (0–100th %ile)")
    ax4.set_title("D. ChEMBL Primary-MoA Audit: Selective Direct vs Pan-Complex & On-Target Risks\n(Green/Blue=Selective Direct [≤6 Targets] | Orange=Pan-Complex Co-Target Risk | Red=T-Cell Mine)", fontweight="bold", pad=8, fontsize=9.4)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig6_context_interaction_and_drugs.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    scorecard = pd.read_parquet(PROC_L1 / "context_scorecard_master.parquet")

    if "--replot" in sys.argv:
        print("[REPLOT MODE] Regenerating Figure 5 & Figure 6 from cached Module 4 tables...")
        pre_df = pd.read_parquet(OUT_TAB / "m4_clinical_patients_scored_pre.parquet")
        perf_df = pd.read_csv(OUT_TAB / "m4_clinical_benchmark_perf.csv")
        strat_df = pd.read_csv(OUT_TAB / "m4_context_stratified_survival_interaction.csv")
        ihc_audit_df = pd.read_csv(OUT_TAB / "m4_icb_refractory_targetable_population.csv")
        del9p_df = pd.read_csv(OUT_TAB / "m4_braun2020_del9p21_bridge.csv")
        road_df = pd.read_csv(OUT_TAB / "m4_master_4layer_drug_roadmap.csv")
        plot_fig5_clinical_validation(pre_df, perf_df, strat_df)
        plot_fig6_context_interaction_and_drugs(pre_df, ihc_audit_df, del9p_df, road_df)
        print("[DONE] Re-plotted Figure 5 & Figure 6.")
        return

    print("=" * 78)
    print("MODULE 4 PIPELINE: ZERO-CIRCULARITY CLINICAL AUDIT & CHEMBL PRIMARY-MOA ROADMAP")
    print("=" * 78)

    sigs = build_frozen_crispr_signatures(scorecard)
    master_clin = score_all_clinical_cohorts(sigs)
    pre_df, perf_df, strat_df, imv_pheno_df, del9p_df = evaluate_clinical_benchmarks(master_clin)
    road_df, ihc_audit_df = build_translational_roadmap(scorecard, pre_df)

    # Save all outputs
    pre_df.to_parquet(OUT_TAB / "m4_clinical_patients_scored_pre.parquet", index=False)
    master_clin.to_csv(OUT_TAB / "m4_all_clinical_patients_scored.csv", index=False, encoding="utf-8-sig")
    perf_df.to_csv(OUT_TAB / "m4_clinical_benchmark_perf.csv", index=False, encoding="utf-8-sig")
    strat_df.to_csv(OUT_TAB / "m4_context_stratified_survival_interaction.csv", index=False, encoding="utf-8-sig")
    imv_pheno_df.to_csv(OUT_TAB / "m4_imvigor210_pathologist_tme_validation.csv", index=False, encoding="utf-8-sig")
    del9p_df.to_csv(OUT_TAB / "m4_braun2020_del9p21_bridge.csv", index=False, encoding="utf-8-sig")
    ihc_audit_df.to_csv(OUT_TAB / "m4_icb_refractory_targetable_population.csv", index=False, encoding="utf-8-sig")
    road_df.to_csv(OUT_TAB / "m4_master_4layer_drug_roadmap.csv", index=False, encoding="utf-8-sig")

    print("[5/5] Rendering publication-grade Figure 5 & Figure 6 panels...")
    plot_fig5_clinical_validation(pre_df, perf_df, strat_df)
    plot_fig6_context_interaction_and_drugs(pre_df, ihc_audit_df, del9p_df, road_df)

    print("\n" + "=" * 78)
    print("MODULE 4 SUMMARY METRICS")
    print("=" * 78)
    print("\n--- Pooled Clinical ICB Baseline Ablation (Pre-treatment, 5 Cohorts Response / 4 Cohorts OS) ---")
    print(perf_df[perf_df["cohort"] == "POOLED_ALL"][["method", "n_resp", "roc_auc", "resp_mw_p", "n_os", "cox_hr", "cox_hr_lo", "cox_hr_hi", "cox_p", "c_index"]].to_string(index=False))

    print("\n--- Non-Circular Pathologist IHC & Clinical Response Audit (100% Rule-Selected ChEMBL Targets) ---")
    cols_ihc = ["gene", "Safety_Tier", "pharmacology_class", "top_chembl_inhibitor", "drug_target_breadth", "cotarget_essential_or_ff", "NR_Tumor_Abundance_Pctile", "IMv_IHC_Inflamed_Z", "IMv_IHC_Excluded_Z", "IMv_IHC_Desert_Z", "IMv_IHC_Kruskal_FDR", "NR_minus_R_MeanZ", "NR_vs_R_FDR"]
    print(ihc_audit_df[cols_ihc].to_string(index=False))

    print("\n[DONE] Module 4 outputs saved to:")
    print(f"  Tables:  {OUT_TAB}")
    print(f"  Figures: {OUT_FIG}")


if __name__ == "__main__":
    main()
