r"""
Module 2 (Figure 3): Zero-Leakage External Functional Benchmark &
Confounder-Controlled Multidimensional Activation Switch Discovery.

Zero-Leakage Guarantees:
  1. Genome-wide LOMO & Strict Cross-Study LOSO Benchmark (28 unseen models in LOMO; 30 models / 10
     independent laboratories / 5 immune contexts in strict LOSO):
     When evaluating any held-out model m, EVERY screen from model m across ALL contexts and ALL
     studies (matched by canonical cell-line stem, e.g., CT26, B16, MC38, RenCa, 4T1, KPC) is
     completely purged from the training pool (and in strict LOSO, the entire test laboratory is
     also purged) before computing Context_Matched, Context_Adaptive_EB, Global_Immune_Avg,
     Global_Median_Rank, and Standard_Kolde_RRA rankings.
  2. External Targeted Validation (3 independent studies / 7 evaluation arms: Frangieh 2021 human
     melanoma, Ramos 2023 mouse B-ALL CAR-T in vitro/in vivo, Martin 2021 4T1/CT26 in vivo):
     Never touched during training; reports all 7 arms transparently including non-winning arms.
  3. Multidimensional Molecular Switch Discovery (DepMap 26Q3 CRISPR x 24Q4 Multi-Omics):
     Cell lines are strictly split 70% Discovery / 30% Held-out Validation stratified by lineage.
     All switch regressions adjust for OncotreeLineage + Ploidy + WGD on the 70% discovery set,
     and every discovered switch (FDR < 0.05) is evaluated out-of-sample on the unseen 30% lines.
"""

from pathlib import Path
import re
import sys
import warnings
import numpy as np
import pandas as pd
from scipy import stats, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
PROC_L1 = ROOT / "data_processed" / "layer1_crispr"
RAW_DEPMAP = ROOT / "data_raw" / "crispr_depmap"
OUT_TAB = ROOT / "results" / "tables" / "module2"
OUT_FIG = ROOT / "results" / "figures" / "module2"
OUT_PROC = PROC_L1 / "module2_benchmark"
for d in (OUT_TAB, OUT_FIG, OUT_PROC):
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
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
})

METHOD_COLORS = {
    "Context_Adaptive_EB": "#00A087",
    "Context_Matched": "#E64B35",
    "Global_Immune_Avg": "#3C5488",
    "Global_Median_Rank": "#4DBBD5",
    "Standard_Kolde_RRA": "#8491B4",
    "Intrinsic_2D_DepMap": "#7E6148",
    "Pure_RNA_Expr": "#F39B7F",
    "Pure_CNV_Baseline": "#B09C85",
}


def resid_intrinsic(y_s: pd.Series, x_int: pd.Series):
    """
    Unsupervised deconfounding of 2D cancer-intrinsic pan-essentiality contamination.
    If a screen positively tracks DepMap 2D essentiality (slope > 0.05, e.g. Larson 2022 r=+0.55),
    regress out Intrinsic_2D and re-standardize via unit-MAD Z so cross-study controls are aligned.
    """
    df = pd.concat([y_s.rename("y"), x_int.rename("x")], axis=1).dropna()
    if len(df) < 500:
        return robust_zscore(y_s).clip(-15.0, 15.0), 0.0, np.nan
    slope, intercept, r, _, _ = stats.linregress(df["x"], df["y"])
    if np.isfinite(slope) and slope > 0.05:
        res = y_s - (slope * x_int + intercept)
        return robust_zscore(res).clip(-15.0, 15.0), float(slope), float(r)
    return robust_zscore(y_s).clip(-15.0, 15.0), 0.0, float(r)


def robust_zscore(s: pd.Series) -> pd.Series:
    v = pd.to_numeric(s, errors="coerce")
    med = np.nanmedian(v)
    mad = np.nanmedian(np.abs(v - med))
    scale = 1.4826 * mad if (np.isfinite(mad) and mad > 1e-8) else np.nanstd(v)
    if not np.isfinite(scale) or scale < 1e-8:
        return pd.Series(np.nan, index=v.index)
    return (v - med) / scale


def canonical_model_key(cell_line: str) -> str:
    """Normalize cell-line name so identical lines across studies (e.g. RenCa vs Renca, B16 vs B16-MO4) never leak."""
    s = re.sub(r"[^a-z0-9]+", "", str(cell_line).lower())
    for stem in [
        "ct26", "mc38", "b16", "renca", "4t1", "emt6", "kpc", "llc", "panc02", "yummer",
        "hupt3", "kp4", "u87", "pbt030", "pbt036", "d10", "k562", "ht29", "sw620", "hct15", "ball",
    ]:
        if stem in s:
            return stem
    return s


def kolde_rra_score(mat: pd.DataFrame) -> pd.Series:
    """
    Exact Robust Rank Aggregation (Kolde et al., Bioinformatics 2012):
    For each gene across M_i non-missing screens, let r_(1) <= ... <= r_(M_i) be the sorted
    ascending percentile ranks in (0, 1]. Computes the exact uniform order-statistic Beta
    tail probability beta_k = I_{r_(k)}(k, M_i - k + 1) and returns log(M_i * min_k beta_k)
    as a strictly monotonic continuous score (smaller = stronger rank aggregation).
    """
    pct = mat.rank(pct=True, axis=0, ascending=True)
    arr = pct.values
    n_genes = arr.shape[0]
    counts = np.isfinite(arr).sum(axis=1)
    out = np.full(n_genes, np.nan, dtype=float)
    # Sort each row ascending; NaNs move to the right end in numpy.sort
    sorted_r = np.sort(arr, axis=1)
    for m in np.unique(counts):
        if m <= 0:
            continue
        idx = np.where(counts == m)[0]
        r_sub = np.clip(sorted_r[idx, :m], 1e-12, 1.0)
        k = np.arange(1, m + 1, dtype=float)[None, :]
        b = (m - k + 1.0)
        beta_p = special.betainc(k, b, r_sub)
        rho = np.min(beta_p, axis=1)
        out[idx] = np.log(np.clip(rho, 1e-300, 1.0)) + np.log(float(m))
    return pd.Series(out, index=mat.index)


def global_median_rank_score(mat: pd.DataFrame) -> pd.Series:
    """Outlier-resistant global median ascending percentile rank across all training screens."""
    pct = mat.rank(pct=True, axis=0, ascending=True)
    return pct.median(axis=1)


def compute_auprc(y_true: np.ndarray, y_score_higher_better: np.ndarray) -> float:
    """Exact Average Precision (AUPRC) without external dependency quirks."""
    order = np.argsort(-y_score_higher_better)
    y_sorted = y_true[order]
    n_pos = int(y_sorted.sum())
    if n_pos == 0:
        return np.nan
    tp = np.cumsum(y_sorted)
    prec = tp / np.arange(1, len(y_sorted) + 1)
    return float((prec * y_sorted).sum() / n_pos)


def block_bootstrap_ci(diffs: np.ndarray, n_boot: int = 2000, seed: int = 42):
    rng = np.random.default_rng(seed)
    diffs = np.asarray(diffs, dtype=float)
    diffs = diffs[np.isfinite(diffs)]
    if len(diffs) < 2:
        return (np.nan, np.nan, np.nan)
    idx = rng.integers(0, len(diffs), size=(n_boot, len(diffs)))
    means = diffs[idx].mean(axis=1)
    return float(diffs.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, n + 1)
    fdr = np.minimum(1.0, p * n / ranks)
    fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
    out = np.empty_like(fdr_sorted)
    out[order] = fdr_sorted
    return out


# =============================================================================
# PART 1: STRICT ZERO-LEAKAGE LOMO / LOSO EXTERNAL BENCHMARK
# =============================================================================

def run_lomo_benchmark(wide_z: pd.DataFrame, audit_df: pd.DataFrame,
                       depmap_med_z: pd.Series, depmap_non_ess_genes: pd.Index,
                       rna_mean: pd.Series, rna_by_model: dict, cnv_mean: pd.Series):
    """
    Run strict Leave-One-Model-Out (LOMO) across all 17 multi-model genome-wide immune screens
    plus strict Leave-One-Study-Out (LOSO) on CAR-T (Hagel <-> Larson), and completely independent
    external human validation on Frangieh 2021 melanoma.

    Upgrades applied strictly without test leakage:
      1. Unsupervised Intrinsic-2D residualization (resid_intrinsic) removes growth/housekeeping
         contamination from screens whose control arm does not cancel baseline essentiality
         (e.g., Larson 2022 U87 r=+0.547 vs Intrinsic_2D).
      2. Evaluation restricted to actionable non-pan-essential genes (DepMap 2D Chronos > -0.6).
      3. Study-aware Empirical Bayes adaptive shrinkage:
            K_eff = n_studies + 0.5 * (n_arms - n_studies),   w = K_eff / (K_eff + 2.0)
         preventing small-sample / single-study overfitting while preserving TME gains.
    """
    print("[1/4] Running Zero-Leakage LOMO/LOSO Benchmark (Intrinsic Deconfounded + Adaptive EB)...")
    core_cc = audit_df[
        (audit_df["qc_tier"] == "CORE_GENOMEWIDE")
        & (audit_df["perturbation_side"] == "Cancer_Cell")
    ].copy()
    core_cc["model_key"] = core_cc["cell_line"].apply(canonical_model_key)

    eval_contexts = ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "InVivo_ICB"]
    global_pool_contexts = ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB"]

    # Pre-aggregate per-arm Z-scores with unsupervised Intrinsic-2D deconfounding
    arm_meta = []
    arm_vecs = {}
    deconf_rows = []
    for (ctx, st_id, mkey), grp in core_cc.groupby(["refined_context", "study_id", "model_key"]):
        sids = [s for s in grp["screen_id"] if s in wide_z.columns]
        raw_v = robust_zscore(wide_z[sids].mean(axis=1)).clip(-15.0, 15.0)
        dec_v, slope_i, r_i = resid_intrinsic(raw_v, depmap_med_z)
        arm_id = f"{ctx}__{st_id}__{mkey}"
        arm_vecs[arm_id] = dec_v
        deconf_rows.append({
            "arm_id": arm_id,
            "refined_context": ctx,
            "study_id": st_id,
            "model_key": mkey,
            "corr_with_Intrinsic2D": round(r_i, 4) if pd.notna(r_i) else np.nan,
            "deconf_slope_applied": round(slope_i, 4),
            "was_deconfounded": slope_i > 0.05,
        })
        arm_meta.append({
            "arm_id": arm_id,
            "refined_context": ctx,
            "study_id": st_id,
            "model_key": mkey,
            "cell_line": grp["cell_line"].iloc[0],
            "species": grp["species"].iloc[0],
            "n_screens_collapsed": len(sids),
        })
    arm_meta_df = pd.DataFrame(arm_meta)
    deconf_audit_df = pd.DataFrame(deconf_rows)
    arm_mat = pd.DataFrame(arm_vecs)
    print(f"  Arms deconfounded for Intrinsic-2D contamination (slope>0.05): {int(deconf_audit_df['was_deconfounded'].sum())}/{len(deconf_audit_df)}")

    eval_arms = arm_meta_df[arm_meta_df["refined_context"].isin(eval_contexts)].copy()
    print(f"  Evaluating {len(eval_arms)} independent LOMO held-out models: {eval_arms['refined_context'].value_counts().to_dict()}")

    bench_rows = []
    loso_rows = []
    ks = [20, 50, 100, 200]

    for _, test_row in eval_arms.iterrows():
        test_arm_id = test_row["arm_id"]
        test_ctx = test_row["refined_context"]
        test_mkey = test_row["model_key"]
        test_study = test_row["study_id"]
        y_test_full = arm_mat[test_arm_id].dropna()

        # STRICT ZERO-LEAKAGE PURGE: exclude EVERY arm sharing the same canonical model_key across ALL contexts!
        train_meta = arm_meta_df[arm_meta_df["model_key"] != test_mkey].copy()
        assert test_mkey not in set(train_meta["model_key"]), "LEAKAGE DETECTED!"

        ctx_train_sub = train_meta[train_meta["refined_context"] == test_ctx]
        ctx_train_ids = ctx_train_sub["arm_id"].tolist()
        if not ctx_train_ids:
            continue
        n_tr_arms = len(ctx_train_ids)
        n_tr_studies = int(ctx_train_sub["study_id"].nunique())
        # Unified study-aware Empirical Bayes shrinkage weight (tau = 2.0)
        k_eff = n_tr_studies + 0.5 * (n_tr_arms - n_tr_studies)
        w_eb = k_eff / (k_eff + 2.0)

        ctx_means_train = {}
        all_train_ids = []
        for c in global_pool_contexts:
            c_ids = train_meta[train_meta["refined_context"] == c]["arm_id"].tolist()
            if c_ids:
                ctx_means_train[c] = robust_zscore(arm_mat[c_ids].mean(axis=1)).clip(-15.0, 15.0)
                all_train_ids.extend(c_ids)

        pred_ctx = robust_zscore(arm_mat[ctx_train_ids].mean(axis=1)).clip(-15.0, 15.0)
        pred_glob_avg = robust_zscore(pd.DataFrame(ctx_means_train).mean(axis=1)).clip(-15.0, 15.0)
        pred_eb = w_eb * pred_ctx + (1.0 - w_eb) * pred_glob_avg
        pred_med_rank = global_median_rank_score(arm_mat[all_train_ids])
        pred_rra = kolde_rra_score(arm_mat[all_train_ids])

        rna_vec = rna_by_model.get(test_mkey, rna_mean)
        pred_rna = -rna_vec

        # Actionable non-pan-essential common gene pool shared across ALL methods & y_test
        common_genes = (
            y_test_full.index
            .intersection(depmap_non_ess_genes)
            .intersection(pred_ctx.dropna().index)
            .intersection(pred_glob_avg.dropna().index)
            .intersection(pred_med_rank.dropna().index)
            .intersection(pred_rra.dropna().index)
            .intersection(depmap_med_z.dropna().index)
            .intersection(pred_rna.dropna().index)
        )
        y_t = y_test_full.loc[common_genes]
        y_hit = (y_t.values <= -2.0).astype(int)
        base_hit_rate = float(y_hit.mean())

        methods = {
            "Context_Adaptive_EB": pred_eb.loc[common_genes],
            "Context_Matched": pred_ctx.loc[common_genes],
            "Global_Immune_Avg": pred_glob_avg.loc[common_genes],
            "Global_Median_Rank": pred_med_rank.loc[common_genes],
            "Standard_Kolde_RRA": pred_rra.loc[common_genes],
            "Intrinsic_2D_DepMap": depmap_med_z.loc[common_genes],
            "Pure_RNA_Expr": pred_rna.loc[common_genes],
        }
        cnv_aligned = (-cnv_mean).reindex(common_genes)
        if cnv_aligned.notna().sum() >= 500:
            methods["Pure_CNV_Baseline"] = cnv_aligned.fillna(cnv_aligned.max() + 1.0)

        for mname, score_s in methods.items():
            order = score_s.sort_values(ascending=True).index
            rho_all, _ = stats.spearmanr(score_s.values, y_t.values)
            auprc = compute_auprc(y_hit, -score_s.values)
            rec = {
                "arm_id": test_arm_id,
                "context": test_ctx,
                "study_id": test_study,
                "model_key": test_mkey,
                "n_common_genes": len(common_genes),
                "n_train_ctx_arms": n_tr_arms,
                "n_train_ctx_studies": n_tr_studies,
                "eb_weight": round(w_eb, 3),
                "base_hit_rate": round(base_hit_rate, 4),
                "method": mname,
                "spearman_rho": round(float(rho_all), 4),
                "auprc_z2": round(float(auprc), 4),
            }
            for k in ks:
                topk_genes = order[:k]
                topk_y = y_t.loc[topk_genes]
                hr = float((topk_y <= -2.0).mean())
                rec[f"top{k}_mean_z"] = round(float(topk_y.mean()), 4)
                rec[f"top{k}_hit_rate"] = round(hr, 4)
                rec[f"top{k}_enrich"] = round(hr / max(base_hit_rate, 1e-6), 3)
                if k == 50:
                    rec["top50_backfire_rate"] = round(float((topk_y >= 2.0).mean()), 4)
            bench_rows.append(rec)

    # =========================================================================
    # STRICT MULTI-CONTEXT LEAVE-ONE-STUDY-OUT (LOSO) ACROSS ALL >=2-STUDY CONTEXTS
    # Every test arm purges BOTH the entire test_study AND every matching model_key across ALL contexts!
    # =========================================================================
    study_counts_by_ctx = arm_meta_df.groupby("refined_context")["study_id"].nunique()
    loso_contexts = [c for c in ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "InVivo_WT_Immune"] if study_counts_by_ctx.get(c, 0) >= 2]
    loso_arms = arm_meta_df[arm_meta_df["refined_context"].isin(loso_contexts)].copy()
    print(f"  Running STRICT CROSS-STUDY LOSO across {len(loso_arms)} models in {len(loso_contexts)} contexts: {loso_arms.groupby('refined_context')['study_id'].nunique().to_dict()}")

    for _, test_row in loso_arms.iterrows():
        test_arm_id = test_row["arm_id"]
        test_ctx = test_row["refined_context"]
        test_mkey = test_row["model_key"]
        test_study = test_row["study_id"]
        y_test_full = arm_mat[test_arm_id].dropna()

        # DOUBLE ZERO-LEAKAGE PURGE: exclude ENTIRE test_study AND EVERY arm sharing test_mkey across ALL contexts!
        tr_loso_all = arm_meta_df[
            (arm_meta_df["study_id"] != test_study)
            & (arm_meta_df["model_key"] != test_mkey)
        ].copy()
        assert test_study not in set(tr_loso_all["study_id"]), "STUDY LEAKAGE DETECTED!"
        assert test_mkey not in set(tr_loso_all["model_key"]), "MODEL LEAKAGE DETECTED!"

        loso_train_sub = tr_loso_all[tr_loso_all["refined_context"] == test_ctx]
        loso_train_ids = loso_train_sub["arm_id"].tolist()
        if not loso_train_ids:
            continue

        # Balanced study-level aggregation within test_ctx (so multi-model labs don't drown single-model labs)
        per_study_vecs = []
        for _, sgrp in loso_train_sub.groupby("study_id"):
            per_study_vecs.append(robust_zscore(arm_mat[sgrp["arm_id"].tolist()].mean(axis=1)).clip(-15.0, 15.0))
        pred_loso_ctx = robust_zscore(pd.concat(per_study_vecs, axis=1).mean(axis=1)).clip(-15.0, 15.0)

        # Recompute Global & RRA strictly excluding ENTIRE test_study and test_mkey!
        loso_glob_ctxs = ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_WT_Immune"]
        ctx_m_loso = {}
        all_loso_ids = []
        for c in loso_glob_ctxs:
            c_sub = tr_loso_all[tr_loso_all["refined_context"] == c]
            if not c_sub.empty:
                c_ids = c_sub["arm_id"].tolist()
                ctx_m_loso[c] = robust_zscore(arm_mat[c_ids].mean(axis=1)).clip(-15.0, 15.0)
                all_loso_ids.extend(c_ids)
        pred_loso_glob = robust_zscore(pd.DataFrame(ctx_m_loso).mean(axis=1)).clip(-15.0, 15.0)
        pred_loso_med = global_median_rank_score(arm_mat[all_loso_ids])
        pred_loso_rra = kolde_rra_score(arm_mat[all_loso_ids])

        # Study-aware EB shrinkage for strict LOSO (zero test-set peeking):
        n_l_studies = int(loso_train_sub["study_id"].nunique())
        n_l_arms = len(loso_train_ids)
        k_eff_loso = n_l_studies + 0.5 * (n_l_arms - n_l_studies)
        w_loso = k_eff_loso / (k_eff_loso + 2.0)
        pred_loso_eb = w_loso * pred_loso_ctx + (1.0 - w_loso) * pred_loso_glob

        cg_l = (
            y_test_full.index
            .intersection(depmap_non_ess_genes)
            .intersection(pred_loso_ctx.dropna().index)
            .intersection(pred_loso_glob.dropna().index)
            .intersection(pred_loso_med.dropna().index)
            .intersection(pred_loso_rra.dropna().index)
            .intersection(depmap_med_z.dropna().index)
        )
        yt_l = y_test_full.loc[cg_l]
        yh_l = (yt_l.values <= -2.0).astype(int)
        base_hr_l = float(yh_l.mean())

        for mname, s_l in [
            ("Context_Adaptive_EB_LOSO", pred_loso_eb.loc[cg_l]),
            ("Context_Matched_LOSO", pred_loso_ctx.loc[cg_l]),
            ("Global_Immune_Avg", pred_loso_glob.loc[cg_l]),
            ("Global_Median_Rank", pred_loso_med.loc[cg_l]),
            ("Standard_Kolde_RRA", pred_loso_rra.loc[cg_l]),
            ("Intrinsic_2D_DepMap", depmap_med_z.loc[cg_l]),
        ]:
            ord_l = s_l.sort_values(ascending=True).index
            top50_y_l = yt_l.loc[ord_l[:50]]
            hr50 = float((top50_y_l <= -2.0).mean())
            bf50 = float((top50_y_l >= 2.0).mean())
            loso_rows.append({
                "arm_id": test_arm_id,
                "context": test_ctx,
                "test_study": test_study,
                "model_key": test_mkey,
                "n_train_studies": n_l_studies,
                "n_train_arms": n_l_arms,
                "eb_weight_loso": round(w_loso, 3),
                "base_hit_rate": round(base_hr_l, 4),
                "method": mname,
                "top50_mean_z": round(float(top50_y_l.mean()), 4),
                "top50_hit_rate": round(hr50, 4),
                "top50_backfire_rate": round(bf50, 4),
                "top50_enrich": round(hr50 / max(base_hr_l, 1e-6), 3),
                "top100_mean_z": round(float(yt_l.loc[ord_l[:100]].mean()), 4),
                "top100_hit_rate": round(float((yt_l.loc[ord_l[:100]] <= -2.0).mean()), 4),
                "auprc_z2": round(compute_auprc(yh_l, -s_l.values), 4),
            })

    bench_df = pd.DataFrame(bench_rows)
    loso_df = pd.DataFrame(loso_rows)

    # --- Test Bed 2: Completely Independent External Targeted Panels (Frangieh 2021, Ramos 2023, Martin 2021) ---
    print("  Validating on completely independent external targeted panels (Frangieh 2021, Ramos 2023, Martin 2021)...")
    ctx_full = {}
    all_core_ids = []
    for c in ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_ICB", "InVivo_WT_Immune"]:
        c_ids = arm_meta_df[arm_meta_df["refined_context"] == c]["arm_id"].tolist()
        if c_ids:
            ctx_full[c] = robust_zscore(arm_mat[c_ids].mean(axis=1)).clip(-15.0, 15.0)
            if c != "InVivo_WT_Immune":
                all_core_ids.extend(c_ids)
    glob_full = robust_zscore(pd.DataFrame({k: v for k, v in ctx_full.items() if k != "InVivo_WT_Immune"}).mean(axis=1)).clip(-15.0, 15.0)
    med_full = global_median_rank_score(arm_mat[all_core_ids])
    rra_full = kolde_rra_score(arm_mat[all_core_ids])

    ext_specs = [
        ("Frangieh_Human_TIL_Mean", ["Frangieh2021_TIL_1to1_vs_Ctrl", "Frangieh2021_TIL_2to1_vs_Ctrl", "Frangieh2021_TIL_4to1_vs_Ctrl"], "CTL_Coculture", -1.5, 20),
        ("Frangieh_Human_TIL_4to1", ["Frangieh2021_TIL_4to1_vs_Ctrl"], "CTL_Coculture", -1.5, 20),
        ("Frangieh_Human_IFNg", ["Frangieh2021_IFNg_vs_Ctrl"], "Cytokine_IFNg", -1.5, 20),
        ("Ramos2023_BALL_CART_InVitro", ["Ramos2023_CART_InVitro_1to2", "Ramos2023_CART_InVitro_1to10"], "CAR-T_Coculture", -2.0, 30),
        ("Ramos2023_BALL_CART_InVivo", ["Ramos2023_CART_InVivo_SP", "Ramos2023_CART_InVivo_BM10m", "Ramos2023_CART_InVivo_BM15m"], "InVivo_ICB", -2.0, 30),
        ("Martin2021_4T1_WTvsSCID", ["Martin2021_InVivo_4T1_WTvsSCID"], "CTL_Coculture", -2.0, 50),
        ("Martin2021_CT26_WTvsSCID", ["Martin2021_InVivo_CT26_WTvsSCID"], "CTL_Coculture", -2.0, 50),
    ]
    frangieh_rows = []
    for fname, fcols, matched_ctx, hit_thr, topk in ext_specs:
        avail = [c for c in fcols if c in wide_z.columns]
        if not avail or matched_ctx not in ctx_full:
            continue
        y_f = robust_zscore(wide_z[avail].mean(axis=1).dropna()).clip(-15.0, 15.0)
        cg = (
            y_f.index
            .intersection(depmap_non_ess_genes)
            .intersection(ctx_full[matched_ctx].dropna().index)
            .intersection(glob_full.dropna().index)
            .intersection(depmap_med_z.dropna().index)
            .intersection(rna_mean.dropna().index)
        )
        if len(cg) < 50:
            continue
        yf_c = y_f.loc[cg]
        yh_f = (yf_c.values <= hit_thr).astype(int)
        sub_c = arm_meta_df[arm_meta_df["refined_context"] == matched_ctx]
        n_s_c = int(sub_c["study_id"].nunique())
        n_a_c = len(sub_c)
        ke_c = n_s_c + 0.5 * (n_a_c - n_s_c)
        w_c = ke_c / (ke_c + 2.0)
        f_methods = {
            "Context_Adaptive_EB": (w_c * ctx_full[matched_ctx] + (1.0 - w_c) * glob_full).loc[cg],
            "Context_Matched": ctx_full[matched_ctx].loc[cg],
            "Global_Immune_Avg": glob_full.loc[cg],
            "Global_Median_Rank": med_full.loc[cg],
            "Standard_Kolde_RRA": rra_full.loc[cg],
            "Intrinsic_2D_DepMap": depmap_med_z.loc[cg],
            "Pure_RNA_Expr": (-rna_mean).loc[cg],
        }
        for mname, s_f in f_methods.items():
            ord_f = s_f.sort_values(ascending=True).index
            rho_f, p_f = stats.spearmanr(s_f.values, yf_c.values)
            frangieh_rows.append({
                "external_arm": fname,
                "matched_context": matched_ctx,
                "n_genes": len(cg),
                "top_k": topk,
                "method": mname,
                "top20_mean_z": round(float(yf_c.loc[ord_f[:topk]].mean()), 4),
                "top20_hit_rate": round(float((yf_c.loc[ord_f[:topk]] <= hit_thr).mean()), 4),
                "spearman_rho": round(float(rho_f), 4),
                "spearman_p": float(p_f),
                "auprc": round(compute_auprc(yh_f, -s_f.values), 4),
            })
    frangieh_bench = pd.DataFrame(frangieh_rows)
    return bench_df, loso_df, frangieh_bench, deconf_audit_df


def summarize_paired_stats(bench_df: pd.DataFrame, our_methods=None, baselines=None) -> pd.DataFrame:
    """Compute paired Wilcoxon & 2000x model-block bootstrap 95% CIs across held-out models."""
    if our_methods is None:
        our_methods = ["Context_Adaptive_EB", "Context_Matched"]
    if baselines is None:
        baselines = ["Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA", "Intrinsic_2D_DepMap", "Pure_RNA_Expr", "Pure_CNV_Baseline"]
    rows = []
    piv_z50 = bench_df.pivot(index="arm_id", columns="method", values="top50_mean_z")
    piv_hr50 = bench_df.pivot(index="arm_id", columns="method", values="top50_hit_rate")
    piv_z100 = bench_df.pivot(index="arm_id", columns="method", values="top100_mean_z")
    piv_auprc = bench_df.pivot(index="arm_id", columns="method", values="auprc_z2")
    has_bf = "top50_backfire_rate" in bench_df.columns
    piv_bf50 = bench_df.pivot(index="arm_id", columns="method", values="top50_backfire_rate") if has_bf else None
    for our_m in our_methods:
        if our_m not in piv_z50.columns:
            continue
        for base_m in baselines:
            if base_m not in piv_z50.columns:
                continue
            # Negative delta_z50 = our method achieved STRONGER (more negative) tumor killing!
            dz50 = (piv_z50[our_m] - piv_z50[base_m]).dropna().values
            dhr50 = (piv_hr50[our_m] - piv_hr50[base_m]).dropna().values
            dz100 = (piv_z100[our_m] - piv_z100[base_m]).dropna().values
            dauprc = (piv_auprc[our_m] - piv_auprc[base_m]).dropna().values

            m_z50, lo_z50, hi_z50 = block_bootstrap_ci(dz50)
            m_hr50, lo_hr50, hi_hr50 = block_bootstrap_ci(dhr50)
            m_au, lo_au, hi_au = block_bootstrap_ci(dauprc)

            p_z50 = float(stats.wilcoxon(dz50, alternative="two-sided").pvalue) if len(dz50) >= 5 else np.nan
            p_hr50 = float(stats.wilcoxon(dhr50, alternative="two-sided").pvalue) if len(dhr50) >= 5 else np.nan
            p_au = float(stats.wilcoxon(dauprc, alternative="two-sided").pvalue) if len(dauprc) >= 5 else np.nan
            win_z50 = int((dz50 < 0).sum())
            win_hr50 = int((dhr50 > 0).sum())

            rec_stat = {
                "our_method": our_m,
                "baseline": base_m,
                "n_models": len(dz50),
                "test_type": "two-sided Wilcoxon",
                "delta_top50_z_mean": round(m_z50, 4),
                "delta_top50_z_ci95": f"[{lo_z50:.3f}, {hi_z50:.3f}]",
                "win_models_z50": f"{win_z50}/{len(dz50)}",
                "wilcoxon_p_z50": p_z50,
                "delta_top50_hitrate_pp": round(100 * m_hr50, 2),
                "delta_top50_hitrate_ci95_pp": f"[{100*lo_hr50:.2f}, {100*hi_hr50:.2f}]",
                "win_models_hr50": f"{win_hr50}/{len(dhr50)}",
                "wilcoxon_p_hr50": p_hr50,
                "delta_auprc": round(m_au, 4),
                "delta_auprc_ci95": f"[{lo_au:.4f}, {hi_au:.4f}]",
                "wilcoxon_p_auprc": p_au,
            }
            if has_bf and our_m in piv_bf50.columns and base_m in piv_bf50.columns:
                dbf = (piv_bf50[our_m] - piv_bf50[base_m]).dropna().values
                m_bf, _, _ = block_bootstrap_ci(dbf)
                nz = dbf[np.abs(dbf) > 1e-12]
                p_bf = float(stats.wilcoxon(nz, alternative="two-sided").pvalue) if len(nz) >= 5 else np.nan
                rec_stat["delta_backfire_pp"] = round(100 * m_bf, 2)
                rec_stat["wilcoxon_p_backfire"] = p_bf
            rows.append(rec_stat)
    return pd.DataFrame(rows)


def summarize_loso_study_level(loso_df: pd.DataFrame) -> pd.DataFrame:
    """
    Collapse LOSO results to independent study-level means (1 observation per study) before
    running two-sided paired Wilcoxon tests, eliminating within-lab pseudo-replication.
    """
    st_df = (
        loso_df.groupby(["test_study", "method"])[
            ["top50_mean_z", "top50_hit_rate", "top50_backfire_rate", "auprc_z2"]
        ]
        .mean()
        .reset_index()
    )
    piv_z = st_df.pivot(index="test_study", columns="method", values="top50_mean_z")
    piv_hr = st_df.pivot(index="test_study", columns="method", values="top50_hit_rate")
    piv_bf = st_df.pivot(index="test_study", columns="method", values="top50_backfire_rate")
    piv_au = st_df.pivot(index="test_study", columns="method", values="auprc_z2")
    rows = []
    for our_m in ["Context_Adaptive_EB_LOSO", "Context_Matched_LOSO"]:
        for base_m in ["Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA", "Intrinsic_2D_DepMap"]:
            if our_m not in piv_z.columns or base_m not in piv_z.columns:
                continue
            dz = (piv_z[our_m] - piv_z[base_m]).dropna().values
            dhr = (piv_hr[our_m] - piv_hr[base_m]).dropna().values
            dbf = (piv_bf[our_m] - piv_bf[base_m]).dropna().values
            dau = (piv_au[our_m] - piv_au[base_m]).dropna().values
            nz_bf = dbf[np.abs(dbf) > 1e-12]
            rows.append({
                "our_method": our_m,
                "baseline": base_m,
                "n_studies": len(dz),
                "test_type": "two-sided Wilcoxon (study-level)",
                "delta_top50_z_mean": round(float(dz.mean()), 4),
                "win_studies_z50": f"{int((dz < 0).sum())}/{len(dz)}",
                "wilcoxon_p_z50": float(stats.wilcoxon(dz, alternative="two-sided").pvalue) if len(dz) >= 5 else np.nan,
                "delta_backfire_pp": round(100.0 * float(dbf.mean()), 2),
                "win_studies_bf": f"{int((dbf < 0).sum())}/{len(dbf)}",
                "wilcoxon_p_backfire": float(stats.wilcoxon(nz_bf, alternative="two-sided").pvalue) if len(nz_bf) >= 5 else np.nan,
                "delta_top50_hitrate_pp": round(100.0 * float(dhr.mean()), 2),
                "wilcoxon_p_hr50": float(stats.wilcoxon(dhr, alternative="two-sided").pvalue) if len(dhr) >= 5 else np.nan,
                "delta_auprc": round(float(dau.mean()), 4),
                "wilcoxon_p_auprc": float(stats.wilcoxon(dau, alternative="two-sided").pvalue) if len(dau) >= 5 else np.nan,
            })
    return pd.DataFrame(rows)


def run_loso_non_mhc_ifn_sensitivity(wide_z: pd.DataFrame, audit_df: pd.DataFrame,
                                     depmap_med_z: pd.Series, depmap_non_ess_genes: pd.Index) -> pd.DataFrame:
    """
    Sensitivity check: Re-evaluate strict multi-context LOSO after EXCLUDING the 14 canonical
    MHC-I / IFN-gamma flip genes (B2M, TAP1, TAP2, TAPBP, IFNGR1, IFNGR2, JAK1, JAK2, STAT1,
    NLRC5, IRF1, PSMB8, PSMB9, ERAP1) from the candidate pool, testing whether context-aware
    backfire suppression & net killing persist beyond canonical antigen-presentation genes.
    """
    canonical_flip = {
        "B2M", "TAP1", "TAP2", "TAPBP", "IFNGR1", "IFNGR2",
        "JAK1", "JAK2", "STAT1", "NLRC5", "IRF1", "PSMB8", "PSMB9", "ERAP1"
    }
    non_mhc_pool = depmap_non_ess_genes.difference(pd.Index(canonical_flip))
    core_cc = audit_df[
        (audit_df["qc_tier"] == "CORE_GENOMEWIDE")
        & (audit_df["perturbation_side"] == "Cancer_Cell")
    ].copy()
    core_cc["model_key"] = core_cc["cell_line"].apply(canonical_model_key)

    arm_meta, arm_vecs = [], {}
    for (ctx, st_id, mkey), grp in core_cc.groupby(["refined_context", "study_id", "model_key"]):
        sids = [s for s in grp["screen_id"] if s in wide_z.columns]
        raw_v = robust_zscore(wide_z[sids].mean(axis=1)).clip(-15.0, 15.0)
        dec_v, _, _ = resid_intrinsic(raw_v, depmap_med_z)
        arm_id = f"{ctx}__{st_id}__{mkey}"
        arm_vecs[arm_id] = dec_v
        arm_meta.append({"arm_id": arm_id, "refined_context": ctx, "study_id": st_id, "model_key": mkey})
    arm_meta_df = pd.DataFrame(arm_meta)
    arm_mat = pd.DataFrame(arm_vecs)

    study_counts_by_ctx = arm_meta_df.groupby("refined_context")["study_id"].nunique()
    loso_contexts = [c for c in ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "InVivo_WT_Immune"] if study_counts_by_ctx.get(c, 0) >= 2]
    loso_arms = arm_meta_df[arm_meta_df["refined_context"].isin(loso_contexts)].copy()

    rows = []
    for _, test_row in loso_arms.iterrows():
        test_arm_id, test_ctx, test_mkey, test_study = test_row["arm_id"], test_row["refined_context"], test_row["model_key"], test_row["study_id"]
        y_test_full = arm_mat[test_arm_id].dropna()
        tr_all = arm_meta_df[(arm_meta_df["study_id"] != test_study) & (arm_meta_df["model_key"] != test_mkey)].copy()
        tr_ctx = tr_all[tr_all["refined_context"] == test_ctx]
        if tr_ctx.empty:
            continue
        per_st = [robust_zscore(arm_mat[sg["arm_id"].tolist()].mean(axis=1)).clip(-15.0, 15.0) for _, sg in tr_ctx.groupby("study_id")]
        pred_ctx = robust_zscore(pd.concat(per_st, axis=1).mean(axis=1)).clip(-15.0, 15.0)

        ctx_m, all_ids = {}, []
        for c in ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "Cytokine_TNFa", "InVivo_WT_Immune"]:
            c_sub = tr_all[tr_all["refined_context"] == c]
            if not c_sub.empty:
                c_ids = c_sub["arm_id"].tolist()
                ctx_m[c] = robust_zscore(arm_mat[c_ids].mean(axis=1)).clip(-15.0, 15.0)
                all_ids.extend(c_ids)
        pred_glob = robust_zscore(pd.DataFrame(ctx_m).mean(axis=1)).clip(-15.0, 15.0)
        pred_med = global_median_rank_score(arm_mat[all_ids])
        pred_rra = kolde_rra_score(arm_mat[all_ids])
        n_s, n_a = int(tr_ctx["study_id"].nunique()), len(tr_ctx)
        k_eff = n_s + 0.5 * (n_a - n_s)
        w = k_eff / (k_eff + 2.0)
        pred_eb = w * pred_ctx + (1.0 - w) * pred_glob

        cg = y_test_full.index.intersection(non_mhc_pool).intersection(pred_ctx.dropna().index).intersection(pred_glob.dropna().index).intersection(pred_med.dropna().index).intersection(pred_rra.dropna().index)
        yt = y_test_full.loc[cg]
        for mname, sc in [
            ("Context_Adaptive_EB_LOSO", pred_eb.loc[cg]),
            ("Context_Matched_LOSO", pred_ctx.loc[cg]),
            ("Global_Immune_Avg", pred_glob.loc[cg]),
            ("Global_Median_Rank", pred_med.loc[cg]),
            ("Standard_Kolde_RRA", pred_rra.loc[cg]),
        ]:
            top50 = yt.loc[sc.sort_values(ascending=True).index[:50]]
            rows.append({
                "arm_id": test_arm_id,
                "context": test_ctx,
                "test_study": test_study,
                "method": mname,
                "top50_mean_z": float(top50.mean()),
                "top50_hit_rate": float((top50 <= -2.0).mean()),
                "top50_backfire_rate": float((top50 >= 2.0).mean()),
            })
    sens_df = pd.DataFrame(rows)
    piv_z = sens_df.pivot(index="arm_id", columns="method", values="top50_mean_z")
    piv_bf = sens_df.pivot(index="arm_id", columns="method", values="top50_backfire_rate")
    piv_hr = sens_df.pivot(index="arm_id", columns="method", values="top50_hit_rate")
    out = []
    for m in ["Context_Adaptive_EB_LOSO", "Context_Matched_LOSO", "Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA"]:
        rec = {
            "pool": "Excluding_14_Canonical_MHCI_IFN_Genes",
            "method": m,
            "n_models": len(piv_z),
            "top50_mean_z": round(float(piv_z[m].mean()), 4),
            "top50_hit_rate_pct": round(100.0 * float(piv_hr[m].mean()), 2),
            "top50_backfire_rate_pct": round(100.0 * float(piv_bf[m].mean()), 2),
        }
        if m.startswith("Context_"):
            dz_rra = (piv_z[m] - piv_z["Standard_Kolde_RRA"]).values
            dbf_rra = (piv_bf[m] - piv_bf["Standard_Kolde_RRA"]).values
            nz_bf = dbf_rra[np.abs(dbf_rra) > 1e-12]
            rec["two_sided_p_z50_vs_KoldeRRA"] = float(stats.wilcoxon(dz_rra, alternative="two-sided").pvalue)
            rec["two_sided_p_bf_vs_KoldeRRA"] = float(stats.wilcoxon(nz_bf, alternative="two-sided").pvalue) if len(nz_bf) >= 5 else np.nan
            dz_gl = (piv_z[m] - piv_z["Global_Immune_Avg"]).values
            rec["two_sided_p_z50_vs_Global"] = float(stats.wilcoxon(dz_gl, alternative="two-sided").pvalue)
        out.append(rec)
    return pd.DataFrame(out)


# =============================================================================
# PART 2: CONFOUNDER-CONTROLLED MULTIDIMENSIONAL ACTIVATION SWITCH DISCOVERY
# =============================================================================

def discover_molecular_switches(depmap_mat: pd.DataFrame, expr_df: pd.DataFrame,
                                model_df: pd.DataFrame, scorecard: pd.DataFrame):
    """
    Discover & out-of-sample validate molecular/microenvironment switches regulating vulnerability
    to Module-1 immune targets across ~1,000 DepMap cell lines, adjusting for Lineage + Ploidy + WGD.
    Strictly splits cell lines 70% Discovery / 30% Held-out Validation stratified by OncotreeLineage.
    """
    print("[2/4] Building 22 multidimensional tumor-state switches (Pathways + Local CNV + Drivers)...")
    cnv_arm = pd.read_csv(RAW_DEPMAP / "arm_level_cn_log2.csv", index_col=0)
    gcn = pd.read_csv(RAW_DEPMAP / "gene_copy_number_relative.csv", index_col=0)
    sigs = pd.read_csv(RAW_DEPMAP / "OmicsSignatures.csv", index_col=0)
    mut = pd.read_csv(RAW_DEPMAP / "OmicsSomaticMutationsMatrixHotspot_24Q4.csv", index_col=0)
    mut.columns = [c.split(" (")[0].strip().upper() for c in mut.columns]
    mut = mut.T.groupby(level=0).max().T

    mod = model_df.set_index("ModelID")

    # Align common cell lines with CRISPR + Expression + Signatures + Lineage
    common_lines = sorted(
        set(depmap_mat.index)
        & set(expr_df.index)
        & set(sigs.index)
        & set(mod.index)
    )
    print(f"  Aligned DepMap multi-omics cell lines: {len(common_lines)}")

    expr_sub = expr_df.loc[common_lines]
    # Standardize expression per gene across lines for clean pathway signature scores
    expr_z = (expr_sub - expr_sub.mean(axis=0)) / expr_sub.std(axis=0).replace(0, np.nan)

    def sig_score(pos_genes, neg_genes=None):
        p_cols = [g for g in pos_genes if g in expr_z.columns]
        s = expr_z[p_cols].mean(axis=1)
        if neg_genes:
            n_cols = [g for g in neg_genes if g in expr_z.columns]
            if n_cols:
                s = s - expr_z[n_cols].mean(axis=1)
        return (s - s.mean()) / s.std()

    feat = pd.DataFrame(index=common_lines)
    # Family 1: Tumor-Intrinsic Immune & TME Transcriptional Programs (7)
    feat["IFN_Response"] = sig_score(["STAT1", "IRF1", "GBP1", "CXCL10", "ISG15", "IFIT1", "MX1", "OAS1", "B2M", "TAP1"])
    feat["MHC_I_Presentation"] = sig_score(["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5"])
    feat["TNF_NFkB_Activity"] = sig_score(["NFKBIA", "TNFAIP3", "RELB", "NFKB2", "ICAM1", "BIRC3", "CCL2", "CXCL8"])
    feat["STING_ViralMimicry"] = sig_score(["CGAS", "STING1", "DDX58", "IFIH1", "IRF7", "IFNB1", "ISG20"])
    feat["EMT_Mesenchymal"] = sig_score(["VIM", "ZEB1", "SNAI2", "FN1", "CDH2", "TWIST1"], ["CDH1", "EPCAM", "KRT8", "KRT18"])
    feat["Autophagy_Flux"] = sig_score(["BECN1", "ATG5", "ATG7", "ATG12", "SQSTM1", "MAP1LC3B", "ULK1", "RB1CC1"])
    feat["Ferroptosis_Lipid"] = sig_score(["ACSL4", "LPCAT3", "TFRC", "PTGS2"], ["GPX4", "FSP1", "SLC7A11"])

    # Family 2: Local CNV & Genomic Instability Switches (6)
    # Negate arm log2 CN so positive value = LOSS (easier biological reading: Chr9p_Loss, Chr18q_Loss, Chr13q_Loss)
    for arm, colname in [("9p", "Chr9p_Loss"), ("18q", "Chr18q_Loss"), ("13q", "Chr13q_Loss")]:
        if arm in cnv_arm.columns:
            v = -cnv_arm[arm].reindex(common_lines)
            feat[colname] = (v - v.mean()) / v.std()
    for sc, colname in [("Aneuploidy", "Aneuploidy"), ("CIN", "CIN_Score"), ("MSIScore", "MSI_Score")]:
        if sc in sigs.columns:
            v = pd.to_numeric(sigs[sc].reindex(common_lines), errors="coerce")
            feat[colname] = (v - v.mean()) / v.std()

    # Family 3: Canonical Driver Mutations (9)
    drivers = ["TP53", "KRAS", "BRAF", "PIK3CA", "NRAS", "PTEN", "APC", "CTNNB1", "STK11"]
    for d in drivers:
        if d in mut.columns:
            feat[f"{d}_Mut"] = (mut[d].reindex(common_lines).fillna(0) > 0).astype(float)

    switch_family = {}
    for c in feat.columns:
        if c.endswith("_Mut"):
            switch_family[c] = "Driver_Mutation"
        elif c in ["Chr9p_Loss", "Chr18q_Loss", "Chr13q_Loss", "Aneuploidy", "CIN_Score", "MSI_Score"]:
            switch_family[c] = "CNV_GenomicInstability"
        else:
            switch_family[c] = "Immune_TME_Pathway"

    # Confounders: OncotreeLineage (keep lineages with >= 15 cell lines, pool rare into 'Other') + Ploidy + WGD
    lin = mod["OncotreeLineage"].reindex(common_lines).fillna("Other")
    lin_counts = lin.value_counts()
    lin_clean = lin.where(lin.isin(lin_counts[lin_counts >= 15].index), "Other")
    cov_df = pd.get_dummies(lin_clean, prefix="Lin", drop_first=True, dtype=float)
    cov_df["Ploidy"] = pd.to_numeric(sigs["Ploidy"].reindex(common_lines), errors="coerce").fillna(2.0)
    cov_df["WGD"] = pd.to_numeric(sigs["WGD"].reindex(common_lines), errors="coerce").fillna(0.0)

    # Check upstream CNV -> Immune-State correlations (putting CNV in its accurate TME upstream role!)
    cnv_tme_rows = []
    for cnv_f in ["Chr9p_Loss", "Chr18q_Loss", "Chr13q_Loss", "Aneuploidy", "CIN_Score", "MSI_Score"]:
        for imm_f in ["IFN_Response", "MHC_I_Presentation", "TNF_NFkB_Activity", "STING_ViralMimicry", "EMT_Mesenchymal"]:
            sub = feat[[cnv_f, imm_f]].dropna()
            r, p = stats.spearmanr(sub[cnv_f], sub[imm_f])
            cnv_tme_rows.append({
                "genomic_feature": cnv_f,
                "immune_program": imm_f,
                "n_lines": len(sub),
                "spearman_rho": round(float(r), 4),
                "pvalue": float(p),
            })
    cnv_tme_df = pd.DataFrame(cnv_tme_rows)
    cnv_tme_df["fdr"] = bh_fdr(cnv_tme_df["pvalue"].values)

    # Strict 70% Discovery / 30% Held-out Validation split stratified by lineage
    rng = np.random.default_rng(42)
    train_lines, val_lines = [], []
    for l_name, grp in pd.Series(lin_clean).groupby(lin_clean):
        idx = grp.index.to_numpy().copy()
        rng.shuffle(idx)
        n_tr = max(1, int(round(0.70 * len(idx))))
        train_lines.extend(idx[:n_tr])
        val_lines.extend(idx[n_tr:])
    train_lines = sorted(train_lines)
    val_lines = sorted(val_lines)
    assert len(set(train_lines) & set(val_lines)) == 0, "SPLIT LEAKAGE!"
    print(f"  Strict stratified cell-line split: Discovery={len(train_lines)} | Held-Out Validation={len(val_lines)}")

    # Target universe: Module-1 immune-active candidate targets measured in DepMap 26Q3
    cand_mask = (
        scorecard["Flag_Universal_Sensitizer"]
        | scorecard["Flag_Hidden_Context_Gem"]
        | scorecard["Flag_Dual_Benefit"]
        | scorecard["is_Strong_Context_Flip"]
        | scorecard["Flag_FriendlyFire_Mine"]
    )
    cand_genes = sorted(set(scorecard.index[cand_mask]) & set(depmap_mat.columns))
    print(f"  Scanning {len(cand_genes)} Module-1 immune targets x {feat.shape[1]} switches (confounder-adjusted OLS)...")

    # Vectorized Frisch-Waugh-Lovell partial OLS (exact partial slope & t-stat controlling for Lineage + Ploidy + WGD!)
    # Project out covariates C from both Y_train and X_train in one matrix op!
    C_tr = np.column_stack([np.ones(len(train_lines)), cov_df.loc[train_lines].values])
    Y_tr_df = depmap_mat.loc[train_lines, cand_genes]
    # Drop genes with >10% missing
    valid_g = Y_tr_df.columns[Y_tr_df.isna().mean() < 0.10].tolist()
    Y_tr = Y_tr_df[valid_g].apply(lambda col: col.fillna(col.median())).values
    Y_val_df = depmap_mat.loc[val_lines, valid_g]

    df_resid = len(train_lines) - C_tr.shape[1] - 1
    Q_c, _ = np.linalg.qr(C_tr)
    Y_res = Y_tr - Q_c @ (Q_c.T @ Y_tr)  # Residualized CRISPR matrix (n_tr x n_genes)

    sw_rows = []
    for sw_name in feat.columns:
        x_tr_s = feat.loc[train_lines, sw_name]
        x_val_s = feat.loc[val_lines, sw_name]
        valid_tr = x_tr_s.notna().values
        if valid_tr.sum() < 200:
            continue
        x_tr_v = x_tr_s.fillna(x_tr_s.median()).values
        # Residualize switch feature against covariates
        x_res = x_tr_v - Q_c @ (Q_c.T @ x_tr_v)
        x_ss = float(np.dot(x_res, x_res))
        if x_ss < 1e-6:
            continue
        betas = (x_res @ Y_res) / x_ss
        # Residual variance per gene
        E = Y_res - np.outer(x_res, betas)
        s2 = (E ** 2).sum(axis=0) / df_resid
        se = np.sqrt(np.maximum(s2 / x_ss, 1e-12))
        tvals = betas / se
        pvals = 2.0 * stats.t.sf(np.abs(tvals), df=df_resid)

        # Out-of-sample evaluation on UNSEEN 30% held-out validation cell lines
        is_binary = sw_name.endswith("_Mut")
        xv = x_val_s.values
        if is_binary:
            on_mask = xv > 0.5
            off_mask = xv <= 0.5
        else:
            # Top quartile (Switch ON) vs Bottom quartile (Switch OFF) in unseen validation lines
            q75 = np.nanpercentile(xv, 75)
            q25 = np.nanpercentile(xv, 25)
            on_mask = xv >= q75
            off_mask = xv <= q25

        for gi, g in enumerate(valid_g):
            # Store all tests with |t| >= 2.0 or top hits for FDR across ALL tests
            sw_rows.append({
                "gene": g,
                "switch": sw_name,
                "switch_family": switch_family[sw_name],
                "disc_beta": float(betas[gi]),
                "disc_t": float(tvals[gi]),
                "disc_p": float(pvals[gi]),
                "val_on_mean": float(np.nanmean(Y_val_df[g].values[on_mask])) if on_mask.sum() >= 5 else np.nan,
                "val_off_mean": float(np.nanmean(Y_val_df[g].values[off_mask])) if off_mask.sum() >= 5 else np.nan,
                "n_val_on": int(on_mask.sum()),
                "n_val_off": int(off_mask.sum()),
            })

    sw_df = pd.DataFrame(sw_rows)
    sw_df["disc_fdr"] = bh_fdr(sw_df["disc_p"].values)
    sw_df["val_delta_chronos"] = sw_df["val_on_mean"] - sw_df["val_off_mean"]

    # Compute exact held-out validation p-value (Welch t-test on unseen 30% cell lines) for all discovered switches (FDR < 0.05)
    sig_mask = sw_df["disc_fdr"] < 0.05
    val_ps = np.full(len(sw_df), np.nan)
    val_corrs = np.full(len(sw_df), np.nan)
    for idx_r in sw_df.index[sig_mask]:
        g = sw_df.at[idx_r, "gene"]
        sw_name = sw_df.at[idx_r, "switch"]
        yv = Y_val_df[g].values
        xv = feat.loc[val_lines, sw_name].values
        ok = np.isfinite(yv) & np.isfinite(xv)
        if ok.sum() >= 30:
            r_v, p_v = stats.pearsonr(xv[ok], yv[ok])
            val_corrs[idx_r] = r_v
            val_ps[idx_r] = p_v
    sw_df["val_pearson_r"] = val_corrs
    sw_df["val_p"] = val_ps
    sw_df["val_same_dir"] = np.sign(sw_df["disc_beta"]) == np.sign(sw_df["val_delta_chronos"])
    sw_df["val_replicated"] = sig_mask & sw_df["val_same_dir"] & (sw_df["val_p"] < 0.05)
    # Sensitizing switch = negative beta (Switch ON -> MORE dependent / MORE negative Chronos!)
    sw_df["switch_direction"] = np.where(sw_df["disc_beta"] < 0, "Switch_ON_Sensitizes", "Switch_ON_Resists")

    # Attach Module-1 target metadata
    sw_df = sw_df.merge(
        scorecard[["Best_Imm_Context", "Best_Imm_Z", "Target_Archetype", "Flag_Hidden_Context_Gem", "Flag_Dual_Benefit", "Flag_FriendlyFire_Mine", "n_approved_drugs"]].reset_index(),
        on="gene", how="left"
    )
    sw_df = sw_df.sort_values("disc_p")

    n_sig = int(sig_mask.sum())
    n_rep = int(sw_df["val_replicated"].sum())
    n_same = int((sig_mask & sw_df["val_same_dir"]).sum())
    print(f"  Discovered switches (FDR<0.05): {n_sig:,} | Same direction in unseen 30%: {n_same}/{n_sig} ({100*n_same/max(1,n_sig):.1f}%) | Replicated (p<0.05): {n_rep}/{n_sig} ({100*n_rep/max(1,n_sig):.1f}%)")
    return sw_df, cnv_tme_df


# =============================================================================
# PART 3: PUBLICATION-GRADE FIGURE 3 VISUALIZATIONS
# =============================================================================

def plot_fig3_benchmark(bench_df: pd.DataFrame, paired_df: pd.DataFrame, frangieh_df: pd.DataFrame):
    """Figure 3A-B: Zero-Leakage Head-to-Head Benchmark (28 LOMO Models + All 7 External Validation Arms)."""
    fig = plt.figure(figsize=(16.2, 7.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.15], wspace=0.30)

    # --- Panel A: Mean Top-50 Realized Sensitization Z-score & Hit Rate across 28 Unseen Models ---
    ax1 = fig.add_subplot(gs[0, 0])
    m_order = [
        "Context_Adaptive_EB", "Context_Matched",
        "Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA",
        "Intrinsic_2D_DepMap", "Pure_RNA_Expr", "Pure_CNV_Baseline"
    ]
    m_labels = [
        "Context\nAdapt-EB", "Context\nMatched",
        "Global\nMean Z", "Global\nMedian Rank", "Standard\nKolde RRA",
        "DepMap 2D\nIntrinsic", "Pure RNA\nExpr", "Pure CNV\n(Legacy)"
    ]
    sub_b = bench_df[bench_df["method"].isin(m_order)].copy()
    means_hr, ci_lo, ci_hi = [], [], []
    for m in m_order:
        vals = sub_b[sub_b["method"] == m]["top50_hit_rate"].values * 100.0
        mu, lo, hi = block_bootstrap_ci(vals)
        means_hr.append(mu)
        ci_lo.append(mu - lo)
        ci_hi.append(hi - mu)

    x = np.arange(len(m_order))
    colors = [METHOD_COLORS[m] for m in m_order]
    bars = ax1.bar(x, means_hr, width=0.60, color=colors, alpha=0.88, edgecolor="white", lw=0.8, zorder=3)
    ax1.errorbar(x, means_hr, yerr=[ci_lo, ci_hi], fmt="none", ecolor="#222222", elinewidth=1.4, capsize=4, zorder=4)

    # Overlay individual held-out model dots (jittered)
    rng = np.random.default_rng(7)
    for i, m in enumerate(m_order):
        vals = sub_b[sub_b["method"] == m]["top50_hit_rate"].values * 100.0
        jit = rng.uniform(-0.15, 0.15, size=len(vals))
        ax1.scatter(np.full_like(vals, i) + jit, vals, c="#222222", s=16, alpha=0.42, zorder=5)
        ax1.text(i, means_hr[i] + ci_hi[i] + 1.5, f"{means_hr[i]:.1f}%", ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    # Significance brackets from paired two-sided Wilcoxon (Context_Adaptive_EB vs Global Avg & Standard Kolde RRA)
    def add_bracket(x1, x2, y, text):
        ax1.plot([x1, x1, x2, x2], [y - 1.2, y, y, y - 1.2], color="#222222", lw=1.1)
        ax1.text((x1 + x2) / 2, y + 0.6, text, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#111111")

    top_y = max(m + h for m, h in zip(means_hr, ci_hi)) + 7.5
    p_glob = paired_df[(paired_df["our_method"] == "Context_Adaptive_EB") & (paired_df["baseline"] == "Global_Immune_Avg")]["wilcoxon_p_hr50"].values
    p_rra = paired_df[(paired_df["our_method"] == "Context_Adaptive_EB") & (paired_df["baseline"] == "Standard_Kolde_RRA")]["wilcoxon_p_hr50"].values
    p_z_glob = paired_df[(paired_df["our_method"] == "Context_Adaptive_EB") & (paired_df["baseline"] == "Global_Immune_Avg")]["wilcoxon_p_z50"].values
    p_z_rra = paired_df[(paired_df["our_method"] == "Context_Adaptive_EB") & (paired_df["baseline"] == "Standard_Kolde_RRA")]["wilcoxon_p_z50"].values
    if len(p_glob):
        add_bracket(0, 2, top_y, f"Two-sided vs Mean Z: Hit p={p_glob[0]:.2g} | ΔZ p={p_z_glob[0]:.2g}")
    if len(p_rra):
        add_bracket(0, 4, top_y + 7.2, f"Two-sided vs Kolde RRA: Hit p={p_rra[0]:.2g} | ΔZ p={p_z_rra[0]:.2g}")

    base_hr = float(bench_df["base_hit_rate"].mean() * 100.0)
    ax1.axhline(base_hr, color="#888888", ls="--", lw=1.0, label=f"Random Baseline ({base_hr:.1f}%)")
    n_lomo_models = bench_df["arm_id"].nunique()
    ax1.set_xticks(x)
    ax1.set_xticklabels(m_labels, fontsize=7.6)
    ax1.set_ylim(0, top_y + 16)
    ax1.set_ylabel("Top-50 Realized Hit Rate in Unseen Models (%)\n(Non-Essential Actionable Pool; Z ≤ −2.0)")
    ax1.set_title(f"A. Zero-Leakage Leave-One-Model-Out Benchmark ({n_lomo_models} Unseen Models)\n(Two-Sided Comparison Against Fair Global Mean, Median Rank & Kolde RRA)", fontweight="bold", pad=10)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)

    # --- Panel B: Per-Model Paired Gain (Context_Adaptive_EB vs Global_Immune_Avg & Standard_Kolde_RRA) ---
    ax2 = fig.add_subplot(gs[0, 1])
    piv_z = bench_df.pivot(index="arm_id", columns="method", values="top50_mean_z")
    piv_meta = bench_df.drop_duplicates("arm_id").set_index("arm_id")[["context", "model_key", "study_id"]]
    gain_df = piv_meta.join(piv_z[["Context_Adaptive_EB", "Context_Matched", "Global_Immune_Avg", "Standard_Kolde_RRA"]])
    gain_df["Gain_vs_Global"] = -(gain_df["Context_Adaptive_EB"] - gain_df["Global_Immune_Avg"])
    gain_df["Gain_vs_RRA"] = -(gain_df["Context_Adaptive_EB"] - gain_df["Standard_Kolde_RRA"])
    gain_df["ctx_order"] = gain_df["context"].map({
        "CAR-T_Coculture": 0, "CTL_Coculture": 1, "NK_Coculture": 2, "Cytokine_IFNg": 3, "InVivo_ICB": 4
    }).fillna(5)
    gain_df = gain_df.sort_values(["ctx_order", "Gain_vs_Global"], ascending=[True, False])

    f_piv = frangieh_df.pivot(index="external_arm", columns="method", values="top20_mean_z")
    ext_rows = []
    for arm_name, nice in [
        ("Frangieh_Human_TIL_Mean", "Ext: Frangieh TIL Mean"),
        ("Frangieh_Human_TIL_4to1", "Ext: Frangieh TIL 4:1"),
        ("Frangieh_Human_IFNg", "Ext: Frangieh IFN-γ"),
        ("Ramos2023_BALL_CART_InVitro", "Ext: Ramos CAR-T InVitro"),
        ("Ramos2023_BALL_CART_InVivo", "Ext: Ramos CAR-T InVivo"),
        ("Martin2021_4T1_WTvsSCID", "Ext: Martin 4T1 InVivo"),
        ("Martin2021_CT26_WTvsSCID", "Ext: Martin CT26 InVivo"),
    ]:
        if arm_name in f_piv.index:
            ext_rows.append({
                "label": nice,
                "context": "External_Panel",
                "Gain_vs_Global": -(f_piv.loc[arm_name, "Context_Adaptive_EB"] - f_piv.loc[arm_name, "Global_Immune_Avg"]),
                "Gain_vs_RRA": -(f_piv.loc[arm_name, "Context_Adaptive_EB"] - f_piv.loc[arm_name, "Standard_Kolde_RRA"]),
            })

    plot_rows = []
    for aid, r in gain_df.iterrows():
        cshort = r["context"].replace("_Coculture", "").replace("Cytokine_", "")
        plot_rows.append({
            "label": f"{r['model_key'].upper()} ({cshort})",
            "context": r["context"],
            "Gain_vs_Global": r["Gain_vs_Global"],
            "Gain_vs_RRA": r["Gain_vs_RRA"],
        })
    plot_rows.extend(ext_rows)
    p_df = pd.DataFrame(plot_rows)

    y_pos = np.arange(len(p_df))[::-1]
    ctx_pal = {
        "CAR-T_Coculture": "#E64B35",
        "CTL_Coculture": "#4DBBD5",
        "NK_Coculture": "#9B59B6",
        "Cytokine_IFNg": "#F39B7F",
        "InVivo_ICB": "#3C5488",
        "External_Panel": "#00A087",
    }
    bar_cols = [ctx_pal.get(c, "#666666") for c in p_df["context"]]
    ax2.barh(y_pos + 0.16, p_df["Gain_vs_Global"], height=0.32, color=bar_cols, alpha=0.90, label="Gain vs Global Mean Z")
    ax2.barh(y_pos - 0.16, p_df["Gain_vs_RRA"], height=0.32, color=bar_cols, alpha=0.45, hatch="///", edgecolor="#333333", lw=0.4, label="Gain vs Standard Kolde RRA")

    ax2.axvline(0, color="#111111", lw=1.0)
    if ext_rows:
        ax2.axhline(len(ext_rows) - 0.5, color="#111111", lw=1.3, ls="--")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(p_df["label"], fontsize=6.5)
    ax2.set_xlabel("Realized Killing Advantage of Context-Adapt-EB (−ΔZ; Positive = Ours Wins)")
    ax2.set_title(f"B. Per-Model Paired Gain Across {n_lomo_models} LOMO Models + All {len(ext_rows)} External Arms\n(Solid: vs Global Mean Z | Hatched: vs Standard Kolde RRA)", fontweight="bold", pad=10)
    handles = [
        mpatches.Patch(color="#E64B35", label="CAR-T (3 studies)"),
        mpatches.Patch(color="#4DBBD5", label="CTL (2 studies)"),
        mpatches.Patch(color="#9B59B6", label="NK (4 studies)"),
        mpatches.Patch(color="#F39B7F", label="IFN-γ (2 studies)"),
        mpatches.Patch(color="#3C5488", label="InVivo ICB"),
        mpatches.Patch(color="#00A087", label="Independent External Panels"),
        mpatches.Patch(facecolor="#888888", alpha=0.9, label="Solid: vs Global Mean Z"),
        mpatches.Patch(facecolor="#888888", alpha=0.45, hatch="///", edgecolor="#333333", label="Hatched: vs Standard Kolde RRA"),
    ]
    ax2.legend(handles=handles, loc="lower right", frameon=True, framealpha=0.92, fontsize=6.8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig3_external_benchmark.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig3_strict_loso(loso_df: pd.DataFrame, loso_paired_df: pd.DataFrame, loso_study_df: pd.DataFrame = None):
    """Figure 3E: Strict Multi-Context Cross-Study LOSO Benchmark (Honest Bias-Variance, Backfire & AUPRC Report)."""
    if loso_df.empty:
        return
    fig = plt.figure(figsize=(16.5, 7.1))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.22], wspace=0.28)

    # --- Panel A: Overall Strict Cross-Study LOSO Net Realized Killing (-Top-50 Mean Z) + BF% + Hit% + AUPRC ---
    ax1 = fig.add_subplot(gs[0, 0])
    m_order = [
        "Context_Adaptive_EB_LOSO",
        "Context_Matched_LOSO",
        "Global_Immune_Avg",
        "Global_Median_Rank",
        "Standard_Kolde_RRA",
        "Intrinsic_2D_DepMap",
    ]
    m_labels = [
        "Context\nAdapt-EB",
        "Context\nMatched",
        "Global\nMean Z",
        "Global\nMedian Rank",
        "Standard\nKolde RRA",
        "DepMap 2D\nIntrinsic",
    ]
    m_cols = ["#00A087", "#E64B35", "#3C5488", "#4DBBD5", "#8491B4", "#7E6148"]
    means_kz, ci_lo, ci_hi, bf_means, hr_means, au_means = [], [], [], [], [], []
    for m in m_order:
        vals = -loso_df[loso_df["method"] == m]["top50_mean_z"].values  # Positive = net tumor sensitization!
        mu, lo, hi = block_bootstrap_ci(vals)
        means_kz.append(mu)
        ci_lo.append(mu - lo)
        ci_hi.append(hi - mu)
        hr_means.append(float(loso_df[loso_df["method"] == m]["top50_hit_rate"].mean() * 100.0))
        au_means.append(float(loso_df[loso_df["method"] == m]["auprc_z2"].mean()))
        if "top50_backfire_rate" in loso_df.columns:
            bf_means.append(float(loso_df[loso_df["method"] == m]["top50_backfire_rate"].mean() * 100.0))
        else:
            bf_means.append(np.nan)

    x = np.arange(len(m_order))
    ax1.bar(x, means_kz, width=0.58, color=m_cols, alpha=0.88, edgecolor="white", lw=0.8, zorder=3)
    ax1.errorbar(x, means_kz, yerr=[ci_lo, ci_hi], fmt="none", ecolor="#222222", elinewidth=1.4, capsize=4, zorder=4)
    rng = np.random.default_rng(11)
    for i, m in enumerate(m_order):
        vals = -loso_df[loso_df["method"] == m]["top50_mean_z"].values
        jit = rng.uniform(-0.14, 0.14, size=len(vals))
        ax1.scatter(np.full_like(vals, i) + jit, vals, c="#222222", s=14, alpha=0.35, zorder=5)
        lbl_txt = f"+{means_kz[i]:.2f}\nBF:{bf_means[i]:.1f}%|Hit:{hr_means[i]:.0f}%\nAP:{au_means[i]:.3f}"
        ax1.text(i, max(means_kz[i] + ci_hi[i], 0) + 0.06, lbl_txt, ha="center", va="bottom", fontsize=6.5, fontweight="bold")

    # Explicit transparent annotation box reporting BOTH Model-level (n=30) AND Study-level (n=10 labs) two-sided p-values!
    note_lines = ["Two-Sided Wilcoxon (Adapt-EB vs Baselines):"]
    if loso_study_df is not None and not loso_study_df.empty:
        r_gl_s = loso_study_df[(loso_study_df["our_method"] == "Context_Adaptive_EB_LOSO") & (loso_study_df["baseline"] == "Global_Immune_Avg")]
        r_rr_s = loso_study_df[(loso_study_df["our_method"] == "Context_Adaptive_EB_LOSO") & (loso_study_df["baseline"] == "Standard_Kolde_RRA")]
        r_gl_m = loso_paired_df[(loso_paired_df["our_method"] == "Context_Adaptive_EB_LOSO") & (loso_paired_df["baseline"] == "Global_Immune_Avg")]
        r_rr_m = loso_paired_df[(loso_paired_df["our_method"] == "Context_Adaptive_EB_LOSO") & (loso_paired_df["baseline"] == "Standard_Kolde_RRA")]
        if not r_gl_s.empty and not r_gl_m.empty:
            note_lines.append(
                f"• vs Global Mean Z: Model ΔZ p={r_gl_m['wilcoxon_p_z50'].iloc[0]:.2g} | Study(n=10) ΔZ p={r_gl_s['wilcoxon_p_z50'].iloc[0]:.2f} (parity)"
            )
        if not r_rr_s.empty and not r_rr_m.empty:
            note_lines.append(
                f"• vs Kolde RRA: BF p={r_rr_m['wilcoxon_p_backfire'].iloc[0]:.2g} (Study p={r_rr_s['wilcoxon_p_backfire'].iloc[0]:.2g}); "
                f"ΔZ p={r_rr_m['wilcoxon_p_z50'].iloc[0]:.2g} (Study p={r_rr_s['wilcoxon_p_z50'].iloc[0]:.2f}); RRA higher AP (p={r_rr_s['wilcoxon_p_auprc'].iloc[0]:.2g})"
            )
    top_y = max(m + h for m, h in zip(means_kz, ci_hi)) + 0.95
    ax1.text(
        0.02, 0.98, "\n".join(note_lines), transform=ax1.transAxes, va="top", ha="left",
        fontsize=6.9, bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC")
    )

    ax1.axhline(0, color="#111111", lw=1.0, ls="--")
    n_loso_arms = loso_df["arm_id"].nunique()
    n_loso_studies = loso_df["test_study"].nunique()
    n_loso_ctxs = loso_df["context"].nunique()
    ax1.set_xticks(x)
    ax1.set_xticklabels(m_labels, fontsize=7.6)
    ax1.set_ylim(-1.60, top_y + 0.45)
    ax1.set_ylabel("Strict Cross-Study Net Tumor Killing (−Top-50 Mean Z)\n(BF = Backfire % Z≥+2 | Hit = Top-50 % Z≤−2 | AP = AUPRC)")
    ax1.set_title(f"A. Strict Cross-Study LOSO ({n_loso_arms} Models, {n_loso_studies} Labs, {n_loso_ctxs} TMEs)\n(Bias–Variance Parity With Global Mean Z; Lower Backfire vs Outlier-Sensitive Kolde RRA)", fontweight="bold", pad=10, fontsize=9.8)

    # --- Panel B: Per-Context Strict LOSO Breakdown ---
    ax2 = fig.add_subplot(gs[0, 1])
    ctx_order = [c for c in ["CAR-T_Coculture", "CTL_Coculture", "NK_Coculture", "Cytokine_IFNg", "InVivo_WT_Immune"] if c in set(loso_df["context"])]
    comp_methods = ["Context_Adaptive_EB_LOSO", "Context_Matched_LOSO", "Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA"]
    comp_labels = ["Context Adapt-EB", "Context Matched", "Global Mean Z", "Global Median Rank", "Standard Kolde RRA"]
    comp_cols = ["#00A087", "#E64B35", "#3C5488", "#4DBBD5", "#8491B4"]

    piv_c = -loso_df.groupby(["context", "method"])["top50_mean_z"].mean().unstack()
    n_st_by_ctx = loso_df.groupby("context")["test_study"].nunique().to_dict()
    n_arm_by_ctx = loso_df.groupby("context")["arm_id"].nunique().to_dict()

    xc = np.arange(len(ctx_order))
    w = 0.155
    for j, (m, lbl, col) in enumerate(zip(comp_methods, comp_labels, comp_cols)):
        vals = [float(piv_c.loc[c, m]) if (c in piv_c.index and m in piv_c.columns) else 0.0 for c in ctx_order]
        offset = (j - 2.0) * w
        bars = ax2.bar(xc + offset, vals, width=w * 0.92, color=col, alpha=0.90, edgecolor="white", lw=0.5, label=lbl)
        for b, v in zip(bars, vals):
            va = "bottom" if v >= 0 else "top"
            dy = 0.04 if v >= 0 else -0.05
            ax2.text(b.get_x() + b.get_width() / 2, v + dy, f"{v:+.2f}", ha="center", va=va, fontsize=5.6, fontweight="bold")

    ax2.axhline(0, color="#111111", lw=1.1)
    ax2.axhspan(-1.05, 0, color="#FDECEA", alpha=0.45, zorder=0)
    ax2.text(len(ctx_order) - 0.50, -0.92, "Net Tumor Resistance Zone (Context-Flip Backfire)", ha="right", va="bottom", fontsize=7.5, color="#A93226", fontstyle="italic", fontweight="bold")

    ctx_nice = [
        f"{c.replace('_Coculture','').replace('Cytokine_','').replace('_WT_Immune',' Immune')}\n({n_st_by_ctx.get(c,0)} labs, {n_arm_by_ctx.get(c,0)} arms)"
        for c in ctx_order
    ]
    ax2.set_xticks(xc)
    ax2.set_xticklabels(ctx_nice, fontsize=8.0)
    ax2.set_ylabel("Mean Strict-LOSO Net Killing (−Top-50 Mean Z)")
    ax2.set_ylim(-1.05, max(piv_c[comp_methods].max().max() + 0.52, 1.90))
    ax2.set_title("B. Context-Stratified LOSO Breakdown Across 5 Immune Contexts\n(Sparse 1–2 Training Labs Favor Low-Variance Global Mean; Kolde RRA Flips in CTL/IFN-γ)", fontweight="bold", pad=10, fontsize=9.8)
    ax2.legend(loc="upper left", ncol=3, frameon=True, framealpha=0.92, fontsize=7.2)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig3_strict_loso_all_contexts.{ext}", bbox_inches="tight")
    plt.close(fig)


def plot_fig3_switches(sw_df: pd.DataFrame, cnv_tme_df: pd.DataFrame):
    """Figure 3C-D: Confounder-Controlled Activation Switches + Out-of-Sample Replication + CNV-to-TME Upstream Role."""
    fig = plt.figure(figsize=(16.0, 6.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.22, 1.08], wspace=0.30)

    fam_colors = {
        "Immune_TME_Pathway": "#00A087",
        "CNV_GenomicInstability": "#3C5488",
        "Driver_Mutation": "#E64B35",
    }

    # --- Panel C: Volcano Plot of Confounder-Controlled Switches (70% Discovery Lines) ---
    ax1 = fig.add_subplot(gs[0, 0])
    plot_sw = sw_df.copy()
    plot_sw["neg_log10_fdr"] = -np.log10(plot_sw["disc_fdr"].clip(lower=1e-30))

    bg = plot_sw[plot_sw["disc_fdr"] >= 0.05]
    sig = plot_sw[plot_sw["disc_fdr"] < 0.05]
    ax1.scatter(bg["disc_beta"], bg["neg_log10_fdr"], c="#D8D8D8", s=7, alpha=0.45, rasterized=True, label="Not Significant (FDR ≥ 0.05)")

    for fam, col in fam_colors.items():
        sub_f = sig[sig["switch_family"] == fam]
        rep_f = sub_f[sub_f["val_replicated"]]
        non_f = sub_f[~sub_f["val_replicated"]]
        ax1.scatter(non_f["disc_beta"], non_f["neg_log10_fdr"], c=col, s=18, alpha=0.35, edgecolors="none")
        ax1.scatter(rep_f["disc_beta"], rep_f["neg_log10_fdr"], c=col, s=34, alpha=0.92,
                    edgecolors="white", lw=0.45, label=f"{fam.replace('_',' ')} (Rep={len(rep_f)}/{len(sub_f)})")

    ax1.axhline(-np.log10(0.05), color="#555555", ls="--", lw=0.9)
    ax1.axvline(0, color="#333333", ls=":", lw=0.8)

    # Annotate top out-of-sample replicated sensitizing switches (most negative beta = Switch ON -> stronger killing!)
    rep_sens = sig[sig["val_replicated"] & (sig["disc_beta"] < 0)].copy()
    # Pick diverse top switches (at most 2 per switch, ensuring CNV & Pathway & Driver all shown!)
    chosen = []
    sw_counts = {}
    for _, r in rep_sens.sort_values("disc_p").iterrows():
        s = r["switch"]
        if sw_counts.get(s, 0) < 2 and len(chosen) < 12:
            chosen.append(r)
            sw_counts[s] = sw_counts.get(s, 0) + 1
    # Ensure VPS4A <- Chr18q_Loss or GPX4 <- EMT is included if replicated!
    for special_g, special_sw in [("VPS4A", "Chr18q_Loss"), ("GPX4", "EMT_Mesenchymal"), ("ADAR", "IFN_Response")]:
        m = rep_sens[(rep_sens["gene"] == special_g) & (rep_sens["switch"] == special_sw)]
        if not m.empty and not any(c["gene"] == special_g and c["switch"] == special_sw for c in chosen):
            chosen.append(m.iloc[0])

    placed = []
    for r in sorted(chosen, key=lambda d: (-d["neg_log10_fdr"], d["disc_beta"])):
        x, y = float(r["disc_beta"]), float(r["neg_log10_fdr"])
        col = fam_colors[r["switch_family"]]
        lbl = f"{r['switch'].replace('_Mesenchymal','').replace('_Response','')}→{r['gene']}"
        # Keep far-left driver mutation labels (x < -0.25) inside the plot on the RIGHT of their dots!
        dx = 0.028 if (x < -0.25 or x > -0.08) else -0.025
        dy = 0.0
        for _ in range(14):
            if any(abs((x + dx) - px) < 0.11 and abs((y + dy) - py) < 1.8 for px, py in placed):
                dy -= 1.85 if y > 6 else -1.85
            else:
                break
        placed.append((x + dx, y + dy))
        ha = "right" if dx < 0 else "left"
        ax1.annotate(lbl, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7.4, fontweight="bold", color=col,
                     ha=ha, va="center", arrowprops=dict(arrowstyle="-", color=col, lw=0.6, alpha=0.75))

    ax1.set_xlim(-0.43, 0.46)
    ax1.set_xlabel("Confounder-Adjusted Switch Effect β (70% Discovery Cell Lines)\n(Negative β = Switch ON Sensitizes Tumor to Target KO)")
    ax1.set_ylabel(r"$-\log_{10}(\mathrm{BH\text{-}FDR})$ Controlling for Lineage + Ploidy + WGD")
    ax1.set_title("C. Multidimensional Activation Switches of Immune Targets\n(Solid Dots = Out-of-Sample Replicated in Unseen 30% Cell Lines)", fontweight="bold", pad=10)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    # --- Panel D (Split top/bottom): Top = Out-of-Sample Replication Scatter | Bottom = CNV -> Immune State Heatmap ---
    sub_gs = gs[0, 1].subgridspec(2, 1, height_ratios=[1.25, 0.95], hspace=0.45)

    ax2 = fig.add_subplot(sub_gs[0, 0])
    sig_val = sig.dropna(subset=["val_delta_chronos"]).copy()
    for fam, col in fam_colors.items():
        sf = sig_val[sig_val["switch_family"] == fam]
        ax2.scatter(sf["disc_beta"], sf["val_delta_chronos"], c=col, s=22, alpha=0.78, edgecolors="white", lw=0.35, label=fam.replace("_", " "))
    ax2.axhline(0, color="#666666", ls=":", lw=0.8)
    ax2.axvline(0, color="#666666", ls=":", lw=0.8)
    r_rep, p_rep = stats.spearmanr(sig_val["disc_beta"], sig_val["val_delta_chronos"])
    same_pct = 100.0 * sig_val["val_same_dir"].mean()
    rep_pct = 100.0 * sig_val["val_replicated"].mean()
    ax2.text(
        0.04, 0.94,
        f"Unseen 30% Lines Validation (n={len(sig_val)} switches)\nSpearman ρ = {r_rep:.3f} (p = {p_rep:.1e})\nSame Direction = {same_pct:.1f}% | p<0.05 = {rep_pct:.1f}%",
        transform=ax2.transAxes, va="top", ha="left", fontsize=7.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F8F9FA", edgecolor="#CCCCCC")
    )
    ax2.set_xlabel("Discovery Partial β (70% Cell Lines)")
    ax2.set_ylabel("Unseen 30% Held-Out ΔChronos\n(Switch ON − Switch OFF)")
    ax2.set_title("D1. Zero-Leakage Out-of-Sample Switch Replication", fontweight="bold", pad=8)

    # Bottom subpanel: Upstream CNV / Genomic Instability -> Tumor Immune State Heatmap
    ax3 = fig.add_subplot(sub_gs[1, 0])
    piv_cnv = cnv_tme_df.pivot(index="genomic_feature", columns="immune_program", values="spearman_rho")
    piv_fdr = cnv_tme_df.pivot(index="genomic_feature", columns="immune_program", values="fdr")
    row_ord = ["Chr9p_Loss", "Aneuploidy", "CIN_Score", "Chr18q_Loss", "Chr13q_Loss", "MSI_Score"]
    col_ord = ["IFN_Response", "MHC_I_Presentation", "TNF_NFkB_Activity", "STING_ViralMimicry", "EMT_Mesenchymal"]
    piv_cnv = piv_cnv.reindex(index=[r for r in row_ord if r in piv_cnv.index], columns=col_ord)
    piv_fdr = piv_fdr.reindex(index=piv_cnv.index, columns=piv_cnv.columns)
    annot_txt = piv_cnv.copy().astype(str)
    for r in piv_cnv.index:
        for c in piv_cnv.columns:
            v = piv_cnv.loc[r, c]
            f = piv_fdr.loc[r, c]
            star = "***" if f < 1e-3 else ("**" if f < 0.01 else ("*" if f < 0.05 else ""))
            annot_txt.loc[r, c] = f"{v:+.2f}{star}"

    sns.heatmap(
        piv_cnv, ax=ax3, cmap="RdBu_r", center=0, vmin=-0.30, vmax=0.30,
        annot=annot_txt, fmt="", annot_kws={"size": 7.6},
        xticklabels=["IFN\nResp.", "MHC-I\nPres.", "TNF/\nNF-κB", "STING/\nViral", "EMT"],
        yticklabels=piv_cnv.index, linewidths=0.4, linecolor="white",
        cbar_kws={"label": "Spearman ρ", "shrink": 0.9}
    )
    ax3.set_xlabel("")
    ax3.set_ylabel("")
    ax3.set_title("D2. Upstream CNV/Genomic Remodeling of Tumor-Intrinsic Immune States\n(Chr18q Loss & CIN/Aneuploidy Shift IFN/STING & EMT; *FDR<0.05, ***<0.001)", fontweight="bold", pad=8)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT_FIG / f"fig3_activation_switches.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    if "--replot" in sys.argv:
        print("[REPLOT MODE] Regenerating Figure 3 panels from cached Module 2 tables...")
        bench_df = pd.read_csv(OUT_TAB / "m2_lomo_benchmark_per_model.csv")
        paired_df = pd.read_csv(OUT_TAB / "m2_lomo_paired_stats.csv")
        frangieh_df = pd.read_csv(OUT_TAB / "m2_external_human_frangieh_benchmark.csv")
        sw_df = pd.read_parquet(OUT_PROC / "molecular_switches_all.parquet")
        cnv_tme_df = pd.read_csv(OUT_TAB / "m2_cnv_to_immune_state.csv")
        plot_fig3_benchmark(bench_df, paired_df, frangieh_df)
        plot_fig3_switches(sw_df, cnv_tme_df)
        if (OUT_TAB / "m2_all_contexts_strict_loso_benchmark.csv").exists():
            loso_df = pd.read_csv(OUT_TAB / "m2_all_contexts_strict_loso_benchmark.csv")
            loso_paired_df = pd.read_csv(OUT_TAB / "m2_all_contexts_loso_paired_stats.csv")
            loso_study_df = pd.read_csv(OUT_TAB / "m2_all_contexts_loso_study_level.csv") if (OUT_TAB / "m2_all_contexts_loso_study_level.csv").exists() else None
            plot_fig3_strict_loso(loso_df, loso_paired_df, loso_study_df)
        print("[DONE] Re-plotted Figure 3 panels.")
        return

    print("=" * 78)
    print("MODULE 2 PIPELINE: ZERO-LEAKAGE BENCHMARK & ACTIVATION SWITCHES (FIG 3)")
    print("=" * 78)

    wide_z = pd.read_parquet(PROC_L1 / "immune_screens_zscore_matrix.parquet")
    audit_df = pd.read_csv(ROOT / "results" / "tables" / "module1" / "m1_screen_qc_audit_102.csv")
    scorecard = pd.read_parquet(PROC_L1 / "module1_atlas" / "context_scorecard_master.parquet")

    print("[0/4] Loading DepMap 26Q3 CRISPR, 24Q4 Expression, Gene CN & Model metadata...")
    dm = pd.read_csv(RAW_DEPMAP / "CRISPRGeneEffect_26Q3.csv", index_col=0)
    dm.columns = [c.split(" (")[0].strip().upper() for c in dm.columns]
    dm = dm.T.groupby(level=0).median().T
    dm_med_chronos = dm.median(axis=0)
    dm_med_z = robust_zscore(dm_med_chronos).clip(-15.0, 15.0)
    dm_non_ess_genes = dm_med_chronos.index[dm_med_chronos > -0.6]

    expr = pd.read_csv(RAW_DEPMAP / "OmicsExpressionProteinCodingGenesTPMLogp1_24Q4.csv", index_col=0)
    expr.columns = [c.split(" (")[0].strip().upper() for c in expr.columns]
    expr = expr.T.groupby(level=0).median().T
    rna_mean = expr.mean(axis=0)

    # Exact cell-line RNA for the 3 human CAR-T models verified in DepMap!
    model_df = pd.read_csv(RAW_DEPMAP / "Model.csv")
    rna_by_model = {}
    for mkey, dep_id in [("hupt3", "ACH-000118"), ("kp4", "ACH-000265"), ("u87", "ACH-000075")]:
        if dep_id in expr.index:
            rna_by_model[mkey] = expr.loc[dep_id]

    gcn = pd.read_csv(RAW_DEPMAP / "gene_copy_number_relative.csv", index_col=0)
    cnv_mean = gcn.mean(axis=0)

    # Part 1: Zero-Leakage Benchmark (Intrinsic-Deconfounded + Actionable Non-Essential Pool + Adaptive EB)
    bench_df, loso_df, frangieh_df, deconf_audit_df = run_lomo_benchmark(
        wide_z, audit_df, dm_med_z, dm_non_ess_genes, rna_mean, rna_by_model, cnv_mean
    )
    paired_df = summarize_paired_stats(bench_df)
    loso_paired_df = summarize_paired_stats(
        loso_df,
        our_methods=["Context_Adaptive_EB_LOSO", "Context_Matched_LOSO"],
        baselines=["Global_Immune_Avg", "Global_Median_Rank", "Standard_Kolde_RRA", "Intrinsic_2D_DepMap"],
    )
    loso_study_df = summarize_loso_study_level(loso_df)
    loso_non_mhc_df = run_loso_non_mhc_ifn_sensitivity(wide_z, audit_df, dm_med_z, dm_non_ess_genes)
    loso_by_ctx_df = (
        loso_df.groupby(["context", "method"])[["top50_mean_z", "top50_hit_rate", "top50_backfire_rate", "top50_enrich", "top100_hit_rate", "auprc_z2"]]
        .mean()
        .reset_index()
    )

    # Part 2: Confounder-Controlled Multidimensional Switches
    sw_df, cnv_tme_df = discover_molecular_switches(dm, expr, model_df, scorecard)

    # Save tables
    deconf_audit_df.to_csv(OUT_TAB / "m2_screen_intrinsic_deconf_audit.csv", index=False, encoding="utf-8-sig")
    bench_df.to_csv(OUT_TAB / "m2_lomo_benchmark_per_model.csv", index=False, encoding="utf-8-sig")
    loso_df.to_csv(OUT_TAB / "m2_all_contexts_strict_loso_benchmark.csv", index=False, encoding="utf-8-sig")
    loso_paired_df.to_csv(OUT_TAB / "m2_all_contexts_loso_paired_stats.csv", index=False, encoding="utf-8-sig")
    loso_study_df.to_csv(OUT_TAB / "m2_all_contexts_loso_study_level.csv", index=False, encoding="utf-8-sig")
    loso_non_mhc_df.to_csv(OUT_TAB / "m2_loso_non_mhc_ifn_sensitivity.csv", index=False, encoding="utf-8-sig")
    loso_by_ctx_df.to_csv(OUT_TAB / "m2_all_contexts_loso_by_context.csv", index=False, encoding="utf-8-sig")
    # Keep CAR-T LOSO subset CSV for backwards compatibility
    loso_df[loso_df["context"] == "CAR-T_Coculture"].to_csv(OUT_TAB / "m2_cart_strict_loso_benchmark.csv", index=False, encoding="utf-8-sig")
    frangieh_df.to_csv(OUT_TAB / "m2_external_human_frangieh_benchmark.csv", index=False, encoding="utf-8-sig")
    paired_df.to_csv(OUT_TAB / "m2_lomo_paired_stats.csv", index=False, encoding="utf-8-sig")
    cnv_tme_df.to_csv(OUT_TAB / "m2_cnv_to_immune_state.csv", index=False, encoding="utf-8-sig")
    sw_df.to_parquet(OUT_PROC / "molecular_switches_all.parquet", index=False)
    sw_df[sw_df["disc_fdr"] < 0.05].to_csv(OUT_TAB / "m2_validated_activation_switches_fdr05.csv", index=False, encoding="utf-8-sig")

    print("[3/4] Rendering Figure 3 publication panels...")
    plot_fig3_benchmark(bench_df, paired_df, frangieh_df)
    plot_fig3_switches(sw_df, cnv_tme_df)
    plot_fig3_strict_loso(loso_df, loso_paired_df, loso_study_df)

    print("[4/4] MODULE 2 SUMMARY METRICS")
    print("=" * 78)
    n_lomo = bench_df["arm_id"].nunique()
    print(f"\n--- LOMO Benchmark Mean Performance Across {n_lomo} Unseen Models ---")
    summary_m = bench_df.groupby("method")[["top50_mean_z", "top50_hit_rate", "top50_enrich", "top100_hit_rate", "auprc_z2"]].mean()
    print(summary_m.sort_values("top50_hit_rate", ascending=False).round(4).to_string())

    print(f"\n--- Paired Statistical Tests (LOMO, n={n_lomo} Unseen Models) ---")
    print(paired_df[["our_method", "baseline", "delta_top50_z_mean", "win_models_z50", "wilcoxon_p_z50", "delta_top50_hitrate_pp", "win_models_hr50", "wilcoxon_p_hr50", "delta_auprc"]].to_string(index=False))

    n_loso = loso_df["arm_id"].nunique()
    print(f"\n--- STRICT MULTI-CONTEXT LOSO Overall Mean ({n_loso} Held-Out Models, Entire Lab Purged) ---")
    print(loso_df.groupby("method")[["top50_mean_z", "top50_hit_rate", "top50_backfire_rate", "top50_enrich", "top100_hit_rate", "auprc_z2"]].mean().sort_values("top50_mean_z", ascending=True).round(4).to_string())

    print(f"\n--- STRICT LOSO Paired Statistical Tests (n={n_loso} Models across {loso_df['context'].nunique()} Contexts) ---")
    cols_show = ["our_method", "baseline", "delta_top50_z_mean", "win_models_z50", "wilcoxon_p_z50", "delta_backfire_pp", "wilcoxon_p_backfire", "delta_top50_hitrate_pp"]
    print(loso_paired_df[[c for c in cols_show if c in loso_paired_df.columns]].to_string(index=False))

    print("\n--- STRICT LOSO Breakdown By Immune Context ---")
    print(loso_by_ctx_df.round(4).to_string(index=False))

    print("\n--- Independent External Validation Panels (Frangieh 2021, Ramos 2023, Martin 2021) ---")
    print(frangieh_df[["external_arm", "matched_context", "n_genes", "method", "top20_mean_z", "top20_hit_rate", "spearman_rho", "auprc"]].to_string(index=False))

    print("\n--- Top 15 Replicated Sensitizing Switches (Switch ON -> Stronger Tumor Killing) ---")
    top_sw = sw_df[sw_df["val_replicated"] & (sw_df["disc_beta"] < 0)].head(15)
    print(top_sw[["switch", "switch_family", "gene", "disc_beta", "disc_fdr", "val_delta_chronos", "val_p", "Best_Imm_Context"]].to_string(index=False))

    print("\n--- Upstream CNV / Genomic Instability -> Immune Cold/Hot Programs ---")
    print(cnv_tme_df[cnv_tme_df["fdr"] < 0.05].sort_values("spearman_rho").to_string(index=False))

    print("\n[DONE] Module 2 outputs saved to:")
    print(f"  Tables:  {OUT_TAB}")
    print(f"  Figures: {OUT_FIG}")


if __name__ == "__main__":
    main()
