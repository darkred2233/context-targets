"""Read-only MGI-HGNC orthology alignment, species-context audit,
and study-count shrinkage sensitivity check without altering frozen R4 files.
"""

from importlib import import_module
import warnings

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from immune_audit_common import ROOT, POOL, legacy, z
from router_stats import Fold
from screen_arms import build_arm_matrix

p27 = import_module("27_p0_blind_audit")
r4 = import_module("30_r4_discover")
OUT = ROOT / "results/tables/r4_patch"


def aggregate(core_pool, wide, med):
    mat_orth, arm_df = build_arm_matrix(wide, core_pool, z(med))
    genes = mat_orth.index.intersection(med[med > -0.6].index).sort_values()
    fold = Fold(arm_df, mat_orth.to_numpy().T, mat_orth.index.get_indexer(genes), POOL[0])
    env = np.stack([fold.context(c, fold.context_mask[c])[0][fold.eligible] for c in fold.contexts])
    return pd.DataFrame(env.T, index=genes, columns=fold.contexts)


def main():
    r4.verify()
    OUT.mkdir(parents=True, exist_ok=True)
    mm_map_raw, human_approved = p27.orthology()
    mapping = {k.upper(): v.upper() for k, v in mm_map_raw.items()}
    if len(mapping) != len(mm_map_raw):
        raise ValueError("Ambiguous uppercase MGI keys")
    disc = pd.read_csv(r4.OUT / "discover.csv", index_col="gene").sort_index()
    qc = pd.read_csv(r4.QC)
    core = qc[(qc.qc_tier == "CORE_GENOMEWIDE") & (qc.perturbation_side == "Cancer_Cell")].copy()
    core["model_key"] = core.cell_line.map(legacy.canonical_model_key)

    # 导出“物种 x 免疫环境”真实臂分布表（披露跨物种共线性边界）
    keys = ["refined_context", "study_id", "model_key"]
    if core.groupby(keys).species.nunique().ne(1).any():
        raise ValueError("Cannot assign one species to each merged arm")
    arms_all = core.drop_duplicates(keys)
    sp_tab = pd.crosstab(arms_all["refined_context"], arms_all["species"], margins=True)
    sp_tab.to_csv(OUT / "species_by_context_arms.csv")
    print("=== 物种 x 免疫环境（47 个核心合并臂）===")
    print(sp_tab.to_string())

    core_pool = core[core.refined_context.isin(POOL)].copy()
    # Start with the sealed matrix. A control rebuild must reproduce all
    # six context scores before attributing any differences to symbol changes.
    wide = pd.read_parquet(r4.MAT, columns=list(core_pool.screen_id))
    mm_sids = core_pool.loc[core_pool.species.eq("Mus_musculus"), "screen_id"]
    mouse = wide[mm_sids].dropna(how="all")
    human = wide.drop(columns=mm_sids)

    def aligned(strict):
        symbols = mouse.index.map(
            lambda g: mapping.get(g, g if not strict and g in human_approved else None)
        )
        translated = mouse.groupby(symbols).median()
        return human.join(translated, how="outer").dropna(how="all")

    dm = pd.read_csv(ROOT / "data_raw/crispr_depmap/CRISPRGeneEffect_26Q3.csv", index_col=0)
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    med = dm.T.groupby(level=0).median().median(axis=1)
    baseline = aggregate(core_pool, wide, med).loc[disc.index, POOL]
    np.testing.assert_allclose(baseline, disc[POOL], atol=1e-6, equal_nan=True)
    fixed = aggregate(core_pool, aligned(False), med).loc[disc.index, POOL]
    strict = aggregate(core_pool, aligned(True), med).reindex(index=disc.index, columns=POOL)
    studies = core_pool.groupby("refined_context").study_id.nunique().loc[POOL]
    weights = studies / (studies + 1)
    pd.DataFrame({"n_studies": studies, "weight": weights}).to_csv(OUT / "context_weights.csv")
    # Fixed sensitivity weights, normalized over each gene's observed contexts.
    shrunk = -fixed.mul(weights).sum(axis=1) / fixed.notna().dot(weights)
    patch_df = pd.DataFrame(
        {
            "measured_contexts_orth": fixed.count(axis=1),
            "core_orthology_fixed": -fixed.mean(axis=1),
            "core_orthology_and_shrunk": shrunk,
            "worst_context_z_orth": fixed.max(axis=1),
            "measured_contexts_strict": strict.count(axis=1),
            "tail_strict_1to1": -strict.mean(axis=1) + disc.bonus,
        }
    )
    for name, mask in {
        "gained": fixed.notna() & baseline.isna(),
        "lost": fixed.isna() & baseline.notna(),
    }.items():
        patch_df[name + "_contexts"] = mask.apply(lambda row: "|".join(row.index[row]), axis=1)

    merged = disc[
        [
            "core",
            "bonus",
            "tail",
            "Core",
            "Tail",
            "Global_Immune_Avg",
            "Global",
            "measured_contexts",
            "Worst_Context_Z",
        ]
    ].join(patch_df, how="left", validate="one_to_one")
    merged["tail_orthology_fixed"] = merged["core_orthology_fixed"] + merged["bonus"]
    merged["tail_orthology_and_shrunk"] = merged["core_orthology_and_shrunk"] + merged["bonus"]
    merged["Tail_Rank_Orth"] = (
        merged["tail_orthology_fixed"].rank(method="first", ascending=False).astype(int)
    )
    merged["Tail_Rank_Orth_Shrunk"] = (
        merged["tail_orthology_and_shrunk"].rank(method="first", ascending=False).astype(int)
    )
    merged["restored_mouse_contexts"] = merged["measured_contexts_orth"] - merged["measured_contexts"]
    merged["Tail_Rank_Strict"] = (
        merged["tail_strict_1to1"].rank(method="first", ascending=False).astype("Int64")
    )
    merged.sort_values("Tail").to_csv(OUT / "orthology_and_weight_sensitivity_full.csv")

    rho_orth = merged["tail"].corr(merged["tail_orthology_fixed"], method="spearman")
    rho_shrunk = merged["tail"].corr(merged["tail_orthology_and_shrunk"], method="spearman")
    rho_tail_glob = merged["tail"].corr(-merged["Global_Immune_Avg"], method="spearman")
    r_tail_glob = merged["tail"].corr(-merged["Global_Immune_Avg"], method="pearson")

    top25_orig = set(merged.nsmallest(25, "Tail").index)
    top25_orth = set(merged.nsmallest(25, "Tail_Rank_Orth").index)
    top25_shrunk = set(merged.nsmallest(25, "Tail_Rank_Orth_Shrunk").index)
    top50_tail = set(merged.nsmallest(50, "Tail").index)
    top50_glob = set(merged.nsmallest(50, "Global").index)

    summary = pd.DataFrame(
        [
            dict(metric="Spearman_Tail_vs_OrthologyFixed", value=round(rho_orth, 5)),
            dict(metric="Spearman_Tail_vs_OrthologyPlusStudyShrinkage", value=round(rho_shrunk, 5)),
            dict(metric="Top25_Overlap_Orig_vs_OrthologyFixed", value=len(top25_orig & top25_orth)),
            dict(
                metric="Top25_Overlap_Orig_vs_OrthologyPlusShrinkage", value=len(top25_orig & top25_shrunk)
            ),
            dict(
                metric="Genes_With_Restored_Mouse_Contexts",
                value=int((merged["restored_mouse_contexts"] > 0).sum()),
            ),
            dict(metric="Genes_With_Fewer_Contexts", value=int((merged.restored_mouse_contexts < 0).sum())),
            dict(metric="Strict_1to1_Scored", value=merged.tail_strict_1to1.count()),
            dict(
                metric="Spearman_Tail_vs_Strict_1to1",
                value=round(merged["tail"].corr(merged.tail_strict_1to1, method="spearman"), 5),
            ),
            dict(
                metric="Top25_Overlap_Orig_vs_Strict_1to1",
                value=len(top25_orig & set(merged.nsmallest(25, "Tail_Rank_Strict").index)),
            ),
            dict(metric="Pearson_Tail_vs_NegGlobal", value=round(r_tail_glob, 5)),
            dict(metric="Spearman_Tail_vs_NegGlobal", value=round(rho_tail_glob, 5)),
            dict(metric="Top50_Overlap_Tail_vs_Global", value=len(top50_tail & top50_glob)),
        ]
    )
    summary.to_csv(OUT / "orthology_and_weight_summary.csv", index=False)
    print("\n=== 同源翻译与环境降权敏感性核验结果 ===")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    with warnings.catch_warnings(), threadpool_limits(limits=1):
        warnings.filterwarnings("ignore", message="Mean of empty slice", module="router_stats")
        main()
