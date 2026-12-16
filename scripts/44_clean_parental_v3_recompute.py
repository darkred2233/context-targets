"""Recompute parental KO rankings, variance, paired contrasts and strict LOSO."""

from importlib import import_module
import json
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from immune_audit_common import POOL, legacy, z
from router_stats import Fold, robust_z
from screen_arms import build_arm_matrix

ROOT = Path(__file__).resolve().parents[1]
d1 = import_module("17_diag_d1_variance_decomposition")
p27 = import_module("27_p0_blind_audit")
r4 = import_module("30_r4_discover")
OUT = ROOT / "results/tables/v3_clean"


NON_PARENTAL_OR_NON_KO = {
    "ICRAFT_ICR512",  # CRISPRa gain-of-function SAM library (PMID 35338135), opposite polarity to KO
    "ICRAFT_ICR85",  # Engineered koIFNGR1 D10 knockout background (PMID 31303383)
}


def verify_symbol_inputs():
    """Check just the two sealed nomenclature sources needed by this stage."""
    hashes = json.loads(p27.SEAL.read_text(encoding="utf-8"))
    for source in ("MGI", "HGNC"):
        path = p27.DATA / p27.FILES[source]
        key = path.relative_to(ROOT).as_posix()
        if p27.digest(path) != hashes.get(key):
            raise ValueError(f"Seal mismatch: {key}")


def align_orthology_and_hgnc(
    wide_df: pd.DataFrame, screens_meta: pd.DataFrame, depmap_index: pd.Index
) -> pd.DataFrame:
    """Harmonize human HGNC previous/alias symbols and map mouse MGI symbols to human HGNC."""
    mm_map_raw, human_approved = p27.orthology()
    app_upper = {s.upper() for s in human_approved}
    hgnc = pd.read_csv(
        p27.DATA / p27.FILES["HGNC"], sep="\t", dtype=str, keep_default_na=False
    )
    # DepMap 22Q4 and the screen libraries distinguish RSC1A1 (6248)
    # from DDI2 (84301), despite the latter listing the former as a previous name.
    app_upper.add("RSC1A1")
    prev_map, ambig = {}, set()
    for row in hgnc[hgnc.status.eq("Approved")].itertuples():
        sym = row.symbol.upper()
        for col in (row.prev_symbol, row.alias_symbol):
            for tok in col.replace('"', "").split("|"):
                t = tok.strip().upper()
                if t and t not in app_upper:
                    if t in prev_map and prev_map[t] != sym:
                        ambig.add(t)
                    else:
                        prev_map[t] = sym
    for t in ambig:
        prev_map.pop(t, None)
    mm_map = {k.upper(): v.upper() for k, v in mm_map_raw.items()}
    # Restore X-linked G6pdx -> G6PD (dropped by strict 1:1 due to mouse retrotransposed G6pd2)
    mm_map["G6PDX"] = "G6PD"
    sub = wide_df[screens_meta.screen_id].copy()
    sub.index = sub.index.str.upper()
    hs_sids = screens_meta.loc[screens_meta.species.eq("Homo_sapiens"), "screen_id"]
    mm_sids = screens_meta.loc[screens_meta.species.eq("Mus_musculus"), "screen_id"]
    hs_df = (
        sub[hs_sids]
        .groupby(
            sub[hs_sids].index.map(
                lambda g: g if g in app_upper else prev_map.get(g, g)
            )
        )
        .median()
    )
    mm_df = (
        sub[mm_sids]
        .groupby(
            sub[mm_sids].index.map(
                lambda g: mm_map.get(g, prev_map.get(g, g if g in app_upper else None))
            )
        )
        .median()
    )
    aligned = hs_df.join(mm_df, how="outer")
    # Keep one row per harmonized symbol, labelled in the DepMap vintage
    # used for residualization, fold eligibility and the frozen candidate pool.
    restore = {}
    for old in depmap_index.intersection(list(prev_map)):
        current = prev_map[old]
        if current in depmap_index or current in restore:
            raise ValueError(f"Multiple DepMap names for {current}")
        restore[current] = old
    return aligned.rename(index=restore)


def compute_shrunk_scores(mat6, am6, target_index):
    """Stabilize partial coverage within contexts and use fixed total weight across them."""

    def standardize(series):
        return pd.Series(robust_z(series.to_numpy()), index=series.index)

    def stabilized(frame):
        coverage = frame.notna().sum(axis=1) / frame.shape[1]
        return standardize(frame.mean(axis=1) * np.sqrt(coverage))

    study_z, arm_z, weights = {}, {}, {}
    for ctx in POOL:
        group = am6.loc[am6.context.eq(ctx)]
        studies = pd.DataFrame(
            {
                study: standardize(mat6[unit.key].mean(axis=1))
                for study, unit in group.groupby("study")
            }
        )
        count = studies.shape[1]
        if not count:
            raise ValueError(f"No studies for {ctx}")
        study_z[ctx] = stabilized(studies)
        arm_z[ctx] = stabilized(mat6[group.key])
        weights[ctx] = count / (count + 2.0)

    w = pd.Series(weights, name="context_weight").rename_axis("context")
    env = pd.DataFrame(study_z).reindex(target_index)
    arms = pd.DataFrame(arm_z).reindex(target_index)
    tumor = env.mul(w).sum(axis=1, min_count=1) / w.sum()
    glob = standardize(arms.mul(w).sum(axis=1, min_count=1) / w.sum())
    return env, tumor, glob, w


def classify_tiers(env, fold, genes):
    """Use Fold's measured same-study/model edges, with the current context scores."""
    # Retain the historical heterogeneity test for non-flips only.
    base = pd.Series(fold.fit(fold.full), index=genes).reindex(env.index)
    tiers = pd.Series(np.where(base.eq(1), "C", "S"), index=env.index)
    flip = env.min(axis=1).le(-2.5) & env.max(axis=1).ge(2.5)
    selected = env.loc[flip, fold.contexts]
    if selected.empty:
        return tiers
    positions = genes.get_indexer(selected.index)
    if (positions < 0).any():
        raise ValueError("Missing fold data for a scored flip")
    n = len(fold.contexts)
    connected = np.zeros((n, n, len(selected)), dtype=bool)
    for _, i, j, measured in fold.edges:
        connected[i, j] |= measured[positions]
        connected[j, i] |= measured[positions]
    for k in range(n):
        connected |= connected[:, k, None, :] & connected[None, k, :, :]
    zvals = selected.to_numpy().T
    opposite = (zvals[:, None, :] <= -2.5) & (zvals[None, :, :] >= 2.5)
    supported = (connected & opposite).any(axis=(0, 1))
    tiers.loc[flip] = np.where(supported, "A1", "A2")
    return tiers


def score_historical(frame):
    """Only measured genes enter the sealed scorer. Append missing rows unscored."""
    frame = frame.sort_index().copy()
    frame["measured_contexts"] = frame[POOL].count(axis=1)
    observed = frame.measured_contexts.gt(0)
    scored = r4.score(frame.loc[observed], False)
    if observed.all():
        return scored
    missing = frame.loc[~observed].copy()
    missing["eligible"] = False
    missing["path"] = "insufficient_or_gate"
    for method in ("Core", "Global", "Tail", "RRA", "R4"):
        missing[method] = np.arange(len(scored) + 1, len(frame) + 1)
    return pd.concat([scored, missing]).sort_index()


def q1_direct_flips(mat, am, med, ctx_from, ctx_to):
    sub_mat = mat.loc[med[med > -0.6].index.intersection(mat.index)]
    a = am[am.context.eq(ctx_from)]
    b = am[am.context.eq(ctx_to)]
    flips = []
    for x in a.itertuples():
        for y in b.itertuples():
            if x.block == y.block:
                vx, vy = sub_mat[x.key].to_numpy(), sub_mat[y.key].to_numpy()
                common = np.flatnonzero(np.isfinite(vx) & np.isfinite(vy))
                ids = common[np.argsort(vx[common], kind="stable")[:100]]
                flips.append(int((vy[ids] >= 2.0).sum()))
    return float(np.mean(flips)) if flips else np.nan


def run_strict_loso(mat, am, med):
    genes = med[med > -0.6].index.intersection(mat.index)
    elig_idx = mat.index.get_indexer(genes)
    records = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    strict_recs = records[records.fold.eq("strict") & records.arm.isin(am.key)].copy()
    values = mat.to_numpy().T
    alarm_rows = []
    rank_rows = []
    alarm_genes_seen = set()
    assert len(strict_recs) == 36 and strict_recs.arm.is_unique
    for rec in strict_recs.itertuples():
        train = am[
            am.context.isin(POOL) & am.study.ne(rec.study) & am.model.ne(rec.model)
        ]
        expected_train = set(rec.train_ids.split("|")) & set(am.key)
        assert set(train.key) == expected_train and rec.arm not in set(train.key)
        ctx = Fold(train, values, elig_idx, rec.context)
        tier, _, pred, eb, comparable = ctx.fit(ctx.full, score=True, resolve=True)
        pred["Standard_Kolde_RRA"] = legacy.kolde_rra_score(mat[train.key]).to_numpy()[
            elig_idx
        ]
        pool = comparable & np.all(np.isfinite(list(pred.values())), axis=0)
        glob = pred["Global_Immune_Avg"]
        y = mat[rec.arm].to_numpy()[elig_idx]
        obs = pool & np.isfinite(y)
        # Record unique alarm genes in candidate pool (Global <= -2)
        cand_alarm = obs & (glob <= -2.0) & (tier >= 2)
        alarm_genes_seen.update(genes[cand_alarm])
        for grp_name, grp_mask in (("alarm", tier >= 2), ("non_alarm", tier < 2)):
            m = obs & (glob <= -2.0) & grp_mask
            n = int(m.sum())
            ev = int((y[m] >= 2.0).sum())
            alarm_rows.append(
                dict(
                    study=rec.study,
                    arm=rec.arm,
                    context=rec.context,
                    group=grp_name,
                    n=n,
                    events=ev,
                    rate=ev / n if n else np.nan,
                )
            )
        for method in [
            "Global_Immune_Avg",
            "Fixed_EB",
            "Router_conservative",
            "Standard_Kolde_RRA",
        ]:
            sc = pred[method]
            idx_pool = np.flatnonzero(pool & np.isfinite(sc))
            sel = idx_pool[np.argsort(sc[idx_pool], kind="stable")[:50]]
            held = y[sel]
            held = held[np.isfinite(held)]
            rank_rows.append(
                dict(
                    study=rec.study,
                    arm=rec.arm,
                    context=rec.context,
                    method=method,
                    top50_mean_z=float(np.mean(held)),
                    top50_hit_rate=float(np.mean(held <= -2.0)),
                    top50_backfire_rate=float(np.mean(held >= 2.0)),
                )
            )
        ctx.clear()
    alarm_df = pd.DataFrame(alarm_rows)
    alarm_df.to_csv(OUT / "loso_38arms_parental_alarm.csv", index=False)
    piv = alarm_df.pivot(
        index=["study", "arm"], columns="group", values="rate"
    ).dropna()
    by_study = piv.groupby("study").mean()
    rank_df = pd.DataFrame(rank_rows)
    rank_df.to_csv(OUT / "loso_by_arm.csv", index=False)
    by_study.to_csv(OUT / "loso_alarm_by_study.csv")
    rank_summary = (
        rank_df.groupby(["study", "method"])[
            ["top50_mean_z", "top50_hit_rate", "top50_backfire_rate"]
        ]
        .mean()
        .groupby("method")
        .mean()
    )
    rank_summary.to_csv(OUT / "loso_38arms_parental_ranking.csv")
    return (
        float(by_study["alarm"].mean()),
        float(by_study["non_alarm"].mean()),
        len(alarm_genes_seen),
        int(len(by_study)),
    )


def main():
    r4.verify()
    verify_symbol_inputs()
    OUT.mkdir(parents=True, exist_ok=True)
    wide, meta, med, dm_z = d1.load_data()
    all_core = meta[meta.qc_tier.eq("CORE_GENOMEWIDE")].copy()
    mask_mut = all_core.control_arm.str.contains("Mutation:", case=False, na=False)
    mask_mod = all_core.screen_id.isin(NON_PARENTAL_OR_NON_KO)
    mask = mask_mut | mask_mod
    excluded = all_core[mask]
    assert set(excluded.screen_id) == {
        *(f"ORCS_MM_{i}_Lawson_RenCa" for i in (1285, 1286, 1289, 1290)),
        "ICRAFT_ICR512",
        "ICRAFT_ICR85",
    }
    core_qc = all_core[~mask].copy()
    assert len(core_qc) == 57
    all_core.assign(included=~mask).to_csv(OUT / "screen_inventory.csv", index=False)
    mat_orig, am_orig = build_arm_matrix(wide, all_core, dm_z)
    wide_aligned = align_orthology_and_hgnc(wide, core_qc, med.index)
    mat_wt, am_wt = build_arm_matrix(wide_aligned, core_qc, dm_z)
    assert len(am_wt) == 45 and am_wt.study.nunique() == 16
    am_wt.to_csv(OUT / "parental_arms.csv", index=False)
    # Six contexts exclude the second set of Dubrot contrasts against the same NSG controls.
    orig_complete = mat_orig.loc[
        med[med > -0.6].index.intersection(mat_orig.index)
    ].dropna()
    orig_active = orig_complete[(orig_complete.abs() >= 2.5).sum(axis=1) >= 2].index
    elig_wt = med[med > -0.6].index.intersection(mat_wt.index)
    comp_wt = mat_wt.loc[elig_wt].dropna().index
    wt_active = comp_wt[(mat_wt.loc[comp_wt].abs() >= 2.5).sum(axis=1) >= 2]
    am6 = am_wt[am_wt.context.isin(POOL)].reset_index(drop=True)
    assert len(am6) == 37
    comp_6ctx = mat_wt.loc[elig_wt, am6.key].dropna().index
    act_6ctx = comp_6ctx[(mat_wt.loc[comp_6ctx, am6.key].abs() >= 2.5).sum(axis=1) >= 2]
    assert len(orig_active) == 3415
    fixed = orig_active.intersection(comp_wt)
    vp_orig = d1.partition(
        mat_orig.loc[orig_active, am_orig.key].to_numpy(), am_orig
    ).set_index("component")["share"]
    vp_wt_fixed = d1.partition(
        mat_wt.loc[fixed, am_wt.key].to_numpy(), am_wt
    ).set_index("component")["share"]
    vp_wt_redef = d1.partition(
        mat_wt.loc[wt_active, am_wt.key].to_numpy(), am_wt
    ).set_index("component")["share"]
    vp_6ctx_nodup = d1.partition(
        mat_wt.loc[act_6ctx, am6.key].to_numpy(), am6
    ).set_index("component")["share"]
    pd.DataFrame(
        {
            "original_mixed_3415": vp_orig,
            "clean_parental_45arms_fixed": vp_wt_fixed,
            f"clean_parental_45arms_active_{len(wt_active)}": vp_wt_redef,
            f"clean_6ctx_no_shared_nsg_37arms_{len(act_6ctx)}": vp_6ctx_nodup,
        }
    ).to_csv(OUT / "d1_variance_parental_vs_mixed.csv")
    mat6 = mat_wt[am6.key]
    genes6 = mat6.index.intersection(med[med > -0.6].index).sort_values()
    fold6 = Fold(am6, mat6.to_numpy().T, mat6.index.get_indexer(genes6), POOL[0])
    disc = pd.read_csv(r4.OUT / "discover.csv", index_col="gene").sort_index()
    env6, tumor_shrunk_z, glob_shrunk_z, w_ctx = compute_shrunk_scores(
        mat6, am6, disc.index
    )
    w_ctx.to_csv(OUT / "v4_context_weights.csv")
    keep = [
        "depmap_2d_chronos_med",
        *r4.C,
        r4.O,
        r4.B,
        "is_Tcell_DualBenefit",
        "tcell_gate",
        r4.D,
        "n_malignant_cohorts",
        "t_harm",
        "t_observed",
        "bonus",
        "expressed",
        "pass_3d",
        "TSG",
        *POOL,
    ]
    clean = disc[keep].copy()
    for c in POOL:
        clean[c + "_mixed"] = clean[c]
        clean[c] = env6[c]
    clean["measured_contexts"] = clean[POOL].notna().sum(axis=1)
    clean["tumor_robust_z"] = tumor_shrunk_z
    clean["core_equal_unshrunk"] = -clean[POOL].mean(axis=1)
    clean["core"] = -clean["tumor_robust_z"]
    clean["tail"] = clean["core"] + clean["bonus"]
    clean["Worst_Context_Z"] = clean[POOL].max(axis=1)
    clean["Best_Context_Z"] = clean[POOL].min(axis=1)
    clean["alert_mixed"] = disc["alert"]
    clean["alert"] = clean["Worst_Context_Z"].ge(2.5)
    clean["Global_Immune_Avg"] = glob_shrunk_z
    clean["Standard_Kolde_RRA"] = legacy.kolde_rra_score(mat6).reindex(clean.index)
    clean["r1_tier_clean"] = classify_tiers(env6, fold6, genes6)
    clean["eligible"] = (
        clean.measured_contexts.gt(0)
        & clean.expressed
        & clean.t_observed
        & ~clean.t_harm
        & ~clean.alert
        & clean.pass_3d
        & ~clean.TSG
    )
    clean["path"] = np.select(
        [clean.TSG, clean.alert, clean.t_harm, clean.eligible],
        ["TSG_hold", "context_review", "C_delivery_review", "A_research"],
        default="insufficient_or_gate",
    )
    # Preserve the frozen candidate universe even when a symbol no longer has data.
    assert len(clean) == 16432 and clean.index.is_unique
    clean["Core_Equal"] = (
        clean["core_equal_unshrunk"]
        .rank(method="first", ascending=False, na_option="bottom")
        .astype(int)
    )
    clean["Core"] = (
        clean["core"]
        .rank(method="first", ascending=False, na_option="bottom")
        .astype(int)
    )
    clean["Tail"] = (
        clean["tail"]
        .rank(method="first", ascending=False, na_option="bottom")
        .astype(int)
    )
    clean["Global"] = (
        (-clean["Global_Immune_Avg"])
        .rank(method="first", ascending=False, na_option="bottom")
        .astype(int)
    )
    clean["RRA"] = (
        (-clean["Standard_Kolde_RRA"])
        .rank(method="first", ascending=False, na_option="bottom")
        .astype(int)
    )
    s_r4_core = clean["core"] + clean["eligible"].astype(int) * (
        1.0 + clean["core"].max() - clean["core"].min()
    )
    clean["R4_Core"] = s_r4_core.rank(
        method="first", ascending=False, na_option="bottom"
    ).astype(int)
    s_r4_tail = clean["tail"] + clean["eligible"].astype(int) * (
        1.0 + clean["tail"].max() - clean["tail"].min()
    )
    clean["R4"] = s_r4_tail.rank(
        method="first", ascending=False, na_option="bottom"
    ).astype(int)
    clean.sort_values("Core").to_csv(OUT / "discover_clean_parental.csv")
    # Keep legacy LOSO filenames for downstream consumers.
    loso_alarm_wt, loso_nonalarm_wt, n_alarm_genes_wt, n_loso_studies = run_strict_loso(
        mat_wt, am_wt, med
    )
    # 5. 输出混合背景与亲本结果对照表
    flips_orig = int(
        ((disc[POOL].max(axis=1) >= 2.5) & (disc[POOL].min(axis=1) <= -2.5)).sum()
    )
    flips_wt = int(
        ((clean["Worst_Context_Z"] >= 2.5) & (clean["Best_Context_Z"] <= -2.5)).sum()
    )
    changed_alert = int((disc["alert"] != clean["alert"]).sum())
    assert n_loso_studies == 16
    prior = (
        pd.read_csv(OUT.parent / "router/r1_h3_gene_level.csv")
        .query("fold=='strict'")
        .copy()
    )
    prior["alarm"] = prior.tier.isin(["A1", "A2"])
    prior_rates = (
        prior.groupby(["study", "arm", "alarm"])
        .is_backfire.mean()
        .unstack()
        .dropna()
        .groupby("study")
        .mean()
        .mean()
    )
    comp_rows = [
        dict(
            metric=f"D1_环境方差份额_原活跃集可比{len(fixed)}基因",
            mixed_v2=round(float(vp_orig["VC_context"]) * 100, 3),
            clean_parental_v3=round(float(vp_wt_fixed["VC_context"]) * 100, 3),
            unit="%",
        ),
        dict(
            metric=f"D1_环境方差份额_重定义活跃{len(wt_active)}基因",
            mixed_v2=round(float(vp_orig["VC_context"]) * 100, 3),
            clean_parental_v3=round(float(vp_wt_redef["VC_context"]) * 100, 3),
            unit="%",
        ),
        dict(
            metric="D1_环境方差份额_去共用NSG分母37臂",
            mixed_v2=round(float(vp_orig["VC_context"]) * 100, 3),
            clean_parental_v3=round(float(vp_6ctx_nodup["VC_context"]) * 100, 3),
            unit="%",
        ),
        dict(
            metric="D1_研究加模型方差份额_固定集",
            mixed_v2=round(float(vp_orig["VC_study"] + vp_orig["VC_model"]) * 100, 2),
            clean_parental_v3=round(
                float(vp_wt_fixed["VC_study"] + vp_wt_fixed["VC_model"]) * 100, 2
            ),
            unit="%",
        ),
        dict(
            metric="六环境双向反转候选数(16432池)",
            mixed_v2=flips_orig,
            clean_parental_v3=flips_wt,
            unit="genes",
        ),
        dict(
            metric="MaxZ>=2.5风险预警基因数(16432池)",
            mixed_v2=int(disc["alert"].sum()),
            clean_parental_v3=int(clean["alert"].sum()),
            unit="genes",
        ),
        dict(
            metric="改变MaxZ预警状态的基因数",
            mixed_v2=0,
            clean_parental_v3=changed_alert,
            unit="genes",
        ),
        dict(
            metric="Q1同模型配对_CTL到IFNg_Top100反转数",
            mixed_v2=q1_direct_flips(
                mat_orig, am_orig, med, "CTL_Coculture", "Cytokine_IFNg"
            ),
            clean_parental_v3=q1_direct_flips(
                mat_wt, am_wt, med, "CTL_Coculture", "Cytokine_IFNg"
            ),
            unit="genes",
        ),
        dict(
            metric="Q1同模型配对_CTL到TNFa_Top100反转数",
            mixed_v2=q1_direct_flips(
                mat_orig, am_orig, med, "CTL_Coculture", "Cytokine_TNFa"
            ),
            clean_parental_v3=q1_direct_flips(
                mat_wt, am_wt, med, "CTL_Coculture", "Cytokine_TNFa"
            ),
            unit="genes",
        ),
        dict(
            metric="Tail_Top100原名单保留数",
            mixed_v2=100,
            clean_parental_v3=len(
                set(disc.nsmallest(100, "Tail").index)
                & set(clean.nsmallest(100, "Tail").index)
            ),
            unit="genes",
        ),
        dict(
            metric="Core_Top25原名单保留数",
            mixed_v2=25,
            clean_parental_v3=len(
                set(disc.nsmallest(25, "Core").index)
                & set(clean.nsmallest(25, "Core").index)
            ),
            unit="genes",
        ),
        dict(
            metric="干净亲本Core与等权Core_Equal_Top25重合",
            mixed_v2=np.nan,
            clean_parental_v3=len(
                set(clean.nsmallest(25, "Core").index)
                & set(clean.nsmallest(25, "Core_Equal").index)
            ),
            unit="genes",
        ),
        dict(
            metric="严格LOSO_预警组留出反向率",
            mixed_v2=round(100 * prior_rates[True], 2),
            clean_parental_v3=round(loso_alarm_wt * 100, 2),
            unit="%",
        ),
        dict(
            metric="严格LOSO_未预警组留出反向率",
            mixed_v2=round(100 * prior_rates[False], 2),
            clean_parental_v3=round(loso_nonalarm_wt * 100, 2),
            unit="%",
        ),
        dict(
            metric="严格LOSO_去重预警基因数",
            mixed_v2=prior.loc[prior.alarm, "gene"].nunique(),
            clean_parental_v3=n_alarm_genes_wt,
            unit="genes",
        ),
    ]
    for k in (25, 100):

        def overlap(left, right, frame):
            return len(
                frame.nsmallest(k, left).index.intersection(
                    frame.nsmallest(k, right).index
                )
            )

        comp_rows.append(
            dict(
                metric=f"Core与Tail_Top{k}重合",
                mixed_v2=overlap("Core", "Tail", disc),
                clean_parental_v3=overlap("Core", "Tail", clean),
                unit="genes",
            )
        )
    comp_rows.append(
        dict(
            metric="Tail_Top25原名单保留数",
            mixed_v2=25,
            clean_parental_v3=len(
                disc.nsmallest(25, "Tail").index.intersection(
                    clean.nsmallest(25, "Tail").index
                )
            ),
            unit="genes",
        )
    )
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(
        OUT / "parental_vs_mixed_audit.csv", index=False, encoding="utf-8-sig"
    )
    print("=== 混合背景与仅亲本基准对照 ===")
    print(comp_df.to_string(index=False), flush=True)
    # Historical source replay uses only the archived pre-2023 studies and DepMap 22Q4.
    history = pd.read_csv(r4.OUT / "training_2022.csv")
    early = core_qc[core_qc.screen_id.isin(history.screen_id)].copy()
    assert len(early) == len(history) - 6 and early.study_id.nunique() == 15
    early.to_csv(OUT / "training_2022_parental.csv", index=False)
    dm = pd.read_csv(r4.RAW / "DepMap22Q4.csv", index_col=0)
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    old_med = dm.T.groupby(level=0).median().median(axis=1)
    wide_early = align_orthology_and_hgnc(wide, early, old_med.index)
    old_mat, old_arms = build_arm_matrix(wide_early, early, z(old_med))
    hist = pd.read_csv(r4.OUT / "historical.csv", index_col="gene").sort_index()
    assert hist.index.isin(old_med[old_med > -0.6].index).all()
    assert set(old_arms.context) == set(POOL)
    hv, hv_tum_z, hv_glob_z, _ = compute_shrunk_scores(old_mat, old_arms, hist.index)
    hv["tumor_robust_z"] = hv_tum_z
    hv[r4.G] = hv_glob_z
    hv[r4.R] = legacy.kolde_rra_score(old_mat).reindex(hist.index)
    hv = hv.join(hist[[r4.B, "is_Tcell_DualBenefit", *r4.C, r4.D]])
    score_historical(hv).to_csv(OUT / "historical_parental.csv")


if __name__ == "__main__":
    with warnings.catch_warnings(), threadpool_limits(limits=1):
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        main()
