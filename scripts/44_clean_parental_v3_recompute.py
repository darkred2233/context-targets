"""Recompute the v3 parental-screen analysis.
Excludes the 4 non-parental mutant-background epistasis screens in Lawson 2020
(FITM2-KO under IFN-gamma; ATG12-KO under TNF-alpha), matching the exclusion rule in script 12,
and recomputes D1 variance, Q1 flips, 38-arm strict LOSO, and full discovery rankings.
"""

from importlib import import_module
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from immune_audit_common import POOL, legacy, z
from router_stats import Fold
from screen_arms import build_arm_matrix

ROOT = Path(__file__).resolve().parents[1]
d1 = import_module("17_diag_d1_variance_decomposition")
p27 = import_module("27_p0_blind_audit")
r4 = import_module("30_r4_discover")
OUT = ROOT / "results/tables/v3_clean"
OUT.mkdir(parents=True, exist_ok=True)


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


def run_strict_loso_38(mat, am, med):
    genes = med[med > -0.6].index.intersection(mat.index)
    elig_idx = mat.index.get_indexer(genes)
    records = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    strict_recs = records[records.fold.eq("strict")].copy()
    values = mat.to_numpy().T
    alarm_rows = []
    rank_rows = []
    alarm_genes_seen = set()
    assert len(strict_recs) == 38 and strict_recs.arm.is_unique
    for rec in strict_recs.itertuples():
        train = am[
            am.context.isin(POOL) & am.study.ne(rec.study) & am.model.ne(rec.model)
        ]
        assert set(train.key) == set(rec.train_ids.split("|")) and rec.arm not in set(
            train.key
        )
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
    wide, meta, med, dm_z = d1.load_data()
    all_core = meta[meta.qc_tier.eq("CORE_GENOMEWIDE")].copy()
    mask = all_core.control_arm.str.contains("Mutation:", case=False, na=False)
    excluded = all_core[mask]
    assert set(excluded.screen_id) == {
        f"ORCS_MM_{i}_Lawson_RenCa" for i in (1285, 1286, 1289, 1290)
    }
    core_qc = all_core[~mask]
    all_core.assign(included=~mask).to_csv(OUT / "screen_inventory.csv", index=False)
    mat_orig, am_orig = build_arm_matrix(wide, all_core, dm_z)
    mat_wt, am_wt = build_arm_matrix(wide, core_qc, dm_z)
    assert len(am_wt) == 47 and am_wt.key.equals(am_orig.key)
    am_wt.to_csv(OUT / "parental_arms.csv", index=False)
    orig_complete = mat_orig.loc[
        med[med > -0.6].index.intersection(mat_orig.index)
    ].dropna()
    orig_active = orig_complete[(orig_complete.abs() >= 2.5).sum(axis=1) >= 2].index
    elig_wt = med[med > -0.6].index.intersection(mat_wt.index)
    comp_wt = mat_wt.loc[elig_wt].dropna().index
    wt_active = comp_wt[(mat_wt.loc[comp_wt].abs() >= 2.5).sum(axis=1) >= 2]
    assert (
        len(wt_active) == 3323
        and len(orig_active) == 3415
        and orig_active.isin(comp_wt).all()
    )
    vp_orig = d1.partition(
        mat_orig.loc[orig_active, am_orig.key].to_numpy(), am_orig
    ).set_index("component")["share"]
    vp_wt_fixed = d1.partition(
        mat_wt.loc[orig_active.intersection(comp_wt), am_wt.key].to_numpy(), am_wt
    ).set_index("component")["share"]
    vp_wt_redef = d1.partition(
        mat_wt.loc[wt_active, am_wt.key].to_numpy(), am_wt
    ).set_index("component")["share"]
    pd.DataFrame(
        {
            "original_mixed_3415": vp_orig,
            "clean_parental_fixed_3415": vp_wt_fixed,
            f"clean_parental_redefined_{len(wt_active)}": vp_wt_redef,
        }
    ).to_csv(OUT / "d1_variance_parental_vs_mixed.csv")
    # 2. 六环境主表重算（仅亲本细胞）
    am6 = am_wt[am_wt.context.isin(POOL)].reset_index(drop=True)
    mat6 = mat_wt[am6.key]
    genes6 = mat6.index.intersection(med[med > -0.6].index).sort_values()
    fold6 = Fold(am6, mat6.to_numpy().T, mat6.index.get_indexer(genes6), POOL[0])
    tier6, _, base6, _, _ = fold6.fit(fold6.full, score=True, resolve=True)
    env6 = pd.DataFrame(
        {
            c: fold6.context(c, fold6.context_mask[c])[0][fold6.eligible]
            for c in fold6.contexts
        },
        index=genes6,
    )
    disc = pd.read_csv(r4.OUT / "discover.csv", index_col="gene")
    # Carry forward only non-tumour measurements. Do not silently reuse mixed tiers and scores.
    disc = disc.sort_index()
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
        clean[c] = env6[c].reindex(clean.index)
    clean["measured_contexts"] = clean[POOL].notna().sum(axis=1)
    clean["tumor_robust_z"] = clean[POOL].mean(axis=1)
    clean["core"] = -clean["tumor_robust_z"]
    clean["tail"] = clean["core"] + clean["bonus"]
    clean["Worst_Context_Z"] = clean[POOL].max(axis=1)
    clean["Best_Context_Z"] = clean[POOL].min(axis=1)
    clean["alert_mixed"] = disc["alert"]
    clean["alert"] = clean["Worst_Context_Z"].ge(2.5)
    clean["Global_Immune_Avg"] = pd.Series(
        base6["Global_Immune_Avg"], index=genes6
    ).reindex(clean.index)
    clean["Standard_Kolde_RRA"] = legacy.kolde_rra_score(mat6).reindex(clean.index)
    clean["r1_tier_clean"] = pd.Series(
        np.array(["S", "C", "A1", "A2"])[tier6], index=genes6
    ).reindex(clean.index)
    clean["eligible"] = (
        clean.expressed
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
    # 排名：以零调参纯肿瘤 Core 与 Global 为主，保留 Tail 与 R4_Core 作对照
    assert clean.measured_contexts.ge(2).all()
    clean["Core"] = clean["core"].rank(method="first", ascending=False).astype(int)
    clean["Tail"] = clean["tail"].rank(method="first", ascending=False).astype(int)
    clean["Global"] = (
        (-clean["Global_Immune_Avg"]).rank(method="first", ascending=False).astype(int)
    )
    clean["RRA"] = (
        (-clean["Standard_Kolde_RRA"]).rank(method="first", ascending=False).astype(int)
    )
    s_r4_core = clean["core"] + clean["eligible"].astype(int) * (
        1.0 + clean["core"].max() - clean["core"].min()
    )
    clean["R4_Core"] = s_r4_core.rank(method="first", ascending=False).astype(int)
    s_r4_tail = clean["tail"] + clean["eligible"].astype(int) * (
        1.0 + clean["tail"].max() - clean["tail"].min()
    )
    clean["R4"] = s_r4_tail.rank(method="first", ascending=False).astype(int)
    # 3. 比较 MGI→HGNC 同源映射后的排名
    mm_map_raw, human_approved = p27.orthology()
    mapping = {k.upper(): v.upper() for k, v in mm_map_raw.items()}
    wide_raw = wide[core_qc.screen_id]
    mm_sids = core_qc.loc[core_qc.species.eq("Mus_musculus"), "screen_id"]
    mouse_tr = (
        wide_raw[mm_sids]
        .groupby(
            wide_raw[mm_sids].index.map(
                lambda g: mapping.get(g, g if g in human_approved else None)
            )
        )
        .median()
    )
    wide_orth = wide_raw.drop(columns=mm_sids).join(mouse_tr, how="outer")
    mat_orth, am_orth = build_arm_matrix(wide_orth, core_qc, dm_z)
    am6_o = am_orth[am_orth.context.isin(POOL)].reset_index(drop=True)
    mat6_o = mat_orth[am6_o.key]
    genes6_o = mat6_o.index.intersection(med[med > -0.6].index).sort_values()
    fold6_o = Fold(
        am6_o, mat6_o.to_numpy().T, mat6_o.index.get_indexer(genes6_o), POOL[0]
    )
    env6_o = pd.DataFrame(
        {
            c: fold6_o.context(c, fold6_o.context_mask[c])[0][fold6_o.eligible]
            for c in fold6_o.contexts
        },
        index=genes6_o,
    )
    clean["core_orth"] = (-env6_o.mean(axis=1)).reindex(clean.index)
    clean["Core_Orth"] = (
        clean["core_orth"].rank(method="first", ascending=False).astype(int)
    )
    clean.sort_values("Core").to_csv(OUT / "discover_clean_parental.csv")
    # 4. 38 臂严格留出 LOSO 重算
    loso_alarm_wt, loso_nonalarm_wt, n_alarm_genes_wt, n_loso_studies = (
        run_strict_loso_38(mat_wt, am_wt, med)
    )
    # 5. 输出混合背景与亲本结果对照表
    flips_orig = int(
        ((disc[POOL].max(axis=1) >= 2.5) & (disc[POOL].min(axis=1) <= -2.5)).sum()
    )
    flips_wt = int(
        ((clean["Worst_Context_Z"] >= 2.5) & (clean["Best_Context_Z"] <= -2.5)).sum()
    )
    changed_alert = int((disc["alert"] != clean["alert"]).sum())
    assert n_loso_studies == 18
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
            metric="D1_环境方差份额_固定原3415基因",
            mixed_v2=round(float(vp_orig["VC_context"]) * 100, 3),
            clean_parental_v3=round(float(vp_wt_fixed["VC_context"]) * 100, 3),
            unit="%",
        ),
        dict(
            metric="D1_环境方差份额_重定义活跃3323基因",
            mixed_v2=round(float(vp_orig["VC_context"]) * 100, 3),
            clean_parental_v3=round(float(vp_wt_redef["VC_context"]) * 100, 3),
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
            metric="干净亲本Core与同源映射Core_Orth_Top25重合",
            mixed_v2=np.nan,
            clean_parental_v3=len(
                set(clean.nsmallest(25, "Core").index)
                & set(clean.nsmallest(25, "Core_Orth").index)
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
    early = core_qc[core_qc.screen_id.isin(history.screen_id)]
    assert len(early) == len(history) - 4 and early.study_id.nunique() == 17
    early.to_csv(OUT / "training_2022_parental.csv", index=False)
    dm = pd.read_csv(r4.RAW / "DepMap22Q4.csv", index_col=0)
    dm.columns = dm.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    old_med = dm.T.groupby(level=0).median().median(axis=1)
    old_mat, old_arms = build_arm_matrix(wide, early, z(old_med))
    hist = pd.read_csv(r4.OUT / "historical.csv", index_col="gene").sort_index()
    assert hist.index.isin(old_med[old_med > -0.6].index).all()
    f = Fold(
        old_arms, old_mat.to_numpy().T, old_mat.index.get_indexer(hist.index), POOL[0]
    )
    hv = pd.DataFrame(
        {c: f.context(c, f.context_mask[c])[0][f.eligible] for c in f.contexts},
        index=hist.index,
    )
    assert hv.count(axis=1).ge(2).all()
    hv["tumor_robust_z"] = hv.mean(axis=1)
    hv[r4.G] = f.fit(f.full, score=True)[2][r4.G]
    hv[r4.R] = legacy.kolde_rra_score(old_mat)
    # The historical table supplies only invariant T-cell and expression covariates.
    hv = hv.join(hist[[r4.B, "is_Tcell_DualBenefit", *r4.C, r4.D]])
    r4.score(hv, False).to_csv(OUT / "historical_parental.csv")


if __name__ == "__main__":
    with warnings.catch_warnings(), threadpool_limits(limits=1):
        warnings.filterwarnings("ignore", message="Mean of empty slice")
        main()
