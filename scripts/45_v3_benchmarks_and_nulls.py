"""Statistical benchmarks and sensitivity analyses for the v3 parental-screen results."""

from importlib import import_module
import itertools
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest, hypergeom
from sklearn.metrics import average_precision_score

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))
p27 = import_module("27_p0_blind_audit")
p28 = import_module("28_p0_external")
r4 = import_module("30_r4_discover")
V3 = ROOT / "results/tables/v3_clean"


# Direction controls for the ICRAFT CTL inclusion rule in script 01b.
UPSTREAM_QC_GENES = {"B2M", "IFNGR1", "JAK1", "STAT1"}
RISK_PATHWAY_CLUSTERS = {
    "MHC-I_Antigen_Presentation": {"B2M", "TAP2", "TAPBP"},
    "IFNgR_JAK_Signaling": {"IFNGR1", "JAK1", "JAK2"},
    "CD58_CD2_Adhesion": {"CD58"},
    "PTEN_PI3K_Exclusion": {"PTEN"},
    "KEAP1_NRF2_Axis": {"KEAP1"},
    "STK11_LKB1_ColdTME": {"STK11"},
}


def evidence():
    path = r4.OUT / "clinical_evidence_corrected.csv"
    assert (
        r4.sha(path)
        == "f355de317f8651e8c81d183989f8a6ff0260343cc3805a3487411f0127f29fb9"
    )
    clin = pd.read_csv(path)
    clin["aligned"] = clin.compartment.str.startswith("Tumor") & ~clin.direction.isin(
        [
            "Agonism",
            "Depletion",
            "Antibody-drug conjugate",
            "Mutant inhibition",
            "Dual genetic loss",
            "Blockade and depletion",
        ]
    )
    return clin


def audit_independent_risk_and_positives(clean):
    """Enforce strict independence on Neg-Risk AND split R3 vs new positives."""
    ref1 = pd.read_csv(
        ROOT / "data_raw/reference/io_target_benchmark_v1.csv", dtype=str
    )
    neg = ref1[ref1.benchmark_group.eq("Neg-Risk")].drop_duplicates("gene")
    neg_all = set(neg.gene)
    neg_ind = set(neg.loc[neg.independent_of_18_studies.eq("True"), "gene"])
    neg_nonind = neg_all - neg_ind
    assert (len(neg_all), len(neg_ind)) == (24, 19)
    clin = evidence()
    pos_ind = clin[
        clin.aligned & clin.independent.astype(str).eq("True")
    ].drop_duplicates("gene")
    pos_all_set = set(pos_ind.gene)
    pos_r3_set = set(pos_ind.loc[pos_ind.prior_r3.eq(True), "gene"])
    pos_new_set = set(pos_ind.loc[~pos_ind.prior_r3.eq(True), "gene"])
    rows = []
    for policy, frame in [
        ("all_16432", clean),
        ("common_eligible", clean[clean.eligible]),
    ]:
        for method in ["Global", "Core", "Tail", "RRA", "R4_Core", "R4"]:
            order_df = frame.sort_values(method)
            top100 = set(order_df.head(100).index)
            y_pos = order_df.index.isin(pos_all_set)
            ap = (
                float(average_precision_score(y_pos, -np.arange(len(order_df))))
                if y_pos.any()
                else np.nan
            )
            rows.append(
                dict(
                    pool_policy=policy,
                    pool_size=len(frame),
                    method=method,
                    n_positive=int(y_pos.sum()),
                    n_known_risks=frame.index.isin(neg_all).sum(),
                    ap_modern60=round(ap, 5),
                    top100_pos_total=len(top100 & pos_all_set),
                    top100_pos_from_old_R3=len(top100 & pos_r3_set),
                    top100_pos_from_new_R4=len(top100 & pos_new_set),
                    top100_risk_all24=len(top100 & neg_all),
                    top100_risk_independent19=len(top100 & neg_ind),
                    top100_risk_nonindependent5=len(top100 & neg_nonind),
                )
            )
    df = pd.DataFrame(rows)
    df.to_csv(V3 / "independent_risk_and_positive_audit.csv", index=False)
    print("\n=== 独立风险拆分、旧/新阳性拆分与相同合格池对照 ===")
    print(df.to_string(index=False))


def audit_temporal_replay_null():
    """Hypergeometric random null probabilities and full-table rank percentiles."""
    hist = pd.read_csv(V3 / "historical_parental.csv", index_col="gene")
    clin = evidence()
    ind = clin[clin.aligned & clin.independent.astype(str).eq("True")]
    old_ref = pd.read_csv(
        ROOT / "data_raw/reference/io_target_benchmark_v1.csv", dtype=str
    )
    early = set(clin.loc[clin.temporal.isin(["pre2023", "buffer2023"]), "gene"])
    exclude_bg = (
        set(old_ref[old_ref.benchmark_group.str.startswith("Pos")].gene)
        | set(r4.NAMED)
        | early
    )
    fresh = ind[
        (ind.origin == "new")
        & ~ind.prior_r3
        & ind.temporal.eq("2024plus")
        & ~ind.gene.isin(r4.NAMED)
        & ~ind.gene.isin(early)
    ]
    strict = fresh[fresh.no_prior_signal.eq(True)]
    strata = [
        ("pre2023_已知早期阳性", ind[ind.temporal.eq("pre2023")], hist),
        (
            "2024plus_新增收录(含早期文献共现,非纯新)",
            fresh,
            hist[~hist.index.isin(exclude_bg)],
        ),
        ("2024plus_严格无早期检索信号", strict, hist[~hist.index.isin(exclude_bg)]),
    ]
    rows = []
    detailed = []
    for label, grp, frame in strata:
        pos_genes = sorted(set(grp.gene) & set(frame.index))
        N, K, k = len(frame), len(pos_genes), 100
        exp_hits = k * K / N if N else 0.0
        p_zero = float(hypergeom.pmf(0, N, K, k)) if N else np.nan
        for m in ["Global", "Core", "RRA", "R4"]:
            pcts = frame[m].rank(pct=True).loc[pos_genes]
            detailed.extend(
                dict(stratum=label, method=m, gene=g, percentile=100 * p)
                for g, p in pcts.items()
            )
            top_hits = int((frame[m].rank(method="first") <= k).loc[pos_genes].sum())
            rows.append(
                dict(
                    stratum=label,
                    n_background=N,
                    n_positives=K,
                    method=m,
                    top100_hits=top_hits,
                    random_expected_top100_hits=round(exp_hits, 4),
                    random_prob_zero_hits=round(p_zero, 5),
                    median_rank_percentile=round(float(pcts.median()) * 100, 2)
                    if K
                    else np.nan,
                )
            )
    df = pd.DataFrame(rows)
    pd.DataFrame(detailed).to_csv(V3 / "temporal_rank_percentiles.csv", index=False)
    df.to_csv(V3 / "temporal_replay_null_audit.csv", index=False, encoding="utf-8-sig")
    print("\n=== 时间回放超几何随机零命中概率与全表分位数 ===")
    print(df.to_string(index=False))


def audit_equal_budget_protection_and_recall(clean):
    """Base interception rate + equal-budget random & simple threshold baselines."""
    t1b = pd.read_csv(r4.T1, index_col="gene")
    ev_t1 = t1b[t1b.measured_contexts.ge(2)]
    old_t1_mask = (
        ev_t1.r1_tier.isin(["A1", "A2"])
        & (ev_t1.n_resistant_studies.ge(2) | ev_t1.direct_pair)
        & ev_t1.median_context_z.gt(-1)
    )
    clin = evidence()
    pos93 = set(clin[clin.group.eq("Pos-Clinical")].gene) & set(clean.index)
    pos37 = set(clin[clin.group.eq("Pos-Clinical") & clin.aligned].gene) & set(
        clean.index
    )
    pos17 = set(
        clin[
            clin.group.eq("Pos-Clinical")
            & clin.aligned
            & clin.independent.astype(str).eq("True")
        ].gene
    ) & set(clean.index)
    ref1 = pd.read_csv(
        ROOT / "data_raw/reference/io_target_benchmark_v1.csv", dtype=str
    )
    neg_tum_ind = set(
        ref1[
            ref1.benchmark_group.eq("Neg-Risk")
            & ref1.perturbation_compartment.eq("Tumor cell")
            & ref1.independent_of_18_studies.eq("True")
        ].gene
    ) & set(clean.index)
    old_t1 = set(ev_t1.index[old_t1_mask])
    assert tuple(map(len, [pos93, pos37, pos17, neg_tum_ind])) == (93, 37, 17, 10)
    clean = clean.sort_index()
    b_maxz = int(clean.alert.sum())
    gates = [
        ("旧T1硬门槛(混合版封存)", old_t1),
        (
            "干净亲本_R1双向冲突(A1/A2)",
            set(clean.index[clean.r1_tier_clean.isin(["A1", "A2"])]),
        ),
        (f"干净亲本_MaxZ>=2.5(B={b_maxz})", set(clean.index[clean.alert])),
        (
            f"等预算对照_全局最耐受Top{b_maxz}(Global最高分)",
            set(clean.nlargest(b_maxz, "Global_Immune_Avg").index),
        ),
        (
            f"等预算对照_跨环境SD最高Top{b_maxz}",
            set(clean[r4.POOL].std(axis=1).nlargest(b_maxz).index),
        ),
        ("干净亲本_完整5重门槛未通过集", set(clean.index[~clean.eligible])),
    ]
    rows = []
    for name, flagged in gates:
        N = len(ev_t1) if flagged is old_t1 else len(clean)
        B = len(flagged)
        base_rate = B / N
        p_rand_0_of_93 = float(hypergeom.pmf(0, N, B, len(pos93)))
        p_rand_0_of_37 = float(hypergeom.pmf(0, N, B, len(pos37)))
        p_rand_0_of_17 = float(hypergeom.pmf(0, N, B, len(pos17)))
        k93, k37, k17 = len(flagged & pos93), len(flagged & pos37), len(flagged & pos17)
        ci93 = binomtest(k93, len(pos93)).proportion_ci().high
        ci37 = binomtest(k37, len(pos37)).proportion_ci().high
        ci17 = binomtest(k17, len(pos17)).proportion_ci().high
        tp_neg = len(flagged & neg_tum_ind)
        exp_neg = len(neg_tum_ind) * base_rate
        fold_enr = (tp_neg / exp_neg) if exp_neg > 0 else np.nan
        p_enr = (
            float(hypergeom.sf(tp_neg - 1, N, len(neg_tum_ind), B))
            if tp_neg > 0
            else 1.0
        )
        rows.append(
            dict(
                gate=name,
                n_background=N,
                n_flagged_genome=B,
                n_mixed=k93,
                n_aligned=k37,
                n_aligned_ind=k17,
                n_risk_recalled=tp_neg,
                random_prob_0of17=p_rand_0_of_17,
                genome_base_rate_pct=round(base_rate * 100, 3),
                random_prob_0of93=round(p_rand_0_of_93, 4),
                random_prob_0of37=round(p_rand_0_of_37, 4),
                fp_mixed93=f"{k93}/{len(pos93)} (95%hi={ci93:.2%})",
                fp_aligned37=f"{k37}/{len(pos37)} (95%hi={ci37:.2%})",
                fp_aligned_ind17=f"{k17}/{len(pos17)} (95%hi={ci17:.2%})",
                recall_ind_tumor_risk10=f"{tp_neg}/{len(neg_tum_ind)} ({tp_neg / len(neg_tum_ind):.0%})",
                random_expected_risk10=round(exp_neg, 3),
                fold_enrichment_over_random=round(fold_enr, 2),
                hypergeom_p_recall=p_enr,
            )
        )
    df = pd.DataFrame(rows)
    df.to_csv(
        V3 / "equal_budget_protection_vs_recall.csv", index=False, encoding="utf-8-sig"
    )
    audit_pathways_and_visibility(clean, neg_tum_ind, pos17)
    print("\n=== 全基因组基础拦截率与等预算保护/召回对照 ===")
    print(df.to_string(index=False))


def audit_pathways_and_visibility(clean, neg_tum_ind, pos17):
    """Count each pathway once and distinguish either-tail activity from sensitization."""
    members = [gene for genes in RISK_PATHWAY_CLUSTERS.values() for gene in genes]
    assert len(members) == len(neg_tum_ind) and set(members) == neg_tum_ind
    maxz_set = set(clean.index[clean.alert])
    cluster_rows = []
    for cname, cgenes in RISK_PATHWAY_CLUSTERS.items():
        g_in = sorted(cgenes & neg_tum_ind)
        g_no_qc = sorted((cgenes & neg_tum_ind) - UPSTREAM_QC_GENES)
        cluster_rows.append(
            dict(
                pathway_cluster=cname,
                genes="|".join(g_in),
                recalled_genes="|".join(sorted(set(g_in) & maxz_set)),
                recalled_non_qc_genes="|".join(sorted(set(g_no_qc) & maxz_set)),
                non_qc_genes="|".join(g_no_qc) or "None",
                recalled_any=bool(set(g_in) & maxz_set),
                recalled_non_qc=(bool(set(g_no_qc) & maxz_set) if g_no_qc else np.nan),
                recalled_count=f"{len(set(g_in) & maxz_set)}/{len(g_in)}",
                min_core_rank=int(clean.loc[g_in, "Core"].min()),
            )
        )
    pd.DataFrame(cluster_rows).to_csv(
        V3 / "risk_recall_by_pathway_cluster.csv", index=False
    )
    pos17_df = clean.loc[
        sorted(pos17),
        [
            "measured_contexts",
            "core",
            "Best_Context_Z",
            "Worst_Context_Z",
            "alert",
            "Core",
            "Global",
        ],
    ].copy()
    pos17_df["sensitizing"] = pos17_df.Best_Context_Z.le(-2.5)
    pos17_df["screen_active_|Z|>=2.5"] = (pos17_df.sensitizing | pos17_df.alert).where(
        pos17_df.measured_contexts.gt(0)
    )
    pos17_df.sort_values("Core").to_csv(V3 / "pos17_assay_visibility_audit.csv")


def audit_p0_descriptive_and_leave_k_out(clean):
    """Descriptive P0 evaluation + complete Leave-1-Out & Leave-2-Out sensitivity."""
    qc = pd.read_csv(p27.OUT / "p0_external_qc.csv", index_col="arm")
    cand = clean[clean.Global_Immune_Avg.le(-2)]
    alarm = cand.r1_tier_clean.isin(["A1", "A2"])
    alarm_rows = []
    top25 = clean.nsmallest(25, "Core")
    details = []
    orth = p27.orthology()
    books = {}
    arm_rows = []
    for rec in p27.table().itertuples():
        if rec.status != "primary":
            continue
        y = p28.normalize(p28.read_effect(rec, books, orth))
        check = qc.loc[rec.arm]
        assert (len(y), y.ge(2).sum(), y.le(-2).sum()) == (
            check.scaled,
            check.bad,
            check.hit,
        )
        for g, val in y.reindex(top25.index).dropna().items():
            details.append(
                dict(gene=g, pmid=rec.pmid, arm=rec.arm, hit=val <= -2, rev=val >= 2)
            )
        for label, mask in [("alarm", alarm), ("non_alarm", ~alarm)]:
            obs = y.reindex(cand.index[mask]).dropna()
            alarm_rows.append(
                dict(
                    pmid=rec.pmid,
                    arm=rec.arm,
                    group=label,
                    planned=mask.sum(),
                    observed=len(obs),
                    events=obs.ge(2).sum(),
                    rate=obs.ge(2).mean(),
                )
            )
        for m in ["Global", "Core", "Tail", "RRA", "R4_Core", "R4"]:
            for k in [50, 100]:
                genes = clean.nsmallest(k, m).index
                obs = y.reindex(genes).dropna()
                hits, harm = int(obs.le(-2.0).sum()), int(obs.ge(2.0).sum())
                arm_rows.append(
                    dict(
                        pmid=str(rec.pmid),
                        arm=rec.arm,
                        context=rec.context,
                        k=k,
                        method=m,
                        observed=len(obs),
                        hits=hits,
                        harm=harm,
                        net_planned=(hits - harm) / k,
                        net=(hits - harm) / len(obs) if len(obs) else np.nan,
                    )
                )
    for wb in books.values():
        wb.close()
    arms_df = pd.DataFrame(arm_rows)
    assert arms_df.pmid.nunique() == 5 and arms_df.arm.nunique() == 10
    pd.DataFrame(details).to_csv(V3 / "top25_p0_observed.csv", index=False)
    study = arms_df.groupby(["k", "method", "pmid"])[["net", "net_planned"]].mean()
    study.to_csv(V3 / "p0_clean_parental_studies.csv")
    study.groupby(["k", "method"]).mean().to_csv(V3 / "p0_summary.csv")
    alarm_table = pd.DataFrame(alarm_rows)
    alarm_table.to_csv(V3 / "p0_parental_alarm.csv", index=False)
    compare = alarm_table.pivot(
        index=["pmid", "arm"], columns="group", values="rate"
    ).dropna()
    compare.groupby("pmid").mean().to_csv(V3 / "p0_alarm_by_study.csv")
    arms_df.to_csv(V3 / "p0_clean_parental_arms.csv", index=False)
    st100 = (
        arms_df[arms_df.k.eq(100)]
        .groupby(["pmid", "method"])
        .net.mean()
        .unstack("method")
    )
    pmids = list(st100.index)
    sens_rows = [
        dict(subset="All_5_studies", dropped="None", **st100.mean().round(5).to_dict())
    ]
    for p1 in pmids:
        sub = st100.drop(index=[p1])
        sens_rows.append(
            dict(subset="Leave_1_Out", dropped=p1, **sub.mean().round(5).to_dict())
        )
    for p1, p2 in itertools.combinations(pmids, 2):
        sub = st100.drop(index=[p1, p2])
        sens_rows.append(
            dict(
                subset="Leave_2_Out",
                dropped=f"{p1}+{p2}",
                **sub.mean().round(5).to_dict(),
            )
        )
    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(V3 / "p0_descriptive_and_leave_k_out.csv", index=False)
    print("\n=== 仅亲本 P0 描述性汇总与留一/留二敏感性（Top-100 净命中率）===")
    print(sens_df.to_string(index=False))


def main():
    r4.verify()
    p27.verify(p28.LOCK)
    p28.gate()
    clean = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
    audit_independent_risk_and_positives(clean)
    audit_temporal_replay_null()
    audit_equal_budget_protection_and_recall(clean)
    audit_p0_descriptive_and_leave_k_out(clean)


if __name__ == "__main__":
    main()
