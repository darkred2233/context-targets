"""Reproduce 37-arm v3 and evaluate the 16 Cheruiyot arms as one additional study."""

from contextlib import redirect_stdout
from hashlib import sha256
from importlib import import_module
from io import BytesIO, StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

import numpy as np
import openpyxl
import pandas as pd
from threadpoolctl import threadpool_limits

v = import_module("44_clean_parental_v3_recompute")
bench = import_module("45_v3_benchmarks_and_nulls")
clusters = import_module("46_export_clean_top25_triage").EXTRA_CLUSTERS
OUT = v.OUT.parent / "v3_cheruiyot_sensitivity"
ZIP = (
    v.ROOT / "data_raw/crispr_lockbox_r3/cheruiyot_2026/41588_2026_2614_MOESM7_ESM.zip"
)
STUDY = "Cheruiyot_2026_NatGenet"
MODELS = "B16 CT26 KPC LLC MC38 Panc02 Renca YUMMER".split()
ANCHORS = {
    "IFNg": {"IFNGR1": 1, "JAK1": 1, "STAT1": 1, "PTPN2": -1, "SOCS1": -1},
    "TNFa": {"TNFRSF1A": 1, "RNF31": -1, "RBCK1": -1, "TRAF2": -1, "BIRC2": -1},
}
RISK = set.union(*bench.RISK_PATHWAY_CLUSTERS.values())
METHODS = ["Global", "Core", "Tail", "RRA", "R4_Core"]
BASE, PLUS = "v3_primary_37arms", "v3_plus_cheruiyot_53arms"


def read_sheets():
    if (
        sha256(ZIP.read_bytes()).hexdigest()
        != "ab40689fd610cd247f2fc1f4da4e557162486f333ce2373b721b3879bc0afdde"
    ):
        raise ValueError("Unexpected supplement archive")
    with ZipFile(ZIP) as archive:
        data = archive.read("Table_1_Screen_data.xlsx")
    if (
        sha256(data).hexdigest()
        != "6c8c23a396a01ace51775c6d15689bcbbc21727e79d07d773a58b77d12f41236"
    ):
        raise ValueError("Table 1 checksum mismatch")
    book = openpyxl.load_workbook(BytesIO(data), read_only=True, data_only=True)

    def read(name):
        rows = book["Genome wide screen " + name].values
        return pd.DataFrame(rows, columns=next(rows)).set_index(
            "sgRNA", verify_integrity=True
        )

    try:
        return read("counts"), read("LFCs")
    finally:
        book.close()


def prepare(counts, lfc):
    pd.testing.assert_series_equal(counts.Gene, lfc.Gene)
    gene = counts.Gene.map(lambda s: s.strip() if isinstance(s, str) else "")
    control = gene.str.startswith("NO_SITE")
    usable = gene.ne("") & ~control
    assert (
        len(gene) == 82633
        and gene[control].nunique() == 968
        and gene[usable].nunique() == 19939
    )
    # Script 28's CPM + 0.5 ratio. Both libraries use exactly the retained guides.
    cols = [m + "_" + c for m in MODELS for c in ["Output", *ANCHORS]]
    x = counts.loc[usable, cols]
    assert np.isfinite(x).all().all() and x.min().min() >= 0 and x.sum().min() > 0
    log = np.log2(1e6 * x / x.sum() + 0.5)
    effects, meta, qc = {}, [], []
    for m in MODELS:
        for c in ANCHORS:
            col = m + "_" + c
            ctx = "Cytokine_" + c
            sid = STUDY + "_" + col
            a = (log[col] - log[m + "_Output"]).groupby(gene[usable]).median()
            b = lfc.loc[usable, col].groupby(gene[usable]).median()
            rho, r = a.corr(b, method="spearman"), a.corr(b)
            if not (rho > 0 and r > 0):
                raise ValueError(f"Check LFC polarity for {col}: {rho}, {r}")
            effects[sid] = a
            meta.append(
                dict(
                    screen_id=sid,
                    refined_context=ctx,
                    study_id=STUDY,
                    model_key=m.lower(),
                    species="Mus_musculus",
                )
            )
            qc.append(
                dict(
                    context=ctx,
                    model=m.lower(),
                    source=col,
                    reference=m + "_Output",
                    controls_excluded=int(control.sum()),
                    invalid_excluded=int(gene.eq("").sum()),
                    n_guides=len(x),
                    n_symbols=len(a),
                    lfc_spearman=rho,
                    lfc_pearson=r,
                )
            )
    return pd.DataFrame(effects), pd.DataFrame(meta), pd.DataFrame(qc)


def build(primary):
    raw, new, qc = prepare(*read_sheets())
    wide, meta, med, dm = v.d1.load_data()
    keep = (
        meta.qc_tier.eq("CORE_GENOMEWIDE")
        & ~meta.control_arm.str.contains("Mutation:", case=False, na=False)
        & ~meta.screen_id.isin(v.NON_PARENTAL_OR_NON_KO)
    )
    core = meta.loc[keep]
    mat, arms = v.build_arm_matrix(
        v.align_orthology_and_hgnc(wide, core, med.index), core, dm
    )
    pd.testing.assert_frame_equal(arms, pd.read_csv(v.OUT / "parental_arms.csv"))
    arms = arms[arms.context.isin(v.POOL)].reset_index(drop=True)

    aligned = v.align_orthology_and_hgnc(raw, new, med.index)
    add, extra = v.build_arm_matrix(aligned, new, dm)
    assert set(extra.model) == set(
        arms.loc[arms.study.str.startswith("Dubrot"), "model"]
    )
    for arm in extra.itertuples():
        idx = qc.index[(qc.context == arm.context) & (qc.model == arm.model)].item()
        score = add[arm.key]
        qc.loc[idx, "n_aligned"] = score.count()
        qc.loc[idx, "n_pool"] = score.reindex(primary.index).count()
        sid = new.loc[
            (new.refined_context == arm.context) & (new.model_key == arm.model),
            "screen_id",
        ].item()
        qc.loc[idx, "slope_applied"] = v.legacy.resid_intrinsic(v.z(aligned[sid]), dm)[
            1
        ]
        signs = ANCHORS[arm.context.split("_")[1]]
        for g in signs:
            qc.loc[idx, g] = score.get(g, np.nan)
        signed = score.reindex(signs) * pd.Series(signs)
        qc.loc[idx, "n_expected_sign"] = signed.gt(0).sum()
        qc.loc[idx, "n_expected_abs_ge2"] = signed.ge(2).sum()
    for c, signs in ANCHORS.items():
        s = qc[qc.context == "Cytokine_" + c][list(signs)].median() * pd.Series(signs)
        print(c, "signed medians", s.to_dict(), flush=True)
        if not s.gt(0).all():
            raise ValueError("Check median direction for " + c)
    assert add.abs().max().max() <= 15 and len(extra) == 16
    return mat[arms.key], arms, med, add, extra, qc


def score(mat, arms, med):
    """Use script 44's frozen candidate pool, tie order and non-immune gates."""
    disc = pd.read_csv(v.r4.OUT / "discover.csv", index_col="gene").sort_index()
    env, tumor, glob, w = v.compute_shrunk_scores(mat, arms, disc.index)
    x = env.copy()
    x["measured_contexts"] = env.count(axis=1)
    x["core"] = -tumor
    x["Best_Context_Z"] = env.min(axis=1)
    x["Worst_Context_Z"] = env.max(axis=1)
    x["alert"] = x.Worst_Context_Z.ge(2.5)
    x["Global_Immune_Avg"] = glob
    x["eligible"] = (
        x.measured_contexts.gt(0)
        & disc.expressed
        & disc.t_observed
        & ~disc.t_harm
        & ~x.alert
        & disc.pass_3d
        & ~disc.TSG
    )
    genes = mat.index.intersection(med[med > -0.6].index).sort_values()
    fold = v.Fold(arms, mat.to_numpy().T, mat.index.get_indexer(genes), v.POOL[0])
    x["r1_tier_clean"] = v.classify_tiers(env, fold, genes)
    tail = x.core + disc.bonus
    offset = x.eligible.astype(int) * (1 + x.core.max() - x.core.min())
    scores = dict(
        Core=x.core,
        Global=-glob,
        Tail=tail,
        RRA=-v.legacy.kolde_rra_score(mat).reindex(x.index),
        R4_Core=x.core + offset,
        R4=tail + offset,
    )
    for method, s in scores.items():
        x[method] = s.rank(method="first", ascending=False, na_option="bottom").astype(
            int
        )
    return x, w


def replication(primary, expanded, mat, arms, add, extra):
    rows, details, risks = [], [], []
    for ctx, group in extra.groupby("context"):
        old = arms[arms.context == ctx]
        values = (
            add[group.key]
            .reindex(primary.index)
            .set_axis(group.model.to_list(), axis=1)
        )
        ref = primary[ctx]

        def compare(source, a, subset, models):
            b = values[models].mean(axis=1)
            common = pd.concat([a.reindex(primary.index), b], axis=1).dropna()
            u, t = common.iloc[:, 0], common.iloc[:, 1]
            nonzero = u.ne(0) & t.ne(0)
            rows.append(
                dict(
                    context=ctx,
                    metric="correlation",
                    reference=source,
                    subset=subset,
                    models="|".join(models),
                    n_obs=len(u),
                    spearman=u.corr(t, method="spearman"),
                    pearson=u.corr(t),
                    n_nonzero=nonzero.sum(),
                    same_sign=(u * t)[nonzero].gt(0).mean(),
                )
            )

        for arm in old.itertuples():
            compare(arm.key, mat[arm.key], "same_model", [arm.model])
        for model in values:
            compare("v3_context", ref, "single_model", [model])
        compare("v3_context", ref, "all", list(values))
        compare("v3_context", ref, "matched", list(old.model))
        compare("v3_context", ref, "other_models", sorted(set(values) - set(old.model)))
        for method in ["Core", "Global"]:
            for k in [25, 100]:
                top = values.loc[primary.nsmallest(k, method).index]
                hits, rev = top.le(-2).sum(), top.ge(2).sum()
                n = top.count()
                rows.append(
                    dict(
                        context=ctx,
                        metric="net_hit",
                        reference=method,
                        k=k,
                        subset="all",
                        n_obs=n.sum(),
                        n_planned=top.size,
                        hits=hits.sum(),
                        reverse=rev.sum(),
                        net_observed=(hits - rev).sum() / n.sum(),
                        net_planned=(hits - rev).sum() / top.size,
                        net_arm_mean=((hits - rev) / n).mean(),
                    )
                )
                if k == 25:
                    for g, s in top.iterrows():
                        details.append(
                            dict(
                                context=ctx,
                                method=method,
                                gene=g,
                                cluster=clusters.get(g, ""),
                                rank_37=primary.at[g, method],
                                rank_53=expanded.at[g, method],
                                median_z=s.median() if s.count() else np.nan,
                                n_sens=s.le(-2).sum(),
                                n_obs=s.count(),
                                n_reverse=s.ge(2).sum(),
                                **s.to_dict(),
                            )
                        )
        for g in sorted(RISK):
            s = values.loc[g]
            risks.append(
                dict(
                    context=ctx,
                    gene=g,
                    upstream_qc=g in bench.UPSTREAM_QC_GENES,
                    v3_context_z=ref[g],
                    n_obs=s.count(),
                    max_z=s.max(),
                    max_model=s.idxmax() if s.count() else "",
                    n_ge_2_5=s.ge(2.5).sum(),
                    v3_alert=primary.at[g, "alert"],
                    expanded_alert=expanded.at[g, "alert"],
                    **s.to_dict(),
                )
            )
    return [pd.DataFrame(x) for x in [rows, details, risks]]


def active_genes(mat, med):
    complete = mat.loc[med[med > -0.6].index.intersection(mat.index)].dropna()
    return complete.index[(complete.abs() >= 2.5).sum(axis=1) >= 2]


def variance(mat, arms, genes):
    table = (
        v.d1.partition(mat.loc[genes, arms.key].to_numpy(), arms)
        .set_index("component")
        .share
    )
    shares = table[table.index.str.startswith("VC_")]
    assert len(shares) == 4 and np.isclose(shares.sum(), 1)
    return shares


def benchmarks(x):
    # Script 45 writes several diagnostics. Isolate all writes from v3_clean.
    with (
        TemporaryDirectory() as folder,
        patch.object(bench, "V3", Path(folder)),
        redirect_stdout(StringIO()),
    ):
        bench.audit_equal_budget_protection_and_recall(x)
        bench.audit_p0_descriptive_and_leave_k_out(x)
        return [
            pd.read_csv(Path(folder) / (name + ".csv"))
            for name in [
                "p0_summary",
                "equal_budget_protection_vs_recall",
                "p0_clean_parental_studies",
            ]
        ]


def summarize(x, mat, arms, w, common, p0, budget):
    metrics = {
        ("design", "all", "studies"): arms.study.nunique(),
        ("design", "all", "arms"): len(arms),
        ("design", "all", "models"): arms.model.nunique(),
        ("design", "all", "candidates"): len(x),
    }
    for c in ANCHORS:
        ctx = "Cytokine_" + c
        a = arms[arms.context == ctx]
        metrics["design", ctx, "studies"] = a.study.nunique()
        metrics["design", ctx, "arms"] = len(a)
        metrics["design", ctx, "weight"] = w[ctx]
    for label, genes in common.items():
        metrics["D1", label, "n_genes"] = len(genes)
        for key, share in variance(mat, arms, genes).items():
            metrics["D1", label, key] = share
    for r in p0.query("k==100").itertuples():
        if r.method in METHODS:
            metrics["P0_top100", r.method, "net_observed"] = r.net
            metrics["P0_top100", r.method, "net_planned"] = r.net_planned
    n = int(x.alert.sum())
    selectors = {
        "MaxZ": set(x.index[x.alert]),
        "Global_resistant": set(x.nlargest(n, "Global_Immune_Avg").index),
        "context_SD": set(x[v.POOL].std(axis=1).nlargest(n).index),
    }
    for (name, chosen), r in zip(
        selectors.items(), budget.iloc[2:5].itertuples(), strict=True
    ):
        assert n == r.n_flagged_genome == len(chosen) and r.n_risk_recalled == len(
            RISK & chosen
        )
        metrics["risk", name, "budget"] = n
        metrics["risk", name, "recall_of_10"] = r.n_risk_recalled
        metrics["risk", name, "recall_nonQC_of_7"] = len(
            (RISK - bench.UPSTREAM_QC_GENES) & chosen
        )
        metrics["risk", name, "clusters_of_6"] = sum(
            bool(s & chosen) for s in bench.RISK_PATHWAY_CLUSTERS.values()
        )
        metrics["risk", name, "flagged_clinical_of_17"] = r.n_aligned_ind
        metrics["risk", name, "missed_genes"] = "|".join(sorted(RISK - chosen))
    return metrics


def comparison(x, y, first, second):
    for method in ["Core", "Global"]:
        for label, a in [(first, x), (second, y)]:
            label["ranking", method, "spearman_vs_37"] = x[method].corr(
                a[method], method="spearman"
            )
            for k in [25, 100]:
                old = x.nsmallest(k, method).index
                new = a.nsmallest(k, method).index
                label["ranking", method, "overlap_vs_37_of_" + str(k)] = len(
                    old.intersection(new)
                )
                if k == 25:
                    label["ranking", method, "entered_vs_37"] = "|".join(
                        new.difference(old, sort=False)
                    )
                    label["ranking", method, "exited_vs_37"] = "|".join(
                        old.difference(new, sort=False)
                    )
    assert first.keys() == second.keys()
    return pd.DataFrame(
        [(*key, val, second[key]) for key, val in first.items()],
        columns=["section", "group", "metric", BASE, PLUS],
    )


def main():
    v.r4.verify()
    v.verify_symbol_inputs()
    bench.p27.verify(bench.p28.LOCK)
    bench.p28.gate()
    primary = pd.read_csv(
        v.OUT / "discover_clean_parental.csv", index_col="gene"
    ).sort_index()
    assert len(primary) == 16432 and primary.index.is_unique
    print("Checking Cheruiyot Table 1 and rebuilding 37 arms", flush=True)
    mat, arms, med, add, extra, qc = build(primary)
    full = pd.concat([mat, add], axis=1)
    all_arms = pd.concat([arms, extra], ignore_index=True)
    assert len(arms) == 37 and len(all_arms) == 53 and all_arms.study.nunique() == 17
    assert all_arms.key.is_unique and full.columns.equals(pd.Index(all_arms.key))
    x, w = score(mat, arms, med)
    pd.testing.assert_frame_equal(x, primary[x.columns])
    np.testing.assert_allclose(
        w,
        pd.read_csv(v.OUT / "v4_context_weights.csv", index_col=0)
        .loc[w.index]
        .context_weight,
    )
    y, w2 = score(full, all_arms, med)
    assert w2["Cytokine_TNFa"] == 0.5 and w2["Cytokine_IFNg"] == 0.6
    a, b = active_genes(mat, med), active_genes(full, med)
    fixed = a.intersection(full.dropna().index)
    assert len(a) == 2737 and len(fixed) > 0
    print("Verified 37-arm scores. Recomputing P0 and risk benchmarks", flush=True)
    old = [
        pd.read_csv(v.OUT / (name + ".csv"))
        for name in [
            "p0_summary",
            "equal_budget_protection_vs_recall",
            "p0_clean_parental_studies",
        ]
    ]
    new = benchmarks(y)
    first = summarize(
        x, mat, arms, w, dict(reselected=a, fixed_37_complete=fixed), *old[:2]
    )
    second = summarize(
        y, full, all_arms, w2, dict(reselected=b, fixed_37_complete=fixed), *new[:2]
    )
    original = pd.read_csv(
        v.OUT / "d1_variance_parental_vs_mixed.csv", index_col=0
    ).iloc[:4, -1]
    np.testing.assert_allclose(
        [first["D1", "reselected", k] for k in original.index], original, atol=1e-6
    )
    comp = comparison(x, y, first, second)
    summary, detail, risks = replication(x, y, mat, arms, add, extra)
    studies = pd.concat(
        [t.assign(design=name) for t, name in [(old[2], BASE), (new[2], PLUS)]]
    )
    studies = studies[studies.k.eq(100) & studies.method.isin(METHODS)]
    assert len(studies) == 50 and studies.pmid.nunique() == 5
    tables = {
        "cheruiyot_qc_and_direction_check": qc,
        "cheruiyot_replication_summary": summary,
        "cheruiyot_top25_replication": detail,
        "cheruiyot_risk_replication": risks,
        "sensitivity_37_vs_53_comparison": comp,
        "p0_top100_by_study": studies,
    }
    OUT.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        table.to_csv(
            OUT / (name + ".csv"),
            index=False,
            encoding="utf-8-sig",
            float_format="%.10g",
        )
    print(comp.to_string(index=False))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
