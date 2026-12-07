"""Post-hoc H3 decomposition. Reconstruct and verify frozen counts before exporting."""
from importlib import import_module
from itertools import product
from warnings import filterwarnings

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold

d1 = import_module("17_diag_d1_variance_decomposition")
r1 = import_module("18_router_m1_gates_m2")
inference = import_module("18b_router_results")

META = ["fold", "arm", "context", "study", "model"]
ARM = ["study", "arm"]
AXES = ("MHC_I_IFN", "GPI", "Other")
GROUPS = {
    "alarm": ("A1", "A2"),
    "A1": ("A1",),
    "A2": ("A2",),
    "non_alarm": ("S", "C"),
}
FIG = ROOT / "results/figures/router"


def reconstruct():
    mat, arms, med = d1.build_arm_matrix()
    genes = med[med > -0.6].index.intersection(mat.index)
    eligible = mat.index.get_indexer(genes)
    mhc = genes.isin(d1.MHC_IFN)
    gpi = genes.isin(pd.read_csv(d1.GPI).gene)
    assert not np.any(mhc & gpi), "Reference mechanism axes must be disjoint"
    values = mat.to_numpy().T
    records = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    assert records.groupby("fold").arm.nunique().to_dict() == {"strict": 38, "study_only": 38}
    assert not records.duplicated(["fold", "arm"]).any()
    tables = []
    for rec in records.itertuples(index=False):
        train = arms[arms.context.isin(POOL) & arms.study.ne(rec.study)]
        if rec.fold == "strict":
            train = train[train.model.ne(rec.model)]
            assert rec.model not in set(train.model)
        assert rec.study not in set(train.study)
        assert set(train.key) == set(rec.train_ids.split("|"))
        ctx = Fold(train, values, eligible, rec.context)
        tier, support, pred, _, comparable = ctx.fit(ctx.full, score=True, resolve=True)
        pred["Standard_Kolde_RRA"] = legacy.kolde_rra_score(mat[train.key]).to_numpy()[eligible]
        pool = comparable & np.all(np.isfinite(list(pred.values())), axis=0)
        glob, y = pred[r1.GLOB], mat[rec.arm].to_numpy()[eligible]
        # Keep the least stringent pool in memory for the threshold grid.
        mask = pool & np.isfinite(y) & (glob <= -1.5)
        tables.append(pd.DataFrame({
            **{k: getattr(rec, k) for k in META},
            "gene": genes[mask],
            "tier": np.array(r1.TIERS)[tier[mask]],
            "support": support[mask],
            "glob": glob[mask],
            "target": pred["Context_Matched"][mask],
            "y": y[mask],
            "is_backfire": y[mask] >= 2,
            "is_hit": y[mask] <= -2,
            "is_mhc_ifn": mhc[mask],
            "is_gpi": gpi[mask],
            "axis_group": np.select([mhc[mask], gpi[mask]], AXES[:2], default="Other"),
        }))
        ctx.clear()
    return records[META], pd.concat(tables, ignore_index=True)


def verify_frozen(folds, genes):
    keys = META + ["group"]
    groups = folds.merge(pd.DataFrame({"group": ["alarm", "non_alarm"]}), how="cross")
    x = genes.assign(group=np.where(genes.tier.isin(GROUPS["alarm"]), "alarm", "non_alarm"))
    counts = x.groupby(keys)["is_backfire"].agg(n="size", events="sum")
    actual = groups.join(counts, on=keys).fillna({"n": 0, "events": 0})
    frozen = pd.read_csv(r1.OUT / "r1_alarm.csv")
    # Check both keys and counts. Inner joins alone would hide a missing arm/group.
    columns = keys + ["n", "events"]
    pd.testing.assert_frame_equal(
        actual[columns].sort_values(keys).reset_index(drop=True),
        frozen[columns].sort_values(keys).reset_index(drop=True), check_dtype=False,
    )
    print(f"Verified all {len(frozen)} frozen H3 rows (keys, n, events).", flush=True)


def tally(genes, arms):
    """One row per arm, with zero counts retained for every absent subgroup."""
    all_arms = pd.MultiIndex.from_frame(arms[ARM].drop_duplicates())
    groups = {"A1_direct": ("A1",), "A1_indirect": ("A1",), **GROUPS}
    tables = {}
    for group, tiers in groups.items():
        x = genes[genes.tier.isin(tiers)]
        if group in ("A1_direct", "A1_indirect"):
            x = x[x.support.eq(2 if group == "A1_direct" else 1)]
        counts = x.groupby(ARM).is_backfire.agg(n="size", events="sum")
        tables[group] = counts.reindex(all_arms, fill_value=0)
    return pd.concat(tables, axis=1)


def rate(counts):
    return counts.events / counts.n.where(counts.n > 0)


def pair_stats(counts, left, right, pairing, alternative="greater", min_left=1):
    x = counts[[left, right]]
    if pairing == "study_pooled":
        n = x.groupby(level="study").sum()
        valid = (n[left].n > 0) & (n[right].n > 0)
        matched = x.loc[x.index.get_level_values("study").isin(n.index[valid])]
        rates = pd.DataFrame({g: rate(n.loc[valid, g]) for g in (left, right)})
    else:
        valid = (x[left].n >= min_left) & (x[right].n > 0)
        matched = x.loc[valid]
        if pairing == "arm_paired_study_pooled":
            matched_by_study = matched.groupby(level="study").sum()
            rates = pd.DataFrame({g: rate(matched_by_study[g]) for g in (left, right)})
        else:
            rates = pd.DataFrame({g: rate(matched[g]) for g in (left, right)}).groupby(level="study").mean()

    delta = rates[left] - rates[right]
    lo, hi = inference.interval(delta) if len(delta) else (np.nan, np.nan)
    n_left, events_left = matched[left].sum()
    n_right, events_right = matched[right].sum()
    return dict(
        n_studies_valid=len(delta),
        n_arms_valid=int((matched[left].n.gt(0) | matched[right].n.gt(0)).sum()),
        n_arms_left=int(matched[left].n.gt(0).sum()), n_arms_right=int(matched[right].n.gt(0).sum()),
        n_left=int(n_left), events_left=int(events_left), n_right=int(n_right), events_right=int(events_right),
        rate_left=rates[left].mean(), rate_right=rates[right].mean(),
        rate_difference=delta.mean(), ci_low=lo, ci_high=hi,
        p=inference.signed_rank(delta, alternative),
    ), rates


def summarize(genes, count, group):
    n, events = (int(v) for v in count.sum())
    arm_rates = rate(count)
    x = genes[genes.tier.isin(GROUPS.get(group, ("A1",)))]
    if group.startswith("A1_"):
        x = x[x.support.eq(2 if group == "A1_direct" else 1)]
    return dict(
        n_obs=n, n_unique_genes=x.gene.nunique(), events=events, pooled_rate=events/n if n else np.nan,
        n_arms=int(count.n.gt(0).sum()),
        n_studies=int(count[count.n.gt(0)].index.get_level_values("study").nunique()),
        study_mean_rate=arm_rates.groupby(level="study").mean().mean(),
    )


def axis_scopes(genes):
    return {
        "all_genes": genes,
        "excl_mhc_ifn": genes[~genes.is_mhc_ifn],
        "excl_mhc_ifn_gpi": genes[~(genes.is_mhc_ifn | genes.is_gpi)],
    }


def axis_sensitivity(counts, genes):
    main, rates = pair_stats(counts, "alarm", "non_alarm", "arm_paired")
    weighted, _ = pair_stats(counts, "alarm", "non_alarm", "arm_paired_study_pooled")
    min3, _ = pair_stats(counts, "alarm", "non_alarm", "arm_paired", min_left=3)
    alarms = genes[genes.tier.isin(GROUPS["alarm"])]
    return dict(
        **main, total_alarm_n=len(alarms), total_alarm_events=int(alarms.is_backfire.sum()),
        n_unique_alarm_genes=alarms.gene.nunique(),
        n_unique_alarm_backfire_genes=alarms.loc[alarms.is_backfire, "gene"].nunique(),
        **{f"study_pooled_{k}": v for k, v in weighted.items()},
        **{f"min3_{k}": v for k, v in min3.items()},
    ), rates


def gene_ledger(genes):
    records = []
    for (fold, gene), x in genes[genes.tier.isin(GROUPS["alarm"])].groupby(["fold", "gene"]):
        bf = x[x.is_backfire]
        records.append(dict(
            fold=fold, gene=gene, axis_group=x.axis_group.iloc[0],
            n_arms_alarm=x.arm.nunique(), n_studies_alarm=x.study.nunique(),
            n_arms_A1=int(x.tier.eq("A1").sum()), n_arms_A2=int(x.tier.eq("A2").sum()),
            n_backfire=len(bf), pooled_backfire_rate=len(bf)/len(x),
            backfire_contexts="|".join(sorted(bf.context.unique())),
            backfire_studies="|".join(sorted(bf.study.unique())),
        ))
    return pd.DataFrame(records).sort_values(["fold", "n_backfire", "gene"], ascending=[True, False, True])


def decompose(folds, broad, genes, ledger):
    drivers = ledger[ledger.fold.eq("strict") & ledger.n_backfire.gt(0)].gene.head(10)
    axes, comparisons, cross, contexts, grid = [], [], [], [], []
    strict_rates = {}
    for fold, arms in folds.groupby("fold", sort=False):
        main = genes[genes.fold.eq(fold)]
        scopes = axis_scopes(main)
        for name, x in scopes.items():
            row, rates = axis_sensitivity(tally(x, arms), x)
            axes.append(dict(fold=fold, scope=name, excluded_gene="", **row))
            if fold == "strict":
                strict_rates[name] = rates
        for gene in drivers:
            x = main[main.gene.ne(gene)]
            row, _ = axis_sensitivity(tally(x, arms), x)
            axes.append(dict(fold=fold, scope="logo_top_drivers", excluded_gene=gene, **row))

        for scope, x in {"all_genes": main, "other_only": scopes["excl_mhc_ifn_gpi"]}.items():
            totals = tally(x, arms)
            for group in totals.columns.get_level_values(0).unique():
                comparisons.append(dict(fold=fold, scope=scope, kind="absolute",
                                        group=group, **summarize(x, totals[group], group)))
            for left, right, alternative in [("A1", "non_alarm", "greater"),
                                             ("A2", "non_alarm", "greater"),
                                             ("A1", "A2", "two-sided")]:
                for pairing in ("arm_paired", "study_pooled"):
                    row, _ = pair_stats(totals, left, right, pairing, alternative)
                    comparisons.append(dict(fold=fold, scope=scope, kind="paired", group=left,
                                            reference=right, pairing=pairing, alternative=alternative, **row))
        for axis in AXES:
            x = main[main.axis_group.eq(axis)]
            counts = tally(x, arms)
            for tier in ("A1", "A2"):
                cross.append(dict(fold=fold, tier=tier, axis_group=axis, **summarize(x, counts[tier], tier)))

        for context, context_arms in arms.groupby("context"):
            for scope in ("all_genes", "excl_mhc_ifn"):
                x = scopes[scope][scopes[scope].context.eq(context)]
                counts = tally(x, context_arms)
                for group in GROUPS:
                    contexts.append(dict(fold=fold, context=context, scope=scope, group=group,
                                         **summarize(x, counts[group], group)))

        for glob_cut, y_cut in product((-1.5, -2.0, -2.5), (1.5, 2.0, 2.5)):
            x = broad[broad.fold.eq(fold) & broad.glob.le(glob_cut)].copy()
            x["is_backfire"] = x.y.ge(y_cut)
            for scope, selected in axis_scopes(x).items():
                row, _ = pair_stats(tally(selected, arms), "alarm", "non_alarm", "arm_paired")
                grid.append(dict(fold=fold, scope=scope, glob_cutoff=glob_cut, y_cutoff=y_cut,
                                 n_unique_alarm_genes=selected[selected.tier.isin(GROUPS["alarm"])].gene.nunique(),
                                 **row))
    return {
        "axis_sensitivity": pd.DataFrame(axes), "a1_a2_comparison": pd.DataFrame(comparisons),
        "tier_x_axis": pd.DataFrame(cross), "by_context": pd.DataFrame(contexts),
        "threshold_grid": pd.DataFrame(grid),
    }, strict_rates


def plot(tables, strict_rates, genes):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.ticker import PercentFormatter

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(14.7, 5.25), layout="constrained")
    color = "#087f73"
    ticks = []
    labels = ["All genes", "Exclude MHC-I/IFN", "Exclude both axes"]
    for i, (label, rates) in enumerate(zip(labels, strict_rates.values())):
        x = np.array([0, 1]) + 2.35*i
        a.plot(x, rates[["non_alarm", "alarm"]].to_numpy().T, color="#b8c4ce", lw=.7, alpha=.8)
        a.plot(x, rates[["non_alarm", "alarm"]].mean(), "o-", color=color, lw=2, markersize=4)
        ticks.append(f"{label}\n{len(rates)} studies")
    a.set(xticks=[.5, 2.85, 5.20], xticklabels=ticks, ylim=(-.03, .88),
          xlabel="No alarm (left) and alarm (right)", ylabel="Study-level backfire rate")
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.set_title("A  Within-study alarm comparison", loc="left", fontsize=11)

    strict = genes[genes.fold.eq("strict")]
    absolute = tables["a1_a2_comparison"].query("fold=='strict' and scope=='all_genes' and kind=='absolute'").set_index("group")
    labels = ["A1", "A2", "non_alarm"]
    colors = ["#9f6331", "#77649b", "#68aba1"]
    for i, tier in enumerate(labels):
        rec = absolute.loc[tier]
        part = strict[strict.tier.isin(GROUPS[tier])].groupby("axis_group").is_backfire.sum()
        left = 0
        for axis, hue in zip(AXES, colors):
            width = part.get(axis, 0) / rec.n_obs if rec.n_obs else 0
            b.barh(i, width, left=left, color=hue, height=.55)
            left += width
        b.text(rec.pooled_rate + .007, i, f"{int(rec.events)}/{int(rec.n_obs)}", va="center", fontsize=8)
    b.set(yticks=range(3), yticklabels=["A1", "A2", "No alarm"], xlabel="Pooled backfire rate")
    b.set_xlim(0, max(absolute.loc[labels, "pooled_rate"]) * 1.27 + .04)
    b.invert_yaxis()
    b.xaxis.set_major_formatter(PercentFormatter(1))
    b.set_title("B  Backfires by tier and gene set", loc="left", fontsize=11)
    b.legend(handles=[Patch(color=col, label=label) for col, label in zip(colors, ("MHC-I/IFN", "GPI", "Other"))],
             loc="upper center", bbox_to_anchor=(.5, -.14), frameon=False, fontsize=8, ncol=3)

    order = ["CAR-T_Coculture", "CTL_Coculture", "Cytokine_IFNg", "InVivo_WT_Immune", "NK_Coculture"]
    short = {"CAR-T_Coculture": "CAR-T", "CTL_Coculture": "CTL", "Cytokine_IFNg": "IFN-γ",
             "InVivo_WT_Immune": "In vivo immune", "NK_Coculture": "NK"}
    view = tables["by_context"].query("fold=='strict' and scope=='all_genes'")
    n_studies = view[view.group.eq("alarm")].set_index("context").reindex(order)["n_studies"]
    styles = {"alarm": ("o", color), "A1": ("^", "#9f6331"), "A2": ("s", "#77649b"),
              "non_alarm": ("x", "#586574")}
    for offset, (group, (marker, hue)) in zip(np.linspace(-.28, .28, 4), styles.items()):
        x = view[view.group.eq(group)].set_index("context").reindex(order)
        c.scatter(x.study_mean_rate, np.arange(len(order))+offset, marker=marker, color=hue, s=46)
    c.set(yticks=range(len(order)),
          yticklabels=[f"{short[k]} (n={int(n_studies[k])})" for k in order],
          xlim=(-.02, min(1.04, view.study_mean_rate.max() + .09)), xlabel="Study-mean backfire rate")
    c.invert_yaxis()
    c.xaxis.set_major_formatter(PercentFormatter(1))
    c.set_title("C  Observed rates by test context", loc="left", fontsize=11)
    c.legend(handles=[Line2D([], [], color=h, marker=m, linestyle="none", label=l.replace("_", " "))
                      for l, (m, h) in styles.items()],
             loc="upper center", bbox_to_anchor=(.5, -.14), ncol=2, frameon=False, fontsize=8)
    for ax in (a, b, c):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y" if ax is a else "x", alpha=.16)
        ax.set_axisbelow(True)
    fig.suptitle("Post-hoc decomposition of H3  |  Strict held-out folds", fontsize=14)
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"r1_h3_decomposition.{ext}", dpi=205)
    plt.close(fig)


def main():
    filterwarnings("ignore", message="Mean of empty slice")
    folds, broad = reconstruct()
    genes = broad[broad.glob.le(-2)].copy()
    verify_frozen(folds, genes)
    ledger = gene_ledger(genes)
    tables, rates = decompose(folds, broad, genes, ledger)
    primary = tables["axis_sensitivity"].query("scope=='all_genes'").set_index("fold")
    frozen = pd.read_csv(r1.OUT / "r1_endpoints.csv").query("endpoint=='H3'").set_index("fold")
    np.testing.assert_allclose(
        primary[["rate_left", "rate_right", "rate_difference", "p"]],
        frozen.loc[primary.index, ["alarm_rate", "non_alarm_rate", "estimate", "p"]],
        rtol=0, atol=1e-14,
    )
    for name, frame in {"gene_level": genes, "alarm_gene_ledger": ledger, **tables}.items():
        frame.to_csv(r1.OUT / f"r1_h3_{name}.csv", index=False, encoding="utf-8-sig")
    plot(tables, rates, genes)
    print(primary[["rate_left", "rate_right", "rate_difference", "p"]].to_string(), flush=True)


if __name__ == "__main__":
    with threadpool_limits(limits=1, user_api="blas"):
        main()
