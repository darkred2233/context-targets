"""Post hoc diagnostic analyses. Never replace the frozen method or shortlist."""

from importlib import import_module
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from sklearn.metrics import average_precision_score

ext = import_module("35_r4_external")
r = ext.r
out = r.OUT


def read(name):
    return pd.read_csv(out / (name + ".csv"))


def verify(x):
    r.verify()
    assert (
        r.sha(out / "clinical_evidence_corrected.csv")
        == "f355de317f8651e8c81d183989f8a6ff0260343cc3805a3487411f0127f29fb9"
    )
    assert x.index.is_unique and x.bonus.between(0, 0.25).all()
    assert np.allclose(x.core, -x.tumor_robust_z)
    assert np.allclose(x["tail"], x.core + x.bonus)
    assert np.allclose(x.Worst_Context_Z, x[r.POOL].max(axis=1))
    assert np.array_equal(x.eligible, x.R4.le(x.eligible.sum()))
    assert not x.loc[x.R4.le(100), ["alert", "TSG", "t_harm"]].any().any()
    assert not x.index[x.R4.le(100)].intersection(["STK11", "PTEN", "KEAP1"]).size
    for col in ext.methods:
        assert np.array_equal(np.sort(x[col]), np.arange(1, len(x) + 1))
    m = read("positive_metrics")
    e = read("benchmark_coverage")
    cases = e[e.version.eq("discover") & e.independent.eq("True") & e.aligned]
    for row in m[m.scope.eq("discover/independent/all") & m.k.eq(100)].itertuples():
        y = x.index.isin(cases.gene)
        assert np.isclose(average_precision_score(y, -x[row.method]), row.ap)
        assert (y & (x[row.method] <= 100)).sum() == row.hits
    for row in read("clinical_ci").dropna(subset=["hi"]).itertuples():
        assert np.isclose(binomtest(row.k, row.n).proportion_ci().high, row.hi)
    z = read("p0_arms")
    assert z.groupby(["policy", "method", "k"]).arm.nunique().eq(10).all()
    assert z.pmid.nunique() == 5
    assert np.allclose(z.net, (z.hits - z.harm) / z.observed, equal_nan=True)
    assert read("pubmed").status.eq("ok").all()
    for name in ["A", "B"]:
        a = read(name)
        assert (
            a.eligible.all()
            and not a[["risk_reference", "acquired_report"]].any().any()
        )
        assert set(a.gene) <= set(read("tcga").gene)


def flags(x):
    return pd.DataFrame(
        dict(
            organoid=x.pass_3d,
            expression=x.expressed,
            T_coverage=x.t_observed,
            T_review=~x.t_harm,
            MaxZ=~x.alert,
            TSG=~x.TSG,
        )
    )


def coverage(x):
    f = flags(x)
    assert f.all(axis=1).equals(x.eligible)
    c = read("clinical_flags").set_index("gene")
    assert c.index.is_unique
    rows = []
    for key, subset in {
        "all": c,
        "aligned": c[c.aligned],
        "independent": c[c.independent.eq("True")],
        "aligned_independent": c[c.independent.eq("True") & c.aligned],
    }.items():
        sub = x[x.index.isin(subset.index)]
        rows.append(
            dict(
                scope=key,
                reference=len(subset),
                T1_measured=subset.evaluable.eq(True).sum(),
                in_pool=len(sub),
                retained=sub.eligible.sum(),
                top100=sub.R4.le(100).sum(),
                **(~f.loc[sub.index]).sum().to_dict(),
            )
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "clinical_attrition.csv", index=False)
    print(summary.to_string(index=False))
    c.join(x[["eligible", "R4", "path"]]).join(f.add_prefix("pass_")).to_csv(
        out / "clinical_routes.csv"
    )


def ablation(x):
    p = ext.p
    audit = ext.audit
    audit.verify(p.LOCK)
    p.gate()
    orth = audit.orthology()
    books = {}
    rows = []
    f = flags(x)
    groups = {"Tail": x, "R4": x[x.eligible]}
    for field in f:
        groups["omit_" + field] = x[f.drop(columns=field).all(axis=1)]
    # Restore the T1b universe before T2 filtered 3D essentials.
    t2 = import_module("22_t2_translatable_target_discovery")
    full = t2.score(
        pd.read_csv(r.T1, index_col="gene"), t2.expression_summary(), drop_3d=True
    )
    full = r.score(full, True)
    assert (
        full.index[full.eligible]
        .sort_values()
        .equals(x.index[x.eligible].sort_values())
    )
    groups["omit_organoid"] = full[flags(full).drop(columns="organoid").all(axis=1)]
    selected = set(read("A").gene) | set(read("B").gene)
    cards = []
    anchor = set(x[x.eligible].nsmallest(100, "Tail").index)
    for rec in audit.table().itertuples():
        if rec.status != "primary":
            continue
        y = p.normalize(p.read_effect(rec, books, orth))
        for gene in sorted(selected):
            val = y.get(gene, np.nan)
            cards.append(
                dict(
                    gene=gene,
                    pmid=rec.pmid,
                    arm=rec.arm,
                    pressure=rec.context,
                    observed=pd.notna(val),
                    hit=val <= -2,
                    reverse=val >= 2,
                )
            )
        for name, frame in groups.items():
            genes = frame.nsmallest(100, "Tail").index
            a = y.reindex(genes).dropna()
            hits = a.le(-2).sum()
            harm = a.ge(2).sum()
            rows.append(
                dict(
                    pmid=rec.pmid,
                    arm=rec.arm,
                    variant=name,
                    changed=len(set(genes) - anchor),
                    observed=len(a),
                    hits=hits,
                    harm=harm,
                    net=(hits - harm) / len(a) if len(a) else np.nan,
                    planned=(hits - harm) / 100,
                )
            )
    for wb in books.values():
        wb.close()
    cards = pd.DataFrame(cards)
    cards.to_csv(out / "candidate_p0_arms.csv", index=False)
    counts = cards.groupby("gene")[["observed", "hit", "reverse"]].sum()
    counts["hit_studies"] = (
        cards[cards.hit]
        .groupby("gene")
        .pmid.nunique()
        .reindex(counts.index, fill_value=0)
    )
    counts["reverse_studies"] = (
        cards[cards.reverse]
        .groupby("gene")
        .pmid.nunique()
        .reindex(counts.index, fill_value=0)
    )
    print(counts)
    counts.to_csv(out / "candidate_p0.csv")
    v = pd.DataFrame(rows)
    v.to_csv(out / "ablation_arms.csv", index=False)
    s = (
        v.groupby(["variant", "pmid"])[["net", "planned"]]
        .mean()
        .groupby(level=0)
        .mean()
    )
    s["changed"] = v.groupby("variant").changed.first()
    s["delta"] = s.net - s.loc["R4", "net"]
    main = (
        read("p0_summary")
        .query("policy=='all' and scope=='all' and k==100")
        .set_index("method")
    )
    assert np.allclose(s.loc[["R4", "Tail"], "net"], main.loc[["R4", "Tail"], "net"])
    print(s.round(5))
    s.to_csv(out / "ablation.csv")


if __name__ == "__main__":
    x = read("discover").set_index("gene")
    verify(x)
    coverage(x)
    ablation(x)
