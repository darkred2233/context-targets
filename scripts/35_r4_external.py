"""Reuse the exact P0 sources. Never re-rank based on observed targets."""

import numpy as np
import pandas as pd
from importlib import import_module

r = import_module("30_r4_discover")
p = import_module("28_p0_external")
audit = p.audit
bench = p.bench

out = r.OUT
methods = ["R4", "Global", "RRA", "T2", "Core", "Tail"]


def compare(data):
    contrasts = []
    for (policy, scope, k), g in data.groupby(["policy", "scope", "k"]):
        for metric in ("net", "hit_rate", "harm_rate", "net_planned"):
            wide = g.pivot(index=["pmid", "arm"], columns="method", values=metric)
            for method in ["Global", "RRA", "T2", "Core", "Tail"]:
                a = (wide.R4 - wide[method]).dropna()
                v = a.groupby("pmid").mean()
                direction = -1 if metric == "harm_rate" else 1
                contrasts.append(
                    dict(
                        policy=policy,
                        scope=scope,
                        k=k,
                        metric=metric,
                        against=method,
                        arms=len(a),
                        nonzero=(v.abs() > 1e-12).sum(),
                        p_one=bench.signed_rank(v * direction, False),
                        **bench.paired_stats(v),
                    )
                )
    z = pd.DataFrame(contrasts)
    mask = (
        z.policy.eq("all")
        & z.scope.eq("all")
        & z.k.eq(100)
        & z.metric.eq("net")
        & z.against.isin(["Global", "RRA"])
    )
    z.loc[mask, "holm"] = bench.holm(z.loc[mask, "p_one"])
    return z


def main():
    r.verify()
    audit.verify(p.LOCK)
    p.gate()
    base = pd.read_csv(out / "discover.csv", index_col="gene")
    qc = pd.read_csv(audit.OUT / "p0_external_qc.csv").set_index("arm")
    orth = audit.orthology()
    rows = []
    books = {}
    for rec in audit.table().itertuples():
        if rec.status != "primary":
            continue
        y = p.normalize(p.read_effect(rec, books, orth))
        assert (
            len(y) == qc.loc[rec.arm, "scaled"]
            and y.ge(2).sum() == qc.loc[rec.arm, "bad"]
            and y.le(-2).sum() == qc.loc[rec.arm, "hit"]
        )
        for policy, frame in [("all", base), ("common", base[base.eligible])]:
            for name in methods:
                for k in [50, 100]:
                    genes = frame.nsmallest(k, name).index
                    observed = y.reindex(genes).dropna()
                    n = len(observed)
                    hits = observed.le(-2).sum()
                    harm = observed.ge(2).sum()
                    rows.append(
                        dict(
                            policy=policy,
                            pmid=rec.pmid,
                            arm=rec.arm,
                            pressure=rec.context,
                            k=k,
                            method=name,
                            observed=n,
                            hits=hits,
                            harm=harm,
                            hit_rate=hits / n if n else np.nan,
                            harm_rate=harm / n if n else np.nan,
                            net=(hits - harm) / n if n else np.nan,
                            net_planned=(hits - harm) / k,
                        )
                    )
    for wb in books.values():
        wb.close()
    x = pd.DataFrame(rows)
    assert x.arm.nunique() == 10 and x.pmid.nunique() == 5
    x.to_csv(out / "p0_arms.csv", index=False)
    views = pd.concat(
        [
            x.assign(scope="all"),
            x[x.pressure.isin(audit.APPLICABLE)].assign(scope="matched"),
            x.assign(scope=x.pressure),
        ]
    )
    key = ["policy", "scope", "k", "method"]
    sums = views.groupby(key)[["observed", "hits", "harm"]].sum()
    studies = views.groupby(key + ["pmid"])[
        ["hit_rate", "harm_rate", "net", "net_planned"]
    ].mean()
    studies.to_csv(out / "p0_studies.csv")
    summary = sums.join(studies.groupby(level=[0, 1, 2, 3]).mean()).join(
        studies.groupby(level=[0, 1, 2, 3]).net.count().rename("n_studies")
    )
    summary.to_csv(out / "p0_summary.csv")
    z = compare(views)
    z.to_csv(out / "p0_paired.csv", index=False)
    print(summary.loc[("all", "all")].round(4).to_string())
    print(z.dropna(subset=["holm"]).to_string(index=False))
    # Triaging instead of deleting: disjoint counts from the archived LOSO flags.
    a = (
        pd.read_csv(r.R3 / "t1_good_target_recall_audit.csv")
        .query("endpoint=='LOSO'")
        .set_index("gate")
    )
    n = int(a.loc["Tumor", "n_evaluable"])
    h = int(a.loc["Tumor", "n_excluded"])
    t = int(a.loc["Friendly-fire only trigger", "n_excluded"])
    both = int(a.loc["Both triggers", "n_excluded"])
    assert h + t == a.loc["Systemic", "n_excluded"] and n == 18657
    rows = []
    for tag, count in [
        ("tumor_only", h - both),
        ("both", both),
        ("t_only_path_C", t),
        ("neither", n - h - t),
        ("legacy_tumor_exclusion", h),
        ("legacy_systemic_exclusion", h + t),
        ("triage_deleted", 0),
    ]:
        rows.append(dict(trigger=tag, events=count, n=n, rate=count / n))
    pd.DataFrame(rows).to_csv(out / "triage_loso.csv", index=False)


if __name__ == "__main__":
    main()
