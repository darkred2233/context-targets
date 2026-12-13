"""Exploratory equal-budget review, reusing the frozen R1 training folds."""

import warnings
from importlib import import_module

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold

h3 = import_module("18c_router_h3_decomposition")
OUT = ROOT / "results/tables/p0_p1"
BASES = ["target", "sd", "peak", "gap"]
SEED = 20261212


def signed_rank(d, two_sided=True):
    """Exact sign enumeration, with midranks. Pack subset-sum counts in base 2**width."""
    d = np.round(np.asarray(d, dtype=float), 12)
    if not np.isfinite(d).all():
        raise ValueError("Unpaired values")
    d = d[d != 0]
    if len(d) == 0:
        return 1.0
    ranks = (2 * rankdata(abs(d))).astype(int)
    obs, total = int(ranks[d > 0].sum()), int(ranks.sum())
    limit = min(total - obs, obs) if two_sided else total - obs
    width = len(d) + 1
    mask = (1 << (width * (limit + 1))) - 1
    poly = 1
    for r in ranks:
        poly = (poly + (poly << (int(r) * width))) & mask
    mass = poly % ((1 << width) - 1)
    return min(1.0, (2 if two_sided else 1) * mass / 2 ** len(d))


def paired_stats(values):
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if not len(v):
        return dict(n=0)
    lo, hi = np.quantile(
        np.random.default_rng(SEED).choice(v, (10000, len(v))).mean(axis=1),
        [0.025, 0.975],
    )
    return dict(
        n=len(v),
        delta=v.mean(),
        lo=lo,
        hi=hi,
        p=signed_rank(v),
        wins=(v > 1e-12).sum(),
        losses=(v < -1e-12).sum(),
        loo_min=(v.sum() - v.max()) / (len(v) - 1) if len(v) > 1 else np.nan,
        loo_max=(v.sum() - v.min()) / (len(v) - 1) if len(v) > 1 else np.nan,
    )


def holm(p):
    p = np.asarray(p)
    order = p.argsort()
    return np.minimum(1, np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))[
        order.argsort()
    ]


def select(pool):
    chosen = {"R1": pool.alarm.to_numpy(dtype=bool)}
    k = int(chosen["R1"].sum())
    for name in BASES:
        order = np.lexsort((pool.gene.to_numpy(), -pool[name].to_numpy()))
        chosen[name] = np.zeros(len(pool), dtype=bool)
        chosen[name][order[:k]] = True
    return chosen


def reconstruct():
    d1 = h3.d1
    mat, arms, med = d1.build_arm_matrix()
    genes = med[med > -0.6].index.intersection(mat.index)
    eligible = mat.index.get_indexer(genes)
    axis = genes.isin(d1.MHC_IFN) | genes.isin(pd.read_csv(d1.GPI).gene)
    records = pd.read_csv(ROOT / "results/tables/december_audit/m2_training.csv")
    tables = []
    for rec in records.itertuples(index=False):
        train = arms[arms.context.isin(POOL) & arms.study.ne(rec.study)]
        if rec.fold == "strict":
            train = train[train.model.ne(rec.model)]
        if set(train.key) != set(rec.train_ids.split("|")) or rec.arm in set(train.key):
            raise ValueError(rec.arm)
        f = Fold(train, mat.to_numpy().T, eligible, rec.context)
        tier, _, pred, _, comparable = f.fit(f.full, score=True, resolve=True)
        pred["RRA"] = legacy.kolde_rra_score(mat[train.key]).to_numpy()[eligible]
        glob, target = pred[h3.r1.GLOB], pred["Context_Matched"]
        mask = (
            comparable & np.all(np.isfinite(list(pred.values())), axis=0) & (glob <= -2)
        )
        z = np.stack(
            [f.context(c, f.context_mask[c])[0][eligible[mask]] for c in f.contexts]
        )
        x = pd.DataFrame(
            {
                **{k: getattr(rec, k) for k in h3.META},
                "gene": genes[mask],
                "axis": axis[mask],
                "tier": np.array(h3.r1.TIERS)[tier[mask]],
                "alarm": tier[mask] >= 2,
                "glob": glob[mask],
                "target": target[mask],
                "sd": np.nanstd(z, axis=0),
                "peak": np.nanmax(z, axis=0),
                "min_z": np.nanmin(z, axis=0),
                "gap": abs(target[mask] - glob[mask]),
            }
        )
        x["y"] = mat[rec.arm].to_numpy()[eligible[mask]]
        tables.append(x)
        f.clear()
    result = pd.concat(tables, ignore_index=True)
    obs = result.dropna(subset=["y"]).assign(is_backfire=lambda x: x.y >= 2)
    h3.verify_frozen(records[h3.META], obs)
    old = pd.read_csv(h3.r1.OUT / "r1_h3_gene_level.csv")
    keys = ["fold", "arm", "gene"]
    cols = keys + ["tier", "glob", "target", "y"]
    pd.testing.assert_frame_equal(
        *[df[cols].sort_values(keys).reset_index(drop=True) for df in [obs, old]],
        check_dtype=False,
        atol=1e-7,
        rtol=1e-7,
    )
    return result


def score_arm(x, scope):
    chosen = select(x[["gene", "alarm", *BASES]])
    alarm = chosen["R1"]
    k = int(alarm.sum())
    if not len(x):
        return []
    obs = x.y.notna().to_numpy()
    bad, hit = x.y.ge(2).to_numpy(), x.y.le(-2).to_numpy()
    rows = []
    chosen["random_mean"] = np.full(len(x), k / len(x))
    for name, pick in chosen.items():
        measured = pick @ obs.astype(int)
        b, h = pick @ bad.astype(int), pick @ hit.astype(int)
        w = alarm.astype(float) - pick
        rows.append(
            dict(
                scope=scope,
                arm=x.arm.iloc[0],
                study=x.study.iloc[0],
                context=x.context.iloc[0],
                method=name,
                pool=len(x),
                available=obs.sum(),
                total_bad=bad.sum(),
                total_hit=hit.sum(),
                k=k,
                measured=measured,
                overlap=pick @ alarm.astype(int),
                bad=b,
                hit=h,
                bad_slot=b / k if k else np.nan,
                hit_slot=h / k if k else np.nan,
                missing_slot=(k - measured) / k if k else np.nan,
                bad_observed=b / measured if measured else np.nan,
                hit_observed=h / measured if measured else np.nan,
                net_slot=(b - h) / k if k else np.nan,
                worst=(w @ bad + np.minimum(w[~obs], 0).sum()) / k if k else np.nan,
                best=(w @ bad + np.maximum(w[~obs], 0).sum()) / k if k else np.nan,
            )
        )
    return rows


def peak_audit(x):
    # Post hoc diagnostic, threshold fixed to the original positive R1 cutoff.
    one_sided = x.peak.ge(2.5)
    if not (x.alarm == (one_sided & x.min_z.le(-2.5))).all():
        raise ValueError("R1 mismatch")
    check = x.assign(
        peak_only=one_sided,
        discordant=one_sided != x.alarm,
        measured=x.y.notna(),
        alarm_measured=x.alarm & x.y.notna(),
    )
    check.groupby(["fold", "study", "arm"]).agg(
        n=("gene", "size"),
        measured=("measured", "sum"),
        alarm=("alarm", "sum"),
        alarm_measured=("alarm_measured", "sum"),
        peak=("peak_only", "sum"),
        discordant=("discordant", "sum"),
    ).to_csv(OUT / "p1_peak_check.csv")
    # Independently replayable budget comparisons without rebuilding the large matrix.
    x.sort_values(["fold", "arm", "gene"]).to_csv(
        OUT / "p1_replay.csv.gz",
        index=False,
        compression={"method": "gzip", "mtime": 0},
    )


def evaluate(all_rows):
    strict = all_rows[all_rows.fold.eq("strict")]
    peak_audit(all_rows)
    views = {
        "strict": strict,
        "no_axes": strict[~strict.axis],
        "study_only": all_rows[all_rows.fold.eq("study_only")],
        "observed_replay": strict.dropna(subset=["y"]),
    }
    arm = pd.DataFrame(
        [
            row
            for scope, x in views.items()
            for _, g in x.groupby("arm")
            for row in score_arm(g, scope)
        ]
    )
    if not arm.groupby(["scope", "arm"]).k.nunique().eq(1).all():
        raise ValueError("Unequal budgets")
    totals = [
        "pool",
        "available",
        "total_bad",
        "total_hit",
        "k",
        "measured",
        "overlap",
        "bad",
        "hit",
    ]
    metrics = [
        "bad_slot",
        "hit_slot",
        "missing_slot",
        "bad_observed",
        "hit_observed",
        "net_slot",
    ]
    by_study = arm.groupby(["scope", "method", "study"])[
        metrics + ["worst", "best"]
    ].mean()
    summary = (
        arm.groupby(["scope", "method"])[totals]
        .sum()
        .join(by_study.groupby(level=[0, 1]).mean())
    )
    arm.to_csv(OUT / "p1_arms.csv", index=False)
    by_study.to_csv(OUT / "p1_studies.csv")
    summary.to_csv(OUT / "p1_summary.csv")
    diffs = []
    for scope, x in arm.groupby("scope"):
        for metric in metrics:
            rates = x.pivot(index=["study", "arm"], columns="method", values=metric)
            for base in BASES:
                delta = (rates.R1 - rates[base]).groupby("study").mean()
                diffs.append(
                    dict(scope=scope, metric=metric, base=base, **paired_stats(delta))
                )
    contrasts = pd.DataFrame(diffs)
    primary = contrasts.scope.eq("strict") & contrasts.metric.eq("bad_slot")
    contrasts.loc[primary, "holm"] = holm(contrasts.loc[primary, "p"])
    contrasts.to_csv(OUT / "p1_contrasts.csv", index=False)
    print(summary.loc["strict"].T.round(5))
    print(contrasts[primary].to_string(index=False))
    grouped = []
    for scope in ["strict", "no_axes"]:
        x = views[scope].dropna(subset=["y"])
        data = x.assign(bad=x.y.ge(2), hit=x.y.le(-2))
        for flag, g in data.groupby("alarm"):
            genes = (
                g.groupby(["gene", "study"])[["bad", "hit"]]
                .mean()
                .groupby("gene")
                .mean()
            )
            grouped.append(
                dict(
                    scope=scope,
                    alarm=flag,
                    genes=len(genes),
                    bad=genes.bad.mean(),
                    hit=genes.hit.mean(),
                    both_statuses=genes.index.isin(
                        data.loc[data.alarm.ne(flag), "gene"]
                    ).sum(),
                )
            )
    pd.DataFrame(grouped).to_csv(OUT / "p1_gene_weighted.csv", index=False)
    return summary


if __name__ == "__main__":
    warnings.filterwarnings("ignore", message="Mean of empty slice")
    OUT.mkdir(exist_ok=True, parents=True)
    with threadpool_limits(limits=1):
        evaluate(reconstruct())
