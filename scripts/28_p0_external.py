"""External R1 replication. Blind verification and code sealing precede --evaluate."""

import argparse
import json
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd

audit = import_module("27_p0_blind_audit")
bench = import_module("25_r1_equal_budget")
ROOT, OUT = audit.ROOT, audit.OUT
LOCK = OUT / "p0_evaluation_seal.json"
BLIND = OUT / "p0_blind_coverage.csv"
GPI = ROOT / "results/tables/december_audit/m1_gpi.csv"
PRIMARY = {"39592459", "37732732", "38355622", "40929270", "38091953"}


def gate():
    audit.verify()
    coverage = pd.read_csv(BLIND, dtype={"pmid": str})
    fields = ["pmid", "arm", "context", "status"]
    pd.testing.assert_frame_equal(audit.table()[fields], coverage[fields])
    valid = (
        coverage.status.eq("primary")
        & coverage.mapped.ge(1000)
        & coverage.alarm.gt(0)
        & coverage.other.gt(0)
    )
    if not coverage.both.equals(valid) or coverage.arm.duplicated().any():
        raise ValueError("Invalid coverage")
    primary = coverage[valid]
    if set(primary.pmid) != PRIMARY or len(primary) < 6:
        raise ValueError("Not enough independent sources or arms")
    return coverage


def design(eligible, n=50000):
    rng = np.random.default_rng(bench.SEED)
    planned = []
    # With five studies, exact one-sided p<0.05 requires five strictly positive differences.
    if eligible.pmid.nunique() != 5:
        raise ValueError("Design code assumes five sources")
    for tag, a, b, tau in [
        ("null", 0.0431, 0.0431, None),
        ("history", 0.1788, 0.0431, None),
        ("attenuated", 0.111, 0.0431, None),
        ("heterogeneous", 0.1788, 0.0431, 9),
    ]:
        win = np.ones(n, dtype=bool)
        for _, group in eligible.groupby("pmid"):

            def rates(mean, counts):
                p = (
                    mean
                    if tau is None
                    else rng.beta(tau * mean, tau * (1 - mean), size=(n, 1))
                )
                return (rng.binomial(counts, p, size=(n, len(group))) / counts).mean(
                    axis=1
                )

            diff = rates(a, group.alarm.to_numpy()) - rates(b, group.other.to_numpy())
            win &= diff > 1e-12
        prob = win.mean()
        planned.append(
            dict(
                scenario=tag,
                p_alarm=a,
                p_other=b,
                studies=5,
                arms=len(eligible),
                replicates=n,
                rejection=prob,
                mcse=np.sqrt(prob * (1 - prob) / n),
            )
        )
    return pd.DataFrame(planned)


def seal():
    coverage = gate()
    if LOCK.exists():
        audit.verify(LOCK)
    else:
        path = OUT / "p0_design_power.csv"
        design(coverage[coverage.both]).to_csv(path, index=False)
        files = [
            audit.SEAL,
            BLIND,
            path,
            Path(__file__).resolve(),
            Path(bench.__file__).resolve(),
            ROOT / "scripts/26_p0_power.py",
            ROOT / "scripts/17_diag_d1_variance_decomposition.py",
            GPI,
            ROOT / "docs/P0_P1_分析方案.md",
            ROOT / "docs/P0_外部清洗规则.md",
            ROOT / "docs/P0_外部来源扩查.md",
            ROOT / "docs/P0_体内与待补证复核.md",
            ROOT / "docs/P0_公共存档补查.md",
        ]
        with LOCK.open("x", encoding="utf-8") as out:
            json.dump(audit.hashes(files), out, indent=2, ensure_ascii=False)
    print(audit.digest(LOCK))


def mb49():
    keys = sorted(audit.mb_labels())

    def counts(tag):
        f = audit.DATA / audit.FILES[tag]
        x = pd.read_csv(f, header=None, names=["key", "n"])
        y = x.groupby("key").n.sum().loc[keys]
        if not np.isfinite(y).all() or y.min() < 0 or y.sum() <= 0:
            raise ValueError("Malformed MB49 table")
        return 1e6 * y / y.sum() + 0.5

    ratio = np.log2(counts("PD1") / counts("PBS"))
    return ratio.groupby(ratio.index.str.split("_").str[1]).median()


def read_effect(rec, books, orth):
    mouse, human = orth
    if rec.source == "PBS":
        values = mb49()
    else:
        if rec.source not in books:
            books[rec.source] = audit.workbook(rec.source)
        book = books[rec.source]
        sheet = (
            book.worksheets[rec.sheet]
            if isinstance(rec.sheet, int)
            else book[rec.sheet]
        )
        sheet.reset_dimensions()
        it = sheet.iter_rows(min_row=rec.header, values_only=True)
        header = list(next(it))
        cols = ["Treatment", "Control"] if rec.source == "H929" else [rec.score]
        idx = [header.index(k) for k in [rec.gene, *cols]]
        rows = [[row[i] if i < len(row) else None for i in idx] for row in it]
        x = pd.DataFrame(rows, columns=["symbol", *cols])
        x = x[x.symbol.map(lambda v: isinstance(v, str))].copy()
        x.index = x.symbol.str.strip()
        x = x.loc[~x.index.duplicated(keep=False), cols].apply(
            pd.to_numeric, errors="coerce"
        )
        values = x.Treatment - x.Control if rec.source == "H929" else x[rec.score]
    if rec.source in ("PBS", "CT2A"):
        values = values[values.index.isin(mouse)].rename(index=mouse)
    v = values[values.index.isin(human)]
    if v.index.has_duplicates:
        raise ValueError("Duplicate labels")
    return v.sort_index()


def normalize(values):
    x = values[np.isfinite(values)]
    med = x.median()
    mad = (x - med).abs().median()
    if len(x) < 1000 or not (x.min() < 0 < x.max()) or not mad > 0:
        return pd.Series(dtype=float)
    return (x - med) / (1.4826 * mad)


def arm_summary(x, meta):
    a = x[x.alarm]
    b = x[~x.alarm]
    return dict(
        **meta,
        alarm=len(a),
        other=len(b),
        alarm_bad=a.y.ge(2).sum(),
        other_bad=b.y.ge(2).sum(),
        alarm_hit=a.y.le(-2).sum(),
        other_hit=b.y.le(-2).sum(),
        alarm_rate=a.y.ge(2).mean(),
        other_rate=b.y.ge(2).mean(),
        delta=a.y.ge(2).mean() - b.y.ge(2).mean(),
    )


def report_groups(arms):
    studies = []
    summaries = []
    for scope, arm in arms.groupby("scope"):
        pair = arm.dropna(subset=["delta"])
        x = pair.groupby("pmid")[["alarm_rate", "other_rate", "delta"]].mean()
        x["scope"] = scope
        x["arms"] = pair.groupby("pmid").size()
        studies.append(x.reset_index())
        v = x.delta.to_numpy()
        stats = bench.paired_stats(v)
        primary = scope == "primary"
        enough = len(v) >= 5 and len(pair) >= 6
        p = bench.signed_rank(v, False) if primary and enough else np.nan
        summaries.append(
            dict(
                scope=scope,
                arms=len(pair),
                studies=len(v),
                nonzero=np.count_nonzero(np.round(v, 12)),
                alarm_rate=x.alarm_rate.mean(),
                other_rate=x.other_rate.mean(),
                delta=x.delta.mean(),
                lo=stats.get("lo"),
                hi=stats.get("hi"),
                p_one_sided=p,
                status=(
                    "not_estimable"
                    if not len(v) or (primary and not enough)
                    else "descriptive"
                    if not primary
                    else "supported"
                    if len(v) >= 5 and len(pair) >= 6 and p < 0.05 and v.mean() > 0
                    else "not_supported"
                ),
            )
        )
    return pd.concat(studies, ignore_index=True), pd.DataFrame(summaries)


def evaluate(sha):
    if audit.digest(LOCK) != sha:
        raise ValueError("Wrong evaluation seal")
    audit.verify(LOCK)
    coverage = gate().set_index("arm")
    scores = audit.deployment()
    orth = audit.orthology()
    axis = set(bench.h3.d1.MHC_IFN) | set(pd.read_csv(GPI).gene)
    summaries, budgets, qc = [], [], []
    books = {}
    for r in audit.table().itertuples():
        if r.status not in ["primary", "same_model"]:
            continue
        raw = read_effect(r, books, orth)
        planned = coverage.loc[r.arm]
        labels = scores.index.intersection(raw.index)
        if (
            len(raw) != planned.mapped
            or len(labels) != planned.alarm + planned.other
            or scores.loc[labels].alarm.sum() != planned.alarm
        ):
            raise ValueError("Blind coverage mismatch: " + r.arm)
        y = normalize(raw)
        x = scores.loc[labels].copy()
        x["y"] = y.reindex(labels)
        obs = x.dropna(subset=["y"])
        info = dict(pmid=r.pmid, arm=r.arm, context=r.context)
        qc.append(
            dict(
                **info,
                status=r.status,
                mapped=len(raw),
                finite=int(np.isfinite(raw).sum()),
                scaled=len(y),
                bad=int(y.ge(2).sum()),
                hit=int(y.le(-2).sum()),
                planned=len(labels),
                measured=len(obs),
            )
        )
        if r.status == "same_model":
            summaries.append(arm_summary(obs, dict(scope="same_model", **info)))
            continue
        scopes = {
            "primary": obs,
            "no_axes": obs[~obs.index.isin(axis)],
            "novel": obs[~obs.seen_h3],
        }
        scopes["context_" + r.context] = obs
        if r.context in audit.APPLICABLE:
            scopes["matched"] = obs
        if r.arm != "HCT116":
            scopes["no_HCT116"] = obs
        for tag, g in scopes.items():
            summaries.append(arm_summary(g, dict(scope=tag, **info)))
        if y.empty:
            continue
        x["target"] = x[r.context] if r.context in audit.APPLICABLE else np.nan
        x["gap"] = abs(x.target - x.Global_Immune_Avg)
        for tag, fields in [("all", ["peak", "sd"]), ("matched", bench.BASES)]:
            if tag == "matched" and r.context not in audit.APPLICABLE:
                continue
            s = (
                x.dropna(subset=fields)
                .reset_index()
                .assign(study=r.pmid, arm=r.arm, context=r.context)
            )
            for row in bench.score_arm(s, tag):
                if row["method"] in ["R1", "random_mean", *fields]:
                    budgets.append(row)
    for wb in books.values():
        wb.close()
    arms = pd.DataFrame(summaries)
    studies, result = report_groups(arms)
    budget = pd.DataFrame(budgets)
    rates = budget.groupby(["scope", "method", "study"])[
        ["bad_slot", "hit_slot", "net_slot"]
    ].mean()
    ratio = rates.groupby(level=[0, 1]).mean()
    counts = budget.groupby(["scope", "method"])[
        ["k", "measured", "overlap", "bad", "hit"]
    ].sum()
    for name, df in dict(
        qc=pd.DataFrame(qc),
        arms=arms,
        studies=studies,
        results=result,
        budget_arms=budget,
        budget=counts.join(ratio).reset_index(),
    ).items():
        df.to_csv(OUT / f"p0_external_{name}.csv", index=False)
    print(result.to_string(index=False))
    print(counts.join(ratio))
    print("Evaluation seal", sha)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--seal", action="store_true")
    g.add_argument("--evaluate", metavar="SHA256")
    args = p.parse_args()
    if args.seal:
        seal()
    else:
        evaluate(args.evaluate)
