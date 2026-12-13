"""Positive-evidence replay, T1 hard gate and non-deleting triage audit."""

from importlib import import_module
import numpy as np
import pandas as pd
from scipy.stats import binomtest

r = import_module("30_r4_discover")
bench = import_module("25_r1_equal_budget")
out = r.OUT


def evaluate_gate(e):
    t = pd.read_csv(r.T1)
    t["evaluable"] = t.measured_contexts.ge(2)
    t["max_alert"] = t.tumor_max_z.ge(2.5)
    t["T1_hard"] = (
        t.r1_tier.isin(["A1", "A2"])
        & (t.n_resistant_studies.ge(2) | t.direct_pair)
        & t.median_context_z.gt(-1)
    )
    t["fire"] = t.tcell_gate.eq("Tcell_FriendlyFire")
    x = e[e.group.eq("Pos-Clinical")].merge(
        t[["gene", "evaluable", "max_alert", "T1_hard", "fire"]], on="gene", how="left"
    )
    x.to_csv(out / "clinical_flags.csv", index=False)
    rows = []
    for tag, g in dict(
        all=x,
        independent=x[x.independent == "True"],
        legacy=x[x.origin == "R3"],
        added=x[x.origin == "new"],
        aligned=x[x.aligned],
        **dict(list(x.groupby("compartment"))),
    ).items():
        a = g[g.evaluable.eq(True)].drop_duplicates("gene")
        n = len(a)
        for key in ["T1_hard", "max_alert", "fire"]:
            k = int(a[key].sum())
            ci = binomtest(k, n).proportion_ci() if n else [np.nan] * 2
            rows.append(
                dict(
                    scope=tag,
                    flag=key,
                    unique=g.gene.nunique(),
                    n=n,
                    k=k,
                    rate=k / n if n else None,
                    lo=ci[0],
                    hi=ci[1],
                    under_5=ci[1] < 0.05,
                )
            )
    df = pd.DataFrame(rows)
    df.to_csv(out / "clinical_ci.csv", index=False)
    print(df.head(15).to_string(index=False))


def metric(order, w, case, risk, k=100):
    # Explicitly keep repeated genes at their consecutive bootstrap positions.
    seq = np.repeat(order, w[order])
    labels = case[seq]
    ranks = np.flatnonzero(labels) + 1
    ap = np.mean(np.arange(1, len(ranks) + 1) / ranks) if len(ranks) else np.nan
    pos = labels[:k].mean()
    bad = risk[seq[:k]].mean()
    return np.array([ap, pos, bad, pos - bad])


def contrast(name, orders, case, risk):
    rng = np.random.default_rng(20261212)
    ids = np.flatnonzero(case)
    neg = np.flatnonzero(~case)
    if not len(ids):
        return []

    def one(w):
        a, b, c = [
            metric(orders[tag], w, case, risk) for tag in ["R4", "Global", "RRA"]
        ]
        return np.array(
            [[a[0] - 0.8 * v[0], a[0] - v[0], v[2] - a[2], a[3] - v[3]] for v in [b, c]]
        )

    observed = one(np.ones(len(case), int))
    draws = []
    for _ in range(2000):
        w = np.bincount(
            np.r_[rng.choice(ids, len(ids)), rng.choice(neg, len(neg))],
            minlength=len(case),
        )
        draws.append(one(w))
    draws = np.stack(draws)
    rows = []
    for i, b in enumerate(["Global", "RRA"]):
        for j, m in enumerate(
            ["AP_minus_80pct", "AP_delta", "risk_reduction", "net_gain"]
        ):
            val = observed[i, j]
            y = draws[:, i, j]
            lo, hi = np.quantile(y, [0.025, 0.975])
            p = (
                (1 + np.sum(y - val >= val - 1e-12)) / (1 + len(y))
                if np.ptp(y) > 1e-12
                else 1.0
            )
            rows.append(
                dict(
                    scope=name, base=b, metric=m, difference=val, lo=lo, hi=hi, p_one=p
                )
            )
    tests = [a for a in rows if a["metric"] in ("risk_reduction", "net_gain")]
    for row, p in zip(tests, bench.holm([t["p_one"] for t in tests])):
        row["holm"] = p
    return rows


def main():
    r.verify()
    f = out / "clinical_evidence_corrected.csv"
    assert (
        r.sha(f) == "f355de317f8651e8c81d183989f8a6ff0260343cc3805a3487411f0127f29fb9"
    )
    e = pd.read_csv(f)
    e["aligned"] = e.compartment.str.startswith("Tumor") & ~e.direction.isin(
        [
            "Agonism",
            "Depletion",
            "Antibody-drug conjugate",
            "Mutant inhibition",
            "Dual genetic loss",
            "Blockade and depletion",
        ]
    )
    evaluate_gate(e)
    old = pd.read_csv(r.ROOT / "data_raw/reference/io_target_benchmark_v1.csv")
    bad = set(old[old.benchmark_group.eq("Neg-Risk")].gene)
    independent = e[e.aligned & e.independent.eq("True")]
    fresh = independent[
        (independent.origin == "new")
        & ~independent.prior_r3
        & independent.temporal.eq("2024plus")
        & ~independent.gene.isin(r.NAMED)
    ]
    early = set(e.loc[e.temporal.isin(["pre2023", "buffer2023"]), "gene"])
    fresh = fresh[~fresh.gene.isin(early)]
    strict = fresh[fresh.no_prior_signal.eq(True)]
    groups = {
        "independent": independent,
        "pre2023": independent[independent.temporal.eq("pre2023")],
        "buffer2023": independent[independent.temporal.eq("buffer2023")],
        "all_late": independent[independent.temporal.eq("2024plus")],
        "new_late": fresh,
        "strict_late": strict,
        "all_clinical_aligned": e[e.aligned & e.group.eq("Pos-Clinical")],
        "myeloid_or_ligand": e[
            e.compartment.isin(
                ["Myeloid cell", "Extracellular ligand", "Myeloid and immune cells"]
            )
        ],
    }
    records = []
    contrasts = []
    ledgers = []
    for version in ["historical", "discover"]:
        base = pd.read_csv(out / (version + ".csv"), index_col="gene")
        ledgers.append(
            e.merge(
                base[["R4", "Global", "RRA", "eligible"]],
                left_on="gene",
                right_index=True,
                how="left",
            ).assign(version=version)
        )
        for tag, group in groups.items():
            # Clean challenge additionally removes previously seen positives from ranking background.
            frame = base
            if tag in ("strict_late", "new_late"):
                exclude = (
                    set(old[old.benchmark_group.str.startswith("Pos")].gene)
                    | set(r.NAMED)
                    | early
                )
                frame = base[~base.index.isin(exclude)]
            for policy, x in [("all", frame), ("common", frame[frame.eligible])]:
                scope = f"{version}/{tag}/{policy}"
                case = x.index.isin(group.gene)
                risk = x.index.isin(bad)
                composite = risk | x.t_harm.to_numpy()
                orders = {
                    m: np.argsort(x[m].to_numpy())
                    for m in ["R4", "Global", "RRA", "Core", "Tail", "T2"]
                    if m in x
                }
                w = np.ones(len(case), int)
                for method, idx in orders.items():
                    for k in [50, 100]:
                        ap, h, b, u = metric(idx, w, case, risk, k)
                        cp = composite[idx[:k]].mean()
                        records.append(
                            dict(
                                scope=scope,
                                method=method,
                                k=k,
                                pool=len(x),
                                reference=group.gene.nunique(),
                                n_pos=case.sum(),
                                ap=ap,
                                hits=int(round(h * k)),
                                external_risk=b,
                                net=u if case.any() else np.nan,
                                composite_risk=cp,
                                composite_net=h - cp if case.any() else np.nan,
                            )
                        )
                if (
                    tag in ["independent", "strict_late", "new_late"]
                    and policy == "all"
                ):
                    contrasts.extend(contrast(scope, orders, case, risk))
    pd.concat(ledgers).to_csv(out / "benchmark_coverage.csv", index=False)
    pd.DataFrame(records).to_csv(out / "positive_metrics.csv", index=False)
    pd.DataFrame(contrasts).to_csv(out / "positive_tests.csv", index=False)


if __name__ == "__main__":
    main()
