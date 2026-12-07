"""Q1. Bidirectional transfer conditional on D2 design support (protocol 9f2783f)."""
import itertools
from functools import lru_cache
from importlib import import_module

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

D1 = import_module("17_diag_d1_variance_decomposition")
OUT = D1.OUT


def main():
    mat, arms, med = D1.build_arm_matrix()
    mat = mat.loc[med[med > -0.6].index.intersection(mat.index)]
    design = pd.read_csv(OUT / "d2_pairs_core.csv")
    contexts = {c: list(rows.itertuples()) for c, rows in arms.groupby("context")}

    @lru_cache(None)
    def metrics(source, target):
        x, y = mat[source].to_numpy(), mat[target].to_numpy()
        common = np.flatnonzero(np.isfinite(x) & np.isfinite(y))
        ids = common[np.argsort(x[common], kind="stable")[:100]]
        return dict(n_shared=len(common), n_selected=len(ids), hits=int((y[ids] <= -2).sum()),
                    flips=int((y[ids] >= 2).sum()), retention=np.mean(y[ids] <= -2),
                    flip=np.mean(y[ids] >= 2), rho=spearmanr(x[common], y[common]).statistic)

    rows, pair_rows = [], []
    for edge in design.itertuples():
        category = edge.identifiability_class.split("_")[0]
        for source, target in ((edge.ctx_a, edge.ctx_b), (edge.ctx_b, edge.ctx_a)):
            a, b = contexts[source], contexts[target]
            within = list(itertools.permutations(a, 2))
            base, cross, baseline_type = [], [], "unavailable"
            if category == "I":
                cross = [(x, y) for x in a for y in b if x.block == y.block]
                paired_studies = {x.study for x, _ in cross}
                candidates = [
                    ("paired_study_other_model", [(x, y) for x, y in within if x.study == y.study
                                                   and x.study in paired_studies]),
                    ("other_within_study", [(x, y) for x, y in within if x.study == y.study]),
                    ("cross_study", [(x, y) for x, y in within if x.study != y.study])]
                for name, available in candidates:
                    if available:
                        baseline_type, base = name, available
                        break
            elif category in ("III", "IV"):
                cross = [(x, y) for x in a for y in b if x.study != y.study]
                base = [(x, y) for x, y in within if x.study != y.study]
                if base:
                    baseline_type = "cross_study"
            row = dict(ctx_from=source, ctx_to=target, design_class=category,
                       baseline_type=baseline_type, n_source_studies=len({x.study for x, _ in cross}),
                       n_target_studies=len({y.study for _, y in cross}))
            for kind, pairs in (("cross", cross), ("baseline", base)):
                values = []
                for x, y in pairs:
                    record = metrics(x.key, y.key)
                    values.append(record)
                    pair_rows.append(dict(ctx_from=source, ctx_to=target, design_class=category,
                                          kind=kind, source_arm=x.key, target_arm=y.key, **record))
                prefix = "" if kind == "cross" else "baseline_"
                row[prefix + "n_pairs"] = len(values)
                for metric in ["retention", "flip", "rho"]:
                    row[prefix + metric] = np.mean([v[metric] for v in values]) if values else np.nan
            base_ret = row["baseline_retention"]
            row["retention_ratio"] = row["retention"] / base_ret if base_ret > 0 else np.nan
            rows.append(row)
    result = pd.DataFrame(rows).sort_values(["design_class", "ctx_from", "ctx_to"])
    result.to_csv(OUT / "q1_transfer.csv", index=False)
    pd.DataFrame(pair_rows).to_csv(OUT / "q1_arm_pairs.csv", index=False)
    plot(result)


def plot(result):
    fig, ax = plt.subplots(figsize=(6.8, 5.3), layout="constrained")
    for category, label, marker, color in [("IV", "Cross-study (IV)", "x", "#9a6359"),
                                           ("I", "Direct pairs (I)", "o", "#167071")]:
        rows = result[result.design_class.eq(category)].dropna(subset=["baseline_retention", "retention"])
        ax.scatter(100 * rows.baseline_retention, 100 * rows.retention, marker=marker, s=50,
                   alpha=.85, color=color, label=f"{label} · {len(rows)} directions")
    maximum = np.ceil(result[["baseline_retention", "retention"]].max().max()*10)*10
    ax.plot([0, maximum], [0, maximum], color="#777", lw=1, ls="--")
    ax.set(xlim=(-1, maximum+1), ylim=(-1, maximum+1), aspect="equal",
           xlabel="Within-context retention (%)", ylabel="Cross-context retention (%)",
           title="F   Transfer of the source arm's top 100")
    ax.legend(frameon=False, fontsize=8)
    for extension in ("png", "pdf"):
        fig.savefig(D1.FIG / f"q1_transfer.{extension}", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    main()
