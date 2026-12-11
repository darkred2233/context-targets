"""Evaluate the frozen R3 T1 protocol and audit external target coverage."""

import argparse
import hashlib
import operator
import subprocess
import warnings
from importlib import import_module
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold

matplotlib.use("Agg")
import matplotlib.pyplot as plt

d1 = import_module("17_diag_d1_variance_decomposition")
r1_inference = import_module("18b_router_results")

OUT = ROOT / "results/tables/r3_translational"
FIG = ROOT / "results/figures/r3_translational"
BENCHMARK = "data_raw/reference/io_target_benchmark_v1.csv"
PROTOCOL = "docs/R3_预注册.md"
FINGERPRINTS = "docs/R3_T1_输入指纹.txt"
TRAINING = ROOT / "results/tables/december_audit/m2_training.csv"
TCELL = ROOT / "results/tables/module1/m1_context_scorecard_master.csv"

SAFE, CHECK, HARD, UNASSESSED = "Safe", "Context-Check", "Hard-Stop", "Unassessed"
GLOBAL, RRA = "Global_Immune_Avg", "Standard_Kolde_RRA"
THRESHOLDS = (1.5, 2.0, 2.5, 3.0, 3.5, 4.0)
MEDIANS = (-2.0, -1.5, -1.0, -0.5, 0.0)
BUDGETS = (0.001, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0)
MAIN_Z, MAIN_MEDIAN = 2.5, -1.0
R1_EXAMPLES = ("RBCK1", "RIPK1", "GFPT1", "RFK", "VDAC2")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, encoding="utf-8").strip()


def verify_freeze(revision):
    commit = git("rev-parse", "--verify", f"{revision}^{{commit}}")
    script = Path(__file__).resolve().relative_to(ROOT).as_posix()
    for path in (PROTOCOL, script, FINGERPRINTS, BENCHMARK):
        if git("rev-parse", f"{commit}:{path}") != git("hash-object", "--path", path, path):
            raise ValueError(f"Working copy differs from the frozen commit: {path}")
    for line in (ROOT / FINGERPRINTS).read_text(encoding="utf-8").splitlines():
        expected, path = line.split("  ", maxsplit=1)
        if len(expected) == 40:
            actual = git("hash-object", "--path", path, path)
        else:
            with (ROOT / path).open("rb") as stream:
                actual = hashlib.file_digest(stream, "sha256").hexdigest()
        if expected != actual:
            raise ValueError(f"Frozen input hash mismatch: {path}")
    return commit


def tcell_evidence(genes):
    cols = ["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"]
    data = pd.read_csv(TCELL, usecols=["gene", *cols]).set_index("gene").reindex(genes)
    data["tcell_measured"] = data[cols].notna().any(axis=1)
    data["tcell_friendly_fire"] = data[cols[0]].le(-2.5) | data[cols[1]].le(-1.8)
    return data


def env_scores(fold):
    return np.stack([
        fold.context(context, fold.context_mask[context])[0][fold.eligible]
        for context in fold.contexts
    ])


def directional_evidence(fold, train, values, env, z):
    context_indices = {context: i for i, context in enumerate(fold.contexts)}
    low, high = env <= -z, env >= z
    by_study = np.zeros((len(fold.studies), env.shape[1]), dtype=bool)
    for (context, bit), unit in fold.units.items():
        by_study[bit.bit_length() - 1] |= high[context_indices[context]] & (unit[fold.eligible] >= z)
    direct = np.zeros(env.shape[1], dtype=bool)
    for _, block in train.groupby("block"):
        if len(block) < 2:
            continue
        indices = block.context.map(context_indices).to_numpy()
        arms = values[np.ix_(block.index, fold.eligible)]
        same_pair_low = (low[indices] & (arms <= -z)).any(axis=0)
        same_pair_high = (high[indices] & (arms >= z)).any(axis=0)
        direct |= same_pair_low & same_pair_high
    return low.any(axis=0) & high.any(axis=0), by_study.sum(axis=0), direct


def classify(conflict, n_resistant, direct, median, measured, cutoff):
    hard = conflict & ((n_resistant >= 2) | direct) & (median > cutoff)
    return np.select([hard, conflict, measured < 2], [HARD, CHECK, UNASSESSED], default=SAFE)


def pareto_point(method, excluded, pool, hit, back, **params):
    excluded = excluded & pool
    return dict(method=method, **params, n_observed=int(pool.sum()),
                n_excluded=int(excluded.sum()), n_hit=int((pool & hit).sum()),
                n_backfire=int((pool & back).sum()),
                n_hit_excluded=int((excluded & hit).sum()),
                n_backfire_excluded=int((excluded & back).sum()))


def fold_pareto(evidence, median, measured, tcell, rank_pool, pool, hit, back, glob, rra):
    rows = []

    def point(method, excluded, *, z=np.nan, median_cutoff=np.nan, budget=np.nan):
        rows.append(pareto_point(method, excluded, pool, hit, back,
                                 z=z, median_cutoff=median_cutoff, budget=budget))

    for z, (conflict, n_resistant, direct) in evidence.items():
        point("R1 alarm", conflict, z=z)
        for cutoff in MEDIANS:
            red = classify(conflict, n_resistant, direct, median, measured, cutoff) == HARD
            point("R3 tumor", red, z=z, median_cutoff=cutoff)
            point("R3 systemic", red | tcell, z=z, median_cutoff=cutoff)
    for method in ("R1 alarm", "R3 tumor", "R3 systemic", GLOBAL, RRA):
        point(method, np.zeros_like(pool), budget=0.0)
    candidates = np.flatnonzero(rank_pool)
    for method, score in ((GLOBAL, glob), (RRA, rra)):
        order = candidates[np.argsort(-score[candidates], kind="stable")]
        for budget in BUDGETS:
            excluded = np.zeros_like(pool)
            excluded[order[:int(np.ceil(budget * len(order)))]] = True
            point(method, excluded, budget=budget)
    return rows


def evaluate_fold(mat, genes, tcell, axes, training, rec):
    train = training[training.study.ne(rec.study) & training.model.ne(rec.model)]
    if set(train.key) != set(rec.train_ids.split("|")) or rec.arm not in mat:
        raise ValueError(f"Archives and arm matrix disagree for {rec.arm}")
    eligible = mat.index.get_indexer(genes)
    values = mat.to_numpy().T
    fold = Fold(train, values, eligible, rec.context)
    tier, _, pred, _, comparable = fold.fit(fold.full, score=True, resolve=True)
    rra = legacy.kolde_rra_score(mat[train.key]).to_numpy()[eligible]
    glob = pred[GLOBAL]
    rank_pool = comparable & np.all(np.isfinite([*pred.values(), rra]), axis=0)
    y = mat[rec.arm].to_numpy()[eligible]
    pool = rank_pool & np.isfinite(y)
    primary = pool & (glob <= -2)
    hit, back = y <= -2, y >= 2
    env = env_scores(fold)
    measured = np.isfinite(env).sum(axis=0)
    median = np.nanmedian(env, axis=0)
    evidence = {z: directional_evidence(fold, train, values, env, z) for z in THRESHOLDS}
    tumor = classify(*evidence[MAIN_Z], median, measured, MAIN_MEDIAN)
    systemic = np.where(tcell, HARD, tumor)
    if not np.array_equal(tier >= 2, evidence[MAIN_Z][0]):
        raise ValueError(f"R1 alarm reconstruction mismatch for {rec.arm}")

    meta = dict(study=rec.study, arm=rec.arm, context=rec.context, model=rec.model,
                n_training_arms=len(train), n_training_studies=train.study.nunique())
    counts = []
    scopes = {"Global_le_minus2": primary, "Global_le_minus2_exclude_axes": primary & ~axes,
              "All_comparable": pool}
    for scope, mask in scopes.items():
        for gate, labels in (("Systemic", systemic), ("Tumor", tumor)):
            for group in (SAFE, CHECK, HARD, UNASSESSED):
                selected = mask & (labels == group)
                n = int(selected.sum())
                counts.append(dict(**meta, scope=scope, gate=gate, group=group, n=n,
                                   n_hit=int((selected & hit).sum()),
                                   n_backfire=int((selected & back).sum()),
                                   mean_z=y[selected].mean() if n else np.nan))

    protection = []
    for gate, excluded in (("Systemic", systemic == HARD), ("Tumor", tumor == HARD),
                           ("Friendly-fire only trigger", tcell & (tumor != HARD)),
                           ("Both triggers", tcell & (tumor == HARD)),
                           ("R1 alarm", tier >= 2)):
        protection.append(dict(**meta, gate=gate, n_observed=int(pool.sum()),
                               n_hit=int((pool & hit).sum()),
                               n_hit_excluded=int((pool & hit & excluded).sum())))
    r1 = []
    for group, mask in (("alarm", tier >= 2), ("non_alarm", tier < 2)):
        evaluated = primary & mask
        r1.append(dict(arm=rec.arm, group=group, n=int(evaluated.sum()), events=int((evaluated & back).sum())))
    curve = fold_pareto(evidence, median, measured, tcell, rank_pool, pool, hit, back, glob, rra)
    fold.clear()
    examples = []
    for gene in genes.intersection(R1_EXAMPLES):
        idx = genes.get_loc(gene)
        _, n_resistant, direct = evidence[MAIN_Z]
        examples.append(dict(**meta, gene=gene, eligible=bool(rank_pool[idx]), heldout_z=y[idx],
                             tumor_gate=tumor[idx], systemic_gate=systemic[idx], tcell_friendly_fire=tcell[idx],
                             r1_alarm=tier[idx] >= 2, median_context_z=median[idx],
                             n_resistant_studies=n_resistant[idx], direct_pair=direct[idx]))
    return counts, protection, curve, r1, examples


def contrasts(counts):
    rows = []
    for (scope, gate), data in counts.groupby(["scope", "gate"], sort=False):
        indexed = data.set_index(["study", "arm", "group"])
        rates = (indexed.n_backfire / indexed.n.where(indexed.n > 0)).unstack("group")
        for reference in (SAFE, CHECK):
            matched = rates[[HARD, reference]].dropna()
            study_rates = matched.groupby(level="study").mean()
            difference = study_rates[HARD] - study_rates[reference]
            low, high = r1_inference.interval(difference) if len(difference) else (np.nan, np.nan)
            totals = (indexed.reset_index().merge(matched.reset_index()[["study", "arm"]], on=["study", "arm"])
                      .groupby("group")[["n", "n_backfire"]].sum().reindex([HARD, reference], fill_value=0))
            rows.append(dict(scope=scope, gate=gate, reference=reference, n_arms=len(matched),
                             n_studies=len(difference), hard_observed=totals.at[HARD, "n"],
                             hard_events=totals.at[HARD, "n_backfire"],
                             reference_observed=totals.at[reference, "n"],
                             reference_events=totals.at[reference, "n_backfire"],
                             hard_rate=study_rates[HARD].mean(), reference_rate=study_rates[reference].mean(),
                             rate_difference=difference.mean(), ci95_low=low, ci95_high=high,
                             p_greater=r1_inference.signed_rank(difference, "greater")))
    return pd.DataFrame(rows)


def reference_audit(mat, genes, train, tcell):
    values = mat.to_numpy().T
    eligible = mat.index.get_indexer(genes)
    fold = Fold(train, values, eligible, sorted(train.context.unique())[0])
    env = env_scores(fold)
    measured = np.isfinite(env).sum(axis=0)
    median = np.nanmedian(env, axis=0)
    conflict, n_resistant, direct = directional_evidence(fold, train, values, env, MAIN_Z)
    gate = classify(conflict, n_resistant, direct, median, measured, MAIN_MEDIAN)
    features = pd.DataFrame(dict(gene=genes, measured_contexts=measured, median_context_z=median,
                                 n_resistant_studies=n_resistant, direct_pair=direct, tumor_gate=gate))
    contexts = np.array(fold.contexts)
    for label, condition in (("sensitized_contexts", env <= -MAIN_Z),
                             ("resistant_contexts", env >= MAIN_Z)):
        features[label] = ["|".join(contexts[mask]) for mask in condition.T]
    features = features.join(tcell.reset_index(drop=True))
    features["systemic_gate"] = features.tumor_gate.mask(features.tcell_friendly_fire, HARD)
    features["tcell_edit_gate"] = np.select([features.tcell_friendly_fire, ~features.tcell_measured],
                                             [HARD, UNASSESSED], default=SAFE)
    benchmark = pd.read_csv(ROOT / BENCHMARK, dtype=str, keep_default_na=False)
    data = benchmark.merge(features, how="left", on="gene", validate="many_to_one")
    data["eligibility"] = np.select(
        [~data.gene.isin(mat.index), ~data.gene.isin(genes), data.measured_contexts.lt(2)],
        ["Absent from screen matrix", "Outside 2D nonessential pool", "Fewer than two scored contexts"],
        default="Evaluable",
    )
    for col in ("tumor_gate", "systemic_gate", "tcell_edit_gate"):
        data[col] = data[col].fillna(UNASSESSED)
    fold.clear()

    rows = []
    for group, records in data.groupby("benchmark_group"):
        independent = records.independent_of_18_studies.str.casefold().eq("true")
        for scope, subset in (("All", records), ("Independent", records[independent])):
            evaluable = subset[subset.eligibility.eq("Evaluable")].drop_duplicates("gene")
            n = len(evaluable)
            for gate_col in ("tumor_gate", "systemic_gate"):
                red = int(evaluable[gate_col].eq(HARD).sum())
                yellow = int(evaluable[gate_col].eq(CHECK).sum())
                ci = binomtest(red, n).proportion_ci() if n else None
                rows.append(dict(endpoint="External", benchmark_group=group, scope=scope,
                                 gate=gate_col, n_reference=subset.gene.nunique(), n_evaluable=n,
                                 n_excluded=red, n_context_check=yellow,
                                 exclusion_rate=red / n if n else np.nan,
                                 ci95_low=ci.low if ci else np.nan, ci95_high=ci.high if ci else np.nan))
    return data, pd.DataFrame(rows)


def draw_pareto(points):
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    for method, data in points.groupby("method", sort=False):
        xy = data[["hit_exclusion_rate", "backfire_recall"]].dropna().drop_duplicates() * 100
        xy = xy.sort_values(["hit_exclusion_rate", "backfire_recall"], ascending=[True, False])
        best = xy.backfire_recall.cummax().shift(fill_value=-1)
        front = xy[xy.backfire_recall.gt(best)]
        for ax in axes:
            ax.plot(front.hit_exclusion_rate, front.backfire_recall, "o-", ms=3, label=method)
    for ax, title in zip(axes, ("All prespecified exclusion budgets", "Low-exclusion region")):
        ax.set(title=title, xlabel="Held-out sensitization hits excluded (%)",
               ylabel="Held-out backfire events captured (%)")
        ax.grid(alpha=0.2)
    axes[1].set_xlim(-0.1, 10)
    zoom_max = points.loc[points.hit_exclusion_rate.le(0.10), "backfire_recall"].max() * 100
    axes[1].set_ylim(0, max(1, 1.07 * zoom_max))
    axes[0].legend(fontsize=8)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"t1_pareto_curve.{ext}", dpi=180)
    plt.close(fig)


def decision_table(recall, comparison):
    internal = recall.query("endpoint == 'LOSO' and gate == 'Systemic'").iloc[0]
    clinical = recall.query(
        "endpoint == 'External' and benchmark_group == 'Pos-Clinical' and gate == 'tumor_gate'"
    ).set_index("scope")
    main = comparison.query("gate == 'Systemic'").set_index(["scope", "reference"])
    ref_scope = "Global_le_minus2"
    safe = main.loc[(ref_scope, SAFE)]
    conditions = [
        ("H1a held-out hit exclusion", internal.exclusion_rate, "<=", 0.05),
        ("H1b clinical target exclusion", clinical.exclusion_rate.get("All", np.nan), "<=", 0.05),
        ("H2 Hard-Stop vs Safe, effect", safe.rate_difference, ">=", 0.15),
        ("H2 Hard-Stop vs Safe, p", safe.p_greater, "<", 0.01),
        ("H2 Hard-Stop vs Context-Check, effect", main.loc[(ref_scope, CHECK)].rate_difference, ">", 0),
        ("H2 non-axis Hard-Stop vs Safe, effect",
         main.loc[("Global_le_minus2_exclude_axes", SAFE)].rate_difference, ">", 0),
    ]
    operations = {"<=": operator.le, ">=": operator.ge, "<": operator.lt, ">": operator.gt}
    checks = pd.DataFrame(conditions, columns=["criterion", "value", "operator", "boundary"])
    checks["status"] = [
        "Unresolved" if pd.isna(value) else "Pass" if operations[op](value, bound) else "Fail"
        for _, value, op, bound in conditions
    ]
    if not np.isfinite(clinical.exclusion_rate.get("Independent", np.nan)):
        checks.loc[len(checks)] = ["Independent clinical audit coverage", np.nan, ">", 0, "Unresolved"]
    return checks


def run(revision):
    commit = verify_freeze(revision)
    mat, arms, med = d1.build_arm_matrix()
    genes = mat.index.intersection(med[med > -0.6].index).sort_values()
    tcell = tcell_evidence(genes)
    axes = genes.isin(d1.MHC_IFN) | genes.isin(pd.read_csv(d1.GPI).gene)
    train = arms[arms.context.isin(POOL)]
    recs = pd.read_csv(TRAINING).query("fold == 'strict'")
    if len(recs) != 38 or recs.arm.nunique() != 38 or recs.study.nunique() != 18:
        raise ValueError("Archived strict LOSO must contain 38 unique arms from 18 studies")
    all_counts, all_protection, all_points, r1_counts, case_rows = [], [], [], [], []
    for i, rec in enumerate(recs.itertuples(index=False), start=1):
        counts, protection, points, r1, examples = evaluate_fold(
            mat, genes, tcell.tcell_friendly_fire.to_numpy(), axes, train, rec)
        all_counts.extend(counts)
        all_protection.extend(protection)
        all_points.extend(points)
        r1_counts.extend(r1)
        case_rows.extend(examples)
        if i % 5 == 0 or i == len(recs):
            print(f"{i}/{len(recs)} strict folds evaluated", flush=True)

    observed = pd.DataFrame(r1_counts).set_index(["arm", "group"]).sort_index()
    frozen = pd.read_csv(ROOT / "results/tables/router/r1_alarm.csv").query("fold == 'strict'")
    expected = frozen.set_index(["arm", "group"])[["n", "events"]].sort_index()
    pd.testing.assert_frame_equal(observed, expected, check_dtype=False)
    print(f"Reproduced {len(expected)} frozen R1 alarm strata", flush=True)

    counts = pd.DataFrame(all_counts)
    counts["hit_rate"] = counts.n_hit / counts.n.where(counts.n > 0)
    counts["backfire_rate"] = counts.n_backfire / counts.n.where(counts.n > 0)
    comparison = contrasts(counts)
    protection = pd.DataFrame(all_protection).groupby("gate", as_index=False)[
        ["n_observed", "n_hit", "n_hit_excluded"]].sum()
    protection = protection.rename(columns={"n_hit": "n_evaluable", "n_hit_excluded": "n_excluded"})
    protection["endpoint"] = "LOSO"
    protection["scope"] = "All_comparable"
    protection["exclusion_rate"] = protection.n_excluded / protection.n_evaluable.where(protection.n_evaluable > 0)
    reference, external = reference_audit(mat, genes, train, tcell)
    recall = pd.concat([protection, external], ignore_index=True)
    recall["retention_rate"] = 1 - recall.exclusion_rate
    checks = decision_table(recall, comparison)

    pareto = pd.DataFrame(all_points).groupby(["method", "z", "median_cutoff", "budget"],
                                             dropna=False, as_index=False).sum(numeric_only=True)
    pareto["hit_exclusion_rate"] = pareto.n_hit_excluded / pareto.n_hit.where(pareto.n_hit > 0)
    pareto["backfire_recall"] = pareto.n_backfire_excluded / pareto.n_backfire.where(pareto.n_backfire > 0)
    examples = pd.DataFrame(case_rows).sort_values(["gene", "study", "arm"])
    OUT.mkdir(parents=True, exist_ok=True)
    FIG.mkdir(parents=True, exist_ok=True)
    for name, table in (("two_tier_loso", counts), ("loso_contrasts", comparison),
                        ("good_target_recall_audit", recall), ("external_target_flags", reference),
                        ("r1_case_audit", examples),
                        ("pareto_curve", pareto), ("gate_1_decision", checks)):
        table.assign(frozen_commit=commit).to_csv(OUT / f"t1_{name}.csv", index=False, encoding="utf-8-sig")
    draw_pareto(pareto)
    print(checks.to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", required=True, help="Git commit that froze the protocol and reference CSV")
    args = parser.parse_args()
    with threadpool_limits(limits=1), warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="(Mean of empty slice|All-NaN slice encountered)")
        run(args.freeze)
