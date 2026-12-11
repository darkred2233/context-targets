"""Reapply R1 tumor alarms and module 05 T-cell flags as independent deployment axes."""

import argparse
import warnings
from importlib import import_module

import numpy as np
import pandas as pd
from scipy.stats import binomtest
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT, legacy
from router_stats import Fold

t1 = import_module("21_t1_good_target_protection_and_two_tier_gate")
OUT = ROOT / "results/tables/r3_translational"
TUMOR_MEMORY = ("Tumor_Flip_Alarm", "Tumor_Resistance_Only")
FRIENDLY_FIRE = "Tcell_FriendlyFire"
SEAL_FILES = ("docs/R3_T1b_封板协议.md", "scripts/21b_t1_orthogonal_gate_seal.py")


def verify_seal(revision, files):
    commit = t1.git("rev-parse", "--verify", f"{revision}^{{commit}}")
    for path in files:
        if t1.git("rev-parse", f"{commit}:{path}") != t1.git("hash-object", "--path", path, path):
            raise ValueError(f"Working copy differs from frozen commit: {path}")
    return commit


def deployment_scores():
    mat, arms, depmap = t1.d1.build_arm_matrix()
    train = arms[arms.context.isin(POOL)]
    genes = mat.index.intersection(depmap[depmap > -0.6].index).sort_values()
    eligible = mat.index.get_indexer(genes)
    values = mat.to_numpy().T
    fold = Fold(train, values, eligible, sorted(train.context.unique())[0])
    tier, support, baseline, _, _ = fold.fit(fold.full, score=True, resolve=True)
    env = t1.env_scores(fold)
    measured = np.isfinite(env).sum(axis=0)
    conflict, studies, direct = t1.directional_evidence(fold, train, values, env, 2.5)
    if not np.array_equal(conflict, tier >= 2):
        raise ValueError("Fold output does not match the R1 two-direction alarm")
    min_z = np.nanmin(env, axis=0)
    max_z = np.nanmax(env, axis=0)
    resistance_only = (max_z >= 2.5) & (min_z > -2)
    tumor_gate = np.select(
        [conflict, resistance_only, measured >= 2],
        [*TUMOR_MEMORY, "Tumor_Safe"], default="Tumor_Unassessed",
    )
    data = pd.DataFrame(env.T, index=genes.rename("gene"), columns=fold.contexts)
    data = data.assign(
        tumor_gate=tumor_gate, r1_tier=np.array(["S", "C", "A1", "A2"])[tier],
        r1_design_support=support, measured_contexts=measured, tumor_min_z=min_z,
        tumor_max_z=max_z, median_context_z=np.nanmedian(env, axis=0),
        tumor_robust_z=np.nanmean(env, axis=0), n_resistant_studies=studies, direct_pair=direct,
        Global_Immune_Avg=baseline[t1.GLOBAL],
        Standard_Kolde_RRA=legacy.kolde_rra_score(mat[train.key]).reindex(genes),
        depmap_2d_chronos_med=depmap.reindex(genes),
    )
    fold.clear()
    fields = ["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean", "Tcell_Boost_Score",
              "is_Tcell_DualBenefit", "Flag_Dual_Benefit", "organoid_3d_chronos_mean"]
    scores05 = pd.read_csv(t1.TCELL, usecols=["gene", *fields]).set_index("gene")
    data = data.join(scores05)
    # The exact same raw organoid summary extends 3D status to genes absent from the module 05 scorecard.
    organoid = pd.read_csv(ROOT / "data_raw/crispr_organoid/organoids_vs_2d_gene_dependency_tests_full.csv",
                          usecols=["Dependency", "OrganoidsMean"])
    organoid["gene"] = organoid.Dependency.str.split(" (", regex=False).str[0].str.strip().str.upper()
    data["organoid_3d_chronos_mean"] = organoid.groupby("gene").OrganoidsMean.median().reindex(data.index)
    friendly = data.Tcell_CRISPRi_Min.le(-2.5) | data.Tcell_SuppressiveTME_Mean.le(-1.8)
    tcell_measured = data[["Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"]].notna().any(axis=1)
    tcell_dual = data.Flag_Dual_Benefit.eq(True)
    data["tcell_gate"] = np.select(
        [friendly, tcell_dual, tcell_measured],
        [FRIENDLY_FIRE, "Tcell_DualBenefit", "Tcell_Neutral"], default="Tcell_Unassessed",
    )
    return data.reset_index(), mat.index


def audit_external(deployment, all_screen_genes):
    ref = pd.read_csv(ROOT / t1.BENCHMARK, dtype=str, keep_default_na=False)
    labels = ["gene", "tumor_gate", "tcell_gate", "r1_tier", "measured_contexts", "tumor_min_z",
              "tumor_max_z", "median_context_z", "n_resistant_studies"]
    ledger = ref.merge(deployment[labels], on="gene", how="left", validate="many_to_one")
    ledger["eligibility"] = np.select(
        [~ledger.gene.isin(all_screen_genes), ledger.measured_contexts.isna(), ledger.measured_contexts.lt(2)],
        ["Absent from screen matrix", "Outside 2D nonessential pool", "Fewer than two scored contexts"],
        default="Evaluable",
    )
    for col, missing in (("tumor_gate", "Tumor_Unassessed"), ("tcell_gate", "Tcell_Unassessed")):
        ledger[col] = ledger[col].fillna(missing)
    risk = ledger[ledger.benchmark_group.eq("Neg-Risk")]
    sets = {
        "Pos-Clinical": ledger[ledger.benchmark_group.eq("Pos-Clinical")],
        "Pos-Preclinical": ledger[ledger.benchmark_group.eq("Pos-Preclinical")],
        "Neg-Risk tumor": risk[risk.perturbation_compartment.eq("Tumor cell")],
        "Neg-Risk T cell": risk[risk.risk_subgroup.eq("T cell harm")],
    }
    rows = []
    for group, records in sets.items():
        independent = records.independent_of_18_studies.eq("True")
        for scope, subset in (("All", records), ("Independent", records[independent])):
            evaluable = subset[subset.eligibility.eq("Evaluable")].drop_duplicates("gene")
            for gate, mask in (
                ("Tumor_Flip_Alarm", evaluable.tumor_gate.eq(TUMOR_MEMORY[0])),
                ("Tumor_Resistance_Only", evaluable.tumor_gate.eq(TUMOR_MEMORY[1])),
                ("Tumor risk union", evaluable.tumor_gate.isin(TUMOR_MEMORY)),
                (FRIENDLY_FIRE, evaluable.tcell_gate.eq(FRIENDLY_FIRE)),
            ):
                n, events = len(evaluable), int(mask.sum())
                ci = binomtest(events, n).proportion_ci() if n else None
                rows.append(dict(group=group, scope=scope, gate=gate, n_reference=subset.gene.nunique(),
                                 n_evaluable=n, n_flagged=events, rate=events / n if n else np.nan,
                                 ci95_low=ci.low if ci else np.nan, ci95_high=ci.high if ci else np.nan,
                                 genes="|".join(sorted(evaluable.loc[mask, "gene"]))))
    return ledger, pd.DataFrame(rows)


def main(freeze):
    commit = verify_seal(freeze, SEAL_FILES)
    t1.verify_freeze("46ae322")
    deployment, all_screen_genes = deployment_scores()
    ledger, audit = audit_external(deployment, all_screen_genes)
    OUT.mkdir(parents=True, exist_ok=True)
    for name, frame in (("deployment_gates_master", deployment), ("orthogonal_external_audit", audit),
                        ("external_target_ledger", ledger)):
        frame.assign(frozen_commit=commit).to_csv(OUT / f"t1b_{name}.csv", index=False, encoding="utf-8-sig")
    focus = audit.query("scope == 'All' and gate in ['Tumor_Flip_Alarm','Tumor risk union','Tcell_FriendlyFire']")
    print(focus[["group", "gate", "n_evaluable", "n_flagged", "genes"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", required=True)
    args = parser.parse_args()
    with threadpool_limits(limits=1), warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="(Mean of empty slice|All-NaN slice encountered)")
        main(args.freeze)
