"""Fixed, compartment-matched T2 benchmark and translational roadmaps."""

import argparse
import gzip
import hashlib
import warnings
from importlib import import_module

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from threadpoolctl import threadpool_limits

from immune_audit_common import POOL, ROOT

t1b = import_module("21b_t1_orthogonal_gate_seal")
OUT = t1b.OUT
SC = ROOT / "data_processed/layer2_single_cell"
DRUG = ROOT / "data_raw/drug_perturbation"
FILES = ("docs/R3_T2_预注册.md", "scripts/22_t2_translatable_target_discovery.py", "docs/R3_T2_输入指纹.txt")
SEED, N_BOOT = 20261201, 1000
TOP = np.array([50, 100, 200])
BIO, GLOBAL, RRA = "Bio_Only_Score", "Global_Immune_Avg", "Standard_Kolde_RRA"
TUMOR, TCELL, BOUNDARY = "Tumor_or_dual", "T_cell", "Myeloid_or_ligand"
TUMOR_COMPARTMENTS = ("Tumor cell", "Tumor and immune cells", "Tumor and myeloid cells",
                      "Tumor cell and extracellular ligand")
COMPARTMENTS = {
    **dict.fromkeys(TUMOR_COMPARTMENTS, TUMOR),
    **dict.fromkeys(("T cell", "Immune cell"), TCELL),
    **dict.fromkeys(("Extracellular ligand", "Myeloid cell", "Myeloid and immune cells"), BOUNDARY),
}


def check_inputs():
    for line in (ROOT / FILES[-1]).read_text(encoding="utf-8").splitlines():
        expected, path = line.split("  ", maxsplit=1)
        if len(expected) == 40:
            current = t1b.t1.git("hash-object", "--path", path, path)
        else:
            with (ROOT / path).open("rb") as handle:
                current = hashlib.file_digest(handle, "sha256").hexdigest()
        if current != expected:
            raise ValueError(f"Input fingerprint mismatch: {path}")


def h5ad_summary(name, cell_column, groups):
    data = ad.read_h5ad(SC / f"{name}.h5ad", backed="r")
    result = pd.DataFrame(index=data.var_names.rename("gene"))
    try:
        labels = data.obs[cell_column].astype(str)
        for group, names in groups.items():
            mask = labels.isin(names).to_numpy()
            x = data.X[mask]
            counts = np.asarray(x.sum(axis=0)).ravel()
            result[f"{group}_detection"] = np.asarray((x > 0).sum(axis=0)).ravel() / mask.sum()
            result[f"{group}_cpm"] = 1e6 * counts / counts.sum()
    finally:
        data.file.close()
    return result.groupby(level=0).max()


def crc_summary():
    raw = ROOT / "data_raw/single_cell/CRC_GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz"
    meta = pd.read_parquet(SC / "CRC_GSE132465_cell_meta.parquet").set_index("Index", verify_integrity=True)
    rows = []
    with gzip.open(raw, "rb") as handle:
        ids = handle.readline().decode().strip().split("\t")[1:]
        if len(set(ids)) != len(ids) or set(ids) != set(meta.index):
            raise ValueError("CRC expression columns and cell metadata do not align")
        meta = meta.loc[ids]
        tumor = meta.Class.eq("Tumor")
        mal = (tumor & meta.Cell_type.eq("Epithelial cells") & meta.Cell_subtype.isin(
            ["CMS1", "CMS2", "CMS3", "CMS4"])).to_numpy()
        immune = (tumor & meta.Cell_type.eq("T cells") & meta.Cell_subtype.ne("Unknown")).to_numpy()
        for line in handle:
            gene, numbers = line.split(b"\t", maxsplit=1)
            counts = np.fromstring(numbers, sep="\t", dtype=np.int32)
            if len(counts) != len(ids):
                raise ValueError(f"CRC expression row length disagrees for {gene!r}")
            m, i = counts[mal], counts[immune]
            rows.append((gene.decode().upper(), np.count_nonzero(m) / len(m),
                         np.count_nonzero(i) / len(i), m.sum(), i.sum()))
    frame = pd.DataFrame(rows, columns=["gene", "mal_detection", "tnk_detection", "mal_cpm", "tnk_cpm"])
    for col in ("mal_cpm", "tnk_cpm"):
        frame[col] *= 1e6 / frame[col].sum()
    return frame.groupby("gene").max()


def expression_summary():
    mel = h5ad_summary("SKCM_GSE115978", "cell_type",
                       {"mal": ["Mal"], "tnk": ["T.CD8", "T.CD4", "T.cell", "NK"]})
    immune = h5ad_summary("SKCM_GSE120575", "Celltype (major-lineage)",
                          {"tnk": ["CD8Tex", "CD8T", "CD4Tconv", "Tprolif", "Treg", "NK"]})
    print("Two melanoma expression datasets summarized", flush=True)
    crc = crc_summary()
    print("CRC expression and cell annotation joined", flush=True)
    parts = {}
    for name, frame in (("GSE115978", mel), ("GSE132465", crc)):
        fold_change = np.log2(1 + frame.mal_cpm) - np.log2(1 + frame.tnk_cpm)
        parts[name] = frame.assign(Malignant_vs_Immune_LogFC=fold_change)
    detection = pd.concat([f.mal_detection for f in parts.values()], axis=1)
    logfc = pd.concat([f.Malignant_vs_Immune_LogFC for f in parts.values()], axis=1)
    result = pd.DataFrame(dict(malignant_detection=detection.median(axis=1),
                               Malignant_vs_Immune_LogFC=logfc.median(axis=1),
                               n_malignant_cohorts=detection.notna().sum(axis=1)))
    for name, frame in (*parts.items(), ("GSE120575", immune)):
        result = result.join(frame.add_suffix(f"_{name}"), how="outer")
    return result


def score(deployment, expression, *, drop_3d=False):
    data = deployment.join(expression)
    measurable = data.measured_contexts.ge(2) & data[[GLOBAL, RRA, "tumor_robust_z"]].notna().all(axis=1)
    if not drop_3d:
        measurable &= ~data.organoid_3d_chronos_mean.le(-0.6)
    data = data[measurable].copy()
    detection_rank = data.malignant_detection.rank(pct=True).fillna(0.5)
    expression_rank = data.Malignant_vs_Immune_LogFC.rank(pct=True).fillna(0.5)
    data["S_sc"] = (detection_rank + expression_rank) / 2
    data["S_tum"] = (-data.tumor_robust_z).rank(pct=True)
    data["S_tcell"] = data.Tcell_Boost_Score.rank(pct=True).fillna(0.5)
    tumor_risk = data.tumor_gate.isin(t1b.TUMOR_MEMORY)
    tcell_risk = data.tcell_gate.eq(t1b.FRIENDLY_FIRE)
    raw = .7 * data.S_tum + .2 * data.S_tcell + .1 * data.S_sc
    data[BIO] = raw - (tumor_risk | tcell_risk)
    data["Tumor_Only_No_Gate"] = data.S_tum
    data["No_tumor_gate"] = raw - tcell_risk
    data["No_tcell_layer"] = (.7 * data.S_tum + .1 * data.S_sc) / .8 - tumor_risk
    data["No_single_cell"] = (.7 * data.S_tum + .2 * data.S_tcell) / .9 - (tumor_risk | tcell_risk)
    data["Tcell_path"] = data.Tcell_Boost_Score - 100 * tcell_risk
    return data.sort_index()


def labels_from_reference():
    ref = pd.read_csv(ROOT / t1b.t1.BENCHMARK, dtype=str, keep_default_na=False)
    pos = ref[ref.benchmark_group.str.startswith("Pos-")].copy()
    pos["stratum"] = pos.perturbation_compartment.map(COMPARTMENTS)
    priority = {TUMOR: 1, TCELL: 2, BOUNDARY: 3}
    pos["stratum_priority"] = pos.stratum.map(priority)
    top_layer = pos.groupby("gene").stratum_priority.transform("min")
    pos["included_in_stratum"] = pos.stratum_priority.eq(top_layer)
    return pos, ref.loc[ref.benchmark_group.eq("Neg-Risk"), "gene"].unique()


def orders(data, methods):
    return {name: np.argsort((data[name] if name in (GLOBAL, RRA) else -data[name]).to_numpy(),
                             kind="stable") for name in methods}


def metrics(positive, risk, external_risk, order, weights):
    """Metrics for a multiset of genes in the frozen order, with gene bootstrap counts."""
    n = weights[order]
    at = np.cumsum(n)
    known = positive[order]
    events = np.cumsum(n * known)
    ap = (events[known] * n[known] / np.maximum(at[known], 1)).sum() / events[-1]
    denom = np.minimum(TOP, at[-1])
    last = np.searchsorted(at, denom)
    surplus = at[last] - denom
    hits = events[last] - surplus * known[last]
    risk = risk[order]
    external_risk = external_risk[order]
    bad = np.cumsum(n * risk)[last] - surplus * risk[last]
    outside_bad = np.cumsum(n * external_risk)[last] - surplus * external_risk[last]
    return np.vstack([hits / denom, bad / denom, outside_bad / denom, (hits - bad) / denom,
                       np.repeat(ap, len(TOP))])


def point_rows(data, stratum, scope, layer, methods, pos, external_risk, *, bootstrap=True):
    positive = data.index.isin(pos)
    if not positive.any():
        raise ValueError(f"No scorable positives for {stratum} {scope} {layer}")
    risk = external_risk | data.tcell_gate.eq(t1b.FRIENDLY_FIRE).to_numpy()
    names = tuple(methods)
    indices = orders(data, names)
    n = len(data)
    n_pos = int(positive.sum())
    weights = np.ones(n, dtype=np.int64)
    points = np.stack([metrics(positive, risk, external_risk, idx, weights) for idx in indices.values()])
    rng = np.random.default_rng(SEED)
    draws = []
    if bootstrap:
        cases, background = np.flatnonzero(positive), np.flatnonzero(~positive)
        for _ in range(N_BOOT):
            samples = np.concatenate([rng.choice(cases, len(cases)), rng.choice(background, len(background))])
            weight = np.bincount(samples, minlength=n)
            draws.append([metrics(positive, risk, external_risk, idx, weight) for idx in indices.values()])
    draws = np.asarray(draws)
    rows = []
    for i, (method, order) in enumerate(indices.items()):
        point = points[i]
        for ki, k in enumerate(TOP):
            hit_rate, risk_rate, ext_rate, net, ap = point[:, ki]
            rows.append(dict(stratum=stratum, scope=scope, candidate_pool=layer, method=method,
                             k=k, n_ranked=n, n_positive=n_pos, positive_hits=round(hit_rate * min(n, k)),
                             positive_rate=hit_rate, fold_enrichment=hit_rate / (n_pos / n),
                             risk_rate=risk_rate, external_risk_rate=ext_rate, net_utility=net, ap=ap,
                             median_positive_rank=np.median(np.flatnonzero(positive[order]) + 1)))
    return rows, points, draws, indices, positive


def paired(key, value, boot):
    centered = boot - value
    ci = np.quantile(boot, [0.025, 0.975])
    return dict(**key, estimate=value, ci95_low=ci[0], ci95_high=ci[1],
                p_greater=(1 + np.count_nonzero(centered >= value)) / (len(boot) + 1))


def random_null(y, order):
    y = y[order]
    n_pos, n = y.sum(), len(y)
    rng = np.random.default_rng(SEED)
    hits = np.arange(1, n_pos + 1)
    ap = np.mean(hits / (np.flatnonzero(y) + 1))
    null = [np.mean(hits / (np.sort(rng.choice(n, n_pos, replace=False)) + 1)) for _ in range(N_BOOT)]
    at100 = min(n, 100)
    return dict(ap=ap, p_ap=(1 + np.count_nonzero(np.asarray(null) >= ap)) / (N_BOOT + 1),
                top100_hits=int(y[:at100].sum()), p_top100=hypergeom.sf(y[:at100].sum() - 1, n, n_pos, at100))


def benchmark(data, extended):
    ref, risk_genes = labels_from_reference()
    main_methods = (BIO, GLOBAL, RRA, "Tumor_Only_No_Gate", "No_tumor_gate", "No_tcell_layer", "No_single_cell")
    point, contrasts, null, coverage = [], [], [], []
    for stratum in (TUMOR, TCELL, BOUNDARY):
        stratum_records = ref[ref.included_in_stratum & ref.stratum.eq(stratum)]
        population = data.dropna(subset=["Tcell_Boost_Score"]) if stratum == TCELL else data
        methods = ("Tcell_Boost_Score", GLOBAL, RRA) if stratum == TCELL else main_methods
        for scope, records in (("All", stratum_records), ("Independent", stratum_records[
                stratum_records.independent_of_18_studies.eq("True")])):
            for group, rr in records.groupby("benchmark_group"):
                visible = rr.gene.isin(population.index)
                coverage.append(dict(stratum=stratum, scope=scope, benchmark_group=group,
                                     n_reference=rr.gene.nunique(), n_scorable=rr.loc[visible, "gene"].nunique(),
                                     genes="|".join(sorted(rr.loc[visible, "gene"].unique()))))
            config = dict(stratum=stratum, scope=scope, layer="Main_2D_3D", methods=methods,
                          pos=records.gene, external_risk=population.index.isin(risk_genes))
            pts, estimate, samples, idx, y = point_rows(population, **config, bootstrap=stratum != BOUNDARY)
            point.extend(pts)
            if stratum in (TCELL, BOUNDARY):
                null.append(dict(stratum=stratum, scope=scope, method=methods[0], **random_null(y, idx[methods[0]])))
            if stratum == BOUNDARY:
                continue
            for j, compare in enumerate(methods[1:], start=1):
                for metric, column in (("PositiveRate", 0), ("RiskRate", 1), ("ExternalRiskRate", 2),
                                       ("NetUtility", 3), ("AP", 4)):
                    alternatives = (("AP_NI_0.8xGlobal", .8), (metric, 1.0)) if (
                        stratum == TUMOR and compare == GLOBAL and metric == "AP") else ((metric, 1.0),)
                    for label, factor in alternatives:
                        for ki in ([1] if metric == "AP" else range(len(TOP))):
                            key = dict(stratum=stratum, scope=scope, method=methods[0], comparator=compare,
                                       k=TOP[ki], metric=label)
                            val = estimate[0, column, ki] - factor * estimate[j, column, ki]
                            boot = samples[:, 0, column, ki] - factor * samples[:, j, column, ki]
                            contrasts.append(paired(key, val, boot))
            if stratum == TUMOR:
                expanded_config = dict(config, layer="Extended_2D_no_3D_exclusion", methods=(BIO, GLOBAL, RRA),
                                       external_risk=extended.index.isin(risk_genes))
                expanded_points, *_ = point_rows(extended, **expanded_config, bootstrap=False)
                point.extend(expanded_points)
    omitted = ref[~ref.included_in_stratum]
    for group, rr in omitted.groupby("benchmark_group"):
        coverage.append(dict(stratum="Outside_strata_or_cross_stratum_repeat", scope="All", benchmark_group=group,
                             n_reference=rr.gene.nunique(), n_scorable=0, genes="|".join(sorted(rr.gene.unique()))))
    return tuple(pd.DataFrame(x) for x in (point, contrasts, null, coverage))


def gate2(contrasts, null):
    index = contrasts.query("scope == 'Independent' and k == 100").set_index(["stratum", "comparator", "metric"])
    rows = []
    for compare in (GLOBAL, RRA):
        rec = index.loc[(TUMOR, compare, "NetUtility")]
        rows.append((f"H1 net utility > {compare}", rec.estimate, rec.p_greater,
                     rec.estimate > 0 and rec.p_greater < .05))
    ni = index.loc[(TUMOR, GLOBAL, "AP_NI_0.8xGlobal")]
    rows.append(("H1 AP noninferiority to Global (95% lower margin)", ni.ci95_low, np.nan, ni.ci95_low > 0))
    for metric in ("PositiveRate", "AP"):
        rec = index.loc[(TCELL, GLOBAL, metric)]
        rows.append((f"H2 {metric} > Global", rec.estimate, rec.p_greater, rec.estimate > 0 and rec.p_greater < .01))
    for stratum, scope, threshold, prefix in ((TCELL, "Independent", .01, "H2"), (BOUNDARY, "All", .05, "H3")):
        rec = null.query("stratum == @stratum and scope == @scope").iloc[0]
        for metric, estimate, p in (("AP", rec.ap, rec.p_ap), ("Top100", rec.top100_hits, rec.p_top100)):
            passed = p < threshold if stratum == TCELL else p >= threshold
            rows.append((f"{prefix} {metric} vs random", estimate, p, passed))
    return pd.DataFrame(rows, columns=["criterion", "estimate", "p_greater", "passed"])


def tier2_route(data):
    r2 = import_module("20_r2_coessential_eb_benchmark")
    mat, arms, med = r2.d1.build_arm_matrix()
    train = arms[arms.context.isin(POOL)]
    genes = med[med.gt(-.6)].index.intersection(mat.index)
    eligible = mat.index.get_indexer(genes)
    graphs = r2.load_graphs(genes)
    scopes = {"all_genes": np.ones(len(genes), dtype=bool)}
    d2 = pd.read_csv(ROOT / "results/tables/diagnostics/d2_pairs_core.csv")
    pair_grade = {frozenset([row.ctx_a, row.ctx_b]): row.identifiability_class
                  for row in d2.itertuples(index=False)}
    c3 = pd.read_csv(ROOT / "results/tables/causal/c3_switch_evidence.csv")
    c3 = c3[c3.grade.eq("calibrated_conditional_association")]
    dml = pd.read_csv(ROOT / "results/tables/causal/c3_dml_switches.csv")
    effect_columns = [c for c in ("theta", "dml_coef", "effect", "estimate", "ate", "beta") if c in dml]
    if effect_columns:
        c3 = c3.merge(dml[["gene", "switch", *effect_columns]], how="left", on=["gene", "switch"],
                      validate="one_to_one")
    rows = []
    for context in ("CTL_Coculture", "InVivo_WT_Immune"):
        predictions, pool, heterogeneity, *_ = r2.predictions(train, mat, eligible, context, graphs, scopes, False)
        comparable = np.flatnonzero(pool & np.isfinite(heterogeneity))
        selected = comparable[np.argsort(-heterogeneity[comparable], kind="stable")[:500]]
        coeb = predictions["all_genes"]["CoEB"]
        eligible_in_context = 0
        for heterogeneity_rank, j in enumerate(selected, start=1):
            gene = genes[j]
            if gene not in data.index:
                continue
            candidate = data.loc[gene]
            if not candidate[context] <= -2.5:
                continue
            eligible_in_context += 1
            resistant = [env for env in POOL if candidate[env] >= 2.5]
            grades = [pair_grade.get(frozenset([context, env]), "Unassessed") for env in resistant]
            rows.append(dict(gene=gene, prioritized_context=context, context_z=candidate[context],
                             heterogeneity=heterogeneity[j], r2_top500_rank=heterogeneity_rank,
                             CoEB=coeb[j], tumor_gate=candidate.tumor_gate, tcell_gate=candidate.tcell_gate,
                             resistant_contexts="|".join(resistant),
                             d2_evidence_by_resistant_context="|".join(f"{e}={g}" for e, g in zip(resistant, grades)),
                             malignant_detection=candidate.malignant_detection))
        print(f"{context}: {eligible_in_context} measured sensitizers in deployment R2 Top-500", flush=True)
    route = pd.DataFrame(rows).merge(c3, how="left", on="gene", validate="many_to_many")
    return route.sort_values(["prioritized_context", "CoEB", "gene", "switch"])


def tier1_routes(data):
    positive_threshold = data.malignant_detection.ge(.10)
    tumor = data[data.tumor_gate.eq("Tumor_Safe") & positive_threshold & ~data.tcell_gate.isin(
        [t1b.FRIENDLY_FIRE, "Tcell_Unassessed"])].sort_values(BIO, ascending=False, kind="stable")
    tcell = data[data.is_Tcell_DualBenefit.eq(True) & ~data.tcell_gate.eq(t1b.FRIENDLY_FIRE) &
                 data.Tcell_Boost_Score.notna()].sort_values("Tcell_Boost_Score", ascending=False, kind="stable")
    cols = [BIO, "Tcell_Boost_Score", "tumor_robust_z", "tumor_gate", "tcell_gate", "Flag_Dual_Benefit",
            "malignant_detection", "Malignant_vs_Immune_LogFC", "organoid_3d_chronos_mean"]
    return tumor[cols].reset_index(), tcell[cols].reset_index()


def drug_roadmap(tumor):
    tract = pd.read_parquet(DRUG / "opentargets_tractability.parquet")
    drugs = pd.read_csv(DRUG / "chembl_phase1_4_selective.csv")
    allowed = tract.supported & tract.modality.isin(["SM", "AB", "PR", "PROTAC"]) & tract.bucket.between(4, 8)
    structural = tract[allowed].assign(
        structural_evidence=lambda x: x.modality + ":" + x.tractability_id.astype(str))
    structural = structural.groupby("gene").structural_evidence.agg(lambda v: "|".join(sorted(set(v))))
    supported = drugs[drugs.cotarget_count.le(5)].sort_values(
        ["max_phase", "cotarget_count", "molecule_chembl_id"], ascending=[False, True, True])
    best_drugs = supported.drop_duplicates("gene").set_index("gene")
    fields = ["molecule_chembl_id", "drug_name", "max_phase", "action_type", "cotarget_count", "all_targets"]
    route = tumor.join(best_drugs[fields], on="gene").join(structural, on="gene")
    route = route.join(tract.groupby("gene").oncology_max_phase.max(), on="gene")
    route = route[route.molecule_chembl_id.notna() | route.structural_evidence.notna()].copy()
    route["drug_evidence"] = np.where(route.molecule_chembl_id.notna(),
                                      "Selective direct clinical mechanism", "Structural tractability")
    reference, _ = labels_from_reference()
    route["external_positive_anchor"] = route.gene.isin(reference.gene)
    return route


def write(frame, name, commit, *, index=False):
    frame.assign(frozen_commit=commit).to_csv(OUT / f"t2_{name}.csv", index=index, encoding="utf-8-sig")


def main(freeze, drug_only):
    commit = t1b.verify_seal(freeze, FILES)
    OUT.mkdir(parents=True, exist_ok=True)
    if drug_only:
        tumor = pd.read_csv(OUT / "t2_broad_sensitizer_pool.csv")
        if not tumor.frozen_commit.eq(commit).all():
            raise ValueError("Deployment pool and T2 frozen commit differ")
        route = drug_roadmap(tumor)
        write(route, "tier1a_drug_roadmap", commit)
        print(f"{len(route)} genes with structural or selective direct clinical evidence")
        return
    check_inputs()
    t1b.t1.verify_freeze("46ae322")
    deployment = pd.read_csv(OUT / "t1b_deployment_gates_master.csv", index_col="gene")
    if not deployment.frozen_commit.str.startswith("aba3f13").all():
        raise ValueError("Missing the frozen T1b deployment output")
    expression = expression_summary()
    data = score(deployment, expression)
    extended = score(deployment, expression, drop_3d=True)
    point, contrasts, null, coverage = benchmark(data, extended)
    write(data.drop(columns="frozen_commit"), "translatable_scorecard_master", commit, index=True)
    core = point.method.isin([BIO, GLOBAL, RRA, "Tumor_Only_No_Gate", "Tcell_Boost_Score"])
    write(point[core & point.candidate_pool.eq("Main_2D_3D")], "bio_only_benchmark", commit)
    write(point, "ablation_by_compartment", commit)
    write(contrasts, "bootstrap_contrasts", commit)
    write(null, "random_null", commit)
    write(coverage, "compartment_coverage", commit)
    decision = gate2(contrasts, null)
    write(decision, "gate2_decision", commit)
    print(decision.to_string(index=False), flush=True)
    tumor, tcell = tier1_routes(data)
    write(tumor, "broad_sensitizer_pool", commit)
    write(tumor.head(200), "frozen_tier1_top200", commit)
    write(tcell, "tier1b_cell_therapy_roadmap", commit)
    write(tier2_route(data), "tier2_context_gated_roadmap", commit)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", required=True)
    parser.add_argument("--drug-roadmap-only", action="store_true")
    args = parser.parse_args()
    with threadpool_limits(limits=1), warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="(Mean of empty slice|All-NaN slice encountered)")
        main(args.freeze, args.drug_roadmap_only)
