"""Audit cBioPortal exposure coverage and treatment timing while omitting outcome columns."""

from __future__ import annotations

import argparse
import hashlib
import tarfile
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data_raw/clinical_icb/somatic_lof"
OUT = ROOT / "results/tables/r3_translational"
SAMSTEIN = "tmb_mskcc_2018"
CHORD = "msk_chord_2024"
STUDIES = {
    SAMSTEIN: "78446bd7860b6076556742256686bf9232c7597988263b3fbdd29d4c9fd4eddd",
    CHORD: "d292bae945bbf3ceae22332bfd08afb8103a8c2ab77f685483d655c4298bd9d5",
}
PANEL_SHA = {
    "IMPACT341": "2d089c1305f7964a4f4e7746f2fd9135cbc3fe6ff1cafaf27eb3a55f8af7da0f",
    "IMPACT410": "cdb51eeebc0986a3c69bd6410009fe9323669c389432ab0a6846319c13eb34da",
    "IMPACT468": "1d20d9412c9c05cdd96d576fdda61276f58cb7bb5bf293101a364541748db056",
    "IMPACT505": "9eeecc446e4fa8a7d4315b7416a8213172aae14e0fd0f5f7254cbc088d8570f2",
}
PANEL_COMMIT = "d5f07cdbc33a25089222f91c6ec07a972da783a4"
TRUNCATING = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site"}
AXIS_SIX = {"B2M", "JAK1", "JAK2", "STAT1", "IFNGR1", "IFNGR2"}
AXIS_FULL = AXIS_SIX | {"TAP1", "TAP2", "TAPBP", "NLRC5", "IRF1", "PSMB8", "PSMB9", "ERAP1"}
SYSTEMIC = {"Chemo", "Hormone", "Targeted", "Biologic", "Investigational", "Immuno"}
ICB = {"ATEZOLIZUMAB", "AVELUMAB", "CEMIPLIMAB", "DOSTARLIMAB", "DURVALUMAB", "IPILIMUMAB",
       "NIVOLUMAB", "PEMBROLIZUMAB", "RELATLIMAB", "TREMELIMUMAB"}
REQUIRED_CASES = {"B2M", "CASP8", "CD58", "JAK1", "JAK2", "KEAP1", "KMT2D", "PTEN", "STK11"}
SAMPLE_COVARIATES = {"PATIENT_ID", "SAMPLE_ID", "CANCER_TYPE", "GENE_PANEL", "TMB_NONSYNONYMOUS"}
PATIENT_FIELDS = {"PATIENT_ID", "SEX", "AGE_GROUP", "DRUG_TYPE", "PRIOR_MED_TO_MSK"}


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def get_snapshot(path, url, digest):
    if not path.exists():
        incomplete = path.with_suffix(path.suffix + ".partial")
        with requests.get(url, stream=True, timeout=(20, 120)) as response:
            response.raise_for_status()
            with incomplete.open("wb") as stream:
                for block in response.iter_content(chunk_size=1 << 20):
                    stream.write(block)
        if checksum(incomplete) != digest:
            raise ValueError(f"Downloaded snapshot checksum differs for {path.name}")
        incomplete.replace(path)
    if checksum(path) != digest:
        raise ValueError(f"Local checksum differs for {path.name}")
    return dict(local_path=str(path.relative_to(ROOT)), source_url=url, sha256=digest, bytes=path.stat().st_size)


def fetch_sources():
    RAW.mkdir(parents=True, exist_ok=True)
    sources = []
    for study, digest in STUDIES.items():
        name = study + ".tar.gz"
        sources.append(get_snapshot(RAW / name, f"https://datahub.assets.cbioportal.org/{name}", digest))
    panels = {}
    for panel, digest in PANEL_SHA.items():
        name = f"data_gene_panel_{panel.lower()}.txt"
        url = (f"https://media.githubusercontent.com/media/cBioPortal/datahub/{PANEL_COMMIT}"
               f"/reference_data/gene_panels/{name}")
        path = RAW / name
        sources.append(get_snapshot(path, url, digest))
        values = dict(line.split(":", 1) for line in path.read_text().splitlines() if ":" in line)
        gene_set = set(values["gene_list"].strip().split())
        if values["stable_id"].strip() != panel or not gene_set:
            raise ValueError(f"Unexpected panel definition for {panel}")
        panels[panel] = gene_set
    return panels, sources


def read_selected(archive, study, file, fields):
    if file == "data_clinical_patient" and not set(fields) <= PATIENT_FIELDS:
        raise ValueError("Patient field outside blind audit whitelist")
    with archive.extractfile(f"{study}/{file}.txt") as stream:
        return pd.read_csv(stream, sep="\t", comment="#", dtype=str, usecols=sorted(fields))


def sequenced_samples(archive, study):
    with archive.extractfile(f"{study}/case_lists/cases_sequenced.txt") as stream:
        for line in stream:
            key, _, value = line.decode().partition(":")
            if key == "case_list_ids":
                return set(value.strip().split("\t"))
    raise ValueError(f"Missing sequenced-sample IDs for {study}")


def mutation_events(archive, study):
    fields = {"Tumor_Sample_Barcode", "Hugo_Symbol", "Variant_Classification", "Mutation_Status"}
    variants = read_selected(archive, study, "data_mutations", fields)
    truncating = variants.Variant_Classification.isin(TRUNCATING)
    somatic = variants.Mutation_Status.eq("SOMATIC")
    events = (variants.loc[truncating & somatic, ["Tumor_Sample_Barcode", "Hugo_Symbol"]]
              .rename(columns={"Tumor_Sample_Barcode": "SAMPLE_ID", "Hugo_Symbol": "gene"}).drop_duplicates())
    return events, int((truncating & ~somatic).sum())


def add_molecular_flags(sample, events, panels, gene_sets):
    output = sample.copy()
    profiled = set(output.loc[output.mutation_sequenced, "SAMPLE_ID"])
    events = events[events.SAMPLE_ID.isin(profiled)].copy()
    event_panels = events.SAMPLE_ID.map(output.set_index("SAMPLE_ID").mutation_panel)
    events = events[[gene in panels.get(panel, set()) for panel, gene in zip(event_panels, events.gene)]]
    for name, genes in gene_sets.items():
        panel_n = {panel: len(genes & content) for panel, content in panels.items()}
        callable_n = output.mutation_panel.map(panel_n).where(output.mutation_sequenced).astype("Int64")
        carriers = events.loc[events.gene.isin(genes), "SAMPLE_ID"]
        output[f"{name}_n_callable"] = callable_n
        output[name] = output.SAMPLE_ID.isin(carriers).astype("boolean").where(callable_n.gt(0))
    return output, events


def per_gene(sample, events, panels, genes):
    by_gene = events.groupby("gene").SAMPLE_ID.agg(set).to_dict()
    result = {}
    for gene in sorted(genes):
        panel_list = [panel for panel, content in panels.items() if gene in content]
        eligible = sample.mutation_sequenced & sample.mutation_panel.isin(panel_list)
        result["lof_" + gene] = sample.SAMPLE_ID.isin(by_gene.get(gene, set())).astype("boolean").where(eligible)
    return pd.DataFrame(result, index=sample.index)


def sample_metadata(archive, study):
    sample_fields = SAMPLE_COVARIATES | ({"AGE_AT_SEQ_REPORT"} if study == SAMSTEIN else set())
    sample = read_selected(archive, study, "data_clinical_sample", sample_fields)
    panel_fields = {"SAMPLE_ID", "mutations"} | ({"cna"} if study == CHORD else set())
    panel = read_selected(archive, study, "data_gene_panel_matrix", panel_fields)
    panel = panel.rename(columns={"mutations": "mutation_panel", "cna": "cna_panel"})
    sample = sample.merge(panel, on="SAMPLE_ID", how="left", validate="one_to_one")
    return sample.assign(mutation_sequenced=sample.SAMPLE_ID.isin(sequenced_samples(archive, study)))


def coverage_rows(sample, panels, gene_sets, study, group):
    records = []
    for panel, content in panels.items():
        n_sample = int((sample.mutation_panel.eq(panel) & sample.mutation_sequenced).sum())
        records.append(dict(cohort=study, subset=group, metric="panel_dictionary_entries", panel=panel,
                            n=len(content), n_patients=n_sample))
        for name, genes in gene_sets.items():
            records.append(dict(cohort=study, subset=group, metric="panel_coverage", panel=panel,
                                gene_set=name, n_patients=n_sample, n=len(genes & content), denominator=len(genes),
                                note="panel-level gene overlap"))
    for name in gene_sets:
        call = sample[name]
        records.append(dict(cohort=study, subset=group, metric="strict_truncating_carriers", gene_set=name,
                            n_patients=len(sample), n=int(call.sum()), denominator=int(call.notna().sum()),
                            note="one or more set genes panel-covered"))
    return records


def read_depth(archive, sample, panels, genes):
    with archive.extractfile(f"{CHORD}/data_cna.txt") as stream:
        use = set(sample.SAMPLE_ID) | {"Hugo_Symbol"}
        values = pd.read_csv(stream, sep="\t", usecols=lambda column: column in use, index_col="Hugo_Symbol")
    present = set(values.index) & genes
    by_sample = sample.set_index("SAMPLE_ID").cna_panel
    bits = pd.Series(False, index=by_sample.index, dtype="boolean")
    callable_size = pd.Series(0, index=by_sample.index, dtype="Int64")
    for panel, content in panels.items():
        chosen = by_sample[by_sample.eq(panel)].index.intersection(values.columns)
        rows = list(content & present)
        measurements = values.loc[rows, chosen]
        callable_size.loc[chosen] = measurements.notna().sum(axis=0)
        bits.loc[chosen] = measurements.eq(-2).any(axis=0)
    return bits.where(callable_size.gt(0)), callable_size


def samstein_data(archive, panels, gene_sets):
    metadata = sample_metadata(archive, SAMSTEIN)
    patients = read_selected(archive, SAMSTEIN, "data_clinical_patient", {"PATIENT_ID", "SEX", "DRUG_TYPE", "AGE_GROUP"})
    metadata = metadata.merge(patients, on="PATIENT_ID", validate="one_to_one")
    for col in ("AGE_AT_SEQ_REPORT", "TMB_NONSYNONYMOUS"):
        metadata[col] = pd.to_numeric(metadata[col], errors="coerce")
    events, unknown = mutation_events(archive, SAMSTEIN)
    data, eligible_events = add_molecular_flags(metadata, events, panels, gene_sets)
    panel_genes = set().union(*(panels[p] for p in metadata.mutation_panel.unique()))
    genes = (set().union(*gene_sets.values()) | REQUIRED_CASES) & panel_genes
    # Keep audit-case columns for coverage gaps as nullable values, e.g. B2M in an older panel.
    genewise = per_gene(data, eligible_events, panels, genes | REQUIRED_CASES)
    data = pd.concat([data, genewise], axis=1)
    data.to_parquet(RAW / f"{SAMSTEIN}_blind_exposures.parquet", index=False)
    rows = coverage_rows(data, panels, gene_sets, SAMSTEIN, "All_ICB")
    notes = [
        ("mutation_panel_mismatches", data.GENE_PANEL.ne(data.mutation_panel).sum(), len(data)),
        ("age_at_seq_report_missing", data.AGE_AT_SEQ_REPORT.isna().sum(), len(data)),
        ("tmb_missing", data.TMB_NONSYNONYMOUS.isna().sum(), len(data)),
        ("unknown_or_nonsomatic_truncating_rows_excluded", unknown, None),
        ("cna_discrete_profile_available", 0, None),
    ]
    rows.extend(dict(cohort=SAMSTEIN, subset="All_ICB", metric=k, n=n, denominator=denom) for k, n, denom in notes)
    single = pd.DataFrame({
        "gene": genewise.columns.str.removeprefix("lof_"),
        "n_callable": genewise.notna().sum().to_numpy(),
        "n_carriers": genewise.sum().to_numpy(),
    })
    single["in_risk_set"] = single.gene.isin(gene_sets["risk_any"])
    single["at_least_15_carriers"] = single.n_carriers.ge(15)
    single.sort_values(["n_carriers", "gene"], ascending=[False, True]).to_csv(
        OUT / "t3a_samstein_blind_single_gene_coverage.csv", index=False,
    )
    return data, rows


def first_treatment(tx):
    systematic = tx.EVENT_TYPE.eq("Treatment") & tx.SUBTYPE.isin(SYSTEMIC)
    tx = tx[systematic].copy()
    tx["START_DATE"] = pd.to_numeric(tx.START_DATE, errors="coerce")
    tx = tx.dropna(subset=["START_DATE"])
    first_days = tx.groupby("PATIENT_ID").START_DATE.transform("min")
    first = tx.loc[tx.START_DATE.eq(first_days)].copy()
    first["icb"] = first.AGENT.isin(ICB)
    first["only_comparator"] = first.SUBTYPE.isin({"Chemo", "Targeted"})
    first["has_unknown"] = first.AGENT.isna() | first.SUBTYPE.eq("Investigational")
    summary = first.groupby("PATIENT_ID").agg(
        first_systemic_day=("START_DATE", "min"), first_day_icb=("icb", "any"),
        first_day_only_comparator=("only_comparator", "all"), first_day_unknown=("has_unknown", "any"),
    )
    summary["first_arm"] = "Other_or_unknown"
    summary.loc[summary.first_day_icb & ~summary.first_day_unknown, "first_arm"] = "ICB_containing"
    summary.loc[summary.first_day_only_comparator & ~summary.first_day_unknown, "first_arm"] = "Chemo_or_targeted"
    return summary.reset_index()


def chord_data(archive, panels, gene_sets, samstein_ids):
    sample = sample_metadata(archive, CHORD)
    prior = read_selected(archive, CHORD, "data_clinical_patient", {"PATIENT_ID", "PRIOR_MED_TO_MSK"})
    spec = read_selected(archive, CHORD, "data_timeline_specimen", {"PATIENT_ID", "SAMPLE_ID", "START_DATE", "EVENT_TYPE"})
    spec = spec[spec.EVENT_TYPE.eq("Sequencing")].copy()
    spec["sequencing_day"] = pd.to_numeric(spec.START_DATE, errors="coerce")
    tx = read_selected(archive, CHORD, "data_timeline_treatment", {"PATIENT_ID", "START_DATE", "AGENT", "SUBTYPE", "EVENT_TYPE"})
    timeline = first_treatment(tx)
    sample = sample.merge(spec[["PATIENT_ID", "SAMPLE_ID", "sequencing_day"]], on=["PATIENT_ID", "SAMPLE_ID"],
                          how="left", validate="one_to_one")
    sample = sample.merge(prior, on="PATIENT_ID", how="left", validate="many_to_one").merge(
        timeline, on="PATIENT_ID", how="left", validate="many_to_one",
    )
    # Use one sample per person, irrespective of molecular result or treatment; tie-break deterministically.
    sample = sample.sort_values(["PATIENT_ID", "sequencing_day", "SAMPLE_ID"]).drop_duplicates("PATIENT_ID")
    events, unknown = mutation_events(archive, CHORD)
    sample, _ = add_molecular_flags(sample, events, panels, gene_sets)
    sample["pre_or_same_day"] = sample.sequencing_day.le(sample.first_systemic_day)
    sample["samstein_overlap"] = sample.PATIENT_ID.isin(samstein_ids)
    strict = (sample.pre_or_same_day & sample.PRIOR_MED_TO_MSK.eq("No prior medications")
              & ~sample.samstein_overlap & sample.mutation_sequenced & sample.mutation_panel.isin(panels)
              & sample.first_arm.isin({"ICB_containing", "Chemo_or_targeted"}))
    strict_sample = sample[strict].copy()
    counts = strict_sample.groupby(["CANCER_TYPE", "first_arm"]).size().unstack(fill_value=0)
    common_cancers = counts.index[counts.reindex(columns=["ICB_containing", "Chemo_or_targeted"], fill_value=0).gt(0).all(axis=1)]
    strict_sample = strict_sample[strict_sample.CANCER_TYPE.isin(common_cancers)].copy()
    for key, genes in gene_sets.items():
        deepdel, n_cna = read_depth(archive, strict_sample, panels, genes)
        strict_sample[key + "_deepdel"] = strict_sample.SAMPLE_ID.map(deepdel).astype("boolean")
        strict_sample[key + "_cna_n_callable"] = strict_sample.SAMPLE_ID.map(n_cna).astype("Int64")
        both = strict_sample[key].notna() & strict_sample[key + "_deepdel"].notna()
        strict_sample[key + "_lof_union"] = (strict_sample[key] | strict_sample[key + "_deepdel"]).where(both)
    num_people = len(sample)
    arms = [("Strict_ICB_common_cancers", "ICB_containing"), ("Strict_nonICB_common_cancers", "Chemo_or_targeted")]
    facts = [
        ("sequence_date_available", sample.sequencing_day.notna().sum(), num_people),
        ("first_systemic_day_available", sample.first_systemic_day.notna().sum(), num_people),
        ("seq_pre_or_same_day_as_first_systemic", sample.pre_or_same_day.sum(), num_people),
        ("first_systemic_pre_sequence", sample.sequencing_day.gt(sample.first_systemic_day).sum(), num_people),
        ("patient_id_overlap_with_samstein", sample.samstein_overlap.sum(), num_people),
        ("mutation_panel_mismatches", sample.GENE_PANEL.ne(sample.mutation_panel).sum(), num_people),
        ("unknown_or_nonsomatic_truncating_rows_excluded", unknown, None),
        ("prior_yes", sample.PRIOR_MED_TO_MSK.eq("Prior medications to MSK").sum(), num_people),
        ("prior_no", sample.PRIOR_MED_TO_MSK.eq("No prior medications").sum(), num_people),
        ("prior_unknown_or_missing", (~sample.PRIOR_MED_TO_MSK.isin({"No prior medications", "Prior medications to MSK"})).sum(), num_people),
        ("excluded_heme_or_unknown_panel", (~sample.mutation_panel.isin(panels)).sum(), num_people),
        ("strict_comparison_supported_cancer_types", len(common_cancers), None),
    ]
    records = [dict(cohort=CHORD, subset="All", metric=key, n=int(n), denominator=denom) for key, n, denom in facts]
    records.extend(coverage_rows(sample, panels, gene_sets, CHORD, "All"))
    for group, label in arms:
        arm = strict_sample[strict_sample.first_arm.eq(label)]
        records.extend(coverage_rows(arm, panels, gene_sets, CHORD, group))
        for key in gene_sets:
            for field, outcome in ((key + "_deepdel", "deep_deletion_carriers"), (key + "_lof_union", "lof_union_carriers")):
                records.append(dict(cohort=CHORD, subset=group, metric=outcome, gene_set=key, n_patients=len(arm),
                                    n=int(arm[field].sum()), denominator=int(arm[field].notna().sum())))
    by_cancer = (strict_sample.groupby(["CANCER_TYPE", "first_arm"], dropna=False).agg(
        n_patients=("PATIENT_ID", "size"), risk_somatic_truncation=("risk_any", "sum"),
        risk_truncation_or_deepdel=("risk_any_lof_union", "sum"),
        risk_union_callable=("risk_any_lof_union", "count"),
        median_days_since_sequencing=("first_systemic_day", "median"),
    ).reset_index())
    by_cancer.to_csv(OUT / "t3a_mskchord_blind_first_treatment_by_cancer.csv", index=False)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier1-list", type=Path, help="Frozen, ranked Tier 1 gene CSV, first 200 distinct gene symbols")
    parser.add_argument("--samstein-only", action="store_true", help="Export Samstein without running the CHORD timeline audit")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    panels, manifest = fetch_sources()
    pd.DataFrame(manifest).to_csv(OUT / "t3a_blind_source_manifest.csv", index=False)
    gates = pd.read_csv(OUT / "t1b_deployment_gates_master.csv", usecols=["gene", "tumor_gate", "frozen_commit"])
    risk = set(gates.loc[gates.tumor_gate.isin({"Tumor_Flip_Alarm", "Tumor_Resistance_Only"}), "gene"])
    gene_sets = {"risk_any": risk, "risk_nonclassical": risk - AXIS_FULL, "risk_nonclassical_six": risk - AXIS_SIX}
    rows = [dict(cohort="Frozen_gene_sets", subset="T1b", metric="input_fingerprint", gene_set="risk_any",
                 n=len(risk), note="|".join(sorted(gates.frozen_commit.unique())))]
    if args.tier1_list is not None:
        rank = pd.read_csv(args.tier1_list, usecols=["gene"]).gene.drop_duplicates().dropna().head(200)
        if len(rank) != 200:
            raise ValueError("The frozen broad-sensitizer rank must supply at least 200 distinct symbols")
        gene_sets["tier1_top200"] = set(rank)
        rows.append(dict(cohort="Frozen_gene_sets", subset="T2", metric="input_fingerprint", gene_set="tier1_top200",
                         n=len(rank), note=checksum(args.tier1_list)))
    else:
        rows.append(dict(cohort="Frozen_gene_sets", subset="T2", metric="tier1_top200_pending",
                         gene_set="tier1_top200", note="frozen rank unavailable to blind audit"))
    with tarfile.open(RAW / f"{SAMSTEIN}.tar.gz") as archive:
        samstein, metrics = samstein_data(archive, panels, gene_sets)
    rows.extend(metrics)
    if not args.samstein_only:
        with tarfile.open(RAW / f"{CHORD}.tar.gz") as archive:
            rows.extend(chord_data(archive, panels, gene_sets, set(samstein.PATIENT_ID)))
    pd.DataFrame(rows).to_csv(OUT / "t3a_blind_panel_and_timeline_audit.csv", index=False)
    print(f"Blind audit complete. Samstein patients: {len(samstein)}")


if __name__ == "__main__":
    main()
