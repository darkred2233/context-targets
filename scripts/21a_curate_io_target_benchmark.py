"""Validate and materialize the frozen external IO evidence ledger."""

import argparse
import csv
import hashlib
import re
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "docs/r3_io_benchmark_evidence.tsv"
OUTPUT = ROOT / "data_raw/reference/io_target_benchmark_v1.csv"
GROUPS = ("Pos-Clinical", "Pos-Preclinical", "Neg-Risk")
PHASES = {"Phase I", "Phase I/II", "Phase II", "Phase II/III", "Phase III", "Phase IV", "Approved"}
CORE_PMIDS = {
    "36548402", "35418687", "36253520", "32968282", "33328249", "39298484",
    "35688159", "31452512", "31509742", "34253920", "35370290", "35338135",
    "33589527", "32001516", "31830245", "31303383", "29301958", "28783722",
}
SOURCE_FIELDS = (
    "gene", "benchmark_group", "risk_subgroup", "clinical_phase", "modality", "pmid_or_nct",
    "independent_of_18_studies", "discovery_origin", "perturbation_compartment", "direction",
    "mechanism", "t_cell_dependency", "evidence_note", "supporting_source_url",
)
OUTPUT_FIELDS = (
    *SOURCE_FIELDS[:3], "source_db", *SOURCE_FIELDS[3:-2], "source_url", *SOURCE_FIELDS[-2:],
)


def load_source(path):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != SOURCE_FIELDS:
            raise ValueError("Unexpected IO benchmark ledger columns")
        rows = list(reader)
    seen = set()
    for index, row in enumerate(rows, start=2):
        required = set(SOURCE_FIELDS) - {"risk_subgroup", "supporting_source_url"}
        if None in row or any(not row[field] for field in required):
            raise ValueError(f"Missing or unexpected field on line {index}")
        group = row["benchmark_group"]
        source_id = row["pmid_or_nct"]
        independence = row["independent_of_18_studies"]
        key = (row["gene"], group, source_id)
        if key in seen or group not in GROUPS or not re.fullmatch(r"[A-Z0-9][A-Z0-9.-]*", row["gene"]):
            raise ValueError(f"Duplicate evidence or unrecognized gene/group on line {index}")
        seen.add(key)
        if independence not in {"True", "False", "Unknown"}:
            raise ValueError(f"Unrecognized independence annotation on line {index}")
        if source_id in CORE_PMIDS and independence != "False":
            raise ValueError(f"Core source requires a nonindependent annotation on line {index}")
        if group == "Pos-Clinical":
            if not re.fullmatch(r"NCT\d{8}", source_id) or row["clinical_phase"] not in PHASES:
                raise ValueError(f"Clinical record requires NCT and clinical phase on line {index}")
            row["source_db"] = "ClinicalTrials.gov"
            row["source_url"] = f"https://clinicaltrials.gov/study/{source_id}"
        else:
            if not re.fullmatch(r"[1-9]\d{5,8}", source_id):
                raise ValueError(f"Evidence requires a PubMed ID on line {index}")
            row["source_db"] = "PubMed"
            row["source_url"] = f"https://pubmed.ncbi.nlm.nih.gov/{source_id}/"
        if bool(row["risk_subgroup"]) != (group == "Neg-Risk"):
            raise ValueError(f"Risk subgroup conflicts with benchmark group on line {index}")
    if {row["benchmark_group"] for row in rows} != set(GROUPS):
        raise ValueError("All three benchmark groups must have evidence")
    return sorted(rows, key=lambda row: (GROUPS.index(row["benchmark_group"]), row["gene"], row["pmid_or_nct"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    rows = load_source(args.source)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    counts = Counter(group for group, _ in {(r["benchmark_group"], r["gene"]) for r in rows})
    independent = Counter(group for group, _ in {
        (r["benchmark_group"], r["gene"]) for r in rows if r["independent_of_18_studies"] == "True"
    })
    for group in GROUPS:
        print(f"{group}: {counts[group]} genes, {independent[group]} with independent evidence")
    print(f"{args.output}: SHA-256 {hashlib.sha256(args.output.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
