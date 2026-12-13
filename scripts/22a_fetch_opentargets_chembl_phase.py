"""Acquire versioned deployment pharmacology without reading benchmark labels."""

import argparse
import hashlib
import json
import time
import xml.etree.ElementTree as ET
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_raw/drug_perturbation"
CACHE = RAW / "r3_pharmacology_sources"
OT_RELEASE = "25.12"
OT_CANCER = "MONDO_0004992"
OT_S3 = "https://open-targets-public-data-releases.s3.amazonaws.com/"
OT_FTP = "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/"
ARCHIVE_DIR = OT_FTP + "24.06/input/chembl-inputs/"
C34_MECHANISM = ARCHIVE_DIR + "chembl_34_mechanism.jsonl"
C34_INDICATION = ARCHIVE_DIR + "chembl_34_drug_indication.jsonl"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data/"
C37 = "ChEMBL_37"
CLINICAL = ("Approved Drug", "Advanced Clinical", "Phase 1 Clinical")
TRACTABILITY = {
    "SM": CLINICAL + ("Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket",
                      "Med-Quality Pocket", "Druggable Family"),
    "AB": CLINICAL + ("UniProt loc high conf", "GO CC high conf", "UniProt loc med conf",
                      "UniProt SigP or TMHMM", "GO CC med conf", "Human Protein Atlas loc"),
    "PR": CLINICAL + ("Literature", "UniProt Ubiquitination", "Database Ubiquitination",
                      "Half-life Data", "Small Molecule Binder"),
    "OC": CLINICAL,
}
BUCKETS = {(modality, label): index for modality, labels in TRACTABILITY.items()
           for index, label in enumerate(labels, start=1)}
INHIBITORY = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "ALLOSTERIC ANTAGONIST",
              "NEGATIVE ALLOSTERIC MODULATOR", "DEGRADER"}
UNSUITABLE_DRUGS = {"CHEMBL1431", "CHEMBL25"}


def fetch(url, path, *, alternatives=(), expected_bytes=None):
    """Cache complete payloads with resolved URLs and SHA-256 receipts."""
    receipt = path.with_suffix(path.suffix + ".source.json")
    if path.is_file() and receipt.is_file():
        info = json.loads(receipt.read_text(encoding="utf-8"))
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != info["sha256"] or info["requested_url"] != url:
            raise ValueError(f"Cached source integrity mismatch: {path}")
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    attempted = []
    for candidate in (url, *alternatives) * 2:
        try:
            response = requests.get(candidate, timeout=(6, 45))
            response.raise_for_status()
            payload = response.content
            if expected_bytes is not None and len(payload) != expected_bytes:
                raise ValueError(f"Expected {expected_bytes} bytes, got {len(payload)}")
            if not payload:
                raise ValueError("Empty response")
            if path.suffix == ".parquet" and (payload[:4] != b"PAR1" or payload[-4:] != b"PAR1"):
                raise ValueError("Response is missing the Parquet magic bytes")
            if path.suffix == ".json":
                json.loads(payload)
        except (requests.RequestException, ValueError) as exc:
            attempted.append(f"{candidate}: {exc}")
            time.sleep(0.1)
            continue
        temp = path.with_suffix(path.suffix + ".tmp")
        temp.write_bytes(payload)
        temp.replace(path)
        info = dict(requested_url=url, fetched_url=response.url, bytes=len(payload),
                    sha256=hashlib.sha256(payload).hexdigest(),
                    retrieved_utc=pd.Timestamp.now(tz="UTC").isoformat())
        receipt.write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        return path
    raise RuntimeError(f"Could not acquire {url}. Last error: {attempted[-1]}")


def ftp(url, path):
    alts = tuple(url + q for q in ("?raw=1", "?C=N;O=A", "?download=1", "?C=S;O=A"))
    return fetch(url, path, alternatives=alts)


def download_ot(dataset):
    prefix = f"platform/{OT_RELEASE}/output/{dataset}/"
    index_url = OT_S3 + "?list-type=2&prefix=" + prefix
    cache = CACHE / "opentargets_25.12" / dataset
    root = ET.parse(fetch(index_url, cache / "index.xml")).getroot()
    if root.findtext("{*}IsTruncated") != "false":
        raise ValueError(f"Unexpected truncated S3 catalogue: {dataset}")
    objects = [(item.findtext("{*}Key"), int(item.findtext("{*}Size")))
               for item in root.findall("{*}Contents") if item.findtext("{*}Key").endswith(".parquet")]
    if not objects:
        raise ValueError(f"Missing Open Targets shards: {dataset}")

    def one(obj):
        key, size = obj
        return fetch(OT_S3 + key, cache / Path(key).name, expected_bytes=size)

    with ThreadPoolExecutor(max_workers=5) as pool:
        return list(pool.map(one, sorted(objects)))


def opentargets_tables():
    source_tables = {dataset: download_ot(dataset) for dataset in ("target", "disease", "known_drug")}
    cancer_ids = set()
    for path in source_tables["disease"]:
        for row in pq.read_table(path, columns=["id", "ancestors"]).to_pylist():
            if row["id"] == OT_CANCER or OT_CANCER in (row["ancestors"] or []):
                cancer_ids.add(row["id"])
    cancer_phase = {}
    for path in source_tables["known_drug"]:
        drug = pd.read_parquet(path, columns=["targetId", "diseaseId", "phase"])
        phases = drug.loc[drug.diseaseId.isin(cancer_ids)].groupby("targetId").phase.max().dropna()
        for target, phase in phases.items():
            cancer_phase[target] = max(cancer_phase.get(target, 0), phase)
    if OT_CANCER not in cancer_ids or not cancer_phase:
        raise ValueError(f"No known-drug phases for the {OT_CANCER} cancer branch")

    rows, accession_map = [], defaultdict(set)
    for path in source_tables["target"]:
        columns = ["id", "approvedSymbol", "proteinIds", "tractability"]
        for record in pq.read_table(path, columns=columns).to_pylist():
            gene, target = record["approvedSymbol"].upper(), record["id"]
            for item in record["proteinIds"] or []:
                if item["source"] == "uniprot_swissprot":
                    accession_map[item["id"]].add(gene)
            for item in record["tractability"] or []:
                modality, label = item["modality"], item["id"]
                rows.append(dict(gene=gene, ensembl_id=target, modality=modality, tractability_id=label,
                                 bucket=BUCKETS[(modality, label)], supported=item["value"],
                                 oncology_max_phase=cancer_phase.get(target),
                                 source_release=OT_RELEASE))
    columns = ["gene", "ensembl_id", "modality", "bucket", "tractability_id"]
    tractability = pd.DataFrame(rows).sort_values(columns)
    return tractability, accession_map


def archive_indication_phase(path):
    phases = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if row["max_phase_for_ind"] is None:
                continue
            phase = float(row["max_phase_for_ind"])
            if not 1 <= phase <= 4:
                continue
            aliases = row.get("_metadata", {}).get("all_molecule_chembl_ids") or []
            for molecule in (row["molecule_chembl_id"], *aliases):
                phases[molecule] = max(phases.get(molecule, 0), phase)
    return phases


def chembl_rows(endpoint, *, filters=None):
    """Fetch and freeze paginated official API responses from one expected version."""
    cache = CACHE / C37
    response_key = {"mechanism": "mechanisms", "target": "targets", "molecule": "molecules"}[endpoint]
    keys = filters or [""]

    def page_set(query):
        url = CHEMBL + endpoint + ".json?limit=1000" + query
        result = []
        paging = {}
        while url:
            filename = hashlib.sha256(url.encode()).hexdigest()[:20]
            payload = json.loads(fetch(url, cache / endpoint / f"{filename}.json").read_bytes())
            result.extend(payload[response_key])
            paging = payload["page_meta"]
            next_page = paging["next"]
            url = "https://www.ebi.ac.uk" + next_page if next_page else None
        if len(result) != paging["total_count"]:
            raise ValueError(f"Pagination count mismatch for {endpoint}: {query}")
        return result

    with ThreadPoolExecutor(max_workers=5) as pool:
        return [row for batch in pool.map(page_set, keys) for row in batch]


def local_gene_safety():
    scorecard = ROOT / "results/tables/module1/m1_context_scorecard_master.csv"
    tcell = pd.read_csv(scorecard, usecols=["gene", "Tcell_CRISPRi_Min", "Tcell_SuppressiveTME_Mean"])
    assayed = tcell.Tcell_CRISPRi_Min.notna() | tcell.Tcell_SuppressiveTME_Mean.notna()
    friendly_fire = tcell.Tcell_CRISPRi_Min.le(-2.5) | tcell.Tcell_SuppressiveTME_Mean.le(-1.8)
    depmap = pd.read_csv(ROOT / "data_raw/crispr_depmap/CRISPRGeneEffect_26Q3.csv", index_col=0)
    depmap.columns = depmap.columns.str.split(" (", regex=False).str[0].str.strip().str.upper()
    median_2d = depmap.T.groupby(level=0).median().median(axis=1)
    organoid = pd.read_csv(ROOT / "data_raw/crispr_organoid/organoids_vs_2d_gene_dependency_tests_full.csv",
                          usecols=["Dependency", "OrganoidsMean"])
    organoid["gene"] = organoid.Dependency.str.split(" (", regex=False).str[0].str.strip().str.upper()
    median_3d = organoid.groupby("gene").OrganoidsMean.median()
    known = set(median_2d.dropna().index) & set(tcell.loc[assayed, "gene"])
    blocked = (set(median_2d.index[median_2d.le(-0.6)]) | set(median_3d.index[median_3d.le(-0.6)])
               | set(tcell.loc[friendly_fire, "gene"]))
    return known, blocked


def resolve_target(record, accession_map):
    taxon = record.get("tax_id")
    if taxon is not None and str(taxon) != "9606":
        return set(), "nonhuman"
    genes = set()
    for component in record.get("target_components") or []:
        options = accession_map.get(component.get("accession"), set())
        if len(options) != 1:
            return set(), "unmapped"
        genes.update(options)
    if not genes:
        return set(), "unmapped"
    return genes, "mapped"


def selective_rows(archived, phases, molecules, direct, targets, accession_map, known, blocked):
    indexed = defaultdict(list)
    for row in direct:
        key = (row["molecule_chembl_id"], row["target_chembl_id"], row["action_type"])
        indexed[key].append(row)
    by_parent = defaultdict(list)
    for row in archived:
        parent = row.get("parent_molecule_chembl_id") or row["molecule_chembl_id"]
        by_parent[parent].append(row)
    out, audit = [], []
    for parent, associations in sorted(by_parent.items()):
        mol = molecules.get(parent)
        if not mol:
            continue
        phase = phases.get(parent)
        if phase is None or mol["withdrawn_flag"]:
            continue
        name = mol["pref_name"] or parent
        if parent in UNSUITABLE_DRUGS or name.upper().startswith(("METFORMIN", "ASPIRIN", "LITHIUM")):
            audit.append(dict(molecule_chembl_id=parent, drug_name=name, exclusion="prespecified_miscellaneous"))
            continue
        all_targets, nominees = set(), set()
        unresolved = False
        for row in associations:
            tid, action = row["target_chembl_id"], row["action_type"]
            key = (row["molecule_chembl_id"], tid, action)
            current = indexed[key]
            if current and all(item["direct_interaction"] == 0 for item in current):
                continue
            if not tid:
                unresolved = True
                continue
            target = targets.get(tid)
            if target is None:
                unresolved = True
                continue
            genes, status = resolve_target(target, accession_map)
            if status == "nonhuman":
                continue
            if status == "unmapped":
                unresolved = True
                continue
            all_targets.update(genes)
            explicitly_direct = any(item["direct_interaction"] == 1 and item["molecular_mechanism"] == 1
                                    for item in current)
            if (explicitly_direct and action in INHIBITORY and target["target_type"] == "SINGLE PROTEIN"
                    and len(genes) == 1):
                nominees.add((next(iter(genes)), action, tid))
        if unresolved or len(all_targets) > 5:
            reason = "unresolved_target" if unresolved else "more_than_five_targets"
            audit.append(dict(molecule_chembl_id=parent, drug_name=name, exclusion=reason))
            continue
        for gene, action, tid in sorted(nominees):
            others = all_targets - {gene}
            if others - known or others & blocked:
                audit.append(dict(molecule_chembl_id=parent, drug_name=name,
                                  exclusion="unsafe_or_unassessed_cotarget", nominated_gene=gene))
                continue
            out.append(dict(gene=gene, molecule_chembl_id=parent, drug_name=name, max_phase=phase,
                            drug_type=mol["molecule_type"], action_type=action, target_chembl_id=tid,
                            cotarget_count=len(all_targets), all_targets="|".join(sorted(all_targets)),
                            source_release="ChEMBL_34", direct_validation_release=C37))
    return pd.DataFrame(out), pd.DataFrame(audit)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--opentargets-only", action="store_true", help="Build only the Open Targets snapshot")
    args = parser.parse_args(argv)
    tractability, accessions = opentargets_tables()
    tractability.to_parquet(RAW / "opentargets_tractability.parquet", index=False)
    print(f"Open Targets {OT_RELEASE}: {tractability.gene.nunique()} genes, "
          f"{tractability.supported.sum()} supported assessments", flush=True)
    if args.opentargets_only:
        return
    cache = CACHE / "chembl34_ot24.06"
    phase_path = ftp(C34_INDICATION, cache / "drug_indication.jsonl")
    with ftp(C34_MECHANISM, cache / "mechanism.jsonl").open(encoding="utf-8") as stream:
        archived = [json.loads(line) for line in stream]
    phases = archive_indication_phase(phase_path)
    status = json.loads(fetch(CHEMBL + "status.json", CACHE / C37 / "status.json").read_bytes())
    if status["chembl_db_version"] != C37:
        raise ValueError("Current ChEMBL API version differs from the expected verification release")
    direct = chembl_rows("mechanism")
    parents = {row.get("parent_molecule_chembl_id") or row["molecule_chembl_id"] for row in archived}
    ids = sorted(parents & phases.keys())
    filters = ["&molecule_chembl_id__in=" + ",".join(ids[i:i+60]) for i in range(0, len(ids), 60)]
    filters = [f"{value}&only=molecule_chembl_id,pref_name,molecule_type,withdrawn_flag" for value in filters]
    molecules = {row["molecule_chembl_id"]: row for row in chembl_rows("molecule", filters=filters)}
    eligible = [row for row in archived
                if (row.get("parent_molecule_chembl_id") or row["molecule_chembl_id"]) in molecules]
    tids = sorted({row["target_chembl_id"] for row in eligible if row["target_chembl_id"]})
    filters = ["&target_chembl_id__in=" + ",".join(tids[i:i+70]) for i in range(0, len(tids), 70)]
    targets = {row["target_chembl_id"]: row for row in chembl_rows("target", filters=filters)}
    known, blocked = local_gene_safety()
    output, audit = selective_rows(eligible, phases, molecules, direct, targets, accessions, known, blocked)
    if output.empty:
        raise ValueError("No selective phase I–IV drug records passed verification")
    output = output.sort_values(["gene", "max_phase", "molecule_chembl_id", "action_type"],
                                ascending=[True, False, True, True])
    output.to_csv(RAW / "chembl_phase1_4_selective.csv", index=False)
    audit.to_csv(CACHE / "chembl_selectivity_exclusions.csv", index=False)
    print(f"ChEMBL34: {len(output)} approved/clinical selective gene–drug–action records, "
          f"{output.gene.nunique()} genes, {output.molecule_chembl_id.nunique()} molecules", flush=True)


if __name__ == "__main__":
    main()
