"""Describe registry records linked to fixed Top-25 roadmap and T-cell harm groups."""

import argparse
import re
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from immune_audit_common import ROOT

OUT = ROOT / "results/tables/r3_translational"
OT = ROOT / "data_raw/drug_perturbation/r3_pharmacology_sources/opentargets_25.12"
API = "https://clinicaltrials.gov/api/v2/studies"
CANCER = "MONDO_0004992"


def read_shards(folder, columns):
    return pd.concat([pd.read_parquet(shard, columns=columns) for shard in sorted((OT / folder).glob("*.parquet"))],
                     ignore_index=True)


def drug_links(genes):
    disease = read_shards("disease", ["id", "ancestors"])
    cancer = set(disease.loc[disease.ancestors.map(lambda a: a is not None and CANCER in a), "id"]) | {CANCER}
    columns = ["approvedSymbol", "diseaseId", "drugId", "prefName", "mechanismOfAction", "phase", "urls"]
    data = read_shards("known_drug", columns).rename(columns={"approvedSymbol": "gene"})
    data = data[data.gene.isin(genes) & data.diseaseId.isin(cancer)]
    links = []
    for row in data.itertuples(index=False):
        linked = {nct for source in row.urls if source and "clinicaltrials.gov" in str(source.get("url", ""))
                  for nct in re.findall(r"\bNCT\d{8}\b", source["url"], flags=re.I)} if row.urls is not None else set()
        for nct in linked:
            links.append(dict(gene=row.gene, nct=nct.upper(), drug_id=row.drugId, drug_name=row.prefName,
                              mechanism=row.mechanismOfAction))
    return pd.DataFrame(links, columns=["gene", "nct", "drug_id", "drug_name", "mechanism"]).drop_duplicates()


def fetch_trial(nct):
    url = f"{API}/{nct}"
    try:
        with requests.Session() as session:
            session.mount("https://", HTTPAdapter(max_retries=Retry(total=3, backoff_factor=.75,
                                                                     status_forcelist=(429, 502, 503, 504))))
            reply = session.get(url, params={"fields": "OverallStatus,WhyStopped,Phase,StudyType"}, timeout=10)
            reply.raise_for_status()
            values = reply.json()["protocolSection"]
        status = values.get("statusModule", {})
        design = values.get("designModule", {})
        return dict(nct=nct, registry_status=status.get("overallStatus"), stopped_reason=status.get("whyStopped"),
                    phases="|".join(design.get("phases", [])), study_type=design.get("studyType"),
                    source_url=f"https://clinicaltrials.gov/study/{nct}", registry_lookup="OK")
    except (requests.RequestException, ValueError, KeyError) as exc:
        return dict(nct=nct, registry_lookup=f"Unavailable: {type(exc).__name__}")


def main(date):
    tier1a = pd.read_csv(OUT / "t2_tier1a_drug_roadmap.csv").head(25).gene
    score = pd.read_csv(OUT / "t2_translatable_scorecard_master.csv").sort_values("gene")
    harm = score[score.tcell_gate.eq("Tcell_FriendlyFire")].copy()
    harm["ungated_score"] = .7 * harm.S_tum + .2 * harm.S_tcell + .1 * harm.S_sc
    tier3 = harm.nlargest(25, "ungated_score", keep="first").gene
    groups = pd.concat([tier1a.to_frame().assign(group="Tier1A_top25"),
                        tier3.to_frame().assign(group="Tier3_Tcell_FriendlyFire_top25")], ignore_index=True)
    lookup = drug_links(groups.gene)
    data = groups.merge(lookup, on="gene", how="left")
    ids = sorted(lookup.nct.unique())
    with ThreadPoolExecutor(max_workers=5) as executor:
        responses = list(executor.map(fetch_trial, ids))
    if responses:
        data = data.merge(pd.DataFrame(responses), on="nct", how="left", validate="many_to_one")
    data.assign(registry_checked_on=date, opentargets_release="25.12").to_csv(
        OUT / "t3c_clinical_trial_audit.csv", index=False, encoding="utf-8-sig")
    print(data.groupby("group").agg(n_genes=("gene", "nunique"), n_studies=("nct", "nunique")).to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", required=True)
    main(parser.parse_args().date)
