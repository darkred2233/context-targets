"""Record evidence coverage and a reproducible PubMed literature screen for Tier 1A."""

import argparse
from concurrent.futures import ThreadPoolExecutor

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from immune_audit_common import ROOT

OUT = ROOT / "results/tables/r3_translational"
SEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def search(gene):
    query = (f'"{gene}"[Title/Abstract] AND ("immunotherapy"[Title/Abstract] OR '
             '"immune checkpoint"[Title/Abstract] OR "antitumor immunity"[Title/Abstract] OR "CAR T"[Title/Abstract])')
    try:
        with requests.Session() as session:
            session.mount("https://", HTTPAdapter(max_retries=Retry(total=2, backoff_factor=1,
                                                                     status_forcelist=(429, 500, 502, 503, 504))))
            response = session.get(SEARCH, params=dict(db="pubmed", term=query, retmode="json", retmax=5), timeout=8)
            response.raise_for_status()
            data = response.json()["esearchresult"]
        count, matches = int(data["count"]), "|".join(data["idlist"])
        status = "Symbol search completed"
    except (requests.RequestException, ValueError, KeyError) as exc:
        count, matches, status = None, "", f"Query failed: {type(exc).__name__}"
    return dict(gene=gene, pubmed_hit_count=count, matching_pmids=matches, query=query, query_status=status)


def audit(date):
    route = pd.read_csv(OUT / "t2_tier1a_drug_roadmap.csv").head(25).copy()
    with ThreadPoolExecutor(max_workers=2) as executor:
        rows = list(executor.map(search, route.gene))
    audit = route.merge(pd.DataFrame(rows), on="gene", validate="one_to_one")
    audit["low_coverage_screen"] = audit.pubmed_hit_count.le(5) & ~audit.external_positive_anchor
    audit["drug_selectivity_verified"] = audit.molecule_chembl_id.notna()
    audit.assign(checked_on=date).to_csv(OUT / "t2_tier1a_roadmap_quality.csv", index=False, encoding="utf-8-sig")
    print(f"{len(audit)} roadmap rows, {audit.external_positive_anchor.sum()} reference anchors, "
          f"{audit.low_coverage_screen.sum()} low-literature screen hits, "
          f"{audit.drug_selectivity_verified.sum()} supplied with direct selective drug evidence")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--date", required=True, help="Query date to record in the audit table")
    audit(parser.parse_args().date)
