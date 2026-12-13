"""Build masked IO trial pool from OT 25.12 and ClinicalTrials.gov v2. Does not access any predictions."""

from pathlib import Path
import hashlib
import re
import json
import time
import requests
import pandas as pd
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data_raw/r4_io_evidence"
OUT = ROOT / "results/tables/r4"
OT = ROOT / "data_raw/drug_perturbation/r3_pharmacology_sources/opentargets_25.12"
CACHE.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
OLD = pd.read_csv(
    ROOT / "docs/r3_io_benchmark_evidence.tsv", sep="\t", keep_default_na=False
)
CUTOFF = "2026-12-12"


def parquet(name, fields):
    files = sorted((OT / name).glob("*.parquet"))
    for path in files:
        info = json.loads(
            path.with_suffix(".parquet.source.json").read_text(encoding="utf-8")
        )
        if hashlib.sha256(path.read_bytes()).hexdigest() != info["sha256"]:
            raise ValueError(path)
    return pq.read_table(files, columns=fields).to_pandas()


def candidate_pool():
    d = parquet(
        "known_drug",
        [
            "drugId",
            "approvedSymbol",
            "prefName",
            "mechanismOfAction",
            "phase",
            "urls",
            "status",
            "label",
            "diseaseId",
        ],
    )
    g = parquet("disease", ["id", "ancestors"])
    cancer = set(g[g.ancestors.map(lambda y: "MONDO_0004992" in y)].id) | {
        "MONDO_0004992"
    }
    clean = d[d.phase.between(1, 4) & d.diseaseId.isin(cancer)].copy()
    clean = (
        clean.assign(
            nct=clean.urls.map(
                lambda urls: [
                    e["url"].rsplit("/", 1)[1]
                    for e in urls
                    if "clinicaltrials.gov/study/NCT" in e["url"]
                ]
            )
        )
        .explode("nct")
        .dropna(subset=["nct", "prefName"])
    )
    ib = clean[clean.approvedSymbol.isin(["PDCD1", "CD274", "CTLA4"])]
    co = clean[clean.nct.isin(ib.nct)].drop_duplicates(
        ["nct", "approvedSymbol", "drugId"]
    )
    new = co[~co.approvedSymbol.isin(OLD.gene)]
    solo = d.groupby("drugId").approvedSymbol.nunique()
    single = new[new.drugId.isin(solo[solo.eq(1)].index)].dropna(
        subset=["approvedSymbol"]
    )
    return single, ib


def fetch(url, params, tag):
    path = CACHE / (tag + ".json")
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    for attempt in range(4):
        try:
            r = requests.get(url, params=params, timeout=(6, 24))
            r.raise_for_status()
            payload = r.json()
            path.write_bytes(r.content)
            path.with_suffix(".url").write_text(r.url, encoding="utf-8")
            time.sleep(0.35)
            return payload
        except (ValueError, requests.RequestException) as exc:
            print(str(exc)[:130], flush=True)
            time.sleep(1 + attempt)
    raise RuntimeError(tag)


def get_ctgov(ids):
    ordered = sorted(set(ids))
    studies = {}
    for i in range(0, len(ordered), 70):
        subset = ordered[i : i + 70]
        param = {
            "filter.ids": ",".join(subset),
            "fields": "NCTId,StudyFirstPostDate,StartDate,OverallStatus,Phase,EnrollmentCount,BriefTitle,InterventionName,InterventionOtherName,ArmGroupLabel,ArmGroupInterventionName,InterventionArmGroupLabel",
            "pageSize": 100,
        }
        tag = "ct_" + hashlib.sha256(param["filter.ids"].encode()).hexdigest()[:16]
        res = fetch("https://clinicaltrials.gov/api/v2/studies", param, tag)
        if res.get("nextPageToken"):
            raise ValueError("Incomplete batch")
        for item in res["studies"]:
            s = item["protocolSection"]
            studies[s["identificationModule"]["nctId"]] = s
    print(
        "Retrieved",
        len(studies),
        "missing",
        sorted(set(ids) - set(studies)),
        flush=True,
    )
    return studies


def normalize(s):
    return re.sub("[^a-z0-9]", "", s.lower())


def matches(protocol, drug):
    result = set()
    for i in protocol.get("armsInterventionsModule", {}).get("interventions", []):
        if "placebo" in i["name"].lower():
            continue
        if any(
            normalize(drug) == normalize(name)
            for name in [i["name"], *i.get("otherNames", [])]
        ):
            result.update(i.get("armGroupLabels", []))
    return result


def build():
    s, ib = candidate_pool()
    records = get_ctgov(
        set(s.nct) | set(OLD.query("benchmark_group=='Pos-Clinical'").pmid_or_nct)
    )
    raw = []
    for nct, protocol in records.items():
        status = protocol["statusModule"]
        design = protocol.get("designModule", {})
        date = status["studyFirstPostDateStruct"]["date"]
        raw.append(
            dict(
                nct=nct,
                date=date,
                trial_status=status["overallStatus"],
                start=status.get("startDateStruct", {}).get("date", ""),
                enrolled=design.get("enrollmentInfo", {}).get("count", 0),
                trial_phase="/".join(design.get("phases", [])),
                title=protocol["identificationModule"]["briefTitle"],
            )
        )
    trials = pd.DataFrame(raw)
    audit = []
    for r in s.itertuples():
        protocol = records.get(r.nct, {})
        agents = ib.loc[ib.nct.eq(r.nct), "prefName"].unique()
        arms = matches(protocol, r.prefName)
        for agent in sorted(agents):
            if agent == r.prefName:
                continue
            both = arms & matches(protocol, agent)
            audit.append(
                dict(
                    nct=r.nct,
                    gene=r.approvedSymbol,
                    drug=r.prefName,
                    drug_id=r.drugId,
                    ot_action=r.mechanismOfAction,
                    icb=agent,
                    same_arm=bool(both),
                    matched_arm=" | ".join(sorted(both)),
                    disease=r.label,
                )
            )
    x = pd.DataFrame(audit).merge(trials, how="left", on="nct")
    x["eligible"] = (
        x.same_arm
        & x.trial_phase.fillna("").str.contains("PHASE[1234]")
        & x.trial_status.ne("WITHDRAWN")
        & x.enrolled.gt(0)
        & x.start.le(CUTOFF)
        & x.date.le(CUTOFF)
        & x.start.ne("")
        & x.trial_status.ne("NOT_YET_RECRUITING")
    )
    x.sort_values(["gene", "date", "nct", "drug", "icb"]).to_csv(
        OUT / "clinical_trial_audit.csv", index=False
    )
    trials.to_csv(CACHE / "trials.csv", index=False)
    print(x.groupby("eligible").gene.nunique(), flush=True)


if __name__ == "__main__":
    build()
