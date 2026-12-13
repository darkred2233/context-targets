"""Correct same-arm ambiguity without changing the locked assessment labels."""

from importlib import import_module
import pandas as pd
import hashlib

tr = import_module("31a_r4_trials")
OUT, CACHE = tr.OUT, tr.CACHE
panel = pd.read_csv(OUT / "clinical_evidence.csv", dtype=str, keep_default_na=False)
overview = pd.read_csv(OUT / "clinical_trial_audit.csv", keep_default_na=False)
new = panel[panel.group.eq("Pos-Clinical") & panel.origin.eq("new")]
ids = ",".join(new.record_id.unique())
tr.fetch(
    "https://clinicaltrials.gov/api/v2/studies",
    {
        "filter.ids": ids,
        "fields": "NCTId,ArmGroupLabel,ArmGroupDescription",
        "pageSize": 100,
    },
    "adjudication_detail",
)
tr.fetch(
    "https://clinicaltrials.gov/api/v2/studies",
    {
        "filter.ids": "NCT02910700",
        "fields": "NCTId,ArmGroupLabel,ArmGroupDescription",
        "pageSize": 100,
    },
    "adjudication_braf",
)
f = overview[
    (overview.gene == "BRAF")
    & overview.eligible
    & ~overview.nct.isin(["NCT02291289", "NCT03498521"])
].iloc[0]
assert f.nct == "NCT02910700"
d = panel.copy()
b = d.gene.eq("BRAF")
d.loc[
    b,
    [
        "record_id",
        "source",
        "year",
        "label_date",
        "drug",
        "icb",
        "matched_arm",
        "phase",
        "registry_phase",
        "title",
        "direction",
        "notes",
    ],
] = [
    f.nct,
    "https://clinicaltrials.gov/study/" + f.nct,
    str(f.date[:4]),
    f.date,
    f.drug,
    f.icb,
    f.matched_arm,
    "Phase "
    + f.trial_phase.replace("PHASE1", "I")
    .replace("PHASE2", "II")
    .replace("PHASE3", "III"),
    f.trial_phase,
    f.title,
    "Mutant inhibition",
    "Matched dabrafenib-nivolumab arm. Original NCT02291289 was a mutually exclusive group. OT 25.12 "
    + f.drug_id,
]
d.loc[d.gene.eq("PIK3CA"), "notes"] += (
    "; Arm 1c allows optional standard pembrolizumab, exposure unverified"
)
core = [
    "gene",
    "year",
    "group",
    "origin",
    "independent",
    "compartment",
    "temporal",
    "prior_r3",
    "no_prior_signal",
]
assert d.gene.equals(panel.gene) and d[core].drop(columns="year").equals(
    panel[core].drop(columns="year")
)
d.to_csv(OUT / "clinical_evidence_corrected.csv", index=False)
revisions = pd.read_csv(OUT / "clinical_trial_adjudication.csv")
revisions.loc[
    revisions.nct.eq("NCT02291289") & revisions.gene.isin(["BRAF", "EGFR"]),
    ["eligible", "retained"],
] = False
revisions.loc[
    revisions.gene.eq("BRAF")
    & revisions.nct.eq(f.nct)
    & revisions.icb.eq(f.icb)
    & revisions.drug.eq(f.drug),
    "retained",
] = True
assert revisions.retained.sum() == 48
revisions.to_csv(OUT / "clinical_trial_adjudication_corrected.csv", index=False)
print(
    f.trial_phase,
    hashlib.sha256((OUT / "clinical_evidence_corrected.csv").read_bytes()).hexdigest(),
)
with (OUT / "clinical_sources_sha256.csv").open("w", encoding="utf-8") as stream:
    print("path,sha256", file=stream)
    for p in sorted(CACHE.iterdir()):
        if p.is_file():
            print(f"{p.name},{hashlib.sha256(p.read_bytes()).hexdigest()}", file=stream)
