"""Assemble a blinded evidence ledger; no R4 rankings are inputs."""

from importlib import import_module
import pandas as pd
import hashlib

tr = import_module("31a_r4_trials")
pc = import_module("31c_r4_prior")
CLASSES = {
    (
        "Tumor cell",
        "Inhibition",
    ): "ALK AURKA BCL2 BRAF EGFR EPAS1 ERBB2 FGFR2 MET PIK3CA PLK4 SMO XPO1",
    ("Tumor cell", "Mutant inhibition"): "IDH1",
    ("Tumor cell", "Antagonism"): "AR",
    ("Tumor cell", "Degradation"): "ESR1",
    ("Tumor and immune cells", "Inhibition"): "AXL BTK MTOR STAT3",
    ("Tumor cell", "Antibody-drug conjugate"): "DLL3 MSLN CD33",
    ("Tumor and immune cells", "Depletion"): "CD38 MS4A1 SLAMF7",
    ("T cell", "Agonism"): "CD27 ICOS TNFRSF18 TNFRSF4 TNFRSF9",
    ("Myeloid cell", "Agonism"): "CD40 CSF2RA TLR8",
    ("Immune cell", "Agonism"): "TLR3 TLR9",
    ("Immune cell", "Blockade"): "IL4R IL6R SEMA4D",
    ("Extracellular ligand", "Neutralization"): "DKK1 GAS6 IL1B IL6 PCSK9 TNFSF11",
    ("Extracellular matrix", "Inhibition"): "MMP9",
    ("Endothelial cell", "Blockade"): "KDR",
    ("Tumor and endothelial cells", "Blockade"): "EFNB2",
}

ACT = {
    gene: (comp, dr) for (comp, dr), genes in CLASSES.items() for gene in genes.split()
}


def assemble():
    old = tr.OLD
    pm = pd.read_csv(tr.CACHE / "pm_candidates.csv", dtype={"pmid": str}).set_index(
        "pmid"
    )
    trials = pd.read_csv(tr.CACHE / "trials.csv", keep_default_na=False).set_index(
        "nct"
    )
    prior = pd.read_csv(
        tr.OUT / "preclinical_prior_search.csv", keep_default_na=False
    ).set_index("gene")
    rows = []

    def add(g, level, comp, dr, ph, key, indep, note, origin, drug="", icb="", arm=""):
        clinical = level == "Pos-Clinical"
        if clinical:
            citation = "https://clinicaltrials.gov/study/" + key
            record = trials.loc[key]
            year = int(record.date[:4])
            desc = record.title
            when = record.date
        else:
            citation = "https://pubmed.ncbi.nlm.nih.gov/" + key + "/"
            year = int(pm.loc[key, "year"])
            desc = pm.loc[key, "title"]
            when = str(year)
        previous = g in set(old.gene)
        hits = (
            int(prior.loc[g, "prior_hits"]) if not clinical and not previous else None
        )
        rows.append(
            dict(
                gene=g,
                year=year,
                compartment=comp,
                direction=dr,
                phase=ph,
                source=citation,
                independent=indep,
                notes=note,
                group=level,
                origin=origin,
                prior_r3=previous,
                temporal="pre2023"
                if year < 2023
                else "buffer2023"
                if year == 2023
                else "2024plus",
                temporal_scope="trial_first_post_current_arm"
                if clinical
                else "cited_publication",
                prior_hits=hits,
                label_date=when,
                record_id=key,
                drug=drug,
                icb=icb,
                matched_arm=arm,
                registry_phase=record.trial_phase if clinical else "",
                title=desc,
                no_prior_signal=(
                    hits == 0 and year >= 2024 and not previous and indep == "True"
                ),
            )
        )

    for r in old[
        old.benchmark_group.isin(["Pos-Clinical", "Pos-Preclinical"])
    ].itertuples():
        add(
            r.gene,
            r.benchmark_group,
            r.perturbation_compartment,
            r.direction,
            r.clinical_phase,
            r.pmid_or_nct,
            r.independent_of_18_studies,
            r.evidence_note,
            "R3",
        )
    a = pd.read_csv(tr.OUT / "clinical_trial_audit.csv", keep_default_na=False)
    a["in_panel"] = a.gene.isin(ACT)
    a["eligible"] = a.eligible & ~a.nct.eq(
        "NCT03498521"
    )  # basket assignment cannot establish a combination in this record
    b = a[a.in_panel & a.eligible].drop_duplicates("gene")
    assert set(b.gene) == set(ACT), set(ACT) - set(b.gene)
    for r in b.itertuples():
        comp, dr = ACT[r.gene]
        phase = (
            r.trial_phase.replace("PHASE1", "I")
            .replace("PHASE2", "II")
            .replace("PHASE3", "III")
            .replace("PHASE4", "IV")
        )
        # Prospective registry provenance is independent of the 18 datasets.
        # Individual target discovery provenance is not always established.
        note = (
            r.ot_action
            + "; OT 25.12 "
            + r.drug_id
            + "; same registered arm as "
            + r.icb
            + "; study first post may predate arm"
        )
        add(
            r.gene,
            "Pos-Clinical",
            comp,
            dr,
            "Phase " + phase,
            r.nct,
            "Unknown",
            note,
            "new",
            r.drug,
            r.icb,
            r.matched_arm,
        )
    for g, (pmid, dr, note) in pc.PRECLINICAL.items():
        add(
            g,
            "Pos-Preclinical",
            "Tumor cell",
            dr,
            "Preclinical",
            pmid,
            "True",
            note,
            "new",
        )
    d = pd.DataFrame(rows)
    d["prior_hits"] = d.prior_hits.astype("Int64")
    assert not d.duplicated(["gene", "group"]).any()
    assert d[d.origin.eq("new")].prior_r3.sum() == 0
    d.to_csv(tr.OUT / "clinical_evidence.csv", index=False)
    a["retained"] = (
        a.gene.isin(ACT)
        & a.eligible
        & ~a[a.eligible].duplicated("gene").reindex(a.index, fill_value=False)
    )
    a[["nct", "gene", "drug", "icb", "in_panel", "eligible", "retained"]].to_csv(
        tr.OUT / "clinical_trial_adjudication.csv", index=False
    )
    print(d.groupby(["group", "origin", "temporal"]).size())
    print("Prior-negative", d[d.no_prior_signal].gene.tolist())
    print(
        "SHA256",
        hashlib.sha256((tr.OUT / "clinical_evidence.csv").read_bytes()).hexdigest(),
    )
    with (tr.OUT / "clinical_sources_sha256.csv").open("w", encoding="utf-8") as f:
        print("path,sha256", file=f)
        for p in sorted(tr.CACHE.iterdir()):
            if p.is_file():
                print(f"{p.name},{hashlib.sha256(p.read_bytes()).hexdigest()}", file=f)


if __name__ == "__main__":
    assemble()
