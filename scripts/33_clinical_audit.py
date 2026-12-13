"""R4 public retrospective audit. Fetch once, cache public registry metadata only."""

from pathlib import Path
import json
import hashlib
import re
import requests
import pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.proportion import proportion_confint

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/tables/r4/audit"
DATA = ROOT / "data_raw"
CACHE = DATA / "clinical_icb/r4_registry"
OT = DATA / "drug_perturbation/r3_pharmacology_sources/opentargets_25.12"
T3 = ROOT / "results/tables/r3_translational"
for d in [OUT, CACHE]:
    d.mkdir(exist_ok=True, parents=True)
API = "https://clinicaltrials.gov/api/v2/studies"
ICB = "pembrolizumab nivolumab atezolizumab durvalumab ipilimumab avelumab cemiplimab tremelimumab toripalimab tislelizumab sintilimab camrelizumab dostarlimab retifanlimab serplulimab".split()
SEARCH = {
    "query.intr": " OR ".join(ICB),
    "filter.overallStatus": "TERMINATED",
    "fields": "NCTId,BriefTitle,OverallStatus,WhyStopped,Phase,InterventionName,InterventionType,EnrollmentCount,LastUpdatePostDate",
    "countTotal": "true",
    "pageSize": 1000,
}
PATTERN = r"toxic|safet|adverse|tolerab|risk|toxici|DSMB|DMC |death|fatal|mortality|harm|immune.related|safety|clinical hold|hepatitis|adverse|pneumonitis|infections|serious|AE[s]?\b|DLT|side effect|complication|intoler"


def registry():
    params = dict(SEARCH)
    rows = []
    receipt = []
    for i in range(1, 101):
        file = CACHE / f"terminated_{i}.json"
        if not file.exists():
            response = requests.get(API, params=params, timeout=45)
            response.raise_for_status()
            file.write_bytes(response.content)
        data = json.loads(file.read_bytes())
        if i == 1:
            total = data["totalCount"]
        receipt.append(
            dict(
                page=i,
                sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                n=len(data["studies"]),
            )
        )
        for study in data["studies"]:
            x = study["protocolSection"]
            status = x["statusModule"]
            rec = x["identificationModule"]
            design = x.get("designModule", {})
            nct = rec["nctId"]
            ints = x.get("armsInterventionsModule", {}).get("interventions", [])
            reason = status.get("whyStopped", "")
            drugs = [
                a["name"]
                for a in ints
                if a.get("type") in {"DRUG", "BIOLOGICAL", "COMBINATION_PRODUCT"}
            ]
            rows.append(
                dict(
                    nct=nct,
                    title=rec.get("briefTitle"),
                    reason=reason,
                    drugs="|".join(drugs),
                    n=design.get("enrollmentInfo", {}).get("count"),
                    phase="|".join(design.get("phases", [])),
                    updated=status.get("lastUpdatePostDateStruct", {}).get("date"),
                    screen=bool(re.search(PATTERN, reason, re.I)),
                    url="https://clinicaltrials.gov/study/" + nct,
                )
            )
        if not data.get("nextPageToken"):
            break
        params["pageToken"] = data["nextPageToken"]
    df = pd.DataFrame(rows)
    assert len(df) == df.nct.nunique() == total
    df.to_csv(OUT / "registry.csv", index=False)
    (OUT / "search.json").write_text(
        json.dumps(
            dict(api=API, parameters=SEARCH, pages=receipt, terms=PATTERN), indent=2
        ),
        encoding="utf8",
    )
    return df


# Hand adjudication reads only trial evidence. Missing drug-target mappings remain unassessed.
# nct | category | drug class | partner small molecules | paper PMID | evidence code
EVIDENCE = """04610658|toxicity|cytotoxic|LURBINECTEDIN||DLT
04921358|safety|targeted|SITRAVATINIB||safety_risk_and_unfavorable_benefit
04926324|toxicity|targeted|NIRAPARIB||phase1_radiation_combination
04139317|toxicity|targeted|CAPMATINIB||poor_tolerability_vs_pembrolizumab
03781960|safety|targeted|ABEMACICLIB||sponsor_letter
04793399|toxicity|targeted|BOSUTINIB||two_DLT
03225547|toxicity|targeted|MIFEPRISTONE||rash
06351332|safety|mixed|AZENOSERTIB+CARBOPLATIN||prior_SAE_concern
01400451|toxicity|targeted|VEMURAFENIB||DLT
03938337|safety|targeted|ABEMACICLIB||pulmonary_toxicity_sponsor_report_not_one_patient_attribution
03381118|toxicity|cytotoxic|CYTARABINE||unexpected_toxicity
02906332|safety|modulator|LENALIDOMIDE||regulatory_hold
03023527|safety|modulator|POMALIDOMIDE||safety_unspecified
03344172|toxicity|mixed|GEMCITABINE+PACLITAXEL+HYDROXYCHLOROQUINE||suspected_treatment_SAE
02818023|toxicity|targeted|VEMURAFENIB+COBIMETINIB||high_toxicity
04287894|toxicity|cytotoxic|PEMETREXED+CISPLATIN||sequential_regimen
02987998|toxicity|cytotoxic|CISPLATIN+ETOPOSIDE||toxicity_and_timeline
04159896|toxicity|targeted|ESK981||CVA
03854032|safety|targeted|LINRODOSTAT||sponsor_toxicity_concern
02997332|toxicity|cytotoxic|DOCETAXEL+CISPLATIN+FLUOROURACIL||treatment_toxicity
04404140|toxicity|mixed|IPATASERTIB+DOCETAXEL||multiple_toxicity_modifications
04214418|toxicity|targeted|COBIMETINIB+HYDROXYCHLOROQUINE||toxicity_and_lack_of_efficacy
03713944|toxicity|cytotoxic|CARBOPLATIN+PEMETREXED||thromboembolic_events
01988077|toxicity|cytotoxic|CYCLOPHOSPHAMIDE||cell_therapy_conditioning_toxicity
03333746|safety|modulator|LENALIDOMIDE||regulatory_recommendation
02576977|safety|modulator|POMALIDOMIDE|31327687|KEYNOTE183_publication_halt_vs_business_registry
02579863|safety|modulator|LENALIDOMIDE|31327689|KEYNOTE185_publication_halt_vs_business_registry
02834247|efficacy|targeted|MIVAVOTINIB||insufficient_efficacy
02880371|efficacy|targeted|ARRY-382||insufficient_efficacy
02752074|efficacy|targeted|EPACADOSTAT|31221619|ECHO301_no_PFS_or_OS_benefit
03713593|efficacy|targeted|LENVATINIB|38039993|LEAP002_failed_prespecified_thresholds
03829332|efficacy|targeted|LENVATINIB|38159809|LEAP007_no_OS_benefit
03820986|efficacy|targeted|LENVATINIB|40885529|LEAP003_no_OS_benefit
02853331|positive|targeted|AXITINIB|30779529|KEYNOTE426_OS_PFS
02684006|positive|targeted|AXITINIB|30779531|JAVELIN_Renal101_PFS
02811861|positive|targeted|LENVATINIB|38227898|CLEAR_OS_PFS
03517449|positive|targeted|LENVATINIB|41714113|KEYNOTE775_OS_PFS
03141177|positive|targeted|CABOZANTINIB|38642472|CheckMate9ER_OS_PFS
02908672|positive|targeted|VEMURAFENIB+COBIMETINIB|32534646|IMspire150_PFS
03764293|positive|targeted|RIVOCERANIB|37499670|CARES310_OS_PFS
02578680|positive|cytotoxic|PEMETREXED+CARBOPLATIN+CISPLATIN|29658856|KEYNOTE189_OS_PFS
02775435|positive|cytotoxic|PACLITAXEL+CARBOPLATIN|30280635|KEYNOTE407_OS_PFS
02763579|positive|cytotoxic|ETOPOSIDE+CARBOPLATIN|30280641|IMpower133_OS_PFS
02358031|positive|cytotoxic|FLUOROURACIL+CARBOPLATIN+CISPLATIN|31679945|KEYNOTE048_OS
03581786|positive|cytotoxic|GEMCITABINE+CISPLATIN|38015220|JUPITER02_OS_PFS"""


def curated():
    rows = []
    for line in EVIDENCE.splitlines():
        n, g, t, d, p, why = line.split("|")
        rows.append(
            dict(
                nct="NCT" + n,
                outcome=g,
                modality=t,
                partners=d,
                paper=("https://pubmed.ncbi.nlm.nih.gov/" + p + "/" if p else ""),
                rationale=why,
            )
        )
    return pd.DataFrame(rows)


def published_metadata(df):
    rows = []
    for nct in df.nct:
        path = CACHE / (nct + ".json")
        if not path.exists():
            r = requests.get(
                API + "/" + nct, params={"fields": SEARCH["fields"]}, timeout=20
            )
            r.raise_for_status()
            path.write_bytes(r.content)
        r = json.loads(path.read_bytes())["protocolSection"]
        assert nct == r["identificationModule"]["nctId"]
        rows.append(
            dict(
                nct=nct,
                title=r["identificationModule"]["briefTitle"],
                updated=r["statusModule"]["lastUpdatePostDateStruct"]["date"],
                n=r["designModule"]["enrollmentInfo"]["count"],
                phase="|".join(r["designModule"]["phases"]),
                reason=r["statusModule"].get("whyStopped", ""),
                url="https://clinicaltrials.gov/study/" + nct,
                publication_registry_sha=hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
    return pd.DataFrame(rows)


def safety_sets():
    m = pd.read_csv(
        ROOT / "results/tables/module1/m1_context_scorecard_master.csv",
        index_col="gene",
    )
    gates = pd.read_csv(T3 / "t1b_deployment_gates_master.csv", index_col="gene")
    assert gates.index.is_unique and m.index.is_unique
    fire = m.Tcell_CRISPRi_Min.le(-2.5) | m.Tcell_SuppressiveTME_Mean.le(-1.8)
    covered = m.Tcell_CRISPRi_Min.notna() | m.Tcell_SuppressiveTME_Mean.notna()
    bad = m.depmap_2d_chronos_med.le(-0.6) | m.organoid_3d_chronos_mean.le(-0.6)
    return (
        gates,
        set(gates.index[gates.tumor_max_z.ge(2.5)]),
        set(m.index[fire]),
        set(m.index[covered]),
        set(m.index[bad]),
    )


def trials(reg, gates, tumor, fire, tcovered, bad):
    cases = curated()
    assert cases.nct.is_unique
    extra = published_metadata(cases[cases.paper.ne("")])
    base = pd.concat([reg[~reg.nct.isin(extra.nct)], extra], ignore_index=True)
    cases = cases.merge(base, on="nct", how="left", validate="1:1")
    assert cases.title.notna().all()
    cases["registry_match"] = cases.nct.isin(reg.nct)
    cases["registry_keyword"] = cases.nct.map(reg.set_index("nct").screen).eq(True)
    cols = ["approvedSymbol", "prefName", "mechanismOfAction", "drugId"]
    shards = sorted((OT / "known_drug").glob("*.parquet"))
    ot = pd.concat((pd.read_parquet(f, columns=cols) for f in shards)).drop_duplicates()
    files = [
        *shards,
        T3 / "t1b_deployment_gates_master.csv",
        T3 / "t1b_external_target_ledger.csv",
        ROOT / "results/tables/module1/m1_context_scorecard_master.csv",
        DATA / "clinical_icb/somatic_lof/tmb_mskcc_2018_blind_exposures.parquet",
    ]
    (OUT / "inputs.json").write_text(
        json.dumps(
            {
                f.relative_to(ROOT).as_posix(): hashlib.sha256(
                    f.read_bytes()
                ).hexdigest()
                for f in files
            },
            indent=2,
        ),
        encoding="utf8",
    )
    partners = set(cases.partners.str.split("+", regex=False).explode())
    ot = ot[ot.prefName.isin(partners)].dropna(subset=["approvedSymbol"]).copy()
    ot["release"] = "Open Targets 25.12 known_drug"
    ot.sort_values(cols).to_csv(OUT / "ot_links.csv", index=False)
    targets = ot.groupby("prefName").approvedSymbol.agg(set).to_dict()
    measured = set(gates.index[gates.tumor_max_z.notna()])
    rows = []
    for partners in cases.partners:
        agents = partners.split("+")
        linked = [targets.get(p, set()) for p in agents]
        genes = set().union(*linked)
        combo = set().union(*(s for s in linked if len(s) > 1))
        rows.append(
            dict(
                n_target=len(genes),
                n_tumor_measured=len(genes & measured),
                n_T_measured=len(genes & tcovered),
                n_unlinked=sum(not g for g in linked),
                tumor=bool(genes & tumor),
                T=bool(genes & fire),
                coessential=bool(combo & bad),
                co_T=bool(combo & fire),
                any_flag=bool(genes & (tumor | fire) or combo & bad),
                all_mapped=all(linked) and genes.issubset(measured & tcovered),
            )
        )
    z = pd.concat([cases.reset_index(drop=True), pd.DataFrame(rows)], axis=1)
    labels = ["tumor", "T", "coessential", "co_T", "any_flag"]
    z[labels] = z[labels].astype("boolean")
    z.loc[z.n_target.eq(0), labels] = pd.NA
    z = z.drop(columns=["drugs", "screen"])
    z.to_csv(OUT / "trial_ledger.csv", index=False, encoding="utf-8-sig")
    groups = {
        "safety_or_toxicity": ["safety", "toxicity"],
        "toxicity_explicit": ["toxicity"],
        "efficacy": ["efficacy"],
    }
    records = []
    for analysis, subset in {
        "at_least_one_mapped": z[z.n_target.gt(0)],
        "targeted_only": z[z.modality.eq("targeted") & z.n_target.gt(0)],
        "all_genes_measured": z[z.all_mapped],
        "unique_partner_sets": z[z.n_target.gt(0)],
    }.items():
        for name, group in groups.items():
            f = subset[subset.outcome.isin(group)]
            c = subset[subset.outcome.eq("positive")]
            if analysis == "unique_partner_sets":
                f = f.drop_duplicates("partners")
                c = c.drop_duplicates("partners")
            for flag in labels:
                n, m = len(f), len(c)
                a, b = int(f[flag].sum()), int(c[flag].sum())
                if n and m:
                    odds, p = fisher_exact(
                        [[a, n - a], [b, m - b]], alternative="greater"
                    )
                    two = fisher_exact([[a, n - a], [b, m - b]]).pvalue
                    delta = a / n - b / m
                else:
                    odds = p = two = delta = None
                fc = proportion_confint(a, n, method="beta") if n else (None, None)
                pc = proportion_confint(b, m, method="beta") if m else (None, None)
                records.append(
                    dict(
                        case_low=fc[0],
                        case_high=fc[1],
                        positive_low=pc[0],
                        positive_high=pc[1],
                        scope=analysis,
                        cohort=name,
                        flag=flag,
                        case_hits=a,
                        n_cases=n,
                        positive_hits=b,
                        n_positive=m,
                        delta=delta,
                        odds_ratio=odds,
                        p_greater=p,
                        p_two_sided=two,
                    )
                )
    pd.DataFrame(records).to_csv(OUT / "trial_summary.csv", index=False)
    return z


def acquired(gates, tumor):
    old = pd.read_csv(T3 / "t1b_external_target_ledger.csv")
    oldrisk = set(
        old.loc[
            old.risk_subgroup.str.contains("resistance", case=False, na=False), "gene"
        ]
    )
    prior = set(old.gene)
    limited = set("B2M JAK1 JAK2 PTEN".split())
    papers = [
        (
            "27433843",
            "melanoma",
            "paired_clinical",
            "B2M JAK1 JAK2",
            "4 pairs, three loss events; JAK wild-type copy loss",
        ),
        (
            "29025772",
            "NSCLC",
            "paired_clinical",
            "B2M",
            "One acquired homozygous deletion",
        ),
        (
            "31703593",
            "melanoma",
            "paired_clinical",
            "PTEN",
            "ICI case only, clinical recurrent lesion",
        ),
        (
            "38207230",
            "NSCLC",
            "paired_clinical",
            "B2M JAK1 JAK2 STK11 SMARCA4 APC MAP3K1 MAP2K4 KEAP1 MTOR",
            "79 genomic pairs, ungrouped LOF gene names in main results only",
        ),
        (
            "38207230",
            "NSCLC",
            "paired_biallelic",
            "B2M JAK1 STK11 SMARCA4 KEAP1 JAK2",
            "Concurrent deletion and mutation or JAK2 homozygous loss",
        ),
        (
            "PMC12232206",
            "melanoma",
            "candidate_expansion",
            "SEC24C SEC24D",
            "25 pairs incl. earlier four; additional candidates, no double counting",
        ),
    ]
    frame = []
    for ref, cancer, grade, genes, note in papers:
        url = (
            "https://pmc.ncbi.nlm.nih.gov/articles/" + ref + "/"
            if ref.startswith("PMC")
            else "https://pubmed.ncbi.nlm.nih.gov/" + ref + "/"
        )
        for gene in genes.split():
            frame.append(
                dict(
                    gene=gene,
                    cancer=cancer,
                    evidence=grade,
                    note=note,
                    source=url,
                    old_IO=gene in prior,
                )
            )
    ledger = pd.DataFrame(frame)
    ledger.to_csv(OUT / "paired_evidence.csv", index=False)
    groups = {
        "paired_core": set(ledger.loc[ledger.evidence.eq("paired_clinical"), "gene"]),
        "paired_biallelic_NSCLC": set(
            ledger.loc[ledger.evidence.eq("paired_biallelic"), "gene"]
        ),
        "plus_candidates": set(ledger.gene),
        "legacy_15": oldrisk,
        "historical_case_genes": limited,
        "requested_examples_not_all_paired": set(
            "B2M JAK1 JAK2 IFNGR1 IFNGR2 APLNR PTEN CD58 CASP8".split()
        ),
    }
    groups["paired_core_not_in_IO"] = groups["paired_core"] - prior
    groups["paired_plus_grouped_sensitivity"] = groups["paired_core"] | set(
        "NF1 NF2 CDKN2A CDKN2B".split()
    )
    original = set(
        gates.index[
            gates.tumor_gate.isin(["Tumor_Flip_Alarm", "Tumor_Resistance_Only"])
        ]
    )
    measurable = set(gates.index[gates.tumor_max_z.notna()])
    rec = []
    for name, genes in groups.items():
        for method, flags in [("max_z", tumor), ("T1b_union", original)]:
            for scope, den in [("all", genes), ("assayed", genes & measurable)]:
                n = len(den)
                k = len(den & flags)
                ci = proportion_confint(k, n, method="beta") if n else (None, None)
                rec.append(
                    dict(
                        group=name,
                        rule=method,
                        scope=scope,
                        n=n,
                        hits=k,
                        rate=k / n if n else None,
                        lower=ci[0],
                        upper=ci[1],
                        prior_IO=len(den & prior),
                    )
                )
    pd.DataFrame(rec).to_csv(OUT / "paired_recall.csv", index=False)


def burden(gates):
    path = DATA / "clinical_icb/somatic_lof/tmb_mskcc_2018_blind_exposures.parquet"
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "015ec4363f8d0e9406f84408d5db45a686f6bfde5bf0d86c3af282c7f4189b10"
    )
    d = pd.read_parquet(path)
    risk = set(
        gates.index[
            gates.tumor_gate.isin(["Tumor_Flip_Alarm", "Tumor_Resistance_Only"])
        ]
    )
    lof = d.filter(regex="^lof_").rename(columns=lambda s: s[4:])
    lof = lof[sorted(g for g in (set(lof) & risk) if lof[g].notna().any())]
    all_positives = lof.fillna(False).any(axis=1)
    assert (all_positives == d.risk_any).all() and all_positives.sum() == 587
    rows = []
    trio = {"ARID1A", "SETD2", "CREBBP"}
    core = {"B2M", "JAK1", "JAK2"}
    for name, genes in [
        ("any", set(lof)),
        ("trio", trio),
        ("canonical", core),
        ("other_than_trio", set(lof) - trio),
        ("other_than_canonical", set(lof) - core),
    ] + [(g, {g}) for g in sorted(trio | core)]:
        x = lof[sorted(genes)]
        carrier = x.fillna(False).any(axis=1)
        others = lof[sorted(set(lof) - genes)].fillna(False).any(axis=1)
        rows.append(
            dict(
                group=name,
                genes=len(genes),
                callable_any=x.notna().any(axis=1).sum(),
                patients=carrier.sum(),
                only_within_group=(carrier & ~others).sum(),
                also_outside=(carrier & others).sum(),
                n_events=int(x.sum().sum()),
                median_tmb=d.loc[carrier, "TMB_NONSYNONYMOUS"].median(),
                median_tmb_other=d.loc[
                    ~carrier & all_positives, "TMB_NONSYNONYMOUS"
                ].median(),
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "samstein_burden.csv", index=False)


if __name__ == "__main__":
    reg = registry()
    gates, tumor, fire, tcovered, bad = safety_sets()
    trials(reg, gates, tumor, fire, tcovered, bad)
    acquired(gates, tumor)
    burden(gates)
