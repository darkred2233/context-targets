"""Join the public Samstein survival outcome only after the T3 protocol freezes."""

import argparse
import hashlib
import tarfile
import warnings
from importlib import import_module

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError, ConvergenceWarning
from scipy.stats import false_discovery_control, norm

from immune_audit_common import ROOT

t1b = import_module("21b_t1_orthogonal_gate_seal")
RAW = ROOT / "data_raw/clinical_icb/somatic_lof"
FILES = ("docs/R3_T3_预注册.md", "docs/R3_T3_输入指纹.txt", "scripts/23_t3a_clinical_lof_validation.py")
ARCHIVE = RAW / "tmb_mskcc_2018.tar.gz"
INPUT = RAW / "tmb_mskcc_2018_blind_exposures.parquet"
OUT = t1b.OUT


def verify_inputs():
    for line in (ROOT / FILES[1]).read_text(encoding="utf-8").splitlines():
        expected, path = line.split("  ", maxsplit=1)
        with (ROOT / path).open("rb") as handle:
            actual = hashlib.file_digest(handle, "sha256").hexdigest()
        if actual != expected:
            raise ValueError(f"Frozen clinical input hash differs: {path}")


def samstein_outcomes():
    with tarfile.open(ARCHIVE) as archive:
        names = [name for name in archive.getnames() if name.endswith("/data_clinical_patient.txt")]
        if len(names) != 1:
            raise ValueError("Samstein archive must contain exactly one patient clinical table")
        outcomes = pd.read_csv(archive.extractfile(names[0]), sep="\t", comment="#",
                               usecols=["PATIENT_ID", "OS_MONTHS", "OS_STATUS"], dtype={"PATIENT_ID": str})
    codes = {"0:LIVING": 0, "1:DECEASED": 1}
    if not set(outcomes.OS_STATUS.dropna()).issubset(codes):
        raise ValueError("Unsupported OS event code in Samstein archive")
    outcomes["event"] = outcomes.OS_STATUS.map(codes)
    outcomes["time"] = pd.to_numeric(outcomes.OS_MONTHS, errors="coerce")
    if outcomes.time.lt(0).any():
        raise ValueError("Negative survival duration in Samstein archive")
    return outcomes[["PATIENT_ID", "time", "event"]]


def fit_cox(data, exposure, *, adjust_panel=False):
    categorical = ["SEX", "DRUG_TYPE"] + (["mutation_panel"] if adjust_panel else [])
    cols = ["time", "event", "CANCER_TYPE", "AGE_AT_SEQ_REPORT", "log_tmb", *categorical, exposure]
    frame = data[cols].dropna().copy()
    frame[exposure] = frame[exposure].astype(int)
    result = dict(exposure=exposure, adjustment="With_panel" if adjust_panel else "Primary",
                  n=len(frame), n_exposure_missing=int(data[exposure].isna().sum()), n_events=int(frame.event.sum()),
                  n_carriers=int(frame[exposure].sum()), n_carrier_events=int(frame.loc[frame[exposure].eq(1), "event"].sum()),
                  n_cancer_strata=frame.CANCER_TYPE.nunique())
    if frame[exposure].nunique() < 2:
        return dict(**result, status="Exposure lacks variation")
    frame = pd.get_dummies(frame, columns=categorical, drop_first=True, dtype=float)
    try:
        with warnings.catch_warnings(record=True) as fit_warnings:
            warnings.simplefilter("always", ConvergenceWarning)
            model = CoxPHFitter().fit(frame, duration_col="time", event_col="event", strata="CANCER_TYPE")
    except (ConvergenceError, FloatingPointError, ValueError) as exc:
        return dict(**result, status=f"Unestimable: {type(exc).__name__}")
    term = model.summary.loc[exposure]
    warn = any(issubclass(item.category, ConvergenceWarning) for item in fit_warnings)
    return dict(**result, hr=term["exp(coef)"], hr_ci95_low=term["exp(coef) lower 95%"],
                hr_ci95_high=term["exp(coef) upper 95%"], p_two_sided=term.p,
                p_greater=norm.sf(term.z), status="Convergence warning" if warn else "Estimated")


def run(freeze):
    commit = t1b.verify_seal(freeze, FILES)
    verify_inputs()
    data = pd.read_parquet(INPUT)
    required = {"risk_any", "risk_nonclassical", "risk_nonclassical_six"}
    if not required.issubset(data):
        raise ValueError(f"Missing frozen exposures: {sorted(required.difference(data))}")
    data = data.merge(samstein_outcomes(), on="PATIENT_ID", validate="one_to_one", how="left")
    data["log_tmb"] = np.log1p(data.TMB_NONSYNONYMOUS)
    verified = ["risk_any", "risk_nonclassical_six", "risk_nonclassical"]
    if "tier1_top200" in data:
        verified.append("tier1_top200")
    bulk = [fit_cox(data, exposure, adjust_panel=panel) for exposure in verified for panel in (False, True)]
    primary = pd.DataFrame(bulk)
    single = []
    for col in sorted(c for c in data if c.startswith("lof_")):
        carriers = int(data[col].sum())
        if carriers >= 15:
            single.append(dict(gene=col.removeprefix("lof_"), status_threshold="Eligible",
                               **fit_cox(data, col)))
        else:
            single.append(dict(gene=col.removeprefix("lof_"), status_threshold="Below 15 carriers",
                               n_carriers=carriers, n_callable=data[col].notna().sum()))
    genes = pd.DataFrame(single)
    stable = genes.status.eq("Estimated") & genes.p_two_sided.notna()
    genes.loc[stable, "fdr_bh_two_sided"] = false_discovery_control(genes.loc[stable, "p_two_sided"].to_numpy())
    for name, frame in (("samstein_lof_cox", primary), ("single_gene_lof", genes)):
        frame.assign(frozen_commit=commit).to_csv(OUT / f"t3a_{name}.csv", index=False, encoding="utf-8-sig")
    print(primary.to_string(index=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze", required=True)
    run(parser.parse_args().freeze)
