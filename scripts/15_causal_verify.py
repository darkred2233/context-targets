"""Independent numeric checks, input fingerprints and deliverable validation."""

from pathlib import Path
import hashlib

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.utils import restricted_mean_survival_time
from scipy.stats import false_discovery_control
from causal_utils import km_rmst, rmst_pseudo
from causal_learners import METHODS

ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables/causal"
A = ROOT / "data_raw"
P = ROOT / "data_processed"


def read(name):
    return pd.read_csv(TAB / (name + ".csv"))


def verify():
    b = read("c0_semisynthetic_benchmark")
    assert (
        len(b) == 2400
        and set(b.learner) == set(METHODS)
        and not b.duplicated(["scenario", "rep", "learner"]).any()
    )
    assert np.isfinite(b[["pehe", "ate_bias", "blp_slope"]]).all().all()
    assert np.allclose(
        read("c0_semisynthetic_summary").pehe_mean,
        b.groupby(["scenario", "learner"]).pehe.mean(),
    )
    cov = read("c1_cm025_analysis_set")
    end = read("c1_cm025_outcomes_LOCKED")
    assert set(cov) & set(end) == {"patient_id"}
    d = cov.merge(end, on="patient_id", validate="one_to_one")
    assert len(d) == 250 and d.groupby("nivo").size().tolist() == [130, 120]
    assert d.del9p21.dropna().isin([0, 1]).all() and d.del9p21.count() == 158
    assert (
        abs(d.cd8.corr(d.mhc_resid)) < 1e-10 and abs(d.ptprc.corr(d.mhc_resid)) < 1e-10
    )
    for arm, g in d.groupby("nivo"):
        k = KaplanMeierFitter().fit(g.os_m, g.os_event)
        ref = restricted_mean_survival_time(k, t=24)
        assert abs(ref - km_rmst(g.os_m, g.os_event, 24)) < 1e-8
        a = g.os_m.to_numpy()
        e = g.os_event.to_numpy()
        # Direct brute-force independent KM leave-one-out, including censored/tied cases.
        pseudo = rmst_pseudo(a, e, 24)
        for i in [0, len(a) // 2, len(a) - 1]:
            mask = np.arange(len(a)) != i
            loo = restricted_mean_survival_time(
                KaplanMeierFitter().fit(a[mask], e[mask]), t=24
            )
            assert abs(pseudo[i] - (len(a) * ref - (len(a) - 1) * loo)) < 1e-7
    cox = read("c1_step3_cox_interactions").query("biomarker=='cd8'").iloc[0]
    assert (cox.n, cox.events) == (248, 190)
    rcheck = read("c1_independent_r_survival").iloc[0]
    assert (
        abs(rcheck.interaction_hr - cox.hr_interaction) < 1e-5
        and abs(rcheck.p - cox.p_interaction) < 1e-5
    )
    assert (
        len(read("c1_step5_csf_rate")) == 40
        and len(read("c1_step7_causalpfn_vs_linear")) == 30
    )
    assert read("c1_external_javelin_h1").iloc[0]["n"] == 726
    tier = read("c2_flip_candidates_evidence_tier")
    assert len(tier) == 214 and tier.gene.is_unique
    assert read("c2_design_inventory").n_contexts.ge(2).sum() == 13
    hits = read("c2_within_block_summary")
    assert (
        hits.loc[hits.n_blocks.lt(3), "p_exact"].isna().all()
        and hits.exact_patterns.max() == 256
    )
    assert len(read("c2_transport_loso_arms")) == 76
    assert len(read("c2_lawson_emt6_summary")) == 4
    sw = read("c3_dml_switches")
    assert len(sw) == 74 and np.isfinite(sw.dml_theta).all()
    assert np.allclose(
        false_discovery_control(sw.p_calibrated.to_numpy()), sw.fdr_calibrated
    )
    assert len(read("c3_switch_evidence")) == 287
    nc = read("c3_negative_controls")
    assert (
        nc[nc.nc_type.eq("outcome_nonexpressed_gene")].groupby("switch").size() == 200
    ).all()
    sens = read("c3_doubleml_sensitivity")
    required = sw[
        ((sw.fdr_dml < 0.05) & (sw.fdr_calibrated < 0.05))
        | ((sw.gene == "MAPK1") & (sw.switch == "BRAF_Mut"))
    ]
    assert set(zip(sens.gene, sens.switch)) == set(zip(required.gene, required.switch))
    merged = sens.merge(sw, on=["gene", "switch"], validate="one_to_one")
    assert np.allclose(merged.theta, merged.dml_theta, atol=1e-7)
    for marker in ["ctl_ifn", "cd8"]:
        tab = read("c4_mediation_" + marker).pivot(
            index="arm", columns="effect", values="estimate"
        )
        arms = tab.loc[["everolimus", "nivolumab"]]
        assert np.allclose(arms.NDE + arms.NIE, arms.TE)
        assert np.isclose(
            tab.at["nivo_minus_evero", "NIE_difference"], arms.NIE.diff().iloc[-1]
        )
    files = list((A / "crispr_depmap").glob("*.csv")) + list(
        (A / "clinical_icb/Braun_2020").glob("*.xlsx")
    )
    files += list((A / "clinical_icb/JAVELIN_101").glob("*.xlsx")) + list(
        (A / "crispr_immune/loso_expansion/Lawson_panel").glob("Table_S[12][23]*")
    )
    files += list((A / "crispr_immune").glob("*screens.tar.gz")) + [
        A / "crispr_immune/loso_expansion/ICRAFT/getGeneSummary.csv"
    ]
    files += list((A / "crispr_immune/human_studies").glob("Dubrot*MOESM4.xlsx")) + [
        A / "causal_models/causalpfn_v0.pt",
        P / "layer1_crispr/immune_screens_zscore_matrix.parquet",
        ROOT / "results/tables/december_audit/m1_flip_genes.csv",
        ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv",
        ROOT / "results/tables/module2/m2_validated_activation_switches_fdr05.csv",
        ROOT / "results/tables/december_audit/m2_arms.csv",
        ROOT / "results/tables/december_audit/m2_training.csv",
    ]
    rows = []
    for f in sorted(set(files)):
        with f.open("rb") as h:
            digest = hashlib.file_digest(h, "sha256").hexdigest()
        rows.append(
            dict(
                file=f.relative_to(ROOT).as_posix(),
                bytes=f.stat().st_size,
                sha256=digest,
            )
        )
    pd.DataFrame(rows).to_csv(TAB / "input_manifest_sha256.csv", index=False)
    print("Verified C0, C1, C2, C3, C4 and input fingerprints.")


if __name__ == "__main__":
    verify()
