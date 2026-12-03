"""Matched tumour screens; a block is study, exact parental model and library tier."""

from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
import statsmodels.formula.api as smf

from causal_utils import moderated_mean_test

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/tables/causal"
OUT.mkdir(parents=True, exist_ok=True)
QC = ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv"
MATRIX = ROOT / "data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet"
FLIPS = ROOT / "results/tables/december_audit/m1_flip_genes.csv"
KEY = ["study_id", "model", "qc_tier"]
THRESH = 2.5


def paired(q, z, a, b, normalized):
    da, db = {}, {}
    for key, sub in q.groupby(KEY):
        arms = [sub.loc[sub.refined_context == c] for c in (a, b)]
        if any(v.empty for v in arms):
            continue
        series = []
        for arm in arms:
            values = z[arm.screen_id]
            if normalized:
                scale = (
                    arm.set_index("screen_id")[
                        ["posctrl_resistance_z", "posctrl_sensitizer_z"]
                    ]
                    .abs()
                    .mean(axis=1)
                )
                values = values.div(scale.where(scale >= 0.5), axis=1)
            series.append(values.mean(axis=1))
        name = "|".join(key)
        da[name], db[name] = series
    a_mat, b_mat = pd.DataFrame(da), pd.DataFrame(db)
    valid = a_mat.notna() & b_mat.notna()
    return a_mat.where(valid).dropna(how="all"), b_mat.where(valid).dropna(how="all")


def gene_contrast(q, z, a, b):
    za, zb = paired(q, z, a, b, False)
    d = za - zb
    av, bv = za.mean(axis=1), zb.mean(axis=1)
    flips = ((za <= -THRESH) & (zb >= THRESH)) | ((za >= THRESH) & (zb <= -THRESH))
    gene = pd.DataFrame(
        dict(
            ctx_a=a,
            ctx_b=b,
            n_blocks=d.count(axis=1),
            mean_z_a=av,
            mean_z_b=bv,
            mean_contrast=d.mean(axis=1),
            within_flip=flips.any(axis=1),
            n_flip_blocks=flips.sum(axis=1),
            mean_pair_flip=(av * bv < 0) & (av.abs() >= THRESH) & (bv.abs() >= THRESH),
        )
    )
    for sign, mask in [
        ("a_negative", (za <= -THRESH) & (zb >= THRESH)),
        ("a_positive", (za >= THRESH) & (zb <= -THRESH)),
    ]:
        gene[sign] = mask.any(axis=1)
    gene.index.name = "gene"
    n = d.shape[1]
    complete = d.dropna()
    effects = complete.to_numpy()
    obs = int((np.abs(effects.mean(1)) >= 2 * THRESH).sum()) if len(effects) else 0
    p = efdr = np.nan
    if n >= 3 and len(effects):
        test = moderated_mean_test(d)
        mask = test.n_blocks >= 3
        for c in ["se", "t", "p"]:
            gene.loc[mask, c] = test.loc[mask, c]
        gene.loc[mask, "q_bh"] = false_discovery_control(test.loc[mask, "p"])
        null = np.array(
            [
                (np.abs((effects * np.asarray(s)).mean(1)) >= 2 * THRESH).sum()
                for s in product((-1, 1), repeat=n)
            ]
        )
        p = (null >= obs).mean()
        efdr = np.median(null) / obs if obs else np.nan
    sa, sb = paired(q, z, a, b, True)
    norm = (sa - sb).mean(axis=1)
    gene["strength_normalized_contrast"] = norm
    comparable = gene.mean_contrast.ne(0) & gene.strength_normalized_contrast.notna()
    return gene.reset_index(), dict(
        ctx_a=a,
        ctx_b=b,
        n_blocks=n,
        n_measured=len(d),
        n_complete=len(complete),
        n_within_flip=int(flips.any(axis=1).sum()),
        n_mean_flip=int(gene.mean_pair_flip.sum()),
        n_abs_contrast_ge_5=obs,
        p_exact=p,
        signflip_eFDR=efdr,
        exact_patterns=2**n if n >= 3 else 0,
        min_two_sided_p=2 / 2**n if n >= 3 else np.nan,
        n_strength=comparable.sum(),
        strength_sign_agreement=(
            np.sign(gene.mean_contrast[comparable])
            == np.sign(norm.reindex(gene.index)[comparable])
        ).mean(),
    )


def annotate(genes):
    flips = pd.read_csv(FLIPS).set_index("gene")
    contexts = flips.columns.drop("range")
    lookup = genes.set_index(["gene", "ctx_a", "ctx_b"])
    rows = []
    for gene, r in flips.iterrows():
        for a, b in combinations(sorted(contexts), 2):
            if not (r[a] * r[b] < 0 and min(abs(r[a]), abs(r[b])) >= THRESH):
                continue
            key = (gene, a, b)
            tested = key in lookup.index
            same = (
                bool(lookup.loc[key, "a_positive" if r[a] > 0 else "a_negative"])
                if tested
                else False
            )
            rows.append(
                dict(
                    gene=gene,
                    ctx_a=a,
                    ctx_b=b,
                    paired_measured=tested,
                    matched_direction_flip=same,
                )
            )
    pairs = pd.DataFrame(rows)
    pairs.to_csv(OUT / "c2_candidate_discovery_pairs.csv", index=False)
    ann = (
        pairs.groupby("gene")
        .agg(
            n_original_pairs=("ctx_a", "size"),
            paired_measured=("paired_measured", "any"),
            matched_direction_flip=("matched_direction_flip", "any"),
        )
        .reindex(flips.index)
    )
    assert ann.notna().all().all()
    ann["evidence_tier"] = np.select(
        [ann.matched_direction_flip, ann.paired_measured],
        ["A_same_pair_same_direction", "B_same_pair_measured"],
        default="C_no_matched_pair",
    )
    ann.to_csv(OUT / "c2_flip_candidates_evidence_tier.csv")


def axes(q, z):
    sets = {
        "GPI": ["GPAA1", "PIGS", "PIGW", "PIGK", "PIGT", "PIGU"],
        "MHC_I": ["B2M", "TAP1", "TAP2", "TAPBP", "NLRC5"],
    }
    rows = []
    for axis, gs in sets.items():
        t = q.copy()
        if axis == "GPI":
            t = t[
                t.refined_context.eq("CAR-T_Coculture")
                & t.study_id.str.match("Hagel|Larson|Wang")
            ].copy()
            t["design_feature"] = t.study_id.str.startswith("Hagel").astype(int)
        else:
            t = t[
                t.refined_context.isin(
                    ["NK_Coculture", "CTL_Coculture", "InVivo_ICB_NKDepleted"]
                )
            ].copy()
            t["design_feature"] = t.refined_context.eq("NK_Coculture").astype(int)
        t["axis"] = axis
        t["gene_set_mean"] = t.screen_id.map(z.loc[z.index.intersection(gs)].mean())
        t["strength"] = (
            t[["posctrl_resistance_z", "posctrl_sensitizer_z"]].abs().mean(axis=1)
        )
        rows.append(
            t[
                [
                    "axis",
                    "study_id",
                    "screen_id",
                    "design_feature",
                    "gene_set_mean",
                    "strength",
                ]
            ]
        )
    a = pd.concat(rows)
    a.to_csv(OUT / "c2_mechanism_arms.csv", index=False)
    summaries = []
    for axis, t in a.groupby("axis"):
        t = t.dropna()
        # One GPI-anchored-antigen study: descriptive coefficients only.
        fit = smf.ols("gene_set_mean ~ design_feature + strength", t).fit()
        summaries.append(
            dict(
                axis=axis,
                n_arms=len(t),
                n_studies=t.study_id.nunique(),
                n_design_positive_studies=t.loc[
                    t.design_feature.eq(1), "study_id"
                ].nunique(),
                coefficient=fit.params["design_feature"],
            )
        )
    pd.DataFrame(summaries).to_csv(OUT / "c2_mechanism_descriptive.csv", index=False)


def main():
    q = pd.read_csv(QC).query("perturbation_side=='Cancer_Cell'").copy()
    q["model"] = q.cell_line.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
    inventory = q.groupby(["study_id", "model"]).refined_context.agg(
        lambda s: "|".join(sorted(s.dropna().unique()))
    )
    inventory[
        inventory.str.contains("CTL_Coculture") & inventory.str.contains("InVivo")
    ].to_csv(OUT / "c2_full_catalog_ctl_invivo.csv")
    q = q[
        q.qc_tier.isin(["CORE_GENOMEWIDE", "MECHANISTIC_NKDEP_PANEL"])
        & ~q.control_arm.str.contains("Mutation:", case=False, na=False)
    ]
    z = pd.read_parquet(MATRIX)
    assert q.screen_id.is_unique and set(q.screen_id) <= set(z)
    inv = q.groupby(KEY).refined_context.agg(lambda x: tuple(sorted(set(x))))
    inv.map("|".join).rename("contexts").to_frame().assign(
        n_contexts=inv.map(len)
    ).to_csv(OUT / "c2_design_inventory.csv")
    pairs = sorted(set(p for cs in inv for p in combinations(cs, 2)))
    data, summary = zip(*(gene_contrast(q, z, *p) for p in pairs))
    genes = pd.concat(data, ignore_index=True)
    genes.to_csv(
        OUT / "c2_within_block_gene_contrasts.csv", index=False, float_format="%.7g"
    )
    pd.DataFrame(summary).to_csv(OUT / "c2_within_block_summary.csv", index=False)
    annotate(genes)
    axes(q, z)
    book = next(
        (ROOT / "data_raw/crispr_immune/human_studies").glob("Dubrot*MOESM4.xlsx")
    )
    nk = pd.read_excel(book, sheet_name="NK depletion screen_LFC")
    for model, condition in [("CT26", "aAsialoGM1"), ("KPC", "aNK1.1")]:
        nk[model + "_delta"] = (
            nk[f"{model}_ICB+{condition}_vs_NSG"] - nk[f"{model}_ICB_vs_NSG"]
        )
    nk.to_csv(OUT / "c2_nk_original_lfc.csv", index=False)
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == "__main__":
    main()
