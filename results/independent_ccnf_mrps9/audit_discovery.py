"""Recompute the four discovery scores from the pinned project's standardized matrix."""

import hashlib
import math
from pathlib import Path

import pandas as pd


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CAUSAL = ROOT / "results/tables/causal"
QC = ROOT / "results/tables/module1/m1_screen_qc_audit_102.csv"
MATRIX = ROOT / "data_processed/layer1_crispr/immune_screens_zscore_matrix.parquet"
CONTRASTS = CAUSAL / "c2_within_block_gene_contrasts.csv"
PREDICTIONS = {"CCNF": "Cytokine_IFNg", "MRPS9": "CTL_Coculture"}
TNF = "Cytokine_TNFa"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    qc = pd.read_csv(QC)
    matrix_sha = sha(MATRIX)
    manifest = pd.read_csv(CAUSAL / "input_manifest_sha256.csv").set_index("file")
    assert matrix_sha == manifest.at[MATRIX.relative_to(ROOT).as_posix(), "sha256"]
    assert 41564866 not in set(qc.pmid)
    assert not qc.cell_line.str.fullmatch(r"CRC[-_ ]?0?9", case=False, na=False).any()
    renca = qc[(qc.study_id == "Lawson_PMID32968282") & (qc.cell_line == "RenCa")]
    parents = renca[
        (renca.perturbation_side == "Cancer_Cell")
        & (renca.qc_tier == "CORE_GENOMEWIDE")
        & ~renca.control_arm.str.contains("Mutation:", case=False, na=False)
    ]
    inventory = pd.read_csv(CAUSAL / "c2_design_inventory.csv")
    original = pd.read_csv(CONTRASTS)
    values = pd.read_parquet(MATRIX, columns=parents.screen_id.tolist())
    common = {
        "study": "Lawson PMID32968282", "model": "parental RenCa", "species": "Mus musculus",
        "verification_set": "Watterson PMID41564866; ENA ERP171215; human CRC-9",
        "verification_study_in_original_screen_inventory": False,
        "matrix_sha256": matrix_sha, "qc_sha256": sha(QC), "contrasts_sha256": sha(CONTRASTS),
    }
    audit = []
    for gene, first in PREDICTIONS.items():
        both = inventory.contexts.map(lambda s: {first, TNF} <= set(s.split("|")))
        assert len(inventory[both]) == 1
        assert inventory[both].iloc[0][["study_id", "model"]].tolist() == ["Lawson_PMID32968282", "renca"]
        matches = original[(original.gene == gene) & (original.ctx_a == first) & (original.ctx_b == TNF)]
        assert len(matches) == 1 and matches.iloc[0].n_blocks == 1
        for ctx, ref_column in [(first, "mean_z_a"), (TNF, "mean_z_b")]:
            included = parents.loc[parents.refined_context == ctx, "screen_id"].sort_values()
            excluded = renca[(renca.refined_context == ctx) & ~renca.screen_id.isin(included)]
            scores = values.loc[gene, included]
            expected = matches.iloc[0][ref_column]
            assert math.isclose(scores.mean(), expected, abs_tol=1e-5)
            audit.append(dict(**common, gene=gene, context=ctx, n_blocks=1,
                              screen_ids="|".join(included), individual_project_z="|".join(f"{z:.8g}" for z in scores),
                              reconstructed_mean_z=scores.mean(), recorded_mean_z=expected,
                              excluded_mutant_screen_ids="|".join(excluded.screen_id),
                              excluded_mutant_descriptions="|".join(excluded.control_arm.unique())))
    pd.DataFrame(audit).to_csv(HERE / "discovery_audit.csv", index=False, encoding="utf-8-sig")


if __name__ == "__main__":
    main()
