"""Targeted EMT6-HA comparison, CTL in vitro versus untreated host immunity in vivo."""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_raw/crispr_immune/loso_expansion/Lawson_panel"
OUT = ROOT / "results/tables/causal"


def main():
    counts = pd.read_excel(next(RAW.glob("Table_S12*")), sheet_name="Emt6HA")
    # Day 15 has contemporaneous control and CTL replicates. Use the published normalized counts.
    logs = [
        np.log2((counts[f"T15{r} Tcell"] + 1) / (counts[f"T15{r} Con"] + 1))
        for r in "ABC"
    ]
    in_vitro = (
        pd.concat(logs, axis=1)
        .mean(axis=1)
        .groupby(counts.GENE.str.upper())
        .median()
        .rename("ctl_lfc")
    )
    flips = pd.read_csv(
        ROOT / "results/tables/december_audit/m1_flip_genes.csv"
    ).set_index("gene")
    from importlib import import_module

    audit = import_module("05b_module1_flip_null_audit")
    wide, meta, med, dm = audit.load_data(False)
    core = meta[
        meta.qc_tier.eq("CORE_GENOMEWIDE") & ~meta.study_id.str.startswith("Lawson")
    ]
    adj = pd.DataFrame(
        {
            sid: audit.legacy.resid_intrinsic(wide[sid].dropna(), dm)[0]
            for sid in core.screen_id
        }
    )
    held = audit.atlas(core, adj).reindex(columns=audit.FIVE).dropna(thresh=3)
    held = held.loc[~med.reindex(held.index).le(-0.6)]
    rows = []
    summary = []
    for label, ref in [("original", flips), ("leave_Lawson_out", held)]:
        pair = ref[
            (ref.CTL_Coculture * ref.InVivo_ICB < 0)
            & (ref.CTL_Coculture.abs() >= 2.5)
            & (ref.InVivo_ICB.abs() >= 2.5)
        ]
        for tp in ["Early", "Late"]:
            tab = pd.read_excel(next(RAW.glob("Table_S23*")), sheet_name=tp)
            assert tab["Mouse.x"].eq("NCG").all() and tab["Mouse.y"].eq("BALBc").all()
            tab["gene"] = tab.Gene.str.upper()
            tab = (
                tab.set_index("gene")
                .join(in_vitro, how="inner")
                .join(pair[["CTL_Coculture", "InVivo_ICB"]], how="inner")
            )
            tab["matches_both_directions"] = (
                np.sign(tab.ctl_lfc) == np.sign(tab.CTL_Coculture)
            ) & (np.sign(tab["rank.difference"]) == np.sign(tab.InVivo_ICB))
            tab["author_q_lt_05"] = tab["pAdj.dif"] < 0.05
            tab["timepoint"] = tp
            tab["discovery"] = label
            rows.append(
                tab[
                    [
                        "discovery",
                        "timepoint",
                        "ctl_lfc",
                        "rank.difference",
                        "pAdj.dif",
                        "CTL_Coculture",
                        "InVivo_ICB",
                        "matches_both_directions",
                        "author_q_lt_05",
                    ]
                ]
            )
            summary.append(
                dict(
                    discovery=label,
                    timepoint=tp,
                    original_pair_candidates=len(pair),
                    measured=len(tab),
                    matches_direction=int(tab.matches_both_directions.sum()),
                    matches_and_author_q_lt_05=int(
                        (tab.matches_both_directions & tab.author_q_lt_05).sum()
                    ),
                )
            )
    pd.concat(rows).rename_axis("gene").to_csv(OUT / "c2_lawson_emt6_targeted.csv")
    pd.DataFrame(summary).to_csv(OUT / "c2_lawson_emt6_summary.csv", index=False)


if __name__ == "__main__":
    main()
