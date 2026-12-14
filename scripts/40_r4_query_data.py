"""Build the archived R4 query table from the frozen rankings and P0 observations."""

from importlib import import_module
import pandas as pd

from r4_triage import COMPLEX_CLUSTER, ROUTE_META, effective_path, load_iuis_genes, review_notes

r = import_module("30_r4_discover")
p = import_module("28_p0_external")
audit = p.audit

OUT = r.OUT
DRUG = r.ROOT / "data_raw/drug_perturbation"

def load_p0_gene_stats(genes):
    qc = pd.read_csv(audit.OUT / "p0_external_qc.csv").set_index("arm")
    orth = audit.orthology()
    books = {}
    records = []
    for rec in audit.table().itertuples():
        if rec.status != "primary":
            continue
        y = p.normalize(p.read_effect(rec, books, orth))
        assert (
            len(y) == qc.loc[rec.arm, "scaled"]
            and y.ge(2).sum() == qc.loc[rec.arm, "bad"]
            and y.le(-2).sum() == qc.loc[rec.arm, "hit"]
        )
        sub = y.reindex(genes).dropna()
        for g, val in sub.items():
            records.append(
                dict(
                    gene=g,
                    pmid=rec.pmid,
                    arm=rec.arm,
                    pressure=rec.context,
                    z=float(val),
                    hit=bool(val <= -2.0),
                    reverse=bool(val >= 2.0),
                )
            )
    for wb in books.values():
        wb.close()
    df = pd.DataFrame(records)
    rows = []
    for g in genes:
        sub = df[df.gene.eq(g)]
        rows.append(
            dict(
                gene=g,
                p0_observed_arms=int(len(sub)),
                p0_hit_arms=int(sub.hit.sum()),
                p0_reverse_arms=int(sub.reverse.sum()),
                p0_hit_studies=int(sub.loc[sub.hit, "pmid"].nunique()),
                p0_reverse_studies=int(sub.loc[sub.reverse, "pmid"].nunique()),
            )
        )
    return pd.DataFrame(rows).set_index("gene")


def main():
    r.verify()
    audit.verify(p.LOCK)
    p.gate()

    disc = pd.read_csv(OUT / "discover.csv").set_index("gene")
    clin = pd.read_csv(OUT / "clinical_evidence_corrected.csv")
    iuis = load_iuis_genes()

    pub = pd.read_csv(OUT / "pubmed.csv").set_index("gene")
    chembl = pd.read_csv(DRUG / "chembl_phase1_4_selective.csv")
    ot = pd.read_parquet(DRUG / "opentargets_tractability.parquet")
    ot_sup = ot[ot.supported].copy()
    ot_sup["code"] = ot_sup.modality + ot_sup.bucket.astype(str)
    ot_map = ot_sup.groupby("gene").code.agg(lambda s: "|".join(sorted(set(s))))

    clin_phase = (
        clin[clin.group.eq("Pos-Clinical")]
        .groupby("gene")
        .agg(
            clinical_phase=("phase", lambda s: "|".join(sorted(set(s.dropna())))),
            clinical_compartment=("compartment", lambda s: "|".join(sorted(set(s.dropna())))),
        )
    )
    pre_genes = set(clin.loc[clin.group.eq("Pos-Preclinical"), "gene"])

    top25 = disc.nsmallest(25, "Tail").copy()
    # Include the additional reference genes used by the R4 query tool.
    extra_genes = [g for g in ["RIPK1", "ATG13", "RAB1B"] if g not in top25.index and g in disc.index]
    all_genes = list(top25.index) + extra_genes
    p0_stats = load_p0_gene_stats(all_genes)

    drug_best = (
        chembl.sort_values(["cotarget_count", "max_phase"], ascending=[True, False])
        .drop_duplicates("gene")
        .set_index("gene")
    )

    rows = []
    for g in all_genes:
        row = disc.loc[g]
        path = effective_path(g, row.path, iuis)
        p0 = p0_stats.loc[g]
        reasons = []
        if bool(row.TSG):
            reasons.append("OncoKB TSG/双角色")
        if bool(row.t_harm):
            reasons.append("T细胞误伤")
        reasons.extend(review_notes(g, iuis))
        if bool(row.alert):
            reasons.append(f"环境耐受(MaxZ={row.Worst_Context_Z:+.2f})")
        if not bool(row.expressed):
            reasons.append(f"恶性检出<{10}%({row.malignant_detection:.1%})")
        if not bool(row.pass_3d):
            reasons.append("3D依赖未过/缺测")
        if not bool(row.t_observed):
            reasons.append("T读数不全")
        if not reasons:
            reasons.append("体外四维初筛无警报")

        anchor_label = []
        if g in clin_phase.index:
            anchor_label.append(f"临床({clin_phase.loc[g, 'clinical_phase']})")
        if g in pre_genes:
            anchor_label.append("临床前体内")
        if not anchor_label:
            anchor_label.append("新候选/未入参考集")

        drug_str = ""
        if g in drug_best.index:
            dr = drug_best.loc[g]
            drug_str = f"{dr.drug_name} (Ph{int(dr.max_phase)}, 靶点数={int(dr.cotarget_count)})"

        ot_codes = ot_map.get(g, "")
        has_struct = any(c in ot_codes.split("|") for c in ("SM4", "SM5", "SM6", "PR4"))
        pub_n = int(pub.loc[g, "count"]) if (g in pub.index and pd.notna(pub.loc[g, "count"])) else None

        rows.append(
            dict(
                section="Tail_Top25" if g in top25.index else "List_AB_Extension",
                tail_rank=int(row.Tail),
                r4_rank=int(row.R4),
                gene=g,
                core_z=round(float(row.core), 3),
                tcell_bonus=round(float(row.bonus), 3),
                tail_score=round(float(row["tail"]), 3),
                worst_context_z=round(float(row.Worst_Context_Z), 3),
                tcell_boost=None if pd.isna(row.Tcell_Boost_Score) else round(float(row.Tcell_Boost_Score), 2),
                mal_detection_pct=None if pd.isna(row.malignant_detection) else round(float(row.malignant_detection) * 100, 1),
                frozen_eligible=bool(row.eligible),
                frozen_path=row.path,
                eligible_systemic=path == "A_research",
                t_harm=bool(row.t_harm),
                iuis_iei=bool(g in iuis),
                oncokb_tsg=bool(row.TSG),
                context_alert=bool(row.alert),
                path_code=path,
                recommended_modality=ROUTE_META[path][0],
                complex_cluster=COMPLEX_CLUSTER.get(g),
                triage_reason="；".join(reasons),
                p0_hit_vs_obs=f"{int(p0.p0_hit_arms)}/{int(p0.p0_observed_arms)}",
                p0_reverse_arms=int(p0.p0_reverse_arms),
                p0_hit_studies=int(p0.p0_hit_studies),
                benchmark_status=" + ".join(anchor_label),
                chembl_selective_drug=drug_str,
                ot_tractability=ot_codes,
                has_ligand_or_pocket=bool(has_struct),
                pubmed_io_count=pub_n,
            )
        )

    out_df = pd.DataFrame(rows)
    # IDs follow first appearance in Tail order. Unclassified genes have no ID.
    ids = pd.factorize(out_df.complex_cluster)[0] + 1
    out_df["pathway_id"] = pd.Series(ids, dtype="Int64").replace(0, pd.NA)
    out_csv = OUT / "top25_tail_triage_summary.csv"
    out_df.to_csv(out_csv, index=False, encoding="utf-8-sig")
    print(f"Wrote {out_csv} ({len(out_df)} rows)")


if __name__ == "__main__":
    main()
