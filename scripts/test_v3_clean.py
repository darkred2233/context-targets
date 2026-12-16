"""Regression tests for the v3 parental-screen tables and figures."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from importlib import import_module
import json
import itertools
import numpy as np
from scipy.stats import hypergeom
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "results/tables/v3_clean"
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))


class V3CleanAuditTest(unittest.TestCase):
    def test_historical_symbol_coverage(self):
        contexts = pd.read_csv(V3 / "v4_context_weights.csv").context.tolist()
        for filename, size in [
            ("discover_clean_parental", 16432),
            ("historical_parental", 15997),
        ]:
            with self.subTest(filename=filename):
                frame = pd.read_csv(V3 / (filename + ".csv"), index_col="gene")
                self.assertEqual(frame.index.nunique(), size)
                coverage = frame[contexts].count(axis=1)
                self.assertEqual(coverage.eq(0).sum(), 0)
                self.assertTrue(frame.measured_contexts.eq(coverage).all())
                self.assertTrue(frame.loc["AATK", "measured_contexts"] > 0)
                self.assertTrue(frame.Standard_Kolde_RRA.notna().all())
                ranks = frame.sort_index().Standard_Kolde_RRA.rank(method="first")
                np.testing.assert_array_equal(frame.loc[ranks.index, "RRA"], ranks)
        self.assertFalse(
            frame.loc["RSC1A1", contexts].equals(frame.loc["DDI2", contexts])
        )

    def test_missing_replay_not_eligible_or_ranked_as_observed(self):
        analysis = import_module("44_clean_parental_v3_recompute")
        frame = pd.read_csv(V3 / "historical_parental.csv", index_col="gene")
        observed = frame.loc[frame.eligible].head(2)
        factors = ["tumor_robust_z", analysis.r4.G, analysis.r4.R, *analysis.POOL]
        sample = observed[
            factors
            + [analysis.r4.B, "is_Tcell_DualBenefit", *analysis.r4.C, analysis.r4.D]
        ].copy()
        sample.loc[sample.index[0], factors] = np.nan
        missing = analysis.score_historical(sample).loc[sample.index[0]]
        self.assertFalse(missing.eligible)
        self.assertEqual(missing.path, "insufficient_or_gate")
        self.assertTrue(pd.isna(missing.Standard_Kolde_RRA))
        self.assertEqual(missing.RRA, 2)

    def test_symbol_seal_before_writes(self):
        analysis = import_module("44_clean_parental_v3_recompute")
        audit = analysis.p27
        hashes = json.loads(audit.SEAL.read_text(encoding="utf8"))
        for bad in ("MGI", "HGNC"):

            def digest(path):
                if path.name == audit.FILES[bad]:
                    return "mismatch"
                return hashes[path.relative_to(ROOT).as_posix()]

            with (
                self.subTest(source=bad),
                patch.object(analysis.r4, "verify"),
                patch.object(audit, "digest", side_effect=digest),
                patch.object(analysis.d1, "load_data") as load,
                patch.object(pd.DataFrame, "to_csv") as write,
            ):
                with self.assertRaisesRegex(ValueError, audit.FILES[bad]):
                    analysis.main()
                load.assert_not_called()
                write.assert_not_called()

    def test_connected_flips(self):
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        genes = ["NRBF2", "SMARCD1", "DEPDC5", "TNFRSF1B"]
        self.assertTrue(x.loc[genes, "r1_tier_clean"].eq("A1").all())
        self.assertEqual(x.r1_tier_clean.eq("A1").sum(), 22)
        self.assertEqual(x.r1_tier_clean.eq("A2").sum(), 90)

    def test_parental_cleanup(self):
        audit = pd.read_csv(V3 / "parental_vs_mixed_audit.csv").set_index("metric")
        current = audit.clean_parental_v3
        x = pd.read_csv(V3 / "discover_clean_parental.csv")
        self.assertEqual(
            current["六环境双向反转候选数(16432池)"],
            (x.alert & x.Best_Context_Z.le(-2.5)).sum(),
        )
        self.assertEqual(current["MaxZ>=2.5风险预警基因数(16432池)"], x.alert.sum())
        self.assertEqual(
            current["改变MaxZ预警状态的基因数"], x.alert.ne(x.alert_mixed).sum()
        )
        self.assertEqual(current["Tail_Top100原名单保留数"], 64)
        self.assertEqual(current["严格LOSO_去重预警基因数"], 33)
        d1 = pd.read_csv(
            V3 / "d1_variance_parental_vs_mixed.csv", index_col="component"
        )
        self.assertEqual(len(d1.columns), 4)
        np.testing.assert_allclose(d1.filter(like="VC_", axis=0).sum(), 1)
        main = d1.filter(like="37arms").squeeze()
        self.assertGreater(main.VC_context, main.VC_model)
        self.assertLess(main.VC_context, main.VC_study)
        self.assertAlmostEqual(main.VC_context, 0.052554, places=5)
        self.assertAlmostEqual(
            current["D1_环境方差份额_去共用NSG分母37臂"],
            100 * main.VC_context,
            places=3,
        )

    def test_independent_risk_and_common_pool(self):
        df = pd.read_csv(V3 / "independent_risk_and_positive_audit.csv")
        common = df[df.pool_policy.eq("common_eligible")]
        self.assertTrue((common.top100_risk_all24 == 0).all())
        all_pool = df[df.pool_policy.eq("all_16432")].set_index("method")
        self.assertEqual(int(all_pool.loc["RRA", "top100_risk_independent19"]), 7)
        self.assertLessEqual(
            int(all_pool.loc["Global", "top100_risk_independent19"]), 2
        )

    def test_temporal_null(self):
        df = pd.read_csv(V3 / "temporal_replay_null_audit.csv")
        s18 = df[df.n_positives.eq(18)].iloc[0]
        s3 = df[df.n_positives.eq(3)].iloc[0]
        self.assertAlmostEqual(s18.random_prob_zero_hits, 0.89228, places=4)
        self.assertAlmostEqual(s3.random_prob_zero_hits, 0.98119, places=4)

    def test_equal_budget(self):
        df = pd.read_csv(V3 / "equal_budget_protection_vs_recall.csv")
        maxz = df[df.gate.str.startswith("干净亲本_MaxZ>=2.5")].iloc[0]
        x = pd.read_csv(V3 / "discover_clean_parental.csv")
        self.assertEqual(int(maxz.n_flagged_genome), int(x.alert.sum()))
        self.assertTrue(maxz.fp_aligned37.startswith("0/37"))
        self.assertTrue(maxz.fp_aligned_ind17.startswith("0/17"))
        self.assertGreaterEqual(maxz.n_risk_recalled, 8)
        self.assertAlmostEqual(
            maxz.fold_enrichment_over_random,
            maxz.n_risk_recalled * len(x) / (10 * x.alert.sum()),
            places=2,
        )

    def test_risk_clusters_and_assay_visibility(self):
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        clusters = pd.read_csv(
            V3 / "risk_recall_by_pathway_cluster.csv", keep_default_na=False
        )
        self.assertEqual(
            (
                len(clusters),
                clusters.recalled_any.sum(),
                clusters.recalled_non_qc.sum(),
            ),
            (6, 5, 5),
        )
        self.assertEqual(
            clusters.loc[~clusters.recalled_any, "genes"].tolist(), ["STK11"]
        )
        self.assertTrue(x.loc["KEAP1", "alert"])
        seen = set()
        for row in clusters.itertuples():
            genes = set(row.genes.split("|"))
            self.assertFalse(seen & genes)
            seen.update(genes)
            subset = genes - {"B2M", "IFNGR1", "JAK1", "STAT1"}
            self.assertEqual(set(row.non_qc_genes.split("|")), subset)
            for group, recalled in [
                (genes, row.recalled_genes),
                (subset, row.recalled_non_qc_genes),
            ]:
                self.assertEqual(
                    sorted(g for g in group if x.at[g, "alert"]),
                    recalled.split("|") if recalled else [],
                )
        self.assertEqual(len(seen), 10)
        pos = pd.read_csv(V3 / "pos17_assay_visibility_audit.csv", index_col="gene")
        self.assertEqual((len(pos), pos.index.nunique()), (17, 17))
        z = x.loc[pos.index, ["Best_Context_Z", "Worst_Context_Z"]]
        active = z.abs().max(axis=1).ge(2.5)
        self.assertTrue(pos["screen_active_|Z|>=2.5"].eq(active).all())
        self.assertEqual(active.sum(), 5)

    def test_p0_leave_two_out(self):
        df = pd.read_csv(V3 / "p0_descriptive_and_leave_k_out.csv")
        all5 = df[df.subset.eq("All_5_studies")].iloc[0]
        self.assertGreater(all5.Global, all5.Tail)
        drop2 = df[df.dropped.isin(["37732732+39592459", "39592459+37732732"])].iloc[0]
        self.assertAlmostEqual(drop2.Global, 0.06744, places=5)

    def test_parental_inventory_and_scores(self):
        inv = pd.read_csv(V3 / "screen_inventory.csv")
        self.assertEqual((len(inv), int(inv.included.sum())), (63, 57))
        self.assertTrue(
            inv.included.eq(
                ~inv.control_arm.str.contains("Mutation:", na=False, case=False)
                & ~inv.screen_id.isin(["ICRAFT_ICR512", "ICRAFT_ICR85"])
            ).all()
        )
        self.assertTrue(
            set(pd.read_csv(V3 / "training_2022_parental.csv").screen_id)
            <= set(inv[inv.included].screen_id)
        )
        early = pd.read_csv(V3 / "training_2022_parental.csv")
        self.assertEqual((len(early), early.study_id.nunique()), (47, 15))
        arms = pd.read_csv(V3 / "parental_arms.csv")
        self.assertEqual(
            (len(arms), arms.study.nunique(), arms.n_screens.sum()), (45, 16, 57)
        )
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        self.assertEqual((x.index.nunique(), len(x)), (16432, 16432))
        z = x[
            [
                c.removesuffix("_mixed")
                for c in x
                if c.endswith("_mixed") and c != "alert_mixed"
            ]
        ]
        self.assertEqual(z.shape[1], 6)
        studies = arms[arms.context.isin(z.columns)].groupby("context").study.nunique()
        self.assertEqual(arms.context.isin(z.columns).sum(), 37)
        w = pd.read_csv(
            V3 / "v4_context_weights.csv", index_col="context"
        ).context_weight
        np.testing.assert_allclose(w.reindex(studies.index), studies / (studies + 2))
        np.testing.assert_allclose(x.core, -z.mul(w).sum(axis=1) / w.sum(), atol=1e-12)
        np.testing.assert_allclose(x.core_equal_unshrunk, -z.mean(axis=1), atol=1e-12)
        self.assertTrue(x.measured_contexts.eq(z.count(axis=1)).all())
        self.assertTrue(x.alert.eq(z.max(axis=1) >= 2.5).all())
        self.assertTrue(
            x.r1_tier_clean.isin(["A1", "A2"])
            .eq(x.alert & z.min(axis=1).le(-2.5))
            .all()
        )
        audit = pd.read_csv(V3 / "independent_risk_and_positive_audit.csv")
        self.assertEqual(
            set(audit.loc[audit.pool_policy.eq("common_eligible"), "pool_size"]),
            {x.eligible.sum()},
        )
        for m in ["Core", "Global", "RRA", "Tail", "R4_Core", "R4", "Core_Equal"]:
            self.assertEqual(set(x[m]), set(range(1, len(x) + 1)))

    def test_loso_coverage(self):
        a = pd.read_csv(V3 / "loso_38arms_parental_alarm.csv")
        self.assertEqual((a.study.nunique(), a.arm.nunique(), len(a)), (16, 36, 72))
        rates = (
            a.pivot(index=["study", "arm"], columns="group", values="rate")
            .dropna()
            .groupby("study")
            .mean()
        )
        np.testing.assert_allclose(rates.mean(), [0.21649424, 0.05104257], atol=1e-7)

    def test_risk_reference_and_budget(self):
        t = pd.read_csv(V3 / "equal_budget_protection_vs_recall.csv")
        b = int(pd.read_csv(V3 / "discover_clean_parental.csv").alert.sum())
        budget = t[t.n_flagged_genome.eq(b)]
        self.assertEqual(budget.n_risk_recalled.tolist(), [9, 4, 10])
        self.assertEqual(budget.n_aligned_ind.tolist(), [0, 0, 5])
        self.assertEqual(t.iloc[0].n_background, 16630)
        self.assertAlmostEqual(t.iloc[0].random_prob_0of93, 0.7019, places=4)
        np.testing.assert_allclose(
            budget.hypergeom_p_recall,
            hypergeom.sf(budget.n_risk_recalled - 1, 16432, 10, b),
        )
        a = pd.read_csv(V3 / "independent_risk_and_positive_audit.csv")
        self.assertEqual(len(a), 12)
        self.assertTrue(
            (
                a.top100_risk_all24
                == a.top100_risk_independent19 + a.top100_risk_nonindependent5
            ).all()
        )
        self.assertTrue((a.top100_pos_from_new_R4 == 0).all())
        self.assertEqual(
            set(a.loc[a.pool_policy.eq("common_eligible"), "n_known_risks"]), {1}
        )

    def test_all_p0_subsets(self):
        arms = pd.read_csv(V3 / "p0_clean_parental_arms.csv", dtype={"pmid": str})
        self.assertEqual(
            (arms.arm.nunique(), arms.pmid.nunique(), len(arms)), (10, 5, 120)
        )
        np.testing.assert_allclose(arms.net, (arms.hits - arms.harm) / arms.observed)
        np.testing.assert_allclose(arms.net_planned, (arms.hits - arms.harm) / arms.k)
        st = arms[arms.k.eq(100)].groupby(["pmid", "method"]).net.mean().unstack()
        sens = pd.read_csv(
            V3 / "p0_descriptive_and_leave_k_out.csv", keep_default_na=False
        ).set_index("dropped")
        self.assertEqual(len(sens), 16)
        for n in range(3):
            for pair in itertools.combinations(st.index, n):
                np.testing.assert_allclose(
                    sens.loc["+".join(pair) or "None", st.columns].astype(float),
                    st.drop(index=list(pair)).mean(),
                    atol=0.0000051,
                )
        a = pd.read_csv(V3 / "p0_parental_alarm.csv").query("group=='alarm'")
        self.assertEqual(
            (a.planned.max(), a.observed.sum(), a.events.sum()), (14, 127, 6)
        )

    def test_core_coverage(self):
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        self.assertNotIn("GOLGA6L6", x.nsmallest(25, "Core").index)
        self.assertGreaterEqual(
            x.nsmallest(100, "Core").measured_contexts.eq(6).sum(), 90
        )

    def test_top25_and_figures(self):
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        t = pd.read_csv(V3 / "top25_clean_parental_triage.csv", index_col="gene")
        self.assertEqual(list(t.index), list(x.nsmallest(25, "Core").index))
        self.assertEqual(
            len(set(t.index) & set(x.nsmallest(25, "Core_Equal").index)), 23
        )
        self.assertEqual(len(set(t.index) & set(x.nsmallest(25, "Tail").index)), 25)
        self.assertFalse(t[t.path_code.eq("A_research")].iuis_iei.any())
        self.assertTrue((t.p0_hits + t.p0_reverse <= t.p0_observed).all())
        for i in range(1, 7):
            for ext in ["png", "pdf"]:
                self.assertGreater(
                    (ROOT / f"results/figures/v3_clean/fig{i}.{ext}").stat().st_size,
                    10000,
                )


if __name__ == "__main__":
    unittest.main()
