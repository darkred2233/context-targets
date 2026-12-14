"""Regression tests for the v3 parental-screen tables and figures."""

from pathlib import Path
import unittest
import itertools
import numpy as np
from scipy.stats import hypergeom
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "results/tables/v3_clean"


class V3CleanAuditTest(unittest.TestCase):
    def test_parental_cleanup(self):
        df = pd.read_csv(V3 / "parental_vs_mixed_audit.csv").set_index("metric")
        self.assertAlmostEqual(
            df.loc["D1_环境方差份额_固定原3415基因", "clean_parental_v3"],
            0.233,
            places=2,
        )
        self.assertEqual(
            int(df.loc["六环境双向反转候选数(16432池)", "clean_parental_v3"]), 65
        )
        self.assertEqual(
            int(df.loc["MaxZ>=2.5风险预警基因数(16432池)", "clean_parental_v3"]), 459
        )
        self.assertEqual(
            int(df.loc["改变MaxZ预警状态的基因数", "clean_parental_v3"]), 416
        )
        self.assertEqual(
            int(df.loc["Tail_Top100原名单保留数", "clean_parental_v3"]), 78
        )
        self.assertAlmostEqual(
            df.loc["严格LOSO_预警组留出反向率", "clean_parental_v3"], 35.22, places=1
        )
        self.assertEqual(
            int(df.loc["严格LOSO_去重预警基因数", "clean_parental_v3"]), 23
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
        self.assertEqual(int(maxz.n_flagged_genome), 459)
        self.assertTrue(maxz.fp_aligned37.startswith("0/37"))
        self.assertTrue(maxz.fp_aligned_ind17.startswith("0/17"))
        self.assertTrue(maxz.recall_ind_tumor_risk10.startswith("8/10"))
        self.assertGreater(maxz.fold_enrichment_over_random, 25.0)

    def test_p0_leave_two_out(self):
        df = pd.read_csv(V3 / "p0_descriptive_and_leave_k_out.csv")
        all5 = df[df.subset.eq("All_5_studies")].iloc[0]
        self.assertGreater(all5.Global, all5.Tail)
        drop2 = df[df.dropped.isin(["37732732+39592459", "39592459+37732732"])].iloc[0]
        self.assertLess(drop2.Global, 0.05)

    def test_parental_inventory_and_scores(self):
        inv = pd.read_csv(V3 / "screen_inventory.csv")
        self.assertEqual((len(inv), int(inv.included.sum())), (63, 59))
        self.assertTrue(
            inv.included.eq(
                ~inv.control_arm.str.contains("Mutation:", na=False, case=False)
            ).all()
        )
        self.assertTrue(
            set(pd.read_csv(V3 / "training_2022_parental.csv").screen_id)
            <= set(inv[inv.included].screen_id)
        )
        arms = pd.read_csv(V3 / "parental_arms.csv")
        self.assertEqual(
            (len(arms), arms.study.nunique(), arms.n_screens.sum()), (47, 18, 59)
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
        np.testing.assert_allclose(x.core, -z.mean(axis=1))
        self.assertTrue(x.alert.eq(z.max(axis=1) >= 2.5).all())
        self.assertTrue(
            x.r1_tier_clean.isin(["A1", "A2"])
            .eq(x.alert & z.min(axis=1).le(-2.5))
            .all()
        )
        self.assertEqual(
            (x.eligible.sum(), x.alert.ne(x.alert_mixed).sum()), (6712, 416)
        )
        for m in ["Core", "Global", "RRA", "Tail", "R4_Core", "R4", "Core_Orth"]:
            self.assertEqual(set(x[m]), set(range(1, len(x) + 1)))

    def test_loso_coverage(self):
        a = pd.read_csv(V3 / "loso_38arms_parental_alarm.csv")
        self.assertEqual((a.study.nunique(), a.arm.nunique(), len(a)), (18, 38, 76))
        rates = (
            a.pivot(index=["study", "arm"], columns="group", values="rate")
            .dropna()
            .groupby("study")
            .mean()
        )
        np.testing.assert_allclose(rates.mean(), [0.35221797, 0.04753853], atol=1e-7)

    def test_risk_reference_and_budget(self):
        t = pd.read_csv(V3 / "equal_budget_protection_vs_recall.csv")
        budget = t[t.n_flagged_genome.eq(459)]
        self.assertEqual(budget.n_risk_recalled.tolist(), [8, 4, 9])
        self.assertEqual(budget.n_aligned_ind.tolist(), [0, 0, 4])
        self.assertEqual(t.iloc[0].n_background, 16630)
        self.assertAlmostEqual(t.iloc[0].random_prob_0of93, 0.7019, places=4)
        np.testing.assert_allclose(
            budget.hypergeom_p_recall,
            hypergeom.sf(budget.n_risk_recalled - 1, 16432, 10, 459),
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
            (a.planned.max(), a.observed.sum(), a.events.sum()), (2, 18, 4)
        )

    def test_top25_and_figures(self):
        x = pd.read_csv(V3 / "discover_clean_parental.csv", index_col="gene")
        t = pd.read_csv(V3 / "top25_clean_parental_triage.csv", index_col="gene")
        self.assertEqual(list(t.index), list(x.nsmallest(25, "Core").index))
        self.assertEqual(
            len(set(t.index) & set(x.nsmallest(25, "Core_Orth").index)), 24
        )
        self.assertEqual(len(set(t.index) & set(x.nsmallest(25, "Tail").index)), 24)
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
