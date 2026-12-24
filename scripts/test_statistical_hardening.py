"""Verify derived tables without reading guide data or recomputing rankings."""

from pathlib import Path
import sys
import unittest
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

BASE = Path(__file__).resolve().parents[1] / "results/tables/v3_statistical_hardening"
if __name__ == "__main__" and len(sys.argv) > 1 and not sys.argv[1].startswith("-"):
    BASE = Path(sys.argv.pop(1))


def table(name):
    return pd.read_csv(BASE / (name + ".csv"))


class Checks(unittest.TestCase):
    def test_design(self):
        v = table("variance")
        self.assertEqual(list(v.n_arms), [37, 22, 22])
        np.testing.assert_allclose(v.filter(regex="^VC_").sum(axis=1), 1)
        self.assertAlmostEqual(v.iloc[0].VC_context, 0.05255414524)

    def test_training(self):
        folds = table("loso_folds")
        self.assertEqual(
            (len(folds), folds.test.nunique(), folds.study.nunique()), (36, 36, 16)
        )
        for r in folds.itertuples():
            train = r.training.split("|")
            self.assertEqual(len(set(train)), r.n_train)
            for arm in train:
                _, study, model = arm.split("__")
                self.assertNotEqual(study, r.study)
                self.assertNotEqual(model, r.model)

    def test_curves(self):
        p = table("p0_arms")
        self.assertEqual(len(p), 10 * 6 * 491)
        for _, a in p.groupby(["arm", "method"]):
            np.testing.assert_array_equal(a.k, np.arange(10, 501))
            self.assertTrue(a.observed.diff().dropna().isin([0, 1]).all())
        np.testing.assert_allclose(p.planned, (p.hits - p.reverse) / p.k, atol=1e-9)
        np.testing.assert_allclose(
            p.measured, (p.hits - p.reverse) / p.observed, atol=1e-9
        )
        np.testing.assert_allclose(p.excess, p.measured - p.library_net, atol=1e-9)
        a = table("p0_mean").query("method=='Core' and k==100").iloc[0]
        self.assertAlmostEqual(a.planned, 0.199)
        self.assertAlmostEqual(a.measured, 0.261697394)
        self.assertTrue((BASE / "p0_curves.png").read_bytes().startswith(b"\x89PNG"))

    def test_paired(self):
        for src in ["p0", "loso"]:
            a = (
                table(src + "_studies")
                .query("method=='Core'")
                .pivot(index="study", columns="k", values="planned")
            )
            d = (a[25] - a[100]) * 4 / 3
            s = table("paired_sensitivity")
            s = s[(s.source == src.upper()) & s.comparison.str.endswith("26_100")].iloc[
                0
            ]
            self.assertAlmostEqual(d.mean(), s.delta)
            self.assertEqual((d > 1e-9).sum(), s.positive)
        r = table("risk_paired")
        np.testing.assert_allclose(r.p_exact, [0.0625, 0.25])

    def test_measured_sets(self):
        a = table("coverage")
        self.assertEqual(list(a.requested), [25, 100, 2737, 10])
        self.assertTrue((a.four_guides <= a.measured).all())
        sub = table("enrichment").query("pool=='Top25' and model=='pooled'")
        self.assertEqual(list(sub.hits), [93, 95, 53])
        self.assertTrue(sub.baseline_n.eq(13976 * 8).all())
        b = table("paired_overlap").query("threshold==2").iloc[0]
        self.assertEqual((b.joint, b.union, b.opposite), (53, 135, 0))
        self.assertAlmostEqual(b.jaccard, 53 / 135)

    def test_splits(self):
        r = table("reliability")
        self.assertTrue((r.valid <= r.splits).all())
        z = r.query("valid>0")
        self.assertTrue(z["median"].between(z.split_low, z.split_high).all())
        self.assertTrue(r[r.valid == 0]["median"].isna().all())
        self.assertFalse(table("reactome_splits").id.duplicated().any())

    def test_components(self):
        df = table("delta_reml")
        self.assertTrue(df.variance.ge(0).all())
        np.testing.assert_allclose(df.groupby("pool").share.sum(), 1)
        self.assertTrue(df.groupby("pool").size().eq(5).all())

    def test_multiple_testing(self):
        d = table("delta_tests")
        self.assertTrue(d.p_model_sign.ge(2 / 256).all())
        np.testing.assert_allclose(
            d.q_all, false_discovery_control(d.p_model_sign.to_numpy()), atol=1e-8
        )
        self.assertTrue(d.query("kind=='Reactome'").observed.between(10, 500).all())
        self.assertEqual(
            d.query("id=='Active' and kind=='panel'").observed.item(), 2737
        )
        self.assertEqual(len(table("delta_omnibus")), 4)


if __name__ == "__main__":
    unittest.main()
