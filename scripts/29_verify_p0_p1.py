"""Aggregate checks. Never initiates an external evaluation."""

from importlib import import_module
from itertools import product
import unittest

import numpy as np
import pandas as pd
from scipy.stats import rankdata

p1 = import_module("25_r1_equal_budget")
power = import_module("26_p0_power")
audit = import_module("27_p0_blind_audit")
external = import_module("28_p0_external")


class Protocol(unittest.TestCase):
    def test_exact(self):
        vectors = np.random.default_rng(321).integers(-3, 4, size=(100, 9))
        for d, reject in zip(vectors, power.rejection(vectors)):
            nonzero = d[d != 0]
            ranks = rankdata(abs(nonzero))
            ref = np.asarray(list(product([0, 1], repeat=len(ranks)))) @ ranks
            obs = ranks[nonzero > 0].sum()
            one = np.mean(ref >= obs)
            self.assertEqual(p1.signed_rank(d, False), one)
            self.assertEqual(
                p1.signed_rank(d), min(1, 2 * min(one, np.mean(ref <= obs)))
            )
            self.assertEqual(reject, one < 0.05)
        self.assertEqual(p1.signed_rank([0] * 6, False), 1.0)
        self.assertEqual(p1.signed_rank([1] * 5, False), 1 / 32)
        self.assertEqual(p1.signed_rank([1] * 3, False), 1 / 8)
        np.testing.assert_allclose(p1.holm([0.1, 0.01, 0.02, 1]), [0.2, 0.04, 0.06, 1])

    def test_missing_no_replacement(self):
        x = pd.DataFrame(
            {
                "gene": ["B", "A", "C"],
                "alarm": [True, True, False],
                **{s: [0, 0, 1] for s in p1.BASES},
                "y": [2.0, np.nan, -2.0],
                "arm": "test",
                "study": "one",
                "context": "one",
            }
        )
        self.assertEqual(p1.select(x)["target"].tolist(), [False, True, True])
        arm = pd.DataFrame(p1.score_arm(x, "test")).set_index("method")
        self.assertEqual(arm.at["R1", "measured"], 1)
        self.assertEqual(arm.at["R1", "bad_slot"], 0.5)
        self.assertEqual(arm.at["target", "hit_slot"], 0.5)
        self.assertEqual(arm.at["target", "best"], arm.at["target", "worst"])
        self.assertTrue(arm.k.eq(2).all())
        self.assertTrue(
            pd.DataFrame(p1.score_arm(x.assign(alarm=False), "test"))
            .bad_slot.isna()
            .all()
        )

    def test_scale(self):
        self.assertTrue(external.normalize(pd.Series([1.0] * 1100)).empty)
        self.assertTrue(external.normalize(pd.Series(np.arange(-400, 400))).empty)
        scores = external.normalize(pd.Series(np.arange(-550, 551)))
        self.assertAlmostEqual(scores.median(), 0.0)
        self.assertAlmostEqual(scores.abs().median() * 1.4826, 1.0)

    def test_study_weighting(self):
        a = pd.DataFrame(
            dict(
                scope="primary",
                pmid=list("AAABCDE"),
                alarm_rate=[1, 1, 1, 0, 0, 0, 0],
                other_rate=0.0,
            )
        )
        a["delta"] = a.alarm_rate
        _, summary = external.report_groups(a)
        self.assertAlmostEqual(summary.delta.iloc[0], 0.2)
        self.assertEqual(summary.nonzero.iloc[0], 1)
        self.assertEqual(
            external.report_groups(a.iloc[:-1])[1].status.iloc[0], "not_estimable"
        )

    def test_frozen_totals(self):
        x = pd.read_csv(p1.OUT / "p1_replay.csv.gz")
        s = x[x.fold.eq("strict")]
        self.assertEqual((len(s), s.alarm.sum(), s.y.notna().sum()), (9090, 263, 8220))
        self.assertTrue(x.alarm.eq(x.peak.ge(2.5)).all())
        self.assertEqual((s.y.ge(2) & s.alarm).sum(), 61)
        self.assertEqual((s.y.le(-2) & s.alarm).sum(), 29)
        self.assertEqual(len(x[["fold", "arm"]].drop_duplicates()), 76)
        arms = pd.read_csv(p1.OUT / "p1_arms.csv")
        self.assertEqual(len(arms), 4 * 38 * 6)
        self.assertTrue(arms.query("method=='peak'").eval("overlap==k").all())

    def test_blind(self):
        audit.verify(external.LOCK)
        b = external.gate()
        self.assertEqual(b.both.sum(), 10)
        self.assertEqual(b.loc[b.both, "pmid"].nunique(), 5)
        d = audit.deployment()
        self.assertEqual(
            (len(d), d.alarm.sum(), d.loc[d.alarm, "seen_alarm"].sum()), (304, 6, 6)
        )

    def test_reference_duplicates(self):
        # GSC was excluded. Confirm that dropping ALL rows of repeated IDs
        # leaves the same count after applying the approved-symbol filter.
        from collections import Counter
        import csv
        import gzip

        _, human = audit.orthology()
        with gzip.open(
            audit.DATA / audit.FILES["GSC"], "rt", encoding="utf-8-sig"
        ) as f:
            reader = csv.reader(f)
            next(reader)
            counts = Counter(row[0].strip() for row in reader if row)
        valid = human.intersection(g for g, n in counts.items() if n == 1)
        blinded = pd.read_csv(external.BLIND).set_index("arm").loc["GSC_pool"]
        self.assertEqual(len(valid), blinded.mapped)
        self.assertFalse(blinded.both)

    def test_seal_identity(self):
        adapter = import_module("28b_p0_run")
        self.assertEqual(audit.digest(external.LOCK), adapter.SHA)
        self.assertEqual(
            audit.digest(audit.ROOT / "scripts/28b_p0_run.py"),
            "74d55774b1d934c515a5731af79b6972b0463ba1673817d5fcb0c39d65363401",
        )

    def test_index_alignment(self):
        adapter = import_module("28b_p0_run")
        a = pd.Series([1.0, -1.0], index=pd.Index(["X", "Y"], name="symbol"))
        from unittest.mock import patch

        with patch.object(adapter, "original", return_value=a):
            result = adapter.read_with_gene_axis(None)
        pd.testing.assert_series_equal(a.rename_axis("gene"), result)
        self.assertEqual(
            pd.Index(["X"], name="gene").intersection(result.index).name, "gene"
        )

    def test_primary(self):
        data = (
            pd.read_csv(audit.OUT / "p0_external_arms.csv")
            .query("scope=='primary'")
            .copy()
        )
        calc = data.alarm_bad / data.alarm - data.other_bad / data.other
        diff = calc.groupby(data.pmid).mean()
        published = (
            pd.read_csv(audit.OUT / "p0_external_results.csv")
            .set_index("scope")
            .loc["primary"]
        )
        self.assertEqual(len(diff), 5)
        self.assertEqual(len(data), 10)
        self.assertAlmostEqual(diff.mean(), published.delta)
        self.assertAlmostEqual(p1.signed_rank(diff, False), published.p_one_sided)
        self.assertEqual(
            published.status, "supported" if (diff > 0).all() else "not_supported"
        )


if __name__ == "__main__":
    unittest.main()
