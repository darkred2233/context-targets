"""Regression checks against the archived R4 cohort and regenerated reports."""

from contextlib import redirect_stdout
from io import StringIO
import unittest
from unittest.mock import patch
from html.parser import HTMLParser

import pandas as pd
import query_target as query


class Report(HTMLParser):
    def __init__(self):
        super().__init__()
        self.options = set()
        self.routes = {}

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "option":
            self.options.add(attrs["value"])
        if "data-gene" in attrs:
            self.routes[attrs["data-gene"]] = attrs["data-route"]


class PatchTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tables = query.load_tables()
        cls.top = cls.tables[-1].query("section == 'Tail_Top25'")
        cls.patch = query.R4.parent / "r4_patch"

    def test_iuis_override(self):
        card = query.build_card("EPG5", *self.tables)
        self.assertEqual(card["path"], "IUIS_hold")
        self.assertFalse(self.top.loc["EPG5", "eligible_systemic"])
        self.assertEqual(self.top.path_code.eq("A_research").sum(), 13)
        self.assertFalse(self.top.query("path_code == 'A_research'").iuis_iei.any())
        self.assertIn("记忆", "".join(query.build_card("ATG9A", *self.tables)["risk_badges"]))

    def test_cli_filter(self):
        for route, expected in [("A_research", "TRAF2"), ("IUIS_hold", "EPG5")]:
            with (
                self.subTest(route=route),
                patch.object(query, "load_tables", return_value=self.tables),
                patch(
                    "sys.argv",
                    ["query_target.py", "--genes", "EPG5", "TRAF2", "--route", route, "--html", "unused"],
                ),
                patch.object(query, "render_html") as render,
                redirect_stdout(StringIO()),
            ):
                query.main()
                self.assertEqual([c["gene"] for c in render.call_args.args[0]], [expected])

    def test_export_consistency(self):
        report = Report()
        report.feed((query.R4 / "top25_interactive_report.html").read_text(encoding="utf8"))
        self.assertEqual(report.routes, self.top.path_code.to_dict())
        self.assertTrue(set(report.routes.values()) <= report.options)
        for gene, row in self.top.iterrows():
            card = query.build_card(gene, *self.tables)
            self.assertEqual(card["route_cn"], row.recommended_modality)
            self.assertEqual(card["path"], row.path_code)
        self.assertEqual(self.top.groupby("complex_cluster").pathway_id.nunique().max(), 1)
        self.assertEqual(self.top.pathway_id.nunique(), 5)
        self.assertEqual(self.top.pathway_id.value_counts().tolist(), [10, 10, 2, 1, 1])
        self.assertTrue(pd.isna(self.top.loc["GOLGA6L6", "pathway_id"]))

    def test_sensitivity(self):
        full = pd.read_csv(self.patch / "orthology_and_weight_sensitivity_full.csv", index_col="gene")
        self.assertEqual(set(full.index), set(self.tables[0].index))
        self.assertEqual(full.loc["TP53", "measured_contexts_orth"], 6)
        self.assertEqual(full.restored_mouse_contexts.gt(0).sum(), 483)
        self.assertEqual(full.restored_mouse_contexts.lt(0).sum(), 15)
        self.assertEqual(set(full.nsmallest(25, "Tail_Rank_Strict").index), set(self.top.index))
        self.assertEqual(set(full.nsmallest(25, "Tail_Rank_Orth").index), set(self.top.index))
        self.assertEqual(
            len(set(full.nsmallest(25, "Tail_Rank_Orth_Shrunk").index) & set(self.top.index)), 23
        )

    def test_trials(self):
        results = pd.read_csv(self.patch / "trial_deconfounded_audit.csv")
        rows = results[results.flag.eq("any_flag")].set_index("subset")
        tox = rows[rows.index.str.startswith("4_")].iloc[0]
        self.assertTrue(tox.cases.startswith("1/7 "))
        self.assertTrue(tox.controls.startswith("0/5 "))
        self.assertEqual(tox.p_two_sided, 1)
        phase = rows[rows.index.str.startswith("5_")].iloc[0]
        self.assertEqual(phase.cases, "0/0")
        self.assertTrue(pd.isna(phase.p_two_sided))


if __name__ == "__main__":
    unittest.main()
