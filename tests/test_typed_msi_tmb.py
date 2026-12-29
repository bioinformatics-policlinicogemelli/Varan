"""Tests for MSI and TMB written in sample.tsv, with CombinedVariantOutput files.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini, and walk reads its settings when imported
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import walk  # noqa: E402

TMB = {"Low": "<=5", "Medium": "<10", "High": ">=10"}
FROM_COMBINED = ["4.07", "7.8", "Stable", "Medium"]
COLUMNS = ["MSI", "TMB", "MSI_THR", "TMB_THR"]


class TypedMsiTmbTest(unittest.TestCase):

    def run_sample(self, cells, sites="120", region="1.15", missing=False):
        """Return the row written for `cells` and the warnings of the run."""
        table = pd.DataFrame([["S1", *cells]], columns=["SAMPLE_ID", *COLUMNS])
        table = table.replace("", float("nan"))
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(walk, "SAMPLE_TYPE", "SOLID"), \
                mock.patch.object(walk.logger, "error") as error, \
                mock.patch.object(walk.logger, "warning") as warning:
            path = Path(tmp) / "S1_CombinedVariantOutput.tsv"
            if not missing:
                path.write_text(
                    f"[TMB]\nTotal TMB\t7.8\nCoding Region Size in Megabases\t"
                    f"{region}\n[MSI]\nUsable MSI Sites\t{sites}\n"
                    "Percent Unstable MSI Sites\t4.07\n")
            typed = walk.typed_markers(table)
            result = walk.keep_typed_values(
                walk.fill_from_combined(
                    {"S1": path}, {"S1": ["P1"]}, ">=40", "<20", TMB, tmp, typed),
                walk.fill_from_file({"S1": ["P1"]}, table, "<20", TMB), typed)
        messages = [c.args[0] for c in warning.mock_calls + error.mock_calls]
        return (["" if walk._is_blank_value(v) and v != "NA" else v
                 for v in result["S1"][1:]], messages)

    def test_empty_cells_are_read_from_the_combined(self):
        for cells in (["", "", "", ""], ["NA", "NA", "NA", "NA"]):
            self.assertEqual(self.run_sample(cells), (FROM_COMBINED, []))

    def test_typed_values_are_kept(self):
        for cells, expected in (
                (["30", "", "Mine", ""], ["30", "7.8", "Mine", "Medium"]),
                (["30", "", "", ""], ["30", "7.8", "Unstable", "Medium"]),
                (["", "", "Unstable", ""], ["", "7.8", "Unstable", "Medium"]),
                (["", "12", "", ""], ["4.07", "12", "Stable", "High"]),
                (["30", "2", "", "Mine"], ["30", "2", "Unstable", "Mine"])):
            with self.subTest(cells=cells):
                self.assertEqual(self.run_sample(cells)[0], expected)

    def test_warning_only_if_different(self):
        def differs(cells):
            return [m for m in self.run_sample(cells)[1] if "differs" in m]
        self.assertEqual(differs(["4.070", "7.8", "", ""]), [])
        self.assertEqual(len(differs(["30", "7.8", "", ""])), 1)
        self.assertEqual(len(differs(["", "", "", "High"])), 1)
        self.assertEqual(len(differs(["30", "2", "", ""])), 2)

    def test_not_evaluable_does_not_apply_to_typed_values(self):
        bad = {"sites": "10", "region": "0.00"}
        self.assertEqual(
            self.run_sample(["", "", "", ""], **bad)[0],
            ["NA", "NA", "Not evaluable", "Not evaluable"])
        self.assertEqual(
            self.run_sample(["3", "2", "", ""], **bad)[0],
            ["3", "2", "Stable", "Low"])

    def test_sample_without_combined(self):
        self.assertEqual(
            self.run_sample(["3", "2", "", ""], missing=True),
            (["3", "2", "Stable", "Low"], []))
        row, messages = self.run_sample(["3", "", "", ""], missing=True)
        self.assertEqual(row, ["3", "NA", "Stable", "NA"])
        self.assertEqual(len(messages), 1)

    def test_not_a_number(self):
        row, messages = self.run_sample(["MSS", "", "", ""])
        self.assertEqual(row, ["MSS", "7.8", "NA", "Medium"])
        self.assertIn("not a number", messages[0])


if __name__ == "__main__":
    unittest.main()
