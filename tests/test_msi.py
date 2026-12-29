"""Tests for the MSI value and label written to the clinical sample file.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini, and walk reads its settings when imported
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import walk  # noqa: E402
import write_report  # noqa: E402

TMB = {"Low": "<=5", "Medium": "<10", "High": ">=10"}
NOT_EVALUABLE = ("NA", "Not evaluable")
NO_DATA = ("NA", "NA")


class MsiTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.log = self.dir / walk.MSI_UNCHECKED_LOG

    def msi(self, sample_type, rows):
        """Return MSI and MSI_THR for a CombinedVariantOutput with `rows`."""
        combined = self.dir / "S1_CombinedVariantOutput.tsv"
        combined.write_text(
            "[TMB]\nTotal TMB\t3.4\n\n[MSI]\n"
            + "".join(f"{name}\t{value}\n" for name, value in rows))
        with mock.patch.object(walk, "SAMPLE_TYPE", sample_type):
            table = walk.fill_from_combined(
                {"S1": combined}, {"S1": ["P1"]}, ">=40", "<20", TMB,
                str(self.dir))
        patient, value, tmb, label, tmb_label = table["S1"]
        self.assertEqual((patient, tmb, tmb_label), ("P1", "3.4", "Low"))
        return value, label

    def solid(self, sites, percent):
        return self.msi("SOLID", [("Usable MSI Sites", sites),
                                  ("Percent Unstable MSI Sites", percent)])

    def liquid(self, score, valid=None, json_score=None):
        """valid=None: no JSON file."""
        path = self.dir / "S1.microsat_output.json"
        path.unlink(missing_ok=True)
        if valid is not None:
            path.write_text(json.dumps({
                "ResultIsValid": valid,
                "SumDistance": score if json_score is None else json_score}))
        return self.msi("LIQUID", [("SUM_JSD", score)])

    def test_solid(self):
        self.assertEqual(self.solid("124", "1.61"), ("1.61", "Stable"))
        self.assertEqual(self.solid("110", "35.00"), ("35.00", "Unstable"))
        self.assertEqual(self.solid("25", "4.00"), NOT_EVALUABLE)
        self.assertEqual(self.solid("NA", "NA"), NO_DATA)
        self.assertEqual(self.solid("124", "NA"), NO_DATA)
        self.assertEqual(self.msi("SOLID", []), NO_DATA)
        self.assertFalse(self.log.exists())

    def test_liquid_valid(self):
        self.assertEqual(self.liquid("0.024", "true"), ("0.024", "Stable"))
        self.assertEqual(self.liquid("0.105", "true"), ("0.105", "Unstable"))
        self.assertEqual(
            self.liquid("0.046", "true", "0.045999999999999999"),
            ("0.046", "Stable"))
        self.assertFalse(self.log.exists())

    def test_liquid_not_valid(self):
        self.assertEqual(self.liquid("0.000", "false"), NOT_EVALUABLE)
        self.assertEqual(self.liquid("0.000", False), NOT_EVALUABLE)
        self.assertEqual(self.liquid("0.000", "false", "NaN"), NOT_EVALUABLE)
        self.assertEqual(self.liquid("NA", "false"), NOT_EVALUABLE)
        self.assertFalse(self.log.exists())

    def test_liquid_without_msi_data(self):
        self.assertEqual(self.liquid("NA"), NO_DATA)
        self.assertEqual(self.liquid("NaN"), NO_DATA)
        self.assertEqual(self.msi("LIQUID", []), NO_DATA)
        self.assertFalse(self.log.exists())

    def test_liquid_not_checked_keeps_the_value_and_warns(self):
        path = self.dir / "S1.microsat_output.json"
        for case, reason in (("missing", "not found"),
                             ("other score", "different MSI score"),
                             ("no validity", "not readable"),
                             ("broken", "not readable")):
            with self.subTest(case=case):
                if case == "missing":
                    result = self.liquid("0.024")
                elif case == "other score":
                    result = self.liquid("0.024", "false", "0.111")
                else:
                    path.write_text("{}" if case == "no validity" else "{")
                    result = self.msi("LIQUID", [("SUM_JSD", "0.024")])
                self.assertEqual(result, ("0.024", "Stable"))
                self.assertIn(reason, self.log.read_text())
                section = write_report.build_warnings_section(str(self.dir), [])
                self.assertIn("MSI validity not checked", section)
                self.assertIn("S1", section)

    def test_warning_of_a_previous_run_is_removed(self):
        self.liquid("0.024")
        self.assertTrue(self.log.exists())
        self.liquid("0.024", "true")
        self.assertFalse(self.log.exists())


if __name__ == "__main__":
    unittest.main()
