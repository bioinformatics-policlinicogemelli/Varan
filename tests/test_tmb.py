"""Tests for the TMB value and label written to the clinical sample file.

Run from the repository root:  python -m unittest discover -s tests -v
"""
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

TMB = {"Low": "<=5", "Medium": "<10", "High": ">=10"}


class TmbTest(unittest.TestCase):

    def check(self, tmb, region, expected):
        """Compare TMB and TMB_THR, for solid and ctDNA samples."""
        rows = [("Total TMB", tmb)]
        if region is not None:
            rows.append(("Coding Region Size in Megabases", region))
        for sample_type in ("SOLID", "LIQUID"):
            with self.subTest(sample_type=sample_type), \
                    tempfile.TemporaryDirectory() as tmp, \
                    mock.patch.object(walk, "SAMPLE_TYPE", sample_type):
                combined = Path(tmp) / "S1_CombinedVariantOutput.tsv"
                combined.write_text("[TMB]\n" + "".join(
                    f"{name}\t{value}\n" for name, value in rows))
                table = walk.fill_from_combined(
                    {"S1": combined}, {"S1": ["P1"]}, ">=40", "<20", TMB, tmp)
                self.assertEqual(
                    table["S1"], ["P1", "NA", expected[0], "NA", expected[1]])

    def test_no_region_with_enough_coverage(self):
        self.check("0.0", "0.00", ("NA", "Not evaluable"))
        self.check("NA", "0.00", ("NA", "Not evaluable"))

    def test_measured_values_are_unchanged(self):
        self.check("0.0", "1.24", ("0.0", "Low"))
        self.check("7.8", "1.15", ("7.8", "Medium"))
        self.check("20.9", "1.15", ("20.9", "High"))

    def test_region_size_not_reported(self):
        self.check("0.0", None, ("0.0", "Low"))
        self.check("0.0", "NA", ("0.0", "Low"))
        self.check("NA", None, ("NA", "NA"))


if __name__ == "__main__":
    unittest.main()
