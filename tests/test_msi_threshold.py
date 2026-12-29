"""Tests for [MSI] THRESHOLD_MSI_LIQUID.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from configparser import ConfigParser
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO))
# The repository has no conf.ini, and walk reads its settings when imported
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import pandas as pd  # noqa: E402

import config_loader  # noqa: E402
import preflight  # noqa: E402
import walk  # noqa: E402


class MsiLiquidThresholdTest(unittest.TestCase):

    def conf(self, value, sample_type="Liquid"):
        """Use a configuration with this threshold (None: no key)."""
        config = ConfigParser()
        config.read_dict({"Sample_Type": {"TYPE": sample_type}, "MSI": {}})
        if value is not None:
            config.set("MSI", "THRESHOLD_MSI_LIQUID", value)
        patch = mock.patch.object(config_loader, "_config", config)
        patch.start()
        self.addCleanup(patch.stop)
        return config

    def dry_run(self, value, sample_type="Liquid"):
        issues = []
        preflight._check_msi_liquid_threshold(
            issues, self.conf(value, sample_type))
        return [issue.level for issue in issues]

    def test_template_has_the_illumina_cutoff(self):
        template = ConfigParser()
        template.read(REPO / "Templates" / "conf.ini")
        self.assertEqual(
            template.getfloat("MSI", "THRESHOLD_MSI_LIQUID"), 0.08)

    def test_missing_or_wrong_value_is_an_error(self):
        for value in (None, "", "0,08", ">0.08", "nan"):
            with self.subTest(value=value):
                self.conf(value)
                with self.assertRaisesRegex(ValueError, "THRESHOLD_MSI_LIQUID"):
                    config_loader.get_msi_liquid_threshold()
                self.assertEqual(self.dry_run(value), ["FAIL"])

    def test_warning_if_not_the_illumina_cutoff(self):
        for value in ("0.008", "0.05", "0.8", "20"):
            self.assertEqual(self.dry_run(value), ["WARN"])
        for value in ("0.08", "0.080"):
            self.assertEqual(self.dry_run(value), [])

    def test_not_needed_for_solid(self):
        self.assertEqual(self.dry_run(None, "Solid"), [])

    def test_only_above_the_threshold_is_unstable(self):
        self.conf("0.08")
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(walk, "SAMPLE_TYPE", "LIQUID"):
            for score, label in (("0.079", "Stable"), ("0.080", "Stable"),
                                 ("0.081", "Unstable")):
                result = walk.classify_msi(
                    Path(tmp) / "S1_CombinedVariantOutput.tsv", "NA", score,
                    ">=40", "<20")
                self.assertEqual(result[:2], (score, label))

    def test_value_in_sample_tsv(self):
        table = pd.DataFrame(
            [("S1", "0.080", ""), ("S2", "0.081", ""), ("S3", "0.5", "Stable"),
             ("S4", "", "Unstable"), ("S5", "", "")],
            columns=["SAMPLE_ID", "MSI", "MSI_THR"]).assign(TMB="", TMB_THR="")

        def labels(pipeline):
            config = self.conf("0.08")
            config.read_dict({"Vendor": {"PIPELINE": pipeline}})
            with mock.patch.object(walk, "config", config):
                result = walk.fill_from_file(
                    {s: [] for s in table["SAMPLE_ID"]}, table, "<20", {})
            self.assertEqual([r[0] for r in result.values()], list(table["MSI"]))
            return [r[2] for r in result.values()]

        self.assertEqual(
            labels("illumina_liquid"),
            ["Stable", "Unstable", "Stable", "Unstable", "NA"])
        for other in ("illumina_solid", "guardant", ""):
            self.assertEqual(
                labels(other), ["Stable", "Stable", "Stable", "Unstable", "NA"])


if __name__ == "__main__":
    unittest.main()
