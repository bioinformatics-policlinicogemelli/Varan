"""Tests for the report of -e/--Extract when a case list is missing.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini for the tests
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import versioning  # noqa: E402
import write_report  # noqa: E402

COMMENTS = "#a\ta\n#a\ta\n#STRING\tSTRING\n#1\t1\n"


def make_study(folder: Path, samples: list[str], case_lists: dict) -> Path:
    """Write the few files that the report reads."""
    (folder / "case_lists").mkdir(parents=True)
    (folder / "img").mkdir()
    (folder / "data_clinical_sample.txt").write_text(
        COMMENTS + "SAMPLE_ID\tPATIENT_ID\n"
        + "".join(f"{sample}\tP{sample}\n" for sample in samples))
    for name, ids in case_lists.items():
        (folder / "case_lists" / f"{name}.txt").write_text(
            "case_list_ids: " + "\t".join(ids) + "\n")
    return folder


class TestReportExtract(unittest.TestCase):
    """The report is complete whatever case lists the new study has."""

    def report(self, case_lists: dict) -> str:
        """Write the report of a study with S2 extracted and return its text."""
        with tempfile.TemporaryDirectory() as tmp:
            old = make_study(Path(tmp) / "old_v1", ["S1", "S2"], {
                "cases_cna": ["S1", "S2"], "cases_sequenced": ["S1", "S2"],
                "cases_sv": ["S1", "S2"]})
            new = make_study(Path(tmp) / "new_v1", ["S2"], case_lists)
            # Set by varan.py while it creates the new study folder
            with mock.patch.object(versioning, "old_version_exists", False,
                                   create=True):
                write_report.write_report_extract(old, new, 1)
            return (new / "report_VARAN.html").read_text()

    def test_missing_cases_sequenced(self) -> None:
        """No extracted sample has mutations: no cases_sequenced.txt."""
        text = self.report({"cases_cna": ["S2"], "cases_sv": ["S2"]})
        self.assertIn("Cases_sequenced:", text)
        self.assertEqual(text.count("None of the extracted samples"), 1)
        self.assertIn("</html>", text)

    def test_all_case_lists(self) -> None:
        """The extracted samples are listed in every section."""
        text = self.report({"cases_cna": ["S2"], "cases_sequenced": ["S2"],
                            "cases_sv": ["S2"]})
        self.assertEqual(text.count("Extracted:"), 3)
        self.assertNotIn("None of the extracted samples", text)


if __name__ == "__main__":
    unittest.main()
