"""Tests for the stop of the run when OncoKB leaves an alteration unannotated.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import oncokb_runner  # noqa: E402

ANNOTATORS = Path(__file__).resolve().parent.parent / "oncokb-annotator"
URL = "https://www.oncokb.org/api/v1/annotate"


class OncokbFailureTest(unittest.TestCase):

    def annotate(self, code):
        """Run a fake annotator, which executes `code`."""
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(oncokb_runner, "fetch_data_version",
                                  return_value="v1"):
            oncokb_runner.run_annotator(
                [sys.executable, "-c", code], "sample S1 (CNA)", tmp)

    def test_all_annotated(self):
        self.annotate("print('done!')")

    def test_unannotated_alteration_stops_the_run(self):
        with self.assertRaisesRegex(RuntimeError, r"1 alteration.*sample S1 \(CNA\)"):
            self.annotate(f"print('Error on annotating the url {URL}?hugoSymbol=MYC')")

    def test_failed_annotator_stops_the_run(self):
        with self.assertRaisesRegex(RuntimeError, "sample S1"):
            self.annotate("raise SystemExit(3)")

    def test_marker_is_the_one_of_the_annotator(self):
        """An update of oncokb-annotator could change its message."""
        core = (ANNOTATORS / "AnnotatorCore.py").read_text()
        # The three requests made by Varan
        for name in ("genomic_change", "cna", "structural_variant"):
            function = core.split(f"def pull_{name}_info(")[1].split("\ndef ")[0]
            self.assertIn(f"print('{oncokb_runner.ANNOTATION_ERROR_MARKER}", function)


if __name__ == "__main__":
    unittest.main()
