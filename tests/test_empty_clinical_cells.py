"""Tests for the empty cells of the clinical tables in -u, -e and -r.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini for the tests
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import Delete_functions  # noqa: E402
import ExtractSamples_functions  # noqa: E402
import Update_functions  # noqa: E402

SAMPLE = "data_clinical_sample.txt"
PATIENT = "data_clinical_patient.txt"


def table(columns: list[str], rows: list[str]) -> str:
    """Return a cBioPortal clinical table; "|" separates the cells."""
    names = "\t".join(columns)
    types = "\t".join(["STRING"] * len(columns))
    ones = "\t".join(["1"] * len(columns))
    return "\n".join([f"#{names}", f"#{names}", f"#{types}", f"#{ones}", names,
                      *(r.replace("|", "\t") for r in rows)]) + "\n"


class EmptyClinicalCellsTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        for name in ("old", "new", "out"):
            (self.dir / name).mkdir()
        # The old study has "NaN" written by a previous version
        self.write("old", SAMPLE, ["SAMPLE_ID", "PATIENT_ID", "SITE"],
                   ["001|P1|NaN", "S2|P2|", "S3|P3|lung"])
        self.write("old", PATIENT, ["PATIENT_ID", "AGE", "SEX"],
                   ["P1|NaN|F", "P2||M", "P3|60|"])
        self.write("new", SAMPLE, ["SAMPLE_ID", "PATIENT_ID", "BATCH"],
                   ["S4|P4|b1", "S5|P5|"])
        self.write("new", PATIENT, ["PATIENT_ID", "AGE"], ["P4|", "P5|70"])

    def write(self, study, name, columns, rows):
        (self.dir / study / name).write_text(table(columns, rows))

    def rows(self, name):
        """Return the rows written, as dictionaries, checking their width."""
        lines = [line.split("\t") for line in
                 (self.dir / "out" / name).read_text().splitlines()]
        self.assertEqual({len(line) for line in lines}, {len(lines[4])})
        self.assertNotIn("NaN", [cell for line in lines for cell in line])
        return {line[0]: dict(zip(lines[4], line)) for line in lines[5:]}

    def test_update(self):
        for name, function in (
                (SAMPLE, Update_functions.update_clinical_samples),
                (PATIENT, Update_functions.update_clinical_patient)):
            function(self.dir / "old" / name, self.dir / "new" / name,
                     self.dir / "out")
        samples = self.rows(SAMPLE)
        self.assertEqual(set(samples), {"001", "S2", "S3", "S4", "S5"})
        self.assertEqual({s: r["SITE"] for s, r in samples.items()},
                         {"001": "", "S2": "", "S3": "lung", "S4": "", "S5": ""})
        self.assertEqual({s: r["BATCH"] for s, r in samples.items()},
                         {"001": "", "S2": "", "S3": "", "S4": "b1", "S5": ""})
        patients = self.rows(PATIENT)
        self.assertEqual({p: r["AGE"] for p, r in patients.items()},
                         {"P1": "", "P2": "", "P3": "60", "P4": "", "P5": "70"})

    def test_extract_and_remove(self):
        for function, samples, left in (
                (ExtractSamples_functions.extract_clinical_patient,
                 ["001", "S3"], {"P1", "P3"}),
                (Delete_functions.delete_clinical_patient, ["S3"], {"P1", "P2"})):
            with self.subTest(function=function.__name__):
                function(str(self.dir / "old"), samples, str(self.dir / "out"))
                patients = self.rows(PATIENT)
                self.assertEqual(set(patients), left)
                self.assertEqual(patients["P1"],
                                 {"PATIENT_ID": "P1", "AGE": "", "SEX": "F"})


if __name__ == "__main__":
    unittest.main()
