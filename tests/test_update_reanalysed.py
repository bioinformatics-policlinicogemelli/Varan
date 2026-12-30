"""Tests for -u/--Update with samples analysed again.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini for the tests
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import Update_functions as update  # noqa: E402

TABLES = {
    "data_mutations_extended.txt": (
        "Tumor_Sample_Barcode", "Hugo_Symbol", "cases_sequenced.txt"),
    "data_sv.txt": ("Sample_Id", "Class", "cases_sv.txt"),
}


class UpdateReanalysedTest(unittest.TestCase):

    def merge(self, table, old, new, analysed):
        """Update a study and return its (sample, event) rows.

        analysed: samples in the case list of the new study, None without it.
        """
        sample, event, case_list = TABLES[table]
        with tempfile.TemporaryDirectory() as tmp:
            for name, rows in (("old", old), ("new", new), ("out", None)):
                folder = Path(tmp) / name
                (folder / "case_lists").mkdir(parents=True)
                if rows is not None:
                    pd.DataFrame(rows, columns=[sample, event]).to_csv(
                        folder / table, sep="\t", index=False)
            if analysed is not None:
                (Path(tmp) / "new" / "case_lists" / case_list).write_text(
                    "case_list_ids: " + "\t".join(analysed) + "\n")
            update.check_files(
                f"{tmp}/old", f"{tmp}/new", f"{tmp}/out", table)
            merged = pd.read_csv(f"{tmp}/out/{table}", sep="\t", dtype=str)
        return sorted(zip(merged[sample], merged[event]))

    def test_updates(self):
        old = [("001", "A"), ("S2", "B")]
        for table in TABLES:
            for new, analysed, expected in (
                # Analysed again, nothing found: the old rows are dropped
                ([], ["001"], [("S2", "B")]),
                ([], ["001", "S2"], []),
                # Analysed again with other events
                ([("001", "C")], ["001", "S2"], [("001", "C")]),
                # S2 not analysed for this data type: its rows are kept
                ([("001", "C")], ["001"], [("001", "C"), ("S2", "B")]),
                # Only new samples
                ([("S3", "D")], ["S3", "S4"], [*old, ("S3", "D")]),
                # No case list: only the rows tell what was analysed
                ([("001", "C")], None, [("001", "C"), ("S2", "B")]),
            ):
                with self.subTest(table=table, new=new, analysed=analysed):
                    self.assertEqual(
                        self.merge(table, old, new, analysed), expected)


if __name__ == "__main__":
    unittest.main()
