"""Tests for the fusion and splice rows written to data_sv.txt.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini, and walk reads its settings when imported
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import sv_columns  # noqa: E402
import walk  # noqa: E402
from vendor_adapters import common  # noqa: E402

COMBINED = """[Splice Variants]
Gene\tAffected Exon\tBreakpoint 1\tBreakpoint 2\tSplice Supporting Reads\tReference Reads Transcript
MET\t2/21\tchr7:100\tchr7:200\t11\t81

[Fusions]
Gene Pair\tBreakpoint 1\tBreakpoint 2\tFusion Supporting Reads\tGene 1 Reference Reads\tGene 2 Reference Reads
EML4-ALK\tchr2:300\tchr2:400\t40\t100\t120
CD74-ROS1\tchr5:500\tchr6:600\t5\t90\t80

"""


class FusionTableTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.table = self.dir / "data_sv.txt"

    def read(self):
        return pd.read_csv(self.table, sep="\t", dtype=str,
                           keep_default_na=False)

    def from_temp(self, threshold=">=15"):
        walk.fill_fusion_from_temp(
            str(self.dir), str(self.table),
            pd.DataFrame({"SAMPLE_ID": ["S1"]}), ["fusions.tsv"], threshold)
        return self.read()

    def write_vendor_table(self, text):
        (self.dir / "FUSIONS").mkdir()
        (self.dir / "FUSIONS" / "fusions.tsv").write_text(text)

    def test_combined_output_fusions_and_splice_share_the_columns(self):
        combined = self.dir / "combined.tsv"
        combined.write_text(COMBINED)
        walk.fill_fusion_from_combined(self.table, {"S1": combined}, ">=15")
        walk.fill_splice_from_combined(self.table, {"S1": combined}, ">=1")

        sv = self.read()
        self.assertEqual(list(sv.columns), sv_columns.FUSION_COLUMNS)
        self.assertEqual(sv["Class"].tolist(), ["FUSION", "SPLICE"])
        fusion, splice = sv.iloc[0], sv.iloc[1]
        self.assertEqual(fusion["Site1_Hugo_Symbol"], "EML4")
        self.assertEqual(fusion["Site2_Position"], "400")
        self.assertEqual(fusion[sv_columns.READ_COUNT], "40")
        self.assertEqual(splice["Site2_Hugo_Symbol"], "MET")
        self.assertEqual(splice[sv_columns.READ_COUNT], "11")

    def test_splice_rows_fit_a_table_annotated_by_oncokb(self):
        combined = self.dir / "combined.tsv"
        combined.write_text(COMBINED)
        walk.fill_fusion_from_combined(self.table, {"S1": combined}, ">=15")
        sv = self.read()
        sv["ONCOGENIC"] = "Likely Oncogenic"
        sv.to_csv(self.table, sep="\t", index=False)
        walk.fill_splice_from_combined(self.table, {"S1": combined}, ">=1")

        sv = self.read()
        self.assertEqual(sv["ONCOGENIC"].tolist(), ["Likely Oncogenic", ""])
        self.assertEqual(sv[sv_columns.READ_COUNT].tolist(), ["40", "11"])

    def test_vendor_fusions_are_filtered_on_tumor_reads(self):
        (self.dir / "FUSIONS").mkdir()
        common.append_fusions_to_table(
            str(self.dir / "FUSIONS" / "fusions.tsv"), "S1", [
                {"gene_a": "EML4", "gene_b": "ALK", "supp": "20"},
                {"gene_a": "CD74", "gene_b": "ROS1", "supp": "3"}])
        sv = self.from_temp()
        self.assertEqual(sv["Site1_Hugo_Symbol"].tolist(), ["EML4"])
        self.assertEqual(sv[sv_columns.READ_COUNT].tolist(), ["20"])

    def test_normal_sample_reads_are_not_used_as_threshold(self):
        self.write_vendor_table(
            "Sample_Id\tSV_Status\tSite1_Hugo_Symbol\tSite2_Hugo_Symbol\t"
            "Normal_Paired_End_Read_Count\nS1\tSOMATIC\tEML4\tALK\t0\n")
        self.assertEqual(len(self.from_temp()), 1)


if __name__ == "__main__":
    unittest.main()
