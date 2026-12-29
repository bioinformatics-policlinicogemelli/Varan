"""Tests for the samples written to the case lists.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd
from loguru import logger

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini, and walk reads its settings when imported
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import concatenate  # noqa: E402
import populate_case_lists as cases  # noqa: E402
import tsv  # noqa: E402

COMBINED = (
    "[Analysis Details]\t\t\nDNA Sample ID\tS1_DNA\t\n{rna}\n"
    "[Splice Variants]\t\t\nGene\tAffected Exon\t\nNA\t\t\n\n"
    "[Fusions]\t\t\nGene Pair\tBreakpoint 1\t\n{fusion}\n\n")


class CaseListsTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.lists = self.dir / "case_lists"
        self.lists.mkdir()

    def study(self, samples, mutated=(), fused=None, cna=()):
        rows = ["#PATIENT_ID\tSAMPLE_ID"] * 4 + ["PATIENT_ID\tSAMPLE_ID"]
        rows += [f"P{s}\t{s}" for s in samples]
        self.write("data_clinical_sample.txt", rows)
        self.write("data_mutations_extended.txt", [
            "Hugo_Symbol\tTumor_Sample_Barcode", *(f"TP53\t{s}" for s in mutated)])
        self.write("data_cna.txt", ["\t".join(["Hugo_Symbol", *cna])])
        if fused is not None:
            self.write("data_sv.txt", ["Sample_Id\tClass", *(
                f"{s}\tFUSION" for s in fused)])

    def write(self, name, rows):
        (self.dir / name).write_text("\n".join(rows) + "\n")

    def ids(self, name):
        return cases.read_case_list(self.lists / f"cases_{name}.txt")

    def test_samples_without_events_are_listed(self):
        self.study(["001", "S2", "S3"], mutated=["S2"], fused=["S3"],
                   cna=["001", "S2"])
        # "gone" was removed from the study
        cases.write_profiled(self.dir, "sequenced", ["001", "S2", "gone"])
        cases.write_profiled(self.dir, "sv", ["001"])
        profiled = cases.read_profiled(self.dir)
        cases.populate_cases_sequenced(
            "st", self.dir, self.lists, logger, profiled["sequenced"])
        cases.populate_cases_sv(
            "st", self.dir, self.lists, logger, profiled["sv"])
        cases.populate_cases_cna("st", self.dir, self.lists, logger)
        cases.populate_cases_cnaseq("st", self.lists)
        self.assertEqual(self.ids("sequenced"), ["S2", "001"])
        self.assertEqual(self.ids("sv"), ["S3", "001"])
        self.assertEqual(self.ids("cnaseq"), ["S2", "001"])
        self.assertIn("(2 sample(s))",
                      (self.lists / "cases_sequenced.txt").read_text())
        self.assertEqual(
            cases.profiled_from_case_lists([self.dir]),
            {"sequenced": ["S2", "001"], "sv": ["S3", "001"]})

    def test_without_records_only_samples_with_events(self):
        self.study(["S1", "S2"], mutated=["S2"])
        self.assertEqual(cases.read_profiled(self.dir), {})
        cases.populate_cases_sequenced("st", self.dir, self.lists, logger)
        cases.populate_cases_cnaseq("st", self.lists)
        self.assertEqual(self.ids("sequenced"), ["S2"])
        self.assertFalse((self.lists / "cases_cnaseq.txt").exists())

    def test_sv_file_if_analysed_without_events(self):
        self.study(["S1"])
        for profiled in (None, [], ["gone"]):
            cases.ensure_sv_file(self.dir, profiled)
            self.assertFalse((self.dir / "data_sv.txt").exists())
        cases.ensure_sv_file(self.dir, ["S1"])
        self.assertEqual(len(pd.read_csv(self.dir / "data_sv.txt", sep="\t")), 0)

    def test_rna_analysed(self):
        path = self.dir / "S1_CombinedVariantOutput.tsv"
        for rna, fusion, expected in (
                ("RNA Sample ID\tS1_RNA\t", "NA\t\t", True),
                ("RNA Sample ID\t\t", "NA\t\t", False),
                ("RNA Sample ID\tNA\t", "NA\t\t", False),
                ("", "NA\t\t", False),
                ("RNA Sample ID\tS1_RNA\t", "broken line", False)):
            path.write_text(COMBINED.format(rna=rna, fusion=fusion))
            self.assertIs(tsv.is_rna_analysed(path), expected, (rna, fusion))
        self.assertFalse(tsv.is_rna_analysed(self.dir / "missing.tsv"))

    def test_sequenced_samples(self):
        def maf(name, text="Hugo_Symbol\n"):
            (self.dir / name).write_text(text)
        maf("lib1.vcf_OncoAnnotated.maf")
        maf("S1_2.hard-filtered.FILTERED.vcf.maf")
        maf("S3.colocated_layer1.vcf.maf")
        maf("S4.vcf.maf", "")
        self.write("sample.tsv", [
            "SAMPLE_ID\tsnv_path", "S0\t/x/lib1.vcf", "S1\t", "S1_2\t",
            "S3\t/x/S3.vcf", "S4\t/x/S4.vcf"])
        # S1 has no VCF, S3 no main MAF, S4 an empty one
        self.assertEqual(
            concatenate.sequenced_samples(self.dir / "sample.tsv", self.dir),
            ["S0", "S1_2"])


if __name__ == "__main__":
    unittest.main()
