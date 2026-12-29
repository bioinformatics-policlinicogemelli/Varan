"""Tests for the samples written to data_cna.txt, on synthetic CNV files.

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

import Delete_functions  # noqa: E402
import ExtractSamples_functions  # noqa: E402
import vcf_samples  # noqa: E402
import walk  # noqa: E402

GENES = ("EGFR", "ERBB2", "MYC")
DUP, DEL, REF = "<DUP>", "<DEL>", "."
FOLD_CHANGE = {DUP: 5.0, DEL: 0.1, REF: 1.0}


def cnv_vcf(sample, calls=None, broken=False, records=True, dragen=False):
    """Return a small CNV VCF; genes not in `calls` have no alteration."""
    calls = calls or {}
    lines = [
        "##fileformat=VCFv4.2",
        *(['##DRAGENVersion=<ID=dragen,Version="SW: 0">'] if dragen else []),
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
                   "INFO", "FORMAT", sample])]
    if records:
        for n, gene in enumerate(GENES, start=1):
            alt = calls.get(gene, REF)
            lines.append("\t".join([
                f"chr{n}", "100", ".", "N", alt, "50", "PASS",
                f"END=200;SEGID={gene}", "SM", str(FOLD_CHANGE[alt])]))
    if broken:
        lines.append("chr9\ttruncated")
    return "\n".join(lines) + "\n"


class DataCnaSamplesTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.input = Path(tmp.name) / "input"
        self.output = Path(tmp.name) / "output"
        (self.input / "CNV").mkdir(parents=True)
        self.output.mkdir()

    def run_cna(self, vcfs, cnvkit=False, tc=None, oncogenic=None, filters="o"):
        """Run the CNA step and return data_cna.txt, or None if not written."""
        for sample, text in vcfs.items():
            (self.input / "CNV" / f"{sample}.vcf").write_text(text)
        tc = tc or dict.fromkeys(vcfs, 50)
        pd.DataFrame({
            "SAMPLE_ID": list(vcfs), "PATIENT_ID": list(vcfs),
            "TC": [tc.get(s) for s in vcfs],
        }).to_csv(self.input / "sample.tsv", sep="\t", index=False)

        def fake_annotator(cmd, _description, _output_folder):
            table = pd.read_csv(cmd[cmd.index("-i") + 1], sep="\t", dtype=str)
            table["ONCOGENIC"] = [
                "Oncogenic" if s in oncogenic else "Unknown"
                for s in table["Tumor_Sample_Barcode"]]
            table.to_csv(cmd[cmd.index("-o") + 1], sep="\t", index=False)

        real_get = walk.config.get

        def fake_get(section, option, **kwargs):
            if option == "CNVKIT_algorithm":
                return str(cnvkit)
            return real_get(section, option, **kwargs)

        with mock.patch.object(walk.config, "get", side_effect=fake_get), \
                mock.patch.object(walk.oncokb_runner, "run_annotator",
                                  side_effect=fake_annotator):
            walk.cnv_type_from_folder(
                self.input, vcf_samples.match_vcfs(
                    [self.input / "CNV" / f"{s}.vcf" for s in vcfs],
                    pd.DataFrame({"SAMPLE_ID": list(vcfs), "cnv_path": ""}),
                    "cnv_path"), str(self.output),
                oncogenic is not None, "mixed", False, filters=filters)

        path = self.output / "data_cna.txt"
        if not path.exists():
            return None
        return pd.read_csv(path, sep="\t", index_col=0)

    def test_sample_without_calls_has_a_column_of_zeros(self):
        cna = self.run_cna({
            "S1": cnv_vcf("S1", {"EGFR": DUP}),
            "S2": cnv_vcf("S2"),
            "S3": cnv_vcf("S3", {"MYC": DEL})})
        self.assertEqual(list(cna.columns), ["S1", "S2", "S3"])
        self.assertEqual(list(cna.index), ["EGFR", "MYC"])
        self.assertEqual(cna["S1"].tolist(), [2, 0])
        self.assertEqual(cna["S2"].tolist(), [0, 0])
        self.assertEqual(cna["S3"].tolist(), [0, -2])

    def test_no_call_in_any_sample_writes_all_analysed_genes(self):
        for cnvkit in (False, True):
            with self.subTest(cnvkit=cnvkit):
                cna = self.run_cna(
                    {"S1": cnv_vcf("S1"), "S2": cnv_vcf("S2")}, cnvkit=cnvkit)
                self.assertIsNotNone(cna)
                self.assertEqual(list(cna.columns), ["S1", "S2"])
                self.assertEqual(list(cna.index), sorted(GENES))
                self.assertTrue((cna == 0).all().all())
                (self.output / "data_cna.txt").unlink()

    def test_unreadable_file_is_not_reported_as_analysed(self):
        # S2 has a call, but its last line is truncated
        cna = self.run_cna({
            "S1": cnv_vcf("S1", {"EGFR": DUP}),
            "S2": cnv_vcf("S2", {"MYC": DUP}, broken=True)})
        self.assertEqual(list(cna.columns), ["S1"])
        self.assertIn(
            "S2.vcf", (self.output / "noParsed_cnv.log").read_text())

    def test_file_without_records_is_not_reported_as_analysed(self):
        cna = self.run_cna({
            "S1": cnv_vcf("S1", {"EGFR": DUP}),
            "S2": cnv_vcf("S2", records=False)})
        self.assertEqual(list(cna.columns), ["S1"])

    def test_cnvkit_sample_without_calls_has_a_column_of_zeros(self):
        cna = self.run_cna({
            "S1": cnv_vcf("S1", {"EGFR": DUP}),
            "S2": cnv_vcf("S2")}, cnvkit=True)
        self.assertEqual(list(cna.columns), ["S1", "S2"])
        self.assertEqual(cna["S1"].tolist(), [2])
        self.assertEqual(cna["S2"].tolist(), [0])

    def test_cnvkit_sample_without_tc_has_no_column(self):
        cna = self.run_cna({
            "S1": cnv_vcf("S1", {"EGFR": DUP}),
            "S2": cnv_vcf("S2", {"MYC": DUP}),
            "S3": cnv_vcf("S3")}, cnvkit=True, tc={"S1": 50})
        self.assertEqual(list(cna.columns), ["S1"])

    def test_sample_filtered_by_oncokb_keeps_its_column(self):
        for cnvkit in (False, True):
            with self.subTest(cnvkit=cnvkit):
                cna = self.run_cna({
                    "S1": cnv_vcf("S1", {"EGFR": DUP}),
                    "S2": cnv_vcf("S2", {"MYC": DUP})},
                    cnvkit=cnvkit, oncogenic={"S1"})
                self.assertEqual(list(cna.columns), ["S1", "S2"])
                self.assertEqual(list(cna.index), ["EGFR"])
                self.assertEqual(cna["S2"].tolist(), [0])

    def test_all_calls_filtered_by_oncokb(self):
        for cnvkit in (False, True):
            with self.subTest(cnvkit=cnvkit):
                cna = self.run_cna(
                    {"S1": cnv_vcf("S1", {"EGFR": DUP})},
                    cnvkit=cnvkit, oncogenic=set())
                self.assertIsNotNone(cna)
                self.assertEqual(list(cna.columns), ["S1"])
                self.assertTrue((cna == 0).all().all())

    def test_annotation_alone_does_not_filter(self):
        vcfs = {"S1": cnv_vcf("S1", {"EGFR": DUP, "MYC": DEL}), "S2": cnv_vcf("S2")}
        for cnvkit in (False, True):
            with self.subTest(cnvkit=cnvkit):
                merged = (self.output / "intermediate"
                          / "02_CNV_annotated_merged.txt")
                merged.unlink(missing_ok=True)
                plain = self.run_cna(vcfs, cnvkit=cnvkit)
                self.assertFalse(merged.exists())
                annotated = self.run_cna(
                    vcfs, cnvkit=cnvkit, oncogenic=set(), filters="p")
                self.assertTrue(merged.exists())
                pd.testing.assert_frame_equal(plain, annotated)

    def test_dragen_files_give_all_the_analysed_genes(self):
        for cnvkit in (False, True):
            with self.subTest(cnvkit=cnvkit):
                cna = self.run_cna({
                    "S1": cnv_vcf("S1", {"EGFR": DUP}, dragen=True),
                    "S2": cnv_vcf("S2", dragen=True)}, cnvkit=cnvkit)
                self.assertEqual(list(cna.index), sorted(GENES))
                self.assertEqual(cna["S1"].tolist(), [2, 0, 0])
                self.assertEqual(cna["S2"].tolist(), [0, 0, 0])


class SubsetCnaTest(unittest.TestCase):
    """Remove and extract, on a study where only S1 has alterations."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.output = Path(tmp.name) / "output"
        self.output.mkdir()
        self.study = Path(tmp.name) / "data_cna.txt"
        self.study.write_text(
            "Hugo_Symbol\tS1\tS2\tS3\nEGFR\t2\t0\t0\nMYC\t-2\t0\t0\n")

    def subset(self, keep):
        """Return data_cna.txt as left by remove and by extract."""
        path = self.output / "data_cna.txt"
        remove = [s for s in ("S1", "S2", "S3") if s not in keep]
        for function, samples in (
                (Delete_functions.delete_cna, remove),
                (ExtractSamples_functions.extract_cna, keep)):
            path.unlink(missing_ok=True)
            function(self.study, samples, self.output)
            yield (pd.read_csv(path, sep="\t", index_col=0)
                   if path.exists() else None)

    def test_samples_without_alterations_keep_their_columns(self):
        for cna in self.subset(["S2", "S3"]):
            self.assertEqual(list(cna.columns), ["S2", "S3"])
            self.assertEqual(list(cna.index), ["EGFR", "MYC"])
            self.assertTrue((cna == 0).all().all())

    def test_values_are_unchanged(self):
        for cna in self.subset(["S1", "S2"]):
            self.assertEqual(cna["S1"].tolist(), [2, -2])
            self.assertEqual(cna["S2"].tolist(), [0, 0])

    def test_no_sample_with_cna_data_writes_no_file(self):
        for cna in self.subset(["S4"]):
            self.assertIsNone(cna)


if __name__ == "__main__":
    unittest.main()
