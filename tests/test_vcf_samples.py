"""Tests for the match between VCF files and samples.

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

import preflight  # noqa: E402
import vcf2tab_cnv  # noqa: E402
import vcf_samples  # noqa: E402
from vcf_samples import VcfSample  # noqa: E402


class VcfSamplesTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)

    def match(self, files, samples, **kwargs):
        """files: sample names in each VCF; samples: snv_path of each sample."""
        paths = []
        for name, names_in_vcf in files.items():
            paths.append(self.dir / name)
            header = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()
            paths[-1].write_text(
                "##fileformat=VCFv4.2\n" + "\t".join([*header, *names_in_vcf]) + "\n")
        table = pd.DataFrame(samples, columns=["SAMPLE_ID", "snv_path"])
        return vcf_samples.match_vcfs(paths, table, "snv_path", **kwargs)

    def test_path_decides_the_sample(self):
        self.assertEqual(
            self.match({"library.vcf": ["LIB_1"], "S10.vcf": ["S10"],
                        "none.vcf": []},
                       [("S1", "/x/library.vcf"), ("S10", "/x/S10.vcf"),
                        ("S2", "/x/none.vcf"), ("S3", None)]),
            {"library.vcf": VcfSample("S1", "LIB_1"),
             "S10.vcf": VcfSample("S10", "S10"),
             "none.vcf": VcfSample("S2", "S2")})

    def test_without_path_the_name_in_the_vcf_must_be_identical(self):
        samples = [("S1", ""), ("001", None)]
        for kwargs in ({"folder": True}, {"multiple": True}):
            self.assertEqual(
                self.match({"a.vcf": ["S1"], "b.vcf": ["001"]}, samples, **kwargs),
                {"a.vcf": VcfSample("S1", "S1"), "b.vcf": VcfSample("001", "001")})
        for names in (["S10"], ["S1_DNA"], ["1"], ["s1"], []):
            with self.assertRaisesRegex(ValueError, "S1.vcf"):
                self.match({"S1.vcf": names}, samples, folder=True)

    def test_ambiguous_files_stop_the_run(self):
        for files, samples, folder in (
                ({"a.vcf": ["S1"], "b.vcf": ["S1"]}, [("S1", "")], True),
                ({"a.vcf": ["S1", "S2"]}, [("S1", ""), ("S2", "")], True),
                ({"a.vcf": ["T", "N"]}, [("S1", "/x/a.vcf")], False),
                ({"a.vcf": ["S1"]}, [("S1", "/x/a.vcf"), ("S2", "/y/a.vcf")], False),
                ({"a.vcf": ["S1"]}, [("S1", "/x/other.vcf")], True)):
            with self.subTest(samples=samples), \
                    self.assertRaisesRegex(ValueError, r"(a|other)\.vcf"):
                self.match(files, samples, folder=folder)
        # Tumour and normal: the column of the sample is used
        self.assertEqual(
            self.match({"a.vcf": ["N", "S1"]}, [("S1", "/x/a.vcf")]),
            {"a.vcf": VcfSample("S1", "S1")})

    def test_saved_matches_and_warning(self):
        log = self.dir / vcf_samples.OTHER_NAME_LOG
        vcf_samples.save_matches(self.dir, {
            "SNV": {"library.vcf": VcfSample("001", "LIB_1")},
            "CNV": {"001.cnv.vcf": VcfSample("001", "001")}})
        self.assertEqual(
            log.read_text(), "001: library.vcf contains the sample LIB_1\n")
        samples = vcf_samples.read_snv_samples(self.dir)
        self.assertEqual(samples, {"library.vcf": "001"})
        vcf_samples.save_matches(self.dir, {})
        self.assertFalse(log.exists())
        self.assertEqual(vcf_samples.read_snv_samples(self.dir), {})

    def test_sample_of_maf(self):
        samples = {"S1.hard-filtered.vcf": "S1", "S10.vcf": "S10",
                   "lib.vcf": "S2"}
        for maf, expected in (
                ("S1.hard-filtered.vcf.maf", "S1"),
                ("S1.hard-filtered.FILTERED.vcf.maf", "S1"),
                ("S10.vcf_OncoAnnotated.maf", "S10"),
                ("lib.colocated_layer1.vcf.maf", "S2"),
                ("lib.FILTERED.colocated_layer2.vcf.maf", "S2"),
                ("S1.vcf.maf", None), ("other_S1.vcf.maf", None)):
            self.assertEqual(vcf_samples.sample_of_maf(maf, samples), expected)

    def test_dry_run(self):
        table = [("S1", str(self.dir / "library.vcf")), ("S2", "")]
        self.match({"library.vcf": ["LIB_1"]}, table)
        df = pd.DataFrame(table, columns=["SAMPLE_ID", "snv_path"])
        issues = []
        preflight._check_vcf_samples(issues, df, self.dir / "sample.tsv", None)
        self.assertEqual([issue.level for issue in issues], [preflight.WARN])
        self.assertIn("S1: library.vcf contains the sample LIB_1", issues[0].message)

        # Folder input without paths: LIB_1 is not a SAMPLE_ID
        (self.dir / "SNV").mkdir()
        (self.dir / "library.vcf").rename(self.dir / "SNV" / "library.vcf")
        issues = []
        preflight._check_vcf_samples(issues, df.assign(snv_path=""), self.dir, None)
        self.assertEqual([issue.level for issue in issues], [preflight.FAIL])
        issues = []
        preflight._check_vcf_samples(issues, df.assign(snv_path=""), self.dir, "cnv")
        self.assertEqual(issues, [])

    def test_cna_are_written_under_the_sample_id(self):
        vcf = self.dir / "library.vcf"
        vcf.write_text(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
            "\tFORMAT\tLIB_1\nchr7\t10\t.\tN\t<DUP>\t50\tPASS\tEND=20;SEGID=EGFR"
            "\tSM\t4\n")
        table = self.dir / "table.seg"
        vcf2tab_cnv.vcf_to_table(vcf, table, "S1.a", "w", "LIB_1")
        self.assertEqual(pd.read_csv(table, sep="\t")["ID"].tolist(), ["S1.a"])


if __name__ == "__main__":
    unittest.main()
