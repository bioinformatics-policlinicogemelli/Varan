"""Tests for the MAF filters (-f), with and without vcf2maf's first line.

Run from the repository root:  python -m unittest discover -s tests -v
"""
import os
import sys
import tempfile
import unittest
from configparser import ConfigParser
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
# The repository has no conf.ini for the tests
os.environ["VARAN_CONF"] = str(Path(__file__).resolve().parent / "conf_test.ini")

import concatenate  # noqa: E402
import filter_clinvar  # noqa: E402

CONF = """
[Filters]
t_VAF_min = 0.05
t_VAF_max = 1
t_VAF_min_novel = 0.05
VAF_EXCLUDE_BANDS = []
AF = <0.0004
drop_NA_AF = False
CLIN_SIG = ["benign"]
CONSEQUENCES = ["stop_gained", "missense_variant"]
POLYPHEN = ["probably_damaging"]
IMPACT = ["LOW", "MODIFIER"]
SIFT = ["deleterious"]
"""
HEADER = ("Hugo_Symbol FILTER IMPACT t_AF AF dbSNP_RS CLIN_SIG Consequence "
          "PolyPhen SIFT").split()
MAF = [
    ("TP53", "PASS", "HIGH", "0.30", "0.0001", "rs1", "pathogenic",
     "stop_gained", "", ""),
    ("MUC16", "LowQ", "LOW", "0.01", "0.4", "rs2", "benign",
     "synonymous_variant", "benign(0)", "tolerated(1)"),
    ("KRAS", "PASS", "MODERATE", "0.20", "", "novel", "pathogenic",
     "missense_variant", "probably_damaging(1)", "deleterious(0)")]


class MafFiltersTest(unittest.TestCase):

    def genes(self, filters, comments):
        """Return the genes left in data_mutations_extended.txt without -k."""
        config = ConfigParser()
        config.read_string(CONF)
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(filter_clinvar, "config", config):
            (Path(tmp) / "maf").mkdir()
            (Path(tmp) / "maf" / "S1.vcf.maf").write_text(comments + "\n".join(
                "\t".join(row) for row in [HEADER, *MAF]) + "\n")
            filter_clinvar.filter_main(
                "sample.tsv", tmp, tmp, False, filters, "mixed", False)
            concatenate.concatenate_main(filters, tmp, "maf", False)
            lines = (Path(tmp) / "data_mutations_extended.txt"
                     ).read_text().splitlines()
        self.assertEqual(lines[0].split("\t"), HEADER)
        return [line.split("\t")[0] for line in lines[1:]]

    def test_each_filter_without_oncokb(self):
        for comments in ("", "#version 2.4\n", "#version 2.4\n#other\n"):
            for filters in ("p", "i", "v", "vn", "a", "c", "q", "cavp"):
                with self.subTest(filters=filters, comments=comments):
                    self.assertEqual(
                        sorted(self.genes(filters, comments)), ["KRAS", "TP53"])
            for filters in ("y", "s"):
                with self.subTest(filters=filters, comments=comments):
                    self.assertEqual(self.genes(filters, comments), ["KRAS"])


if __name__ == "__main__":
    unittest.main()
