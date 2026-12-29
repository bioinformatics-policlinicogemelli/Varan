"""Match the VCF files of a run to the samples of sample.tsv.

File names are never used to guess the sample. A VCF belongs to the sample
whose snv_path/cnv_path names it. If the path is empty (input folder) or for
the files split from a multi-sample VCF, the sample name in the VCF header
must be identical to a SAMPLE_ID.

The matches are saved in the study (service/vcf_samples.tsv), since the OncoKB
annotation needs the sample of each MAF file.
"""

from __future__ import annotations

import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from loguru import logger

MATCHES_FILE = Path("service") / "vcf_samples.tsv"
# Read by write_report
OTHER_NAME_LOG = "vcf_sample_names.log"


@dataclass(frozen=True)
class VcfSample:
    """Sample of a VCF: its SAMPLE_ID and its name in the VCF header."""

    sample_id: str
    vcf_name: str


def names_in_vcf(vcf: Path) -> list[str]:
    """Return the sample names in the #CHROM line of a VCF."""
    with Path(vcf).open() as file:
        for line in file:
            if line.startswith("#CHROM"):
                return [name.strip() for name in line.split("\t")[9:]]
            if not line.startswith("#"):
                break
    return []


def match_vcfs(
    vcfs: list[Path], samples: pd.DataFrame, path_column: str,
    folder: bool = False, multiple: bool = False) -> dict[str, VcfSample]:
    """Return the sample of each VCF file.

    Args:
        vcfs (list[Path]): The VCF files of the run.
        samples (pd.DataFrame): The sample.tsv table.
        path_column (str): "snv_path" or "cnv_path".
        folder (bool): The input is a folder: a path must name one of vcfs.
        multiple (bool): The files come from a multi-sample VCF: paths are
            not used.

    Returns:
        dict[str, VcfSample]: The sample of each file, by file name.

    Raises:
        ValueError: If a file does not match exactly one sample.

    """
    rows = samples.fillna("").astype(str)
    sample_ids = set(rows["SAMPLE_ID"].str.strip()) - {""}
    declared = defaultdict(set)
    if not multiple:
        for sample_id, path in zip(rows["SAMPLE_ID"], rows[path_column]):
            if path.strip():
                declared[Path(path.strip()).name].add(sample_id.strip())

    problems = [
        f"{name}: same file name for {', '.join(sorted(ids))}"
        for name, ids in declared.items() if len(ids) > 1]
    if folder:
        found = {Path(vcf).name for vcf in vcfs}
        problems += [
            f"{name}: in {path_column} of {', '.join(sorted(ids))}, but not in "
            "the input folder"
            for name, ids in declared.items() if name not in found]

    matches = {}
    files_of = defaultdict(list)
    for vcf in sorted(map(Path, vcfs)):
        names = names_in_vcf(vcf)
        if len(declared[vcf.name]) > 1:
            continue
        if declared[vcf.name]:
            sample_id = next(iter(declared[vcf.name]))
            if len(names) > 1 and sample_id not in names:
                problems.append(
                    f"{vcf.name}: has {len(names)} samples, none is {sample_id}")
                continue
            vcf_name = names[0] if len(names) == 1 else sample_id
        else:
            candidates = [name for name in names if name in sample_ids]
            if len(candidates) != 1:
                problems.append(
                    f"{vcf.name}: the sample name in the VCF "
                    f"({', '.join(names) or 'none'}) is not one SAMPLE_ID")
                continue
            sample_id = vcf_name = candidates[0]
        matches[vcf.name] = VcfSample(sample_id, vcf_name)
        files_of[sample_id].append(vcf.name)

    problems += [
        f"{', '.join(files)}: more than one file for {sample_id}"
        for sample_id, files in files_of.items() if len(files) > 1]
    if problems:
        msg = (f"VCF files that do not match exactly one sample: "
               f"{'; '.join(problems)}. Check SAMPLE_ID and {path_column} in "
               "sample.tsv.")
        raise ValueError(msg)
    return matches


def save_matches(
    output_folder: str, matches: dict[str, dict[str, VcfSample]]) -> None:
    """Write the matches of a run in the study and warn about other names.

    Args:
        output_folder (str): The study folder.
        matches (dict): Result of match_vcfs() for "SNV" and "CNV".

    """
    rows = [
        (kind, file, match.sample_id, match.vcf_name)
        for kind, files in matches.items() for file, match in files.items()]
    path = Path(output_folder) / MATCHES_FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=["TYPE", "FILE", "SAMPLE_ID", "NAME_IN_VCF"]).to_csv(
        path, sep="\t", index=False)

    other_names = [
        f"{sample_id}: {file} contains the sample {vcf_name}"
        for _, file, sample_id, vcf_name in rows if vcf_name != sample_id]
    log = Path(output_folder) / OTHER_NAME_LOG
    log.unlink(missing_ok=True)
    if other_names:
        logger.warning(
            "VCF files with a sample name other than the SAMPLE_ID. The data "
            "are written under the SAMPLE_ID, check that the files are the "
            f"right ones: {'; '.join(other_names)}")
        log.write_text("\n".join(other_names) + "\n")


def read_snv_samples(output_folder: str) -> dict[str, str]:
    """Return the SAMPLE_ID of each SNV file saved by save_matches()."""
    table = pd.read_csv(
        Path(output_folder) / MATCHES_FILE, sep="\t", dtype=str,
        keep_default_na=False)
    table = table[table["TYPE"] == "SNV"]
    return dict(zip(table["FILE"], table["SAMPLE_ID"]))


def sample_of_maf(maf_name: str, snv_samples: dict[str, str]) -> str | None:
    """Return the SAMPLE_ID of a MAF file, None if it is not of this run.

    MAF files are named <VCF name>.maf. The VCF may be one made by Varan from
    the input one: X.FILTERED.vcf (-f d) or X.colocated_layer1.vcf.
    """
    name = maf_name.removesuffix(".maf").removesuffix("_OncoAnnotated")
    if name in snv_samples:
        return snv_samples[name]
    stem = re.sub(r"(\.FILTERED|\.colocated_layer\d+)+$", "",
                  name.removesuffix(".vcf"))
    return next(
        (sample_id for file, sample_id in snv_samples.items()
         if file.replace(".vcf", "") == stem), None)
