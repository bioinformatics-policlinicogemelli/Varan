#Copyright 2025 bioinformatics-policlinicogemelli

#Licensed under the Apache License, Version 2.0 (the "License");
#you may not use this file except in compliance with the License.
#You may obtain a copy of the License at

#    http://www.apache.org/licenses/LICENSE-2.0

#Unless required by applicable law or agreed to in writing, software
#distributed under the License is distributed on an "AS IS" BASIS,
#WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#See the License for the specific language governing permissions and
#limitations under the License.

"""Convert VCF CNV data into tab-delimited tables for analysis.

This script parses CNV (Copy Number Variation) data from VCF files and
converts them into flat table formats suitable for downstream processing.
It supports different VCF versions and handles edge cases such as negative
fold changes or missing values. It also logs unusual values for review.

Functions:
- is_positive: Check if a fold change is positive, with logging for negatives.
- vcf_to_table: Convert CNV data from a VCF to a simplified table format.
- vcf_to_table_fc: Enhanced version of vcf_to_table including gene and discrete info.
- load_table: Load a tab-delimited table into a Pandas DataFrame.
- main: Run the complete VCF to table conversion pipeline.

"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Dict, Optional

import pandas as pd
from loguru import logger
from sample_ids import ID_DTYPES

from cnv_focality import classify_focality


def is_positive(number: float, sample: str) -> bool:
    """Check if a number is positive, otherwise log a warning for the given sample.

    Parameters
    ----------
    number : float
        The value to check for positivity (e.g. a fold change).
    sample : str
        The sample ID related to the value.

    Returns
    -------
    bool
        True if the number is positive, False otherwise.

    """
    if number > 0:
        return True
    # Logged instead of appended to ./negative_FC.log, which landed in the
    # code folder (read-only when installed as a release).
    logger.warning(f"The sample {sample} has a Fold change in CNV with "
                   "negative value")
    return False


def extract_fc_from_fields(
    version: str,
    file_format: str,
    info: str,
    fields: list[str],
    sample: str,
    ) -> float | None:
    """Extract the fc value from a VCF record based on the VCF version and format.

    Parameters
    ----------
    version : str
        Version of the VCF file (e.g., "VCFv4.1", "VCFv4.2").
    file_format : str
        FORMAT field string from the VCF record, indicating the structure of
        sample-specific data.
    info : str
        Sample-specific data string corresponding to the FORMAT field.
    fields : list of str
        The full list of tab-separated values from the VCF line.
    sample : str
        Sample identifier, used for logging in case of errors.

    Returns
    -------
    float
        The extracted fold change (fc) value as a string (to be converted to float by
        the caller).

    Raises
    ------
    SystemExit
        If the VCF version is unsupported or expected keys are not found in the format
        strings.

    """
    if version == "VCFv4.1":
        if file_format == "FC":
            return fields[-1]
        return None
    if version == "VCFv4.2":
        format_infos = file_format.split(":")
        fc_position = format_infos.index("SM")
        sample_info = info.split(":")
        return sample_info[fc_position]

    version_number = version.split("v")[-1]
    logger.critical(
        f"The VCF file for sample {sample} is in an unsupported "
        f"version (v{version_number}). Supported versions: [4.1, 4.2]")
    sys.exit(1)


def extract_header_positions(header_line: str, sample: str) -> dict:
    """Extract column positions from the VCF header line.

    Parameters
    ----------
    header_line : str
        The line starting with '#' from the VCF file.
    sample : str
        The sample name to locate in the header.

    Returns
    -------
    dict
        Dictionary with column names as keys and their indices as values.

    """
    fields_names = [x.strip() for x in header_line.split("\t")]
    format_idx = fields_names.index("FORMAT")
    sample_columns = fields_names[format_idx + 1:]

    if sample in sample_columns:
        sample_format = fields_names.index(sample)
    elif len(sample_columns) == 1:
        # Every CNV VCF this codebase processes is tumor-only (no matched
        # NORMAL column), so there's never any ambiguity about which
        # column is "the sample" even when it isn't literally named after
        # it - e.g. a raw DRAGEN VCF names its one sample column after an
        # internal library id instead of the SAMPLE_ID Varan tracks it as.
        # Falling back to it positionally instead of failing outright only
        # matters for that single-sample case: with more than one sample
        # column (a real multi-sample VCF), which one to use genuinely is
        # ambiguous without a name match, so that case still raises below.
        logger.warning(
            f"CNV VCF's sample column is named '{sample_columns[0]}', not "
            f"'{sample}' - using it anyway since it's this file's only "
            "sample column.")
        sample_format = format_idx + 1
    else:
        msg = (f"Sample '{sample}' not found among this VCF's "
               f"{len(sample_columns)} sample columns "
               f"({', '.join(sample_columns)}) - can't tell which one it is.")
        raise ValueError(msg)

    return {
        "chrom": fields_names.index("#CHROM"),
        "info": fields_names.index("INFO"),
        "start": fields_names.index("POS"),
        "qual": fields_names.index("QUAL"),
        "alt": fields_names.index("ALT"),
        "format_infos": format_idx,
        "sample_format": sample_format,
    }


def vcf_to_table(vcf_file: str, table_file: str, sample: str, mode: str,
                 vcf_name: str | None = None) -> None:
    """Convert a VCF CNV file into a tab-delimited file with log2 fc values.

    Parameters
    ----------
    vcf_file : str
        Path to the input VCF file.
    table_file : str
        Path to the output table file.
    sample : str
        Sample ID, written in the table.
    mode : str
        File mode, "a" for append or "w" for write.
    vcf_name : str, optional
        Name of the sample in the VCF, if it is not the sample ID.

    Returns
    -------
    None

    """
    table_path = Path(table_file)
    vcf_path = Path(vcf_file)
    mode = "a" if table_path.exists() else "w"

    with vcf_path.open() as vcf, table_path.open(mode) as table:
        if mode != "a":
            table.write("ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\n")

        header_positions = {}

        for line in vcf:
            if line.startswith("##fileformat"):
                version = (line.split("=")[-1]).strip()

            if line.startswith("##"):
                continue

            if line.startswith("#"):
                header_positions = extract_header_positions(line, vcf_name or sample)
                continue

            fields = line.strip().split("\t")
            chrom = fields[header_positions["chrom"]].strip("chr")
            start = fields[header_positions["start"]]
            infos = fields[header_positions["info"]].split(";")
            end = next(info.split("=")[-1] for info in infos if "END" in info)
            qual = fields[header_positions["qual"]]
            info = fields[header_positions["sample_format"]]
            file_format = fields[header_positions["format_infos"]]

            fc = extract_fc_from_fields(version, file_format, info, fields, sample)

            if fc != ".":
                fc = float(fc)
                if is_positive(fc, sample):
                    log2fc = math.log2(fc)
                else:
                    fc = 0.0001
                    log2fc = math.log2(fc)
            else:
                continue

            table.write(f"{sample}\t{chrom}\t{start}\t{end}\t{qual}\t{log2fc}\n")


def parse_fc_and_gene(
    version: str,
    infos: list[str],
    sample_infos: str,
    file_format: str,
    fields: list[str],
    sample: str) -> tuple[str, str]:
    """Extract the fold change (FC) and gene name from VCF data fields.

    Parameters
    ----------
    version : str
        VCF file version.
    infos : list[str]
        List of semicolon-separated INFO field entries.
    sample_infos : str
        Sample-specific field content.
    file_format : str
        The FORMAT field value.
    fields : list[str]
        Entire parsed VCF line.
    sample : str
        Sample ID.

    Returns
    -------
    tuple[str, str]
        FC value and gene name.

    """
    if version == "VCFv4.1":
        gene = next(
            (info.split("=")[-1] for info in infos if "ANT" in info), "NA")
        fc = fields[-1] if file_format == "FC" else "."
    elif version == "VCFv4.2":
        # A default (rather than letting next() raise StopIteration) keeps
        # one row without a SEGID annotation from taking down the whole
        # file: an unhandled exception here previously propagated out of
        # vcf_to_table_fc() and aborted ALL of THIS sample's seg.fc.txt
        # rows - even the ones already written - while vcf_to_table()
        # (which doesn't need SEGID) had already finished writing the
        # sample's full .seg file moments earlier. That's how a sample can
        # end up present in data_cna_hg19.seg but missing (or partial) in
        # data_cna_hg19.seg.fc.txt.
        gene = next(
            (info.split("=")[-1] for info in infos if "SEGID" in info), "NA")
        format_infos = file_format.split(":")
        sample_infos_split = sample_infos.split(":")
        fc_position = format_infos.index("SM")
        fc = sample_infos_split[fc_position]
    else:
        version_number = version.split("v")[-1]
        logger.critical(
            f"The VCF file for sample {sample} is in an unsupported version "
            f"(v{version_number}).")
        sys.exit(1)
    return fc, gene


def load_tc_lookup(sample_info_path: Path) -> tuple[dict[str, float], Optional[str]]:
    """Load every sample's TC (tumor cellularity, as a 0-1 fraction) from
    sample.tsv ONCE for the whole batch, instead of re-reading/re-checking
    it inside vcf_to_table_fc() on every single sample - which previously
    also re-logged the same "no TC info at all" warning once per sample.

    Parameters
    ----------
    sample_info_path : Path
        Directory containing the batch's sample.tsv.

    Returns
    -------
    tuple[dict[str, float], str | None]
        A `{SAMPLE_ID: tc_fraction}` map (only for samples that actually
        have a usable TC value), and either None (TC info is available,
        so a per-sample gap is a real per-sample fact worth its own
        warning) or a single reason string to log once for the whole
        batch when TC isn't available at all (missing sample.tsv or
        missing TC column).
    """
    sample_info_path = Path(sample_info_path)
    if not sample_info_path.exists():
        return {}, f"Sample info file {sample_info_path} not found"

    tc_tbl = pd.read_csv(Path(sample_info_path, "sample.tsv"), sep="\t",
                         dtype={"SAMPLE_ID": str})
    if "TC" not in tc_tbl.columns:
        return {}, f"Column 'TC' not found in {sample_info_path}"

    tc_by_sample = {}
    for _, row in tc_tbl.iterrows():
        if pd.isna(row["TC"]):
            continue
        tc_by_sample[row["SAMPLE_ID"]] = float(row["TC"]) / 100
    return tc_by_sample, None


def vcf_to_table_fc(tc_lookup: Dict[str, float], vcf_file: str, table_file: str, sample: str, mode: str,
                    vcf_name: str | None = None) -> None:
    """Convert VCF CNV to table format with FC, gene, discrete, and CNV adjusted/unadjusted values.

    Parameters
    ----------
    tc_lookup : dict[str, float]
        `{SAMPLE_ID: tc_fraction}` map for the whole batch, from
        load_tc_lookup() - a sample missing from it gets an unadjusted-
        only CN (logging that gap is the caller's responsibility, since it
        can decide whether it's a per-sample or a whole-batch fact).
    vcf_file : str
        Path to the input VCF file.
    table_file : str
        Path to the output table file.
    sample : str
        Sample ID, written in the table.
    mode : str
        File mode, "a" for append or "w" for write.
    vcf_name : str, optional
        Name of the sample in the VCF, if it is not the sample ID.

    Returns
    -------
    None
    """
    table_path = Path(table_file)
    vcf_path = Path(vcf_file)

    sample_tc = tc_lookup.get(sample)

    mode = "a" if table_path.exists() else "w"
    with vcf_path.open() as vcf, table_path.open(mode) as table:
        if mode != "a":
            table.write(
                "ID\tchrom\tloc.start\tloc.end\tnum.mark\tseg.mean\tFC\tgene\t"
                "discrete\tcnv_unadjusted\tcnv_adjusted\tcnv_class\n")

        for line in vcf:
            if line.startswith("##fileformat"):
                version = (line.split("=")[-1]).strip()

            if line.startswith("##"):
                continue

            if line.startswith("#"):
                positions = extract_header_positions(line, vcf_name or sample)
                chrom_position = positions["chrom"]
                info_position = positions["info"]
                start_position = positions["start"]
                qual_position = positions["qual"]
                alt_position = positions["alt"]
                format_position = positions["format_infos"]
                sample_position = positions["sample_format"]
                continue

            fields = line.strip().split("\t")
            chrom = fields[chrom_position].strip("chr")
            start = fields[start_position]
            infos = fields[info_position].split(";")
            end = next(info.split("=")[-1] for info in infos if "END" in info)
            qual = fields[qual_position]
            alt = fields[alt_position]
            file_format = fields[format_position]
            sample_infos = fields[sample_position]

            fc, gene = parse_fc_and_gene(
                version,
                infos,
                sample_infos,
                file_format,
                fields,
                sample)

            if fc == "." or fc is None:
                continue
            fc = float(fc)
            if not is_positive(fc, sample):
                fc = 0.0001
            log2fc = math.log2(fc)

            cn_unadjusted = round(2 * fc)
            
            if sample_tc is not None and sample_tc > 0:
                cn_adjusted = round(2 + 2 * (fc - 1) / sample_tc)
                if cn_adjusted < 0:
                    cn_adjusted = 0
            else:
                cn_adjusted = "NA"

            ########################
            # manage discrete data #
            ########################
            if alt == "<DUP>":
                discr = "2"
            elif alt == "<DEL>":
                discr = "-2"
            else:
                discr = "0"

            cnv_class = classify_focality(chrom, start, end)
            cnv_class = cnv_class if cnv_class is not None else "NA"

            table.write(
                f"{sample}\t{chrom}\t{start}\t{end}\t{qual}\t{log2fc}\t{fc}\t{gene}\t"
                f"{discr}\t{cn_unadjusted}\t{cn_adjusted}\t{cnv_class}\n")


def lists_all_genes(vcf_file: str) -> bool:
    """Tell whether a CNV VCF has a record for every analysed gene.

    DRAGEN (Illumina TSO500 solid and ctDNA) writes one record per gene of the
    panel, altered or not. Other sources may list only some of the genes.

    Args:
        vcf_file (str): Path to the CNV VCF.

    Returns:
        bool: True if the file was written by DRAGEN.

    """
    with Path(vcf_file).open() as vcf:
        for line in vcf:
            if not line.startswith("##"):
                break
            if line.startswith("##DRAGENVersion"):
                return True
    return False


def load_table(file_path: str) -> pd.DataFrame:
    """Load a tab-delimited table file into a Pandas DataFrame.

    Parameters
    ----------
    file_path : str
        Path to the file to be read.

    Returns
    -------
    pd.DataFrame
        DataFrame containing the table contents.

    """
    return pd.read_csv(file_path, sep="\t", header=0, dtype=ID_DTYPES)


def main(my_input: str, my_output: str, sample: str, mode: str) -> None:
    """Run the full VCF to table conversion pipeline for a sample.

    Parameters
    ----------
    my_input : str
        Path to the input VCF file.
    my_output : str
        Path to the output table file.
    sample : str
        Sample ID to process.
    mode : str
        Mode to open the output file: 'a' for append, 'w' for write.

    Returns
    -------
    None

    """
    vcf_to_table(my_input, my_output, sample, mode)
    vcf_to_table_fc(my_input, my_output, sample, mode)
