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

"""Main validation and post-processing script for cBioPortal data preparation.

This script provides a set of utility functions used to validate study folders.
It verifies file structure, performs validation through cBioPortal's
`validateData.py`, generates plots and reports, handles optional compression
of SNV/MAF data, and performs clean-up of intermediate files.

Modules imported include:
- `subprocess`, `os`, `shutil`, and `zipfile` for file and process management.
- `loguru` for logging.
- Custom imports for report generation, filtering, and plotting.

Functions include:
- `cbio_validation`: Wraps validation script and parses output.
- `clean_multi`: Deletes intermediate files or directories.
- `validate_folder_log`: Checks for required files in the study folder.
- `validate_output`: Orchestrates full validation and reporting workflow.
- `copy_maf`: Copies and optionally zips MAF files based on config.

Configuration is read from `conf.ini` using `ConfigParser`.

"""

from __future__ import annotations

import collections
import os
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

from file_copy import copy_content

import pandas as pd
from loguru import logger

from config_loader import get_config
from Create_graphs import create_barplots
from filter_clinvar import check_bool
from populate_case_lists import add_profiled
from write_report import write_report_main
from sample_ids import ID_DTYPES


def cbio_validation(output_folder: str) -> str:
    """Execute cBioPortal's validateData.py script on the specified output folder.

    Args:
        output_folder (str): The folder containing the study files to be validated.

    Behavior:
        - Runs a subprocess to invoke the cBioPortal validator.
        - Logs different outcomes based on the validator's return code.
        - Generates an HTML report in the output folder (report_validate.html).

    Returns:
        str: "PASS" (no errors/warnings), "REVIEW" (warnings only) or "FAIL"
            (errors) - or "UNKNOWN" if the validator subprocess itself couldn't
            be started. This never blocks the pipeline: a failed/reviewed
            validation is reported, not raised - Varan studies are used for
            more than just cBioPortal upload, so the run must still finish.

    """
    config = get_config()

    logger.info("Starting validation... ")
    logger.warning("Warning: succeeding files may still fail to load (correctly).")

    output_path = Path(output_folder)
    report_path = output_path / "report_validate.html"
    validator_path = Path(__file__).resolve().parent / "importer" / "validateData.py"

    try:
        result = subprocess.run(
            [
                sys.executable,
                str(validator_path),
                "-s", str(output_path),
                "-n",
                "-html", str(report_path),
                "-v",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
    except subprocess.SubprocessError as e:
        logger.error(f"Validation subprocess failed to start: {e}")
        return "UNKNOWN"

    if result.returncode == 1:
        logger.error(
            f"cBioPortal validation FAILED: {result.stderr.strip()} "
            f"Check {report_path} for details. Continuing anyway - see the "
            "Warnings section of the report for the study's validation status.",
        )
        return "FAIL"
    if result.returncode in (2, 3):
        logger.warning(
            f"cBioPortal validation needs REVIEW: {result.stderr.strip()} "
            f"Check {report_path} for details.",
        )
        return "REVIEW"
    if result.returncode == 0:
        logger.success(
            "The validation proceeded without errors and warnings! "
            "The study is ready to be uploaded!",
        )
        return "PASS"
    return "UNKNOWN"

def clean_multi(input_folder: str, folder: str, file: str) -> None:
    """Remove a specified file or directory from a nested path.

    Args:
        input_folder (str): Base directory path.
        folder (str): Subfolder name inside input_folder.
        file (str): File or subdirectory name to be removed.

    Behavior:
        - Deletes file or folder if it exists at the constructed path.

    """
    mypath = Path(input_folder) / folder / file

    if mypath.exists() and mypath.is_dir():
        shutil.rmtree(mypath)
    elif mypath.exists() and mypath.is_file():
        mypath.unlink()


def validate_folder_log(folder: str) -> None:
    """Validate the folder against required files for cBioPortal data upload.

    This function checks the contents of the folder against a set of required
    files for different categories (e.g., Patient, Study, CNA, Fusion, SNV)
    that are necessary for uploading data to cBioPortal. It logs any missing
    files and provides a success message if all required files are present.

    Args:
        folder (str): Path to the folder to be validated.
        logfile (str): Path to the log file where validation messages will be logged.

    Notes:
        - The function checks the presence of required files within the specified
        'folder' and its subdirectories.
        - Required file paths are defined for each category in the 'required_files'
        dictionary.
        - If any required file is missing, a warning message is logged along with the
        missing file names.
        - If all required files are present for all categories, a success message is
        logged.

    Example:
        >>> validate_folder_log('data_folder/', 'validation_log.txt')

    """
    folder_path = Path(folder)
    list_files = []

    for item in folder_path.iterdir():
        if item.is_dir():
            subfiles = [f"{item.name}/{subitem.name}" for subitem in item.iterdir()]
            list_files.extend(subfiles)
        else:
            list_files.append(item.name)

    required_files = {
        "Patient": [
            "data_clinical_patient.txt",
            "meta_clinical_patient.txt",
        ],
        "Study": [
            "data_clinical_sample.txt",
            "meta_study.txt",
            "meta_clinical_sample.txt",
        ],
        "CNA": [
            "case_lists/cases_cna.txt",
            "data_cna.txt",
            "data_cna_hg19.seg",
            "meta_cna.txt",
            "meta_cna_hg19_seg.txt",
        ],
        "Fusion": [
            "case_lists/cases_sv.txt",
            "data_sv.txt",
            "meta_sv.txt",
        ],
        "SNV": [
            "case_lists/cases_sequenced.txt",
            "data_mutations_extended.txt",
            "meta_mutations_extended.txt",
        ],
    }

    result_all = {}
    for category, required in required_files.items():
        missing = [f for f in required if f not in list_files]
        result_all[category] = len(missing) == 0

        if missing:
            logger.warning(f"Missing file(s) for {category} from {folder}:")
            for f in missing:
                logger.warning(f"- {f}")

    if all(result_all.values()):
        logger.success("Folder contains all required files for cBioportal")


def validate_output(
    folder: str,
    varan_input: tuple | list | None,
    multi: bool,
    block2: bool = False,
    cancer: str | None = None,
    oncokb: str | None = None,
    filters: dict | None = None,
    start_time: str = "",
    vcf_type: str | None = None,
) -> int:
    """Perform complete validation and post-processing for a cBioPortal study folder.

    Args:
        folder (str): Path to the folder to be validated.
        varan_input (tuple or None): Original input folder structure, used for cleanup.
        multi (bool): Whether multiple samples are present.
        block2 (bool): Flag to skip optional report generation steps.
        cancer (str or None): Cancer type to include in the report.
        oncokb (str or None): OncoKB configuration, if any.
        filters (dict or None): Filter configuration used in report generation.

    Behavior:
        - Validates required files.
        - Runs cBioPortal validator.
        - Generates plots and report.
        - Optionally zips and removes SNV/MAF/temp folders.
        - Cleans up temporary input files.

    Returns:
        int: Number of variants used in report (from plot function). A failed or
            reviewed cBioPortal validation never raises - it's surfaced instead
            in the Warnings section of the generated report.

    """
    # Fetched locally rather than relying on the module-level `config`
    # captured at import time - matches cbio_validation's own pattern, so
    # this can't go stale relative to config_loader.set_config_path() the
    # way a module-level capture could.
    config = get_config()

    validate_folder_log(folder)
    validation_status = cbio_validation(folder)

    cases_path = Path(folder) / "case_lists"
    if cases_path.exists() and not any(cases_path.iterdir()):
        shutil.rmtree(cases_path)

    # Validation failing/needing review is reported (see validation_status in the
    # report's Warnings section, and report_validate.html for detail) but never
    # blocks the run - Varan studies are used for more than just cBioPortal
    # upload, so processing must finish either way.
    number_for_graph = int(create_barplots(folder))
    if not block2:
        write_report_main(
            folder, cancer, filters, number_for_graph, oncokb, start_time,
            validation_status, vcf_type)

        maf_path = Path(folder) / "maf"
        snv_path = Path(folder) / "snv_filtered"
        temp_path = Path(folder) / "temp"

        if maf_path.exists():
            zip_maf = config.get("Zip", "ZIP_MAF")
            zip_maf = check_bool(zip_maf)
            if not any(maf_path.iterdir()):
                shutil.rmtree(maf_path)

            elif zip_maf:
                logger.info("Zipping maf folder...")
                shutil.make_archive(maf_path, "zip", maf_path)
                logger.info("Deleting unzipped maf folder...")
                shutil.rmtree(maf_path)

        zip_snv_filtered = config.get("Zip", "ZIP_SNV_FILTERED")
        zip_snv_filtered = check_bool(zip_snv_filtered)

        if snv_path.exists() and zip_snv_filtered:
            logger.info("Zipping snv_filtered folder...")
            shutil.make_archive(str(snv_path), "zip", str(snv_path))
            logger.info("Deleting unzipped snv_filtered folder...")
            shutil.rmtree(snv_path)

        if temp_path.exists():
            shutil.rmtree(temp_path)

        if multi and varan_input is not None:
            clean_multi(varan_input[0], "CNV", "single_sample_vcf")
            clean_multi(varan_input[0], "CNV", "sample_id.txt")
            clean_multi(varan_input[0], "SNV", "single_sample_vcf")
            clean_multi(varan_input[0], "SNV", "sample_id.txt")

    return number_for_graph


def copy_maf(oldpath: str, output: str, copy_maf: bool, zip_maf: bool) -> None:
    """Copy MAF files from a previous path to the output folder.

    Args:
        oldpath (str): Path to the original MAF folder or ZIP archive.
        output (str): Output directory where MAF files will be copied.
        copy_maf (bool): Whether to copy the MAF files (from config, unused directly
        here).
        zip_maf (bool): Whether to compress MAF files after copying.

    Behavior:
        - Extracts ZIP if needed.
        - Matches sample IDs and copies the corresponding MAF files.
        - Recompresses the MAF folder if configured.

    Notes:
        - Reads SAMPLE_IDs from `data_clinical_sample.txt` in output folder.
        - Dynamically detects file suffix shared across MAF files.

    """
    # Fetched locally, not from the module-level `config` - see validate_output.
    config = get_config()

    copy_maf = config.get("Zip", "COPY_MAF")
    copy_maf = check_bool(copy_maf)
    if not copy_maf:
        return

    clin_sample = pd.read_csv(
        Path(output) / "data_clinical_sample.txt", sep="\t", header=4, dtype=ID_DTYPES)
    sample_ids = clin_sample["SAMPLE_ID"]

    maf_dir = Path(oldpath) / "maf"
    maf_zip_path = Path(oldpath) / "maf.zip"
    output_maf_dir = Path(output) / "maf"
    final_zip = Path(output) / "maf.zip"

    zip_maf = config.get("Zip", "ZIP_MAF")
    zip_maf = check_bool(zip_maf)

    # The source study is only read. A zipped MAF folder is extracted into a
    # temporary folder inside the output, removed afterwards. (It used to be
    # extracted into <source>/maf and that folder deleted at the end: that
    # wrote into the source study, failed on a read-only one, raced with
    # other runs on the same study and could delete a maf/ folder the study
    # already had.)
    with tempfile.TemporaryDirectory(prefix=".maf_source_", dir=output) as tmp:
        if maf_zip_path.exists():
            source_maf_dir = Path(tmp)
            extract_maf_zip_if_needed(maf_zip_path, source_maf_dir)
        else:
            source_maf_dir = maf_dir

        if not source_maf_dir.exists():
            logger.warning(f"Unable to locate the MAF folder in {oldpath}.")
            logger.warning("MAF files will not be copied.")
            return

        output_maf_dir.mkdir(parents=True, exist_ok=True)
        if zip_maf and final_zip.exists():
            with zipfile.ZipFile(final_zip, "r") as zip_existing:
                zip_existing.extractall(output_maf_dir)

        common_suffix = detect_common_suffix(source_maf_dir, sample_ids)
        if common_suffix is None:
            logger.warning(
                "Could not auto-detect a MAF filename suffix from any sample_id in "
                f"{oldpath}; falling back to the default '.hard-filtered.FILTERED.vcf.maf'.")
            common_suffix = ".hard-filtered.FILTERED.vcf.maf"

        copied = 0
        for sample in sample_ids:
            file_name = f"{sample}{common_suffix}"
            old_file = source_maf_dir / file_name
            new_file = output_maf_dir / file_name
            if old_file.exists():
                copy_content(old_file, new_file)
                copied += 1

        if copied == 0 and len(sample_ids) > 0:
            logger.warning(
                f"0 of {len(sample_ids)} expected MAF files were copied from {oldpath} "
                f"(suffix used: '{common_suffix}') - maf.zip may end up empty.")

    if zip_maf:
        logger.info(f"Zipping MAF files to {final_zip}...")
        zip_maf_files(output_maf_dir, final_zip)


def extract_maf_zip_if_needed(maf_zip_path: Path, maf_dir: Path) -> None:
    """Extract MAF ZIP archive if it exists.

    Args:
        maf_zip_path (Path): Path to the ZIP archive containing MAF files.
        maf_dir (Path): Directory where the MAF files will be extracted.

    Behavior:
        - Extracts the ZIP archive to the target directory if it exists.

    """
    if maf_zip_path.exists():
        with zipfile.ZipFile(maf_zip_path, "r") as zip_maf_file:
            zip_maf_file.extractall(maf_dir)


def detect_common_suffix(maf_dir: Path, sample_ids: list[str]) -> str | None:
    """Detect the most common suffix among MAF files based on sample IDs.

    Args:
        maf_dir (Path): Directory containing MAF files.
        sample_ids (list[str]): List of sample identifiers.

    Returns:
        str | None: The most common file suffix associated with the sample IDs,
            or None if no MAF filename contains any of the sample IDs at all.

    Behavior:
        - Iterates through MAF files and identifies the most frequent suffix
          following each sample ID. The sample ID is matched anywhere in the
          filename (not only at the start), so a filename with a prefix before
          the sample ID (e.g. "run123_SAMPLE1.hard-filtered...maf") is still
          detected correctly.

    """
    sorted_samples = sorted(sample_ids, key=len, reverse=True)
    suffix_counter = collections.Counter()

    for file_path in maf_dir.iterdir():
        file_name = file_path.name
        for sample in sorted_samples:
            if sample in file_name:
                candidate = file_name.split(sample, 1)[1]
                if candidate:
                    suffix_counter[candidate] += 1
                break

    if not suffix_counter:
        return None
    common_suffix, _ = suffix_counter.most_common(1)[0]
    return common_suffix


def zip_maf_files(output_maf_dir: Path, zip_path: Path) -> None:
    """Compress the MAF directory into a ZIP archive.

    Args:
        output_maf_dir (Path): Path to the directory containing MAF files to compress.
        zip_path (Path): Destination path for the resulting ZIP file.

    Behavior:
        - Recursively compresses all files in the MAF directory.
        - Deletes the original uncompressed directory after zipping.

    """
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zip_ref:
        for root, _, files in os.walk(output_maf_dir):
            for file in files:
                file_path = Path(root) / file
                arcname = os.path.relpath(file_path, output_maf_dir)
                zip_ref.write(file_path, arcname)
    shutil.rmtree(output_maf_dir)


def remove_meta(output: str | Path) -> None:
    """Check existence of files and deletes metadatas if it doesn't.

    For each key-value pair in the internal mapping, the function checks whether
    the key file exists. If not, the corresponding value file is deleted.

    Parameters:
    ----------
    output : str or Path
        Path to the output directory where the files are located.
    """
    output = Path(output)

    file_map = {
        "data_cna_hg19.seg": "meta_cna_hg19_seg.txt",
        "data_mutations_extended.txt": "meta_mutations_extended.txt",
        "data_sv.txt": "meta_sv.txt",
        "data_cna.txt": "meta_cna.txt",
        "data_exon_brca_cna.txt": "meta_exon_brca_cna.txt",
    }

    for data_file, meta_file in file_map.items():
        data_path = output / data_file
        meta_path = output / meta_file

        if not data_path.exists() and meta_path.exists():
                meta_path.unlink()


def check_all_data(
    output_folder: str | Path,
    profiled: dict[str, list[str]] | None = None) -> None:
    """Check data files in the specified output folder.

    For each file in the list, if the file exists and contains only one data row,
    it is considered incomplete or invalid and is deleted. The mutation table is
    kept with only the header if samples of the study were analysed for mutations:
    without it cBioPortal shows them as not profiled.

    Parameters:
    ----------
    output_folder : str or Path
        Path to the directory containing the data files to be checked.
    profiled : dict[str, list[str]], optional
        Samples analysed, per data type (see profiled_from_case_lists).

    """
    output_folder = Path(output_folder)

    file_to_delete = [
        "data_cna_hg19.seg",
        "data_cna_hg19.seg.fc.txt",
        "data_cna.txt",
        "data_mutations_extended.txt",
        "data_sv.txt",
        "data_exon_brca_cna.txt",
        "exon_CNA_data.txt"]

    for filename in file_to_delete:
        file_path = output_folder / filename
        if file_path.exists():
            try:
                file_df = pd.read_csv(file_path, sep="\t", dtype=ID_DTYPES)
                if len(file_df) < 1:
                    if (filename == "data_mutations_extended.txt"
                            and add_profiled(output_folder, [],
                                             (profiled or {}).get("sequenced"))):
                        logger.info("No mutations in the samples analysed for them: "
                                    "data_mutations_extended.txt has only the header")
                        continue
                    file_path.unlink()
            except pd.errors.EmptyDataError as e:
                logger.warning(f"{filename} is empty or unreadable ({e}). Removing it.")
                file_path.unlink()
