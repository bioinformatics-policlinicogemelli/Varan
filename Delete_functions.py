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

"""Clean clinical and genomic data by removing specific sample entries.

This module provides utility functions to remove samples from clinical,
genomic, and case list files. It ensures consistency by updating all relevant
files after removing given sample IDs. Intended for use in bioinformatics
pipelines for study customization or data sanitization.

"""

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from loguru import logger
from sample_ids import ID_DTYPES


def delete_clinical_samples(
    file_path: str,
    sample_ids: list[str],
    output_folder: str) -> None:
    """Remove specific samples from clinical sample data.

    Args:
        file_path (str): Path to input clinical sample file (TSV format).
        sample_ids (list[str]): List of sample IDs to remove.
        output_folder (str): Directory to save the updated clinical sample file.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t", dtype=ID_DTYPES)
    idx_sample = np.argwhere(file.to_numpy() == "SAMPLE_ID")[0][1]
    filtered = file[~file.iloc[:, idx_sample].astype(str).isin(sample_ids)]
    output_path = Path(output_folder) / "data_clinical_sample.txt"
    filtered.to_csv(
        output_path,
        index=False,
        sep="\t",
    )


def delete_clinical_patient(
    oldpath: str,
    sample_ids: list[str],
    output_folder: str) -> None:
    """Remove patient entries associated with specific sample IDs.

    Args:
        oldpath (str): Directory containing input patient and sample files.
        sample_ids (list[str]): List of sample IDs used for patient filtering.
        output_folder (str): Directory to save the updated clinical patient file.

    Returns:
        None

    """
    oldpath = Path(oldpath)
    file = pd.read_csv(oldpath / "data_clinical_patient.txt", sep="\t", dtype=ID_DTYPES)
    sample = pd.read_csv(oldpath / "data_clinical_sample.txt", sep="\t", dtype=ID_DTYPES)

    idx_sample = np.argwhere(sample.to_numpy() == "SAMPLE_ID")[0][1]
    idx_patient = np.argwhere(sample.to_numpy() == "PATIENT_ID")[0][1]

    patient_ids = list(
        sample[
            sample.iloc[:, idx_sample].astype(str).isin(sample_ids)
        ].iloc[:, idx_patient])
    sample_ids = list(
        sample[
            sample.iloc[:, idx_sample].astype(str).isin(sample_ids)
            ].iloc[:, idx_sample])

    filtered_sample = sample.iloc[:, idx_patient].astype(str).isin(patient_ids)
    if len(sample[filtered_sample]) > len(sample_ids):
        pzt_list=sample[sample.iloc[:, idx_patient].astype(str).isin(patient_ids)]
        # keep=False flags every row of every patient that appears more than
        # once in pzt_list (i.e. every patient with more total samples than
        # just the one(s) being removed) - collecting all of them, not just
        # the first, is required below to protect every such patient's row
        # from deletion, not only the first one encountered.
        pzt_dup = list(
            pzt_list[
                pzt_list.duplicated(subset=sample.columns[idx_patient], keep=False)
                ].iloc[:, idx_patient].unique())

        for p_dup in pzt_dup:
            df_dup = pzt_list[pzt_list.iloc[:, idx_patient] == p_dup]
            if len(
                df_dup[
                    df_dup.iloc[:, idx_sample].astype(str).isin(sample_ids)
                    ])<df_dup.shape[0]:
                patient_ids.remove(p_dup)

    filtered = file[~file.iloc[:, 0].astype(str).isin(patient_ids)]
    output_path = Path(output_folder) / "data_clinical_patient.txt"
    filtered.to_csv(output_path, index=False, sep="\t", na_rep="NaN")


def delete_cna_hg19(file_path: str, sample_ids: list[str], output_folder: str) -> None:
    """Remove copy number alteration entries (hg19 format) by sample ID.

    Args:
        file_path (str): Path to the input CNA hg19 file (TSV format).
        sample_ids (list[str]): List of sample IDs to exclude.
        output_folder (str): Directory to save the filtered CNA file.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t", dtype=ID_DTYPES)
    filtered = file[~file["ID"].astype(str).isin(sample_ids)]
    output_path = Path(output_folder) / "data_cna_hg19.seg"
    filtered.to_csv(output_path, index=False, sep="\t")


def delete_cna_hg19_fc(
    file_path: str,
    sample_ids: list[str],
    output_folder: str) -> None:
    """Remove CNA entries (hg19.fc format) associated with specific sample IDs.

    Args:
        file_path (str): Path to the input CNA hg19.fc file (TSV format).
        sample_ids (list[str]): List of sample IDs to exclude.
        output_folder (str): Directory to save the updated file.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t", dtype=ID_DTYPES)
    filtered = file[~file["ID"].astype(str).isin(sample_ids)]

    output_path = Path(output_folder) / "data_cna_hg19.seg.fc.txt"
    filtered.to_csv(output_path, index=False, sep="\t")


def delete_exon_brca_cna(
    file_path: str, sample_ids: list[str], output_folder: str) -> None:
    """Remove sample columns from the BRCA exon-level CNV Generic Assay matrix.

    Mirrors delete_cna, but for data_exon_brca_cna.txt's shape: two leading
    id columns (ENTITY_STABLE_ID, NAME) followed by one column per sample,
    instead of data_cna.txt's single leading Hugo_Symbol column - so it
    can't reuse delete_cna directly.

    Args:
        file_path (str): Path to data_exon_brca_cna.txt.
        sample_ids (list[str]): List of sample IDs whose columns to remove.
        output_folder (str): Directory to save the updated file.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t")
    filtered = file.drop(columns=sample_ids, errors="ignore")
    output_path = Path(output_folder) / "data_exon_brca_cna.txt"
    filtered.to_csv(output_path, sep="\t", index=False)


def delete_cna(file_path: str, sample_ids: list[str], output_folder: str) -> None:
    """Remove copy number alteration columns for given sample IDs.

    Args:
        file_path (str): Path to the input CNA matrix file (TSV format).
        sample_ids (list[str]): List of sample IDs whose columns to remove.
        output_folder (str): Directory to save the updated CNA matrix.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t", index_col=0, dtype=ID_DTYPES)
    filtered = file.drop(columns=sample_ids, axis=1, errors="ignore")
    # Genes without alterations are kept: a table without rows is deleted as
    # empty, and its samples would no longer count as analysed for CNA.
    if filtered.columns.empty:
        logger.warning("No remaining sample has CNA data: data_cna.txt is not "
                       "written.")
        return
    output_path = Path(output_folder) / "data_cna.txt"
    filtered.to_csv(output_path, sep="\t")


def delete_mutations(file_path: str, sample_ids: list[str], output_folder: str) -> None:
    """Remove mutation entries for specific tumor sample barcodes.

    Args:
        file_path (str): Path to the mutation file (TSV format).
        sample_ids (list[str]): Tumor sample barcodes to remove.
        output_folder (str): Directory to save the filtered mutation file.

    Returns:
        None

    """
    file = pd.read_csv(file_path, sep="\t", dtype=str)
    filtered = file[~file["Tumor_Sample_Barcode"].astype(str).isin(sample_ids)]
    output_path = Path(output_folder) / "data_mutations_extended.txt"
    filtered.to_csv(output_path, index=False, sep="\t")


def delete_generic_by_sample_id(
    file_path: str,
    sample_ids: list[str],
    output_folder: str,
    id_column: str = "Sample_Id") -> None:
    """Remove all rows for the given sample_ids from a generic Sample_Id-keyed file.

    Works regardless of how many rows a sample has (e.g. exon-level CNA data can have
    one row per gene per sample) - reusable for any future per-sample multi-row file
    without writing a new delete_* function each time.

    Args:
        file_path (str): Path to the input file (must have an `id_column` column).
        sample_ids (list[str]): List of sample IDs to remove.
        output_folder (str): Directory to save the filtered file.
        id_column (str): Name of the sample-id column in the file.

    Returns:
        None

    """
    file_path = Path(file_path)
    file = pd.read_csv(file_path, sep="\t", dtype=str)
    if id_column not in file.columns:
        logger.warning(f"{file_path.name}: column '{id_column}' not found, skipping.")
        return
    filtered = file[~file[id_column].astype(str).isin(sample_ids)]
    output_path = Path(output_folder) / file_path.name
    filtered.to_csv(output_path, index=False, sep="\t")


def delete_sv(file_path: str, sample_ids: list[str], output_folder: str) -> None:
    """Remove the structural variation records of specific samples.

    Filters on the Sample_Id column by exact match, like the other delete_*
    functions. The previous line-based version dropped every line that merely
    contained one of the IDs anywhere (so removing "S1" also removed "S10",
    and an empty line in the sample list emptied the whole file), and
    collapsed empty fields, shifting the columns of every remaining row.

    Args:
        file_path (str): Path to the structural variation file (TXT format).
        sample_ids (list[str]): List of sample IDs to filter out.
        output_folder (str): Directory to save the updated SV file.

    Returns:
        None

    """
    old_file = pd.read_csv(file_path, sep="\t", dtype=str, keep_default_na=False)
    removed = old_file[old_file["Sample_Id"].astype(str).isin(sample_ids)]
    new_file = old_file[~old_file["Sample_Id"].astype(str).isin(sample_ids)]
    if "Class" in removed.columns:
        n_splice = (removed["Class"] == "SPLICE").sum()
        n_fusion = (removed["Class"] == "FUSION").sum()
        if n_splice or n_fusion:
            logger.info(
                f"data_sv.txt: removed {n_fusion} fusion and {n_splice} "
                "splice variant row(s) for the deleted sample(s).")
    output_path = Path(output_folder) / "data_sv.txt"
    new_file.to_csv(output_path, sep="\t", index=False)


def check_sample_list(remove_path: str, oldpath: str) -> None:
    """Validate that sample list is correctly formatted and exists in the dataset.

    Args:
        remove_path (str): Path to file listing sample IDs to remove.
        oldpath (str): Directory containing the clinical sample file.

    Returns:
        None

    Raises:
        SystemExit: If the sample list format is invalid or results in an empty study.

    """
    with Path(remove_path).open() as sample_list:
        first_line = sample_list.readline()
        if len(first_line.split("\t")) > 1:
            logger.critical(
                f"The file {remove_path} contains more than a column. "
                "It may not be in the correct format!")
            sys.exit(1)

    with Path(remove_path).open() as sample_list:
        all_samples_to_remove = {sample.strip() for sample in sample_list}

        sample_path = Path(oldpath) / "data_clinical_sample.txt"
        sample = pd.read_csv(sample_path, sep="\t", skiprows=4, dtype=ID_DTYPES)
        old_samples = set(sample["SAMPLE_ID"])

        if not any(sample in old_samples for sample in all_samples_to_remove):
            logger.critical("The sample(s) you are trying to remove are not present "
            "in data_clinical_sample.txt file! Please check again!")
            sys.exit(1)

        missing_samples = set(all_samples_to_remove) - set(old_samples)
        if missing_samples:
            logger.warning("Some of the samples you are trying to remove may not be "
            "present in data_clinical_sample.txt file!")
            logger.warning(f"Missing sample(s): {', '.join(missing_samples)}")

        if len(set(old_samples) - set(all_samples_to_remove)) == 0:
            logger.critical("It looks like you are removing all the samples from "
            "original study! Cannot create an empty study!")
            sys.exit(1)


def delete_all_data(oldpath: str, sample_ids: list, output: str) -> None:
    """Delete data types for the provided sample IDs.

    Args:
        oldpath (str): Path to the original study folder.
        sample_ids (list): List of sample IDs to delete.
        output (str): Output folder path.

    Returns:
        None

    """
    file_to_delete = [
        ("data_clinical_patient.txt", delete_clinical_patient, False),
        ("data_clinical_sample.txt", delete_clinical_samples, True),
        ("data_cna_hg19.seg", delete_cna_hg19, True),
        ("data_cna_hg19.seg.fc.txt", delete_cna_hg19_fc, True),
        ("data_cna.txt", delete_cna, True),
        ("data_mutations_extended.txt", delete_mutations, True),
        ("data_sv.txt", delete_sv, True),
        ("exon_CNA_data.txt", delete_generic_by_sample_id, True),
        ("data_exon_brca_cna.txt", delete_exon_brca_cna, True),
    ]

    for filename, deleter, use_path in file_to_delete:
        file_path = Path(oldpath) / filename
        if file_path.exists():
            if use_path:
                deleter(file_path, sample_ids, output)
            else:
                deleter(oldpath, sample_ids, output)
        else:
            logger.warning(f"{filename} not found in current folder. Skipping")
