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

"""Module for generating case lists from SV,CNA and mutation data.

Each function reads the input data file from a project directory,
extracts sample IDs, and writes a formatted `cases_*.txt` file into
the output directory for use in cBioPortal.

Functions:
- populate_cases_sv
- populate_cases_cna
- populate_cases_sequenced
- populate_cases_cnaseq

cBioPortal reads these lists as the samples *profiled* for each data type,
the denominators of the alteration frequencies. The data files only show the
samples with events, so the samples analysed without any are taken from
service/profiled_<type>.txt (written when the study is created) or, for
update/extract/remove, from the case lists of the source studies.

"""

from pathlib import Path

import pandas as pd
from loguru import logger

import sv_columns
from sample_ids import ID_DTYPES

# data type -> its case list. CNA is not here: data_cna.txt already has a
# column for every sample analysed (Illumina).
PROFILED_CASE_LISTS = {"sequenced": "cases_sequenced.txt", "sv": "cases_sv.txt"}


def _profiled_file(folder: str, data_type: str) -> Path:
    return Path(folder) / "service" / f"profiled_{data_type}.txt"


def write_profiled(folder: str, data_type: str, sample_ids: list[str]) -> None:
    """Record the samples of a new study analysed for a data type."""
    path = _profiled_file(folder, data_type)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{s}\n" for s in sample_ids))


def read_profiled(folder: str) -> dict[str, list[str]]:
    """Return the samples recorded by write_profiled(), per data type."""
    return {
        data_type: _profiled_file(folder, data_type).read_text().splitlines()
        for data_type in PROFILED_CASE_LISTS
        if _profiled_file(folder, data_type).exists()}


def read_case_list(path: Path) -> list[str]:
    """Return the sample IDs of a case list, [] if the file is missing."""
    if not path.exists():
        return []
    for line in path.read_text().splitlines():
        if line.startswith("case_list_ids:"):
            ids = line.split(":", 1)[1].split("\t")
            return [s.strip() for s in ids if s.strip()]
    return []


def profiled_from_case_lists(study_folders: list[str]) -> dict[str, list[str]]:
    """Return the samples in the case lists of the studies, per data type."""
    return {
        data_type: [
            sample_id for folder in study_folders
            for sample_id in read_case_list(Path(folder) / "case_lists" / name)]
        for data_type, name in PROFILED_CASE_LISTS.items()}


def add_profiled(
    folder: str, sample_ids: list[str], profiled: list[str] | None) -> list[str]:
    """Return sample_ids plus the profiled samples that are in the study."""
    if not profiled:
        return sample_ids
    # The first four lines are the cBioPortal header
    clinical = pd.read_csv(
        Path(folder) / "data_clinical_sample.txt", sep="\t", skiprows=4,
        dtype=str)
    in_study = set(clinical["SAMPLE_ID"].dropna().str.strip())
    return list(dict.fromkeys(
        [*sample_ids, *(s for s in profiled if s in in_study)]))


def ensure_sv_file(folder: str, profiled: list[str] | None) -> None:
    """Write a data_sv.txt with only the header if nothing was found.

    Without the file the study has no structural variant profile, and
    cBioPortal cannot show that the samples were analysed.
    """
    path = Path(folder) / "data_sv.txt"
    if path.exists() or not add_profiled(folder, [], profiled):
        return
    path.write_text("\t".join(sv_columns.FUSION_COLUMNS) + "\n")
    logger.info("No fusions or splice variants in the samples analysed for "
                "them: data_sv.txt has only the header")


def populate_cases_sv(project_id: str, folder: str, cases_list_dir: str,
                      logger: logger, profiled: list[str] | None = None) -> None:
    """Populate the cases_sv.txt file based on SV data.

    Parameters
    ----------
    project_id : str
        Unique identifier for the cancer study.
    folder : str
        Path to the directory containing the `data_sv.txt` file.
    cases_list_dir : str
        Output directory where the `cases_sv.txt` will be saved.
    logger : logging.Logger
        Logger object for error reporting.
    profiled : list[str], optional
        Samples analysed, listed also without events.

    """
    try:
        data_sv = pd.read_csv(Path(folder) / "data_sv.txt", sep="\t", dtype=ID_DTYPES)
    except pd.errors.EmptyDataError:
        logger.exception("data_sv.txt is empty, skipping this step!")
        return()

    # Filter out NaN before counting, not just when building case_list_ids
    # below - otherwise a NaN Sample_Id (e.g. from a malformed splice-variant
    # row) counts as "1 sample" in nsamples while being excluded from the
    # actual listed IDs, so the reported count and the list length disagree.
    sample_ids = [s for s in data_sv.Sample_Id.unique() if pd.notna(s)]
    sample_ids = add_profiled(folder, sample_ids, profiled)
    nsamples = len(sample_ids)

    stable_id = project_id + "_sv"
    case_list_name = "Samples with SV data"
    case_list_category = "all_cases_with_sv_data"
    case_list_description = "Samples with SV data (" + str(nsamples) + " sample(s))"
    case_list_ids = "\t".join([str(s).strip() for s in sample_ids])

    dictionary_file = {
        "cancer_study_identifier": project_id,
        "stable_id": stable_id,
        "case_list_category": case_list_category,
        "case_list_name": case_list_name,
        "case_list_description": case_list_description,
        "case_list_ids": case_list_ids,
    }

    with (Path(cases_list_dir) / "cases_sv.txt").open("w") as case_sv_file:
        for key, value in dictionary_file.items():
            print(f"{key}: {value}", file=case_sv_file)

    return()


def populate_cases_cna(project_id: str, folder: str, cases_list_dir: str,
                       logger: logger) -> None:
    """Populate the cases_cna.txt file based on CNA data.

    Parameters
    ----------
    project_id : str
        Unique identifier for the cancer study.
    folder : str
        Path to the directory containing the `data_cna.txt` file.
    cases_list_dir : str
        Output directory where the `cases_cna.txt` will be saved.
    logger : logging.Logger
        Logger object for error reporting.

    """
    try:
        data_cna = pd.read_csv(Path(folder) / "data_cna.txt", sep="\t", dtype=ID_DTYPES)
    except pd.errors.EmptyDataError:
        logger.error("data_cna.txt is empty, skipping this step!")
        return

    nsamples = len(data_cna.columns)-1
    sample_ids = list(data_cna.columns)[1:]

    stable_id = project_id + "_cna"

    case_list_category = "all_cases_with_cna_data"
    case_list_name = "Samples with CNA data"
    case_list_description = "Samples with CNA data (" + str(nsamples) + " sample(s))"
    case_list_ids = "\t".join([str(s) for s in sample_ids])

    dictionary_file = {
        "cancer_study_identifier": project_id,
        "stable_id": stable_id,
        "case_list_category": case_list_category,
        "case_list_name": case_list_name,
        "case_list_description": case_list_description,
        "case_list_ids": case_list_ids,
    }

    with (Path(cases_list_dir) / "cases_cna.txt").open("w") as case_cna_file:
        for key, value in dictionary_file.items():
            print(f"{key}: {value}", file=case_cna_file)


def populate_cases_sequenced(project_id: str, folder: str, cases_list_dir: str,
                             logger: logger,
                             profiled: list[str] | None = None) -> None:
    """Populate the cases_sequenced.txt file based on mutation data.

    Parameters
    ----------
    project_id : str
        Unique identifier for the cancer study.
    folder : str
        Path to the directory containing the `data_mutations_extended.txt` file.
    cases_list_dir : str
        Output directory where the `cases_sequenced.txt` will be saved.
    logger : logging.Logger
        Logger object for error reporting.
    profiled : list[str], optional
        Samples analysed, listed also without mutations.

    """
    try:
        data_sequenced = pd.read_csv(Path(folder) / "data_mutations_extended.txt",
                                    sep="\t", low_memory=False, dtype=ID_DTYPES)
    except pd.errors.EmptyDataError:
        logger.error("data_mutations_extended.txt is empty, skipping this step!")
        return

    sample_ids = add_profiled(
        folder, list(data_sequenced["Tumor_Sample_Barcode"].unique()), profiled)
    nsamples = len(sample_ids)

    stable_id = project_id + "_sequenced"

    case_list_category = "all_cases_with_mutation_data"
    case_list_name = "Sequenced Tumors"
    case_list_description = "All sequenced samples (" + str(nsamples) + " sample(s))"
    case_list_ids = "\t".join([str(s) for s in sample_ids])

    dictionary_file = {
        "cancer_study_identifier": project_id,
        "stable_id": stable_id,
        "case_list_category": case_list_category,
        "case_list_name": case_list_name,
        "case_list_description": case_list_description,
        "case_list_ids": case_list_ids,
    }

    with (Path(cases_list_dir) / "cases_sequenced.txt").open("w") as case_sequence_file:
        for key, value in dictionary_file.items():
            print(f"{key}: {value}", file=case_sequence_file)


def populate_cases_cnaseq(project_id: str, cases_list_dir: str) -> None:
    """Write cases_cnaseq.txt: samples profiled for both mutations and CNA.

    They are the samples in both cases_sequenced.txt and cases_cna.txt. No
    file is written if there are none.

    Parameters
    ----------
    project_id : str
        Unique identifier for the cancer study.
    cases_list_dir : str
        Folder with the other case lists, already written.

    """
    folder = Path(cases_list_dir)
    cna = set(read_case_list(folder / "cases_cna.txt"))
    sample_ids = [
        s for s in read_case_list(folder / "cases_sequenced.txt") if s in cna]
    path = folder / "cases_cnaseq.txt"
    if not sample_ids:
        path.unlink(missing_ok=True)
        return
    path.write_text(
        f"cancer_study_identifier: {project_id}\n"
        f"stable_id: {project_id}_cnaseq\n"
        "case_list_category: all_cases_with_mutation_and_cna_data\n"
        "case_list_name: Samples with mutation and CNA data\n"
        "case_list_description: Samples with mutation and CNA data "
        f"({len(sample_ids)} sample(s))\n"
        "case_list_ids: " + "\t".join(sample_ids) + "\n")
