"""SOPHiA DDM solid-tumor vendor adapter (FPG500+, MSK-IMPACT Flex).

Converts a SOPHiA DDM export folder into the sample.tsv / patient.tsv
shape Varan's `-i` consumes. Selected with `[Vendor] PIPELINE =
sophia_solid` in conf.ini; `-i` is then the export folder.

Expected folder layout (one export can hold several samples):

    <run folder>/
        reported.txt                                  optional
        report_<interpretation>_<order id>_.json      one per sample
        sample_<order id>_DNA/
            full_variant_table_<order id>_DNA.vcf     SNV/indel calls
            gene_cnv_table_<order id>_DNA.txt         per-gene CNV calls
            full_cnv_table_<interpretation>.txt       (segments, unused)
            full_fusion_table_<order id>_DNA.vcf      DNA breakends
            flagged_regions_<order id>_DNA.txt        (low coverage, unused)
        interpretation_<interpretation>/
            TMB_<interpretation>.txt
            DNA_sample_contamination_<interpretation>.tsv
            read-counts-overview-table_<interpretation>.csv
            ontarget-mapping-statistics-table-<panel>_<interpretation>.csv
            target-region-coverage-table-<panel>_<interpretation>.csv
            exon_coverage_stats_v3_<interpretation>.txt   (unused)

The report JSON is the entry point for each sample: it names the sample
and interpretation folders, and holds the patient/sample identifiers, the
diagnosis, MSI, TMB status and tumor cell percentage.

What each sample becomes:

- SNV VCF: every record of the full variant table, FILTER untouched (PASS
  selection is `-f d`'s job, as for any other input), contigs renamed to
  `chr*` to match Varan's GRCh37 FASTA, and the FORMAT/sample columns
  SOPHiA does not write (GT:AD:AF:DP, AF = SOPHiA's VF) added. SOPHiA's
  own annotation (INFO SGVEP) is split into SOPHIA_* INFO fields that
  vcf2maf keeps in the MAF, next to VEP's re-annotation. Symbolic-ALT
  records (e.g. `<DEL>`) cannot go through vcf2maf and are left out.
- CNV VCF: one record per gene of the gene CNV table, in the format
  vcf2tab_cnv reads (ALT <DEL>/<DUP>, INFO SEGID=gene, FORMAT SM = CN/2).
- sample.tsv: MSI (SOPHiA score) and MSI_THR (SOPHiA status), TMB and
  TMB_THR (SOPHiA status), TC (tumor cell %), plus QC and provenance
  columns, which Varan carries into data_clinical_sample.txt. MSI_THR and
  TMB_THR are SOPHiA's own calls: walk.fill_from_file() keeps them instead
  of recomputing them from conf.ini thresholds, whose MSI scale (Illumina
  % unstable sites) does not apply to SOPHiA's score.
- patient.tsv: PATIENT_ID, AGE (blank: SOPHiA exports a placeholder birth
  date) and GENDER.

Fusions are not imported yet: the DNA breakend table holds no gene-level
fusion calls, and the RNA export is not part of this folder. Any PASS
breakend is reported in the log so it is not lost silently.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

from loguru import logger

from conf_path import code_path
from vendor_adapters.common import (
    SampleRow,
    load_oncotree_dict,
    write_sample_tsv,
)

NAME = "sophia_solid"
SAMPLE_TYPE = "Solid"

# Varan annotates against GRCh37; SOPHiA writes "hg19" in the JSON.
SUPPORTED_GENOMES = ("hg19", "grch37")

GRCH37_CONTIGS = [
    ("chr1", 249250621), ("chr2", 243199373), ("chr3", 198022430),
    ("chr4", 191154276), ("chr5", 180915260), ("chr6", 171115067),
    ("chr7", 159138663), ("chr8", 146364022), ("chr9", 141213431),
    ("chr10", 135534747), ("chr11", 135006516), ("chr12", 133851895),
    ("chr13", 115169878), ("chr14", 107349540), ("chr15", 102531392),
    ("chr16", 90354753), ("chr17", 81195210), ("chr18", 78077248),
    ("chr19", 59128983), ("chr20", 63025520), ("chr21", 48129895),
    ("chr22", 51304566), ("chrX", 155270560), ("chrY", 59373566),
    ("chrM", 16569),
]

# SGVEP = gene|gene_strand|tx_name|exon_rank|c.DNA|protein|codingConsequence
# (see the INFO header of SOPHiA's full variant table). Each kept part
# becomes its own INFO field, then its own MAF column.
SGVEP_FIELDS = {
    0: ("SOPHIA_GENE", "Gene symbol"),
    2: ("SOPHIA_TRANSCRIPT", "Transcript"),
    3: ("SOPHIA_EXON", "Exon rank"),
    4: ("SOPHIA_HGVSC", "cDNA change"),
    5: ("SOPHIA_HGVSP", "Protein change"),
    6: ("SOPHIA_CONSEQUENCE", "Coding consequence"),
}

MSI_STATUS = {"MSS": "Stable", "MSI-H": "Unstable", "MSI-HIGH": "Unstable",
              "MSI": "Unstable"}
TMB_STATUS = {"TMB LOW": "Low", "TMB INTERMEDIATE": "Medium",
              "TMB MEDIUM": "Medium", "TMB HIGH": "High"}

MISSING = {"", "-", "NA", "NONE", "NULL"}


def _is_missing(value) -> bool:
    return value is None or str(value).strip().upper() in MISSING


def _clean(value) -> str:
    """Return a value safe for one TSV cell (blank for SOPHiA's '-'/None)."""
    if _is_missing(value):
        return ""
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def _one(folder: Path, pattern: str, what: str, required: bool) -> Path | None:
    """Return the single file matching `pattern` in `folder`."""
    matches = sorted(folder.glob(pattern)) if folder.is_dir() else []
    if len(matches) > 1:
        msg = f"More than one {what} in {folder}: {[m.name for m in matches]}"
        raise ValueError(msg)
    if not matches:
        if required:
            msg = f"No {what} ({pattern}) found in {folder}"
            raise ValueError(msg)
        logger.warning(f"No {what} ({pattern}) found in {folder}")
        return None
    return matches[0]


def _read_reported(folder: Path) -> set[str] | None:
    path = folder / "reported.txt"
    if not path.exists():
        return None
    with path.open() as handle:
        return {line.strip() for line in handle
                if line.strip() and not line.startswith("#")}


def _read_qc_csv(path: Path | None) -> dict[str, str]:
    """Read a one-sample SOPHiA QC csv (comment lines start with '#')."""
    if path is None:
        return {}
    with path.open() as handle:
        rows = list(csv.DictReader(
            line for line in handle if not line.startswith("#")))
    if len(rows) != 1:
        logger.warning(f"{path.name}: expected one data row, found {len(rows)}")
        return {}
    return rows[0]


def _read_tsv_row(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1:
        logger.warning(f"{path.name}: expected one data row, found {len(rows)}")
        return {}
    return rows[0]


def resolve_oncotree(pathology, onco_info) -> str:
    """Map SOPHiA's diagnosis text to an ONCOTREE code.

    SOPHiA lists the diagnosis from general to specific, one term per line
    or comma (e.g. "Lung cancer,\\nNon-small cell lung cancer (NSCLC)").
    The most specific term that matches dict.csv by name, or whose
    parenthesised abbreviation is a valid code, wins. No match leaves the
    code blank, so Varan falls back to the -c cancer type.
    """
    if _is_missing(pathology):
        return ""
    name_to_code, valid_codes = onco_info
    terms = [t.strip() for t in re.split(r"[,\n]", str(pathology)) if t.strip()]
    for term in reversed(terms):
        bare = re.sub(r"\s*\([^)]*\)\s*$", "", term).strip().lower()
        if bare in name_to_code:
            return name_to_code[bare]
        abbrev = re.search(r"\(([^)]+)\)\s*$", term)
        if abbrev and abbrev.group(1).strip().upper() in valid_codes:
            return abbrev.group(1).strip().upper()
    return ""


def _chrom(name: str) -> str:
    name = name.strip()
    if name.startswith("chr"):
        return name
    return "chrM" if name in ("MT", "M") else f"chr{name}"


def _info_map(info: str) -> dict[str, str]:
    out = {}
    for item in info.split(";"):
        key, _, value = item.partition("=")
        out[key] = value
    return out


def _contig_header() -> list[str]:
    return [f"##contig=<ID={c},length={n},assembly=GRCh37>\n"
            for c, n in GRCH37_CONTIGS]


def convert_snv_vcf(vcf_in: Path, vcf_out: Path, sample_id: str) -> dict[str, int]:
    """Write SOPHiA's full variant table as a Varan-ready SNV VCF.

    Returns counts of written, PASS and skipped (symbolic ALT) records.
    """
    original_meta = []
    records = []
    with vcf_in.open() as handle:
        for line in handle:
            if line.startswith("##"):
                if not line.startswith(("##fileformat", "##FORMAT", "##contig",
                                        "##reference")):
                    original_meta.append(line)
            elif not line.startswith("#") and line.strip():
                records.append(line.rstrip("\n").split("\t"))

    sophia_info = [
        f'##INFO=<ID={key},Number=1,Type=String,Description="SOPHiA '
        f'annotation (SGVEP): {desc}">\n'
        for key, desc in SGVEP_FIELDS.values()]
    header = [
        "##fileformat=VCFv4.2\n",
        f"##source=Varan {NAME} adapter, from {vcf_in.name}\n",
        "##reference=GRCh37\n",
        *_contig_header(),
        *original_meta,
        *sophia_info,
        # Read by walk.vcf2maf_constructor(): INFO fields to keep in the MAF.
        "##varan_retain_info="
        + ",".join(key for key, _ in SGVEP_FIELDS.values()) + "\n",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype '
        '(always 0/1: SOPHiA calls no genotype)">\n',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths '
        '(SOPHiA INFO AD)">\n',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction '
        '(SOPHiA INFO VF)">\n',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth '
        '(SOPHiA INFO DP)">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        f"{sample_id}\n",
    ]

    counts = {"written": 0, "pass": 0, "skipped_symbolic": 0}
    with vcf_out.open("w") as out:
        out.writelines(header)
        for cols in records:
            cols = cols[:8]
            if cols[4].startswith("<"):
                counts["skipped_symbolic"] += 1
                continue
            cols[0] = _chrom(cols[0])
            info = _info_map(cols[7])

            ad = info.get("AD", "")
            dp = info.get("DP", "")
            af = info.get("VF", "")
            if not af and ad and dp and float(dp) > 0:
                af = str(round(int(ad.split(",")[1]) / float(dp), 5))

            sgvep = info.get("SGVEP", "")
            if sgvep:
                parts = sgvep.split(",")[0].split("|")
                extra = [f"{key}={parts[i]}" for i, (key, _) in SGVEP_FIELDS.items()
                         if i < len(parts) and parts[i] not in ("", ".")]
                if extra:
                    cols[7] = cols[7] + ";" + ";".join(extra)

            cols += ["GT:AD:AF:DP",
                     f"0/1:{ad or '.'}:{af or '.'}:{dp or '.'}"]
            out.write("\t".join(cols) + "\n")
            counts["written"] += 1
            if cols[6] == "PASS":
                counts["pass"] += 1
    return counts


def convert_cnv_table(table_in: Path | None, vcf_out: Path, sample_id: str) -> int:
    """Write SOPHiA's per-gene CNV table as a Varan CNV VCF.

    Returns the number of CNV records written (0 writes a header-only VCF).
    """
    header = [
        "##fileformat=VCFv4.2\n",
        f"##source=Varan {NAME} adapter, from "
        f"{table_in.name if table_in else 'no CNV table'}\n",
        "##reference=GRCh37\n",
        *_contig_header(),
        '##ALT=<ID=DEL,Description="Copy number loss">\n',
        '##ALT=<ID=DUP,Description="Copy number gain">\n',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of '
        'structural variant">\n',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n',
        '##INFO=<ID=SEGID,Number=1,Type=String,Description="Gene">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        '##FORMAT=<ID=CN,Number=1,Type=Float,Description="SOPHiA copy '
        'number">\n',
        '##FORMAT=<ID=SM,Number=1,Type=Float,Description="Fold change '
        '(CN / 2)">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        f"{sample_id}\n",
    ]
    written = 0
    rows = []
    if table_in is not None:
        with table_in.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))

    with vcf_out.open("w") as out:
        out.writelines(header)
        for row in rows:
            svtype = (row.get("SVTYPE") or "").strip().upper()
            gene = (row.get("gene") or "").strip()
            if svtype not in ("DEL", "DUP") or _is_missing(row.get("CN")) or not gene:
                logger.warning(
                    f"[{sample_id}] CNV row skipped (SVTYPE={svtype!r}, "
                    f"gene={gene!r}, CN={row.get('CN')!r})")
                continue
            cn = float(row["CN"])
            start, end = row["inner_start"], row["inner_end"]
            covered = (row.get("covered_exons") or "").split("/")[0]
            qual = covered if covered.isdigit() else "."
            out.write("\t".join([
                _chrom(row.get("chromosome") or row["seqName"]), start, ".",
                "N", f"<{svtype}>", qual, "PASS",
                f"SVTYPE=CNV;END={end};SEGID={gene}",
                "GT:CN:SM", f"0/1:{cn:g}:{round(cn / 2, 4):g}",
            ]) + "\n")
            written += 1
    return written


def _count_pass_breakends(vcf_path: Path | None) -> int:
    if vcf_path is None:
        return 0
    with vcf_path.open() as handle:
        return sum(1 for line in handle
                   if not line.startswith("#")
                   and line.split("\t")[6:7] == ["PASS"])


def _number(value) -> str:
    """'7.63 mut/Mb' -> '7.63'; blank if no number."""
    match = re.search(r"-?\d+(\.\d+)?", str(value or ""))
    return match.group(0) if match else ""


def process_sample(report: Path, folder: Path, out_dir: Path,
                   onco_info) -> tuple[SampleRow, dict[str, str]]:
    """Convert one sample, given its report JSON. Returns the sample.tsv row
    and the patient.tsv row."""
    data = json.loads(report.read_text())["data"]
    analysis = data.get("analysis") or {}
    interpretation = data.get("interpretation") or {}
    patient = data.get("patient") or {}
    specimen = data.get("specimen") or {}
    msi = data.get("msiBiomarker") or {}

    genome = str(analysis.get("referenceGenome", "")).lower()
    if genome not in SUPPORTED_GENOMES:
        msg = (f"{report.name}: reference genome {genome!r} is not GRCh37/hg19, "
               "which is the only one Varan annotates against")
        raise ValueError(msg)
    if str(analysis.get("experimentType", "")).lower() != "somatic":
        msg = f"{report.name}: experiment type is not somatic"
        raise ValueError(msg)

    user_ref = _clean(analysis.get("userRef"))
    interp_name = _clean(interpretation.get("name"))
    patient_id = _clean(patient.get("identifier")) or _clean(
        interpretation.get("groupUserRef"))
    # SOPHiA's own sample reference (e.g. "2026000001_DNA"): the same
    # <order id>_DNA shape as the TSO500 sample IDs, and never all-digit,
    # which several Varan steps would read as a number.
    sample_id = user_ref
    if not (user_ref and interp_name and patient_id and sample_id):
        msg = (f"{report.name}: missing sample reference, interpretation name, "
               "patient or order id")
        raise ValueError(msg)
    if not re.fullmatch(r"[A-Za-z0-9._-]+", sample_id + patient_id):
        msg = (f"{report.name}: sample id {sample_id!r} or patient id "
               f"{patient_id!r} has characters cBioPortal does not accept")
        raise ValueError(msg)

    sample_dir = folder / f"sample_{user_ref}"
    interp_dir = folder / f"interpretation_{interp_name}"
    if not sample_dir.is_dir():
        msg = f"{report.name}: sample folder {sample_dir.name} not found"
        raise ValueError(msg)

    variant_vcf = _one(sample_dir, "full_variant_table_*.vcf",
                       "variant table", required=True)
    cnv_table = _one(sample_dir, "gene_cnv_table_*.txt",
                     "gene CNV table", required=False)
    fusion_vcf = _one(sample_dir, "full_fusion_table_*.vcf",
                      "fusion table", required=False)
    tmb_file = _one(interp_dir, "TMB_*.txt", "TMB table", required=False)
    contamination = _read_tsv_row(_one(
        interp_dir, "DNA_sample_contamination_*.tsv",
        "contamination table", required=False))
    reads = _read_qc_csv(_one(interp_dir, "read-counts-overview-table_*.csv",
                              "read count table", required=False))
    ontarget = _read_qc_csv(_one(
        interp_dir, "ontarget-mapping-statistics-table-*.csv",
        "on-target table", required=False))
    coverage = _read_qc_csv(_one(
        interp_dir, "target-region-coverage-table-*.csv",
        "coverage table", required=False))
    tmb_row = _read_tsv_row(tmb_file)

    snv_out = out_dir / f"{sample_id}.vcf"
    cnv_out = out_dir / f"{sample_id}.cnv.vcf"
    snv_counts = convert_snv_vcf(variant_vcf, snv_out, sample_id)
    n_cnv = convert_cnv_table(cnv_table, cnv_out, sample_id)
    pass_bnd = _count_pass_breakends(fusion_vcf)
    if pass_bnd:
        logger.warning(
            f"[{sample_id}] {pass_bnd} PASS breakend(s) in "
            f"{fusion_vcf.name} are not imported: DNA fusions are not "
            "supported yet")

    # MSI: SOPHiA's own score and call. Unknown calls become "NA" rather
    # than being recomputed from conf.ini (different scale, see docstring).
    msi_score = _clean(msi.get("finalScore"))
    msi_call = _clean(msi.get("finalStatus")) or _clean(
        analysis.get("microSatelliteInstabilityStatus"))
    msi_thr = MSI_STATUS.get(msi_call.upper(), "NA" if msi_call or msi_score else "")
    if msi_call and msi_call.upper() not in MSI_STATUS:
        logger.warning(f"[{sample_id}] unknown SOPHiA MSI status {msi_call!r}: "
                       "MSI_THR set to NA")

    tmb = _number(tmb_row.get("TMB")) or _number(
        analysis.get("tumorMutationalBurdenStatusTmb"))
    tmb_call = _clean(analysis.get("tumorMutationalBurdenStatus"))
    # An unknown call is left blank: TMB is in mut/Mb like Varan's own
    # thresholds, so Varan may compute it from conf.ini.
    tmb_thr = TMB_STATUS.get(tmb_call.upper(), "")
    if tmb_call and not tmb_thr:
        logger.warning(f"[{sample_id}] unknown SOPHiA TMB status {tmb_call!r}: "
                       "TMB_THR computed from conf.ini thresholds")

    pathology = patient.get("pathology")
    oncotree = resolve_oncotree(pathology, onco_info)
    if not oncotree:
        logger.warning(f"[{sample_id}] diagnosis {_clean(pathology)!r} has no "
                       "ONCOTREE code in dict.csv: Varan will use -c")

    tc = specimen.get("percentageTumourCell")
    extra = {
        "TC": _clean(tc),
        "DIAGNOSIS_SOPHIA": _clean("; ".join(
            t.strip() for t in re.split(r"[,\n]", str(pathology or ""))
            if t.strip())),
        "SPECIMEN_SITE": _clean(
            (interpretation.get("customFields") or {}).get("sede_anatomica")),
        "PANEL": _clean(analysis.get("testPerformed")),
        "SOPHIA_PIPELINE": " ".join(filter(None, [
            _clean(analysis.get("pipelineId")),
            _clean(analysis.get("pipelineRevision"))])),
        "SOPHIA_DDM_VERSION": _clean(
            (data.get("methodology") or {}).get("sddmVersion")),
        "SOPHIA_RUN": _clean((data.get("run") or {}).get("name")),
        "SOPHIA_ANALYSIS_ID": _clean(analysis.get("analysisId")),
        "QC_MEDIAN_DEPTH": _clean(contamination.get("median_depth")),
        "QC_CONTAMINATION_PCT": _number(contamination.get("percent_contamination")),
        "QC_CONTAMINATION_STATUS": _clean(contamination.get("contamination_status")),
        "QC_CONTAMINATION_QA": _clean(contamination.get("qa_status")),
        "QC_TOTAL_READS": _clean(reads.get("Number of reads")),
        "QC_MAPPED_READS_PCT": _clean(reads.get("Percentage of Mapped reads")),
        "QC_ON_TARGET_PCT": _clean(ontarget.get("onTarget")),
        "QC_COV_100X_PCT": _clean(coverage.get("100x")),
        "QC_COV_200X_PCT": _clean(coverage.get("200x")),
        "QC_COV_500X_PCT": _clean(coverage.get("500x")),
        "QC_COV_HETEROGENEITY": _clean(coverage.get("Coverage Heterogeneity")),
        "TMB_CALLABLE_MB": _clean(tmb_row.get("callable_length_MB")),
        "MSI_LOCI": _clean(msi.get("lociNumber")),
        "MSI_LOCI_USED_PCT": _clean(msi.get("pctLociUsed")),
    }

    logger.info(
        f"[{sample_id}] patient {patient_id}, ONCOTREE {oncotree or '-'}: "
        f"{snv_counts['written']} SNV records ({snv_counts['pass']} PASS, "
        f"{snv_counts['skipped_symbolic']} symbolic ALT left out), "
        f"{n_cnv} CNV genes, MSI {msi_call or '-'}, TMB {tmb or '-'}, "
        f"TC {extra['TC'] or '-'}")

    row = SampleRow(
        sample_id=sample_id, patient_id=patient_id, run_id="",
        oncotree_code=oncotree, snv_path=str(snv_out), cnv_path=str(cnv_out),
        comb_path="", msi=msi_score, tmb=tmb, msi_thr=msi_thr,
        tmb_thr=tmb_thr, extra=extra)
    gender = _clean(patient.get("gender"))
    patient_row = {"PATIENT_ID": patient_id, "AGE": "NA",
                   "GENDER": gender if gender.lower() != "unknown" else "NA"}
    return row, patient_row


def run(folder: str, out_dir: str) -> dict[str, str]:
    """Convert every sample of a SOPHiA export folder.

    Args:
        folder: The SOPHiA export folder (`-i`).
        out_dir: Where to write the VCFs, sample.tsv and patient.tsv.

    Returns:
        {"sample_tsv", "patient_tsv", "fusion_tsv"} paths ("" if none).

    Raises:
        ValueError: The folder is not a SOPHiA export or holds no usable
            sample, or a sample is inconsistent (an error in one sample
            stops the run rather than silently dropping it from a
            diagnostic study).
    """
    folder_path = Path(folder)
    if not folder_path.is_dir():
        msg = (f"[Vendor] PIPELINE = {NAME} expects -i to be a SOPHiA export "
               f"folder; {folder} is not a folder")
        raise ValueError(msg)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    reports = sorted(folder_path.glob("report_*.json"))
    if not reports:
        msg = (f"No SOPHiA report JSON (report_*.json) in {folder}: is this "
               f"a SOPHiA export, and is [Vendor] PIPELINE = {NAME} right?")
        raise ValueError(msg)

    reported = _read_reported(folder_path)
    onco_info = load_oncotree_dict(code_path("dict.csv"))

    rows: list[SampleRow] = []
    patients: dict[str, dict[str, str]] = {}
    for report in reports:
        if reported is not None:
            data = json.loads(report.read_text())["data"]
            pid = _clean((data.get("patient") or {}).get("identifier")) or _clean(
                (data.get("interpretation") or {}).get("groupUserRef"))
            if pid not in reported:
                logger.warning(f"{report.name}: patient {pid} is not in "
                               "reported.txt: sample left out")
                continue
        row, patient_row = process_sample(report, folder_path, out, onco_info)
        if any(r.sample_id == row.sample_id for r in rows):
            msg = f"Sample {row.sample_id} appears in more than one report JSON"
            raise ValueError(msg)
        rows.append(row)
        patients.setdefault(row.patient_id, patient_row)

    if not rows:
        msg = f"No reported SOPHiA sample left to process in {folder}"
        raise ValueError(msg)

    sample_tsv = out / "sample.tsv"
    write_sample_tsv(rows, str(sample_tsv))
    patient_tsv = out / "patient.tsv"
    with patient_tsv.open("w") as handle:
        handle.write("PATIENT_ID\tAGE\tGENDER\n")
        for p in patients.values():
            handle.write(f"{p['PATIENT_ID']}\t{p['AGE']}\t{p['GENDER']}\n")

    logger.success(f"SOPHiA adapter: {len(rows)} sample(s) converted into {out}")
    return {"sample_tsv": str(sample_tsv), "patient_tsv": str(patient_tsv),
            "fusion_tsv": ""}
