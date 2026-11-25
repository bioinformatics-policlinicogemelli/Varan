"""Registry of vendor adapters for converting third-party panel-sequencing
vendor output into Varan's `sample.tsv` / `patient.tsv` input shape.

A vendor is selected only in conf.ini, never on the command line:

    [Vendor]
    PIPELINE = sophia_solid    (or guardant_liquid)

With no [Vendor] section, a blank PIPELINE, or one of the native Illumina
values (`illumina_solid`, `illumina_liquid`), Varan behaves exactly as it
always did: `-i` is a sample.tsv file or an input folder and no adapter
runs. With a registered vendor name, `-i` is that vendor's raw run folder:
`walk.walk_folder()` calls the adapter's `run()` right after creating the
study folder, and continues with the sample.tsv the adapter wrote.

Each adapter module registered here exposes:

  - `NAME: str` - the `[Vendor] PIPELINE` value that selects it.
  - `SAMPLE_TYPE: str` - "Solid" or "Liquid".
  - `run(folder: str, out_dir: str) -> dict` - converts the run folder,
    writing everything under `out_dir`, and returns
    `{"sample_tsv": path, "patient_tsv": path or "", "fusion_tsv": path or ""}`.
    It raises ValueError when the folder holds no usable sample.

To add a vendor: write `vendor_adapters/<vendor>.py` implementing the
interface above (reusing `vendor_adapters/common.py` where its helpers
fit), then add it to `ADAPTERS` below.
"""

from vendor_adapters import guardant, sophia

ADAPTERS = {
    guardant.NAME: guardant,
    sophia.NAME: sophia,
}

# [Vendor] PIPELINE values that mean "Varan's own Illumina input, no
# adapter": accepted so conf.ini can name the pipeline explicitly, and
# handled exactly like a blank value.
NATIVE_PIPELINES = ("illumina_solid", "illumina_liquid")


def get_adapter(pipeline: str):
    """Return the adapter module for a `[Vendor] PIPELINE` value.

    Returns None for a blank value or a native Illumina pipeline (no
    adapter needed). Raises ValueError for any other unknown value, so a
    typo in conf.ini stops the run instead of silently treating vendor
    output as Illumina input.
    """
    pipeline = (pipeline or "").strip()
    if not pipeline or pipeline in NATIVE_PIPELINES:
        return None
    try:
        return ADAPTERS[pipeline]
    except KeyError:
        known = ", ".join([*NATIVE_PIPELINES, *sorted(ADAPTERS)])
        msg = (f"Unknown [Vendor] PIPELINE {pipeline!r} in conf.ini. "
               f"Known values: {known} (or leave it blank).")
        raise ValueError(msg) from None
