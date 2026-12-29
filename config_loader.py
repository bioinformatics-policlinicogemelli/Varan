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

"""Shared conf.ini loader, so `--config <path>` on the CLI actually works.

Every Varan module used to build its own `ConfigParser` and call
`config.read("conf.ini")` at import time (module-level code), reading a
literal, cwd-relative path before varan.py had even parsed its arguments.
That made a `--config` CLI flag pointless: by the time the flag was read,
every already-imported module had already read (or failed to find)
"./conf.ini" on its own.

The fix is two-part:
1. This module holds the *one* ConfigParser instance for the whole process,
   built lazily on first use via `get_config()`.
2. `varan.py` calls `set_config_path()` immediately after parsing `--config`,
   and only *then* imports the other Varan modules - so their first call to
   `get_config()` (still at their own module level, that part didn't need to
   change) reads the path the user actually asked for.

Any module that today does `config = ConfigParser(); config.read("conf.ini")`
should instead do `from config_loader import get_config` and use
`get_config()` wherever it used to use `config` - either assigning it to a
module-level name right after the import (safe *only* as long as varan.py
keeps importing that module after `set_config_path()`, as it now does), or
calling `get_config()` directly inside each function for extra safety.
"""

from __future__ import annotations

import math
from configparser import ConfigParser

from conf_path import conf_path

# Illumina's MSI-H cut-off for DRAGEN TSO500 ctDNA: SumJSD > 0.08
MSI_LIQUID_CUTOFF = 0.08

# None means conf_path(): VARAN_CONF if set, else the conf.ini next to the code.
_config_path: str | None = None
_config: ConfigParser | None = None


def set_config_path(path: str | None) -> None:
    """Set the conf.ini path this run should use.

    Must be called before the first `get_config()` call actually reads the
    file - in practice, before any other Varan module is imported, since
    most of them read the config at import time.

    Args:
        path (str | None): Path to the conf.ini file to use for this run, or
            None for the default one (see conf_path.conf_path).

    Returns:
        None

    """
    global _config_path, _config
    _config_path = path
    _config = None  # force a re-read on the next get_config() call


def get_config() -> ConfigParser:
    """Return the process-wide ConfigParser, reading it lazily on first use.

    Returns:
        ConfigParser: The parsed configuration. If the file at the configured
            path doesn't exist, this is an empty ConfigParser (configparser's
            own behavior - `.read()` never raises for a missing file), and a
            warning is logged so a missing/misspelled --config path doesn't
            fail silently.

    """
    global _config
    if _config is None:
        _config = ConfigParser()
        path = _config_path or conf_path()
        found = _config.read(path)
        if not found:
            from loguru import logger
            logger.warning(
                f"conf.ini not found at '{path}' - continuing with "
                "no configuration loaded. Use --config <path> to point at "
                "the right file if this wasn't expected.")
    return _config


def get_msi_liquid_threshold() -> float:
    """Return [MSI] THRESHOLD_MSI_LIQUID, needed for liquid samples only.

    Returns:
        float: SUM_JSD above which a liquid sample is "Unstable".

    Raises:
        ValueError: If the option is missing, empty or not a number.

    """
    value = get_config().get("MSI", "THRESHOLD_MSI_LIQUID", fallback="").strip()
    try:
        threshold = float(value)
    except ValueError:
        threshold = math.nan
    if not math.isfinite(threshold):
        msg = (
            "conf.ini needs a number in THRESHOLD_MSI_LIQUID under [MSI] for "
            f"liquid samples (found: '{value}'). Illumina's cut-off for "
            f"TSO500 ctDNA is {MSI_LIQUID_CUTOFF}.")
        raise ValueError(msg)
    return threshold


def msi_liquid_threshold_warning(threshold: float) -> str:
    """Return a warning if the threshold is not Illumina's one, else ""."""
    if threshold == MSI_LIQUID_CUTOFF:
        return ""
    return (
        f"THRESHOLD_MSI_LIQUID is {threshold}, not Illumina's cut-off for "
        f"TSO500 ctDNA ({MSI_LIQUID_CUTOFF}). The configured value is used: "
        "check that it is intended.")
