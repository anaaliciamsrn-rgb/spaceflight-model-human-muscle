"""Loading of the analysis configuration (configs/analysis.yaml).

All numeric parameters of the pipeline (thresholds, seeds, number of
repeats) live in that YAML file so that they are explicit, versioned and
identical between Experiment A (replication) and Experiment B (extension).
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path
from typing import Any

import yaml

from transcomp_r.utils.paths import ANALYSIS_CONFIG


@lru_cache(maxsize=None)
def load_analysis_config(path: Path = ANALYSIS_CONFIG) -> dict[str, Any]:
    """Return the parsed analysis configuration as a nested dictionary."""
    with open(path, encoding="utf-8") as handle:
        return yaml.safe_load(handle)
